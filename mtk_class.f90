module mtk_class
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use json_module, only: json_file, json_core, json_value
  use consts, only: pr, dp, lstrlen, UNIT_ENERGY, AVOGADRO_NUMBER
  use random, only: SetRandomNumberSeed
  use utils, only: InputFileError
  use forcefield, only: ReadForcefield, Bond, Angle, Dihedral, Improper
  use config_class, only: config_object
  use neigh_list, only: NeighborListInfo, special_bond
  use forces, only: Forces_bond, Forces_angle, Forces_dihedral, Forces_improper, Forces_pair, &
    Forces_spme4, initialize_spme4, SpecialBondList
  use mpi
  use mpi_domain, only: setup_mpi_domain, distribute_particles, ghost_exchange, build_atom_index_map, &
    CART_COMM, myrank
  implicit none
  private

  type :: mtk_object
    type(config_object) :: config
    real(dp), dimension(:,:), allocatable :: ax, ay, az  !** Acceleration

    real(pr) :: box
    real(dp) :: ePot(6), eKin  !** Potential and Kinetic Energy
    real(pr) :: TimeStep
    integer  :: NSteps
    real(pr) :: rcut, rcutsq
    type(NeighborListInfo) :: nlist
  contains
    procedure :: init
    procedure :: nve_run
  end type mtk_object

  interface
    module subroutine nve_run(mtk,n_steps)
      class(mtk_object), intent(inout) :: mtk
      integer, intent(in), optional :: n_steps
    end subroutine nve_run
  end interface

  !** Temperature for initialization 
  real(pr) :: Temperature

  !** Respa
  integer :: respa_steps=1
  integer, dimension(6) :: respa=1
  real(PR), dimension(6) :: respa_factor=1._PR

  !** Print Log file
  integer  :: PrintFrequency
  logical  :: PrintLog=.true.

  public :: mtk_object

contains

  subroutine init(mtk,input_file)
    class(mtk_object), intent(inout) :: mtk
    character(len=*), intent(in) :: input_file

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0, p1, p2
    logical :: is_found
    character(len=lstrlen) :: tag
    character(len=:), allocatable :: string, forcefield_file, config_file
    integer :: i, j, k, n_entries, iseed
    integer, dimension(:), allocatable :: pair,stringlength
    integer :: atm
    integer :: sim_unit
    integer :: max_buf
    integer :: ierr

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(input_file))
    call json%get_core(jCore)
    call json%get(p0)

    tag="Forcefield file"
    call jCore%get(p0,tag,forcefield_file,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)

    tag="Config file"
    call jCore%get(p0,tag,config_file,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)

    tag="Cutoff distance"
    call jCore%get(p0,tag,mtk%rcut,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)
    mtk%rcutsq=mtk%rcut**2

    tag="Neighbor list skin"
    call jCore%get(p0,tag,mtk%nlist%neigh_skin,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)
    mtk%nlist%rskin=mtk%rcut+mtk%nlist%neigh_skin
    mtk%nlist%rskinsq=mtk%nlist%rskin**2

    tag="Number of timesteps"
    call jCore%get(p0,tag,mtk%NSteps,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)

    tag="Timestep"
    call jCore%get(p0,tag,mtk%TimeStep,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)

    block
      integer, dimension(:), allocatable :: loop_factor, level

      tag="respa"
      call jCore%get(p0,tag,p1,is_found)
      if(is_found)then
        tag="loop factors"
        call jCore%get(p1,tag,loop_factor,is_found)
        if(.not. is_found)call InputFileError(tag,input_file)
        respa_steps=product(loop_factor)

        tag="levels"
        call jCore%get(p1,tag,level,is_found)
        if(.not. is_found)call InputFileError(tag,input_file)
        do i=1,6
          do j=1,level(i)-1
            respa(i)=respa(i)*loop_factor(j)
          end do
        end do
        respa_factor=real(respa,pr)/real(respa_steps,pr)
      end if
    end block

    tag="Temperature"
    call jCore%get(p0,tag,Temperature,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)

    tag="Print frequency"
    call jCore%get(p0,tag,PrintFrequency,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)

    tag="Random number seed"
    call jCore%get(p0,tag,iseed,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)
    call SetRandomNumberSeed(iseed)

    call json%destroy()

    !** Forcefield
    call ReadForcefield(forcefield_file)

    !** Initialize Configuration
    call mtk%config%read_config(config_file,mtk%box,special_bond,SpecialBondList)
    call mtk%config%generate_velocities(Temperature,mtk%eKin)

call setup_mpi_domain(mtk%config%NumberOfAtoms,mtk%box,mtk%nlist%rskin,mtk%nlist%neigh_skin)
call distribute_particles(mtk%config,mtk%box,mtk%nlist%rskin,max_buf)
allocate(mtk%ax(max_buf,6), mtk%ay(max_buf,6), mtk%az(max_buf,6))
    !** Set Ewald parameters (after MPI distribution so local_buf = max_buf is known)
    call Initialize_spme4(mtk%box,mtk%rcut,max_buf)
call ghost_exchange(mtk%config,mtk%box,mtk%nlist%rskin)
call build_atom_index_map(mtk%config)

    associate(config=>mtk%config, ax=>mtk%ax, ay=>mtk%ay, az=>mtk%az, ePot=>mtk%ePot, &
      box=>mtk%box, nlist=>mtk%nlist, rcut=>mtk%rcut, rcutsq=>mtk%rcutsq)

    !-----------------------------------------------------------------------------------------------------
    !** Compute initial potential energy and forces
    !-----------------------------------------------------------------------------------------------------
    !** Bonded Forces
    call Forces_bond(config,box,ax(:,1),ay(:,1),az(:,1),ePot(1))
    call Forces_angle(config,box,ax(:,2),ay(:,2),az(:,2),ePot(2))
    call Forces_dihedral(config,box,ax(:,3),ay(:,3),az(:,3),ePot(3))
    call Forces_improper(config,box,ax(:,4),ay(:,4),az(:,4),ePot(4))

    !** Non-bonded Forces: steric + van der Waals + short_range ewald
    call nlist%init(config,box,rcut)
    call Forces_pair(config,box,rcutsq,nlist,ax(:,5),ay(:,5),az(:,5),ePot(5))

    !** Non-bonded Forces: long_range ewald using spme
    call Forces_spme4(config,box,ax(:,6),ay(:,6),az(:,6),ePot(6))

    !-----------------------------------------------------------------------------------------------------
    !** Print initial energies to screen and log file
    !-----------------------------------------------------------------------------------------------------
    call MPI_Allreduce(MPI_IN_PLACE, mtk%ePot(1:5), 5, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)
    if(myrank==0)then
      open(newunit=sim_unit,file='sim.log',action='write')
      write(sim_unit,'(i10,8f12.4)')0,mtk%ePot*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr, mtk%eKin*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr, (sum(mtk%ePot)+mtk%eKin)*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr
      write(output_unit,'(i10,8f12.4)')0,mtk%ePot*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr, mtk%eKin*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr, (sum(mtk%ePot)+mtk%eKin)*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr
      close(sim_unit)
    end if

    end associate

  end subroutine init

end module mtk_class
