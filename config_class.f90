module config_class
  use consts, only: pr, dp, lstrlen, MOLAR_GAS_CONSTANT
  use random, only: GaussianRandomNumber
  use utils, only: InputFileError
  use forcefield, only: Bond, Angle, Dihedral, Improper, Mass
  use json_module, only: json_file, json_core, json_value
  implicit none
  private

  type :: config_object
    !** global variables
    integer :: NumberOfAtoms
    integer, dimension(:), allocatable :: AtomType
    integer, dimension(:), allocatable :: AtomId_g
    real(pr), dimension(:), allocatable :: rx_g, ry_g, rz_g  !** Position
    real(pr), dimension(:), allocatable :: vx_g, vy_g, vz_g  !** Velocity

    !** local variables (specific to a rank)
    integer :: nlocal, nghosts
    integer, dimension(:), allocatable :: AtomId, local_index, ghost_index
    real(pr), dimension(:), allocatable :: rx, ry, rz  !** Position
    real(pr), dimension(:), allocatable :: vx, vy, vz  !** Velocity
  contains
    procedure :: read_config
    procedure :: generate_velocities
    procedure :: compute_kinetic_energy
  end type config_object

  public :: config_object

contains
  !=============================================================================================================
  subroutine read_config(config,config_file,box,special_bond,SpecialBondList)
    class(config_object), intent(inout) :: config
    character(len=*), intent(in) :: config_file
    real(pr), intent(out) :: box
    logical, dimension(:,:), intent(out), allocatable :: special_bond
    integer, dimension(:,:), intent(out), allocatable :: SpecialBondList

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0, p1, p2
    logical :: is_found
    character(len=lstrlen) :: tag
    integer :: i, j, k

    integer :: NumberOfBonds, NumberOfAngles, NumberOfDihedrals, NumberOfImpropers, NumberOfSpecialBonds
    real(pr), dimension(:), allocatable :: r_vec 
    real(pr), dimension(:,:), allocatable :: r_mat
    integer, dimension(:), allocatable :: i_vec 
    integer, dimension(:,:), allocatable :: i_mat

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(config_file))
    call json%get_core(jCore)
    call json%get(p0)

    tag="Box length"
    call jCore%get(p0,tag,box,is_found)
    if(.not. is_found)call InputFileError(tag,config_file)

    tag="Positions"
    call jCore%get(p0,tag,r_vec,is_found)
    if(.not. is_found)call InputFileError(tag,config_file)
    config%NumberOfAtoms=size(r_vec)/4
    r_mat=reshape(r_vec,(/4,config%NumberOfAtoms/))
    !** allocate memory to arrays
    allocate(config%AtomType(config%NumberOfAtoms))
    allocate(config%AtomId_g, config%local_index, config%ghost_index, mold=config%AtomType)
    allocate(config%rx_g(config%NumberOfAtoms))
    allocate(config%ry_g, config%rz_g, config%vx_g, config%vy_g, config%vz_g, mold=config%rx_g)

    associate(NumberOfAtoms=>config%NumberOfAtoms, rx=>config%rx_g, ry=>config%ry_g, rz=>config%rz_g, &
      AtomId=>config%AtomId_g, AtomType=>config%AtomType)

    do i=1,NumberOfAtoms
      AtomType(i)=nint(r_mat(1,i))
      AtomId(i)=i
      rx(i)=r_mat(2,i)
      ry(i)=r_mat(3,i)
      rz(i)=r_mat(4,i)
    end do
    
    allocate(special_bond(NumberOfAtoms,NumberOfAtoms))
    special_bond=.false.

    tag="Bonds"
    call jCore%get(p0,tag,i_vec,is_found)
    if(is_found)then
      NumberOfBonds=size(i_vec)/3
      i_mat=reshape(i_vec,(/3,NumberOfBonds/))
      do k=1,size(Bond)
        Bond(k)%Total=count(i_mat(1,:)==k)
        allocate(Bond(k)%AtomNumber(2,Bond(k)%Total))
        j=0
        do i=1,NumberOfBonds
          if(i_mat(1,i)==k)then
            j=j+1
            Bond(k)%AtomNumber(:,j)=i_mat(2:3,i)
            special_bond(i_mat(2,i),i_mat(3,i))=.true.
            special_bond(i_mat(3,i),i_mat(2,i))=.true.
          end if
        end do
      end do
    end if

    tag="Angles"
    call jCore%get(p0,tag,i_vec,is_found)
    if(is_found)then
      NumberOfAngles=size(i_vec)/4
      i_mat=reshape(i_vec,(/4,NumberOfAngles/))
      do k=1,size(Angle)
        Angle(k)%Total=count(i_mat(1,:)==k)
        allocate(Angle(k)%AtomNumber(3,Angle(k)%Total))
        j=0
        do i=1,NumberOfAngles
          if(i_mat(1,i)==k)then
            j=j+1
            Angle(k)%AtomNumber(:,j)=i_mat(2:4,i)
            special_bond(i_mat(2,i),i_mat(4,i))=.true.
            special_bond(i_mat(4,i),i_mat(2,i))=.true.
          end if
        end do
      end do
    end if

    tag="Dihedrals"
    call jCore%get(p0,tag,i_vec,is_found)
    if(is_found)then
      NumberOfDihedrals=size(i_vec)/5
      i_mat=reshape(i_vec,(/5,NumberOfDihedrals/))
      do k=1,size(Dihedral)
        Dihedral(k)%Total=count(i_mat(1,:)==k)
        allocate(Dihedral(k)%AtomNumber(4,Dihedral(k)%Total))
        j=0
        do i=1,NumberOfDihedrals
          if(i_mat(1,i)==k)then
            j=j+1
            Dihedral(k)%AtomNumber(:,j)=i_mat(2:5,i)
            special_bond(i_mat(2,i),i_mat(5,i))=.true.
            special_bond(i_mat(5,i),i_mat(2,i))=.true.
          end if
        end do
      end do
    end if

    tag="Impropers"
    call jCore%get(p0,tag,i_vec,is_found)
    if(is_found)then
      NumberOfImpropers=size(i_vec)/5
      i_mat=reshape(i_vec,(/5,NumberOfImpropers/))
      do k=1,size(Improper)
        Improper(k)%Total=count(i_mat(1,:)==k)
        allocate(Improper(k)%AtomNumber(4,Improper(k)%Total))
        j=0
        do i=1,NumberOfImpropers
          if(i_mat(1,i)==k)then
            j=j+1
            Improper(k)%AtomNumber(:,j)=i_mat(2:5,i)
          end if
        end do
      end do
    end if

    call json%destroy()

    NumberOfSpecialBonds=count(special_bond)/2
    allocate(SpecialBondList(2,NumberOfSpecialBonds))
    k=0
    do i=1,NumberOfAtoms-1
      do j=i+1,NumberOfAtoms
        if(special_bond(i,j))then
          k=k+1
          SpecialBondList(:,k)=(/i, j/)
        end if
      end do
    end do

    end associate

  end subroutine read_config

  subroutine compute_kinetic_energy(config,eKin)
    class(config_object), intent(in) :: config
    real(dp), intent(out) :: eKin

    integer :: atype, atm

    !** Compute Kinetic Energy and Linear Momentum
    eKin=0._dp
    do atm=1,config%nlocal
      atype=config%AtomType(config%AtomId(atm))
      eKin=eKin+0.5_dp*Mass(atype)*(config%vx(atm)**2+config%vy(atm)**2+config%vz(atm)**2)
    end do
  end subroutine compute_kinetic_energy

  subroutine generate_velocities(config,Temperature,eKin)
    class(config_object), intent(inout) :: config
    real(pr), intent(in) :: Temperature
    real(dp), intent(out) :: eKin

    real(pr) :: mx, my, mz
    real(pr) :: sigma, vf
    integer :: atype, atm

    associate(vx=>config%vx_g, vy=>config%vy_g, vz=>config%vz_g, NumberOfAtoms=>config%NumberOfAtoms, &
      AtomType=>config%AtomType, AtomId=>config%AtomId_g)

    !** Generate Velocities and compute Momentum
    vf = 1.0e-7_8*MOLAR_GAS_CONSTANT*Temperature    ! LAMMPS units [real units, g A^2 * fs^-2 mol^-1]
    mx=0._pr
    my=0._pr
    mz=0._pr
    do atm=1,NumberOfAtoms
      atype=AtomType(AtomId(atm))
      sigma=sqrt(vf/Mass(atype))
      vx(atm)=sigma*GaussianRandomNumber()
      vy(atm)=sigma*GaussianRandomNumber()
      vz(atm)=sigma*GaussianRandomNumber()
      !** Momentum
      mx=mx+Mass(atype)*vx(atm)
      my=my+Mass(atype)*vy(atm)
      mz=mz+Mass(atype)*vz(atm)
    end do

    !** Zero the Linear Momentum and compute Kinetic Energy
    mx=mx/real(NumberOfAtoms,pr)
    my=my/real(NumberOfAtoms,pr)
    mz=mz/real(NumberOfAtoms,pr)
    eKin=0._dp
    do atm=1,NumberOfAtoms
      atype=AtomType(AtomId(atm))
      vx(atm)=vx(atm)-mx/Mass(atype)
      vy(atm)=vy(atm)-my/Mass(atype)
      vz(atm)=vz(atm)-mz/Mass(atype)
      eKin=eKin+0.5_dp*Mass(atype)*(vx(atm)**2+vy(atm)**2+vz(atm)**2)
    end do

    end associate

  end subroutine generate_velocities
end module config_class

