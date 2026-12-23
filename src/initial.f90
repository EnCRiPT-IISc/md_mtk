submodule(mtk_class) initial
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use mpi_f08, only: MPI_Allreduce, MPI_DOUBLE_PRECISION, MPI_SUM
  use json_module, only: json_file, json_core, json_value
  use consts, only: lstrlen, TO_KCAL
  use random, only: SetRandomNumberSeed
  use utils, only: InputFileError
  use forcefield, only: ReadForcefield, Mass, SW2_rcut_max, ThreeBody_rcut
  implicit none

contains
  module subroutine mtk_init(mtk,input_file,MPI_Communicator)
    class(mtk_object), intent(inout) :: mtk
    character(len=*), intent(in) :: input_file
    type(MPI_Comm), intent(in) :: MPI_Communicator

    real(pr), dimension(:), allocatable :: rx_g, ry_g, rz_g
    real(pr), dimension(:), allocatable :: vx_g, vy_g, vz_g
    real(dp) :: pe(6), ke
    character(len=:), allocatable :: forcefield_file, config_file
    integer :: sim_unit, ierr

    !** Read mtk input file
    call mtk%read_input(input_file,forcefield_file,config_file)
    mtk%config_file = config_file

    !** Forcefield
    call ReadForcefield(forcefield_file)

    !** Configuration
    !** read positions, bonded atoms list and special bond list
    call mtk%read_config(config_file,rx_g,ry_g,rz_g)
    !** rigid molecules: check, make whole and place on their templates
    call mtk%rigid_init(rx_g,ry_g,rz_g)
    call build_bonded_list(config_file,mtk%NumberOfAtoms,nlist%nexcl,nlist%excl)

    !** Set up domain decomposition
    call mtk%setup_mpi_domain(MPI_Communicator)
    call mtk%rigid_report
    call mtk%distribute_particles(rx_g,ry_g,rz_g)
    call mtk%set_bonded_ghost_range(rx_g,ry_g,rz_g)
    call mtk%ghost_exchange
    call mtk%build_atom_index_map
    call mtk%build_rigid_local
    call mtk%check_bonded_ghosts

    !** sw2 pairs and three-body styles: the lists must reach their cutoffs
    if(mtk%rcut < real(SW2_rcut_max,pr)*(1._pr-1.e-6_pr))then
      if(myrank == 0)write(error_unit,'(a,f8.4,a)') &
        ' pair_style sw2: "Cutoff distance" must be at least ',SW2_rcut_max,' A (1.8 times the largest sigma)'
      call MPI_Abort(MPI_Communicator,1,ierr)
    end if
    if(mtk%rcut < real(maxval(ThreeBody_rcut),pr)*(1._pr-1.e-6_pr))then
      if(myrank == 0)write(error_unit,'(a,f8.4,a)') &
        ' "Three-body potential": "Cutoff distance" must be at least ',maxval(ThreeBody_rcut), &
        ' A (1.8 sigma for sw3, R+D for tersoff)'
      call MPI_Abort(MPI_Communicator,1,ierr)
    end if

    !** Initialize neighbor list
    call nlist%init(mtk)

    !** Initialize Ewald parameters and SPME 
    call Initialize_spme4(mtk%box,mtk%rcut,mtk%neigh_skin)

    !** velocities
    allocate(vx_g(mtk%NumberOfAtoms), vy_g(mtk%NumberOfAtoms), vz_g(mtk%NumberOfAtoms))
    if(myrank==0)then
      call mtk%generate_velocities(vx_g,vy_g,vz_g)
      call mtk%zero_linear_momentum(vx_g,vy_g,vz_g)
      !** rigid molecules: velocities consistent with the constraints
      call mtk%rigid_start_velocities(rx_g,ry_g,rz_g,vx_g,vy_g,vz_g)
    end if
    call mtk%scatter_velocities(MPI_Communicator,vx_g,vy_g,vz_g)

    !-----------------------------------------------------------------------------------------------------
    !** Compute initial energy and forces
    !-----------------------------------------------------------------------------------------------------
    !** zero the accelerations
    mtk%ax=0._dp
    mtk%ay=0._dp
    mtk%az=0._dp
    
    !** Bonded Forces
    call mtk%compute_forces_bond
    call mtk%compute_forces_angle
    call mtk%compute_forces_dihedral
    call mtk%compute_forces_improper
    !** Non-bonded Forces: steric + van der Waals + short_range ewald
    call mtk%compute_forces_nonbonded
    !** Non-bonded Forces: long_range ewald using spme
    if(mtk%kspace)call mtk%compute_forces_spme4

    if(PrintLog)then
      open(newunit=sim_unit,file=LogFile,action='write')
      !** Potential Energy
      call MPI_Allreduce(mtk%ePot(1:5), pe(1:5),5, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)
      pe(6)=mtk%ePot(6)

      !** Kinetic Energy
      call mtk%compute_kinetic_energy
      call MPI_Allreduce(mtk%eKin, ke, 1, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)

      if(myrank==0)then
        write(sim_unit,'(i10,8f12.4)')0,pe*TO_KCAL, ke*TO_KCAL, (sum(pe)+ke)*TO_KCAL
        write(output_unit,'(i10,8f12.4)')0,pe*TO_KCAL, ke*TO_KCAL, (sum(pe)+ke)*TO_KCAL
      end if
      close(sim_unit)
    end if

  end subroutine mtk_init

  module subroutine read_input(mtk,input_file,forcefield_file,config_file)
    class(mtk_object), intent(inout) :: mtk
    character(len=*), intent(in) :: input_file
    character(len=:), intent(out), allocatable :: forcefield_file
    character(len=:), intent(out), allocatable :: config_file

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0, p1
    logical :: is_found
    character(len=lstrlen) :: tag
    integer :: i, j, k, iseed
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
    !** the log file is named after the configuration file, without its folder and
    !** without the extension .json; it is written in the folder of the run
    i=index(config_file,'/',back=.true.)+1
    j=len_trim(config_file)
    if(j-i >= 5)then
      if(config_file(j-4:j) == '.json')j=j-5
    end if
    LogFile='sim.'//config_file(i:j)//'.log'

    tag="Cutoff distance"
    call jCore%get(p0,tag,mtk%rcut,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)
    mtk%rcutsq=mtk%rcut**2

    tag="MDF distance"
    call jCore%get(p0,tag,mtk%r_mdf,is_found)
    if(.not. is_found)mtk%r_mdf=mtk%rcut

    tag="Neighbor list skin"
    call jCore%get(p0,tag,mtk%neigh_skin,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)

    tag="Timestep"
    call jCore%get(p0,tag,mtk%TimeStep,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)

    tag="Number of timesteps"
    call jCore%get(p0,tag,mtk%NSteps,is_found)
    if(.not. is_found)mtk%NSteps=0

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
    !** a print frequency of zero switches the energy log off
    if(PrintFrequency <= 0)PrintLog=.false.

    tag="Random number seed"
    call jCore%get(p0,tag,iseed,is_found)
    if(.not. is_found)call InputFileError(tag,input_file)
    call SetRandomNumberSeed(iseed)

    tag="kspace"
    call jCore%get(p0,tag,mtk%kspace,is_found)
    if(.not. is_found)mtk%kspace=.true.

    call json%destroy()

  end subroutine read_input

  !=============================================================================================================
  module subroutine read_config(mtk,config_file,rx_g,ry_g,rz_g)
    class(mtk_object), intent(inout) :: mtk
    character(len=*), intent(in) :: config_file
    real(pr), dimension(:), intent(out), allocatable :: rx_g, ry_g, rz_g

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0
    logical :: is_found
    character(len=lstrlen) :: tag
    integer :: i, m

    real(pr), dimension(:), allocatable :: r_vec 
    real(pr), dimension(:,:), allocatable :: r_mat
    integer, dimension(:), allocatable :: i_vec

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(config_file))
    call json%get_core(jCore)
    call json%get(p0)

    tag="Box length"
    call jCore%get(p0,tag,mtk%box,is_found)
    if(.not. is_found)call InputFileError(tag,config_file)
    mtk%box_start=mtk%box
    mtk%boxinv=1._pr/mtk%box
    mtk%boxh=0.5_pr*mtk%box
    mtk%vol=mtk%box**3

    tag="Positions"
    call jCore%get(p0,tag,r_vec,is_found)
    if(.not. is_found)call InputFileError(tag,config_file)
    mtk%NumberOfAtoms=size(r_vec)/4
    mtk%density=real(mtk%NumberOfAtoms,pr)/mtk%vol
    r_mat=reshape(r_vec,(/4,mtk%NumberOfAtoms/))
    !** allocate memory to arrays
    allocate(mtk%AtomType(mtk%NumberOfAtoms))
    allocate(mtk%AtomId_g, mtk%local_index, mtk%ghost_index, mold=mtk%AtomType)
    allocate(rx_g(mtk%NumberOfAtoms), ry_g(mtk%NumberOfAtoms), rz_g(mtk%NumberOfAtoms))

    do i=1,mtk%NumberOfAtoms
      mtk%AtomType(i)=nint(r_mat(1,i))
      mtk%AtomId_g(i)=i
      rx_g(i)=r_mat(2,i)
      ry_g(i)=r_mat(3,i)
      rz_g(i)=r_mat(4,i)
      rx_g(i)=rx_g(i)-mtk%box*anint(rx_g(i)*mtk%boxinv)
      ry_g(i)=ry_g(i)-mtk%box*anint(ry_g(i)*mtk%boxinv)
      rz_g(i)=rz_g(i)-mtk%box*anint(rz_g(i)*mtk%boxinv)
    end do

    !** Rigid three-site water molecules: records of (template, O, H1, H2)
    allocate(rigid_of(mtk%NumberOfAtoms))
    rigid_of=0
    nrigid=0
    tag="Rigid waters"
    call jCore%get(p0,tag,i_vec,is_found)
    if(is_found)then
      if(mod(size(i_vec),4) /= 0)error stop '"Rigid waters": expected records of 4 integers (template, O, H1, H2)'
      nrigid=size(i_vec)/4
      allocate(rigid_atoms(3,nrigid), rigid_tmpl(nrigid))
      do m=1,nrigid
        rigid_tmpl(m)=i_vec(4*m-3)
        rigid_atoms(:,m)=i_vec(4*m-2:4*m)
        if(any(rigid_atoms(:,m) < 1) .or. any(rigid_atoms(:,m) > mtk%NumberOfAtoms))then
          write(*,'(a,i0,a)')' ERROR: "Rigid waters" record ',m,': atom number out of range'
          error stop
        end if
        if(any(rigid_of(rigid_atoms(:,m)) /= 0) .or. rigid_atoms(1,m) == rigid_atoms(2,m) .or. &
           rigid_atoms(1,m) == rigid_atoms(3,m) .or. rigid_atoms(2,m) == rigid_atoms(3,m))then
          write(*,'(a,i0,a)')' ERROR: "Rigid waters" record ',m,': an atom appears more than once'
          error stop
        end if
        rigid_of(rigid_atoms(:,m))=m
      end do
    end if
    call json%destroy()
    
  end subroutine read_config

  module subroutine write_config(mtk, filename)
    class(mtk_object), intent(inout) :: mtk
    character(len=*), intent(in), optional :: filename

    real(pr), dimension(:), allocatable :: rx_g, ry_g, rz_g
    integer, dimension(:), allocatable :: bonds_v, angles_v, dihedrals_v, impropers_v, rigid_v
    character(len=:), allocatable :: output_file
    logical :: has_bonds, has_angles, has_dihedrals, has_impropers, has_rigid, more
    integer :: i, funit, idx, n
    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0
    logical :: is_found
    character(len=lstrlen) :: tag

    !** gather positions to rank 0 (collective — all ranks participate)
    call mtk%gather_positions(CART_COMM, rx_g, ry_g, rz_g)

    if (myrank == 0) then
      !** determine output filename
      if (present(filename)) then
        output_file = filename
      else
        idx = index(mtk%config_file, '.json', back=.true.)
        if (idx > 0) then
          output_file = mtk%config_file(1:idx-1) // '_final.json'
        else
          output_file = trim(mtk%config_file) // '_final.json'
        end if
      end if

      !** read bonded sections from original config (unchanged by integrator)
      call json%initialize(case_sensitive_keys=.false.)
      call json%load_file(trim(mtk%config_file))
      call json%get_core(jCore)
      call json%get(p0)

      tag = 'Bonds'
      call jCore%get(p0, tag, bonds_v, is_found)
      has_bonds = is_found .and. allocated(bonds_v)
      if (has_bonds) has_bonds = size(bonds_v) > 0

      tag = 'Angles'
      call jCore%get(p0, tag, angles_v, is_found)
      has_angles = is_found .and. allocated(angles_v)
      if (has_angles) has_angles = size(angles_v) > 0

      tag = 'Dihedrals'
      call jCore%get(p0, tag, dihedrals_v, is_found)
      has_dihedrals = is_found .and. allocated(dihedrals_v)
      if (has_dihedrals) has_dihedrals = size(dihedrals_v) > 0

      tag = 'Impropers'
      call jCore%get(p0, tag, impropers_v, is_found)
      has_impropers = is_found .and. allocated(impropers_v)
      if (has_impropers) has_impropers = size(impropers_v) > 0

      call json%destroy()

      !** write output file
      open(newunit=funit, file=output_file, action='write')
      write(funit,'(a)') '{'
      write(funit,'(a,f16.6,a)') '"Box length"  :           ', mtk%box, ','
      write(funit,'(a)') '"Positions"   :   ['

      !** rigid waters (4 integers per entry: template, O, H1, H2), from the lists read
      !** at start-up. With them the file can be used as the config of a new run.
      has_rigid = nrigid > 0
      if (has_rigid) then
        allocate(rigid_v(4*nrigid))
        do i = 1, nrigid
          rigid_v(4*i-3) = rigid_tmpl(i)
          rigid_v(4*i-2:4*i) = rigid_atoms(:,i)
        end do
      end if

      more = has_bonds .or. has_angles .or. has_dihedrals .or. has_impropers .or. has_rigid
      do i = 1, mtk%NumberOfAtoms - 1
        write(funit,'(3x,i2,a,3(f16.6,a))') &
          mtk%AtomType(i), ',', rx_g(i), ',', ry_g(i), ',', rz_g(i), ','
      end do
      n = mtk%NumberOfAtoms
      if (more) then
        write(funit,'(3x,i2,a,3(f16.6,a))') &
          mtk%AtomType(n), ',', rx_g(n), ',', ry_g(n), ',', rz_g(n), '],'
      else
        write(funit,'(3x,i2,a,3(f16.6,a))') &
          mtk%AtomType(n), ',', rx_g(n), ',', ry_g(n), ',', rz_g(n), ']'
      end if

      !** integer sections, one entry per line; the last argument says whether another
      !** section follows
      if (has_bonds)     call write_section('Bonds', bonds_v, 3, has_angles .or. has_dihedrals .or. has_impropers .or. has_rigid)
      if (has_angles)    call write_section('Angles', angles_v, 4, has_dihedrals .or. has_impropers .or. has_rigid)
      if (has_dihedrals) call write_section('Dihedrals', dihedrals_v, 5, has_impropers .or. has_rigid)
      if (has_impropers) call write_section('Impropers', impropers_v, 5, has_rigid)
      if (has_rigid)     call write_section('Rigid waters', rigid_v, 4, .false.)

      write(funit,'(a)') '}'
      close(funit)
    end if

    deallocate(rx_g, ry_g, rz_g)

  contains

    !** Writes "name" : [ ... ] with width integers per line
    subroutine write_section(name, v, width, more_follow)
      character(len=*), intent(in) :: name
      integer, dimension(:), intent(in) :: v
      integer, intent(in) :: width
      logical, intent(in) :: more_follow
      integer :: k, m, nrec

      write(funit,'(3a)') '"', name, '"   :   ['
      nrec = size(v) / width
      do k = 1, nrec
        if (k < nrec) then
          write(funit,'(3x,*(i7,a))') (v(width*(k-1)+m), ',', m = 1, width)
        else if (more_follow) then
          write(funit,'(3x,*(i7,a))') (v(width*(k-1)+m), ',', m = 1, width-1), v(width*k), '],'
        else
          write(funit,'(3x,*(i7,a))') (v(width*(k-1)+m), ',', m = 1, width-1), v(width*k), ']'
        end if
      end do
    end subroutine write_section

  end subroutine write_config

end submodule initial
