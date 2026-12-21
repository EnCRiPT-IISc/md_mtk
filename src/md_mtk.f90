module md_mtk
  !*************************************************************************************
  !** Public interface of the MD-MTK library. A driver program needs only this module  **
  !** (md_mtk.mod) and the library:                                                    **
  !**                                                                                   **
  !**     use md_mtk                                                                    **
  !**     type(md_system) :: sys                                                        **
  !**     call sys%init('input.json', MPI_COMM_WORLD)                                   **
  !**                                                                                   **
  !** The declarations below use no other module of the library; the implementation    **
  !** is in the submodule at the end of this file. Besides the type md_system, the     **
  !** module makes public all the constants of consts.inc (kinds PR, DP; mathematical  **
  !** and physical constants; unit conversion factors).                                **
  !**                                                                                   **
  !** Units: energies in kcal/mol, lengths in Angstrom, temperature in K.               **
  !** Every routine is to be called on all ranks, except where marked "rank 0".         **
  !** Only one md_system can exist in a process: the library keeps its state           **
  !** (decomposition, neighbor lists, force field) in module variables.                 **
  !*************************************************************************************
  use, intrinsic :: iso_fortran_env, only: SP=>real32, DP=>real64, int64, int32, int16, int8
  use mpi_f08, only: MPI_Comm
  implicit none
  public
  private :: MPI_Comm
  private :: md_init, md_run, md_energy, md_new_velocities, md_save_state, md_restore_state
  private :: md_positions, md_set_positions, md_write_config, md_natoms, md_natom_types, md_box_length
  private :: md_random_number, md_atoms, md_neighbors, md_cutoff, md_type_name, md_type_index
  private :: md_set_box, md_molecules, md_box_limits

  !** the same constants as in the module consts: PR is the kind of positions and
  !** velocities, DP the kind of energies
  include 'consts.inc'

  type :: md_system
    private
    logical :: ready=.false.
  contains
    procedure :: init           => md_init
    procedure :: run            => md_run
    procedure :: energy         => md_energy
    procedure :: new_velocities => md_new_velocities
    procedure :: save_state     => md_save_state
    procedure :: restore_state  => md_restore_state
    procedure :: positions      => md_positions
    procedure :: set_positions  => md_set_positions
    procedure :: set_box        => md_set_box
    procedure :: molecules      => md_molecules
    procedure :: box_limits     => md_box_limits
    procedure :: atoms          => md_atoms
    procedure :: neighbors      => md_neighbors
    procedure :: cutoff         => md_cutoff
    procedure :: write_config   => md_write_config
    procedure :: natoms         => md_natoms
    procedure :: natom_types    => md_natom_types
    procedure :: type_name      => md_type_name
    procedure :: type_index     => md_type_index
    procedure :: box_length     => md_box_length
    procedure :: random_number  => md_random_number
  end type md_system

  interface
    !** Reads the input files named in input_file, sets up the domain decomposition,
    !** the forces and the starting velocities.
    module subroutine md_init(sys,input_file,comm)
      class(md_system), intent(inout) :: sys
      character(len=*), intent(in) :: input_file
      type(MPI_Comm), intent(in) :: comm
    end subroutine md_init

    !** Advances nsteps NVE steps (default: the number of steps in the input file).
    module subroutine md_run(sys,nsteps)
      class(md_system), intent(inout) :: sys
      integer, intent(in), optional :: nsteps
    end subroutine md_run

    !** Total potential and kinetic energy; the same values on every rank.
    module subroutine md_energy(sys,pe,ke)
      class(md_system), intent(inout) :: sys
      real(dp), intent(out) :: pe, ke
    end subroutine md_energy

    !** Draws new velocities from the Maxwell-Boltzmann distribution at the current
    !** temperature (not rescaled, net momentum not removed), removes the components
    !** along the bonds of rigid molecules, and gives each rank its atoms' velocities.
    !** temperature (K), if present, first replaces the library's temperature (at
    !** start-up the one of the input file). The change is permanent: later calls
    !** without the argument use the new value. Give the same value on all ranks.
    module subroutine md_new_velocities(sys,temperature)
      class(md_system), intent(inout) :: sys
      real(pr), intent(in), optional :: temperature
    end subroutine md_new_velocities

    !** Stores the current configuration (positions, box length, forces, potential
    !** energy; not the velocities) inside the library. A later save replaces it.
    module subroutine md_save_state(sys)
      class(md_system), intent(inout) :: sys
    end subroutine md_save_state

    !** Returns to the configuration stored by the last save_state, and to its box
    !** length if set_box has changed it since.
    module subroutine md_restore_state(sys)
      class(md_system), intent(inout) :: sys
    end subroutine md_restore_state

    !** Positions of all atoms, indexed by atom ID. x, y, z must have natoms() elements.
    !** They are filled on rank 0 only and left untouched on the other ranks.
    !** Coordinates are not wrapped into the box, and the atoms of a flexible molecule
    !** can be separated by a box length: use the minimum image.
    module subroutine md_positions(sys,x,y,z)
      class(md_system), intent(inout) :: sys
      real(pr), dimension(:), intent(inout) :: x, y, z
    end subroutine md_positions

    !** Replaces the positions of all atoms. x, y, z are indexed by atom ID and must
    !** have natoms() elements; they are read on rank 0 only. The positions can be
    !** anywhere: atoms are wrapped into the box and given to the rank that owns them.
    !** Rigid molecules are made whole and put exactly on their template (abort if an
    !** atom has to move more than 0.5 A for that). Forces and potential energy are
    !** recomputed, so energy() and run() can follow directly.
    !** The velocities stay with their atoms; those of rigid molecules lose their
    !** components along the bonds. A state stored by save_state is not changed.
    module subroutine md_set_positions(sys,x,y,z)
      class(md_system), intent(inout) :: sys
      real(pr), dimension(:), intent(in) :: x, y, z
    end subroutine md_set_positions

    !** Changes the box length to box (A) and replaces the positions of all atoms, for a
    !** volume move of a Monte Carlo simulation. The box stays cubic and centred on the
    !** origin. x, y, z are as in set_positions: the caller scales the positions itself,
    !** in the way its move requires (for example molecule by molecule). Everything that
    !** depends on the box is set up again, and forces and potential energy are
    !** recomputed, so energy() and run() can follow directly.
    !** Give the same box on all ranks. It may not differ by more than 5% from the box
    !** length of the config file: the buffers and the SPME mesh were sized for that one
    !** (the mesh is kept, so that the energy is a smooth function of the box length).
    !** A state stored by save_state is not changed; restore_state returns to its box.
    module subroutine md_set_box(sys,box,x,y,z)
      class(md_system), intent(inout) :: sys
      real(pr), intent(in) :: box
      real(pr), dimension(:), intent(in) :: x, y, z
    end subroutine md_set_box

    !** Smallest and largest box length (A) that set_box accepts: 5% on either side of
    !** the box length of the config file. A driver that proposes box lengths should
    !** check them against these limits and end its run in good order (write_config)
    !** when one is outside: set_box aborts the program for such a box. The limits do
    !** not change during a run; the same on all ranks.
    module subroutine md_box_limits(sys,box_min,box_max)
      class(md_system), intent(in) :: sys
      real(pr), intent(out) :: box_min, box_max
    end subroutine md_box_limits

    !** Molecule of every atom: mol(i) is the number of the molecule of atom i (atom ID);
    !** mol must have natoms() elements and is filled on every rank. Atoms joined by a
    !** chain of "Bonds" of the config file, and the atoms of one of its "Rigid waters",
    !** form a molecule; an atom without bonds is a molecule of its own. The molecules
    !** are numbered from 1 in the order of their atom with the lowest ID. n_mol, if
    !** present, is their number. They do not change during a run.
    module subroutine md_molecules(sys,mol,n_mol)
      class(md_system), intent(in) :: sys
      integer, dimension(:), intent(out) :: mol
      integer, intent(out), optional :: n_mol
    end subroutine md_molecules

    !** Global ID and type of all atoms; both arrays must have natoms() elements and
    !** are filled on every rank. They do not change during a run.
    !** ids(i) is the ID of the i-th atom of the config file. The arrays of positions
    !** and set_positions are indexed by this ID: atom ids(i) is at x(ids(i)).
    !** types(i) is that atom's type, an index from 1 to natom_types() into the atom
    !** types of the force field.
    module subroutine md_atoms(sys,ids,types)
      class(md_system), intent(in) :: sys
      integer, dimension(:), intent(out) :: ids, types
    end subroutine md_atoms

    !** Neighbors of every atom within the distance rmax (A), for structural analysis
    !** in the driver: coordination numbers, Steinhardt order parameters, ...
    !** The arrays are allocated by the routine and filled on rank 0 only (on the other
    !** ranks every atom has zero neighbors). They are indexed by atom ID, like the
    !** arrays of positions:
    !**   first(i) .. first(i+1)-1   the entries of atom i; first has natoms()+1 elements
    !**   list(k)                    ID of the neighbor
    !**   dx(k), dy(k), dz(k)        vector from atom i to that neighbor (nearest image)
    !** The list is full: if j is a neighbor of i, i is a neighbor of j. Bonded partners
    !** are included; the list depends only on distances, not on the force field.
    !** center_type, neighbor_type: list only atoms of the types in center_type, and as
    !** their neighbors only atoms of the types in neighbor_type; atoms of other types
    !** then have zero neighbors. Each is one type number (1 .. natom_types()) or a
    !** rank-1 array of them, e.g. center_type=1 or center_type=[1,3]. Without them all
    !** types are taken.
    !** rmax must not exceed the pair cutoff (cutoff()): beyond it the ranks do not
    !** hold all the atoms needed.
    module subroutine md_neighbors(sys,rmax,first,list,dx,dy,dz,center_type,neighbor_type)
      class(md_system), intent(inout) :: sys
      real(pr), intent(in) :: rmax
      integer, dimension(:), intent(out), allocatable :: first, list
      real(pr), dimension(:), intent(out), allocatable :: dx, dy, dz
      integer, intent(in), optional :: center_type(..), neighbor_type(..)
    end subroutine md_neighbors

    !** Cutoff distance of the pair forces (A), the largest rmax neighbors accepts
    module function md_cutoff(sys) result(rcut)
      class(md_system), intent(in) :: sys
      real(pr) :: rcut
    end function md_cutoff

    !** Writes the configuration (default file name: as chosen by the library).
    module subroutine md_write_config(sys,filename)
      class(md_system), intent(inout) :: sys
      character(len=*), intent(in), optional :: filename
    end subroutine md_write_config

    module function md_natoms(sys) result(n)
      class(md_system), intent(in) :: sys
      integer :: n
    end function md_natoms

    !** Number of atom types in the force field (NumberOfAtomTypes)
    module function md_natom_types(sys) result(n)
      class(md_system), intent(in) :: sys
      integer :: n
    end function md_natom_types

    !** Name of atom type itype (1 .. natom_types()), as given in "Atom type" of the
    !** force-field file, without trailing blanks. Available on all ranks.
    module function md_type_name(sys,itype) result(name)
      class(md_system), intent(in) :: sys
      integer, intent(in) :: itype
      character(len=:), allocatable :: name
    end function md_type_name

    !** Number of the atom type called name (the inverse of type_name); 0 if the force
    !** field has no type of that name. The comparison is case-sensitive and ignores
    !** leading and trailing blanks.
    module function md_type_index(sys,name) result(itype)
      class(md_system), intent(in) :: sys
      character(len=*), intent(in) :: name
      integer :: itype
    end function md_type_index

    !** Edge of the cubic box
    module function md_box_length(sys) result(box)
      class(md_system), intent(in) :: sys
      real(pr) :: box
    end function md_box_length

    !** Uniform random number in [0,1) from the library's generator (each rank has its
    !** own stream; for a decision shared by all ranks, call on rank 0 and broadcast).
    module function md_random_number(sys) result(r)
      class(md_system), intent(in) :: sys
      real(pr) :: r
    end function md_random_number
  end interface

end module md_mtk

!=======================================================================================
submodule(md_mtk) md_mtk_impl
  !** MPI_Comm comes from the parent module; importing it again here makes gfortran
  !** report a clash
  use mpi_f08, only: MPI_Comm_rank, MPI_Abort
  !** the constants come from the parent module (consts.inc)
  use forcefield, only: NumberOfAtomTypes, ff_name=>Name
  use random, only: RandomNumber
  !** renamed: Fortran is not case sensitive, and md_new_velocities has a dummy
  !** argument called temperature
  use mtk_class, only: mtk_object, mtk_snapshot, mtk_temperature=>Temperature
  implicit none

  !** the one system of this process
  type(mtk_object), save   :: mtk
  type(mtk_snapshot), save :: snap
  logical, save :: in_use=.false., have_snap=.false.
  type(MPI_Comm), save :: world
  integer, save :: myrank=0
  !** global work arrays (natoms)
  real(pr), dimension(:), allocatable, save :: rx, ry, rz, vx, vy, vz

contains

  subroutine stop_with(sys,routine,message)
    class(md_system), intent(in) :: sys
    character(len=*), intent(in) :: routine
    character(len=*), intent(in), optional :: message
    integer :: ierr
    if(present(message))then
      write(0,'(4a)')' md_mtk error in ',routine,': ',message
    else if(.not. sys%ready)then
      write(0,'(3a)')' md_mtk error in ',routine,': init has not been called for this md_system'
    else
      return
    end if
    call MPI_Abort(world,1,ierr)
  end subroutine stop_with

  module subroutine md_init(sys,input_file,comm)
    class(md_system), intent(inout) :: sys
    character(len=*), intent(in) :: input_file
    type(MPI_Comm), intent(in) :: comm
    integer :: ierr

    world=comm
    if(in_use)call stop_with(sys,'init','only one md_system can exist in a process')
    in_use=.true.
    call MPI_Comm_rank(comm,myrank,ierr)
    call mtk%init(input_file,comm)
    allocate(vx(mtk%NumberOfAtoms),vy(mtk%NumberOfAtoms),vz(mtk%NumberOfAtoms))
    sys%ready=.true.
  end subroutine md_init

  module subroutine md_run(sys,nsteps)
    class(md_system), intent(inout) :: sys
    integer, intent(in), optional :: nsteps
    call stop_with(sys,'run')
    call mtk%nve_run(nsteps)
  end subroutine md_run

  module subroutine md_energy(sys,pe,ke)
    class(md_system), intent(inout) :: sys
    real(dp), intent(out) :: pe, ke
    real(dp) :: pe_all(6), ke_int
    call stop_with(sys,'energy')
    call mtk%get_energy(pe_all,ke_int)
    pe=sum(pe_all)*TO_KCAL
    ke=ke_int*TO_KCAL
  end subroutine md_energy

  module subroutine md_new_velocities(sys,temperature)
    class(md_system), intent(inout) :: sys
    real(pr), intent(in), optional :: temperature
    call stop_with(sys,'new_velocities')
    if(present(temperature))then
      if(temperature < 0._pr)call stop_with(sys,'new_velocities','temperature must not be negative')
      !** the module variable of mtk_class, used by generate_velocities
      mtk_temperature=temperature
    end if
    !** the constraint projection needs the current positions
    call mtk%gather_positions(world,rx,ry,rz)
    if(myrank == 0)then
      call mtk%generate_velocities(vx,vy,vz)
      call mtk%constrain_velocities(rx,ry,rz,vx,vy,vz)
    end if
    call mtk%scatter_velocities(world,vx,vy,vz)
  end subroutine md_new_velocities

  module subroutine md_save_state(sys)
    class(md_system), intent(inout) :: sys
    call stop_with(sys,'save_state')
    if(.not. have_snap)then
      call mtk%init_snapshot(snap)
      have_snap=.true.
    end if
    call mtk%save_snapshot(snap)
  end subroutine md_save_state

  module subroutine md_restore_state(sys)
    class(md_system), intent(inout) :: sys
    call stop_with(sys,'restore_state')
    if(.not. have_snap)call stop_with(sys,'restore_state','no state has been saved')
    call mtk%restore_snapshot(snap)
  end subroutine md_restore_state

  module subroutine md_positions(sys,x,y,z)
    class(md_system), intent(inout) :: sys
    real(pr), dimension(:), intent(inout) :: x, y, z
    integer :: n
    call stop_with(sys,'positions')
    n=mtk%NumberOfAtoms
    if(size(x) < n .or. size(y) < n .or. size(z) < n) &
      call stop_with(sys,'positions','x, y, z must have natoms() elements')
    call mtk%gather_positions(world,rx,ry,rz)
    if(myrank == 0)then
      x(1:n)=rx(1:n)
      y(1:n)=ry(1:n)
      z(1:n)=rz(1:n)
    end if
  end subroutine md_positions

  module subroutine md_set_positions(sys,x,y,z)
    class(md_system), intent(inout) :: sys
    real(pr), dimension(:), intent(in) :: x, y, z
    integer :: n
    call stop_with(sys,'set_positions')
    n=mtk%NumberOfAtoms
    if(.not. allocated(rx))allocate(rx(n),ry(n),rz(n))
    if(myrank == 0)then
      if(size(x) < n .or. size(y) < n .or. size(z) < n) &
        call stop_with(sys,'set_positions','x, y, z must have natoms() elements')
      rx(1:n)=x(1:n)
      ry(1:n)=y(1:n)
      rz(1:n)=z(1:n)
    end if
    call mtk%scatter_positions(world,rx,ry,rz)
  end subroutine md_set_positions

  module subroutine md_set_box(sys,box,x,y,z)
    class(md_system), intent(inout) :: sys
    real(pr), intent(in) :: box
    real(pr), dimension(:), intent(in) :: x, y, z
    integer :: n
    call stop_with(sys,'set_box')
    if(box <= 0._pr)call stop_with(sys,'set_box','box must be positive')
    n=mtk%NumberOfAtoms
    if(.not. allocated(rx))allocate(rx(n),ry(n),rz(n))
    if(myrank == 0)then
      if(size(x) < n .or. size(y) < n .or. size(z) < n) &
        call stop_with(sys,'set_box','x, y, z must have natoms() elements')
      rx(1:n)=x(1:n)
      ry(1:n)=y(1:n)
      rz(1:n)=z(1:n)
    end if
    !** the box first: scatter_positions wraps the atoms into it and gives each rank
    !** the atoms of its sub-domain
    call mtk%set_box(box)
    call mtk%scatter_positions(world,rx,ry,rz)
  end subroutine md_set_box

  module subroutine md_box_limits(sys,box_min,box_max)
    class(md_system), intent(in) :: sys
    real(pr), intent(out) :: box_min, box_max
    call stop_with(sys,'box_limits')
    call mtk%box_range(box_min,box_max)
  end subroutine md_box_limits

  module subroutine md_molecules(sys,mol,n_mol)
    class(md_system), intent(in) :: sys
    integer, dimension(:), intent(out) :: mol
    integer, intent(out), optional :: n_mol
    integer :: n
    call stop_with(sys,'molecules')
    if(size(mol) < mtk%NumberOfAtoms)call stop_with(sys,'molecules','mol must have natoms() elements')
    call mtk%molecules(mol(1:mtk%NumberOfAtoms),n)
    if(present(n_mol))n_mol=n
  end subroutine md_molecules

  module subroutine md_atoms(sys,ids,types)
    class(md_system), intent(in) :: sys
    integer, dimension(:), intent(out) :: ids, types
    integer :: n
    call stop_with(sys,'atoms')
    n=mtk%NumberOfAtoms
    if(size(ids) < n .or. size(types) < n) &
      call stop_with(sys,'atoms','ids and types must have natoms() elements')
    ids(1:n)=mtk%AtomId_g(1:n)
    types(1:n)=mtk%AtomType(1:n)
  end subroutine md_atoms

  module subroutine md_neighbors(sys,rmax,first,list,dx,dy,dz,center_type,neighbor_type)
    class(md_system), intent(inout) :: sys
    real(pr), intent(in) :: rmax
    integer, dimension(:), intent(out), allocatable :: first, list
    real(pr), dimension(:), intent(out), allocatable :: dx, dy, dz
    integer, intent(in), optional :: center_type(..), neighbor_type(..)
    logical :: cmask(NumberOfAtomTypes), nmask(NumberOfAtomTypes), ok
    call stop_with(sys,'neighbors')
    if(rmax <= 0._pr .or. rmax > mtk%rcut) &
      call stop_with(sys,'neighbors','rmax must be positive and not larger than the pair cutoff')
    ok=.true.
    call type_mask(center_type,cmask,ok)
    call type_mask(neighbor_type,nmask,ok)
    if(.not. ok)call stop_with(sys,'neighbors', &
      'center_type and neighbor_type must be type numbers between 1 and natom_types(), or rank-1 arrays of them')
    call mtk%gather_neighbors(rmax,cmask,nmask,first,list,dx,dy,dz)
  contains
    !** mask(t) is true for the types named in types (a scalar or a rank-1 array);
    !** all true if types is absent. ok is set to false for a type out of range.
    subroutine type_mask(types,mask,ok)
      integer, intent(in), optional :: types(..)
      logical, dimension(:), intent(out) :: mask
      logical, intent(inout) :: ok
      integer :: k
      if(.not. present(types))then
        mask=.true.
        return
      end if
      mask=.false.
      select rank(types)
      rank(0)
        if(types < 1 .or. types > size(mask))then
          ok=.false.
        else
          mask(types)=.true.
        end if
      rank(1)
        !** whole-array expressions only: gfortran 15 gives an assumed-rank dummy a
        !** lower bound of 0 for some actual arguments, so types(k) is not safe
        if(any(types < 1 .or. types > size(mask)))ok=.false.
        do k=1,size(mask)
          mask(k)=any(types == k)
        end do
      rank default
        ok=.false.
      end select
    end subroutine type_mask
  end subroutine md_neighbors

  module function md_cutoff(sys) result(rcut)
    class(md_system), intent(in) :: sys
    real(pr) :: rcut
    call stop_with(sys,'cutoff')
    rcut=mtk%rcut
  end function md_cutoff

  module subroutine md_write_config(sys,filename)
    class(md_system), intent(inout) :: sys
    character(len=*), intent(in), optional :: filename
    call stop_with(sys,'write_config')
    call mtk%write_config(filename)
  end subroutine md_write_config

  module function md_natoms(sys) result(n)
    class(md_system), intent(in) :: sys
    integer :: n
    call stop_with(sys,'natoms')
    n=mtk%NumberOfAtoms
  end function md_natoms

  module function md_natom_types(sys) result(n)
    class(md_system), intent(in) :: sys
    integer :: n
    call stop_with(sys,'natom_types')
    n=NumberOfAtomTypes
  end function md_natom_types

  module function md_type_name(sys,itype) result(name)
    class(md_system), intent(in) :: sys
    integer, intent(in) :: itype
    character(len=:), allocatable :: name
    call stop_with(sys,'type_name')
    if(itype < 1 .or. itype > NumberOfAtomTypes) &
      call stop_with(sys,'type_name','itype must be between 1 and natom_types()')
    name=trim(adjustl(ff_name(itype)))
  end function md_type_name

  module function md_type_index(sys,name) result(itype)
    class(md_system), intent(in) :: sys
    character(len=*), intent(in) :: name
    integer :: itype
    integer :: k
    call stop_with(sys,'type_index')
    itype=0
    do k=1,NumberOfAtomTypes
      if(trim(adjustl(ff_name(k))) == trim(adjustl(name)))then
        itype=k
        exit
      end if
    end do
  end function md_type_index

  module function md_box_length(sys) result(box)
    class(md_system), intent(in) :: sys
    real(pr) :: box
    call stop_with(sys,'box_length')
    box=mtk%box
  end function md_box_length

  module function md_random_number(sys) result(r)
    class(md_system), intent(in) :: sys
    real(pr) :: r
    call stop_with(sys,'random_number')
    r=RandomNumber()
  end function md_random_number

end submodule md_mtk_impl
