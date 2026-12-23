module mtk_class
  !** Only the handle type is imported here. Open MPI's mpi_f08 also exports
  !** iso_c_binding names, which would reach every submodule through this module and
  !** clash (in gfortran) with the ones the forces submodule imports itself.
  !** Each submodule has its own 'use mpi_f08'.
  use mpi_f08, only: MPI_Comm
  use consts, only: pr, dp
  use random, only: RandomNumber
  implicit none
  public
  save
  
  !============================================================================================================
  type :: mtk_object
    private
    !** global variables
    integer, public :: NumberOfAtoms
    !** type and ID of every atom, in the order of the config file; the same on all
    !** ranks (public: read by the library interface, md_mtk)
    integer, dimension(:), allocatable, public :: AtomType
    integer, dimension(:), allocatable, public :: AtomId_g

    !** local variables (specific to a rank)
    integer :: nlocal, nghosts
    integer, dimension(:), allocatable :: AtomId, local_index, ghost_index
    real(pr), dimension(:), allocatable :: rx, ry, rz  !** Position
    real(pr), dimension(:), allocatable :: vx, vy, vz  !** Velocity
    real(dp), dimension(:,:), allocatable :: ax, ay, az  !** Acceleration
    real(dp) :: ePot(6), eKin  !** Potential and Kinetic Energy

    character(len=:), allocatable :: config_file

    !** box dimensions
    real(pr), public :: box
    real(pr) :: boxinv, boxh
    !** box length of the config file: the buffers and the SPME mesh are sized for it,
    !** so set_box accepts only box lengths close to it
    real(pr) :: box_start
    real(pr) :: vol, density
    !** cutoff radius
    real(pr), public :: rcut
    real(pr) :: rcutsq
    !** Mie, Davenport, Fernanado (MDF) inner cutoff
    real(pr) :: r_mdf
    !** neighbor list skin
    real(pr) :: neigh_skin
    !** kspace
    logical :: kspace=.true.

    real(pr) :: TimeStep
    integer  :: NSteps
  contains
    procedure :: init=>mtk_init
    procedure :: nve_run
    procedure :: write_config
    procedure :: generate_velocities
    procedure :: scatter_velocities
    procedure :: scatter_positions
    procedure :: set_box
    procedure :: box_range
    procedure :: molecules=>mtk_molecules
    procedure :: gather_positions
    procedure :: gather_neighbors
    procedure :: constrain_velocities
    procedure :: get_energy
    procedure :: init_snapshot
    procedure :: save_snapshot
    procedure :: restore_snapshot
    procedure, private :: read_input
    procedure, private :: read_config
    procedure, private :: zero_linear_momentum
    procedure, private :: compute_kinetic_energy
    procedure, private :: setup_mpi_domain
    procedure, private :: distribute_particles
    procedure, private :: ghost_exchange
    procedure, private :: migrate_particles
    procedure, private :: ghost_update
    procedure, private :: ghost_force_reverse
    procedure, private :: build_atom_index_map
    procedure, private :: ghost_update_bonded
    procedure, private :: set_bonded_ghost_range
    procedure, private :: check_bonded_ghosts
    procedure, private :: rigid_init
    procedure, private :: rigid_place
    procedure, private :: rigid_report
    procedure, private :: build_rigid_local
    procedure, private :: settle_positions
    procedure, private :: settle_velocities
    procedure, private :: rigid_start_velocities
    procedure, private :: compute_forces_nonbonded
    procedure, private :: compute_forces_pair
    procedure, private :: compute_forces_threebody
    procedure, private :: compute_forces_spme4
    procedure, private :: compute_forces_bond
    procedure, private :: compute_forces_angle
    procedure, private :: compute_forces_dihedral
    procedure, private :: compute_forces_improper
  end type mtk_object

  !============================================================================================================
  type :: mtk_snapshot
    !** configuration
    integer :: nlocal
    integer, dimension(:), allocatable :: AtomId
    real(pr), dimension(:), allocatable :: rx, ry, rz  !** Position
    !** accelerations (same kind as in mtk_object, so that a restore is exact)
    real(dp), dimension(:,:), allocatable :: ax, ay, az  !** Acceleration
    real(dp) :: ePot(6)  !** Potential Energy
    !** box length of the saved configuration
    real(pr) :: box
    !** displacement of each local atom since the last neighbor-list build
    real(pr), dimension(:), allocatable :: dx, dy, dz
  end type mtk_snapshot

  !============================================================================================================
  !** Verlet Neighbor List
  type :: neighbor_list
    private
    !** cell list
    integer :: ncells
    real(pr) :: cell
    !** atoms sorted by cell (x fastest): cell c holds sorted slots cstart(c)+1..cstart(c+1)
    integer, allocatable :: cstart(:), cfill(:), ccell(:), cidx(:)
    real(pr), allocatable :: cx(:), cy(:), cz(:)

    real(pr) :: neigh_skin, rskin, rskinsq
    integer, dimension(:), allocatable :: Total_lj,Total_buck,Total_lj_mdf,Total_buck_mdf,Total_coul,Total_sw2,Total_3b
    integer, dimension(:,:), allocatable :: list_lj,list_buck,list_lj_mdf,list_buck_mdf,list_coul,list_sw2,list_3b
    real(pr), dimension(:), allocatable :: dx,dy,dz

    !** Pairs excluded from the neighbor lists (1-2, 1-3 and 1-4 bonded partners), by
    !** global atom ID: atom g is excluded from excl(1:nexcl(g),g), sorted ascending
    integer, dimension(:), allocatable :: nexcl
    integer, dimension(:,:), allocatable :: excl
  contains
    procedure, private :: init=>nlist_init
    procedure, private :: set_cells=>nlist_set_cells
    procedure, private :: create=>nlist_create
    procedure, private :: update=>nlist_update
  end type neighbor_list

  !============================================================================================================
  !** Interfaces of the procedures defined in the submodules, grouped by the file that
  !** holds the body of each procedure, in the order in which they appear in that file.
  interface
    !----------------------------------------------------------------------------------------------------
    ! initial.f90
    !----------------------------------------------------------------------------------------------------
    module subroutine mtk_init(mtk,input_file,MPI_Communicator)
      class(mtk_object), intent(inout) :: mtk
      character(len=*), intent(in) :: input_file
      type(MPI_Comm), intent(in) :: MPI_Communicator
    end subroutine mtk_init

    module subroutine read_input(mtk,input_file,forcefield_file,config_file)
      class(mtk_object), intent(inout) :: mtk
      character(len=*), intent(in) :: input_file
      character(len=:), intent(out), allocatable :: forcefield_file
      character(len=:), intent(out), allocatable :: config_file
    end subroutine read_input

    module subroutine read_config(mtk,config_file,rx_g,ry_g,rz_g)
      class(mtk_object), intent(inout) :: mtk
      character(len=*), intent(in) :: config_file
      real(pr), dimension(:), intent(out), allocatable :: rx_g, ry_g, rz_g
    end subroutine read_config

    module subroutine write_config(mtk, filename)
      class(mtk_object), intent(inout) :: mtk
      character(len=*), intent(in), optional :: filename
    end subroutine write_config

    !----------------------------------------------------------------------------------------------------
    ! integrate.f90
    !----------------------------------------------------------------------------------------------------
    module subroutine nve_run(mtk,n_steps)
      class(mtk_object), intent(inout) :: mtk
      integer, intent(in), optional :: n_steps
    end subroutine nve_run

    !----------------------------------------------------------------------------------------------------
    ! velocity.f90
    !----------------------------------------------------------------------------------------------------
    module subroutine generate_velocities(mtk,vx,vy,vz)
      class(mtk_object), intent(inout) :: mtk
      real(pr), dimension(:), intent(out) :: vx, vy, vz
    end subroutine generate_velocities

    module subroutine zero_linear_momentum(mtk,vx,vy,vz)
      class(mtk_object), intent(inout) :: mtk
      real(pr), dimension(:), intent(inout) :: vx, vy, vz
    end subroutine zero_linear_momentum

    module subroutine compute_kinetic_energy(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_kinetic_energy

    !----------------------------------------------------------------------------------------------------
    ! snapshot_class.f90
    !----------------------------------------------------------------------------------------------------
    module subroutine init_snapshot(mtk,snapshot)
      class(mtk_object), intent(in) :: mtk
      type(mtk_snapshot), intent(out) :: snapshot
    end subroutine init_snapshot

    module subroutine save_snapshot(mtk,snapshot)
      class(mtk_object), intent(in) :: mtk
      type(mtk_snapshot), intent(inout) :: snapshot
    end subroutine save_snapshot

    module subroutine restore_snapshot(mtk,snapshot)
      class(mtk_object), intent(inout) :: mtk
      type(mtk_snapshot), intent(in) :: snapshot
    end subroutine restore_snapshot

    !----------------------------------------------------------------------------------------------------
    ! mpi_domain.f90
    !----------------------------------------------------------------------------------------------------
    module subroutine setup_mpi_domain(mtk,MPI_Communicator)
      class(mtk_object), intent(inout) :: mtk
      type(MPI_Comm), intent(in) :: MPI_Communicator
    end subroutine setup_mpi_domain

    module subroutine set_box(mtk,box)
      class(mtk_object), intent(inout) :: mtk
      real(pr), intent(in) :: box
    end subroutine set_box

    module subroutine box_range(mtk,box_min,box_max)
      class(mtk_object), intent(in) :: mtk
      real(pr), intent(out) :: box_min, box_max
    end subroutine box_range

    module subroutine distribute_particles(mtk,rx_g,ry_g,rz_g)
      class(mtk_object), intent(inout) :: mtk
      real(pr), dimension(:), intent(in) :: rx_g, ry_g, rz_g
    end subroutine distribute_particles

    module subroutine ghost_exchange(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine ghost_exchange

    module subroutine migrate_particles(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine migrate_particles

    module subroutine ghost_force_reverse(mtk,fx,fy,fz)
      class(mtk_object), intent(inout) :: mtk
      real(dp), dimension(:), intent(inout) :: fx, fy, fz
    end subroutine ghost_force_reverse

    module subroutine ghost_update(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine ghost_update

    module subroutine ghost_update_bonded(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine ghost_update_bonded

    module subroutine build_atom_index_map(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine build_atom_index_map

    module subroutine scatter_velocities(mtk,MPI_Communicator,vx_g,vy_g,vz_g)
      class(mtk_object), intent(inout) :: mtk
      type(MPI_Comm), intent(in) :: MPI_Communicator
      real(pr), dimension(:), intent(inout) :: vx_g, vy_g, vz_g
    end subroutine scatter_velocities

    module subroutine scatter_positions(mtk,MPI_Communicator,rx_g,ry_g,rz_g)
      class(mtk_object), intent(inout) :: mtk
      type(MPI_Comm), intent(in) :: MPI_Communicator
      real(pr), dimension(:), intent(inout) :: rx_g, ry_g, rz_g
    end subroutine scatter_positions

    module subroutine gather_positions(mtk,MPI_Communicator,rx_g,ry_g,rz_g)
      class(mtk_object), intent(inout) :: mtk
      type(MPI_Comm), intent(in) :: MPI_Communicator
      real(pr), dimension(:), intent(out), allocatable :: rx_g, ry_g, rz_g
    end subroutine gather_positions

    module subroutine gather_neighbors(mtk,rmax,cmask,nmask,first,list,dx,dy,dz)
      class(mtk_object), intent(in) :: mtk
      real(pr), intent(in) :: rmax
      logical, dimension(:), intent(in) :: cmask, nmask
      integer, dimension(:), intent(out), allocatable :: first, list
      real(pr), dimension(:), intent(out), allocatable :: dx, dy, dz
    end subroutine gather_neighbors

    !----------------------------------------------------------------------------------------------------
    ! settle.f90
    !----------------------------------------------------------------------------------------------------
    module subroutine rigid_init(mtk,rx_g,ry_g,rz_g)
      class(mtk_object), intent(in) :: mtk
      real(pr), dimension(:), intent(inout) :: rx_g, ry_g, rz_g
    end subroutine rigid_init

    module subroutine rigid_place(mtk,rx_g,ry_g,rz_g,dev,dmax)
      class(mtk_object), intent(in) :: mtk
      real(pr), dimension(:), intent(inout) :: rx_g, ry_g, rz_g
      real(dp), intent(out) :: dev
      real(pr), intent(out) :: dmax
    end subroutine rigid_place

    module subroutine rigid_report(mtk)
      class(mtk_object), intent(in) :: mtk
    end subroutine rigid_report

    module subroutine build_rigid_local(mtk)
      class(mtk_object), intent(in) :: mtk
    end subroutine build_rigid_local

    module subroutine settle_positions(mtk,rx_old,ry_old,rz_old,dt_in)
      class(mtk_object), intent(inout) :: mtk
      real(pr), dimension(:), intent(in) :: rx_old, ry_old, rz_old
      real(pr), intent(in) :: dt_in
    end subroutine settle_positions

    module subroutine settle_velocities(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine settle_velocities

    module subroutine constrain_velocities(mtk,rx_g,ry_g,rz_g,vx_g,vy_g,vz_g)
      class(mtk_object), intent(in) :: mtk
      real(pr), dimension(:), intent(in) :: rx_g, ry_g, rz_g
      real(pr), dimension(:), intent(inout) :: vx_g, vy_g, vz_g
    end subroutine constrain_velocities

    module subroutine rigid_start_velocities(mtk,rx_g,ry_g,rz_g,vx_g,vy_g,vz_g)
      class(mtk_object), intent(in) :: mtk
      real(pr), dimension(:), intent(in) :: rx_g, ry_g, rz_g
      real(pr), dimension(:), intent(inout) :: vx_g, vy_g, vz_g
    end subroutine rigid_start_velocities

    !----------------------------------------------------------------------------------------------------
    ! forces.f90
    !----------------------------------------------------------------------------------------------------
    module subroutine set_bonded_ghost_range(mtk,rx_g,ry_g,rz_g,quiet)
      class(mtk_object), intent(in) :: mtk
      real(pr), dimension(:), intent(in) :: rx_g, ry_g, rz_g
      logical, intent(in), optional :: quiet
    end subroutine set_bonded_ghost_range

    module subroutine check_bonded_ghosts(mtk)
      class(mtk_object), intent(in) :: mtk
    end subroutine check_bonded_ghosts

    module subroutine build_bonded_list(config_file,n_atoms,nexcl,excl)
      character(len=*), intent(in) :: config_file
      integer, intent(in) :: n_atoms
      integer, dimension(:), allocatable, intent(out) :: nexcl
      integer, dimension(:,:), allocatable, intent(out) :: excl
    end subroutine build_bonded_list

    module subroutine Initialize_spme4(box,rcut,neigh_skin)
      implicit none
      real(pr), intent(in) :: box,rcut,neigh_skin
    end subroutine Initialize_spme4

    module subroutine spme_set_box(box,neigh_skin)
      implicit none
      real(pr), intent(in) :: box,neigh_skin
    end subroutine spme_set_box

    module subroutine mtk_molecules(mtk,mol,n_mol)
      class(mtk_object), intent(in) :: mtk
      integer, dimension(:), intent(out) :: mol
      integer, intent(out) :: n_mol
    end subroutine mtk_molecules

    module subroutine compute_forces_nonbonded(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_forces_nonbonded

    module subroutine compute_forces_pair(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_forces_pair

    module subroutine compute_forces_threebody(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_forces_threebody

    module subroutine compute_forces_spme4(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_forces_spme4

    module subroutine compute_forces_bond(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_forces_bond

    module subroutine compute_forces_angle(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_forces_angle

    module subroutine compute_forces_dihedral(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_forces_dihedral

    module subroutine compute_forces_improper(mtk)
      class(mtk_object), intent(inout) :: mtk
    end subroutine compute_forces_improper

    !----------------------------------------------------------------------------------------------------
    ! neigh_list.f90
    !----------------------------------------------------------------------------------------------------
    module subroutine nlist_init(nlist,mtk)
      class(neighbor_list), intent(inout) :: nlist
      type(mtk_object), intent(inout) :: mtk
    end subroutine nlist_init

    module subroutine nlist_set_cells(nlist,mtk)
      class(neighbor_list), intent(inout) :: nlist
      type(mtk_object), intent(in) :: mtk
    end subroutine nlist_set_cells

    module subroutine nlist_create(nlist,mtk)
      class(neighbor_list), intent(inout) :: nlist
      type(mtk_object), intent(inout) :: mtk
    end subroutine nlist_create

    module subroutine nlist_update(nlist,mtk)
      class(neighbor_list), intent(inout) :: nlist
      type(mtk_object), intent(inout) :: mtk
    end subroutine nlist_update
  end interface

  !============================================================================================================
  !** The procedures above are reached through the type-bound names (mtk%..., nlist%...)
  !** only; their specific names are not visible outside this module and its submodules.
  !** build_bonded_list and Initialize_spme4 take no object and are called directly.
  private :: mtk_init, read_input, read_config, write_config, nve_run, get_energy
  private :: generate_velocities, zero_linear_momentum, scatter_velocities, gather_positions
  private :: gather_neighbors
  private :: scatter_positions
  private :: compute_kinetic_energy, init_snapshot, save_snapshot, restore_snapshot
  private :: setup_mpi_domain, distribute_particles, ghost_exchange, migrate_particles
  private :: ghost_update, ghost_update_bonded, ghost_force_reverse, build_atom_index_map
  private :: set_bonded_ghost_range, check_bonded_ghosts
  private :: rigid_init, rigid_place, rigid_report, build_rigid_local
  private :: settle_positions, settle_velocities, rigid_start_velocities, constrain_velocities
  private :: build_bonded_list, Initialize_spme4, spme_set_box, mtk_molecules, set_box, box_range
  private :: compute_forces_nonbonded, compute_forces_pair, compute_forces_threebody, compute_forces_spme4, compute_forces_bond
  private :: compute_forces_angle, compute_forces_dihedral, compute_forces_improper
  private :: nlist_init, nlist_set_cells, nlist_create, nlist_update

  !============================================================================================================
  !** Neighbor List
  type(neighbor_list), private :: nlist

  !** Temperature (K) at which velocities are drawn: from the input file, replaced by
  !** md_new_velocities when it is given a temperature
  real(pr) :: Temperature

  !** Respa
  integer, private :: respa_steps=1
  integer, dimension(6), private :: respa=1
  real(PR), dimension(6), private :: respa_factor=1._PR

  !** Print Log file
  integer, private  :: PrintFrequency
  logical, private  :: PrintLog=.true.
  !** energy log: sim.<name>.log for the configuration file <name>.json (set in read_input)
  character(len=:), allocatable, private :: LogFile

  !** MPI variables
  integer, private :: myrank, nprocs
  type(MPI_Comm), private :: CART_COMM
  !** Bounds of this rank's sub-domain (set in setup_mpi_domain; also used by SPME)
  real(pr), dimension(3), private :: domlo, domhi
  !** Bonded-only ghost update: ghosts within rbond of the sub-domain are "fresh", i.e.
  !** their positions are refreshed on iterations where only bonded forces are computed.
  !** rbond is set by set_bonded_ghost_range; ghost_fresh is filled by ghost_exchange.
  real(pr), private :: rbond=huge(1._pr)
  logical, dimension(:), allocatable, private :: ghost_fresh

  !** Rigid three-site water molecules (SETTLE, see settle.f90). A rigid molecule is
  !** owned as a whole by the rank whose sub-domain contains its first atom (the oxygen).
  !**   rigid_atoms(1:3,m) : global IDs of O, H1, H2 of molecule m
  !**   rigid_tmpl(m)      : its "Rigid water" template in the forcefield file
  !**   rigid_of(gid)      : molecule that atom gid belongs to, 0 if none
  !**   rigid_dmax         : largest distance of an atom from the oxygen that owns it;
  !**                        the ghost shell and the SPME brick are widened by it
  !**   rigid_loc(1:3,n)   : local indices of the atoms of the n-th molecule on this
  !**                        rank, rigid_loc(4,n) its template (build_rigid_local)
  integer, private :: nrigid=0, nrigid_loc=0
  integer, dimension(:,:), allocatable, private :: rigid_atoms, rigid_loc
  integer, dimension(:), allocatable, private :: rigid_tmpl, rigid_of
  real(pr), private :: rigid_dmax=0._pr
  logical, private :: rigid_constrain=.true.

contains
  subroutine get_energy(mtk,pe,ke)
    use mpi_f08, only: MPI_Allreduce, MPI_DOUBLE_PRECISION, MPI_SUM
    class(mtk_object), intent(inout) :: mtk
    real(dp), intent(out) :: pe(6),ke

    integer :: ierr

    pe=0._dp
    ke=0._dp
    !** Potential Energy
    call MPI_Allreduce(mtk%ePot(1:5), pe(1:5),5, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)
    pe(6)=mtk%ePot(6)

    !** Kinetic Energy
    call mtk%compute_kinetic_energy
    call MPI_Allreduce(mtk%eKin, ke, 1, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)

  end subroutine get_energy

end module mtk_class
