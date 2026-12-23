submodule(mtk_class) forces
  use, intrinsic :: iso_c_binding, only: c_float, c_double, c_int, c_double_complex, c_size_t, c_ptr, c_f_pointer, c_int32_t, c_intptr_t
  !** named imports: Open MPI's mpi_f08 also exports iso_c_binding names (c_ptr, ...),
  !** which gfortran treats as different from the ones imported above
  use mpi_f08, only: MPI_Request, MPI_Allgather, MPI_Allreduce, MPI_Isend, MPI_Irecv, MPI_Waitall, &
    MPI_Abort, MPI_INTEGER, MPI_REAL, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_IN_PLACE, MPI_STATUSES_IGNORE
  use json_module, only: json_file, json_core, json_value
  use consts, only: lstrlen, PI, TWOPI, K_COULOMB, TO_KCAL
  use forcefield, only: MassInv, Charge, NumberOfAtomTypes,PairPotential, SW_bigA, SW_bigB, SW_acut, SW2_epsilon, SW2_sigma, SW_gamma, SW_costheta0, SW3, Tersoff, tersoff_param, has_threebody, BondPotential, AnglePotential, DihedralPotential, ImproperPotential
  use utils, only: CROSS_PRODUCT
  use fftw3_mod, only: fftw_mpi_init, fftw_mpi_local_size_3d_transposed, &
                       fftw_mpi_plan_dft_r2c_3d, fftw_mpi_plan_dft_c2r_3d, &
                       fftw_mpi_execute_dft_r2c, fftw_mpi_execute_dft_c2r, &
                       FFTW_MEASURE, FFTW_MPI_TRANSPOSED_OUT, FFTW_MPI_TRANSPOSED_IN, &
                       fftw_alloc_real, fftw_alloc_complex
  implicit none

  !** Ewald params
  real(pr) :: alpha, alpha_by_sqrt_pi, two_alpha_by_sqrt_pi
  integer :: Kf
  !** The charge grid is real, so the FFTs are real-to-complex and complex-to-real
  !** (half the work and half the data of complex transforms), and k-space is kept in
  !** FFTW's transposed layout, which saves one global transpose in each direction.
  !**   Q_slab(x,y,z)    : real grid, this rank's z-planes local_0_start+1..+local_n0.
  !**                      x has Kf+2 entries: Kf values and 2 of padding (FFTW r2c layout).
  !**   Qinv_slab(x,z,y) : its transform, x = 1..Kf/2+1 (the other half follows from
  !**                      symmetry), all z, this rank's y-planes local_1_start+1..+local_n1.
  !**   PSI, psi_wgt     : influence function in the layout of Qinv_slab, and the weight
  !**                      of each x index in sums over the full k-space (1 or 2).
  real(pr), dimension(:,:,:), allocatable :: PSI
  real(pr), dimension(:), allocatable :: psi_wgt
  type(c_ptr) :: Plan_f, Plan_b, pQ, pQinv
  integer(c_intptr_t) :: local_n0, local_0_start, local_n1, local_1_start
  real(c_double), pointer :: Q_slab(:,:,:)
  complex(c_double_complex), pointer :: Qinv_slab(:,:,:)
  !** Rank-1 view of Q_slab for indexed pack and unpack
  real(c_double), pointer :: Q_lin(:)

  !** Grid transfer between bricks and the FFT layout.
  !** Each rank holds a real-valued "brick": the part of the grid its own atoms touch
  !** (its sub-domain plus the B-spline stencil and an atom-drift margin). Only the
  !** overlap of a brick with another rank's FFT box is exchanged with that rank.
  !** The FFT layout enters only through the box each rank owns (fft_box in
  !** Initialize_spme4), so the transfer does not assume z-slabs.
  integer :: brick_lo(3)   ! lowest grid index of the brick per dimension (unwrapped, 0-based)
  integer :: brick_n(3)    ! brick extent per dimension (at most Kf)
  real(dp), allocatable :: Qbrick(:)   ! brick values, cell (i,j,k) at i+n1*((j-1)+n2*(k-1))
  !** Brick side: cells of this rank's brick that FFT rank s owns are
  !** b_idx(b_off(s)+1:b_off(s+1)) (linear indices into Qbrick); b_buf is the message buffer.
  !** The messages are single precision: the B-spline weights that fill and read the grid
  !** are single precision too, so nothing is lost, and the messages are half as long.
  integer, allocatable :: b_off(:), b_idx(:)
  real(pr), allocatable :: b_buf(:)
  !** FFT side: cells of rank r's brick that this rank owns are
  !** f_idx(f_off(r)+1:f_off(r+1)) (linear indices into Q_lin), in the same order.
  integer, allocatable :: f_off(:), f_idx(:)
  real(pr), allocatable :: f_buf(:)
  type(MPI_Request), allocatable :: xfer_req(:)
  integer, parameter :: TAG_SPREAD = 201, TAG_FIELD = 202

  !** Pair accelerations of local and ghost atoms (1:nlocal+nghosts), filled by the C
  !** kernels; see compute_forces_nonbonded
  real(dp), allocatable :: pair_ax(:), pair_ay(:), pair_az(:)
  !** table of the kernel forces_sw2_avx: for each pair of types A*epsilon, sigma, a*sigma and
  !** B*sigma**4, each as a single-precision value followed by the remainder of the
  !** double-precision value (see the kernel)
  real(pr), allocatable :: sw2_tab(:,:,:)
  logical :: sw2_scalar=.false.

  !** Pair kernels written in C; bodies in forces_avx.c
  interface
    subroutine forces_lj_avx(rx,ry,rz,box,rcutsq, &
        list,total,max_buf,ax,ay,az,ePot, &
        AtomType_a,AtomId_a,N, &
        eps_t,sigmasq_t,q1q2_t,massinv_a,ntype, &
        alpha_v,alpha_by_sqrt_pi_v) bind(c, name='forces_lj_avx_')
      use, intrinsic :: iso_c_binding, only: c_float, c_double, c_int
      real(c_float),  intent(in)  :: rx(*), ry(*), rz(*), box, rcutsq
      integer(c_int), intent(in)  :: list(*), total(*), max_buf
      real(c_double), intent(out) :: ax(*), ay(*), az(*), ePot
      integer(c_int), intent(in)  :: AtomType_a(*), AtomId_a(*), N
      real(c_float),  intent(in)  :: eps_t(*), sigmasq_t(*), q1q2_t(*)
      real(c_float),  intent(in)  :: massinv_a(*)
      integer(c_int), intent(in)  :: ntype
      real(c_float),  intent(in)  :: alpha_v, alpha_by_sqrt_pi_v
    end subroutine forces_lj_avx

    subroutine forces_lj_mdf_avx(rx,ry,rz,box,rcutsq, &
        list,total,max_buf,ax,ay,az,ePot, &
        AtomType_a,AtomId_a,N, &
        eps_t,sigmasq_t,q1q2_t,massinv_a,ntype, &
        alpha_v,alpha_by_sqrt_pi_v,r_mdf_v,rcut_v) bind(c, name='forces_lj_mdf_avx_')
      use, intrinsic :: iso_c_binding, only: c_float, c_double, c_int
      real(c_float),  intent(in)    :: rx(*), ry(*), rz(*), box, rcutsq
      integer(c_int), intent(in)    :: list(*), total(*), max_buf
      real(c_double), intent(inout) :: ax(*), ay(*), az(*), ePot
      integer(c_int), intent(in)    :: AtomType_a(*), AtomId_a(*), N
      real(c_float),  intent(in)    :: eps_t(*), sigmasq_t(*), q1q2_t(*)
      real(c_float),  intent(in)    :: massinv_a(*)
      integer(c_int), intent(in)    :: ntype
      real(c_float),  intent(in)    :: alpha_v, alpha_by_sqrt_pi_v, r_mdf_v, rcut_v
    end subroutine forces_lj_mdf_avx

    subroutine forces_buck_avx(rx,ry,rz,box,rcutsq, &
        list,total,max_buf,ax,ay,az,ePot, &
        AtomType_a,AtomId_a,N, &
        A_t,rho_t,C_t,q1q2_t,massinv_a,ntype, &
        alpha_v,alpha_by_sqrt_pi_v) bind(c, name='forces_buck_avx_')
      use, intrinsic :: iso_c_binding, only: c_float, c_double, c_int
      real(c_float),  intent(in)    :: rx(*), ry(*), rz(*), box, rcutsq
      integer(c_int), intent(in)    :: list(*), total(*), max_buf
      real(c_double), intent(inout) :: ax(*), ay(*), az(*), ePot
      integer(c_int), intent(in)    :: AtomType_a(*), AtomId_a(*), N
      real(c_float),  intent(in)    :: A_t(*), rho_t(*), C_t(*), q1q2_t(*)
      real(c_float),  intent(in)    :: massinv_a(*)
      integer(c_int), intent(in)    :: ntype
      real(c_float),  intent(in)    :: alpha_v, alpha_by_sqrt_pi_v
    end subroutine forces_buck_avx

    subroutine forces_sw2_avx(rx,ry,rz,list,total,max_buf,ax,ay,az,ePot, &
        AtomType_a,AtomId_a,N,tab,massinv_a,ntype,aguard) bind(c, name='forces_sw2_avx_')
      use, intrinsic :: iso_c_binding, only: c_float, c_double, c_int
      real(c_float),  intent(in)    :: rx(*), ry(*), rz(*)
      integer(c_int), intent(in)    :: list(*), total(*), max_buf
      real(c_double), intent(inout) :: ax(*), ay(*), az(*), ePot
      integer(c_int), intent(in)    :: AtomType_a(*), AtomId_a(*), N
      real(c_float),  intent(in)    :: tab(*), massinv_a(*)
      integer(c_int), intent(in)    :: ntype
      real(c_float),  intent(in)    :: aguard
    end subroutine forces_sw2_avx

    subroutine forces_buck_mdf_avx(rx,ry,rz,box,rcutsq, &
        list,total,max_buf,ax,ay,az,ePot, &
        AtomType_a,AtomId_a,N, &
        A_t,rho_t,C_t,q1q2_t,massinv_a,ntype, &
        alpha_v,alpha_by_sqrt_pi_v,r_mdf_v,rcut_v) bind(c, name='forces_buck_mdf_avx_')
      use, intrinsic :: iso_c_binding, only: c_float, c_double, c_int
      real(c_float),  intent(in)    :: rx(*), ry(*), rz(*), box, rcutsq
      integer(c_int), intent(in)    :: list(*), total(*), max_buf
      real(c_double), intent(inout) :: ax(*), ay(*), az(*), ePot
      integer(c_int), intent(in)    :: AtomType_a(*), AtomId_a(*), N
      real(c_float),  intent(in)    :: A_t(*), rho_t(*), C_t(*), q1q2_t(*)
      real(c_float),  intent(in)    :: massinv_a(*)
      integer(c_int), intent(in)    :: ntype
      real(c_float),  intent(in)    :: alpha_v, alpha_by_sqrt_pi_v, r_mdf_v, rcut_v
    end subroutine forces_buck_mdf_avx

    subroutine forces_coul_avx(rx,ry,rz,box,rcutsq, &
        list,total,max_buf,ax,ay,az,ePot, &
        AtomType_a,AtomId_a,N, &
        q1q2_t,massinv_a,ntype, &
        alpha_v,alpha_by_sqrt_pi_v) bind(c, name='forces_coul_avx_')
      use, intrinsic :: iso_c_binding, only: c_float, c_double, c_int
      real(c_float),  intent(in)    :: rx(*), ry(*), rz(*), box, rcutsq
      integer(c_int), intent(in)    :: list(*), total(*), max_buf
      real(c_double), intent(inout) :: ax(*), ay(*), az(*), ePot
      integer(c_int), intent(in)    :: AtomType_a(*), AtomId_a(*), N
      real(c_float),  intent(in)    :: q1q2_t(*)
      real(c_float),  intent(in)    :: massinv_a(*)
      integer(c_int), intent(in)    :: ntype
      real(c_float),  intent(in)    :: alpha_v, alpha_by_sqrt_pi_v
    end subroutine forces_coul_avx
  end interface

  type :: BondedAtomsList
    integer :: Total=0
    integer, dimension(:,:), allocatable :: AtomNumber
  end type BondedAtomsList

  type(BondedAtomsList), dimension(:), allocatable :: Bond, Angle, Dihedral, Improper
  integer, dimension(:,:), allocatable :: SpecialBondList

contains
  !=============================================================================================================
  !** Sets rbond, the depth of the ghost shell refreshed by ghost_update_bonded:
  !** the largest distance between two atoms of one bond, angle, dihedral or improper
  !** in the starting configuration, plus the neighbor skin as allowance for vibration.
  !** check_bonded_ghosts verifies at every rebuild that this was enough.
  !** quiet=.true. suppresses the printed line (calls after start-up).
  module subroutine set_bonded_ghost_range(mtk,rx_g,ry_g,rz_g,quiet)
    class(mtk_object), intent(in) :: mtk
    real(pr), dimension(:), intent(in) :: rx_g, ry_g, rz_g
    logical, intent(in), optional :: quiet

    real(pr) :: spansq
    logical :: report

    report=.true.
    if(present(quiet))report=.not. quiet

    spansq=0._pr
    if(allocated(Bond))call span(Bond)
    if(allocated(Angle))call span(Angle)
    if(allocated(Dihedral))call span(Dihedral)
    if(allocated(Improper))call span(Improper)
    rbond=sqrt(spansq)+mtk%neigh_skin
    if(myrank==0 .and. report)write(*,'(a,f8.3)')' Bonded ghost range (A):',rbond

  contains

    subroutine span(list)
      type(BondedAtomsList), dimension(:), intent(in) :: list
      integer :: t, i, a, b, g1, g2
      real(pr) :: d(3)

      do t=1,size(list)
        do i=1,list(t)%Total
          do a=1,size(list(t)%AtomNumber,1)-1
            do b=a+1,size(list(t)%AtomNumber,1)
              g1=list(t)%AtomNumber(a,i)
              g2=list(t)%AtomNumber(b,i)
              d=(/rx_g(g1)-rx_g(g2), ry_g(g1)-ry_g(g2), rz_g(g1)-rz_g(g2)/)
              d=d-mtk%box*anint(d*mtk%boxinv)
              spansq=max(spansq,sum(d**2))
            end do
          end do
        end do
      end do
    end subroutine span

  end subroutine set_bonded_ghost_range

  !=============================================================================================================
  !** Called after every ghost exchange. Every non-local atom of a bonded term that has
  !** a local atom must be a fresh ghost, otherwise bonded forces on inner iterations
  !** would read positions that ghost_update_bonded does not refresh.
  module subroutine check_bonded_ghosts(mtk)
    class(mtk_object), intent(in) :: mtk

    integer :: ierr

    if(allocated(Bond))call check(Bond,'bond')
    if(allocated(Angle))call check(Angle,'angle')
    if(allocated(Dihedral))call check(Dihedral,'dihedral')
    if(allocated(Improper))call check(Improper,'improper')

  contains

    subroutine check(list,name)
      type(BondedAtomsList), dimension(:), intent(in) :: list
      character(len=*), intent(in) :: name
      integer :: t, i, a, gid, g

      do t=1,size(list)
        do i=1,list(t)%Total
          if(all(mtk%local_index(list(t)%AtomNumber(:,i)) == 0))cycle
          do a=1,size(list(t)%AtomNumber,1)
            gid=list(t)%AtomNumber(a,i)
            if(mtk%local_index(gid) /= 0)cycle
            g=mtk%ghost_index(gid)
            if(g /= 0)then
              if(ghost_fresh(g))cycle
            end if
            write(*,'(3a,i0,a,i0,a,f8.3,a)')' ERROR: ',name,' partner atom ',gid,' on rank ',myrank, &
              ' is outside the bonded ghost range (',rbond,' A)'
            call mpi_abort(CART_COMM, 1, ierr)
          end do
        end do
      end do
    end subroutine check

  end subroutine check_bonded_ghosts

  !=============================================================================================================
  module subroutine build_bonded_list(config_file,n_atoms,nexcl,excl)
    character(len=*), intent(in) :: config_file
    integer, intent(in) :: n_atoms
    integer, dimension(:), allocatable, intent(out) :: nexcl
    integer, dimension(:,:), allocatable, intent(out) :: excl

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0
    logical :: is_found
    character(len=lstrlen) :: tag
    integer :: i, j, k
    integer :: atm1, atm2

    integer :: n_entries, ntypes, pass
    integer, dimension(:), allocatable :: i_vec 
    integer, dimension(:,:), allocatable :: i_mat

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(config_file))
    call json%get_core(jCore)
    call json%get(p0)

    tag="Bonds"
    if(allocated(BondPotential))then
      ntypes=size(BondPotential)
      allocate(Bond(ntypes))
      Bond%Total=0
      call jCore%get(p0,tag,i_vec,is_found)
      if(is_found)then
        n_entries=size(i_vec)/3
        i_mat=reshape(i_vec,(/3,n_entries/))
        do k=1,size(BondPotential)
          Bond(k)%Total=count(i_mat(1,:)==k)
          allocate(Bond(k)%AtomNumber(2,Bond(k)%Total))
          j=0
          do i=1,n_entries
            if(i_mat(1,i)==k)then
              j=j+1
              Bond(k)%AtomNumber(:,j)=i_mat(2:3,i)
            end if
          end do
        end do
      end if
    end if

    tag="Angles"
    if(allocated(AnglePotential))then
      ntypes=size(AnglePotential)
      allocate(Angle(ntypes))
      Angle%Total=0
      call jCore%get(p0,tag,i_vec,is_found)
      if(is_found)then
        n_entries=size(i_vec)/4
        i_mat=reshape(i_vec,(/4,n_entries/))
        do k=1,ntypes
          Angle(k)%Total=count(i_mat(1,:)==k)
          allocate(Angle(k)%AtomNumber(3,Angle(k)%Total))
          j=0
          do i=1,n_entries
            if(i_mat(1,i)==k)then
              j=j+1
              Angle(k)%AtomNumber(:,j)=i_mat(2:4,i)
            end if
          end do
        end do
      end if
    end if

    tag="Dihedrals"
    if(allocated(DihedralPotential))then
      ntypes=size(DihedralPotential)
      allocate(Dihedral(ntypes))
      Dihedral%Total=0
      call jCore%get(p0,tag,i_vec,is_found)
      if(is_found)then
        n_entries=size(i_vec)/5
        i_mat=reshape(i_vec,(/5,n_entries/))
        do k=1,ntypes
          Dihedral(k)%Total=count(i_mat(1,:)==k)
          allocate(Dihedral(k)%AtomNumber(4,Dihedral(k)%Total))
          j=0
          do i=1,n_entries
            if(i_mat(1,i)==k)then
              j=j+1
              Dihedral(k)%AtomNumber(:,j)=i_mat(2:5,i)
            end if
          end do
        end do
      end if
    end if

    tag="Impropers"
    if(allocated(ImproperPotential))then
      ntypes=size(ImproperPotential)
      allocate(Improper(ntypes))
      Improper%Total=0
      call jCore%get(p0,tag,i_vec,is_found)
      if(is_found)then
        n_entries=size(i_vec)/5
        i_mat=reshape(i_vec,(/5,n_entries/))
        do k=1,ntypes
          Improper(k)%Total=count(i_mat(1,:)==k)
          allocate(Improper(k)%AtomNumber(4,Improper(k)%Total))
          j=0
          do i=1,n_entries
            if(i_mat(1,i)==k)then
              j=j+1
              Improper(k)%AtomNumber(:,j)=i_mat(2:5,i)
            end if
          end do
        end do
      end if
    end if

    call json%destroy()

    !** A constrained molecule must not also have bonded terms
    if(nrigid > 0 .and. rigid_constrain)then
      if(allocated(Bond))call no_rigid(Bond,'Bonds')
      if(allocated(Angle))call no_rigid(Angle,'Angles')
      if(allocated(Dihedral))call no_rigid(Dihedral,'Dihedrals')
      if(allocated(Improper))call no_rigid(Improper,'Impropers')
    end if

    !** Excluded pairs: both atoms of a bond, the end atoms of an angle and the end atoms
    !** of a dihedral. Pass 1 counts entries per atom (duplicates included) to size excl;
    !** pass 2 fills the lists, sorted and without duplicates.
    allocate(nexcl(n_atoms))
    do pass=1,2
      nexcl=0
      if(allocated(Bond))then
        do k=1,size(Bond)
          do j=1,Bond(k)%Total
            call add_pair(Bond(k)%AtomNumber(1,j),Bond(k)%AtomNumber(2,j))
          end do
        end do
      end if
      if(allocated(Angle))then
        do k=1,size(Angle)
          do j=1,Angle(k)%Total
            call add_pair(Angle(k)%AtomNumber(1,j),Angle(k)%AtomNumber(3,j))
          end do
        end do
      end if
      if(allocated(Dihedral))then
        do k=1,size(Dihedral)
          do j=1,Dihedral(k)%Total
            call add_pair(Dihedral(k)%AtomNumber(1,j),Dihedral(k)%AtomNumber(4,j))
          end do
        end do
      end if
      !** the three atom pairs of each rigid water
      do j=1,nrigid
        call add_pair(rigid_atoms(1,j),rigid_atoms(2,j))
        call add_pair(rigid_atoms(1,j),rigid_atoms(3,j))
        call add_pair(rigid_atoms(2,j),rigid_atoms(3,j))
      end do
      if(pass == 1)then
        allocate(excl(max(1,maxval(nexcl)),n_atoms))
        excl=0
      end if
    end do

    !** Unique pairs (i<j), ordered by i then j, for the SPME intramolecular correction
    n_entries=sum(nexcl)/2
    allocate(SpecialBondList(2,n_entries))
    k=0
    do i=1,n_atoms
      do j=1,nexcl(i)
        if(excl(j,i) > i)then
          k=k+1
          SpecialBondList(:,k)=(/i, excl(j,i)/)
        end if
      end do
    end do

  contains

    subroutine no_rigid(list,name)
      type(BondedAtomsList), dimension(:), intent(in) :: list
      character(len=*), intent(in) :: name
      integer :: t, n
      do t=1,size(list)
        do n=1,list(t)%Total
          if(any(rigid_of(list(t)%AtomNumber(:,n)) /= 0))then
            write(*,'(3a,i0,a)')' ERROR: "',name,'" in the config file contains atom ', &
              maxval(list(t)%AtomNumber(:,n),mask=rigid_of(list(t)%AtomNumber(:,n)) /= 0), &
              ', which belongs to a rigid water'
            error stop
          end if
        end do
      end do
    end subroutine no_rigid

    subroutine add_pair(a1,a2)
      integer, intent(in) :: a1, a2
      if(pass == 1)then
        nexcl(a1)=nexcl(a1)+1
        nexcl(a2)=nexcl(a2)+1
      else
        call insert(a1,a2)
        call insert(a2,a1)
      end if
    end subroutine add_pair

    !** Insert partner b into the sorted list of atom a unless it is already there
    subroutine insert(a,b)
      integer, intent(in) :: a, b
      integer :: m, pos
      pos=nexcl(a)+1
      do m=1,nexcl(a)
        if(excl(m,a) == b)return
        if(excl(m,a) > b)then
          pos=m
          exit
        end if
      end do
      excl(pos+1:nexcl(a)+1,a)=excl(pos:nexcl(a),a)
      excl(pos,a)=b
      nexcl(a)=nexcl(a)+1
    end subroutine insert

  end subroutine build_bonded_list

  !=============================================================================================================================
  !** Ewald parameters and SPME arrays. The mesh size Kf is chosen here from the box
  !** length and is not changed afterwards; what depends on the box length is set by
  !** spme_set_box, which is called again when the box changes.
  module subroutine Initialize_spme4(box, rcut, neigh_skin)
    implicit none
    real(pr), intent(in) :: box, rcut, neigh_skin

    real(pr), parameter :: precision = -log(1.0e-5_pr)
    integer(c_intptr_t) :: alloc_local

    alpha              = sqrt(precision)/rcut
    alpha_by_sqrt_pi   = alpha/sqrt(PI)
    two_alpha_by_sqrt_pi = 2._pr*alpha/sqrt(PI)

    Kf = ceiling(box/1.0)
    if(mod(Kf,2) == 1) Kf = Kf+1

    call fftw_mpi_init()

    !** FFTW takes the dimensions in C order: z, y, x; the last one is halved
    alloc_local = fftw_mpi_local_size_3d_transposed( &
        int(Kf,c_intptr_t), int(Kf,c_intptr_t), int(Kf/2+1,c_intptr_t), &
        int(CART_COMM%MPI_VAL,c_int32_t), local_n0, local_0_start, local_n1, local_1_start)

    pQ    = fftw_alloc_real(2*alloc_local)
    pQinv = fftw_alloc_complex(alloc_local)
    call c_f_pointer(pQ,    Q_slab,    [Kf+2, Kf, int(local_n0)])
    call c_f_pointer(pQinv, Qinv_slab, [Kf/2+1, Kf, int(local_n1)])
    call c_f_pointer(pQ,    Q_lin,    [(Kf+2)*Kf*int(local_n0)])

    !** x index i stands for the wave numbers i-1 and -(i-1), except the first and
    !** the last (Kf/2), which stand for one each
    allocate(psi_wgt(Kf/2+1))
    psi_wgt = 2._pr
    psi_wgt(1) = 1._pr
    psi_wgt(Kf/2+1) = 1._pr

    ! PSI only for this rank's planes of k-space; DC mode (m=0) left as 0.
    ! The expression is symmetric in the three directions, so the transposed layout
    ! (second index z, third index y) needs no change in it.
    allocate(PSI(Kf/2+1, Kf, local_n1))
    allocate(xfer_req(2*nprocs))

    !** what depends on the box length
    call spme_set_box(box, neigh_skin)

    !** FFTW_MEASURE: the plans are timed once at start-up. On a Xeon Gold 6132 this
    !** halved the FFT time compared with FFTW_ESTIMATE (no difference on Apple Silicon).
    !** Measured on a 40^3 grid (2x64-core EPYC, time of one forward + backward pair):
    !** complex transforms 200 / 265 / 190 us at 8 / 16 / 24 ranks, these 89 / 78 / 70 us.
    Plan_f = fftw_mpi_plan_dft_r2c_3d( &
        int(Kf,c_intptr_t), int(Kf,c_intptr_t), int(Kf,c_intptr_t), &
        Q_slab, Qinv_slab, int(CART_COMM%MPI_VAL,c_int32_t), ior(FFTW_MEASURE, FFTW_MPI_TRANSPOSED_OUT))
    Plan_b = fftw_mpi_plan_dft_c2r_3d( &
        int(Kf,c_intptr_t), int(Kf,c_intptr_t), int(Kf,c_intptr_t), &
        Qinv_slab, Q_slab, int(CART_COMM%MPI_VAL,c_int32_t), ior(FFTW_MEASURE, FFTW_MPI_TRANSPOSED_IN))

  end subroutine Initialize_spme4

  !=============================================================================================
  !** The parts of the SPME set-up that depend on the box length: the influence function
  !** PSI, and the brick of each rank with its transfer lists (the brick follows the
  !** bounds of the sub-domain, domlo and domhi, which must be set for the new box
  !** before the call). The mesh size Kf is kept. Called at start-up and by set_box.
  module subroutine spme_set_box(box, neigh_skin)
    implicit none
    real(pr), intent(in) :: box, neigh_skin
    integer :: i, j, kl, ix, iy, iz, m, k_global, ierr
    real(pr) :: theta, z(3), mvec(3), m2
    integer :: d, r, n, glo, ghi
    real(pr) :: margin
    integer :: fft_box(2,3)   ! grid box this rank holds for the FFT: (lo:hi, dim), 0-based
    integer, allocatable :: fft_box_all(:,:,:), brick_lo_all(:,:), brick_n_all(:,:)

    PSI = 0._pr
    do kl = 1, int(local_n1)
      k_global = int(local_1_start) + kl          ! 1-based global k-index
      iz    = mod(k_global - 1 + Kf/2, Kf) - Kf/2
      theta = TWOPI*real(k_global-1,pr)/real(Kf,pr)
      z(3)  = 4._pr*(2._pr + cos(theta))**2
      do j = 1, Kf
        iy    = mod(j-1+Kf/2, Kf) - Kf/2
        theta = TWOPI*real(j-1,pr)/real(Kf,pr)
        z(2)  = 4._pr*(2._pr + cos(theta))**2
        do i = 1, Kf/2+1
          ix    = i-1
          theta = TWOPI*real(i-1,pr)/real(Kf,pr)
          z(1)  = 4._pr*(2._pr + cos(theta))**2
          m = ix**2 + iy**2 + iz**2
          if(m /= 0) then
            mvec = [real(ix,pr)/box, real(iy,pr)/box, real(iz,pr)/box]
            m2 = mvec(1)**2 + mvec(2)**2 + mvec(3)**2
            PSI(i,j,kl) = exp(-m2*PI**2/alpha**2)/(m2)*(36._pr**3)/z(1)/z(2)/z(3)
          end if
        end do
      end do
    end do

    !** Brick of this rank. Grid indices are measured from r=0, as in the spreading loop.
    !** An atom at coordinate r sits in cell floor(Kf*r/box) and its 4th-order stencil
    !** reaches 3 cells below it. Atoms can leave the sub-domain between neighbor-list
    !** rebuilds by the displacement that triggers a rebuild (see nlist_update); half a
    !** grid spacing is added on top of that.
    !** An atom of a rigid molecule can also lie up to rigid_dmax outside the sub-domain
    !** of the rank that owns it.
    margin = 0.5_pr*neigh_skin + 0.5_pr*box/real(Kf,pr) + rigid_dmax
    do d = 1, 3
      glo = floor(real(Kf,pr)*(domlo(d)-margin)/box) - 3
      ghi = floor(real(Kf,pr)*(domhi(d)+margin)/box)
      brick_lo(d) = glo
      brick_n(d)  = min(ghi-glo+1, Kf)   ! a brick wider than the box is the whole periodic range
    end do
    if(allocated(Qbrick))deallocate(Qbrick)
    allocate(Qbrick(product(brick_n)))

    !** Grid box this rank holds for the FFT (z-slabs of the real grid with FFTW-MPI)
    fft_box(:,1) = [0, Kf-1]
    fft_box(:,2) = [0, Kf-1]
    fft_box(:,3) = [int(local_0_start), int(local_0_start+local_n0)-1]

    allocate(fft_box_all(2,3,0:nprocs-1), brick_lo_all(3,0:nprocs-1), brick_n_all(3,0:nprocs-1))
    call MPI_Allgather(fft_box,  6, MPI_INTEGER, fft_box_all,  6, MPI_INTEGER, CART_COMM, ierr)
    call MPI_Allgather(brick_lo, 3, MPI_INTEGER, brick_lo_all, 3, MPI_INTEGER, CART_COMM, ierr)
    call MPI_Allgather(brick_n,  3, MPI_INTEGER, brick_n_all,  3, MPI_INTEGER, CART_COMM, ierr)

    !** Transfer lists: count, then fill
    if(allocated(b_off))deallocate(b_off, f_off, b_idx, b_buf, f_idx, f_buf)
    allocate(b_off(0:nprocs), f_off(0:nprocs))
    b_off(0) = 0;  f_off(0) = 0
    do r = 0, nprocs-1
      call brick_box_overlap(brick_lo, brick_n, fft_box_all(:,:,r), n)
      b_off(r+1) = b_off(r) + n
      call brick_box_overlap(brick_lo_all(:,r), brick_n_all(:,r), fft_box, n)
      f_off(r+1) = f_off(r) + n
    end do
    !** the FFT boxes partition the grid, so every brick cell has exactly one owner
    if (b_off(nprocs) /= product(brick_n)) then
      write(*,*) 'ERROR: SPME brick cells are not covered exactly once by the FFT layout, rank', myrank
      call mpi_abort(CART_COMM, 1, ierr)
    end if
    allocate(b_idx(b_off(nprocs)), b_buf(b_off(nprocs)))
    allocate(f_idx(f_off(nprocs)), f_buf(f_off(nprocs)))
    do r = 0, nprocs-1
      call brick_box_overlap(brick_lo, brick_n, fft_box_all(:,:,r), n, &
                             bidx=b_idx(b_off(r)+1:b_off(r+1)))
      call brick_box_overlap(brick_lo_all(:,r), brick_n_all(:,r), fft_box, n, &
                             fidx=f_idx(f_off(r)+1:f_off(r+1)), fnx=Kf+2)
    end do
    deallocate(fft_box_all, brick_lo_all, brick_n_all)

  end subroutine spme_set_box

  !=============================================================================================
  !** Molecule of every atom: mol(i) is the number of the molecule that atom i (atom ID)
  !** belongs to. Two atoms are in the same molecule if a chain of bonds of the config
  !** file ("Bonds") joins them, or if they are atoms of the same rigid water ("Rigid
  !** waters"). An atom without bonds is a molecule of its own. The molecules are
  !** numbered 1 .. n_mol in the order of their atom with the lowest ID. The same on all
  !** ranks.
  module subroutine mtk_molecules(mtk,mol,n_mol)
    class(mtk_object), intent(in) :: mtk
    integer, dimension(:), intent(out) :: mol
    integer, intent(out) :: n_mol

    integer, dimension(:), allocatable :: root
    integer :: i, k, j, m

    !** root(i): an atom of lower or equal ID in the same molecule; the lowest one
    !** when followed to its end
    allocate(root(mtk%NumberOfAtoms))
    root=[(i,i=1,mtk%NumberOfAtoms)]
    if(allocated(Bond))then
      do k=1,size(Bond)
        do j=1,Bond(k)%Total
          call join(Bond(k)%AtomNumber(1,j),Bond(k)%AtomNumber(2,j))
        end do
      end do
    end if
    do m=1,nrigid
      call join(rigid_atoms(1,m),rigid_atoms(2,m))
      call join(rigid_atoms(1,m),rigid_atoms(3,m))
    end do

    !** the lowest atom of a molecule is its own root: it comes first and takes the
    !** next number, which the other atoms of the molecule then copy
    n_mol=0
    do i=1,mtk%NumberOfAtoms
      k=find(i)
      if(k == i)then
        n_mol=n_mol+1
        mol(i)=n_mol
      else
        mol(i)=mol(k)
      end if
    end do

  contains
    !** lowest atom of the molecule of atom i (the paths are shortened on the way)
    integer function find(i) result(k)
      integer, intent(in) :: i
      integer :: a, next
      k=i
      do while(root(k) /= k)
        k=root(k)
      end do
      a=i
      do while(root(a) /= k)
        next=root(a)
        root(a)=k
        a=next
      end do
    end function find

    subroutine join(a,b)
      integer, intent(in) :: a, b
      integer :: ka, kb
      ka=find(a)
      kb=find(b)
      root(max(ka,kb))=min(ka,kb)
    end subroutine join
  end subroutine mtk_molecules

  !=============================================================================================
  !** Cells of the brick (blo, bn) that lie inside the grid box fb, visited in brick order.
  !** n is their number. Optionally returns their linear indices in the brick (bidx) and
  !** in the box (fidx). The brick is periodic: brick cell l maps to grid index
  !** modulo(blo+l-1, Kf). fnx is the first dimension of the array that holds the box,
  !** if it is larger than the extent of the box (padding).
  subroutine brick_box_overlap(blo, bn, fb, n, bidx, fidx, fnx)
    integer, intent(in)  :: blo(3), bn(3), fb(2,3)
    integer, intent(out) :: n
    integer, intent(out), optional :: bidx(:), fidx(:)
    integer, intent(in), optional :: fnx

    integer :: g(maxval(bn),3), cnt(3), fn(3), d, l, i, j, k, m
    logical :: inside(maxval(bn),3)

    do d = 1, 3
      cnt(d) = 0
      do l = 1, bn(d)
        g(l,d) = modulo(blo(d)+l-1, Kf)
        inside(l,d) = (g(l,d) >= fb(1,d) .and. g(l,d) <= fb(2,d))
        if (inside(l,d)) cnt(d) = cnt(d) + 1
      end do
    end do
    n = product(cnt)
    if (n == 0) return
    if (.not. (present(bidx) .or. present(fidx))) return

    fn = fb(2,:) - fb(1,:) + 1
    if (present(fnx)) fn(1) = fnx
    m = 0
    do k = 1, bn(3)
      if (.not. inside(k,3)) cycle
      do j = 1, bn(2)
        if (.not. inside(j,2)) cycle
        do i = 1, bn(1)
          if (.not. inside(i,1)) cycle
          m = m + 1
          if (present(bidx)) bidx(m) = i + bn(1)*((j-1) + bn(2)*(k-1))
          if (present(fidx)) fidx(m) = (g(i,1)-fb(1,1)) + fn(1)*((g(j,2)-fb(1,2)) &
                                       + fn(2)*(g(k,3)-fb(1,3))) + 1
        end do
      end do
    end do
  end subroutine brick_box_overlap

  !=============================================================================================
  !** Brick cells of the 4x4x4 B-spline stencil of an atom in grid cell iu (0-based):
  !** stencil point (i,j,k) is Qbrick(jx(i)+jy(j)+jz(k)). inside is false when the stencil
  !** does not fit in the brick, i.e. the atom is further outside the sub-domain than the
  !** brick margin allows.
  pure subroutine brick_stencil(iu, jx, jy, jz, inside)
    integer, intent(in)  :: iu(3)
    integer, intent(out) :: jx(4), jy(4), jz(4)
    logical, intent(out) :: inside

    integer :: d, k, l0, jl(4,3)

    inside = .true.
    do d = 1, 3
      l0 = modulo(iu(d)-brick_lo(d), Kf)
      if (brick_n(d) < Kf .and. (l0 < 3 .or. l0 >= brick_n(d))) inside = .false.
      do k = 1, 4
        jl(k,d) = modulo(l0-k+1, Kf)
      end do
    end do
    jx = jl(:,1) + 1
    jy = brick_n(1)*jl(:,2)
    jz = brick_n(1)*brick_n(2)*jl(:,3)
  end subroutine brick_stencil

  !=============================================================================================
  subroutine forces_lj(mtk)
    type(mtk_object), intent(inout) :: mtk

    real(pr) :: sigma, epsilon, sigmasq
    real(pr) :: erfc_kr, atmvirial, q1q2
    real(pr) :: rxij, ryij, rzij, rijsq, rij
    real(pr) :: sr2, sr6, sr12
    real(pr) :: uij, fij, massinv1

    integer :: type1, type2
    integer :: atm1, atm2
    integer :: k

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, &
      rcutsq=>mtk%rcutsq, ax=>mtk%ax(:,5), ay=>mtk%ay(:,5), az=>mtk%az(:,5), ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)

      do atm1=1,mtk%nlocal
        type1=mtk%AtomType(mtk%AtomId(atm1))
        massinv1=MassInv(type1)

        do k=1,nlist%Total_lj(atm1)
          atm2=nlist%list_lj(k,atm1)
          rxij=rx(atm1)-rx(atm2)
          ryij=ry(atm1)-ry(atm2)
          rzij=rz(atm1)-rz(atm2)
          rijsq=rxij**2+ryij**2+rzij**2
          if(rijsq >= mtk%rcutsq) cycle
          type2=AtomType(AtomId(atm2))
          epsilon=PairPotential%epsilon(type1,type2)
          sigmasq=PairPotential%sigmasq(type1,type2)
          q1q2=PairPotential%q1q2(type1,type2)
          rij=sqrt(rijsq)
          !** buck
          sr2=sigmasq/rijsq
          sr6=sr2**3
          sr12=sr6**2
          !** coul
          erfc_kr=erfc(alpha*rij)/rij
          atmvirial=erfc_kr+2._pr*alpha_by_sqrt_pi*exp(-(alpha*rij)**2)

          uij=4._pr*epsilon*(sr12-sr6)+q1q2*erfc_kr
          fij=(24._pr*epsilon*(sr12+sr12-sr6)+q1q2*atmvirial)/rijsq
          ePot=ePot+uij/2._pr
          ax(atm1)=ax(atm1)+fij*rxij*massinv1
          ay(atm1)=ay(atm1)+fij*ryij*massinv1
          az(atm1)=az(atm1)+fij*rzij*massinv1
          if(atm2 <= mtk%nlocal)then
            ax(atm2)=ax(atm2)-fij*rxij*MassInv(type2)
            ay(atm2)=ay(atm2)-fij*ryij*MassInv(type2)
            az(atm2)=az(atm2)-fij*rzij*MassInv(type2)
            ePot=ePot+uij/2._pr
          end if
        end do
      end do
    end associate

  end subroutine forces_lj

  !=============================================================================================
  subroutine forces_lj_mdf(mtk)
    type(mtk_object), intent(inout) :: mtk

    real(pr) :: sigma, epsilon, sigmasq
    real(pr) :: erfc_kr, atmvirial, q1q2
    real(pr) :: rxij, ryij, rzij, rijsq, rij
    real(pr) :: sr2, sr6, sr12
    real(pr) :: x, fx, dfdx, delta_r
    real(pr) :: u_lj, f_lj
    real(pr) :: uij, fij, massinv1

    integer :: type1, type2
    integer :: atm1, atm2
    integer :: k

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, rcut=>mtk%rcut, r_mdf=>mtk%r_mdf, &
      rcutsq=>mtk%rcutsq, ax=>mtk%ax(:,5), ay=>mtk%ay(:,5), az=>mtk%az(:,5), ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)

      do atm1=1,nlocal
        type1=AtomType(AtomId(atm1))
        massinv1=MassInv(type1)

        do k=1,nlist%Total_lj_mdf(atm1)
          atm2=nlist%list_lj_mdf(k,atm1)
          rxij=rx(atm1)-rx(atm2)
          ryij=ry(atm1)-ry(atm2)
          rzij=rz(atm1)-rz(atm2)
          rijsq=rxij**2+ryij**2+rzij**2
          if(rijsq >= mtk%rcutsq) cycle
          type2=AtomType(AtomId(atm2))
          epsilon=PairPotential%epsilon(type1,type2)
          sigmasq=PairPotential%sigmasq(type1,type2)
          q1q2=PairPotential%q1q2(type1,type2)
          rij=sqrt(rijsq)
          !** buck
          sr2=sigmasq/rijsq
          sr6=sr2**3
          sr12=sr6**2
          !** coul
          erfc_kr=erfc(alpha*rij)/rij
          atmvirial=erfc_kr+2._pr*alpha_by_sqrt_pi*exp(-(alpha*rij)**2)

          !** mdf
          delta_r=rcut-r_mdf
          x=(rij-r_mdf)/delta_r
          if(rij > r_mdf)then
            fx=((1._pr-x)**3)*(1._pr+3._pr*x+6._pr*x**2)
            dfdx=30._pr*(x*(1._pr-x))**2
          else
            fx=1._pr
            dfdx=0._pr
          end if

          u_lj=4._pr*epsilon*(sr12-sr6)
          f_lj=24._pr*epsilon*(sr12+sr12-sr6)*fx+(rij*u_lj/delta_r)*dfdx

          uij=u_lj*fx+q1q2*erfc_kr
          fij=(f_lj+q1q2*atmvirial)/rijsq
 
          ePot=ePot+uij/2._pr
          ax(atm1)=ax(atm1)+fij*rxij*massinv1
          ay(atm1)=ay(atm1)+fij*ryij*massinv1
          az(atm1)=az(atm1)+fij*rzij*massinv1
          if(atm2 <= mtk%nlocal)then
            ax(atm2)=ax(atm2)-fij*rxij*MassInv(type2)
            ay(atm2)=ay(atm2)-fij*ryij*MassInv(type2)
            az(atm2)=az(atm2)-fij*rzij*MassInv(type2)
            ePot=ePot+uij/2._pr
          end if
        end do
      end do
    end associate

  end subroutine forces_lj_mdf

  !=============================================================================================
  subroutine forces_buck(mtk)
    type(mtk_object), intent(inout) :: mtk

    real(pr) :: A, rho, C
    real(pr) :: erfc_kr, atmvirial, q1q2
    real(pr) :: rxij, ryij, rzij, rijsq, rij
    real(pr) :: sr2, sr6, sr12
    real(pr) :: u_rep, u_att, u_buck, f_buck
    real(pr) :: uij, fij, massinv1

    integer :: type1, type2
    integer :: atm1, atm2
    integer :: k

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, &
      rcutsq=>mtk%rcutsq, ax=>mtk%ax(:,5), ay=>mtk%ay(:,5), az=>mtk%az(:,5), ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)

      do atm1=1,nlocal
        type1=AtomType(AtomId(atm1))
        massinv1=MassInv(type1)

        do k=1,nlist%Total_buck(atm1)
          atm2=nlist%list_buck(k,atm1)
          rxij=rx(atm1)-rx(atm2)
          ryij=ry(atm1)-ry(atm2)
          rzij=rz(atm1)-rz(atm2)
          rijsq=rxij**2+ryij**2+rzij**2
          if(rijsq >= rcutsq) cycle
          type2=AtomType(AtomId(atm2))
          A=PairPotential%A(type1,type2)
          rho=PairPotential%rho(type1,type2)
          C=PairPotential%C(type1,type2)
          q1q2=PairPotential%q1q2(type1,type2)
          rij=sqrt(rijsq)
          !** buck
          sr2=1._pr/rijsq
          sr6=sr2**3
          !** coul
          erfc_kr=erfc(alpha*rij)/rij
          atmvirial=erfc_kr+2._pr*alpha_by_sqrt_pi*exp(-(alpha*rij)**2)

          u_rep=A*exp(-rij/rho)
          u_att=C*sr6
          u_buck=(u_rep-u_att)
          f_buck=(u_rep*(rij/rho)-6._pr*u_att)

          uij=u_buck+q1q2*erfc_kr
          fij=(f_buck+q1q2*atmvirial)/rijsq
 
          ePot=ePot+uij/2._pr
          ax(atm1)=ax(atm1)+fij*rxij*massinv1
          ay(atm1)=ay(atm1)+fij*ryij*massinv1
          az(atm1)=az(atm1)+fij*rzij*massinv1
          if(atm2 <= mtk%nlocal)then
            ax(atm2)=ax(atm2)-fij*rxij*MassInv(type2)
            ay(atm2)=ay(atm2)-fij*ryij*MassInv(type2)
            az(atm2)=az(atm2)-fij*rzij*MassInv(type2)
            ePot=ePot+uij/2._pr
          end if
        end do
      end do
    end associate

  end subroutine forces_buck

  !=============================================================================================
  subroutine forces_buck_mdf(mtk)
    type(mtk_object), intent(inout) :: mtk

    real(pr) :: A, rho, C
    real(pr) :: erfc_kr, atmvirial, q1q2
    real(pr) :: rxij, ryij, rzij, rijsq, rij
    real(pr) :: sr2, sr6, sr12
    real(pr) :: delta_r, x, fx, dfdx
    real(pr) :: u_rep, u_att, u_buck, f_buck
    real(pr) :: uij, fij, massinv1

    integer :: type1, type2
    integer :: atm1, atm2
    integer :: k

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, rcut=>mtk%rcut, r_mdf=>mtk%r_mdf, &
      rcutsq=>mtk%rcutsq, ax=>mtk%ax(:,5), ay=>mtk%ay(:,5), az=>mtk%az(:,5), ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)

      do atm1=1,nlocal
        type1=AtomType(AtomId(atm1))
        massinv1=MassInv(type1)

        do k=1,nlist%Total_buck_mdf(atm1)
          atm2=nlist%list_buck_mdf(k,atm1)
          rxij=rx(atm1)-rx(atm2)
          ryij=ry(atm1)-ry(atm2)
          rzij=rz(atm1)-rz(atm2)
          rijsq=rxij**2+ryij**2+rzij**2
          if(rijsq >= rcutsq) cycle
          type2=AtomType(AtomId(atm2))
          A=Pairpotential%A(type1,type2)
          rho=PairPotential%rho(type1,type2)
          C=PairPotential%C(type1,type2)
          q1q2=PairPotential%q1q2(type1,type2)
          rij=sqrt(rijsq)
          !** buck
          sr2=1._pr/rijsq
          sr6=sr2**3
          !** coul
          erfc_kr=erfc(alpha*rij)/rij
          atmvirial=erfc_kr+2._pr*alpha_by_sqrt_pi*exp(-(alpha*rij)**2)

          !** mdf
          delta_r=rcut-r_mdf
          x=(rij-r_mdf)/delta_r
          if(rij > r_mdf)then
            fx=((1._pr-x)**3)*(1._pr+3._pr*x+6._pr*x**2)
            dfdx=30._pr*(x*(1._pr-x))**2
          else
            fx=1._pr
            dfdx=0._pr
          end if

          u_rep=A*exp(-rij/rho)
          u_att=C*sr6
          u_buck=(u_rep-u_att)
          f_buck=(u_rep*(rij/rho)-6._pr*u_att)*fx+(rij*u_buck/delta_r)*dfdx

          uij=u_buck*fx+q1q2*erfc_kr
          fij=(f_buck+q1q2*atmvirial)/rijsq
 
          ePot=ePot+uij/2._pr
          ax(atm1)=ax(atm1)+fij*rxij*massinv1
          ay(atm1)=ay(atm1)+fij*ryij*massinv1
          az(atm1)=az(atm1)+fij*rzij*massinv1
          if(atm2 <= mtk%nlocal)then
            ax(atm2)=ax(atm2)-fij*rxij*MassInv(type2)
            ay(atm2)=ay(atm2)-fij*ryij*MassInv(type2)
            az(atm2)=az(atm2)-fij*rzij*MassInv(type2)
            ePot=ePot+uij/2._pr
          end if
        end do
      end do
    end associate

  end subroutine forces_buck_mdf

  !=============================================================================================
  !** sw2: the two-body Stillinger-Weber term of the mW form for pairs without a three-body
  !** term (mW water with methane, methane with methane):
  !**   phi2 = A eps [B (sigma/r)^4 - 1] exp(sigma/(r - a sigma))
  !** with the fixed A, B and a and eps, sigma of the pair of types. list_sw2 is a half list
  !** like those of the C kernels: each pair is listed once, both atoms get their force,
  !** and the entries of ghosts in pair_ax/ay/az go back to their owners in
  !** ghost_force_reverse. Double precision. This is the reference version of the C
  !** kernel forces_sw2_avx (single precision), which compute_forces_pair calls; it is
  !** used instead when the environment variable MDMTK_SW2_SCALAR is set.
  subroutine forces_sw2(mtk)
    type(mtk_object), intent(inout) :: mtk

    integer :: i, j, k, type1, type2
    real(dp) :: xi, yi, zi, ddx, ddy, ddz, rsq, r, rinv, rc, eps, sig, sr4, ex, u, dudr, e2, minv1, f

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, &
      ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)

      e2=0._dp
      do i=1,nlocal
        if(nlist%Total_sw2(i) == 0)cycle
        xi=real(rx(i),dp); yi=real(ry(i),dp); zi=real(rz(i),dp)
        type1=AtomType(AtomId(i))
        minv1=real(MassInv(type1),dp)
        do k=1,nlist%Total_sw2(i)
          j=nlist%list_sw2(k,i)
          type2=AtomType(AtomId(j))
          sig=SW2_sigma(type1,type2)
          rc=SW_acut*sig
          ddx=real(rx(j),dp)-xi
          ddy=real(ry(j),dp)-yi
          ddz=real(rz(j),dp)-zi
          rsq=ddx**2+ddy**2+ddz**2
          !** pairs closer than sigma/100 to the cutoff are left out, as in forces_sw3
          if(rsq >= (rc-0.01_dp*sig)**2)cycle
          r=sqrt(rsq)
          rinv=1._dp/r
          eps=SW2_epsilon(type1,type2)
          sr4=(sig*rinv)**4
          ex=exp(sig/(r-rc))
          u=SW_bigA*eps*(SW_bigB*sr4-1._dp)*ex
          e2=e2+u
          dudr=-4._dp*SW_bigA*eps*SW_bigB*sr4*rinv*ex-u*sig/(r-rc)**2
          !** force on j is -dudr along the unit vector from i to j, on i the opposite
          f=dudr*rinv
          pair_ax(i)=pair_ax(i)+f*ddx*minv1
          pair_ay(i)=pair_ay(i)+f*ddy*minv1
          pair_az(i)=pair_az(i)+f*ddz*minv1
          f=f*real(MassInv(type2),dp)
          pair_ax(j)=pair_ax(j)-f*ddx
          pair_ay(j)=pair_ay(j)-f*ddy
          pair_az(j)=pair_az(j)-f*ddz
        end do
      end do
      ePot=ePot+e2
    end associate

  end subroutine forces_sw2

  !=============================================================================================
  !** sw3: the three-body Stillinger-Weber term of mW water (parameters in SW3 of the
  !** module forcefield), among atoms of one type. list_3b is a full list: all neighbors of
  !** each local atom. The term is computed by the rank that owns the central atom, for
  !** every pair of its neighbors inside the cutoff, and all three atoms get their force.
  !** Forces on ghosts are left in the ghost slots of pair_ax/ay/az (as accelerations) and
  !** go back to their owners in ghost_force_reverse, called by compute_forces_nonbonded.
  !** The two-body term of the same atoms is the pair style sw2. Double precision.
  subroutine forces_sw3(mtk)
    type(mtk_object), intent(inout) :: mtk

    integer :: i, j, k, a, b, nn
    real(dp) :: xi, yi, zi, ddx, ddy, ddz, rsq, r, rinv, rc, rcsq, minv
    real(dp) :: sig, gs, lam_eps, c0
    real(dp) :: g, cs, dc, h, hc, hra, hrb, e3
    real(dp) :: uxa, uya, uza, ria, ega, dega, sax, say, saz, six, siy, siz
    integer,  allocatable, save :: nj(:)
    real(dp), allocatable, save :: ux(:), uy(:), uz(:), ri(:), eg(:), deg(:), fnx(:), fny(:), fnz(:)

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, &
      ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)

      k=size(nlist%list_3b,1)
      if(.not. allocated(nj))allocate(nj(k), ux(k), uy(k), uz(k), ri(k), eg(k), deg(k), fnx(k), fny(k), fnz(k))

      sig=SW3%sigma
      rc=SW3%rcut
      !** neighbors closer than sigma/100 to the cutoff are left out: there the
      !** exponentials are below exp(-100) and their products would underflow
      rcsq=(rc-0.01_dp*sig)**2
      gs=SW_gamma*sig
      lam_eps=SW3%lambda*SW3%epsilon
      c0=SW_costheta0
      minv=real(MassInv(SW3%atype),dp)
      e3=0._dp

      do i=1,nlocal
        if(nlist%Total_3b(i) < 2)cycle
        if(AtomType(AtomId(i)) /= SW3%atype)cycle
        xi=real(rx(i),dp); yi=real(ry(i),dp); zi=real(rz(i),dp)

        !** neighbors inside the cutoff: unit vector, 1/r, exponential factor and its
        !** derivative with respect to r
        nn=0
        do k=1,nlist%Total_3b(i)
          j=nlist%list_3b(k,i)
          ddx=real(rx(j),dp)-xi
          ddy=real(ry(j),dp)-yi
          ddz=real(rz(j),dp)-zi
          rsq=ddx**2+ddy**2+ddz**2
          if(rsq >= rcsq)cycle
          r=sqrt(rsq)
          rinv=1._dp/r
          nn=nn+1
          nj(nn)=j
          ux(nn)=ddx*rinv; uy(nn)=ddy*rinv; uz(nn)=ddz*rinv
          ri(nn)=rinv
          g=exp(gs/(r-rc))
          eg(nn)=g
          deg(nn)=-g*gs/(r-rc)**2
        end do
        if(nn < 2)cycle

        !** three-body term with i as the central atom. The gradient with respect to each
        !** neighbor is collected in fnx/fny/fnz, indexed by the position in the list of
        !** neighbors, and goes to the global arrays after the loops. The inner loop then
        !** reads and writes only contiguous arrays (element b of fnx/fny/fnz, a different
        !** one in every iteration) and has four sums, so the compiler can vectorize it.
        fnx(1:nn)=0._dp
        fny(1:nn)=0._dp
        fnz(1:nn)=0._dp
        do a=1,nn-1
          uxa=ux(a); uya=uy(a); uza=uz(a)
          ria=ri(a); ega=lam_eps*eg(a); dega=lam_eps*deg(a)
          sax=0._dp; say=0._dp; saz=0._dp
          !$omp simd reduction(+:e3,sax,say,saz) private(cs,dc,h,hc,hra,hrb)
          do b=a+1,nn
            cs=uxa*ux(b)+uya*uy(b)+uza*uz(b)
            dc=cs-c0
            h=dc*dc*ega*eg(b)
            e3=e3+h
            hc=2._dp*dc*ega*eg(b)                ! dh/dcos
            hra=dc*dc*dega*eg(b)                 ! dh/dr_a
            hrb=dc*dc*ega*deg(b)                 ! dh/dr_b
            !** gradient with respect to the position of a and of b
            sax=sax+hra*uxa+hc*(ux(b)-cs*uxa)*ria
            say=say+hra*uya+hc*(uy(b)-cs*uya)*ria
            saz=saz+hra*uza+hc*(uz(b)-cs*uza)*ria
            fnx(b)=fnx(b)+hrb*ux(b)+hc*(uxa-cs*ux(b))*ri(b)
            fny(b)=fny(b)+hrb*uy(b)+hc*(uya-cs*uy(b))*ri(b)
            fnz(b)=fnz(b)+hrb*uz(b)+hc*(uza-cs*uz(b))*ri(b)
          end do
          fnx(a)=fnx(a)+sax
          fny(a)=fny(a)+say
          fnz(a)=fnz(a)+saz
        end do

        !** forces (minus the gradient) times 1/mass: on the neighbors, and their sum,
        !** reversed, on i
        six=0._dp; siy=0._dp; siz=0._dp
        do a=1,nn
          j=nj(a)
          pair_ax(j)=pair_ax(j)-fnx(a)*minv
          pair_ay(j)=pair_ay(j)-fny(a)*minv
          pair_az(j)=pair_az(j)-fnz(a)*minv
          six=six+fnx(a); siy=siy+fny(a); siz=siz+fnz(a)
        end do
        pair_ax(i)=pair_ax(i)+six*minv
        pair_ay(i)=pair_ay(i)+siy*minv
        pair_az(i)=pair_az(i)+siz*minv
      end do
      ePot=ePot+e3
    end associate

  end subroutine forces_sw3

  !=============================================================================================
  !** tersoff (parameters in Tersoff of the module forcefield; the formulas are there).
  !** For each local atom i and each of its neighbors j the rank that owns i computes
  !**   1/2 fC(r_ij) A exp(-lambda1 r_ij)      (half of the repulsion of the pair; the
  !**                                           other half comes with j as the central atom)
  !**   1/2 b_ij fA(r_ij),  fA = -B exp(-lambda2 r_ij) fC(r_ij)
  !** with zeta_ij summed over the other neighbors k of i. i, j and every k get their
  !** force; forces on ghosts go back to their owners in ghost_force_reverse, called by
  !** compute_forces_nonbonded. The limiting forms of b_ij and the cap on the exponential
  !** in zeta are those of LAMMPS, so that the two codes agree to rounding.
  !** list_3b is a full list. Double precision.
  subroutine forces_tersoff(mtk)
    type(mtk_object), intent(inout) :: mtk

    real(dp), parameter :: PI_2=1.5707963267948966_dp, PI_4=0.7853981633974483_dp
    integer :: i, j, k, a, b, nn, ti, tj
    real(dp) :: xi, yi, zi, ddx, ddy, ddz, rsq, r, etot, minv_i
    real(dp) :: fc, dfc, ex, eng, fpair, zeta, bij, dbij, fa, dfa, tmp, tmp_n, pref
    real(dp) :: cs, g, dg, hc, exd, dexd, arg, drij, t1, t2, t3
    real(dp) :: fjx, fjy, fjz, fkx, fky, fkz
    integer,  allocatable, save :: nj(:), nt(:)
    real(dp), allocatable, save :: ux(:), uy(:), uz(:), rr(:), minv(:)

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, &
      ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)

      k=size(nlist%list_3b,1)
      if(.not. allocated(nj))allocate(nj(k), nt(k), ux(k), uy(k), uz(k), rr(k), minv(k))

      etot=0._dp
      do i=1,nlocal
        if(nlist%Total_3b(i) == 0)cycle
        ti=AtomType(AtomId(i))
        if(.not. Tersoff%is_type(ti))cycle
        xi=real(rx(i),dp); yi=real(ry(i),dp); zi=real(rz(i),dp)
        minv_i=real(MassInv(ti),dp)

        !** the tersoff neighbors of i (within the list range; each term tests its own cutoff)
        nn=0
        do k=1,nlist%Total_3b(i)
          j=nlist%list_3b(k,i)
          tj=AtomType(AtomId(j))
          if(.not. Tersoff%is_type(tj))cycle
          ddx=real(rx(j),dp)-xi
          ddy=real(ry(j),dp)-yi
          ddz=real(rz(j),dp)-zi
          rsq=ddx**2+ddy**2+ddz**2
          r=sqrt(rsq)
          nn=nn+1
          nj(nn)=j
          nt(nn)=tj
          ux(nn)=ddx/r; uy(nn)=ddy/r; uz(nn)=ddz/r
          rr(nn)=r
          minv(nn)=real(MassInv(tj),dp)
        end do

        do a=1,nn
          j=nj(a)
          tj=nt(a)
          r=rr(a)
          associate(pij=>Tersoff%p(ti,tj,tj))
            if(r >= pij%cut)cycle

            !** repulsion, half of the pair
            call ters_fc(pij,r,fc,dfc)
            ex=exp(-pij%lambda1*r)
            etot=etot+0.5_dp*fc*pij%A*ex
            !** derivative of the energy with respect to r_ij, so far
            fpair=0.5_dp*pij%A*ex*(dfc-fc*pij%lambda1)

            !** zeta_ij
            zeta=0._dp
            do b=1,nn
              if(b == a)cycle
              associate(pk=>Tersoff%p(ti,tj,nt(b)))
                if(rr(b) >= pk%cut)cycle
                cs=ux(a)*ux(b)+uy(a)*uy(b)+uz(a)*uz(b)
                call ters_exp(pk,r-rr(b),exd,dexd)
                call ters_fc(pk,rr(b),t1,t2)
                hc=pk%costheta0-cs
                g=pk%gamma*(1._dp+pk%c**2/pk%d**2-pk%c**2/(pk%d**2+hc**2))
                zeta=zeta+t1*g*exd
              end associate
            end do

            !** bond order b_ij and its derivative with respect to zeta
            tmp=pij%beta*zeta
            if(tmp > pij%c1)then
              bij=1._dp/sqrt(tmp)
              dbij=pij%beta*(-0.5_dp)*tmp**(-1.5_dp)
            else if(tmp > pij%c2)then
              bij=(1._dp-tmp**(-pij%n)/(2._dp*pij%n))/sqrt(tmp)
              dbij=pij%beta*(-0.5_dp*tmp**(-1.5_dp)*(1._dp-(1._dp+1._dp/(2._dp*pij%n))*tmp**(-pij%n)))
            else if(tmp < pij%c4)then
              bij=1._dp
              dbij=0._dp
            else if(tmp < pij%c3)then
              bij=1._dp-tmp**pij%n/(2._dp*pij%n)
              dbij=-0.5_dp*pij%beta*tmp**(pij%n-1._dp)
            else
              tmp_n=tmp**pij%n
              bij=(1._dp+tmp_n)**(-1._dp/(2._dp*pij%n))
              dbij=-0.5_dp*(1._dp+tmp_n)**(-1._dp-1._dp/(2._dp*pij%n))*tmp_n/zeta
            end if

            !** attraction
            ex=exp(-pij%lambda2*r)
            fa=-pij%B*ex*fc
            dfa=pij%B*ex*(pij%lambda2*fc-dfc)
            etot=etot+0.5_dp*bij*fa
            fpair=fpair+0.5_dp*bij*dfa
            !** dE/dzeta
            pref=0.5_dp*fa*dbij

            !** force of the terms that depend on r_ij alone: -fpair along the unit vector
            !** from i to j on atom j, the opposite on i
            fjx=-fpair*ux(a); fjy=-fpair*uy(a); fjz=-fpair*uz(a)

            !** forces through zeta_ij: on j and on every k, and their sum off i
            if(pref /= 0._dp)then
              do b=1,nn
                if(b == a)cycle
                associate(pk=>Tersoff%p(ti,tj,nt(b)))
                  if(rr(b) >= pk%cut)cycle
                  cs=ux(a)*ux(b)+uy(a)*uy(b)+uz(a)*uz(b)
                  drij=r-rr(b)
                  call ters_exp(pk,drij,exd,dexd)
                  call ters_fc(pk,rr(b),fc,dfc)
                  hc=pk%costheta0-cs
                  g=pk%gamma*(1._dp+pk%c**2/pk%d**2-pk%c**2/(pk%d**2+hc**2))
                  dg=-2._dp*pk%gamma*pk%c**2*hc/(pk%d**2+hc**2)**2       ! dg/dcos
                  !** zeta term = fc(r_ik) g(cos) exd(r_ij - r_ik); its gradients:
                  t1=fc*dg*exd                     ! with respect to cos
                  t2=fc*g*dexd                     ! with respect to r_ij (minus that for r_ik)
                  t3=dfc*g*exd-t2                  ! with respect to r_ik
                  !** gradient with respect to the position of j and of k, times dE/dzeta
                  fkx=-pref*(t3*ux(b)+t1*(ux(a)-cs*ux(b))/rr(b))
                  fky=-pref*(t3*uy(b)+t1*(uy(a)-cs*uy(b))/rr(b))
                  fkz=-pref*(t3*uz(b)+t1*(uz(a)-cs*uz(b))/rr(b))
                  fjx=fjx-pref*(t2*ux(a)+t1*(ux(b)-cs*ux(a))/r)
                  fjy=fjy-pref*(t2*uy(a)+t1*(uy(b)-cs*uy(a))/r)
                  fjz=fjz-pref*(t2*uz(a)+t1*(uz(b)-cs*uz(a))/r)
                  k=nj(b)
                  pair_ax(k)=pair_ax(k)+fkx*minv(b)
                  pair_ay(k)=pair_ay(k)+fky*minv(b)
                  pair_az(k)=pair_az(k)+fkz*minv(b)
                  pair_ax(i)=pair_ax(i)-fkx*minv_i
                  pair_ay(i)=pair_ay(i)-fky*minv_i
                  pair_az(i)=pair_az(i)-fkz*minv_i
                end associate
              end do
            end if
            pair_ax(j)=pair_ax(j)+fjx*minv(a)
            pair_ay(j)=pair_ay(j)+fjy*minv(a)
            pair_az(j)=pair_az(j)+fjz*minv(a)
            pair_ax(i)=pair_ax(i)-fjx*minv_i
            pair_ay(i)=pair_ay(i)-fjy*minv_i
            pair_az(i)=pair_az(i)-fjz*minv_i
          end associate
        end do
      end do
      ePot=ePot+etot
    end associate

  contains

    !** cutoff function and its derivative
    pure subroutine ters_fc(q,r,fc,dfc)
      type(tersoff_param), intent(in) :: q
      real(dp), intent(in) :: r
      real(dp), intent(out) :: fc, dfc
      if(r < q%Rc-q%Dc)then
        fc=1._dp
        dfc=0._dp
      else if(r > q%Rc+q%Dc)then
        fc=0._dp
        dfc=0._dp
      else
        fc=0.5_dp*(1._dp-sin(PI_2*(r-q%Rc)/q%Dc))
        dfc=-(PI_4/q%Dc)*cos(PI_2*(r-q%Rc)/q%Dc)
      end if
    end subroutine ters_fc

    !** exp[lambda3^m (r_ij - r_ik)^m] and its derivative with respect to r_ij - r_ik,
    !** with the argument capped as in LAMMPS
    pure subroutine ters_exp(q,dr,ex,dex)
      type(tersoff_param), intent(in) :: q
      real(dp), intent(in) :: dr
      real(dp), intent(out) :: ex, dex
      real(dp) :: arg
      if(q%m == 3)then
        arg=(q%lambda3*dr)**3
      else
        arg=q%lambda3*dr
      end if
      if(arg > 69.0776_dp)then
        ex=1.e30_dp
      else if(arg < -69.0776_dp)then
        ex=0._dp
      else
        ex=exp(arg)
      end if
      if(q%m == 3)then
        dex=3._dp*q%lambda3**3*dr**2*ex
      else
        dex=q%lambda3*ex
      end if
    end subroutine ters_exp

  end subroutine forces_tersoff

  !=============================================================================================
  !** All non-bonded forces of force class 5: the pair styles, then the three-body styles.
  !** Both put the force of an interaction on all its atoms, also on ghosts (an
  !** interaction that crosses a rank boundary is computed on one rank only, see
  !** nlist_create and the three-body routines). They work on the arrays pair_ax/ay/az,
  !** which cover local and ghost slots; ghost_force_reverse then returns the ghost
  !** entries to the ranks that own the atoms, once for all styles, and the local part is
  !** copied to column 5 of the accelerations. The energy of both is in ePot(5).
  module subroutine compute_forces_nonbonded(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: ntot

    associate(ax=>mtk%ax(:,5), ay=>mtk%ay(:,5), az=>mtk%az(:,5), ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)
      ax=0._dp
      ay=0._dp
      az=0._dp
      ePot=0._dp

      if(.not. allocated(pair_ax))allocate(pair_ax(size(mtk%rx)), pair_ay(size(mtk%rx)), pair_az(size(mtk%rx)))
      ntot=nlocal+mtk%nghosts
      pair_ax(1:ntot)=0._dp
      pair_ay(1:ntot)=0._dp
      pair_az(1:ntot)=0._dp

      call mtk%compute_forces_pair
      call mtk%compute_forces_threebody

      call mtk%ghost_force_reverse(pair_ax, pair_ay, pair_az)
      ax(1:nlocal)=pair_ax(1:nlocal)
      ay(1:nlocal)=pair_ay(1:nlocal)
      az(1:nlocal)=pair_az(1:nlocal)
    end associate
  end subroutine compute_forces_nonbonded

  !=============================================================================================
  !** Pair styles: the C kernels (lj, lj/mdf, buck, buck/mdf, coul) and sw2. Adds to
  !** pair_ax/ay/az and ePot(5); called by compute_forces_nonbonded.
  module subroutine compute_forces_pair(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: mb, i, j
    real(dp) :: sw2_const(4)

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, box=>mtk%box, &
      rcutsq=>mtk%rcutsq, ePot=>mtk%ePot(5), nlocal=>mtk%nlocal)

      !** lj
      if(any(PairPotential%pair_style == 'lj'))then
        mb = size(nlist%list_lj, 1)
        call forces_lj_avx(rx, ry, rz, box, rcutsq, nlist%list_lj, nlist%Total_lj, mb, pair_ax, pair_ay, pair_az, ePot, &
          AtomType, AtomId, nlocal, PairPotential%epsilon, PairPotential%sigmasq, PairPotential%q1q2, MassInv, &
          NumberOfAtomTypes, alpha, alpha_by_sqrt_pi)
      end if

      !** lj mdf
      if(any(PairPotential%pair_style == 'lj/mdf'))then
        mb = size(nlist%list_lj_mdf, 1)
        call forces_lj_mdf_avx(rx, ry, rz, box, rcutsq, &
          nlist%list_lj_mdf, nlist%Total_lj_mdf, mb, pair_ax, pair_ay, pair_az, ePot, &
          AtomType, AtomId, nlocal, &
          PairPotential%epsilon, PairPotential%sigmasq, PairPotential%q1q2, &
          MassInv, NumberOfAtomTypes, alpha, alpha_by_sqrt_pi, &
          mtk%r_mdf, mtk%rcut)
      end if

      !** buck
      if(any(PairPotential%pair_style == 'buck'))then
        mb = size(nlist%list_buck, 1)
        call forces_buck_avx(rx, ry, rz, box, rcutsq, &
          nlist%list_buck, nlist%Total_buck, mb, pair_ax, pair_ay, pair_az, ePot, &
          AtomType, AtomId, nlocal, &
          PairPotential%A, PairPotential%rho, PairPotential%C, PairPotential%q1q2, &
          MassInv, NumberOfAtomTypes, alpha, alpha_by_sqrt_pi)
      end if

      !** buck mdf
      if(any(PairPotential%pair_style == 'buck/mdf'))then
        mb = size(nlist%list_buck_mdf, 1)
        call forces_buck_mdf_avx(rx, ry, rz, box, rcutsq, &
          nlist%list_buck_mdf, nlist%Total_buck_mdf, mb, pair_ax, pair_ay, pair_az, ePot, &
          AtomType, AtomId, nlocal, &
          PairPotential%A, PairPotential%rho, PairPotential%C, PairPotential%q1q2, &
          MassInv, NumberOfAtomTypes, alpha, alpha_by_sqrt_pi, &
          mtk%r_mdf, mtk%rcut)
      end if

      !** coul
      if(any(PairPotential%pair_style == 'coul'))then
        mb = size(nlist%list_coul, 1)
        call forces_coul_avx(rx, ry, rz, box, rcutsq, &
          nlist%list_coul, nlist%Total_coul, mb, pair_ax, pair_ay, pair_az, ePot, &
          AtomType, AtomId, nlocal, &
          PairPotential%q1q2, MassInv, NumberOfAtomTypes, alpha, alpha_by_sqrt_pi)
      end if

      !** sw2 (Fortran, two-body Stillinger-Weber term)
      !** sw2: C kernel; the Fortran routine if MDMTK_SW2_SCALAR is set
      if(any(PairPotential%pair_style == 'sw2'))then
        if(.not. allocated(sw2_tab))then
          allocate(sw2_tab(8,NumberOfAtomTypes,NumberOfAtomTypes))
          do j=1,NumberOfAtomTypes
            do i=1,NumberOfAtomTypes
              sw2_const=[SW_bigA*SW2_epsilon(i,j), SW2_sigma(i,j), SW_acut*SW2_sigma(i,j), SW_bigB*SW2_sigma(i,j)**4]
              sw2_tab(1:7:2,i,j)=real(sw2_const,pr)
              sw2_tab(2:8:2,i,j)=real(sw2_const-real(sw2_tab(1:7:2,i,j),dp),pr)
            end do
          end do
          call get_environment_variable('MDMTK_SW2_SCALAR',length=mb)
          sw2_scalar=(mb > 0)
        end if
        if(sw2_scalar)then
          call forces_sw2(mtk)
        else
          mb = size(nlist%list_sw2, 1)
          call forces_sw2_avx(rx, ry, rz, nlist%list_sw2, nlist%Total_sw2, mb, pair_ax, pair_ay, pair_az, ePot, &
            AtomType, AtomId, nlocal, sw2_tab, MassInv, NumberOfAtomTypes, real(SW_acut-0.01_dp,pr))
        end if
      end if
    end associate
  end subroutine compute_forces_pair

  !=============================================================================================
  !** Three-body styles: sw3 and tersoff. Adds to pair_ax/ay/az and ePot(5); called by
  !** compute_forces_nonbonded after the pair styles.
  module subroutine compute_forces_threebody(mtk)
    class(mtk_object), intent(inout) :: mtk

    if(.not. has_threebody)return
    if(SW3%used)call forces_sw3(mtk)
    if(Tersoff%used)call forces_tersoff(mtk)
  end subroutine compute_forces_threebody

  !=============================================================================================================================
  module subroutine compute_forces_spme4(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: atm,atype,i,j,k,kl,ierr,r,m,nreq
    integer :: jx(4),jy(4),jz(4)
    logical :: inside
    real(pr), dimension(3) :: u,z1,z2,z3,z4
    real(pr), dimension(3) :: z22,z23,z24,z25
    real(pr), dimension(3) :: z32,z33,z34,z35
    integer, dimension(3) :: iu
    real(pr), dimension(4,3) :: A, AAX
    real(pr), dimension(3) :: fvec
    real(pr) :: Volume, u_intra
    logical :: local(2)

    integer :: NumberOfSpecialBonds
    integer :: atm1, atm2, gid1, gid2, type1, type2, count_local
    real(pr) :: r12(3), r12sq, r12_m
    real(pr) :: q1q2,erfc_kr,fij, atmvirial

    real(pr) :: fac, qfac, Qr
    real(dp) :: ePot_self
    real(dp) :: ePot_buf(2)

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId, box=>mtk%box, &
      boxinv=>mtk%boxinv, ax=>mtk%ax(:,6), ay=>mtk%ay(:,6), az=>mtk%az(:,6), ePot=>mtk%ePot(6), &
      local_index=>mtk%local_index, ghost_index=>mtk%ghost_index, nlocal=>mtk%nlocal)

    Volume=box**3
    ePot=0._dp
    fac=1._pr/TWOPI/Volume


    ax=0._dp
    ay=0._dp
    az=0._dp
    !** Spread the charge of local atoms onto this rank's brick
    Qbrick = 0._dp

    do atm=1,nlocal
      atype=AtomType(AtomId(atm))
      u(1)=real(Kf,pr)*(rx(atm)*boxinv-real(floor(rx(atm)*boxinv),pr))
      u(2)=real(Kf,pr)*(ry(atm)*boxinv-real(floor(ry(atm)*boxinv),pr))
      u(3)=real(Kf,pr)*(rz(atm)*boxinv-real(floor(rz(atm)*boxinv),pr))
      u=modulo(u,real(Kf,pr))
      iu=floor(u)


      z1=u-iu
      A(1,1:3)=z1**3/6._pr
      AAX(1,1:3)=-3._pr*z1**2/6._pr

      z2=u-iu+1._pr
      z22=z2*z2
      z23=z22*z2
      A(2,1:3)=(-3._pr*z23+12._pr*(z22-z2)+4._pr)/6._pr
      AAX(2,1:3)=(9._pr*z22-24._pr*z2+12._pr)/6._pr

      z3=u-iu+2._pr
      z32=z3*z3
      z33=z32*z3
      A(3,1:3)=(3._pr*z33-24._pr*z32+60._pr*z3-44._pr)/6._pr
      AAX(3,1:3)=(-9._pr*z32+48._pr*z3-60._pr)/6._pr

      z4=4._pr-(u-iu+3._pr)
      A(4,1:3)=z4**3/6._pr
      AAX(4,1:3)=3._pr*z4**2/6._pr

      call brick_stencil(iu, jx, jy, jz, inside)
      if (.not. inside) then
        write(*,'(a,i0,a,i0,a,3f10.3)') ' ERROR: SPME stencil outside the grid brick of rank ', &
          myrank, ': atom ', AtomId(atm), ' at ', rx(atm), ry(atm), rz(atm)
        call mpi_abort(CART_COMM, 1, ierr)
      end if
!DIR$ UNROLL(4)
      do k=1,4
!DIR$ UNROLL(4)
        do j=1,4
!DIR$ UNROLL(4)
          do i=1,4
            m=jx(i)+jy(j)+jz(k)
            Qbrick(m)=Qbrick(m)+Charge(atype)*A(i,1)*A(j,2)*A(k,3)
          end do
        end do
      end do
    end do

    !** Brick -> FFT layout: send each FFT rank the brick cells it owns; owners sum what
    !** they receive (bricks of different ranks overlap in their margins)
    nreq = 0
    do r = 0, nprocs-1
      if (r == myrank .or. f_off(r+1) == f_off(r)) cycle
      nreq = nreq + 1
      call MPI_Irecv(f_buf(f_off(r)+1), f_off(r+1)-f_off(r), MPI_REAL, r, &
                     TAG_SPREAD, CART_COMM, xfer_req(nreq), ierr)
    end do
    do m = 1, size(b_idx)
      b_buf(m) = real(Qbrick(b_idx(m)), pr)
    end do
    do r = 0, nprocs-1
      if (r == myrank .or. b_off(r+1) == b_off(r)) cycle
      nreq = nreq + 1
      call MPI_Isend(b_buf(b_off(r)+1), b_off(r+1)-b_off(r), MPI_REAL, r, &
                     TAG_SPREAD, CART_COMM, xfer_req(nreq), ierr)
    end do
    f_buf(f_off(myrank)+1:f_off(myrank+1)) = b_buf(b_off(myrank)+1:b_off(myrank+1))
    call MPI_Waitall(nreq, xfer_req, MPI_STATUSES_IGNORE, ierr)

    Q_slab = 0._dp
    do m = 1, size(f_idx)
      Q_lin(f_idx(m)) = Q_lin(f_idx(m)) + f_buf(m)
    end do

    !** Distributed forward FFT (real to complex, transposed output)
    call fftw_mpi_execute_dft_r2c(Plan_f, Q_slab, Qinv_slab)

    !** PSI multiply + k-space energy (fac * PSI * |FFT(Q)|^2 over the full k-space;
    !** psi_wgt accounts for the half that is not stored)
    do kl=1,int(local_n1)
      do j=1,Kf
!DIR$ VECTOR ALWAYS
        do i=1,Kf/2+1
          ePot=ePot+fac*psi_wgt(i)*real(PSI(i,j,kl)*conjg(Qinv_slab(i,j,kl))*Qinv_slab(i,j,kl),dp)
          Qinv_slab(i,j,kl)=PSI(i,j,kl)*Qinv_slab(i,j,kl)
        end do
      end do
    end do
    !** Distributed backward FFT (complex to real, transposed input); Q_slab now holds
    !** the convolved grid
    call fftw_mpi_execute_dft_c2r(Plan_b, Qinv_slab, Q_slab)

    !** FFT layout -> brick: each owner sends every rank the cells in that rank's brick. Non-blocking; overlaps with the self and intramolecular terms below.
    nreq = 0
    do r = 0, nprocs-1
      if (r == myrank .or. b_off(r+1) == b_off(r)) cycle
      nreq = nreq + 1
      call MPI_Irecv(b_buf(b_off(r)+1), b_off(r+1)-b_off(r), MPI_REAL, r, &
                     TAG_FIELD, CART_COMM, xfer_req(nreq), ierr)
    end do
    do m = 1, size(f_idx)
      f_buf(m) = real(Q_lin(f_idx(m)), pr)
    end do
    do r = 0, nprocs-1
      if (r == myrank .or. f_off(r+1) == f_off(r)) cycle
      nreq = nreq + 1
      call MPI_Isend(f_buf(f_off(r)+1), f_off(r+1)-f_off(r), MPI_REAL, r, &
                     TAG_FIELD, CART_COMM, xfer_req(nreq), ierr)
    end do
    b_buf(b_off(myrank)+1:b_off(myrank+1)) = f_buf(f_off(myrank)+1:f_off(myrank+1))

    !** Self energy: local atoms only (overlaps with the grid transfer; does not touch Qbrick)
    ePot_self=0._dp
    do atm=1,nlocal
      atype=AtomType(AtomId(atm))
      ePot_self=ePot_self-alpha_by_sqrt_pi*Charge(atype)**2
    end do

    !** Intramolecular correction (overlaps with the grid transfer; does not touch Qbrick)
    !** Canonical owner is the rank where gid1 is local.
    !** Both atoms are guaranteed present (local or ghost) since bond lengths << ghost extent.
    NumberOfSpecialBonds=size(SpecialBondList,2)
    do k=1,NumberOfSpecialBonds
      gid1=SpecialBondList(1,k)
      gid2=SpecialBondList(2,k)

      local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0) /)
      if(.not. any(local))cycle
      if(local(1))then
        atm1=local_index(gid1)
      else
        atm1=ghost_index(gid1)
      end if
      if(local(2))then
        atm2=local_index(gid2)
      else
        atm2=ghost_index(gid2)
      end if
      type1=AtomType(gid1)
      type2=AtomType(gid2)
      r12(1)=rx(atm1)-rx(atm2)
      r12(2)=ry(atm1)-ry(atm2)
      r12(3)=rz(atm1)-rz(atm2)
      r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
      r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
      r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
      r12sq=r12(1)**2+r12(2)**2+r12(3)**2
      r12_m=sqrt(r12sq)
      q1q2=PairPotential%q1q2(type1,type2)/K_COULOMB
      erfc_kr=erfc(alpha*r12_m)
      atmvirial=((erfc_kr-1._pr)/r12_m +2._pr*alpha_by_sqrt_pi*exp(-(alpha*r12_m)**2))
      fij=q1q2*atmvirial/r12sq
      u_intra=-q1q2*(1._pr-erfc_kr)/r12_m
      if(local(1))then
        ax(atm1)=ax(atm1)+fij*r12(1)*MassInv(type1)
        ay(atm1)=ay(atm1)+fij*r12(2)*MassInv(type1)
        az(atm1)=az(atm1)+fij*r12(3)*MassInv(type1)
        ePot_self=ePot_self+u_intra/2._pr
      end if
      if(local(2))then
        ax(atm2)=ax(atm2)-fij*r12(1)*MassInv(type2)
        ay(atm2)=ay(atm2)-fij*r12(2)*MassInv(type2)
        az(atm2)=az(atm2)-fij*r12(3)*MassInv(type2)
        ePot_self=ePot_self+u_intra/2._pr
      end if
    end do

    !** Wait for the brick values, then unpack them for force interpolation
    call MPI_Waitall(nreq, xfer_req, MPI_STATUSES_IGNORE, ierr)
    do m = 1, size(b_idx)
      Qbrick(b_idx(m)) = b_buf(m)
    end do

    ! Force estimation: local atoms only; B-splines recomputed to avoid storing dQdx
    ! ax/ay/az already contain intramolecular contributions; accumulate with +=
    do atm=1,nlocal
      atype=AtomType(AtomId(atm))
      u(1)=real(Kf,pr)*(rx(atm)*boxinv-real(floor(rx(atm)*boxinv),pr))
      u(2)=real(Kf,pr)*(ry(atm)*boxinv-real(floor(ry(atm)*boxinv),pr))
      u(3)=real(Kf,pr)*(rz(atm)*boxinv-real(floor(rz(atm)*boxinv),pr))
      iu=floor(u)

      z1=u-iu
      A(1,1:3)=z1**3/6._pr
      AAX(1,1:3)=-3._pr*z1**2/6._pr

      z2=u-iu+1._pr
      z22=z2*z2
      z23=z22*z2
      A(2,1:3)=(-3._pr*z23+12._pr*(z22-z2)+4._pr)/6._pr
      AAX(2,1:3)=(9._pr*z22-24._pr*z2+12._pr)/6._pr

      z3=u-iu+2._pr
      z32=z3*z3
      z33=z32*z3
      A(3,1:3)=(3._pr*z33-24._pr*z32+60._pr*z3-44._pr)/6._pr
      AAX(3,1:3)=(-9._pr*z32+48._pr*z3-60._pr)/6._pr

      z4=4._pr-(u-iu+3._pr)
      A(4,1:3)=z4**3/6._pr
      AAX(4,1:3)=3._pr*z4**2/6._pr

      qfac = Charge(atype)*Kf*boxinv
      fvec=0._pr
      call brick_stencil(iu, jx, jy, jz, inside)
!DIR$ UNROLL(4)
      do k=1,4
!DIR$ UNROLL(4)
        do j=1,4
!DIR$ UNROLL(4)
          do i=1,4
            Qr = real(Qbrick(jx(i)+jy(j)+jz(k)),pr)
            fvec(1)=fvec(1)+qfac*AAX(i,1)*A(j,2)*A(k,3)*Qr
            fvec(2)=fvec(2)+qfac*A(i,1)*AAX(j,2)*A(k,3)*Qr
            fvec(3)=fvec(3)+qfac*A(i,1)*A(j,2)*AAX(k,3)*Qr
          end do
        end do
      end do
      ax(atm)=ax(atm)+fvec(1)/(Volume*PI)*MassInv(atype)
      ay(atm)=ay(atm)+fvec(2)/(Volume*PI)*MassInv(atype)
      az(atm)=az(atm)+fvec(3)/(Volume*PI)*MassInv(atype)
    end do

    ePot_buf(1) = ePot
    ePot_buf(2) = ePot_self
    call MPI_Allreduce(MPI_IN_PLACE, ePot_buf, 2, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)
    ePot      = ePot_buf(1)
    ePot_self = ePot_buf(2)
    ePot=ePot+ePot_self

    !** Convert energy units
    ax=K_COULOMB*ax
    ay=K_COULOMB*ay
    az=K_COULOMB*az
    ePot=K_COULOMB*ePot

    end associate

  end subroutine compute_forces_spme4

  !=============================================================================================================================
  module subroutine compute_forces_bond(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: i, btype, type1,type2, ntypes
    integer :: atm1,atm2,gid1,gid2
    real(pr) :: r0, kb, fij, r12sq, r12_m
    real(pr), dimension(3) :: r12, force
    real(pr) :: u
    logical :: local(2)

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, box=>mtk%box, &
      boxinv=>mtk%boxinv, ax=>mtk%ax(:,1), ay=>mtk%ay(:,1), az=>mtk%az(:,1), ePot=>mtk%ePot(1), &
      local_index=>mtk%local_index, ghost_index=>mtk%ghost_index, nlocal=>mtk%nlocal)

      ePot=0._dp
      ax=0._dp
      ay=0._dp
      az=0._dp

      if(.not. allocated(Bond))return
      ntypes=size(Bond)
      do btype=1,ntypes
        select case(trim(BondPotential(btype)%style))
        case ('harmonic')
          r0=BondPotential(btype)%arg(1)
          kb=BondPotential(btype)%arg(2)
          do i=1,Bond(btype)%Total
            gid1=Bond(btype)%AtomNumber(1,i)
            gid2=Bond(btype)%AtomNumber(2,i)

            local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0) /)
            !** no atom of this term is on this rank: nothing to compute here
            if(.not. any(local))cycle
            if(local(1))then
              atm1=local_index(gid1)
            else
              atm1=ghost_index(gid1)
            end if
            if(local(2))then
              atm2=local_index(gid2)
            else
              atm2=ghost_index(gid2)
            end if
            type1=AtomType(gid1)
            type2=AtomType(gid2)
            r12(1)=rx(atm1)-rx(atm2)
            r12(2)=ry(atm1)-ry(atm2)
            r12(3)=rz(atm1)-rz(atm2)
            r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
            r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
            r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
            r12sq=r12(1)**2+r12(2)**2+r12(3)**2
            r12_m=sqrt(r12sq)
            u=kb*(r12_m-r0)**2
            fij=-2._pr*kb*(r12_m-r0)/r12_m
            force(1)=fij*r12(1)
            force(2)=fij*r12(2)
            force(3)=fij*r12(3)
            if(local(1))then
              ax(atm1)=ax(atm1)+force(1)*MassInv(type1)
              ay(atm1)=ay(atm1)+force(2)*MassInv(type1)
              az(atm1)=az(atm1)+force(3)*MassInv(type1)
              ePot=ePot+u/2._pr
            end if
            if(local(2))then
              ax(atm2)=ax(atm2)-force(1)*MassInv(type2)
              ay(atm2)=ay(atm2)-force(2)*MassInv(type2)
              az(atm2)=az(atm2)-force(3)*MassInv(type2)
              ePot=ePot+u/2._pr
            end if
          end do
        end select
      end do
    end associate
  end subroutine compute_forces_bond

  module subroutine compute_forces_angle(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: i, atype, type1,type2, type3, ntypes
    integer :: atm1,atm2, atm3, gid1,gid2,gid3
    real(pr) :: theta0, ktheta, costheta, sintheta, theta, fij
    real(pr) :: r12sq, r12_m, r32sq, r32_m
    real(pr), dimension(3) :: r12, r32, force1, force3
    real(pr) :: u
    logical :: local(3)

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, box=>mtk%box, &
      boxinv=>mtk%boxinv, ax=>mtk%ax(:,2), ay=>mtk%ay(:,2), az=>mtk%az(:,2), ePot=>mtk%ePot(2), &
      local_index=>mtk%local_index, ghost_index=>mtk%ghost_index, nlocal=>mtk%nlocal)

      ePot=0._dp
      ax=0._dp
      ay=0._dp
      az=0._dp

      if(.not. allocated(Angle))return
      ntypes=size(Angle)
      do atype=1,ntypes
        select case(trim(AnglePotential(atype)%style))
        case ('harmonic')
          theta0=AnglePotential(atype)%arg(1)
          ktheta=AnglePotential(atype)%arg(2)
          do i=1,Angle(atype)%Total
            gid1=Angle(atype)%AtomNumber(1,i)
            gid2=Angle(atype)%AtomNumber(2,i)
            gid3=Angle(atype)%AtomNumber(3,i)

            local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0), (local_index(gid3) /= 0)/)
            !** no atom of this term is on this rank: nothing to compute here
            if(.not. any(local))cycle
            if(local(1))then
              atm1=local_index(gid1)
            else
              atm1=ghost_index(gid1)
            end if
            if(local(2))then
              atm2=local_index(gid2)
            else
              atm2=ghost_index(gid2)
            end if
            if(local(3))then
              atm3=local_index(gid3)
            else
              atm3=ghost_index(gid3)
            end if
            type1=AtomType(gid1)
            type2=AtomType(gid2)
            type3=AtomType(gid3)
            r12(1)=rx(atm1)-rx(atm2)
            r12(2)=ry(atm1)-ry(atm2)
            r12(3)=rz(atm1)-rz(atm2)
            r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
            r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
            r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
            r12sq=r12(1)**2+r12(2)**2+r12(3)**2
            r12_m=sqrt(r12sq)
            r32(1)=rx(atm3)-rx(atm2)
            r32(2)=ry(atm3)-ry(atm2)
            r32(3)=rz(atm3)-rz(atm2)
            r32(1)=r32(1)-box*real(floor(r32(1)*boxinv+0.5_pr),pr)
            r32(2)=r32(2)-box*real(floor(r32(2)*boxinv+0.5_pr),pr)
            r32(3)=r32(3)-box*real(floor(r32(3)*boxinv+0.5_pr),pr)
            r32sq=r32(1)**2+r32(2)**2+r32(3)**2
            r32_m=sqrt(r32sq)

            costheta=dot_product(r12,r32)/(r12_m*r32_m)
            sintheta=sqrt(1._pr-costheta**2)
            theta=acos(costheta)

            u=ktheta*(theta-theta0)**2
            fij=2._pr*ktheta*(theta-theta0)/sintheta

            force1(1)=fij*(r32(1)/(r12_m*r32_m)-costheta*r12(1)/r12sq)
            force1(2)=fij*(r32(2)/(r12_m*r32_m)-costheta*r12(2)/r12sq)
            force1(3)=fij*(r32(3)/(r12_m*r32_m)-costheta*r12(3)/r12sq)
            force3(1)=fij*(r12(1)/(r12_m*r32_m)-costheta*r32(1)/r32sq)
            force3(2)=fij*(r12(2)/(r12_m*r32_m)-costheta*r32(2)/r32sq)
            force3(3)=fij*(r12(3)/(r12_m*r32_m)-costheta*r32(3)/r32sq)
            if(local(1))then
              ax(atm1)=ax(atm1)+force1(1)*MassInv(type1)
              ay(atm1)=ay(atm1)+force1(2)*MassInv(type1)
              az(atm1)=az(atm1)+force1(3)*MassInv(type1)
              ePot=ePot+u/3._pr
            end if
            if(local(3))then
              ax(atm3)=ax(atm3)+force3(1)*MassInv(type3)
              ay(atm3)=ay(atm3)+force3(2)*MassInv(type3)
              az(atm3)=az(atm3)+force3(3)*MassInv(type3)
              ePot=ePot+u/3._pr
            end if
            if(local(2))then
              ax(atm2)=ax(atm2)-(force1(1)+force3(1))*MassInv(type2)
              ay(atm2)=ay(atm2)-(force1(2)+force3(2))*MassInv(type2)
              az(atm2)=az(atm2)-(force1(3)+force3(3))*MassInv(type2)
              ePot=ePot+u/3._pr
            end if
          end do
        end select
      end do
    end associate
  end subroutine compute_forces_angle

  module subroutine compute_forces_dihedral(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: i, dtype, type1, type2, type3, type4, ntypes
    integer :: atm1, atm2, atm3, atm4, gid1, gid2, gid3, gid4
    real(pr) :: k1, k2, k3, k4
    real(pr) :: fij, cosphi, cos2phi, cos3phi, cos4phi, m, n
    real(pr), dimension(3) :: r12, r23, r34, mvec, nvec
    real(pr), dimension(3) :: f1, f2, force1, force2, force3, force4
    real(pr) :: u
    logical :: local(4)

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, box=>mtk%box, &
      boxinv=>mtk%boxinv, ax=>mtk%ax(:,3), ay=>mtk%ay(:,3), az=>mtk%az(:,3), ePot=>mtk%ePot(3), &
      local_index=>mtk%local_index, ghost_index=>mtk%ghost_index, nlocal=>mtk%nlocal)

      ePot=0._dp
      ax=0._dp
      ay=0._dp
      az=0._dp

      if(.not. allocated(Dihedral))return
      ntypes=size(Dihedral)
      do dtype=1,ntypes
        select case(trim(DihedralPotential(dtype)%style))
        case ('opls')
          k1=DihedralPotential(dtype)%arg(1)
          k2=DihedralPotential(dtype)%arg(2)
          k3=DihedralPotential(dtype)%arg(3)
          k4=DihedralPotential(dtype)%arg(4)
          do i=1,Dihedral(dtype)%Total
            gid1=Dihedral(dtype)%AtomNumber(1,i)
            gid2=Dihedral(dtype)%AtomNumber(2,i)
            gid3=Dihedral(dtype)%AtomNumber(3,i)
            gid4=Dihedral(dtype)%AtomNumber(4,i)

            local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0), (local_index(gid3) /= 0), (local_index(gid4) /=0) /)
            !** no atom of this term is on this rank: nothing to compute here
            if(.not. any(local))cycle
            if(local(1))then
              atm1=local_index(gid1)
            else
              atm1=ghost_index(gid1)
            end if
            if(local(2))then
              atm2=local_index(gid2)
            else
              atm2=ghost_index(gid2)
            end if
            if(local(3))then
              atm3=local_index(gid3)
            else
              atm3=ghost_index(gid3)
            end if
            if(local(4))then
              atm4=local_index(gid4)
            else
              atm4=ghost_index(gid4)
            end if

            type1=AtomType(gid1)
            type2=AtomType(gid2)
            type3=AtomType(gid3)
            type4=AtomType(gid4)
            r12(1)=rx(atm1)-rx(atm2)
            r12(2)=ry(atm1)-ry(atm2)
            r12(3)=rz(atm1)-rz(atm2)
            r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
            r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
            r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
            r23(1)=rx(atm2)-rx(atm3)
            r23(2)=ry(atm2)-ry(atm3)
            r23(3)=rz(atm2)-rz(atm3)
            r23(1)=r23(1)-box*real(floor(r23(1)*boxinv+0.5_pr),pr)
            r23(2)=r23(2)-box*real(floor(r23(2)*boxinv+0.5_pr),pr)
            r23(3)=r23(3)-box*real(floor(r23(3)*boxinv+0.5_pr),pr)
            r34(1)=rx(atm3)-rx(atm4)
            r34(2)=ry(atm3)-ry(atm4)
            r34(3)=rz(atm3)-rz(atm4)
            r34(1)=r34(1)-box*real(floor(r34(1)*boxinv+0.5_pr),pr)
            r34(2)=r34(2)-box*real(floor(r34(2)*boxinv+0.5_pr),pr)
            r34(3)=r34(3)-box*real(floor(r34(3)*boxinv+0.5_pr),pr)

            mvec=CROSS_PRODUCT(r12,r23)
            m=sqrt(mvec(1)**2+mvec(2)**2+mvec(3)**2)
            mvec=mvec/m
            nvec=CROSS_PRODUCT(r23,r34)
            n=sqrt(nvec(1)**2+nvec(2)**2+nvec(3)**2)
            nvec=nvec/n

            cosphi=dot_product(mvec,nvec)
            cos2phi=2._pr*cosphi**2-1._pr
            cos3phi=4._pr*cosphi**3-3._pr*cosphi
            cos4phi=2._pr*cos2phi**2-1._pr

            f1=CROSS_PRODUCT(nvec,mvec)
            f1=CROSS_PRODUCT(mvec,f1)/m
            f2=CROSS_PRODUCT(mvec,nvec)
            f2=CROSS_PRODUCT(nvec,f2)/n

            force1=CROSS_PRODUCT(r23,f1)
            force2=CROSS_PRODUCT(f1,(r12+r23))+CROSS_PRODUCT(r34,f2)
            force3=CROSS_PRODUCT(f2,(r34+r23))+CROSS_PRODUCT(r12,f1)
            force4=CROSS_PRODUCT(r23,f2)

            u=0.5_pr*(k1*(1+cosphi)+k2*(1-cos2phi)+k3*(1+cos3phi)+k4*(1-cos4phi))
            fij=0.5_pr*k1-2._pr*k2*cosphi+k3*(6._pr*cosphi**2-1.5_pr)-8._pr*k4*cos2phi*cosphi

            if(local(1))then
              ax(atm1)=ax(atm1)+fij*force1(1)*MassInv(type1)
              ay(atm1)=ay(atm1)+fij*force1(2)*MassInv(type1)
              az(atm1)=az(atm1)+fij*force1(3)*MassInv(type1)
              ePot=ePot+u/4._pr
            end if
            if(local(2))then
              ax(atm2)=ax(atm2)+fij*force2(1)*MassInv(type2)
              ay(atm2)=ay(atm2)+fij*force2(2)*MassInv(type2)
              az(atm2)=az(atm2)+fij*force2(3)*MassInv(type2)
              ePot=ePot+u/4._pr
            end if
            if(local(3))then
              ax(atm3)=ax(atm3)+fij*force3(1)*MassInv(type3)
              ay(atm3)=ay(atm3)+fij*force3(2)*MassInv(type3)
              az(atm3)=az(atm3)+fij*force3(3)*MassInv(type3)
              ePot=ePot+u/4._pr
            end if
            if(local(4))then
              ax(atm4)=ax(atm4)+fij*force4(1)*MassInv(type4)
              ay(atm4)=ay(atm4)+fij*force4(2)*MassInv(type4)
              az(atm4)=az(atm4)+fij*force4(3)*MassInv(type4)
              ePot=ePot+u/4._pr
            end if
          end do
        end select
      end do
    end associate
  end subroutine compute_forces_dihedral

  module subroutine compute_forces_improper(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: i, itype, type1, type2, type3, type4, ntypes
    integer :: atm1, atm2, atm3, atm4, gid1, gid2, gid3, gid4
    real(pr) :: K, K2, K4
    integer :: d
    real(pr) :: fij, cosphi, cos2phi, cos3phi, cos4phi, m, n, dsq, msq, TP
    real(pr), dimension(3) :: r12, r23, r34, r13, r24, mvec, nvec
    real(pr), dimension(3) :: f1, f2, force1, force2, force3, force4
    real(pr) :: u
    logical :: local(4)

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomType=>mtk%AtomType, box=>mtk%box, &
      boxinv=>mtk%boxinv, ax=>mtk%ax(:,4), ay=>mtk%ay(:,4), az=>mtk%az(:,4), ePot=>mtk%ePot(4), &
      local_index=>mtk%local_index, ghost_index=>mtk%ghost_index, nlocal=>mtk%nlocal)

      ePot=0._dp
      ax=0._dp
      ay=0._dp
      az=0._dp

      if(.not. allocated(Improper))return
      ntypes=size(Improper)
      do itype=1,ntypes
        select case(trim(ImproperPotential(itype)%style))
        case ('cvff_2')
          K=ImproperPotential(itype)%arg(1)
          d=ImproperPotential(itype)%iarg(1)
          do i=1,Improper(itype)%Total
            gid1=Improper(itype)%AtomNumber(1,i)
            gid2=Improper(itype)%AtomNumber(2,i)
            gid3=Improper(itype)%AtomNumber(3,i)
            gid4=Improper(itype)%AtomNumber(4,i)

            local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0), (local_index(gid3) /= 0), (local_index(gid4)) /=0 /)
            !** no atom of this term is on this rank: nothing to compute here
            if(.not. any(local))cycle
            if(local(1))then
              atm1=local_index(gid1)
            else
              atm1=ghost_index(gid1)
            end if
            if(local(2))then
              atm2=local_index(gid2)
            else
              atm2=ghost_index(gid2)
            end if
            if(local(3))then
              atm3=local_index(gid3)
            else
              atm3=ghost_index(gid3)
            end if
            if(local(4))then
              atm4=local_index(gid4)
            else
              atm4=ghost_index(gid4)
            end if

            type1=AtomType(gid1)
            type2=AtomType(gid2)
            type3=AtomType(gid3)
            type4=AtomType(gid4)
            r12(1)=rx(atm1)-rx(atm2)
            r12(2)=ry(atm1)-ry(atm2)
            r12(3)=rz(atm1)-rz(atm2)
            r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
            r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
            r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
            r23(1)=rx(atm2)-rx(atm3)
            r23(2)=ry(atm2)-ry(atm3)
            r23(3)=rz(atm2)-rz(atm3)
            r23(1)=r23(1)-box*real(floor(r23(1)*boxinv+0.5_pr),pr)
            r23(2)=r23(2)-box*real(floor(r23(2)*boxinv+0.5_pr),pr)
            r23(3)=r23(3)-box*real(floor(r23(3)*boxinv+0.5_pr),pr)
            r34(1)=rx(atm3)-rx(atm4)
            r34(2)=ry(atm3)-ry(atm4)
            r34(3)=rz(atm3)-rz(atm4)
            r34(1)=r34(1)-box*real(floor(r34(1)*boxinv+0.5_pr),pr)
            r34(2)=r34(2)-box*real(floor(r34(2)*boxinv+0.5_pr),pr)
            r34(3)=r34(3)-box*real(floor(r34(3)*boxinv+0.5_pr),pr)

            mvec=CROSS_PRODUCT(r12,r23)
            m=sqrt(mvec(1)**2+mvec(2)**2+mvec(3)**2)
            mvec=mvec/m
            nvec=CROSS_PRODUCT(r23,r34)
            n=sqrt(nvec(1)**2+nvec(2)**2+nvec(3)**2)
            nvec=nvec/n

            cosphi=dot_product(mvec,nvec)
            cos2phi=2._pr*cosphi**2-1._pr

            f1=CROSS_PRODUCT(nvec,mvec)
            f1=CROSS_PRODUCT(mvec,f1)/m
            f2=CROSS_PRODUCT(mvec,nvec)
            f2=CROSS_PRODUCT(nvec,f2)/n

            force1=CROSS_PRODUCT(r23,f1)
            force2=CROSS_PRODUCT(f1,(r12+r23))+CROSS_PRODUCT(r34,f2)
            force3=CROSS_PRODUCT(f2,(r34+r23))+CROSS_PRODUCT(r12,f1)
            force4=CROSS_PRODUCT(r23,f2)

            u=K*(1._pr+d*cos2phi)
            fij=4._pr*K*d*cosphi

            if(local(1))then
              ax(atm1)=ax(atm1)+fij*force1(1)*MassInv(type1)
              ay(atm1)=ay(atm1)+fij*force1(2)*MassInv(type1)
              az(atm1)=az(atm1)+fij*force1(3)*MassInv(type1)
              ePot=ePot+u/4._pr
            end if
            if(local(2))then
              ax(atm2)=ax(atm2)+fij*force2(1)*MassInv(type2)
              ay(atm2)=ay(atm2)+fij*force2(2)*MassInv(type2)
              az(atm2)=az(atm2)+fij*force2(3)*MassInv(type2)
              ePot=ePot+u/4._pr
            end if
            if(local(3))then
              ax(atm3)=ax(atm3)+fij*force3(1)*MassInv(type3)
              ay(atm3)=ay(atm3)+fij*force3(2)*MassInv(type3)
              az(atm3)=az(atm3)+fij*force3(3)*MassInv(type3)
              ePot=ePot+u/4._pr
            end if
            if(local(4))then
              ax(atm4)=ax(atm4)+fij*force4(1)*MassInv(type4)
              ay(atm4)=ay(atm4)+fij*force4(2)*MassInv(type4)
              az(atm4)=az(atm4)+fij*force4(3)*MassInv(type4)
              ePot=ePot+u/4._pr
            end if

          end do
        case ('distance')
          K2=ImproperPotential(itype)%arg(1)
          K4=ImproperPotential(itype)%arg(2)
          do i=1,Improper(itype)%Total
            gid1=Improper(itype)%AtomNumber(1,i)
            gid2=Improper(itype)%AtomNumber(2,i)
            gid3=Improper(itype)%AtomNumber(3,i)
            gid4=Improper(itype)%AtomNumber(4,i)

            local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0), (local_index(gid3) /= 0), (local_index(gid4)) /=0 /)
            !** no atom of this term is on this rank: nothing to compute here
            if(.not. any(local))cycle
            if(local(1))then
              atm1=local_index(gid1)
            else
              atm1=ghost_index(gid1)
            end if
            if(local(2))then
              atm2=local_index(gid2)
            else
              atm2=ghost_index(gid2)
            end if
            if(local(3))then
              atm3=local_index(gid3)
            else
              atm3=ghost_index(gid3)
            end if
            if(local(4))then
              atm4=local_index(gid4)
            else
              atm4=ghost_index(gid4)
            end if

            type1=AtomType(gid1)
            type2=AtomType(gid2)
            type3=AtomType(gid3)
            type4=AtomType(gid4)
            r12(1)=rx(atm1)-rx(atm2)
            r12(2)=ry(atm1)-ry(atm2)
            r12(3)=rz(atm1)-rz(atm2)
            r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
            r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
            r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
            r23(1)=rx(atm2)-rx(atm3)
            r23(2)=ry(atm2)-ry(atm3)
            r23(3)=rz(atm2)-rz(atm3)
            r23(1)=r23(1)-box*real(floor(r23(1)*boxinv+0.5_pr),pr)
            r23(2)=r23(2)-box*real(floor(r23(2)*boxinv+0.5_pr),pr)
            r23(3)=r23(3)-box*real(floor(r23(3)*boxinv+0.5_pr),pr)
            r34(1)=rx(atm3)-rx(atm4)
            r34(2)=ry(atm3)-ry(atm4)
            r34(3)=rz(atm3)-rz(atm4)
            r34(1)=r34(1)-box*real(floor(r34(1)*boxinv+0.5_pr),pr)
            r34(2)=r34(2)-box*real(floor(r34(2)*boxinv+0.5_pr),pr)
            r34(3)=r34(3)-box*real(floor(r34(3)*boxinv+0.5_pr),pr)
            r13=r12+r23
            r24=r23+r34

            mvec=CROSS_PRODUCT(r23,r34)
            msq=mvec(1)**2+mvec(2)**2+mvec(3)**2
            TP=dot_product(r12,mvec)/msq
            nvec=TP*mvec
            dsq=(dot_product(r12,mvec))**2/msq

            force1=2._pr*nvec
            force2=-2._pr*TP*CROSS_PRODUCT(r13-nvec,r34)
            force3=2._pr*TP*CROSS_PRODUCT(r12-nvec,r24)
            force4=-2._pr*TP*CROSS_PRODUCT(r12-nvec,r23)

            u=(K2*dsq+K4*dsq*dsq)
            fij=-K2-2._pr*K4*dsq

            if(local(1))then
              ax(atm1)=ax(atm1)+fij*force1(1)*MassInv(type1)
              ay(atm1)=ay(atm1)+fij*force1(2)*MassInv(type1)
              az(atm1)=az(atm1)+fij*force1(3)*MassInv(type1)
              ePot=ePot+u/4._pr
            end if
            if(local(2))then
              ax(atm2)=ax(atm2)+fij*force2(1)*MassInv(type2)
              ay(atm2)=ay(atm2)+fij*force2(2)*MassInv(type2)
              az(atm2)=az(atm2)+fij*force2(3)*MassInv(type2)
              ePot=ePot+u/4._pr
            end if
            if(local(3))then
              ax(atm3)=ax(atm3)+fij*force3(1)*MassInv(type3)
              ay(atm3)=ay(atm3)+fij*force3(2)*MassInv(type3)
              az(atm3)=az(atm3)+fij*force3(3)*MassInv(type3)
              ePot=ePot+u/4._pr
            end if
            if(local(4))then
              ax(atm4)=ax(atm4)+fij*force4(1)*MassInv(type4)
              ay(atm4)=ay(atm4)+fij*force4(2)*MassInv(type4)
              az(atm4)=az(atm4)+fij*force4(3)*MassInv(type4)
              ePot=ePot+u/4._pr
            end if
          end do
        end select
      end do

    end associate
  end subroutine compute_forces_improper

end submodule forces

