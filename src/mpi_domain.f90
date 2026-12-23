submodule(mtk_class) mpi_domain
  !*************************************************************************
  !**  3D Cartesian domain decomposition for the SPC/Fw water MD code.    **
  !**  Patterned on LJ/mpi_domain.f90; adapted for:                        **
  !**    - mixed precision (pr positions/velocities, dp accelerations)     **
  !**    - per-atom global-ID tracking for bonded / PME / exclusion lookups**
  !**    - ghost extent = rcut + neigh_skin                                **
  !**  Accelerations are NOT shipped on migration — they are recomputed in **
  !**  the integrator right after migration.                               **
  !*************************************************************************
  use mpi_f08, only: MPI_Comm_size, MPI_Comm_rank, MPI_Dims_create, MPI_Cart_create, MPI_Cart_coords, &
    MPI_Cart_shift, MPI_Cart_rank, MPI_Send, MPI_Recv, MPI_Sendrecv, MPI_Bcast, MPI_Gather, MPI_Gatherv, &
    MPI_Abort, MPI_Finalize, MPI_INTEGER, MPI_REAL, MPI_DOUBLE_PRECISION, MPI_STATUS_IGNORE, MPI_Allreduce, &
    MPI_IN_PLACE, MPI_SUM
  implicit none

  integer, dimension(3) :: dims, coords
  integer, dimension(6) :: face_neighbors  ! -x,+x,-y,+y,-z,+z

  ! Number of ghost-exchange hops per dimension: ceiling(rskin/domain width).
  ! More than one hop is needed when a sub-domain is thinner than the ghost extent.
  integer :: nhop(3), nhop_max

  ! Saved ghost-exchange metadata reused by ghost_update between rebuilds, indexed (hop, dim)
  integer, dimension(:,:), allocatable :: ns_lo_sv, ns_hi_sv, nr_lo_sv, nr_hi_sv
  integer, dimension(:,:), allocatable :: recv_hi_slot, recv_lo_slot
  real(pr) :: wrap_lo_off(3), wrap_hi_off(3)

  real(pr), dimension(:,:), allocatable :: slo, shi, rlo, rhi
  ! Buffers of ghost_force_reverse: forces sent back to the high / low neighbor and
  ! forces received for the atoms of idx_lo / idx_hi
  real(dp), dimension(:,:), allocatable :: fs_hi, fs_lo, fr_lo, fr_hi
  integer, dimension(:), allocatable :: gslo, gshi, grlo, grhi
  real(pr), dimension(:,:), allocatable :: slo_m, shi_m, rlo_m, rhi_m
  integer, dimension(:), allocatable :: gslo_m, gshi_m, grlo_m, grhi_m
  ! Send-index lists, one per dimension, concatenated over hops
  integer, dimension(:,:), allocatable  :: idx_lo, idx_hi

  ! Bonded-only ghost update (ghost_update_bonded): the subset of each hop's send list
  ! that lies within rbond of the face and is itself fresh. Indexed like the full lists.
  !   nsb_*_sv / nrb_*_sv : send / receive counts per (hop, dim)
  !   bidx_lo, bidx_hi    : atoms to send, one list per dimension, concatenated over hops
  !   bslot_hi, bslot_lo  : slots the received positions go to, same layout
  !   kslo..krhi          : positions of the subset inside the full hop message
  integer, dimension(:,:), allocatable :: nsb_lo_sv, nsb_hi_sv, nrb_lo_sv, nrb_hi_sv
  integer, dimension(:,:), allocatable :: bidx_lo, bidx_hi, bslot_lo, bslot_hi
  integer, dimension(:), allocatable :: kslo, kshi, krlo, krhi

contains

  !---------------------------------------------------------------------------
  module subroutine setup_mpi_domain(mtk,MPI_Communicator)
    class(mtk_object), intent(inout) :: mtk
    type(MPI_Comm), intent(in) :: MPI_Communicator

    integer :: ierr, d, src, dest
    logical :: periods(3)

    real(pr) :: ghost_vol, migrate_vol, vol, rskin
    integer :: max_buf

    associate(NumberOfAtoms=>mtk%NumberOfAtoms, box=>mtk%box, rcut=>mtk%rcut, neigh_skin=>mtk%neigh_skin)
      !** Initialize mpi and get information such as number of processors and rank
      call mpi_comm_size(MPI_Communicator, nprocs, ierr)
      call mpi_comm_rank(MPI_Communicator, myrank, ierr)

      !** Automatically partition the total number of processes into domains along each dimension
      dims = 0
      call mpi_dims_create(nprocs, 3, dims, ierr)

      !** Create Cartesian communicator from MPI_Communicator
      periods = .true.
      call mpi_cart_create(MPI_Communicator, 3, dims, periods, .false., CART_COMM, ierr)
      !** Get cartesian coordinates for each rank
      call mpi_cart_coords(CART_COMM, myrank, 3, coords, ierr)

      !** Get the face neighbors using mpi_cart_shift
      do d = 1, 3
        call mpi_cart_shift(CART_COMM, d-1, 1, src, dest, ierr)
        face_neighbors(2*d-1) = src
        face_neighbors(2*d)   = dest
      end do

      !** domain boundaries, ghost hops and wrapping shifts for the box length
      call set_domain_bounds(mtk,nhop)
      !** ghost extent (see set_domain_bounds)
      rskin=mtk%rcut+mtk%neigh_skin+rigid_dmax
      nhop_max = maxval(nhop)
      allocate(ns_lo_sv(nhop_max,3), ns_hi_sv(nhop_max,3), nr_lo_sv(nhop_max,3), nr_hi_sv(nhop_max,3))
      allocate(recv_hi_slot(nhop_max,3), recv_lo_slot(nhop_max,3))

      !** Plimpton sequential exchange: by dimension d, ntotal includes ghosts from earlier
      !** dimensions, so the hi-face slab in d spans the extended area of all prior dims.
      !** Use the largest such slab: (Lx+2r)*(Ly+2r)*r for the last dimension.
      ghost_vol=maxval((/(domhi(1)-domlo(1)+2._pr*rskin)*(domhi(2)-domlo(2)+2._pr*rskin),&
                   (domhi(1)-domlo(1)+2._pr*rskin)*(domhi(3)-domlo(3)+2._pr*rskin),&
                   (domhi(2)-domlo(2)+2._pr*rskin)*(domhi(3)-domlo(3)+2._pr*rskin)/))*rskin
      vol=box**3
      max_buf=int(ghost_vol/vol*real(NumberOfAtoms,pr))*2   !** Twice the average number
      allocate(slo(3,max_buf), shi(3,max_buf), rlo(3,max_buf), rhi(3,max_buf))
      allocate(fs_hi(3,max_buf), fs_lo(3,max_buf), fr_lo(3,max_buf), fr_hi(3,max_buf))
      allocate(gslo(max_buf), gshi(max_buf), grlo(max_buf), grhi(max_buf))
      allocate(idx_lo(max_buf*nhop_max,3), idx_hi(max_buf*nhop_max,3))
      allocate(nsb_lo_sv(nhop_max,3), nsb_hi_sv(nhop_max,3), nrb_lo_sv(nhop_max,3), nrb_hi_sv(nhop_max,3))
      allocate(bidx_lo(max_buf*nhop_max,3), bidx_hi(max_buf*nhop_max,3))
      allocate(bslot_lo(max_buf*nhop_max,3), bslot_hi(max_buf*nhop_max,3))
      allocate(kslo(max_buf), kshi(max_buf), krlo(max_buf), krhi(max_buf))
      migrate_vol=maxval((/(domhi(1)-domlo(1))*(domhi(2)-domlo(2)),&
                   (domhi(1)-domlo(1))*(domhi(3)-domlo(3)),&
                   (domhi(2)-domlo(2))*(domhi(3)-domlo(3))/))*neigh_skin
      max_buf=int(migrate_vol/vol*real(NumberOfAtoms,pr))*3   !** Twice the average number
      allocate(slo_m(6,max_buf), shi_m(6,max_buf), rlo_m(6,max_buf), rhi_m(6,max_buf))
      allocate(gslo_m(max_buf), gshi_m(max_buf), grlo_m(max_buf), grhi_m(max_buf))
      
      if (myrank == 0) write(*,'(a,3i4)') ' MPI Cartesian grid:', dims
      if (myrank == 0 .and. nhop_max > 1) write(*,'(a,3i4)') ' Ghost exchange hops:', nhop
    end associate

  end subroutine setup_mpi_domain

  !---------------------------------------------------------------------------
  ! What the decomposition takes from the box length: the bounds of this
  ! rank's sub-domain (domlo, domhi), the shifts that wrap coordinates sent
  ! across the faces of the box, and hops, the number of ghost-exchange hops
  ! per dimension. The grid of ranks (dims, coords) is not changed.
  !---------------------------------------------------------------------------
  subroutine set_domain_bounds(mtk,hops)
    class(mtk_object), intent(in) :: mtk
    integer, intent(out) :: hops(3)

    real(pr) :: rskin
    integer :: d, ierr

    associate(box=>mtk%box, neigh_skin=>mtk%neigh_skin)
      !** identify domain boundaries along each dimension
      do d = 1, 3
        domlo(d) = -0.5_pr*box + coords(d) * (box/real(dims(d),pr))
        domhi(d) = domlo(d) + box/real(dims(d),pr)
      end do

      !** ghost extent; rigid_dmax (zero without rigid molecules) allows for atoms of
      !** rigid molecules that lie outside the sub-domain of the rank that owns them
      rskin=mtk%rcut+mtk%neigh_skin+rigid_dmax
      !** A domain thinner than rskin needs ghosts from beyond its nearest neighbor:
      !** use ceiling(rskin/width) hops in that dimension.
      !** Migration still moves an atom by at most one domain per rebuild, so the
      !** domain must stay wider than the neighbor skin.
      do d = 1, 3
        if ((domhi(d)-domlo(d)) <= neigh_skin) then
          if (myrank == 0) write(*,*) 'ERROR: domain size <= neighbor skin in dimension', d
          call mpi_abort(CART_COMM, 1, ierr)
        end if
        hops(d) = ceiling(rskin/(box/real(dims(d),pr)))
      end do

      !** Shift for wrapping coordinates in a PBC
      do d=1,3
        wrap_lo_off(d) = 0._pr;  if (coords(d) == 0)         wrap_lo_off(d) =  box
        wrap_hi_off(d) = 0._pr;  if (coords(d) == dims(d)-1) wrap_hi_off(d) = -box
      end do
    end associate
  end subroutine set_domain_bounds

  !---------------------------------------------------------------------------
  ! Changes the box length (a cubic box, scaled about its centre) and redoes
  ! everything that was set up from it: the bounds of the sub-domains, the
  ! cell grid of the neighbor list and the box-dependent part of SPME.
  ! The positions are not touched, and the atoms keep their owners: the
  ! caller must follow with positions that fit the new box, through
  ! scatter_positions (md_set_box) or by restoring a snapshot saved in that
  ! box (restore_snapshot). Give the same value on all ranks.
  !
  ! The buffers of the decomposition and of the neighbor lists were sized at
  ! start-up from the density, with a factor of two to spare, and the SPME
  ! mesh was chosen for the box of the config file. The box length may
  ! therefore not differ from that one by more than BOX_CHANGE_MAX: box_range
  ! gives the box lengths that are accepted, so that a driver can end its run
  ! in good order instead of meeting the abort here.
  !---------------------------------------------------------------------------
  ! Smallest and largest box length that set_box accepts: BOX_CHANGE_MAX on
  ! either side of the box length of the config file.
  module subroutine box_range(mtk,box_min,box_max)
    class(mtk_object), intent(in) :: mtk
    real(pr), intent(out) :: box_min, box_max

    real(pr), parameter :: BOX_CHANGE_MAX=0.05_pr

    box_min=mtk%box_start*(1._pr-BOX_CHANGE_MAX)
    box_max=mtk%box_start*(1._pr+BOX_CHANGE_MAX)
  end subroutine box_range

  module subroutine set_box(mtk,box)
    class(mtk_object), intent(inout) :: mtk
    real(pr), intent(in) :: box

    real(pr) :: box_min, box_max
    integer :: hops(3), ierr

    if(box == mtk%box)return

    call mtk%box_range(box_min,box_max)
    if(box < box_min .or. box > box_max)then
      if(myrank == 0)write(*,'(a,f10.4,a,f10.4,a)')' ERROR: set_box: box length ',box, &
        ' differs by more than 5% from that of the config file (',mtk%box_start, &
        '): restart from a configuration with the new box length'
      call mpi_abort(CART_COMM, 1, ierr)
    end if

    mtk%box=box
    mtk%boxinv=1._pr/mtk%box
    mtk%boxh=0.5_pr*mtk%box
    mtk%vol=mtk%box**3

    call set_domain_bounds(mtk,hops)
    !** the arrays of the ghost exchange were allocated for nhop_max hops
    if(any(hops > nhop_max))then
      if(myrank == 0)write(*,'(a)')' ERROR: set_box: the sub-domains became thinner than the ghost extent'
      call mpi_abort(CART_COMM, 1, ierr)
    end if
    nhop=hops

    call nlist%set_cells(mtk)
    call spme_set_box(mtk%box,mtk%neigh_skin)
  end subroutine set_box

  !---------------------------------------------------------------------------
  ! Rank 0 owns the full initial configuration and ships each atom to the
  ! rank that currently owns its position.
  !---------------------------------------------------------------------------
  module subroutine distribute_particles(mtk,rx_g,ry_g,rz_g)
    class(mtk_object), intent(inout) :: mtk
    real(pr), dimension(:), intent(in) :: rx_g, ry_g, rz_g

    integer :: i, k, r, ierr, owner, rcnt, max_buf
    real(pr) :: extended_vol, domain_vol
    real(pr), allocatable :: sbuf(:,:,:)
    integer,  allocatable :: gbuf(:,:)
    integer,  allocatable :: scnt(:)
    real(pr), allocatable :: rbuf(:,:)
    integer,  allocatable :: grbuf(:)
    real(pr) :: rskin

    !** Buffer sized to domain + ghost shell on all faces, edges, and corners
    rskin=mtk%rcut+mtk%neigh_skin+rigid_dmax
    !** allocate local arrays for position and id
    extended_vol = product(domhi - domlo + 2._pr*rskin)
    max_buf = int(extended_vol*mtk%density,pr)*2
    allocate(mtk%rx(max_buf), mtk%ry(max_buf), mtk%rz(max_buf)) 
    allocate(mtk%AtomId(max_buf))

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, vx=>mtk%vx, vy=>mtk%vy, vz=>mtk%vz, &
      box=>mtk%box, AtomId=>mtk%AtomId, NumberOfAtoms=>mtk%NumberOfAtoms, nlocal=>mtk%nlocal, &
      AtomId_g=>mtk%AtomId_g)
      
      if (myrank == 0) then
        allocate(sbuf(3, max_buf, 0:nprocs-1))
        allocate(gbuf(max_buf, 0:nprocs-1))
        allocate(scnt(0:nprocs-1))
        scnt = 0
        do i = 1, NumberOfAtoms
          !** an atom of a rigid molecule goes where the molecule's first atom goes
          k = i
          if (rigid_of(i) /= 0) k = rigid_atoms(1,rigid_of(i))
          owner = particle_owner(rx_g(k), ry_g(k), rz_g(k), box)
          scnt(owner) = scnt(owner) + 1
          sbuf(1,scnt(owner),owner) = rx_g(i)
          sbuf(2,scnt(owner),owner) = ry_g(i)
          sbuf(3,scnt(owner),owner) = rz_g(i)
          gbuf(scnt(owner), owner)  = AtomId_g(i)
        end do

        nlocal = scnt(0)
        do i = 1, nlocal
          rx(i)=sbuf(1,i,0); ry(i)=sbuf(2,i,0); rz(i)=sbuf(3,i,0)
          AtomId(i) = gbuf(i,0)
        end do
        rx(nlocal+1:)=0._pr
        ry(nlocal+1:)=0._pr
        rz(nlocal+1:)=0._pr
        AtomId(nlocal+1:)=0

        do r = 1, nprocs-1
          call mpi_send(scnt(r), 1, MPI_INTEGER, r, 0, CART_COMM, ierr)
          if (scnt(r) > 0) then
            call mpi_send(sbuf(:,1:scnt(r),r), 3*scnt(r), MPI_REAL,    r, 1, CART_COMM, ierr)
            call mpi_send(gbuf(1:scnt(r),r),     scnt(r), MPI_INTEGER, r, 2, CART_COMM, ierr)
          end if
        end do
        deallocate(sbuf, gbuf, scnt)

      else
        call mpi_recv(rcnt, 1, MPI_INTEGER, 0, 0, CART_COMM, MPI_STATUS_IGNORE, ierr)
        nlocal = rcnt
        if (rcnt > 0) then
          allocate(rbuf(3, rcnt), grbuf(rcnt))
          call mpi_recv(rbuf,  3*rcnt, MPI_REAL,    0, 1, CART_COMM, MPI_STATUS_IGNORE, ierr)
          call mpi_recv(grbuf,   rcnt, MPI_INTEGER, 0, 2, CART_COMM, MPI_STATUS_IGNORE, ierr)
          do i = 1, rcnt
            rx(i)=rbuf(1,i); ry(i)=rbuf(2,i); rz(i)=rbuf(3,i)
            AtomId(i) = grbuf(i)
          end do
          deallocate(rbuf, grbuf)
        end if
      end if
    end associate

    !** allocate local arrays for velocity and acceleration
    domain_vol = product(domhi - domlo)
    max_buf = int(domain_vol*mtk%density,pr)*2
    allocate(mtk%vx(max_buf), mtk%vy(max_buf), mtk%vz(max_buf)) 
    allocate(mtk%ax(max_buf,6), mtk%ay(max_buf,6), mtk%az(max_buf,6)) 

  end subroutine distribute_particles

  !---------------------------------------------------------------------------
  ! Exchange ghost positions + atom ids
  ! Updates module variable nghosts and saves metadata for ghost_update.
  !---------------------------------------------------------------------------
  module subroutine ghost_exchange(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: d, h, i, ns_lo, ns_hi, nr_lo, nr_hi, ierr, ntotal
    integer :: off_lo, off_hi
    integer :: nb_lo, nb_hi, nrb_lo, nrb_hi, offb_lo, offb_hi, offr_lo, offr_hi, slot
    real(pr) :: rskin, rb

    rskin=mtk%rcut+mtk%neigh_skin+rigid_dmax
    !** depth of the shell refreshed by ghost_update_bonded
    rb=min(rbond,rskin)
    if(.not. allocated(ghost_fresh))allocate(ghost_fresh(size(mtk%rx)))
    ghost_fresh(1:mtk%nlocal)=.true.
    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, AtomId=>mtk%AtomId, &
      nlocal=>mtk%nlocal, nghosts=>mtk%nghosts)

      nghosts = 0   !** number of ghost atoms
      ntotal  = nlocal

      !** Use sequential exchanges across dimensions. Requires only 6 MPI messages to send
      !** data over 26 neighbors. Idea proposed by Plimpton
      do d = 1, 3
        !** offsets of the current hop in the per-dimension send-index lists
        off_lo = 0;  off_hi = 0
        nr_lo  = 0;  nr_hi  = 0
        offb_lo = 0;  offb_hi = 0;  offr_lo = 0;  offr_hi = 0
       do h = 1, nhop(d)
        ns_lo = 0;  ns_hi = 0
        nb_lo = 0;  nb_hi = 0
        if (h == 1) then
          !** first hop: everything present at the start of this dimension
          !** (local atoms and ghosts received in earlier dimensions)
          do i = 1, ntotal
            if (get_coord(rx,ry,rz,i,d) < domlo(d) + rskin) call add_lo(i)
            if (get_coord(rx,ry,rz,i,d) > domhi(d) - rskin) call add_hi(i)
          end do
        else
          !** later hops: forward ghosts received in the previous hop that the next
          !** domain still needs. Ghosts that came from the high side go on to the
          !** low neighbor and vice versa.
          do i = recv_hi_slot(h-1,d), recv_hi_slot(h-1,d) + nr_hi - 1
            if (get_coord(rx,ry,rz,i,d) < domlo(d) + rskin) call add_lo(i)
          end do
          do i = recv_lo_slot(h-1,d), recv_lo_slot(h-1,d) + nr_lo - 1
            if (get_coord(rx,ry,rz,i,d) > domhi(d) - rskin) call add_hi(i)
          end do
        end if
        !** save counts for later usage in "ghost_update". idx_lo and idx_hi are already global variables
        ns_lo_sv(h,d) = ns_lo;  ns_hi_sv(h,d) = ns_hi
        off_lo = off_lo + ns_lo;  off_hi = off_hi + ns_hi

        ! Exchange counts
        call exch_n(ns_lo, nr_hi, face_neighbors(2*d-1), face_neighbors(2*d), 10+d)
        call exch_n(ns_hi, nr_lo, face_neighbors(2*d), face_neighbors(2*d-1), 20+d)

        ! Exchange positions
        call exch_r(slo, rhi, 3, ns_lo, nr_hi, face_neighbors(2*d-1), face_neighbors(2*d), 30+d)
        call exch_r(shi, rlo, 3, ns_hi, nr_lo, face_neighbors(2*d), face_neighbors(2*d-1), 40+d)

        ! Exchange global IDs
        call exch_i(gslo, grhi, ns_lo, nr_hi, face_neighbors(2*d-1), face_neighbors(2*d), 50+d)
        call exch_i(gshi, grlo, ns_hi, nr_lo, face_neighbors(2*d), face_neighbors(2*d-1), 60+d)

        ! Exchange the bonded-only subsets: which entries of the messages above
        ! will be refreshed by ghost_update_bonded
        call exch_n(nb_lo, nrb_hi, face_neighbors(2*d-1), face_neighbors(2*d), 150+d)
        call exch_n(nb_hi, nrb_lo, face_neighbors(2*d), face_neighbors(2*d-1), 160+d)
        call exch_i(kslo, krhi, nb_lo, nrb_hi, face_neighbors(2*d-1), face_neighbors(2*d), 170+d)
        call exch_i(kshi, krlo, nb_hi, nrb_lo, face_neighbors(2*d), face_neighbors(2*d-1), 180+d)
        nsb_lo_sv(h,d) = nb_lo;   nsb_hi_sv(h,d) = nb_hi
        nrb_lo_sv(h,d) = nrb_lo;  nrb_hi_sv(h,d) = nrb_hi
        ghost_fresh(ntotal+1:ntotal+nr_hi+nr_lo) = .false.
        do i = 1, nrb_hi
          slot = ntotal + krhi(i)
          bslot_hi(offr_hi+i, d) = slot
          ghost_fresh(slot) = .true.
        end do
        do i = 1, nrb_lo
          slot = ntotal + nr_hi + krlo(i)
          bslot_lo(offr_lo+i, d) = slot
          ghost_fresh(slot) = .true.
        end do
        offb_lo = offb_lo + nb_lo;   offb_hi = offb_hi + nb_hi
        offr_lo = offr_lo + nrb_lo;  offr_hi = offr_hi + nrb_hi

        ! Append received ghosts
        recv_hi_slot(h,d) = ntotal + 1
        do i = 1, nr_hi
          ntotal = ntotal + 1;  nghosts = nghosts + 1
          rx(ntotal) = rhi(1,i);  ry(ntotal) = rhi(2,i);  rz(ntotal) = rhi(3,i)
          AtomId(ntotal) = grhi(i)
        end do
        recv_lo_slot(h,d) = ntotal + 1
        do i = 1, nr_lo
          ntotal = ntotal + 1;  nghosts = nghosts + 1
          rx(ntotal) = rlo(1,i);  ry(ntotal) = rlo(2,i);  rz(ntotal) = rlo(3,i)
          AtomId(ntotal) = grlo(i)
        end do
        !** save counts for later usage in "ghost_update". idx_lo and idx_hi are already global variables
        nr_hi_sv(h,d) = nr_hi;  nr_lo_sv(h,d) = nr_lo

       end do
      end do

    end associate

  contains

    !** Queue atom i for the low (add_lo) or high (add_hi) neighbor in dimension d
    subroutine add_lo(i)
      integer, intent(in) :: i
      ns_lo = ns_lo + 1
      idx_lo(off_lo+ns_lo, d) = i
      slo(1,ns_lo) = mtk%rx(i);  slo(2,ns_lo) = mtk%ry(i);  slo(3,ns_lo) = mtk%rz(i)
      gslo(ns_lo)  = mtk%AtomId(i)
      ! Wrap coordinate if this face is the global periodic boundary
      slo(d,ns_lo) = slo(d,ns_lo) + wrap_lo_off(d)
      ! Bonded-only subset: fresh here and within rb of the face
      if (ghost_fresh(i)) then
        if (get_coord(mtk%rx,mtk%ry,mtk%rz,i,d) < domlo(d) + rb) then
          nb_lo = nb_lo + 1
          kslo(nb_lo) = ns_lo
          bidx_lo(offb_lo+nb_lo, d) = i
        end if
      end if
    end subroutine add_lo

    subroutine add_hi(i)
      integer, intent(in) :: i
      ns_hi = ns_hi + 1
      idx_hi(off_hi+ns_hi, d) = i
      shi(1,ns_hi) = mtk%rx(i);  shi(2,ns_hi) = mtk%ry(i);  shi(3,ns_hi) = mtk%rz(i)
      gshi(ns_hi)  = mtk%AtomId(i)
      ! Wrap coordinate if this face is the global periodic boundary
      shi(d,ns_hi) = shi(d,ns_hi) + wrap_hi_off(d)
      if (ghost_fresh(i)) then
        if (get_coord(mtk%rx,mtk%ry,mtk%rz,i,d) > domhi(d) - rb) then
          nb_hi = nb_hi + 1
          kshi(nb_hi) = ns_hi
          bidx_hi(offb_hi+nb_hi, d) = i
        end if
      end if
    end subroutine add_hi

  end subroutine ghost_exchange

  !---------------------------------------------------------------------------
  ! Migrate particles that crossed a subdomain boundary to their new owners.
  ! Ships 6 reals (rx,ry,rz,vx,vy,vz) + 1 integer (gid) per migrating atom.
  ! Accelerations are NOT shipped — the integrator must recompute all force
  ! components immediately after migration.
  !---------------------------------------------------------------------------
  module subroutine migrate_particles(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: d, i, m, side, ns_lo, ns_hi, nr_lo, nr_hi, ierr, new_n
    logical  :: keep(size(mtk%rx))
    real(pr) :: x
    !** side (-1 low, 0 stay, +1 high) chosen by the first atom of each rigid molecule
    integer, dimension(:), allocatable, save :: mol_side

    if (nrigid > 0 .and. .not. allocated(mol_side)) allocate(mol_side(nrigid))

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, vx=>mtk%vx, vy=>mtk%vy, vz=>mtk%vz, &
      box=>mtk%box, AtomId=>mtk%AtomId, nlocal=>mtk%nlocal)

      do d = 1, 3
        ns_lo = 0;  ns_hi = 0
        keep(1:nlocal) = .true.
        !** A rigid molecule moves as a whole, decided by its first atom (the oxygen).
        !** All its atoms are local, so every molecule on this rank gets a decision.
        if (nrigid > 0) then
          do i = 1, nlocal
            m = rigid_of(AtomId(i))
            if (m == 0) cycle
            if (rigid_atoms(1,m) /= AtomId(i)) cycle
            x = get_coord(rx,ry,rz,i,d)
            mol_side(m) = 0
            if (x < domlo(d)) then
              mol_side(m) = -1
            else if (x >= domhi(d)) then
              mol_side(m) = 1
            end if
          end do
        end if
        do i = 1, nlocal
          x = get_coord(rx,ry,rz,i,d)
          side = 0
          if (x < domlo(d)) then
            side = -1
          else if (x >= domhi(d)) then
            side = 1
          end if
          if (rigid_of(AtomId(i)) /= 0) side = mol_side(rigid_of(AtomId(i)))
          if (side < 0) then
            ns_lo = ns_lo + 1
            slo_m(:,ns_lo) = [rx(i),ry(i),rz(i),vx(i),vy(i),vz(i)]
            gslo_m(ns_lo)  = AtomId(i)
            if (coords(d) == 0) slo_m(d,ns_lo) = slo_m(d,ns_lo) + box
            keep(i) = .false.
          else if (side > 0) then
            ns_hi = ns_hi + 1
            shi_m(:,ns_hi) = [rx(i),ry(i),rz(i),vx(i),vy(i),vz(i)]
            gshi_m(ns_hi)  = AtomId(i)
            if (coords(d) == dims(d)-1) shi_m(d,ns_hi) = shi_m(d,ns_hi) - box
            keep(i) = .false.
          end if
        end do

        !** send and receive buffer sizes
        call exch_n(ns_lo, nr_hi, face_neighbors(2*d-1), face_neighbors(2*d), 70+d)
        call exch_n(ns_hi, nr_lo, face_neighbors(2*d), face_neighbors(2*d-1), 80+d)
        !** send and receive buffers
        call exch_r(slo_m, rhi_m, 6, ns_lo, nr_hi, face_neighbors(2*d-1), face_neighbors(2*d), 90+d)
        call exch_r(shi_m, rlo_m, 6, ns_hi, nr_lo, face_neighbors(2*d), face_neighbors(2*d-1), 100+d)
        !** send and receive atom ids
        call exch_i(gslo_m, grhi_m, ns_lo, nr_hi, face_neighbors(2*d-1), face_neighbors(2*d), 110+d)
        call exch_i(gshi_m, grlo_m, ns_hi, nr_lo, face_neighbors(2*d), face_neighbors(2*d-1), 120+d)

        ! Compact: drop departed particles
        new_n = 0
        do i = 1, nlocal
          if (keep(i)) then
            new_n = new_n + 1
            if (new_n /= i) then
              rx(new_n)=rx(i); ry(new_n)=ry(i); rz(new_n)=rz(i)
              vx(new_n)=vx(i); vy(new_n)=vy(i); vz(new_n)=vz(i)
              AtomId(new_n) = AtomId(i)
            end if
          end if
        end do
        nlocal = new_n

        do i = 1, nr_hi
          nlocal = nlocal + 1
          rx(nlocal)=rhi_m(1,i); ry(nlocal)=rhi_m(2,i); rz(nlocal)=rhi_m(3,i)
          vx(nlocal)=rhi_m(4,i); vy(nlocal)=rhi_m(5,i); vz(nlocal)=rhi_m(6,i)
          AtomId(nlocal) = grhi_m(i)
        end do
        do i = 1, nr_lo
          nlocal = nlocal + 1
          rx(nlocal)=rlo_m(1,i); ry(nlocal)=rlo_m(2,i); rz(nlocal)=rlo_m(3,i)
          vx(nlocal)=rlo_m(4,i); vy(nlocal)=rlo_m(5,i); vz(nlocal)=rlo_m(6,i)
          AtomId(nlocal) = grlo_m(i)
        end do
      end do

    end associate

  end subroutine migrate_particles

  !---------------------------------------------------------------------------
  ! Lightweight ghost position refresh — reuses saved metadata from the most
  ! recent ghost_exchange.  Only positions are communicated; global IDs and
  ! ghost slot assignments are unchanged.
  !---------------------------------------------------------------------------
  module subroutine ghost_update(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: d, h, i, k, slot, ierr, off_lo, off_hi

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz)

      do d = 1, 3
        off_lo = 0;  off_hi = 0
        !** hops run in order: hop h forwards positions received in hop h-1
        do h = 1, nhop(d)
          do k = 1, ns_lo_sv(h,d)
            i = idx_lo(off_lo+k, d)
            slo(1,k) = rx(i);  slo(2,k) = ry(i);  slo(3,k) = rz(i)
            slo(d,k) = slo(d,k) + wrap_lo_off(d)
          end do
          do k = 1, ns_hi_sv(h,d)
            i = idx_hi(off_hi+k, d)
            shi(1,k) = rx(i);  shi(2,k) = ry(i);  shi(3,k) = rz(i)
            shi(d,k) = shi(d,k) + wrap_hi_off(d)
          end do
          off_lo = off_lo + ns_lo_sv(h,d);  off_hi = off_hi + ns_hi_sv(h,d)

          call exch_r(slo, rhi, 3, ns_lo_sv(h,d), nr_hi_sv(h,d), face_neighbors(2*d-1), face_neighbors(2*d), 130+d)
          call exch_r(shi, rlo, 3, ns_hi_sv(h,d), nr_lo_sv(h,d), face_neighbors(2*d), face_neighbors(2*d-1), 140+d)

          do i = 1, nr_hi_sv(h,d)
            slot = recv_hi_slot(h,d) + i - 1
            rx(slot) = rhi(1,i);  ry(slot) = rhi(2,i);  rz(slot) = rhi(3,i)
          end do
          do i = 1, nr_lo_sv(h,d)
            slot = recv_lo_slot(h,d) + i - 1
            rx(slot) = rlo(1,i);  ry(slot) = rlo(2,i);  rz(slot) = rlo(3,i)
          end do
        end do
      end do

    end associate

  end subroutine ghost_update

  !---------------------------------------------------------------------------
  ! Ghost position refresh for iterations where only bonded forces are computed.
  ! Same hop sequence as ghost_update, but only the ghosts within rbond of the
  ! sub-domain (the "fresh" ghosts) are sent. All other ghost positions stay as
  ! they were at the last full update and must not be used until the next one.
  !---------------------------------------------------------------------------
  module subroutine ghost_update_bonded(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: d, h, i, k, slot, ierr, ob_lo, ob_hi, or_lo, or_hi

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz)

      do d = 1, 3
        ob_lo = 0;  ob_hi = 0;  or_lo = 0;  or_hi = 0
        do h = 1, nhop(d)
          do k = 1, nsb_lo_sv(h,d)
            i = bidx_lo(ob_lo+k, d)
            slo(1,k) = rx(i);  slo(2,k) = ry(i);  slo(3,k) = rz(i)
            slo(d,k) = slo(d,k) + wrap_lo_off(d)
          end do
          do k = 1, nsb_hi_sv(h,d)
            i = bidx_hi(ob_hi+k, d)
            shi(1,k) = rx(i);  shi(2,k) = ry(i);  shi(3,k) = rz(i)
            shi(d,k) = shi(d,k) + wrap_hi_off(d)
          end do

          call exch_r(slo, rhi, 3, nsb_lo_sv(h,d), nrb_hi_sv(h,d), face_neighbors(2*d-1), face_neighbors(2*d), 190+d)
          call exch_r(shi, rlo, 3, nsb_hi_sv(h,d), nrb_lo_sv(h,d), face_neighbors(2*d), face_neighbors(2*d-1), 210+d)

          do i = 1, nrb_hi_sv(h,d)
            slot = bslot_hi(or_hi+i, d)
            rx(slot) = rhi(1,i);  ry(slot) = rhi(2,i);  rz(slot) = rhi(3,i)
          end do
          do i = 1, nrb_lo_sv(h,d)
            slot = bslot_lo(or_lo+i, d)
            rx(slot) = rlo(1,i);  ry(slot) = rlo(2,i);  rz(slot) = rlo(3,i)
          end do
          ob_lo = ob_lo + nsb_lo_sv(h,d);  ob_hi = ob_hi + nsb_hi_sv(h,d)
          or_lo = or_lo + nrb_lo_sv(h,d);  or_hi = or_hi + nrb_hi_sv(h,d)
        end do
      end do

    end associate

  end subroutine ghost_update_bonded

  !---------------------------------------------------------------------------
  ! Reverse communication: send the forces accumulated on ghost atoms back to
  ! the ranks that own the atoms, and add them there.
  ! fx, fy, fz cover local and ghost slots (1:nlocal+nghosts). The pair kernels
  ! apply Newton's third law to ghost neighbors, and a pair that crosses a rank
  ! boundary is listed on one rank only (see nlist_create), so the owner of the
  ! ghost gets its share of the force only through this routine.
  ! It is ghost_update run backwards, with the metadata of the last
  ! ghost_exchange: dimensions and hops in reverse order, the slots that
  ! received positions now send forces, and the atoms that were sent (idx_lo,
  ! idx_hi) accumulate what comes back. Such an atom can itself be a ghost of
  ! an earlier dimension or hop; its total then travels on in a later step.
  ! On return fx, fy, fz of the local atoms are complete; the ghost entries are
  ! of no further use.
  !---------------------------------------------------------------------------
  module subroutine ghost_force_reverse(mtk,fx,fy,fz)
    class(mtk_object), intent(inout) :: mtk
    real(dp), dimension(:), intent(inout) :: fx, fy, fz

    integer :: d, h, i, k, slot, off_lo, off_hi

    do d = 3, 1, -1
      off_lo = sum(ns_lo_sv(1:nhop(d),d));  off_hi = sum(ns_hi_sv(1:nhop(d),d))
      do h = nhop(d), 1, -1
        !** start of hop h in the send-index lists
        off_lo = off_lo - ns_lo_sv(h,d);  off_hi = off_hi - ns_hi_sv(h,d)
        do i = 1, nr_hi_sv(h,d)
          slot = recv_hi_slot(h,d) + i - 1
          fs_hi(1,i) = fx(slot);  fs_hi(2,i) = fy(slot);  fs_hi(3,i) = fz(slot)
        end do
        do i = 1, nr_lo_sv(h,d)
          slot = recv_lo_slot(h,d) + i - 1
          fs_lo(1,i) = fx(slot);  fs_lo(2,i) = fy(slot);  fs_lo(3,i) = fz(slot)
        end do

        !** ghosts that came from the high neighbor go back to it; what the low
        !** neighbor returns belongs to the atoms sent to it (idx_lo), and vice versa
        call exch_d(fs_hi, fr_lo, 3, nr_hi_sv(h,d), ns_lo_sv(h,d), face_neighbors(2*d), face_neighbors(2*d-1), 230+d)
        call exch_d(fs_lo, fr_hi, 3, nr_lo_sv(h,d), ns_hi_sv(h,d), face_neighbors(2*d-1), face_neighbors(2*d), 240+d)

        do k = 1, ns_lo_sv(h,d)
          i = idx_lo(off_lo+k, d)
          fx(i) = fx(i) + fr_lo(1,k);  fy(i) = fy(i) + fr_lo(2,k);  fz(i) = fz(i) + fr_lo(3,k)
        end do
        do k = 1, ns_hi_sv(h,d)
          i = idx_hi(off_hi+k, d)
          fx(i) = fx(i) + fr_hi(1,k);  fy(i) = fy(i) + fr_hi(2,k);  fz(i) = fz(i) + fr_hi(3,k)
        end do
      end do
    end do

  end subroutine ghost_force_reverse

  !---------------------------------------------------------------------------
  ! Exchange helpers for ghost exchange and migration: send to rank dest, receive
  ! from rank src. With a single domain along a dimension a rank is its own
  ! neighbor on both sides; the data is then copied directly, without MPI
  ! (self-messages are very slow with some MPI transports).
  !---------------------------------------------------------------------------
  subroutine exch_n(ns, nr, dest, src, tag)
    integer, intent(in)  :: ns, dest, src, tag
    integer, intent(out) :: nr
    integer :: ierr
    if (dest == myrank .and. src == myrank) then
      nr = ns
    else
      call mpi_sendrecv(ns, 1, MPI_INTEGER, dest, tag, nr, 1, MPI_INTEGER, src, tag, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
    end if
  end subroutine exch_n

  subroutine exch_r(sbuf, rbuf, nrow, ns, nr, dest, src, tag)
    integer, intent(in)     :: nrow, ns, nr, dest, src, tag
    real(pr), intent(in)    :: sbuf(nrow,*)
    real(pr), intent(inout) :: rbuf(nrow,*)
    integer :: ierr
    if (dest == myrank .and. src == myrank) then
      rbuf(:,1:ns) = sbuf(:,1:ns)
    else
      call mpi_sendrecv(sbuf, nrow*ns, MPI_REAL, dest, tag, rbuf, nrow*nr, MPI_REAL, src, tag, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
    end if
  end subroutine exch_r

  subroutine exch_d(sbuf, rbuf, nrow, ns, nr, dest, src, tag)
    integer, intent(in)     :: nrow, ns, nr, dest, src, tag
    real(dp), intent(in)    :: sbuf(nrow,*)
    real(dp), intent(inout) :: rbuf(nrow,*)
    integer :: ierr
    if (dest == myrank .and. src == myrank) then
      rbuf(:,1:ns) = sbuf(:,1:ns)
    else
      call mpi_sendrecv(sbuf, nrow*ns, MPI_DOUBLE_PRECISION, dest, tag, rbuf, nrow*nr, MPI_DOUBLE_PRECISION, src, tag, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
    end if
  end subroutine exch_d

  subroutine exch_i(sbuf, rbuf, ns, nr, dest, src, tag)
    integer, intent(in)    :: ns, nr, dest, src, tag
    integer, intent(in)    :: sbuf(*)
    integer, intent(inout) :: rbuf(*)
    integer :: ierr
    if (dest == myrank .and. src == myrank) then
      rbuf(1:ns) = sbuf(1:ns)
    else
      call mpi_sendrecv(sbuf, ns, MPI_INTEGER, dest, tag, rbuf, nr, MPI_INTEGER, src, tag, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
    end if
  end subroutine exch_i

  !---------------------------------------------------------------------------
  ! Rebuild AtomIndex: map global atom ID -> current local (or ghost) slot.
  ! Entries not present on this rank remain 0.
  !---------------------------------------------------------------------------
  module subroutine build_atom_index_map(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: i, gid

    associate(local_index=>mtk%local_index, ghost_index=>mtk%ghost_index, &
      nlocal=>mtk%nlocal, nghosts=>mtk%nghosts, AtomId=>mtk%AtomId)

      local_index=0
      do i=1,nlocal
        gid=AtomId(i)
        local_index(gid)=i
      end do
      !** An atom can have several ghost images on this rank. Prefer a fresh one
      !** (see ghost_update_bonded): the image nearest to a local bonded partner is
      !** always fresh, and bonded forces use ghost_index on every inner iteration.
      ghost_index=0
      do i=nlocal+1,nlocal+nghosts
        gid=AtomId(i)
        if(ghost_index(gid) /= 0)then
          if(ghost_fresh(ghost_index(gid)) .and. .not. ghost_fresh(i))cycle
        end if
        ghost_index(gid)=i
      end do

    end associate
    
  end subroutine build_atom_index_map

  module subroutine scatter_velocities(mtk,MPI_Communicator,vx_g,vy_g,vz_g)
    class(mtk_object), intent(inout) :: mtk
    type(MPI_Comm), intent(in) :: MPI_Communicator
    !** inout: the broadcast fills them on the ranks other than 0
    real(pr), dimension(:), intent(inout) :: vx_g, vy_g, vz_g

    integer :: i, atm, ierr

    associate(NumberOfAtoms=>mtk%NumberOfAtoms, vx=>mtk%vx, vy=>mtk%vy, vz=>mtk%vz, &
      nlocal=>mtk%nlocal, AtomId=>mtk%AtomId)
      call mpi_bcast(vx_g,NumberOfAtoms,MPI_REAL,0,MPI_Communicator,ierr)
      call mpi_bcast(vy_g,NumberOfAtoms,MPI_REAL,0,MPI_Communicator,ierr)
      call mpi_bcast(vz_g,NumberOfAtoms,MPI_REAL,0,MPI_Communicator,ierr)
      do i=1,nlocal
        atm=AtomId(i)
        vx(i)=vx_g(atm)
        vy(i)=vy_g(atm)
        vz(i)=vz_g(atm)
      end do
    end associate

  end subroutine scatter_velocities

  !---------------------------------------------------------------------------
  ! Replaces the positions of all atoms during a run. rx_g.. hold the new
  ! positions on rank 0, indexed by atom ID; they need not be inside the box.
  ! On return they hold, on every rank, the positions as stored: atoms wrapped
  ! into the box, rigid molecules whole and on their templates.
  !
  ! The new positions can be anywhere, so the atoms are assigned to ranks from
  ! scratch (as in distribute_particles) instead of migrated. Velocities stay
  ! with their atoms. Ghosts, index maps and neighbor lists are rebuilt, and all
  ! forces and potential energies are recomputed.
  !---------------------------------------------------------------------------
  module subroutine scatter_positions(mtk,MPI_Communicator,rx_g,ry_g,rz_g)
    class(mtk_object), intent(inout) :: mtk
    type(MPI_Comm), intent(in) :: MPI_Communicator
    !** inout: wrapped on rank 0, filled by the broadcast on the other ranks
    real(pr), dimension(:), intent(inout) :: rx_g, ry_g, rz_g

    real(pr), dimension(:), allocatable :: vx_g, vy_g, vz_g
    real(dp) :: dev
    real(pr) :: dmax
    integer :: i, k, n, gid, ierr

    associate(NumberOfAtoms=>mtk%NumberOfAtoms, box=>mtk%box, boxinv=>mtk%boxinv, &
      nlocal=>mtk%nlocal, AtomId=>mtk%AtomId, AtomId_g=>mtk%AtomId_g)

      if(myrank == 0)then
        !** rigid molecules: whole, on the template, oxygen inside the box
        call mtk%rigid_place(rx_g,ry_g,rz_g,dev,dmax)
        if(dev > 0.5_dp .or. dmax > rigid_dmax)then
          write(*,'(a)')' ERROR: scatter_positions: a rigid water is more than 0.5 A away from its template'
          call mpi_abort(CART_COMM, 1, ierr)
        end if
        !** all other atoms: each one into the box
        do i=1,NumberOfAtoms
          if(rigid_of(i) /= 0)cycle
          rx_g(i)=rx_g(i)-box*anint(rx_g(i)*boxinv)
          ry_g(i)=ry_g(i)-box*anint(ry_g(i)*boxinv)
          rz_g(i)=rz_g(i)-box*anint(rz_g(i)*boxinv)
        end do
      end if
      call mpi_bcast(rx_g,NumberOfAtoms,MPI_REAL,0,MPI_Communicator,ierr)
      call mpi_bcast(ry_g,NumberOfAtoms,MPI_REAL,0,MPI_Communicator,ierr)
      call mpi_bcast(rz_g,NumberOfAtoms,MPI_REAL,0,MPI_Communicator,ierr)

      !** velocities by atom ID, known to every rank, before the owners change
      allocate(vx_g(NumberOfAtoms), vy_g(NumberOfAtoms), vz_g(NumberOfAtoms))
      vx_g=0._pr
      vy_g=0._pr
      vz_g=0._pr
      do i=1,nlocal
        gid=AtomId(i)
        vx_g(gid)=mtk%vx(i)
        vy_g(gid)=mtk%vy(i)
        vz_g(gid)=mtk%vz(i)
      end do
      call mpi_allreduce(MPI_IN_PLACE,vx_g,NumberOfAtoms,MPI_REAL,MPI_SUM,CART_COMM,ierr)
      call mpi_allreduce(MPI_IN_PLACE,vy_g,NumberOfAtoms,MPI_REAL,MPI_SUM,CART_COMM,ierr)
      call mpi_allreduce(MPI_IN_PLACE,vz_g,NumberOfAtoms,MPI_REAL,MPI_SUM,CART_COMM,ierr)

      !** each rank keeps the atoms whose position it owns; an atom of a rigid
      !** molecule goes where the molecule's first atom goes
      n=0
      do i=1,NumberOfAtoms
        k=i
        if(rigid_of(i) /= 0)k=rigid_atoms(1,rigid_of(i))
        if(particle_owner(rx_g(k),ry_g(k),rz_g(k),box) /= myrank)cycle
        n=n+1
        if(n > size(mtk%vx))cycle
        gid=AtomId_g(i)
        mtk%rx(n)=rx_g(i)
        mtk%ry(n)=ry_g(i)
        mtk%rz(n)=rz_g(i)
        mtk%vx(n)=vx_g(gid)
        mtk%vy(n)=vy_g(gid)
        mtk%vz(n)=vz_g(gid)
        AtomId(n)=gid
      end do
      if(n > size(mtk%vx))then
        write(*,'(a,i0,a,i0,a,i0)')' ERROR: scatter_positions: ',n,' atoms on rank ',myrank, &
          ', more than the arrays hold: ',size(mtk%vx)
        call mpi_abort(CART_COMM, 1, ierr)
      end if
      nlocal=n
      deallocate(vx_g, vy_g, vz_g)
    end associate

    !** the bonded ghost range must cover the bonded terms of the new configuration
    call mtk%set_bonded_ghost_range(rx_g,ry_g,rz_g,quiet=.true.)
    call mtk%ghost_exchange
    call mtk%build_atom_index_map
    call mtk%build_rigid_local
    call mtk%check_bonded_ghosts
    !** the bond directions of the rigid molecules may have changed
    call mtk%settle_velocities
    call nlist%create(mtk)

    !** forces and potential energies of the new configuration
    mtk%ax=0._dp
    mtk%ay=0._dp
    mtk%az=0._dp
    mtk%ePot=0._dp
    call mtk%compute_forces_bond
    call mtk%compute_forces_angle
    call mtk%compute_forces_dihedral
    call mtk%compute_forces_improper
    call mtk%compute_forces_nonbonded
    if(mtk%kspace)call mtk%compute_forces_spme4

  end subroutine scatter_positions

  module subroutine gather_positions(mtk,MPI_Communicator,rx_g,ry_g,rz_g)
    class(mtk_object), intent(inout) :: mtk
    type(MPI_Comm), intent(in) :: MPI_Communicator
    real(pr), dimension(:), intent(out), allocatable :: rx_g, ry_g, rz_g

    real(pr), dimension(:), allocatable :: recv_rx, recv_ry, recv_rz
    integer, dimension(:), allocatable :: recv_id, recv_counts, displs
    integer :: r, i, ierr

    if(allocated(rx_g))deallocate(rx_g,ry_g,rz_g)
    allocate(rx_g(mtk%NumberOfAtoms),ry_g(mtk%NumberOfAtoms),rz_g(mtk%NumberOfAtoms))
    allocate(recv_rx(mtk%NumberOfAtoms), recv_ry(mtk%NumberOfAtoms), recv_rz(mtk%NumberOfAtoms), recv_id(mtk%NumberOfAtoms))
    allocate(recv_counts(0:nprocs-1), displs(0:nprocs-1))

    !** gather nlocal from every rank
    call mpi_gather(mtk%nlocal,1,MPI_INTEGER,recv_counts,1,MPI_INTEGER,0,CART_COMM,ierr)
    ! 3. Compute displacements on root
    if (myrank == 0) then
      displs(0) = 0
      do r = 1, nprocs-1
        displs(r) = displs(r-1) + recv_counts(r-1)
      end do
    end if
    ! Gather the values
    call mpi_gatherv(mtk%rx, mtk%nlocal, MPI_REAL,recv_rx, recv_counts, displs, MPI_REAL, 0, CART_COMM, ierr)
    call mpi_gatherv(mtk%ry, mtk%nlocal, MPI_REAL,recv_ry, recv_counts, displs, MPI_REAL, 0, CART_COMM, ierr)
    call mpi_gatherv(mtk%rz, mtk%nlocal, MPI_REAL,recv_rz, recv_counts, displs, MPI_REAL, 0, CART_COMM, ierr)
    ! Gather the indices
    call mpi_gatherv(mtk%AtomId, mtk%nlocal, MPI_INTEGER, recv_id, recv_counts, displs, MPI_INTEGER, 0, CART_COMM, ierr)

    ! Rearrange on root
    if (myrank == 0) then
      do i = 1, mtk%NumberOfAtoms
        rx_g(recv_id(i)) = recv_rx(i)
        ry_g(recv_id(i)) = recv_ry(i)
        rz_g(recv_id(i)) = recv_rz(i)
      end do
    end if

    deallocate(recv_rx, recv_ry, recv_rz, recv_id)
    deallocate(recv_counts, displs)
  end subroutine gather_positions

  !---------------------------------------------------------------------------
  !** All neighbors of every atom within the distance rmax, for analysis in a driver
  !** (not used by the forces). Unlike the pair lists this is a full list (j is listed
  !** for i and i for j), it includes bonded partners, and it does not depend on the
  !** pair styles.
  !**   cmask, nmask : one flag per atom type; only central atoms of the types set in
  !**                  cmask and neighbors of the types set in nmask
  !** Result on rank 0, indexed by global atom ID: the neighbors of atom i are
  !** list(first(i):first(i+1)-1), and (dx,dy,dz) of the same index is the vector from
  !** atom i to that neighbor (nearest image). On the other ranks the list is empty.
  !**
  !** Each rank searches around its local atoms among its local and ghost atoms, whose
  !** positions already hold the right periodic image. The ghost shell is complete up
  !** to the cutoff of the pair forces, so rmax must not exceed it (the caller checks).
  module subroutine gather_neighbors(mtk,rmax,cmask,nmask,first,list,dx,dy,dz)
    class(mtk_object), intent(in) :: mtk
    real(pr), intent(in) :: rmax
    logical, dimension(:), intent(in) :: cmask, nmask
    integer, dimension(:), intent(out), allocatable :: first, list
    real(pr), dimension(:), intent(out), allocatable :: dx, dy, dz

    integer :: ntot, nc(3), c(3), i, j, k, d, n, pass, ix, iy, iz, cell, r, ierr, id, src
    integer :: mytotal
    real(pr) :: lo(3), w(3), ext, rsq, x, y, z, ddx, ddy, ddz
    integer, dimension(:), allocatable :: head, next, cnt, nb_id
    integer, dimension(:), allocatable :: recv_n, displs, recv_id, recv_cnt, tot_r, displs_t, recv_nb, start
    real(pr), dimension(:), allocatable :: nb_x, nb_y, nb_z, recv_x, recv_y, recv_z

    associate(nlocal=>mtk%nlocal, rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, natoms=>mtk%NumberOfAtoms)
      ntot=nlocal+mtk%nghosts
      rsq=rmax**2

      !** cells of edge >= rmax over the bounding box of the local and ghost atoms
      nc=1
      w=1._pr
      lo=0._pr
      if(ntot > 0)then
        lo=(/minval(rx(1:ntot)),minval(ry(1:ntot)),minval(rz(1:ntot))/)
        do d=1,3
          select case(d)
          case(1); ext=maxval(rx(1:ntot))-lo(1)
          case(2); ext=maxval(ry(1:ntot))-lo(2)
          case(3); ext=maxval(rz(1:ntot))-lo(3)
          end select
          nc(d)=max(1,min(int(ext/rmax),128))
          w(d)=max(ext,tiny(1._pr))/real(nc(d),pr)
        end do
      end if
      allocate(head(nc(1)*nc(2)*nc(3)), next(max(ntot,1)))
      head=0
      do j=1,ntot
        if(.not. nmask(mtk%AtomType(mtk%AtomId(j))))cycle
        c(1)=min(int((rx(j)-lo(1))/w(1)),nc(1)-1)
        c(2)=min(int((ry(j)-lo(2))/w(2)),nc(2)-1)
        c(3)=min(int((rz(j)-lo(3))/w(3)),nc(3)-1)
        cell=1+c(1)+nc(1)*(c(2)+nc(2)*c(3))
        next(j)=head(cell)
        head(cell)=j
      end do

      !** pass 1 counts the neighbors of each local atom, pass 2 stores them
      allocate(cnt(max(nlocal,1)))
      do pass=1,2
        n=0
        do i=1,nlocal
          if(pass == 1)cnt(i)=0
          if(.not. cmask(mtk%AtomType(mtk%AtomId(i))))cycle
          x=rx(i); y=ry(i); z=rz(i)
          c(1)=min(int((x-lo(1))/w(1)),nc(1)-1)
          c(2)=min(int((y-lo(2))/w(2)),nc(2)-1)
          c(3)=min(int((z-lo(3))/w(3)),nc(3)-1)
          do iz=max(c(3)-1,0),min(c(3)+1,nc(3)-1)
            do iy=max(c(2)-1,0),min(c(2)+1,nc(2)-1)
              do ix=max(c(1)-1,0),min(c(1)+1,nc(1)-1)
                j=head(1+ix+nc(1)*(iy+nc(2)*iz))
                do while(j /= 0)
                  if(j /= i)then
                    ddx=rx(j)-x; ddy=ry(j)-y; ddz=rz(j)-z
                    if(ddx*ddx+ddy*ddy+ddz*ddz < rsq)then
                      n=n+1
                      if(pass == 1)then
                        cnt(i)=cnt(i)+1
                      else
                        nb_id(n)=mtk%AtomId(j)
                        nb_x(n)=ddx; nb_y(n)=ddy; nb_z(n)=ddz
                      end if
                    end if
                  end if
                  j=next(j)
                end do
              end do
            end do
          end do
        end do
        if(pass == 1)allocate(nb_id(max(n,1)), nb_x(max(n,1)), nb_y(max(n,1)), nb_z(max(n,1)))
      end do
      mytotal=n

      !** to rank 0: the ID and the number of neighbors of each local atom, then the lists
      allocate(recv_n(0:nprocs-1), displs(0:nprocs-1), tot_r(0:nprocs-1), displs_t(0:nprocs-1))
      allocate(recv_id(natoms), recv_cnt(natoms))
      call mpi_gather(nlocal,1,MPI_INTEGER,recv_n,1,MPI_INTEGER,0,CART_COMM,ierr)
      call mpi_gather(mytotal,1,MPI_INTEGER,tot_r,1,MPI_INTEGER,0,CART_COMM,ierr)
      displs=0
      displs_t=0
      n=0
      if(myrank == 0)then
        do r=1,nprocs-1
          displs(r)=displs(r-1)+recv_n(r-1)
          displs_t(r)=displs_t(r-1)+tot_r(r-1)
        end do
        n=sum(tot_r)
      end if
      allocate(recv_nb(max(n,1)), recv_x(max(n,1)), recv_y(max(n,1)), recv_z(max(n,1)))
      call mpi_gatherv(mtk%AtomId,nlocal,MPI_INTEGER,recv_id,recv_n,displs,MPI_INTEGER,0,CART_COMM,ierr)
      call mpi_gatherv(cnt,nlocal,MPI_INTEGER,recv_cnt,recv_n,displs,MPI_INTEGER,0,CART_COMM,ierr)
      call mpi_gatherv(nb_id,mytotal,MPI_INTEGER,recv_nb,tot_r,displs_t,MPI_INTEGER,0,CART_COMM,ierr)
      call mpi_gatherv(nb_x,mytotal,MPI_REAL,recv_x,tot_r,displs_t,MPI_REAL,0,CART_COMM,ierr)
      call mpi_gatherv(nb_y,mytotal,MPI_REAL,recv_y,tot_r,displs_t,MPI_REAL,0,CART_COMM,ierr)
      call mpi_gatherv(nb_z,mytotal,MPI_REAL,recv_z,tot_r,displs_t,MPI_REAL,0,CART_COMM,ierr)

      !** on rank 0: order by atom ID
      allocate(first(natoms+1), list(n), dx(n), dy(n), dz(n))
      first=1
      if(myrank == 0)then
        allocate(start(natoms))
        src=1
        do i=1,natoms
          start(recv_id(i))=src
          first(recv_id(i)+1)=recv_cnt(i)
          src=src+recv_cnt(i)
        end do
        do id=1,natoms
          k=first(id+1)
          first(id+1)=first(id)+k
          list(first(id):first(id+1)-1)=recv_nb(start(id):start(id)+k-1)
          dx(first(id):first(id+1)-1)=recv_x(start(id):start(id)+k-1)
          dy(first(id):first(id+1)-1)=recv_y(start(id):start(id)+k-1)
          dz(first(id):first(id+1)-1)=recv_z(start(id):start(id)+k-1)
        end do
      end if
    end associate
  end subroutine gather_neighbors

  !---------------------------------------------------------------------------
  subroutine finalize_mpi()
    integer :: ierr
    call mpi_finalize(ierr)
  end subroutine finalize_mpi

  !---------------------------------------------------------------------------
  integer function particle_owner(x, y, z, box)
    real(pr), intent(in) :: x, y, z, box
    integer :: c(3), ierr
    c(1) = min(int((x + 0.5_pr*box) / (box/real(dims(1),pr))), dims(1)-1)
    c(2) = min(int((y + 0.5_pr*box) / (box/real(dims(2),pr))), dims(2)-1)
    c(3) = min(int((z + 0.5_pr*box) / (box/real(dims(3),pr))), dims(3)-1)
    c = max(c, 0)
    call mpi_cart_rank(CART_COMM, c, particle_owner, ierr)
  end function particle_owner

  real(pr) function get_coord(rx, ry, rz, i, d)
    real(pr), intent(in), dimension(:) :: rx, ry, rz
    integer,  intent(in) :: i, d
    select case(d)
      case(1); get_coord = rx(i)
      case(2); get_coord = ry(i)
      case(3); get_coord = rz(i)
    end select
  end function get_coord

end submodule mpi_domain
