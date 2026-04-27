module mpi_domain
  !*************************************************************************
  !**  3D Cartesian domain decomposition for the SPC/Fw water MD code.    **
  !**  Patterned on LJ/mpi_domain.f90; adapted for:                        **
  !**    - mixed precision (pr positions/velocities, dp accelerations)     **
  !**    - per-atom global-ID tracking for bonded / PME / exclusion lookups**
  !**    - ghost extent = rcut + neigh_skin                                **
  !**  Accelerations are NOT shipped on migration — they are recomputed in **
  !**  the integrator right after migration.                               **
  !*************************************************************************
  use mpi
  use consts, only: pr, dp
  use config_class, only: config_object
  implicit none

  integer :: myrank, nprocs, CART_COMM

  integer, dimension(3) :: dims, coords
  integer, dimension(6) :: face_neighbors  ! -x,+x,-y,+y,-z,+z
  real(pr), dimension(3) :: domlo, domhi

  ! Saved ghost-exchange metadata reused by ghost_update between rebuilds
  integer :: ns_lo_sv(3), ns_hi_sv(3), nr_lo_sv(3), nr_hi_sv(3)
  integer :: recv_hi_slot(3), recv_lo_slot(3)
  real(pr) :: wrap_lo_off(3), wrap_hi_off(3)

  real(pr), dimension(:,:), allocatable :: slo, shi, rlo, rhi
  integer, dimension(:), allocatable :: gslo, gshi, grlo, grhi
  real(pr), dimension(:,:), allocatable :: slo_m, shi_m, rlo_m, rhi_m
  integer, dimension(:), allocatable :: gslo_m, gshi_m, grlo_m, grhi_m
  integer, dimension(:,:), allocatable  :: idx_lo, idx_hi


contains

  !---------------------------------------------------------------------------
  subroutine setup_mpi_domain(NumberOfAtoms,box,rskin,neigh_skin)
    integer, intent(in) :: NumberOfAtoms
    real(pr), intent(in) :: box, rskin, neigh_skin

    integer :: ierr, d, src, dest
    logical :: periods(3)

    real(pr) :: ghost_vol, migrate_vol, vol
    integer :: max_buf

    !** Initialize mpi and get information such as number of processors and rank
    call mpi_init(ierr)
    call mpi_comm_size(MPI_COMM_WORLD, nprocs, ierr)
    call mpi_comm_rank(MPI_COMM_WORLD, myrank, ierr)

    !** Automatically partition the total number of processes into domains along each dimension
    dims = 0
    call mpi_dims_create(nprocs, 3, dims, ierr)

    !** Create Cartesian communicator from MPI_COMM_WORLD
    periods = .true.
    call mpi_cart_create(MPI_COMM_WORLD, 3, dims, periods, .false., CART_COMM, ierr)
    !** Get cartesian coordinates for each rank
    call mpi_cart_coords(CART_COMM, myrank, 3, coords, ierr)

    !** Get the face neighbors using mpi_cart_shift
    do d = 1, 3
      call mpi_cart_shift(CART_COMM, d-1, 1, src, dest, ierr)
      face_neighbors(2*d-1) = src
      face_neighbors(2*d)   = dest
    end do

    !** identify domain boundaries along each dimension
    do d = 1, 3
      domlo(d) = -0.5_pr*box + coords(d) * (box/real(dims(d),pr))
      domhi(d) = domlo(d) + box/real(dims(d),pr)
    end do

    !** domain sizes should be larger than rskin
    do d = 1, 3
      if ((domhi(d)-domlo(d)) <= rskin) then
        if (myrank == 0) write(*,*) 'ERROR: domain size <= rskin in dimension', d
        call mpi_abort(MPI_COMM_WORLD, 1, ierr)
      end if
    end do

    !** Shift for wrapping coordinates in a PBC
    do d=1,3
      wrap_lo_off(d) = 0._pr;  if (coords(d) == 0)         wrap_lo_off(d) =  box
      wrap_hi_off(d) = 0._pr;  if (coords(d) == dims(d)-1) wrap_hi_off(d) = -box
    end do

    !** Plimpton sequential exchange: by dimension d, ntotal includes ghosts from earlier
    !** dimensions, so the hi-face slab in d spans the extended area of all prior dims.
    !** Use the largest such slab: (Lx+2r)*(Ly+2r)*r for the last dimension.
    ghost_vol=maxval((/(domhi(1)-domlo(1)+2._pr*rskin)*(domhi(2)-domlo(2)+2._pr*rskin),&
                 (domhi(1)-domlo(1)+2._pr*rskin)*(domhi(3)-domlo(3)+2._pr*rskin),&
                 (domhi(2)-domlo(2)+2._pr*rskin)*(domhi(3)-domlo(3)+2._pr*rskin)/))*rskin
    vol=box**3
    max_buf=int(ghost_vol/vol*real(NumberOfAtoms,pr))*2   !** Twice the average number
    allocate(slo(3,max_buf), shi(3,max_buf), rlo(3,max_buf), rhi(3,max_buf))
    allocate(gslo(max_buf), gshi(max_buf), grlo(max_buf), grhi(max_buf))
    allocate(idx_lo(max_buf,3), idx_hi(max_buf,3))
    migrate_vol=maxval((/(domhi(1)-domlo(1))*(domhi(2)-domlo(2)),&
                 (domhi(1)-domlo(1))*(domhi(3)-domlo(3)),&
                 (domhi(2)-domlo(2))*(domhi(3)-domlo(3))/))*neigh_skin
    max_buf=int(migrate_vol/vol*real(NumberOfAtoms,pr))*3   !** Twice the average number
    allocate(slo_m(6,max_buf), shi_m(6,max_buf), rlo_m(6,max_buf), rhi_m(6,max_buf))
    allocate(gslo_m(max_buf), gshi_m(max_buf), grlo_m(max_buf), grhi_m(max_buf))
    
    if (myrank == 0) write(*,'(a,3i4)') ' MPI Cartesian grid:', dims

  end subroutine setup_mpi_domain

  !---------------------------------------------------------------------------
  ! Rank 0 owns the full initial configuration and ships each atom to the
  ! rank that currently owns its position.
  !---------------------------------------------------------------------------
  subroutine distribute_particles(config,box,rskin,max_buf)
    class(config_object), intent(inout) :: config
    real(pr), intent(in) :: box, rskin
    integer, intent(out) :: max_buf

    integer :: i, r, ierr, owner, rcnt
    real(pr) :: extended_vol
    real(pr), allocatable :: sbuf(:,:,:)
    integer,  allocatable :: gbuf(:,:)
    integer,  allocatable :: scnt(:)
    real(pr), allocatable :: rbuf(:,:)
    integer,  allocatable :: grbuf(:)

    !** Buffer sized to domain + ghost shell on all faces, edges, and corners
    extended_vol = product(domhi - domlo + 2._pr*rskin)
    max_buf = int(extended_vol / box**3 * real(config%NumberOfAtoms, pr)) * 2
    !** allocate local arrays
    allocate(config%rx(max_buf), config%ry(max_buf), config%rz(max_buf)) 
    allocate(config%vx(max_buf), config%vy(max_buf), config%vz(max_buf)) 
    allocate(config%AtomId(max_buf))

    associate(rx_g=>config%rx_g, ry_g=>config%ry_g, rz_g=>config%rz_g, &
      vx_g=>config%vx_g, vy_g=>config%vy_g, vz_g=>config%vz_g, &
      rx=>config%rx, ry=>config%ry, rz=>config%rz, &
      vx=>config%vx, vy=>config%vy, vz=>config%vz, &
      AtomId_g=>config%AtomId_g, AtomId=>config%AtomId, &
      NumberOfAtoms=>config%NumberOfAtoms, nlocal=>config%nlocal)
      
    if (myrank == 0) then
      allocate(sbuf(6, max_buf, 0:nprocs-1))
      allocate(gbuf(max_buf, 0:nprocs-1))
      allocate(scnt(0:nprocs-1))
      scnt = 0
      do i = 1, NumberOfAtoms
        owner = particle_owner(rx_g(i), ry_g(i), rz_g(i), box)
        scnt(owner) = scnt(owner) + 1
        sbuf(1,scnt(owner),owner) = rx_g(i);  sbuf(2,scnt(owner),owner) = ry_g(i)
        sbuf(3,scnt(owner),owner) = rz_g(i);  sbuf(4,scnt(owner),owner) = vx_g(i)
        sbuf(5,scnt(owner),owner) = vy_g(i);  sbuf(6,scnt(owner),owner) = vz_g(i)
        gbuf(scnt(owner), owner)  = AtomId_g(i)
      end do

      nlocal = scnt(0)
      do i = 1, nlocal
        rx(i)=sbuf(1,i,0); ry(i)=sbuf(2,i,0); rz(i)=sbuf(3,i,0)
        vx(i)=sbuf(4,i,0); vy(i)=sbuf(5,i,0); vz(i)=sbuf(6,i,0)
        AtomId(i) = gbuf(i,0)
      end do

      do r = 1, nprocs-1
        call mpi_send(scnt(r), 1, MPI_INTEGER, r, 0, CART_COMM, ierr)
        if (scnt(r) > 0) then
          call mpi_send(sbuf(1,1,r), 6*scnt(r), MPI_REAL,    r, 1, CART_COMM, ierr)
          call mpi_send(gbuf(1,r),     scnt(r), MPI_INTEGER, r, 2, CART_COMM, ierr)
        end if
      end do
      deallocate(sbuf, gbuf, scnt)

    else
      call mpi_recv(rcnt, 1, MPI_INTEGER, 0, 0, CART_COMM, MPI_STATUS_IGNORE, ierr)
      nlocal = rcnt
      if (rcnt > 0) then
        allocate(rbuf(6, rcnt), grbuf(rcnt))
        call mpi_recv(rbuf,  6*rcnt, MPI_REAL,    0, 1, CART_COMM, MPI_STATUS_IGNORE, ierr)
        call mpi_recv(grbuf,   rcnt, MPI_INTEGER, 0, 2, CART_COMM, MPI_STATUS_IGNORE, ierr)
        do i = 1, rcnt
          rx(i)=rbuf(1,i); ry(i)=rbuf(2,i); rz(i)=rbuf(3,i)
          vx(i)=rbuf(4,i); vy(i)=rbuf(5,i); vz(i)=rbuf(6,i)
          AtomId(i) = grbuf(i)
        end do
        deallocate(rbuf, grbuf)
      end if
    end if
    end associate

  end subroutine distribute_particles

  !---------------------------------------------------------------------------
  ! Exchange ghost positions + atom ids
  ! Updates module variable nghosts and saves metadata for ghost_update.
  !---------------------------------------------------------------------------
  subroutine ghost_exchange(config,box,rskin)
    class(config_object), intent(inout) :: config
    real(pr), intent(in) :: box,rskin

    integer :: d, i, ns_lo, ns_hi, nr_lo, nr_hi, ierr, ntotal

    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, AtomId=>config%AtomId, &
      nlocal=>config%nlocal, nghosts=>config%nghosts)

    nghosts = 0   !** number of ghost atoms
    ntotal  = nlocal

    !** Use sequential exchanges across dimensions. Requires only 6 MPI messages to send 
    !** data over 26 neighbors. Idea proposed by Plimpton
    do d = 1, 3
      ns_lo = 0;  ns_hi = 0
      do i = 1, ntotal
        if (get_coord(rx,ry,rz,i,d) < domlo(d) + rskin) then
          !** count
          ns_lo = ns_lo + 1
          !** index
          idx_lo(ns_lo, d) = i
          !** ghost buffer
          slo(1,ns_lo) = rx(i);  slo(2,ns_lo) = ry(i);  slo(3,ns_lo) = rz(i)
          gslo(ns_lo)  = AtomId(i)
          ! Wrap coordinate if this face is the global periodic boundary
          slo(d,ns_lo)=slo(d,ns_lo)+wrap_lo_off(d)
        end if
        if (get_coord(rx,ry,rz,i,d) > domhi(d) - rskin) then
          !** count
          ns_hi = ns_hi + 1
          !** index
          idx_hi(ns_hi, d) = i
          !** ghost buffer
          shi(1,ns_hi) = rx(i);  shi(2,ns_hi) = ry(i);  shi(3,ns_hi) = rz(i)
          gshi(ns_hi)  = AtomId(i)
          ! Wrap coordinate if this face is the global periodic boundary
          shi(d,ns_hi)=shi(d,ns_hi)+wrap_hi_off(d)
        end if
      end do
      !** save counts for later usage in "ghost_update". idx_lo and idx_hi are already global variables
      ns_lo_sv(d) = ns_lo;  ns_hi_sv(d) = ns_hi

      ! Exchange counts
      call mpi_sendrecv(ns_lo, 1, MPI_INTEGER, face_neighbors(2*d-1), 10+d, &
                        nr_hi, 1, MPI_INTEGER, face_neighbors(2*d),   10+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      call mpi_sendrecv(ns_hi, 1, MPI_INTEGER, face_neighbors(2*d),   20+d, &
                        nr_lo, 1, MPI_INTEGER, face_neighbors(2*d-1), 20+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)

      ! Exchange positions
      call mpi_sendrecv(slo, 3*ns_lo, MPI_REAL, face_neighbors(2*d-1), 30+d, &
                        rhi, 3*nr_hi, MPI_REAL, face_neighbors(2*d),   30+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      call mpi_sendrecv(shi, 3*ns_hi, MPI_REAL, face_neighbors(2*d),   40+d, &
                        rlo, 3*nr_lo, MPI_REAL, face_neighbors(2*d-1), 40+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)

      ! Exchange global IDs
      call mpi_sendrecv(gslo, ns_lo, MPI_INTEGER, face_neighbors(2*d-1), 50+d, &
                        grhi, nr_hi, MPI_INTEGER, face_neighbors(2*d),   50+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      call mpi_sendrecv(gshi, ns_hi, MPI_INTEGER, face_neighbors(2*d),   60+d, &
                        grlo, nr_lo, MPI_INTEGER, face_neighbors(2*d-1), 60+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)

      ! Append received ghosts
      recv_hi_slot(d) = ntotal + 1
      do i = 1, nr_hi
        ntotal = ntotal + 1;  nghosts = nghosts + 1
        rx(ntotal) = rhi(1,i);  ry(ntotal) = rhi(2,i);  rz(ntotal) = rhi(3,i)
        AtomId(ntotal) = grhi(i)
      end do
      recv_lo_slot(d) = ntotal + 1
      do i = 1, nr_lo
        ntotal = ntotal + 1;  nghosts = nghosts + 1
        rx(ntotal) = rlo(1,i);  ry(ntotal) = rlo(2,i);  rz(ntotal) = rlo(3,i)
        AtomId(ntotal) = grlo(i)
      end do
      !** save counts for later usage in "ghost_update". idx_lo and idx_hi are already global variables
      nr_hi_sv(d) = nr_hi;  nr_lo_sv(d) = nr_lo

    end do

    end associate

  end subroutine ghost_exchange

  !---------------------------------------------------------------------------
  ! Migrate particles that crossed a subdomain boundary to their new owners.
  ! Ships 6 reals (rx,ry,rz,vx,vy,vz) + 1 integer (gid) per migrating atom.
  ! Accelerations are NOT shipped — the integrator must recompute all force
  ! components immediately after migration.
  !---------------------------------------------------------------------------
  subroutine migrate_particles(config,box)
    class(config_object), intent(inout) :: config
    real(pr), intent(in) :: box

    integer :: d, i, ns_lo, ns_hi, nr_lo, nr_hi, ierr, new_n
    logical  :: keep(size(config%rx))

    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, vx=>config%vx, vy=>config%vy, vz=>config%vz, &
      AtomId=>config%AtomId, nlocal=>config%nlocal)

    do d = 1, 3
      ns_lo = 0;  ns_hi = 0
      keep(1:nlocal) = .true.
      do i = 1, nlocal
        if (get_coord(rx,ry,rz,i,d) < domlo(d)) then
          ns_lo = ns_lo + 1
          slo_m(:,ns_lo) = [rx(i),ry(i),rz(i),vx(i),vy(i),vz(i)]
          gslo_m(ns_lo)  = AtomId(i)
          if (coords(d) == 0) slo_m(d,ns_lo) = slo_m(d,ns_lo) + box
          keep(i) = .false.
        else if (get_coord(rx,ry,rz,i,d) >= domhi(d)) then
          ns_hi = ns_hi + 1
          shi_m(:,ns_hi) = [rx(i),ry(i),rz(i),vx(i),vy(i),vz(i)]
          gshi_m(ns_hi)  = AtomId(i)
          if (coords(d) == dims(d)-1) shi_m(d,ns_hi) = shi_m(d,ns_hi) - box
          keep(i) = .false.
        end if
      end do

      !** send and receive buffer sizes
      call mpi_sendrecv(ns_lo, 1, MPI_INTEGER, face_neighbors(2*d-1), 70+d, &
                        nr_hi, 1, MPI_INTEGER, face_neighbors(2*d),   70+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      call mpi_sendrecv(ns_hi, 1, MPI_INTEGER, face_neighbors(2*d),   80+d, &
                        nr_lo, 1, MPI_INTEGER, face_neighbors(2*d-1), 80+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      !** send and receive buffers
      call mpi_sendrecv(slo_m, 6*ns_lo, MPI_REAL, face_neighbors(2*d-1), 90+d, &
                        rhi_m, 6*nr_hi, MPI_REAL, face_neighbors(2*d),   90+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      call mpi_sendrecv(shi_m, 6*ns_hi, MPI_REAL, face_neighbors(2*d),   100+d, &
                        rlo_m, 6*nr_lo, MPI_REAL, face_neighbors(2*d-1), 100+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      !** send and receive atom ids
      call mpi_sendrecv(gslo_m, ns_lo, MPI_INTEGER, face_neighbors(2*d-1), 110+d, &
                        grhi_m, nr_hi, MPI_INTEGER, face_neighbors(2*d),   110+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      call mpi_sendrecv(gshi_m, ns_hi, MPI_INTEGER, face_neighbors(2*d),   120+d, &
                        grlo_m, nr_lo, MPI_INTEGER, face_neighbors(2*d-1), 120+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)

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
  subroutine ghost_update(config)
    class(config_object), intent(inout) :: config

    integer :: d, i, k, slot, ierr

    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz)

    do d = 1, 3
      do k = 1, ns_lo_sv(d)
        i = idx_lo(k, d)
        slo(1,k) = rx(i);  slo(2,k) = ry(i);  slo(3,k) = rz(i)
        slo(d,k) = slo(d,k) + wrap_lo_off(d)
      end do
      do k = 1, ns_hi_sv(d)
        i = idx_hi(k, d)
        shi(1,k) = rx(i);  shi(2,k) = ry(i);  shi(3,k) = rz(i)
        shi(d,k) = shi(d,k) + wrap_hi_off(d)
      end do

      call mpi_sendrecv(slo, 3*ns_lo_sv(d), MPI_REAL, face_neighbors(2*d-1), 130+d, &
                        rhi, 3*nr_hi_sv(d), MPI_REAL, face_neighbors(2*d),   130+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)
      call mpi_sendrecv(shi, 3*ns_hi_sv(d), MPI_REAL, face_neighbors(2*d),   140+d, &
                        rlo, 3*nr_lo_sv(d), MPI_REAL, face_neighbors(2*d-1), 140+d, &
                        CART_COMM, MPI_STATUS_IGNORE, ierr)

      do i = 1, nr_hi_sv(d)
        slot = recv_hi_slot(d) + i - 1
        rx(slot) = rhi(1,i);  ry(slot) = rhi(2,i);  rz(slot) = rhi(3,i)
      end do
      do i = 1, nr_lo_sv(d)
        slot = recv_lo_slot(d) + i - 1
        rx(slot) = rlo(1,i);  ry(slot) = rlo(2,i);  rz(slot) = rlo(3,i)
      end do

    end do

    end associate

  end subroutine ghost_update

  !---------------------------------------------------------------------------
  ! Rebuild AtomIndex: map global atom ID -> current local (or ghost) slot.
  ! Entries not present on this rank remain 0.
  !---------------------------------------------------------------------------
  subroutine build_atom_index_map(config)
    class(config_object), intent(inout) :: config

    integer :: i, gid

!!$write(6,*)'Calling build_atom_index_map'
    associate(local_index=>config%local_index, ghost_index=>config%ghost_index, &
      nlocal=>config%nlocal, nghosts=>config%nghosts)

    local_index=0
    do i=1,nlocal
      gid=config%AtomId(i)
      local_index(gid)=i
    end do
    ghost_index=0
    do i=nlocal+1,nlocal+nghosts
      gid=config%AtomId(i)
      ghost_index(gid)=i
    end do
    end associate

    
  end subroutine build_atom_index_map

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

end module mpi_domain
