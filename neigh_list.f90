module neigh_list
  use mpi
  use consts, only: pr, PI
  use config_class, only: config_object
  use mpi_domain, only: CART_COMM, migrate_particles, ghost_exchange, build_atom_index_map, ghost_update
  implicit none
  private
  save

  !============================================================================================================
  !** Verlet Neighbor List
  type :: NeighborListInfo
    !** cell list
    integer :: ncells
    real(pr) :: cell
    integer, allocatable :: clist(:,:,:,:), clist_total(:,:,:)

    real(pr) :: neigh_skin, rskin, rskinsq
    integer, dimension(:), allocatable :: Total
    integer, dimension(:,:), allocatable :: list
    real(pr), dimension(:), allocatable :: dx,dy,dz
  contains
    procedure :: init
    procedure :: create
    procedure :: update
  end type NeighborListInfo

  interface
    subroutine wrap_coords_sse(rx, ry, rz, box, N) bind(c, name='wrap_coords_sse_')
      use, intrinsic :: iso_c_binding, only: c_float, c_int
      real(c_float), intent(inout) :: rx(*), ry(*), rz(*)
      real(c_float), intent(in)    :: box
      integer(c_int), intent(in)   :: N
    end subroutine
  end interface

  !============================================================================================================
  logical, dimension(:,:), allocatable :: special_bond

  !============================================================================================================
  public :: NeighborListInfo
  public :: special_bond

contains

  subroutine init(nlist,config,box,rcut)
    class(NeighborListInfo), intent(out) :: nlist
    type(config_object), intent(inout) :: config
    real(pr), intent(in) :: box, rcut

    integer :: max_buf, local_n
    real(pr) :: neigh_vol, vol

    associate(rskin=>nlist%rskin, rskinsq=>nlist%rskinsq, neigh_skin=>nlist%neigh_skin, cell=>nlist%cell, ncells=>nlist%ncells, &
      NumberOfAtoms=>config%NumberOfAtoms)

    rskin=rcut+neigh_skin
    rskinsq=rskin**2

    cell=rskin/2._pr
    ncells=int(box/cell)
    cell=box/real(ncells,pr)

    max_buf=2*(NumberOfAtoms/ncells**3)
!!$write(6,*)'Change max_buf in neigh_list.f90'
!!$max_buf=NumberOfAtoms
    allocate(nlist%clist(max_buf,-2:ncells+1,-2:ncells+1,-2:ncells+1), &
               nlist%clist_total(-2:ncells+1,-2:ncells+1,-2:ncells+1))

    neigh_vol=(4._pr/3._pr*PI*rskin**3)
    vol=box**3
    max_buf=2*int(real(NumberOfAtoms,pr)*neigh_vol/vol)
    local_n=size(config%rx)
    allocate(nlist%Total(local_n), nlist%list(max_buf,local_n), &
           nlist%dx(local_n), nlist%dy(local_n), nlist%dz(local_n))

    nlist%Total=0
    nlist%list=0
    nlist%dx=nlist%neigh_skin
    nlist%dy=nlist%neigh_skin
    nlist%dz=nlist%neigh_skin

    call nlist%create(config,box)

    end associate

  end subroutine init

  subroutine create(nlist,config,box)
    class(NeighborListInfo), intent(inout) :: nlist
    type(config_object), intent(inout) :: config
    real(pr), intent(in) :: box

    integer :: nx, ny, nz
    integer :: ix, iy, iz
    integer :: inx, iny, inz

    integer :: atm, atm1, atm2
    integer :: i, k
    real(pr) :: rxij, ryij, rzij, rijsq
    real(pr) :: boxinv, boxh

    nlist_:associate(cell=>nlist%cell, clist_total=>nlist%clist_total, clist=>nlist%clist, Total=>nlist%Total, list=>nlist%list, &
      dx=>nlist%dx, dy=>nlist%dy, dz=>nlist%dz, rskinsq=>nlist%rskinsq, ncells=>nlist%ncells)
    config_:associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, AtomId=>config%AtomId, nlocal=>config%nlocal, &
      nghosts=>config%nghosts)
    boxinv=1._pr/box
    boxh=0.5_pr*box

    !** build cell list
    clist_total=0
    do atm=1,nlocal
      inx=max(0,min(floor((rx(atm)+boxh)/cell),ncells-1))
      iny=max(0,min(floor((ry(atm)+boxh)/cell),ncells-1))
      inz=max(0,min(floor((rz(atm)+boxh)/cell),ncells-1))

      clist_total(inx,iny,inz)=clist_total(inx,iny,inz)+1
      clist(clist_total(inx,iny,inz),inx,iny,inz)=atm
    end do
    do atm=nlocal+1,nlocal+nghosts
      inx=floor((rx(atm)+boxh)/cell)
      iny=floor((ry(atm)+boxh)/cell)
      inz=floor((rz(atm)+boxh)/cell)

      clist_total(inx,iny,inz)=clist_total(inx,iny,inz)+1
      clist(clist_total(inx,iny,inz),inx,iny,inz)=atm
    end do

    !** build neighbor list. ** for local atoms only **
    do atm1=1,nlocal
      inx=max(0,min(floor((rx(atm1)+boxh)/cell),ncells-1))
      iny=max(0,min(floor((ry(atm1)+boxh)/cell),ncells-1))
      inz=max(0,min(floor((rz(atm1)+boxh)/cell),ncells-1))

      k=0
      do iz=inz-2,inz+2
        do iy=iny-2,iny+2
          do ix=inx-2,inx+2
            do i=1,clist_total(ix,iy,iz)
              atm2=clist(i,ix,iy,iz)
              if(atm2 <= atm1)cycle
              if(special_bond(AtomId(atm1),AtomId(atm2)))cycle
              rxij=rx(atm1)-rx(atm2)
              ryij=ry(atm1)-ry(atm2)
              rzij=rz(atm1)-rz(atm2)

              rijsq=rxij**2+ryij**2+rzij**2
              if(rijsq < rskinsq)then
                k=k+1
                list(k,atm1)=atm2
              end if
            end do
          end do
        end do
      end do
      Total(atm1)=k
      dx(atm1)=0._pr
      dy(atm1)=0._pr
      dz(atm1)=0._pr
    end do

    end associate config_
    end associate nlist_

  end subroutine create

  subroutine update(nlist,config,box)
    class(NeighborListInfo), intent(inout) :: nlist
    type(config_object), intent(inout) :: config
    real(pr), intent(in) :: box

    integer :: atm, ierr
    logical :: rebuild, rebuild_any

    rebuild=.false.
    do atm=1,config%nlocal
      if((nlist%dx(atm)**2+nlist%dy(atm)**2+nlist%dz(atm)**2) > 0.5_pr*nlist%neigh_skin)then
        rebuild=.true.
        exit
      end if
    end do

    call mpi_allreduce(rebuild, rebuild_any, 1, MPI_LOGICAL, MPI_LOR, CART_COMM, ierr)
    if(rebuild_any)then
      call migrate_particles(config,box)
      call ghost_exchange(config,box,nlist%rskin)
      call build_atom_index_map(config)
      call nlist%create(config,box)
    else
      call ghost_update(config)
    end if

  end subroutine update

end module neigh_list
