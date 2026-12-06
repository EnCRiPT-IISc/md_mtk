program main
  use mpi_f08
  use mtk_class, only: mtk_object, mtk_snapshot, &
    pr, dp, UNIT_TEMPERATURE,UNIT_ENERGY, AVOGADRO_NUMBER, RandomNumber, Temperature
  implicit none

  type(mtk_object) :: mtk
  type(mtk_snapshot) :: snapshot

  real(dp) :: pe_old(6),pe_new(6),ke_old,ke_new,e_old,e_new
  real(pr) :: xrnd, arg
  integer :: i,icount, myrank,ierr,nmoves,nsteps
  logical :: accept
  real(pr), dimension(:), allocatable :: vx,vy,vz
  real(pr), dimension(:), allocatable :: rx,ry,rz

  call mpi_init(ierr)
  call mpi_comm_rank(MPI_COMM_WORLD, myrank, ierr)

  call mtk%init('input.json',MPI_COMM_WORLD)
!!$  call mtk%nve_run
!!$  call mtk%write_config
!!$  call mpi_finalize(ierr)
!!$  stop

  allocate(vx(mtk%NumberOfAtoms), vy(mtk%NumberOfAtoms), vz(mtk%NumberOfAtoms)) 
  nmoves=200
  nsteps=10
  call mpi_bcast(nmoves,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  call mpi_bcast(nsteps,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  icount=0
  call mtk%init_snapshot(snapshot)
  call mtk%save_snapshot(snapshot)
  do i=1,nmoves
    call mtk%get_energy(pe_old,ke_old)
    e_old=sum(pe_old)+ke_old
    call mtk%nve_run(nsteps)
    call mtk%get_energy(pe_new,ke_new)
    e_new=sum(pe_new)+ke_new
    if(myrank == 0)then
      arg=(e_new-e_old)*UNIT_TEMPERATURE/Temperature
      xrnd=RandomNumber()
      if(xrnd < exp(-arg))then
        icount=icount+1
        accept=.true.
      else
        accept=.false.
      end if
      if(mod(i,10)==0)write(0,'(i4,2f20.4,2f10.4,l4)')i,pe_old(5)*UNIT_ENERGY*AVOGADRO_NUMBER/4184._dp,e_old*UNIT_ENERGY*AVOGADRO_NUMBER/4184._dp,arg,xrnd,accept
    end if

    call mpi_bcast(accept,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
    if(accept)then
      call mtk%save_snapshot(snapshot)
    else
      call mtk%restore_snapshot(snapshot)
    end if
    !** new velocities; for rigid molecules the components along their bonds are
    !** removed, which needs the current positions
    call mtk%gather_positions(MPI_COMM_WORLD,rx,ry,rz)
    if(myrank==0)then
      call mtk%generate_velocities(vx,vy,vz)
      call mtk%constrain_velocities(rx,ry,rz,vx,vy,vz)
    end if
    call mtk%scatter_velocities(MPI_COMM_WORLD,vx,vy,vz)
  end do

  if(myrank==0)write(0,*)'icount : ',icount
  if(myrank==0)write(0,*)' accpt rate : ',real(icount,pr)/real(nmoves,pr)

  call mpi_finalize(ierr)

end program main
