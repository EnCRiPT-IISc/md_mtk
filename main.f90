program main
  !** Driver: hybrid Monte Carlo. Uses the library only through the module md_mtk.
  use mpi_f08, only: MPI_Init, MPI_Finalize, MPI_Comm_rank, MPI_Bcast, MPI_COMM_WORLD, MPI_LOGICAL
  use md_mtk, only: md_system, pr, dp, UNIT_TEMPERATURE, TO_KCAL
  implicit none

  type(md_system) :: sys

  !** temperature of the Monte Carlo run (K); the library has no kT of its own
  real(pr), parameter :: temperature=298.15_pr
  !** in kcal/mol, the unit of sys%energy
  real(dp), parameter :: kT=temperature/UNIT_TEMPERATURE*TO_KCAL

  real(dp) :: pe_old,pe_new,ke_old,ke_new,e_old,e_new,arg
  real(pr) :: xrnd
  integer :: i,icount,myrank,ierr,nmoves,nsteps
  logical :: accept
  real(pr), dimension(:), allocatable :: rx,ry,rz

  call mpi_init(ierr)
  call mpi_comm_rank(MPI_COMM_WORLD, myrank, ierr)

  call sys%init('input.json',MPI_COMM_WORLD)
!!$  !** plain molecular dynamics
!!$  call sys%run()
!!$  call sys%write_config()
!!$  call mpi_finalize(ierr)
!!$  stop

  allocate(rx(sys%natoms()), ry(sys%natoms()), rz(sys%natoms()))
  nmoves=200
  nsteps=10
  icount=0
  !** velocities at the temperature of the run, not that of the input file
  call sys%new_velocities(temperature)
  call sys%save_state()
  do i=1,nmoves
    call sys%energy(pe_old,ke_old)
    e_old=pe_old+ke_old
    call sys%run(nsteps)
    call sys%energy(pe_new,ke_new)
    e_new=pe_new+ke_new
    if(myrank == 0)then
      arg=(e_new-e_old)/kT
      xrnd=sys%random_number()
      if(xrnd < exp(-arg))then
        icount=icount+1
        accept=.true.
      else
        accept=.false.
      end if
      if(mod(i,10)==0)write(0,'(i4,2f20.4,2f10.4,l4)')i,pe_old,e_old,arg,xrnd,accept
    end if

    call mpi_bcast(accept,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
    if(accept)then
      call sys%save_state()
    else
      call sys%restore_state()
    end if

    !** positions of the current state, on rank 0: property calculations go here
    call sys%positions(rx,ry,rz)

    call sys%new_velocities(temperature)
  end do

  if(myrank==0)write(0,*)'icount : ',icount
  if(myrank==0)write(0,*)' accpt rate : ',real(icount,pr)/real(nmoves,pr)

  call mpi_finalize(ierr)

end program main
