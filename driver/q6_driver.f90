!---------------------------------------------------------------------------
! q6_driver: example of a driver that analyses the structure during a run.
!
! It runs MD in blocks through the MD-MTK library (module md_mtk) and, after
! each block, asks the library for the neighbors of every atom of one type
! (sys%neighbors) and computes their Steinhardt q6 order parameter. The mean
! q6 is written to q6.dat, one line per block: step number, mean q6.
!
! NOTE: the subroutine compute_q6 at the end of this file is a PLACEHOLDER.
! It returns q6 = 0 for every atom; the spherical-harmonics sum is still to
! be written. Its header describes the arrays it receives.
!
! Settings (name of the atom type, neighbor radius, number and length of the
! blocks) are the parameters at the top of the program. The program reads input.json,
! config.json and forcefield.json from the folder it is started in.
!
! Build, after "make install" of the library:
!   mpifort -I ~/.local/include/md_mtk q6_driver.f90 -L ~/.local/lib -lmd_mtk \
!           -Wl,-rpath,$HOME/.local/lib -o q6_driver
!---------------------------------------------------------------------------
program q6_driver
  use md_mtk
  use mpi_f08, only: mpi_init, mpi_finalize, mpi_comm_rank, MPI_COMM_WORLD
  implicit none

  !** settings
  integer,  parameter :: nblocks = 20          ! number of q6 evaluations
  integer,  parameter :: nsteps  = 100         ! MD steps between evaluations
  character(len=*), parameter :: atom_name = 'O'   ! atom type analysed: its "Name" in forcefield.json
  real(pr), parameter :: rmax    = 3.5_pr      ! neighbor radius (A), first minimum of g(r)

  type(md_system) :: sys
  integer, allocatable  :: first(:), list(:)
  real(pr), allocatable :: dx(:), dy(:), dz(:)
  real(dp), allocatable :: q6(:)
  integer :: ierr, myrank, natoms, iblock, ncenter, q6_unit, itype
  real(dp) :: q6_mean

  call mpi_init(ierr)
  call mpi_comm_rank(MPI_COMM_WORLD, myrank, ierr)
  call sys%init('input.json', MPI_COMM_WORLD)

  !** type number of the atoms to analyse
  itype = sys%type_index(atom_name)
  if(itype == 0)then
    if(myrank == 0)print *, 'no atom type named ', atom_name, ' in the force field'
    call mpi_finalize(ierr)
    stop
  end if

  natoms = sys%natoms()
  allocate(q6(natoms))
  if(rmax > sys%cutoff())then
    if(myrank == 0)print *, 'rmax is larger than the pair cutoff'
    call mpi_finalize(ierr)
    stop
  end if
  if(myrank == 0)open(newunit=q6_unit, file='q6.dat', action='write')

  do iblock = 1, nblocks
    call sys%run(nsteps)

    !** neighbors of type itype around every atom of type itype
    call sys%neighbors(rmax, first, list, dx, dy, dz, center_type=itype, neighbor_type=itype)

    !** the lists are filled on rank 0 only
    if(myrank == 0)then
      call compute_q6(natoms, first, list, dx, dy, dz, q6)

      !** average over the atoms that have neighbors
      ncenter = count(first(2:natoms+1) > first(1:natoms))
      q6_mean = sum(q6, mask = first(2:natoms+1) > first(1:natoms)) / max(ncenter, 1)
      write(q6_unit, '(i10,f12.6)') iblock*nsteps, q6_mean
    end if
  end do

  if(myrank == 0)close(q6_unit)
  call sys%write_config()
  call mpi_finalize(ierr)

contains

  !** PLACEHOLDER: q6 of every atom from its neighbor vectors.
  !**   neighbors of atom i : k = first(i) .. first(i+1)-1
  !**   list(k)             : ID of the neighbor
  !**   dx(k), dy(k), dz(k) : vector from atom i to that neighbor (A)
  !**   q6(i)               : result; 0 for an atom without neighbors
  !** To be written: for each atom, q6m = average over its neighbors of Y6m(unit vector),
  !** m = -6..6, then q6 = sqrt(4*pi/13 * sum_m |q6m|^2).
  subroutine compute_q6(natoms, first, list, dx, dy, dz, q6)
    integer,  intent(in)  :: natoms
    integer,  intent(in)  :: first(:), list(:)
    real(pr), intent(in)  :: dx(:), dy(:), dz(:)
    real(dp), intent(out) :: q6(:)
    integer :: i, k

    q6 = 0._dp
    do i = 1, natoms
      do k = first(i), first(i+1)-1
        ! accumulate Y6m of (dx(k), dy(k), dz(k)) / r here
      end do
    end do
  end subroutine compute_q6

end program q6_driver
