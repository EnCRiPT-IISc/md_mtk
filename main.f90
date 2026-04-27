program main
  use mpi
  use mtk_class, only: mtk_object
  implicit none
integer :: ierr

  type(mtk_object) :: mtk

  call mtk%init('input.json')

  call mtk%nve_run

call mpi_finalize(ierr)

  !stop 'Simulation completed successfully'

end program main
