module consts
  use, intrinsic :: iso_fortran_env, only: SP=>real32, DP=>real64, int64, int32, int16, int8
  implicit none
  public 
  save

  !** the constants are in consts.inc, which the module md_mtk includes as well
  include 'consts.inc'

end module consts

