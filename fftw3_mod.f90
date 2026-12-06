module fftw3_mod
  !** the kinds and types that the FFTW interface files use
  use, intrinsic :: iso_c_binding, only: C_INT, C_INT32_T, C_INTPTR_T, C_SIZE_T, C_CHAR, C_FLOAT, C_DOUBLE, &
    C_FLOAT_COMPLEX, C_DOUBLE_COMPLEX, C_PTR, C_FUNPTR
  include 'fftw3-mpi.f03'
end module fftw3_mod
