  !** Constants of the code. This file is included by the module consts (used inside the
  !** library) and by the module md_mtk (the library's public interface), so that a driver
  !** gets the same constants from md_mtk.mod alone. The including module must have
  !**   use, intrinsic :: iso_fortran_env, only: SP=>real32, DP=>real64, int64, int32, int16, int8

  !** Floating Point precision
  integer, parameter  :: PR=SP

  !** Mathematical constants
  real(DP), parameter :: PI=3.141592653589793238462643383279502884197_DP
  real(DP), parameter :: TWOPI=6.283185307179586476925286766559005768394_DP
  real(DP), parameter :: PIO2=1.57079632679489661923132169163975144209858_DP
  real(DP), parameter :: SQRT2=1.41421356237309504880168872420969807856967_DP

  !** Physical constants (Copied from NIST website)
  real(DP), parameter :: ATOMIC_MASS_UNIT=1.660538782e-27_DP
  real(DP), parameter :: ELECTRONIC_CHARGE=1.602176487e-19_DP
  real(DP), parameter :: BOLTZMANN_CONSTANT=1.3806504e-23_DP
  real(DP), parameter :: VACUUM_PERMITTIVITY=8.854187817e-12_DP
  real(DP), parameter :: AVOGADRO_NUMBER=1._DP/(ATOMIC_MASS_UNIT*1000._PR)
  real(DP), parameter :: MOLAR_GAS_CONSTANT=BOLTZMANN_CONSTANT*AVOGADRO_NUMBER

  !** Fundamental Units
  real(DP), parameter :: ANGSTROM=1.0e-10_DP
  real(DP), parameter :: PICO_SECOND=1.0e-12_DP
  real(DP), parameter :: UNIT_LENGTH=ANGSTROM
  real(DP), parameter :: UNIT_MASS=ATOMIC_MASS_UNIT
  real(DP), parameter :: UNIT_TIME=PICO_SECOND/1000._DP
  real(DP), parameter :: UNIT_CHARGE=ELECTRONIC_CHARGE

  !** Derived Units
  real(DP), parameter :: UNIT_VOLUME=UNIT_LENGTH**3
  real(DP), parameter :: UNIT_CONCENTRATION=1._DP/UNIT_VOLUME
  real(DP), parameter :: UNIT_DENSITY=UNIT_MASS/UNIT_LENGTH**3
  real(DP), parameter :: UNIT_VELOCITY=UNIT_LENGTH/UNIT_TIME
  real(DP), parameter :: UNIT_FORCE=UNIT_MASS*UNIT_LENGTH/UNIT_TIME**2
  real(DP), parameter :: UNIT_DPESSURE=UNIT_MASS/UNIT_LENGTH/UNIT_TIME**2
  real(DP), parameter :: UNIT_ENERGY=UNIT_MASS*UNIT_LENGTH**2/UNIT_TIME**2
  real(DP), parameter :: UNIT_TEMPERATURE=UNIT_ENERGY/BOLTZMANN_CONSTANT

  !** Conversion Factors
  !** energy: internal unit -> kcal/mol (divide to convert kcal/mol to the internal unit)
  real(DP), parameter :: TO_KCAL=UNIT_ENERGY*AVOGADRO_NUMBER/4184._DP
  real(DP), parameter :: K_COULOMB=(UNIT_CHARGE**2)/(4._DP*PI*VACUUM_PERMITTIVITY*UNIT_LENGTH)/UNIT_ENERGY
 
  !** String constants
  integer, parameter  :: strlen=64
  integer, parameter  :: lstrlen=256
  integer, parameter  :: xlstrlen=1024
  character(len=lstrlen), parameter :: Dashed_Line='#============================================================================================'

  integer, parameter  :: DEFAULT_SIZE=10
  integer, parameter  :: INCR_SIZE=10
