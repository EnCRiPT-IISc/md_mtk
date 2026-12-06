submodule(mtk_class) velocity
  use mpi_f08
  use consts, only: MOLAR_GAS_CONSTANT
  use random, only: GaussianRandomNumber
  use forcefield, only: Mass
  implicit none

contains
  module subroutine generate_velocities(mtk,vx,vy,vz)
    class(mtk_object), intent(inout) :: mtk
    real(pr), dimension(:), intent(out) :: vx, vy, vz

    real(pr) :: sigma, vf
    integer :: atype, atm

    associate(NumberOfAtoms=>mtk%NumberOfAtoms, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId_g)

      !** Generate Velocities and compute Momentum
      vf = 1.0e-7_8*MOLAR_GAS_CONSTANT*Temperature    ! LAMMPS units [real units, g A^2 * fs^-2 mol^-1]
      do atm=1,NumberOfAtoms
        atype=AtomType(AtomId(atm))
        sigma=sqrt(vf/Mass(atype))
        vx(atm)=sigma*GaussianRandomNumber()
        vy(atm)=sigma*GaussianRandomNumber()
        vz(atm)=sigma*GaussianRandomNumber()
      end do
    end associate

  end subroutine generate_velocities

  module subroutine zero_linear_momentum(mtk,vx,vy,vz)
    class(mtk_object), intent(inout) :: mtk
    real(pr), dimension(:), intent(inout) :: vx, vy, vz

    real(pr) :: mx, my, mz
    integer :: atype, atm

    associate(NumberOfAtoms=>mtk%NumberOfAtoms, AtomType=>mtk%AtomType, AtomId=>mtk%AtomId_g)
      mx=0._pr
      my=0._pr
      mz=0._pr
      !** Momentum
      do atm=1,NumberOfAtoms
        atype=AtomType(AtomId(atm))
        mx=mx+Mass(atype)*vx(atm)
        my=my+Mass(atype)*vy(atm)
        mz=mz+Mass(atype)*vz(atm)
      end do

      !** Zero the Linear Momentum
      mx=mx/real(mtk%NumberOfAtoms,pr)
      my=my/real(mtk%NumberOfAtoms,pr)
      mz=mz/real(mtk%NumberOfAtoms,pr)
      do atm=1,mtk%NumberOfAtoms
        atype=AtomType(AtomId(atm))
        vx(atm)=vx(atm)-mx/Mass(atype)
        vy(atm)=vy(atm)-my/Mass(atype)
        vz(atm)=vz(atm)-mz/Mass(atype)
      end do
    end associate

  end subroutine zero_linear_momentum

  module subroutine compute_kinetic_energy(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: atype, atm

    !** Compute Kinetic Energy and Linear Momentum
    mtk%eKin=0._dp
    do atm=1,mtk%nlocal
      atype=mtk%AtomType(mtk%AtomId(atm))
      mtk%eKin=mtk%eKin+0.5_dp*Mass(atype)*(mtk%vx(atm)**2+mtk%vy(atm)**2+mtk%vz(atm)**2)
    end do
  end subroutine compute_kinetic_energy

end submodule velocity
