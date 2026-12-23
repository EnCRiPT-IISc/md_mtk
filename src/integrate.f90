submodule(mtk_class) integrate
  use, intrinsic :: iso_fortran_env, only: output_unit
  use mpi_f08, only: MPI_Allreduce, MPI_DOUBLE_PRECISION, MPI_SUM
  use consts, only: TO_KCAL
  implicit none

contains
  !=================================================================================================
  module subroutine nve_run(mtk,n_steps)
    class(mtk_object), intent(inout) :: mtk
    integer, intent(in), optional :: n_steps

    real(pr), dimension(:), allocatable :: rx_old, ry_old, rz_old
    real(dp) :: pe(6), ke
    real(pr) :: dth, dtsqh
    real(pr) :: sumvsq
    integer :: iterno, iter_r
    integer :: atype, atm
    logical :: update
    integer :: sim_unit
    integer :: NSteps
    integer :: ierr

    if(present(n_steps))then
      NSteps=n_steps
    else
      NSteps=mtk%NSteps
    end if

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, vx=>mtk%vx, vy=>mtk%vy, vz=>mtk%vz, dt=>mtk%TimeStep, &
      ax=>mtk%ax, ay=>mtk%ay, az=>mtk%az, ePot=>mtk%ePot, eKin=>mtk%eKin, nlocal=>mtk%nlocal, kspace=>mtk%kspace)

      dth=dt/2._pr
      dtsqh=dt**2/2._pr
      allocate(rx_old(nlocal), ry_old(nlocal), rz_old(nlocal))

      if(PrintLog)open(newunit=sim_unit,file=LogFile,action='write',position='append')
      do iterno=1,NSteps
        do iter_r=1,respa_steps
          !** 1st part of velocity verlet
          if(mod(iter_r-1,respa(1))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,1)*respa_factor(1)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,1)*respa_factor(1)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,1)*respa_factor(1)
          end if
          if(mod(iter_r-1,respa(2))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,2)*respa_factor(2)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,2)*respa_factor(2)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,2)*respa_factor(2)
          end if
          if(mod(iter_r-1,respa(3))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,3)*respa_factor(3)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,3)*respa_factor(3)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,3)*respa_factor(3)
          end if                            
          if(mod(iter_r-1,respa(4))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,4)*respa_factor(4)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,4)*respa_factor(4)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,4)*respa_factor(4)
          end if                            
          if(mod(iter_r-1,respa(5))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,5)*respa_factor(5)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,5)*respa_factor(5)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,5)*respa_factor(5)
          end if                            
          if(mod(iter_r-1,respa(6))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,6)*respa_factor(6)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,6)*respa_factor(6)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,6)*respa_factor(6)
          end if

          rx_old=rx(1:nlocal)
          ry_old=ry(1:nlocal)
          rz_old=rz(1:nlocal)
          rx(1:nlocal)=rx(1:nlocal)+dt*vx(1:nlocal)/respa_steps
          ry(1:nlocal)=ry(1:nlocal)+dt*vy(1:nlocal)/respa_steps
          rz(1:nlocal)=rz(1:nlocal)+dt*vz(1:nlocal)/respa_steps
          !** rigid molecules, position stage: constrained positions and the matching
          !** velocity correction
          call mtk%settle_positions(rx_old,ry_old,rz_old,dt/real(respa_steps,pr))
          nlist%dx(1:nlocal)=nlist%dx(1:nlocal)+(rx(1:nlocal)-rx_old)
          nlist%dy(1:nlocal)=nlist%dy(1:nlocal)+(ry(1:nlocal)-ry_old)
          nlist%dz(1:nlocal)=nlist%dz(1:nlocal)+(rz(1:nlocal)-rz_old)
          !** The rebuild test (scan + MPI_Allreduce) is needed only when non-bonded
          !** forces are due; bonded-only iterations refresh only the ghosts that
          !** bonded forces can reach (within rbond of the sub-domain).
          if(mod(iter_r,respa(5))==0 .or. mod(iter_r,respa(6))==0)then
            call nlist%update(mtk)
          else
            call mtk%ghost_update_bonded
          end if

          !** Compute forces
          if(mod(iter_r,respa(1))==0)call mtk%compute_forces_bond
          if(mod(iter_r,respa(2))==0)call mtk%compute_forces_angle
          if(mod(iter_r,respa(3))==0)call mtk%compute_forces_dihedral
          if(mod(iter_r,respa(4))==0)call mtk%compute_forces_improper
          if(mod(iter_r,respa(5))==0)call mtk%compute_forces_nonbonded
          if(mod(iter_r,respa(6))==0 .and. kspace)call mtk%compute_forces_spme4

          !** 2nd part of velocity verlet
          if(mod(iter_r,respa(1))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,1)*respa_factor(1)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,1)*respa_factor(1)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,1)*respa_factor(1)
          end if
          if(mod(iter_r,respa(2))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,2)*respa_factor(2)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,2)*respa_factor(2)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,2)*respa_factor(2)
          end if
          if(mod(iter_r,respa(3))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,3)*respa_factor(3)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,3)*respa_factor(3)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,3)*respa_factor(3)
          end if                            
          if(mod(iter_r,respa(4))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,4)*respa_factor(4)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,4)*respa_factor(4)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,4)*respa_factor(4)
          end if                            
          if(mod(iter_r,respa(5))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,5)*respa_factor(5)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,5)*respa_factor(5)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,5)*respa_factor(5)
          end if                            
          if(mod(iter_r,respa(6))==0)then
            vx(1:nlocal)=vx(1:nlocal)+dth*ax(1:nlocal,6)*respa_factor(6)
            vy(1:nlocal)=vy(1:nlocal)+dth*ay(1:nlocal,6)*respa_factor(6)
            vz(1:nlocal)=vz(1:nlocal)+dth*az(1:nlocal,6)*respa_factor(6)
          end if
          !** rigid molecules, velocity stage: no relative velocity along the bonds
          call mtk%settle_velocities

        end do

        !** Print
        !** PrintLog is false when the print frequency is zero (read_input); max() keeps
        !** mod() defined in that case, since .and. need not skip its second operand
        if(PrintLog .and. mod(iterno,max(PrintFrequency,1)) == 0)then
          !** Potential Energy
          call MPI_Allreduce(ePot(1:5), pe(1:5),5, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)
          pe(6)=ePot(6)

          !** Kinetic Energy
          call mtk%compute_kinetic_energy
          call MPI_Allreduce(eKin, ke, 1, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)

          if(myrank==0)then
            write(sim_unit,'(i10,8f12.4)')iterno,pe*TO_KCAL, ke*TO_KCAL, (sum(pe)+ke)*TO_KCAL
            write(output_unit,'(i10,8f12.4)')iterno,pe*TO_KCAL, ke*TO_KCAL, (sum(pe)+ke)*TO_KCAL
          end if
        end if
      end do
      if(PrintLog)close(sim_unit)

      deallocate(rx_old, ry_old, rz_old)
    end associate
  end subroutine nve_run

end submodule integrate

