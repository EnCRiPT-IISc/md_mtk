submodule(mtk_class) integrate
  use mpi
  use mpi_domain, only: CART_COMM, myrank
  implicit none

contains
  !=================================================================================================
  subroutine nve_run(mtk,n_steps)
    class(mtk_object), intent(inout) :: mtk
    integer, intent(in), optional :: n_steps

    real(pr), dimension(:), allocatable :: rx_old, ry_old, rz_old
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


    associate(config=>mtk%config, ax=>mtk%ax, ay=>mtk%ay, az=>mtk%az, ePot=>mtk%ePot, eKin=>mtk%eKin, &
      box=>mtk%box, rcutsq=>mtk%rcutsq, dt=>mtk%TimeStep, nlist=>mtk%nlist)

    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, vx=>config%vx, vy=>config%vy, vz=>config%vz, &
      nlocal=>config%nlocal)
      
    dth=dt/2._pr
    dtsqh=dt**2/2._pr
    allocate(rx_old(nlocal), ry_old(nlocal), rz_old(nlocal))

    open(newunit=sim_unit,file='sim.log',action='write',position='append')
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
        nlist%dx(1:nlocal)=nlist%dx(1:nlocal)+(rx(1:nlocal)-rx_old)
        nlist%dy(1:nlocal)=nlist%dy(1:nlocal)+(ry(1:nlocal)-ry_old)
        nlist%dz(1:nlocal)=nlist%dz(1:nlocal)+(rz(1:nlocal)-rz_old)
        call nlist%update(config,box)

        !** Compute forces
        if(mod(iter_r,respa(1))==0)call Forces_bond(config,box,ax(1:nlocal,1),ay(1:nlocal,1),az(1:nlocal,1),ePot(1))
        if(mod(iter_r,respa(2))==0)call Forces_angle(config,box,ax(1:nlocal,2),ay(1:nlocal,2),az(1:nlocal,2),ePot(2))
        if(mod(iter_r,respa(3))==0)call Forces_dihedral(config,box,ax(1:nlocal,3),ay(1:nlocal,3),az(1:nlocal,3),ePot(3))
        if(mod(iter_r,respa(4))==0)call Forces_improper(config,box,ax(1:nlocal,4),ay(1:nlocal,4),az(1:nlocal,4),ePot(4))
        if(mod(iter_r,respa(5))==0)then
          call Forces_pair(config,box,rcutsq,nlist,ax(1:nlocal,5),ay(1:nlocal,5),az(1:nlocal,5),ePot(5))
        end if
        if(mod(iter_r,respa(6))==0)call Forces_spme4(config,box,ax(1:nlocal,6),ay(1:nlocal,6),az(1:nlocal,6),ePot(6))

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

      end do

      !** Compute Kinetic Energy
      call config%compute_kinetic_energy(eKin)

      if(PrintLog .and. mod(iterno,PrintFrequency) == 0)then
        call MPI_Allreduce(MPI_IN_PLACE, ePot(1:5), 5, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)
        call MPI_Allreduce(MPI_IN_PLACE, eKin, 1, MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)
        if(myrank==0)then
          write(sim_unit,'(i10,8f12.4)')iterno,ePot*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr, eKin*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr, (sum(ePot)+eKin)*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr
          write(output_unit,'(i10,8f12.4)')iterno,ePot*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr, eKin*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr, (sum(ePot)+eKin)*UNIT_ENERGY*AVOGADRO_NUMBER/4184._pr
        end if
      end if
    end do
    close(sim_unit)

      deallocate(rx_old, ry_old, rz_old)
      end associate
      end associate
  end subroutine nve_run

end submodule integrate

