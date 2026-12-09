submodule(mtk_class) settle
  !*************************************************************************************
  !** Rigid three-site water molecules, constrained with SETTLE (see settle_kern.f90). **
  !**                                                                                   **
  !** A rigid molecule is owned as a whole by the rank whose sub-domain contains its    **
  !** first atom (the oxygen); see distribute_particles and migrate_particles. All      **
  !** three atoms are therefore local on one rank and carry the same periodic shift,    **
  !** so the constraint needs no communication and no minimum-image convention.         **
  !** A hydrogen can lie up to rigid_dmax outside its rank's sub-domain; the ghost      **
  !** shell and the SPME brick margin are widened by that amount.                       **
  !*************************************************************************************
  use mpi_f08, only: MPI_Abort
  use consts, only: MOLAR_GAS_CONSTANT
  use forcefield, only: Mass, RigidWater
  use settle_kernels, only: settle_param, settle_make, settle_pos, settle_vel, settle_place
  implicit none

  !** SETTLE parameters of each "Rigid water" template
  type(settle_param), dimension(:), allocatable :: stl
  !** largest atom displacement when the starting molecules were put on their templates
  real(dp) :: place_dev=0._dp

contains

  !=====================================================================================
  !** Called once, on the full starting configuration, before the domain decomposition:
  !** checks the rigid-molecule input, makes every molecule whole (same periodic image
  !** for its three atoms), puts it exactly on its template, and sets rigid_dmax.
  module subroutine rigid_init(mtk,rx_g,ry_g,rz_g)
    class(mtk_object), intent(in) :: mtk
    real(pr), dimension(:), intent(inout) :: rx_g, ry_g, rz_g

    integer :: m, t, g(3), length, status
    real(dp) :: mO, mH
    real(pr) :: dmax
    character(len=8) :: value

    if(nrigid == 0)return

    !** Test hook: MDMTK_RIGID_NO_CONSTRAINT=1 keeps whole-molecule ownership but applies
    !** no constraint and leaves the molecules as they are. With the bonds and angles of
    !** the molecules also present in the input, this must reproduce the flexible run.
    call get_environment_variable('MDMTK_RIGID_NO_CONSTRAINT',value,length,status)
    if(status == 0 .and. length > 0)rigid_constrain=(value(1:1) == '0')

    if(rigid_constrain)then
      if(.not. allocated(RigidWater))error stop 'config has "Rigid waters" but the forcefield file has no "Rigid water" template'
      if(any(rigid_tmpl < 1) .or. any(rigid_tmpl > size(RigidWater)))error stop '"Rigid waters": template index out of range'
      allocate(stl(size(RigidWater)))
    end if

    !** one set of SETTLE parameters per template, from the masses of its molecules
    if(rigid_constrain)then
      do m=1,nrigid
        g=rigid_atoms(:,m)
        t=rigid_tmpl(m)
        mO=real(Mass(mtk%AtomType(g(1))),dp)
        mH=real(Mass(mtk%AtomType(g(2))),dp)
        if(Mass(mtk%AtomType(g(3))) /= Mass(mtk%AtomType(g(2))) .or. mO <= mH)then
          write(*,'(a,i0,a)')' ERROR: rigid water ',m,': expected one heavy atom followed by two equal lighter atoms'
          error stop
        end if
        if(stl(t)%mO == 0._dp)then
          stl(t)=settle_make(mO,mH,real(RigidWater(t)%r_OH,dp),real(RigidWater(t)%theta_HOH,dp))
        else if(stl(t)%mO /= mO .or. stl(t)%mH /= mH)then
          write(*,'(a,i0,a)')' ERROR: rigid water ',m,': atom masses differ from other molecules of the same template'
          error stop
        end if
      end do
    end if

    call mtk%rigid_place(rx_g,ry_g,rz_g,place_dev,dmax)

    !** Largest distance of an atom from the oxygen that owns it. Constrained molecules
    !** keep it exactly; without constraints the bond can stretch, so allow for that.
    if(rigid_constrain)then
      rigid_dmax=dmax+1.e-3_pr
    else
      rigid_dmax=dmax+0.5_pr
    end if

  end subroutine rigid_init

  !=====================================================================================
  !** Makes every rigid molecule of a full configuration whole (same periodic image for
  !** its three atoms, oxygen inside the box) and, with constraints on, puts it exactly
  !** on its template, keeping centre of mass, plane and bisector. Other atoms are not
  !** touched. dev: largest displacement of an atom by the placement on the template;
  !** dmax: largest distance of an atom from its oxygen afterwards.
  !** Used on the starting configuration (rigid_init) and on positions given during a
  !** run (scatter_positions).
  module subroutine rigid_place(mtk,rx_g,ry_g,rz_g,dev,dmax)
    class(mtk_object), intent(in) :: mtk
    real(pr), dimension(:), intent(inout) :: rx_g, ry_g, rz_g
    real(dp), intent(out) :: dev
    real(pr), intent(out) :: dmax

    integer :: m, g(3)
    real(dp) :: a(3), b(3), c(3), d(3), dev1, shift(3)

    dev=0._dp
    dmax=0._pr
    do m=1,nrigid
      g=rigid_atoms(:,m)
      !** hydrogens on the periodic image nearest to the oxygen
      a=real((/rx_g(g(1)),ry_g(g(1)),rz_g(g(1))/),dp)
      d=real((/rx_g(g(2))-rx_g(g(1)),ry_g(g(2))-ry_g(g(1)),rz_g(g(2))-rz_g(g(1))/),dp)
      b=a+d-mtk%box*anint(d*mtk%boxinv)
      d=real((/rx_g(g(3))-rx_g(g(1)),ry_g(g(3))-ry_g(g(1)),rz_g(g(3))-rz_g(g(1))/),dp)
      c=a+d-mtk%box*anint(d*mtk%boxinv)

      if(rigid_constrain)then
        call settle_place(stl(rigid_tmpl(m)),a,b,c,dev1)
        dev=max(dev,dev1)
      end if

      !** oxygen back into the box, hydrogens with the same shift
      shift=mtk%box*anint(a*mtk%boxinv)
      a=a-shift;  b=b-shift;  c=c-shift
      rx_g(g(1))=real(a(1),pr);  ry_g(g(1))=real(a(2),pr);  rz_g(g(1))=real(a(3),pr)
      rx_g(g(2))=real(b(1),pr);  ry_g(g(2))=real(b(2),pr);  rz_g(g(2))=real(b(3),pr)
      rx_g(g(3))=real(c(1),pr);  ry_g(g(3))=real(c(2),pr);  rz_g(g(3))=real(c(3),pr)
      dmax=max(dmax,real(sqrt(max(sum((b-a)**2),sum((c-a)**2))),pr))
    end do
  end subroutine rigid_place

  !=====================================================================================
  !** Prints what rigid_init found (it runs before the MPI rank is known).
  module subroutine rigid_report(mtk)
    class(mtk_object), intent(in) :: mtk

    integer :: ierr

    if(nrigid == 0)return
    if(myrank == 0)then
      write(*,'(a,i0)')' Rigid water molecules: ',nrigid
      if(rigid_constrain)then
        write(*,'(a,f8.4)')' Largest atom shift when placing them on the template (A):',place_dev
      else
        write(*,'(a)')' MDMTK_RIGID_NO_CONSTRAINT: whole-molecule ownership only, no constraints'
      end if
      write(*,'(a,f8.4)')' Ghost shell widened by (A):',rigid_dmax
    end if
    !** A flexible-water configuration is typically 0.2 A away from a rigid template;
    !** much more than that means the record does not name one water molecule.
    if(place_dev > 0.5_dp)then
      if(myrank == 0)write(*,'(a)')' ERROR: a molecule in "Rigid waters" is more than 0.5 A away from its template'
      call mpi_abort(CART_COMM, 1, ierr)
    end if
  end subroutine rigid_report

  !=====================================================================================
  !** Local indices of the rigid molecules owned by this rank. Called after every
  !** build_atom_index_map (local indices change at each migration).
  module subroutine build_rigid_local(mtk)
    class(mtk_object), intent(in) :: mtk

    integer :: i, m, gid, loc(3), ierr

    if(nrigid == 0)return
    if(.not. allocated(rigid_loc))allocate(rigid_loc(4,nrigid))
    nrigid_loc=0
    do i=1,mtk%nlocal
      gid=mtk%AtomId(i)
      m=rigid_of(gid)
      if(m == 0)cycle
      if(rigid_atoms(1,m) /= gid)cycle
      loc=mtk%local_index(rigid_atoms(:,m))
      if(any(loc == 0))then
        write(*,'(a,i0,a,i0)')' ERROR: rigid water ',m,' is not whole on rank ',myrank
        call mpi_abort(CART_COMM, 1, ierr)
      end if
      nrigid_loc=nrigid_loc+1
      rigid_loc(1:3,nrigid_loc)=loc
      rigid_loc(4,nrigid_loc)=rigid_tmpl(m)
    end do
  end subroutine build_rigid_local

  !=====================================================================================
  !** Position stage, called after the drift. rx_old.. are the (constrained) positions
  !** before the drift, dt_in the time step of the drift. Positions are replaced by the
  !** constrained ones and the velocities receive the matching correction.
  !**
  !** The single-precision position arrays hold each molecule with a bond-length error of
  !** about 1e-6 A. If that error were corrected here, the correction divided by dt_in
  !** would be a random velocity kick at every step, which heats the system when dt_in
  !** is small (RESPA inner steps). Therefore the old molecule is first put exactly on
  !** its template, the drift is redone from there in double precision, and only the
  !** constraint displacement of that exact drift goes into the velocities. Rounding of
  !** the stored positions then never reaches the velocities.
  module subroutine settle_positions(mtk,rx_old,ry_old,rz_old,dt_in)
    class(mtk_object), intent(inout) :: mtk
    real(pr), dimension(:), intent(in) :: rx_old, ry_old, rz_old
    real(pr), intent(in) :: dt_in

    integer :: n, i0, i1, i2
    real(pr) :: ox, oy, oz
    real(dp) :: a0(3), b0(3), c0(3), a(3), b(3), c(3), au(3), bu(3), cu(3), dt, dti, dev

    if(nrigid_loc == 0 .or. .not. rigid_constrain)return
    dt=real(dt_in,dp)
    dti=1._dp/dt

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, vx=>mtk%vx, vy=>mtk%vy, vz=>mtk%vz)
      do n=1,nrigid_loc
        i0=rigid_loc(1,n);  i1=rigid_loc(2,n);  i2=rigid_loc(3,n)
        !** work relative to the old oxygen position
        ox=rx_old(i0);  oy=ry_old(i0);  oz=rz_old(i0)
        a0=0._dp
        b0=real((/rx_old(i1)-ox, ry_old(i1)-oy, rz_old(i1)-oz/),dp)
        c0=real((/rx_old(i2)-ox, ry_old(i2)-oy, rz_old(i2)-oz/),dp)
        !** exact old molecule, then the unconstrained drift from it
        call settle_place(stl(rigid_loc(4,n)),a0,b0,c0,dev)
        au=a0+dt*real((/vx(i0),vy(i0),vz(i0)/),dp)
        bu=b0+dt*real((/vx(i1),vy(i1),vz(i1)/),dp)
        cu=c0+dt*real((/vx(i2),vy(i2),vz(i2)/),dp)
        a=au;  b=bu;  c=cu
        call settle_pos(stl(rigid_loc(4,n)),b0-a0,c0-a0,a,b,c)
        rx(i0)=ox+real(a(1),pr);  ry(i0)=oy+real(a(2),pr);  rz(i0)=oz+real(a(3),pr)
        rx(i1)=ox+real(b(1),pr);  ry(i1)=oy+real(b(2),pr);  rz(i1)=oz+real(b(3),pr)
        rx(i2)=ox+real(c(1),pr);  ry(i2)=oy+real(c(2),pr);  rz(i2)=oz+real(c(3),pr)
        vx(i0)=vx(i0)+real((a(1)-au(1))*dti,pr)
        vy(i0)=vy(i0)+real((a(2)-au(2))*dti,pr)
        vz(i0)=vz(i0)+real((a(3)-au(3))*dti,pr)
        vx(i1)=vx(i1)+real((b(1)-bu(1))*dti,pr)
        vy(i1)=vy(i1)+real((b(2)-bu(2))*dti,pr)
        vz(i1)=vz(i1)+real((b(3)-bu(3))*dti,pr)
        vx(i2)=vx(i2)+real((c(1)-cu(1))*dti,pr)
        vy(i2)=vy(i2)+real((c(2)-cu(2))*dti,pr)
        vz(i2)=vz(i2)+real((c(3)-cu(3))*dti,pr)
      end do
    end associate
  end subroutine settle_positions

  !=====================================================================================
  !** Velocity stage, called after the last half-kick of an iteration: removes the
  !** relative velocity along the three bonds of every local rigid molecule.
  module subroutine settle_velocities(mtk)
    class(mtk_object), intent(inout) :: mtk

    integer :: n, i0, i1, i2
    real(dp) :: a(3), b(3), c(3), va(3), vb(3), vc(3)

    if(nrigid_loc == 0 .or. .not. rigid_constrain)return

    associate(rx=>mtk%rx, ry=>mtk%ry, rz=>mtk%rz, vx=>mtk%vx, vy=>mtk%vy, vz=>mtk%vz)
      do n=1,nrigid_loc
        i0=rigid_loc(1,n);  i1=rigid_loc(2,n);  i2=rigid_loc(3,n)
        a=0._dp
        b=real((/rx(i1)-rx(i0), ry(i1)-ry(i0), rz(i1)-rz(i0)/),dp)
        c=real((/rx(i2)-rx(i0), ry(i2)-ry(i0), rz(i2)-rz(i0)/),dp)
        va=real((/vx(i0),vy(i0),vz(i0)/),dp)
        vb=real((/vx(i1),vy(i1),vz(i1)/),dp)
        vc=real((/vx(i2),vy(i2),vz(i2)/),dp)
        call settle_vel(stl(rigid_loc(4,n)),a,b,c,va,vb,vc)
        vx(i0)=real(va(1),pr);  vy(i0)=real(va(2),pr);  vz(i0)=real(va(3),pr)
        vx(i1)=real(vb(1),pr);  vy(i1)=real(vb(2),pr);  vz(i1)=real(vb(3),pr)
        vx(i2)=real(vc(1),pr);  vy(i2)=real(vc(2),pr);  vz(i2)=real(vc(3),pr)
      end do
    end associate
  end subroutine settle_velocities

  !=====================================================================================
  !** Called on rank 0. Removes, from a set of global velocities, the components along
  !** the bonds of every rigid molecule. The total linear momentum is unchanged, and the
  !** velocities are not rescaled: per-atom Maxwell-Boltzmann velocities become the
  !** Maxwell-Boltzmann velocities of rigid bodies. Does nothing when there are no rigid
  !** molecules.
  !** rx_g.. are the global positions at which the velocities will be used, with each
  !** molecule whole: as left by rigid_init at start-up, or from gather_positions during
  !** a run (the three atoms of a molecule are local on one rank and share one periodic
  !** image). For velocities drawn during a run, e.g. the momentum refresh of hybrid
  !** Monte Carlo:
  !**     call mtk%gather_positions(comm,rx,ry,rz)            (all ranks)
  !**     if(myrank==0)then
  !**       call mtk%generate_velocities(vx,vy,vz)
  !**       call mtk%constrain_velocities(rx,ry,rz,vx,vy,vz)
  !**     end if
  !**     call mtk%scatter_velocities(comm,vx,vy,vz)          (all ranks)
  module subroutine constrain_velocities(mtk,rx_g,ry_g,rz_g,vx_g,vy_g,vz_g)
    class(mtk_object), intent(in) :: mtk
    real(pr), dimension(:), intent(in) :: rx_g, ry_g, rz_g
    real(pr), dimension(:), intent(inout) :: vx_g, vy_g, vz_g

    integer :: m, g(3)
    real(dp) :: a(3), b(3), c(3), va(3), vb(3), vc(3)

    if(nrigid == 0 .or. .not. rigid_constrain)return

    do m=1,nrigid
      g=rigid_atoms(:,m)
      a=0._dp
      b=real((/rx_g(g(2))-rx_g(g(1)), ry_g(g(2))-ry_g(g(1)), rz_g(g(2))-rz_g(g(1))/),dp)
      c=real((/rx_g(g(3))-rx_g(g(1)), ry_g(g(3))-ry_g(g(1)), rz_g(g(3))-rz_g(g(1))/),dp)
      va=real((/vx_g(g(1)),vy_g(g(1)),vz_g(g(1))/),dp)
      vb=real((/vx_g(g(2)),vy_g(g(2)),vz_g(g(2))/),dp)
      vc=real((/vx_g(g(3)),vy_g(g(3)),vz_g(g(3))/),dp)
      call settle_vel(stl(rigid_tmpl(m)),a,b,c,va,vb,vc)
      vx_g(g(1))=real(va(1),pr);  vy_g(g(1))=real(va(2),pr);  vz_g(g(1))=real(va(3),pr)
      vx_g(g(2))=real(vb(1),pr);  vy_g(g(2))=real(vb(2),pr);  vz_g(g(2))=real(vb(3),pr)
      vx_g(g(3))=real(vc(1),pr);  vy_g(g(3))=real(vc(2),pr);  vz_g(g(3))=real(vc(3),pr)
    end do
  end subroutine constrain_velocities

  !=====================================================================================
  !** Called on rank 0 on the global starting velocities, after generate_velocities and
  !** zero_linear_momentum and before they are scattered to the ranks. The velocities
  !** are drawn per atom, without regard to the constraints: remove the components along
  !** the bonds of every rigid molecule, then rescale all velocities to the requested
  !** temperature using the constrained number of degrees of freedom (three fewer per
  !** rigid molecule). Neither step changes the total linear momentum.
  !** rx_g.. are the starting positions as left by rigid_init (molecules whole).
  module subroutine rigid_start_velocities(mtk,rx_g,ry_g,rz_g,vx_g,vy_g,vz_g)
    class(mtk_object), intent(in) :: mtk
    real(pr), dimension(:), intent(in) :: rx_g, ry_g, rz_g
    real(pr), dimension(:), intent(inout) :: vx_g, vy_g, vz_g

    integer :: i, ndof
    real(dp) :: ke, target_ke, scale

    if(nrigid == 0 .or. .not. rigid_constrain)return

    call mtk%constrain_velocities(rx_g,ry_g,rz_g,vx_g,vy_g,vz_g)

    ke=0._dp
    do i=1,mtk%NumberOfAtoms
      ke=ke+0.5_dp*real(Mass(mtk%AtomType(i)),dp)*(real(vx_g(i),dp)**2+real(vy_g(i),dp)**2+real(vz_g(i),dp)**2)
    end do
    ndof=3*mtk%NumberOfAtoms-3*nrigid-3
    !** same units as generate_velocities: mass * velocity**2
    target_ke=0.5_dp*real(ndof,dp)*1.0e-7_dp*MOLAR_GAS_CONSTANT*real(Temperature,dp)
    scale=sqrt(target_ke/ke)
    vx_g=vx_g*real(scale,pr)
    vy_g=vy_g*real(scale,pr)
    vz_g=vz_g*real(scale,pr)
  end subroutine rigid_start_velocities

end submodule settle
