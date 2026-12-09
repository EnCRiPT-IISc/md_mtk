program test_settle
  !** Standalone checks of the SETTLE kernels (build with: make test_settle).
  !**  1. positions: constraints met, centre of mass kept, agreement with iterative SHAKE
  !**  2. velocities: no relative velocity along bonds, momenta kept
  !**  3. velocity Verlet + SETTLE in an external field: energy conserved, and the
  !**     trajectory retraces itself after the velocities are reversed
  use consts, only: dp
  use settle_kernels, only: settle_param, settle_make, settle_pos, settle_vel, settle_place
  implicit none

  type(settle_param) :: p
  real(dp) :: a(3), b(3), c(3), a0(3), b0(3), c0(3), va(3), vb(3), vc(3)
  real(dp) :: as(3), bs(3), cs(3), dev
  real(dp) :: err_len, err_com, err_shake, err_vel, err_mom, err_ang
  real(dp) :: com0(3), com1(3), p0(3), p1(3), l0(3), l1(3), x(9), step
  integer :: trial, n, seed_size
  integer, allocatable :: seed(:)
  logical :: ok

  call random_seed(size=seed_size)
  allocate(seed(seed_size))
  seed=20261204
  call random_seed(put=seed)

  !** SPC/E geometry and masses
  p=settle_make(15.9994_dp,1.008_dp,1.0_dp,109.47_dp)
  write(*,'(a,2f12.8)')' template O-H, H-H distance: ',p%dOH,p%dHH
  ok=.true.

  !---------------------------------------------------------------------------------
  err_len=0._dp; err_com=0._dp; err_shake=0._dp
  err_vel=0._dp; err_mom=0._dp; err_ang=0._dp
  do trial=1,100000
    call random_molecule(a0,b0,c0)
    !** unconstrained drift: up to 0.02 A per coordinate for the first half of the
    !** trials (a typical MD step), up to 0.1 A for the rest
    step=merge(0.02_dp,0.1_dp,trial <= 50000)
    call random_number(x)
    x=step*(2._dp*x-1._dp)
    a=a0+x(1:3); b=b0+x(4:6); c=c0+x(7:9)
    com0=com(a,b,c)
    as=a; bs=b; cs=c
    call settle_pos(p,b0-a0,c0-a0,a,b,c)
    err_len=max(err_len,abs(dist(a,b)-p%dOH),abs(dist(a,c)-p%dOH),abs(dist(b,c)-p%dHH))
    err_com=max(err_com,maxval(abs(com(a,b,c)-com0)))
    call shake(a0,b0,c0,as,bs,cs)
    err_shake=max(err_shake,maxval(abs(as-a)),maxval(abs(bs-b)),maxval(abs(cs-c)))

    !** velocity stage on the constrained molecule
    call random_number(x)
    va=x(1:3)-0.5_dp; vb=x(4:6)-0.5_dp; vc=x(7:9)-0.5_dp
    p0=p%mO*va+p%mH*(vb+vc)
    l0=p%mO*cross(a,va)+p%mH*(cross(b,vb)+cross(c,vc))
    call settle_vel(p,a,b,c,va,vb,vc)
    p1=p%mO*va+p%mH*(vb+vc)
    l1=p%mO*cross(a,va)+p%mH*(cross(b,vb)+cross(c,vc))
    err_vel=max(err_vel,abs(dot_product(va-vb,a-b)),abs(dot_product(vb-vc,b-c)),abs(dot_product(vc-va,c-a)))
    err_mom=max(err_mom,maxval(abs(p1-p0)))
    err_ang=max(err_ang,maxval(abs(l1-l0)))
  end do
  write(*,'(a)')' 100000 random molecules and drifts:'
  call report('  bond-length error after settle_pos',err_len,1.e-12_dp)
  call report('  centre-of-mass shift',err_com,1.e-12_dp)
  call report('  difference from iterative SHAKE',err_shake,1.e-10_dp)
  call report('  relative velocity along bonds after settle_vel',err_vel,1.e-12_dp)
  call report('  linear momentum change',err_mom,1.e-12_dp)
  call report('  angular momentum change',err_ang,1.e-11_dp)

  !---------------------------------------------------------------------------------
  call reversal_test()

  if(ok)then
    write(*,'(a)')' ALL SETTLE TESTS PASSED'
  else
    write(*,'(a)')' SETTLE TESTS FAILED'
    error stop 1
  end if

contains

  subroutine report(label,value,tol)
    character(len=*), intent(in) :: label
    real(dp), intent(in) :: value, tol
    write(*,'(a50,es11.3,a,es9.1,2a)')label,value,'  (limit',tol,')  ',merge('ok  ','FAIL',value <= tol)
    if(.not. (value <= tol))ok=.false.
  end subroutine report

  function dist(x,y)
    real(dp), intent(in) :: x(3), y(3)
    real(dp) :: dist
    dist=sqrt(sum((x-y)**2))
  end function dist

  function com(x,y,z)
    real(dp), intent(in) :: x(3), y(3), z(3)
    real(dp) :: com(3)
    com=(p%mO*x+p%mH*(y+z))/(p%mO+2._dp*p%mH)
  end function com

  function cross(x,y) result(z)
    real(dp), intent(in) :: x(3), y(3)
    real(dp) :: z(3)
    z(1)=x(2)*y(3)-x(3)*y(2)
    z(2)=x(3)*y(1)-x(1)*y(3)
    z(3)=x(1)*y(2)-x(2)*y(1)
  end function cross

  !** a template molecule at a random place and orientation
  subroutine random_molecule(x,y,z)
    real(dp), intent(out) :: x(3), y(3), z(3)
    real(dp) :: r(9), d
    call random_number(r)
    x=10._dp*r(1:3)
    y=x+(r(4:6)-0.5_dp)
    z=x+(r(7:9)-0.5_dp)
    call settle_place(p,x,y,z,d)
  end subroutine random_molecule

  !** iterative SHAKE: constraint forces along the old bonds, converged to rounding
  subroutine shake(x0,y0,z0,x,y,z)
    real(dp), intent(in)    :: x0(3), y0(3), z0(3)
    real(dp), intent(inout) :: x(3), y(3), z(3)
    real(dp) :: r(3,3), s(3,3), m(3), d2(3), diff, g, worst
    integer :: it, k, i, j
    integer, parameter :: bi(3)=(/1,1,2/), bj(3)=(/2,3,3/)

    r(:,1)=x; r(:,2)=y; r(:,3)=z
    s(:,1)=x0; s(:,2)=y0; s(:,3)=z0
    m=(/p%mO,p%mH,p%mH/)
    d2=(/p%dOH**2,p%dOH**2,p%dHH**2/)
    do it=1,100000
      worst=0._dp
      do k=1,3
        i=bi(k); j=bj(k)
        diff=d2(k)-sum((r(:,i)-r(:,j))**2)
        worst=max(worst,abs(diff))
        g=diff/(2._dp*(1._dp/m(i)+1._dp/m(j))*dot_product(s(:,i)-s(:,j),r(:,i)-r(:,j)))
        r(:,i)=r(:,i)+g*(s(:,i)-s(:,j))/m(i)
        r(:,j)=r(:,j)-g*(s(:,i)-s(:,j))/m(j)
      end do
      if(worst < 1.e-14_dp)exit
    end do
    x=r(:,1); y=r(:,2); z=r(:,3)
  end subroutine shake

  !** forces of an external field that pulls each atom towards its own centre
  subroutine field(x,y,z,fx,fy,fz,u)
    real(dp), intent(in)  :: x(3), y(3), z(3)
    real(dp), intent(out) :: fx(3), fy(3), fz(3), u
    real(dp), parameter :: k1=30._dp, k2=55._dp, k3=80._dp
    real(dp), parameter :: c1(3)=(/5.0_dp,5.2_dp,4.9_dp/), c2(3)=(/5.6_dp,4.7_dp,5.3_dp/), c3(3)=(/4.5_dp,5.5_dp,5.8_dp/)
    fx=-k1*(x-c1)
    fy=-k2*(y-c2)
    fz=-k3*(z-c3)
    u=0.5_dp*(k1*sum((x-c1)**2)+k2*sum((y-c2)**2)+k3*sum((z-c3)**2))
  end subroutine field

  subroutine vv_steps(nsteps,dt,x,y,z,vx,vy,vz,e_min,e_max)
    integer, intent(in) :: nsteps
    real(dp), intent(in) :: dt
    real(dp), intent(inout) :: x(3), y(3), z(3), vx(3), vy(3), vz(3)
    real(dp), intent(out) :: e_min, e_max
    real(dp) :: fx(3), fy(3), fz(3), u, e, xo(3), yo(3), zo(3), xu(3), yu(3), zu(3)
    integer :: i

    call field(x,y,z,fx,fy,fz,u)
    e_min=huge(1._dp); e_max=-huge(1._dp)
    do i=1,nsteps
      vx=vx+0.5_dp*dt*fx/p%mO
      vy=vy+0.5_dp*dt*fy/p%mH
      vz=vz+0.5_dp*dt*fz/p%mH
      xo=x; yo=y; zo=z
      x=x+dt*vx; y=y+dt*vy; z=z+dt*vz
      xu=x; yu=y; zu=z
      call settle_pos(p,yo-xo,zo-xo,x,y,z)
      vx=vx+(x-xu)/dt; vy=vy+(y-yu)/dt; vz=vz+(z-zu)/dt
      call field(x,y,z,fx,fy,fz,u)
      vx=vx+0.5_dp*dt*fx/p%mO
      vy=vy+0.5_dp*dt*fy/p%mH
      vz=vz+0.5_dp*dt*fz/p%mH
      call settle_vel(p,x,y,z,vx,vy,vz)
      e=u+0.5_dp*(p%mO*sum(vx**2)+p%mH*(sum(vy**2)+sum(vz**2)))
      e_min=min(e_min,e); e_max=max(e_max,e)
    end do
  end subroutine vv_steps

  subroutine reversal_test()
    real(dp) :: x(3), y(3), z(3), vx(3), vy(3), vz(3), x0(3), y0(3), z0(3), vx0(3), vy0(3), vz0(3)
    real(dp) :: e_min, e_max, r(9), err_r, err_v
    real(dp), parameter :: dt=0.002_dp
    !** The motion is chaotic, so rounding errors grow exponentially: the return is
    !** checked over a run short enough for them to stay small.
    integer, parameter :: nsteps=500

    call random_molecule(x,y,z)
    call random_number(r)
    vx=r(1:3)-0.5_dp; vy=r(4:6)-0.5_dp; vz=r(7:9)-0.5_dp
    call settle_vel(p,x,y,z,vx,vy,vz)
    x0=x; y0=y; z0=z; vx0=vx; vy0=vy; vz0=vz

    call vv_steps(nsteps,dt,x,y,z,vx,vy,vz,e_min,e_max)
    write(*,'(a,i0,a)')' velocity Verlet + SETTLE in an external field, ',nsteps,' steps:'
    write(*,'(a,2f14.8)')'   total energy, lowest and highest: ',e_min,e_max
    call report('  relative energy fluctuation',(e_max-e_min)/abs(e_max),1.e-3_dp)
    call report('  bond-length error at the end', &
      max(abs(dist(x,y)-p%dOH),abs(dist(x,z)-p%dOH),abs(dist(y,z)-p%dHH)),1.e-12_dp)

    vx=-vx; vy=-vy; vz=-vz
    call vv_steps(nsteps,dt,x,y,z,vx,vy,vz,e_min,e_max)
    err_r=max(maxval(abs(x-x0)),maxval(abs(y-y0)),maxval(abs(z-z0)))
    err_v=max(maxval(abs(vx+vx0)),maxval(abs(vy+vy0)),maxval(abs(vz+vz0)))
    call report('  position error after reversing and returning',err_r,1.e-8_dp)
    call report('  velocity error after reversing and returning',err_v,1.e-8_dp)
  end subroutine reversal_test

end program test_settle
