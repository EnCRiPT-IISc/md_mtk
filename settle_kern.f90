module settle_kernels
  !*************************************************************************************
  !** SETTLE for a rigid three-site water molecule (Miyamoto and Kollman, J. Comput.   **
  !** Chem. 13, 952 (1992)), with the velocity stage needed by velocity Verlet.        **
  !**   settle_pos : analytic solution of the SHAKE equations (positions)              **
  !**   settle_vel : analytic solution of the RATTLE velocity equations                **
  !** Together they are the exact RATTLE step for the molecule, so the integrator      **
  !** stays time-reversible. All arithmetic is in double precision; the caller passes  **
  !** coordinates relative to a nearby origin.                                         **
  !** Atom order everywhere: O, H1, H2.                                                **
  !*************************************************************************************
  use consts, only: dp, PI
  implicit none
  private
  public :: settle_param, settle_make, settle_pos, settle_vel, settle_place

  type :: settle_param
    real(dp) :: mO=0._dp, mH=0._dp   !** masses
    real(dp) :: dOH=0._dp, dHH=0._dp !** constrained O-H and H-H distances
    real(dp) :: ra=0._dp             !** centre of mass to O, along the bisector
    real(dp) :: rb=0._dp             !** centre of mass to the H-H midpoint
    real(dp) :: rc=0._dp             !** half the H-H distance
  end type settle_param

contains

  !=====================================================================================
  pure function settle_make(mO,mH,dOH,theta_deg) result(p)
    real(dp), intent(in) :: mO, mH, dOH, theta_deg
    type(settle_param) :: p
    real(dp) :: h, t1

    p%mO=mO
    p%mH=mH
    p%dOH=dOH
    p%rc=dOH*sin(0.5_dp*theta_deg*PI/180._dp)
    p%dHH=2._dp*p%rc
    h=sqrt(dOH**2-p%rc**2)      !** O to the H-H midpoint
    t1=0.5_dp*mO/mH
    p%ra=h/(1._dp+t1)
    p%rb=t1*p%ra
  end function settle_make

  !=====================================================================================
  !** Position stage. b0, c0: H1-O and H2-O vectors of the constrained molecule before
  !** the drift. a, b, c: positions of O, H1, H2 after the unconstrained drift; on exit
  !** the constrained positions. The centre of mass is unchanged.
  pure subroutine settle_pos(p,b0,c0,a,b,c)
    type(settle_param), intent(in) :: p
    real(dp), intent(in)    :: b0(3), c0(3)
    real(dp), intent(inout) :: a(3), b(3), c(3)

    real(dp) :: d0(3), a1(3), b1(3), c1(3), n0(3), n1(3), n2(3)
    real(dp) :: b0x, b0y, c0x, c0y, a1z, b1x, b1y, b1z, c1x, c1y, c1z
    real(dp) :: sinphi, cosphi, sinpsi, cospsi, rbphi, tmp1, tmp2
    real(dp) :: a2y, a2z, b2x, b2y, b2z, c2y, c2z
    real(dp) :: alpha, beta, gama, a2b2, sintheta, costheta
    real(dp) :: a3(3), b3(3), c3(3)

    !** centre of mass of the drifted molecule, and positions relative to it
    d0=(p%mO*a+p%mH*(b+c))/(p%mO+2._dp*p%mH)
    a1=a-d0
    b1=b-d0
    c1=c-d0

    !** orthonormal frame: n0 normal to the old molecular plane
    n0=cross(b0,c0)
    n1=cross(a1,n0)
    n2=cross(n0,n1)
    n0=n0/sqrt(sum(n0**2))
    n1=n1/sqrt(sum(n1**2))
    n2=n2/sqrt(sum(n2**2))

    b0x=dot_product(n1,b0);  b0y=dot_product(n2,b0)
    c0x=dot_product(n1,c0);  c0y=dot_product(n2,c0)
    a1z=dot_product(n0,a1)
    b1x=dot_product(n1,b1);  b1y=dot_product(n2,b1);  b1z=dot_product(n0,b1)
    c1x=dot_product(n1,c1);  c1y=dot_product(n2,c1);  c1z=dot_product(n0,c1)

    !** tilt the canonical triangle so that its atoms have the drifted heights
    sinphi=a1z/p%ra
    cosphi=sqrt(1._dp-sinphi**2)
    sinpsi=(b1z-c1z)/(2._dp*p%rc*cosphi)
    cospsi=sqrt(1._dp-sinpsi**2)

    rbphi=-p%rb*cosphi
    tmp1=p%rc*sinpsi*sinphi
    tmp2=p%rc*sinpsi*cosphi
    a2y=p%ra*cosphi
    a2z=p%ra*sinphi
    b2x=-p%rc*cospsi
    b2y=rbphi-tmp1
    b2z=-p%rb*sinphi+tmp2
    c2y=rbphi+tmp1
    c2z=-p%rb*sinphi-tmp2

    !** rotate about n0 so that the constraint forces act along the old bonds
    alpha=b2x*(b0x-c0x)+b0y*b2y+c0y*c2y
    beta =b2x*(c0y-b0y)+b0x*b2y+c0x*c2y
    gama =b0x*b1y-b1x*b0y+c0x*c1y-c1x*c0y
    a2b2=alpha**2+beta**2
    sintheta=(alpha*gama-beta*sqrt(a2b2-gama**2))/a2b2
    costheta=sqrt(1._dp-sintheta**2)

    a3=(/-a2y*sintheta, a2y*costheta, a2z/)
    b3=(/b2x*costheta-b2y*sintheta, b2x*sintheta+b2y*costheta, b2z/)
    c3=(/-b2x*costheta-c2y*sintheta, -b2x*sintheta+c2y*costheta, c2z/)

    !** back to the laboratory frame
    a=a3(1)*n1+a3(2)*n2+a3(3)*n0+d0
    b=b3(1)*n1+b3(2)*n2+b3(3)*n0+d0
    c=c3(1)*n1+c3(2)*n2+c3(3)*n0+d0
  end subroutine settle_pos

  !=====================================================================================
  !** Velocity stage. a, b, c: constrained positions of O, H1, H2. va, vb, vc: their
  !** velocities; on exit the relative velocity along each of the three bonds is zero.
  !** Linear and angular momentum are unchanged.
  pure subroutine settle_vel(p,a,b,c,va,vb,vc)
    type(settle_param), intent(in) :: p
    real(dp), intent(in)    :: a(3), b(3), c(3)
    real(dp), intent(inout) :: va(3), vb(3), vc(3)

    real(dp) :: e1(3), e2(3), e3(3), imO, imH
    real(dp) :: m(3,3), r(3), l(3), det

    imO=1._dp/p%mO
    imH=1._dp/p%mH
    e1=a-b     !** O  - H1
    e2=b-c     !** H1 - H2
    e3=c-a     !** H2 - O

    !** multipliers l(k) of bond k: dva=(l1*e1-l3*e3)/mO, dvb=(l2*e2-l1*e1)/mH,
    !** dvc=(l3*e3-l2*e2)/mH; condition: relative velocity along each bond vanishes
    m(1,1)=(imO+imH)*dot_product(e1,e1)
    m(1,2)=-imH*dot_product(e1,e2)
    m(1,3)=-imO*dot_product(e1,e3)
    m(2,1)=m(1,2)
    m(2,2)=2._dp*imH*dot_product(e2,e2)
    m(2,3)=-imH*dot_product(e2,e3)
    m(3,1)=m(1,3)
    m(3,2)=m(2,3)
    m(3,3)=(imH+imO)*dot_product(e3,e3)
    r(1)=-dot_product(va-vb,e1)
    r(2)=-dot_product(vb-vc,e2)
    r(3)=-dot_product(vc-va,e3)

    det=m(1,1)*(m(2,2)*m(3,3)-m(2,3)*m(3,2)) &
       -m(1,2)*(m(2,1)*m(3,3)-m(2,3)*m(3,1)) &
       +m(1,3)*(m(2,1)*m(3,2)-m(2,2)*m(3,1))
    l(1)=(r(1)*(m(2,2)*m(3,3)-m(2,3)*m(3,2)) &
         -m(1,2)*(r(2)*m(3,3)-m(2,3)*r(3)) &
         +m(1,3)*(r(2)*m(3,2)-m(2,2)*r(3)))/det
    l(2)=(m(1,1)*(r(2)*m(3,3)-m(2,3)*r(3)) &
         -r(1)*(m(2,1)*m(3,3)-m(2,3)*m(3,1)) &
         +m(1,3)*(m(2,1)*r(3)-r(2)*m(3,1)))/det
    l(3)=(m(1,1)*(m(2,2)*r(3)-r(2)*m(3,2)) &
         -m(1,2)*(m(2,1)*r(3)-r(2)*m(3,1)) &
         +r(1)*(m(2,1)*m(3,2)-m(2,2)*m(3,1)))/det

    va=va+(l(1)*e1-l(3)*e3)*imO
    vb=vb+(l(2)*e2-l(1)*e1)*imH
    vc=vc+(l(3)*e3-l(2)*e2)*imH
  end subroutine settle_vel

  !=====================================================================================
  !** Put a (possibly distorted) molecule exactly on the template, keeping its centre
  !** of mass, its plane and the direction of its bisector. a, b, c: positions of
  !** O, H1, H2, replaced on exit. dev: largest displacement of an atom.
  pure subroutine settle_place(p,a,b,c,dev)
    type(settle_param), intent(in) :: p
    real(dp), intent(inout) :: a(3), b(3), c(3)
    real(dp), intent(out)   :: dev

    real(dp) :: d0(3), u(3), w(3), mid(3), an(3), bn(3), cn(3)

    d0=(p%mO*a+p%mH*(b+c))/(p%mO+2._dp*p%mH)
    u=0.5_dp*(b+c)-a                  !** bisector, from O to the H-H midpoint
    u=u/sqrt(sum(u**2))
    w=(c-b)-dot_product(c-b,u)*u      !** in-plane direction from H1 to H2
    w=w/sqrt(sum(w**2))
    an=d0-p%ra*u
    mid=d0+p%rb*u
    bn=mid-p%rc*w
    cn=mid+p%rc*w
    dev=sqrt(max(sum((an-a)**2),sum((bn-b)**2),sum((cn-c)**2)))
    a=an
    b=bn
    c=cn
  end subroutine settle_place

  !=====================================================================================
  pure function cross(x,y) result(z)
    real(dp), intent(in) :: x(3), y(3)
    real(dp) :: z(3)
    z(1)=x(2)*y(3)-x(3)*y(2)
    z(2)=x(3)*y(1)-x(1)*y(3)
    z(3)=x(1)*y(2)-x(2)*y(1)
  end function cross

end module settle_kernels
