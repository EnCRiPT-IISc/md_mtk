module forces
  use, intrinsic :: iso_fortran_env, only: error_unit
  use, intrinsic :: iso_c_binding, only: c_ptr, c_double_complex, c_size_t, c_f_pointer, &
    c_float, c_double, c_int
  use consts, only: pr, dp, MOLAR_GAS_CONSTANT, K_COULOMB, TWOPI, PI
  use utils, only: CROSS_PRODUCT, ErrorFunctionComplement
  use forcefield, only: MassInv, Charge, PairPotential, Bond, Angle, Dihedral, Improper
  use config_class, only: config_object
  use neigh_list, only: NeighborListInfo, special_bond
  use fftw3_mod, only: fftw_plan_dft_3d, FFTW_FORWARD, FFTW_BACKWARD, FFTW_ESTIMATE, fftw_alloc_complex, &
    fftw_execute_dft
  use mpi
  use mpi_domain, only: CART_COMM, myrank
  implicit none
  public
  save

  !** Ewald params
  real(pr) :: alpha, alpha_by_sqrt_pi, two_alpha_by_sqrt_pi
  integer :: Kf
  !** FF tables precomputed for C pair kernel (filled by initialize_spme4)
  integer :: n_ff_types = 0
  real(pr), allocatable :: eps_table(:,:), sigmasq_table(:,:), q1q2_table(:,:)
  real(pr), allocatable :: massinv_arr(:)
  real(pr), dimension(:,:,:), allocatable :: PSI
  type(c_ptr) :: Plan_f,Plan_b, pQ, pQinv
  complex(c_double_complex), dimension(:,:,:), pointer :: Q, Qinv 

  interface
    subroutine forces_pair_sse(rx,ry,rz,box,rcutsq, &
        list,total,max_buf,ax,ay,az,ePot, &
        AtomType_a,AtomId_a,N, &
        eps_t,sigmasq_t,q1q2_t,massinv_a,ntype, &
        alpha_v,alpha_by_sqrt_pi_v) bind(c, name='forces_pair_sse_')
      use, intrinsic :: iso_c_binding, only: c_float, c_double, c_int
      real(c_float),  intent(in)  :: rx(*), ry(*), rz(*), box, rcutsq
      integer(c_int), intent(in)  :: list(*), total(*), max_buf
      real(c_double), intent(out) :: ax(*), ay(*), az(*), ePot
      integer(c_int), intent(in)  :: AtomType_a(*), AtomId_a(*), N
      real(c_float),  intent(in)  :: eps_t(*), sigmasq_t(*), q1q2_t(*)
      real(c_float),  intent(in)  :: massinv_a(*)
      integer(c_int), intent(in)  :: ntype
      real(c_float),  intent(in)  :: alpha_v, alpha_by_sqrt_pi_v
    end subroutine
  end interface

  integer, dimension(:,:), allocatable :: SpecialBondList

contains
  !=============================================================================================
  subroutine Forces_pair(config,box,rcutsq,nlist,ax,ay,az,ePot)
    type(config_object), intent(in) :: config
    real(pr), intent(in) :: box, rcutsq
    type(NeighborListInfo), intent(in) :: nlist
    real(dp), dimension(:), contiguous, intent(out) :: ax, ay, az
    real(dp), intent(out) :: ePot
    integer :: mb
    mb = size(nlist%list, 1)
    call forces_pair_sse(config%rx, config%ry, config%rz, box, rcutsq, &
        nlist%list, nlist%Total, mb, ax, ay, az, ePot, &
        config%AtomType, config%AtomId, config%nlocal, &
        eps_table, sigmasq_table, q1q2_table, massinv_arr, n_ff_types, &
        alpha, alpha_by_sqrt_pi)
  end subroutine Forces_pair

  !=============================================================================================================================
  subroutine Initialize_spme4(box,rcut,local_buf)
    implicit none
    real(pr), intent(in) :: box,rcut
    integer, intent(in) :: local_buf

    real(pr), parameter :: precision=-log(1.0e-5_pr)
    integer :: i, j, k, ix, iy, iz, m
    integer :: ti, tj
    real(pr) :: theta, z(3), mvec(3), m2

    !** Determine alpha and kmax
    alpha=sqrt(precision)/rcut
    alpha_by_sqrt_pi=alpha/sqrt(PI)
    two_alpha_by_sqrt_pi=2._pr*alpha/sqrt(PI)

    Kf=ceiling(box/1.2)  !** grid spacing around 1.2 Ang
    if(mod(Kf,2) == 1)Kf=Kf+1
    
    allocate(PSI(Kf,Kf,Kf))
    !** Compute Kfactor
    do i=1,Kf
      ix = mod(i-1+Kf/2, Kf) - Kf/2
      theta=TWOPI*real(i-1,pr)/real(Kf,pr)
      z(1) = 4._pr*(2._pr + cos(theta))**2 
      do j=1,Kf
        iy = mod(j-1+Kf/2, Kf) - Kf/2
        theta=TWOPI*real(j-1,pr)/real(Kf,pr)
        z(2) = 4._pr*(2._pr + cos(theta))**2 
        do k=1,Kf
          iz = mod(k-1+Kf/2, Kf) - Kf/2
          theta=TWOPI*real(k-1,pr)/real(Kf,pr)
          z(3) = 4._pr*(2._pr + cos(theta))**2 
          m = ix**2 + iy**2 + iz**2
          If( m /= 0) Then
            mvec=(/ real(ix,pr)/box, real(iy,pr)/box, real(iz,pr)/box/)
            m2 = mvec(1)**2+mvec(2)**2+mvec(3)**2
            PSI(i,j,k) = Exp(-m2*PI**2/alpha**2)/(m2)*(36.**3)/z(1)/z(2)/z(3)
          End If
        end do
      end do
    end do

    pQ=fftw_alloc_complex(int(Kf*Kf*Kf,c_size_t))
    pQinv=fftw_alloc_complex(int(Kf*Kf*Kf,c_size_t))
    call c_f_pointer(pQ,Q,[Kf,Kf,Kf])
    call c_f_pointer(pQinv,Qinv,[Kf,Kf,Kf])
    Plan_f=fftw_plan_dft_3d(Kf, Kf, Kf ,Q,Qinv,FFTW_FORWARD, FFTW_ESTIMATE)
    Plan_b=fftw_plan_dft_3d(Kf, Kf, Kf,Qinv,Qinv,FFTW_BACKWARD, FFTW_ESTIMATE)

    !** Precompute FF lookup tables for C pair kernel
    n_ff_types = size(PairPotential, 1)
    allocate(eps_table(n_ff_types,n_ff_types), &
             sigmasq_table(n_ff_types,n_ff_types), &
             q1q2_table(n_ff_types,n_ff_types), &
             massinv_arr(n_ff_types))
    do tj = 1, n_ff_types
      massinv_arr(tj) = MassInv(tj)
      do ti = 1, n_ff_types
        eps_table(ti,tj)     = PairPotential(ti,tj)%arg(2)
        sigmasq_table(ti,tj) = PairPotential(ti,tj)%arg(3)
        q1q2_table(ti,tj)    = PairPotential(ti,tj)%arg(4)
      end do
    end do
  end subroutine Initialize_spme4

  !=============================================================================================================================
  subroutine Forces_spme4(config,box,ax,ay,az,ePot)
    type(config_object), intent(in) :: config
    real(pr), intent(in) :: box
    real(dp), dimension(:), contiguous, intent(out) :: ax, ay, az
    real(dp), intent(out) :: ePot

    integer :: atm,atype,i,j,k,ix,iy,iz,ierr
    real(pr), dimension(3) :: u,z1,z2,z3,z4
    real(pr), dimension(3) :: z22,z23,z24,z25
    real(pr), dimension(3) :: z32,z33,z34,z35
    integer, dimension(3) :: iu
    real(pr), dimension(4,3) :: A, AAX
    real(pr), dimension(3) :: fvec
    real(pr) :: boxinv,Volume, u_intra
    logical :: local(2)

    integer :: NumberOfSpecialBonds
    integer :: atm1, atm2, gid1, gid2, type1, type2, count_local
    real(pr) :: r12(3), r12sq, r12_m
    real(pr) :: q1q2,erfc_kr,fij, atmvirial

    real(pr) :: fac, qfac, Qr
    real(dp) :: ePot_self

    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, AtomId=>config%AtomId, AtomType=>config%AtomType, &
      local_index=>config%local_index, ghost_index=>config%ghost_index, NumberOfAtoms=>config%NumberOfAtoms, &
      nlocal=>config%nlocal)
    boxinv=1._pr/box
    Volume=box**3
    ePot=0._dp
    fac=1._pr/TWOPI/Volume


    ax=0._dp
    ay=0._dp
    az=0._dp
    Q=cmplx(0._dp)

    do atm=1,nlocal
      atype=AtomType(AtomId(atm))
      u(1)=real(Kf,pr)*(rx(atm)*boxinv-real(floor(rx(atm)*boxinv),pr))
      u(2)=real(Kf,pr)*(ry(atm)*boxinv-real(floor(ry(atm)*boxinv),pr))
      u(3)=real(Kf,pr)*(rz(atm)*boxinv-real(floor(rz(atm)*boxinv),pr))
      iu=floor(u)

      z1=u-iu
      A(1,1:3)=z1**3/6._pr
      AAX(1,1:3)=-3._pr*z1**2/6._pr

      z2=u-iu+1._pr
      z22=z2*z2
      z23=z22*z2
      A(2,1:3)=(-3._pr*z23+12._pr*(z22-z2)+4._pr)/6._pr
      AAX(2,1:3)=(9._pr*z22-24._pr*z2+12._pr)/6._pr

      z3=u-iu+2._pr
      z32=z3*z3
      z33=z32*z3
      A(3,1:3)=(3._pr*z33-24._pr*z32+60._pr*z3-44._pr)/6._pr
      AAX(3,1:3)=(-9._pr*z32+48._pr*z3-60._pr)/6._pr

      z4=4._pr-(u-iu+3._pr)
      A(4,1:3)=z4**3/6._pr
      AAX(4,1:3)=3._pr*z4**2/6._pr

      do k=1,4
        iz=mod(Kf+iu(3)-k+1,Kf)+1
        do j=1,4
          iy=mod(Kf+iu(2)-j+1,Kf)+1
          do i=1,4
            ix=mod(Kf+iu(1)-i+1,Kf)+1
            Q(ix,iy,iz)=Q(ix,iy,iz)+Charge(atype)*cmplx(A(i,1)*A(j,2)*A(k,3))
          end do
        end do
      end do
    end do

    !** Assemble global charge grid: each rank contributes its local atoms' charges.
    call MPI_Allreduce(MPI_IN_PLACE, Q, Kf*Kf*Kf, &
                       MPI_DOUBLE_COMPLEX, MPI_SUM, CART_COMM, ierr)

    !** Calculate Ewald Fourier Energy
    call fftw_execute_dft(Plan_f,Q,Qinv)

    do k=1,Kf
      do j=1,Kf
        do i=1,Kf
          Qinv(i,j,k)=PSI(i,j,k)*Qinv(i,j,k)
        end do
      end do
    end do

    call fftw_execute_dft(Plan_b,Qinv,Qinv)

    !** Reciprocal energy is identical on every rank
    do k=1,Kf
      do j=1,Kf
        do i=1,Kf
          ePot=ePot+Q(i,j,k)*Qinv(i,j,k)*fac
        end do
      end do
    end do

    ! Force estimation: local atoms only; B-splines recomputed to avoid storing dQdx
    do atm=1,nlocal
      atype=AtomType(AtomId(atm))
      u(1)=real(Kf,pr)*(rx(atm)*boxinv-real(floor(rx(atm)*boxinv),pr))
      u(2)=real(Kf,pr)*(ry(atm)*boxinv-real(floor(ry(atm)*boxinv),pr))
      u(3)=real(Kf,pr)*(rz(atm)*boxinv-real(floor(rz(atm)*boxinv),pr))
      iu=floor(u)

      z1=u-iu
      A(1,1:3)=z1**3/6._pr
      AAX(1,1:3)=-3._pr*z1**2/6._pr

      z2=u-iu+1._pr
      z22=z2*z2
      z23=z22*z2
      A(2,1:3)=(-3._pr*z23+12._pr*(z22-z2)+4._pr)/6._pr
      AAX(2,1:3)=(9._pr*z22-24._pr*z2+12._pr)/6._pr

      z3=u-iu+2._pr
      z32=z3*z3
      z33=z32*z3
      A(3,1:3)=(3._pr*z33-24._pr*z32+60._pr*z3-44._pr)/6._pr
      AAX(3,1:3)=(-9._pr*z32+48._pr*z3-60._pr)/6._pr

      z4=4._pr-(u-iu+3._pr)
      A(4,1:3)=z4**3/6._pr
      AAX(4,1:3)=3._pr*z4**2/6._pr

      qfac = Charge(atype)*Kf*boxinv
      fvec=0._pr
      do k=1,4
        iz=mod(Kf+iu(3)-k+1,Kf)+1
        do j=1,4
          iy=mod(Kf+iu(2)-j+1,Kf)+1
          do i=1,4
            ix=mod(Kf+iu(1)-i+1,Kf)+1
            Qr = real(Qinv(ix,iy,iz),pr)
            fvec(1)=fvec(1)+qfac*AAX(i,1)*A(j,2)*A(k,3)*Qr
            fvec(2)=fvec(2)+qfac*A(i,1)*AAX(j,2)*A(k,3)*Qr
            fvec(3)=fvec(3)+qfac*A(i,1)*A(j,2)*AAX(k,3)*Qr
          end do
        end do
      end do
      ax(atm)=fvec(1)/(Volume*PI)*MassInv(atype)
      ay(atm)=fvec(2)/(Volume*PI)*MassInv(atype)
      az(atm)=fvec(3)/(Volume*PI)*MassInv(atype)
    end do

    ePot_self=0._dp
    !** Self energy: local atoms only
    do atm=1,nlocal
      atype=AtomType(AtomId(atm))
      ePot_self=ePot_self-alpha_by_sqrt_pi*Charge(atype)**2
    end do

    !** Intramolecular correction: canonical owner is the rank where gid1 is local.
    !** Both atoms are guaranteed present (local or ghost) since bond lengths << ghost extent.
    NumberOfSpecialBonds=size(SpecialBondList,2)
    do k=1,NumberOfSpecialBonds
      gid1=SpecialBondList(1,k)
      gid2=SpecialBondList(2,k)

      local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0) /)
      if(.not. any(local))cycle
      if(local(1))then
        atm1=local_index(gid1)
      else
        atm1=ghost_index(gid1)
      end if
      if(local(2))then
        atm2=local_index(gid2)
      else
        atm2=ghost_index(gid2)
      end if
      type1=AtomType(gid1)
      type2=AtomType(gid2)
      r12(1)=rx(atm1)-rx(atm2)
      r12(2)=ry(atm1)-ry(atm2)
      r12(3)=rz(atm1)-rz(atm2)
      r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
      r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
      r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
      r12sq=r12(1)**2+r12(2)**2+r12(3)**2
      r12_m=sqrt(r12sq)
      q1q2=PairPotential(type1,type2)%arg(4)/K_COULOMB
      erfc_kr=erfc(alpha*r12_m)
      atmvirial=((erfc_kr-1._pr)/r12_m +2._pr*alpha_by_sqrt_pi*exp(-(alpha*r12_m)**2))
      fij=q1q2*atmvirial/r12sq
      u_intra=-q1q2*(1._pr-erfc_kr)/r12_m
      if(local(1))then
        ax(atm1)=ax(atm1)+fij*r12(1)*MassInv(type1)
        ay(atm1)=ay(atm1)+fij*r12(2)*MassInv(type1)
        az(atm1)=az(atm1)+fij*r12(3)*MassInv(type1)
        ePot_self=ePot_self+u_intra/2._pr
      end if
      if(local(2))then
        ax(atm2)=ax(atm2)-fij*r12(1)*MassInv(type2)
        ay(atm2)=ay(atm2)-fij*r12(2)*MassInv(type2)
        az(atm2)=az(atm2)-fij*r12(3)*MassInv(type2)
        ePot_self=ePot_self+u_intra/2._pr
      end if
    end do

    call MPI_Allreduce(MPI_IN_PLACE, ePot_self, 1, &
                       MPI_DOUBLE_PRECISION, MPI_SUM, CART_COMM, ierr)
    ePot=ePot+ePot_self

    !** Convert energy units
    ax=K_COULOMB*ax
    ay=K_COULOMB*ay
    az=K_COULOMB*az
    ePot=K_COULOMB*ePot

    end associate

  end subroutine Forces_spme4

  !=============================================================================================================================
  subroutine Forces_bond(config,box,ax,ay,az,ePot)
    type(config_object), intent(in) :: config
    real(pr), intent(in) :: box
    real(dp), dimension(:), intent(out) :: ax, ay, az
    real(dp), intent(out) :: ePot

    integer :: i, btype, type1,type2, ntypes
    integer :: atm1,atm2,gid1,gid2
    real(pr) :: r0, kb, fij, r12sq, r12_m
    real(pr), dimension(3) :: r12, force
    real(pr) :: boxinv, u
    logical :: local(2)

    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, AtomType=>config%AtomType, &
      local_index=>config%local_index, ghost_index=>config%ghost_index, nlocal=>config%nlocal)
    boxinv=1._pr/box
    ePot=0._dp
    ax=0._dp
    ay=0._dp
    az=0._dp

    if(.not. allocated(Bond))return
    ntypes=size(Bond)
    do btype=1,ntypes
      select case(trim(Bond(btype)%Potential%style))
      case ('harmonic')
        r0=Bond(btype)%Potential%arg(1)
        kb=Bond(btype)%Potential%arg(2)
        do i=1,Bond(btype)%Total
          gid1=Bond(btype)%AtomNumber(1,i)
          gid2=Bond(btype)%AtomNumber(2,i)

          local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0) /)
          if(.not. any(local))cycle
          if(local(1))then
            atm1=local_index(gid1)
          else
            atm1=ghost_index(gid1)
          end if
          if(local(2))then
            atm2=local_index(gid2)
          else
            atm2=ghost_index(gid2)
          end if
          type1=AtomType(gid1)
          type2=AtomType(gid2)
          r12(1)=rx(atm1)-rx(atm2)
          r12(2)=ry(atm1)-ry(atm2)
          r12(3)=rz(atm1)-rz(atm2)
          r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
          r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
          r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
          r12sq=r12(1)**2+r12(2)**2+r12(3)**2
          r12_m=sqrt(r12sq)
          u=kb*(r12_m-r0)**2
          fij=-2._pr*kb*(r12_m-r0)/r12_m
          force(1)=fij*r12(1)
          force(2)=fij*r12(2)
          force(3)=fij*r12(3)
          if(local(1))then
            ax(atm1)=ax(atm1)+force(1)*MassInv(type1)
            ay(atm1)=ay(atm1)+force(2)*MassInv(type1)
            az(atm1)=az(atm1)+force(3)*MassInv(type1)
            ePot=ePot+u/2._pr
          end if
          if(local(2))then
            ax(atm2)=ax(atm2)-force(1)*MassInv(type2)
            ay(atm2)=ay(atm2)-force(2)*MassInv(type2)
            az(atm2)=az(atm2)-force(3)*MassInv(type2)
            ePot=ePot+u/2._pr
          end if
        end do
      end select
    end do
    end associate
  end subroutine Forces_bond

  subroutine Forces_angle(config,box,ax,ay,az,ePot)
    type(config_object), intent(in) :: config
    real(pr), intent(in) :: box
    real(dp), dimension(:), intent(out) :: ax, ay, az
    real(dp), intent(out) :: ePot

    integer :: i, atype, type1,type2, type3, ntypes
    integer :: atm1,atm2, atm3, gid1,gid2,gid3
    real(pr) :: theta0, ktheta, costheta, sintheta, theta, fij
    real(pr) :: r12sq, r12_m, r32sq, r32_m
    real(pr), dimension(3) :: r12, r32, force1, force3
    real(pr) :: boxinv, u
    logical :: local(3)

    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, AtomType=>config%AtomType, &
      local_index=>config%local_index, ghost_index=>config%ghost_index, nlocal=>config%nlocal)
    boxinv=1._pr/box
    ePot=0._dp
    ax=0._dp
    ay=0._dp
    az=0._dp

    if(.not. allocated(Angle))return
    ntypes=size(Angle)
    do atype=1,ntypes
      select case(trim(Angle(atype)%Potential%style))
      case ('harmonic')
        theta0=Angle(atype)%Potential%arg(1)
        ktheta=Angle(atype)%Potential%arg(2)
        do i=1,Angle(atype)%Total
          gid1=Angle(atype)%AtomNumber(1,i)
          gid2=Angle(atype)%AtomNumber(2,i)
          gid3=Angle(atype)%AtomNumber(3,i)

          local=(/(local_index(gid1) /= 0), (local_index(gid2) /= 0), (local_index(gid3) /= 0)/)
          if(.not. any(local))cycle
          if(local(1))then
            atm1=local_index(gid1)
          else
            atm1=ghost_index(gid1)
          end if
          if(local(2))then
            atm2=local_index(gid2)
          else
            atm2=ghost_index(gid2)
          end if
          if(local(3))then
            atm3=local_index(gid3)
          else
            atm3=ghost_index(gid3)
          end if
          type1=AtomType(gid1)
          type2=AtomType(gid2)
          type3=AtomType(gid3)
          r12(1)=rx(atm1)-rx(atm2)
          r12(2)=ry(atm1)-ry(atm2)
          r12(3)=rz(atm1)-rz(atm2)
          r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
          r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
          r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
          r12sq=r12(1)**2+r12(2)**2+r12(3)**2
          r12_m=sqrt(r12sq)
          r32(1)=rx(atm3)-rx(atm2)
          r32(2)=ry(atm3)-ry(atm2)
          r32(3)=rz(atm3)-rz(atm2)
          r32(1)=r32(1)-box*real(floor(r32(1)*boxinv+0.5_pr),pr)
          r32(2)=r32(2)-box*real(floor(r32(2)*boxinv+0.5_pr),pr)
          r32(3)=r32(3)-box*real(floor(r32(3)*boxinv+0.5_pr),pr)
          r32sq=r32(1)**2+r32(2)**2+r32(3)**2
          r32_m=sqrt(r32sq)

          costheta=dot_product(r12,r32)/(r12_m*r32_m)
          sintheta=sqrt(1._pr-costheta**2)
          theta=acos(costheta)

          u=ktheta*(theta-theta0)**2
          fij=2._pr*ktheta*(theta-theta0)/sintheta

          force1(1)=fij*(r32(1)/(r12_m*r32_m)-costheta*r12(1)/r12sq)
          force1(2)=fij*(r32(2)/(r12_m*r32_m)-costheta*r12(2)/r12sq)
          force1(3)=fij*(r32(3)/(r12_m*r32_m)-costheta*r12(3)/r12sq)
          force3(1)=fij*(r12(1)/(r12_m*r32_m)-costheta*r32(1)/r32sq)
          force3(2)=fij*(r12(2)/(r12_m*r32_m)-costheta*r32(2)/r32sq)
          force3(3)=fij*(r12(3)/(r12_m*r32_m)-costheta*r32(3)/r32sq)
          if(local(1))then
            ax(atm1)=ax(atm1)+force1(1)*MassInv(type1)
            ay(atm1)=ay(atm1)+force1(2)*MassInv(type1)
            az(atm1)=az(atm1)+force1(3)*MassInv(type1)
            ePot=ePot+u/3._pr
          end if
          if(local(3))then
            ax(atm3)=ax(atm3)+force3(1)*MassInv(type3)
            ay(atm3)=ay(atm3)+force3(2)*MassInv(type3)
            az(atm3)=az(atm3)+force3(3)*MassInv(type3)
            ePot=ePot+u/3._pr
          end if
          if(local(2))then
            ax(atm2)=ax(atm2)-(force1(1)+force3(1))*MassInv(type2)
            ay(atm2)=ay(atm2)-(force1(2)+force3(2))*MassInv(type2)
            az(atm2)=az(atm2)-(force1(3)+force3(3))*MassInv(type2)
            ePot=ePot+u/3._pr
          end if
        end do
      end select
    end do
    end associate
  end subroutine Forces_angle

  subroutine Forces_dihedral(config,box,ax,ay,az,ePot)
    type(config_object), intent(in) :: config
    real(pr), intent(in) :: box
    real(dp), dimension(:), intent(out) :: ax, ay, az
    real(dp), intent(out) :: ePot

    integer :: i, dtype, type1, type2, type3, type4, ntypes
    integer :: atm1, atm2, atm3, atm4, gid1, gid2, gid3, gid4
    integer :: count_local
    real(pr) :: k1, k2, k3, k4
    real(pr) :: fij, cosphi, cos2phi, cos3phi, cos4phi, m, n
    real(pr), dimension(3) :: r12, r23, r34, mvec, nvec
    real(pr), dimension(3) :: f1, f2, force1, force2, force3, force4
    real(pr) :: boxinv

!!$    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, AtomType=>config%AtomType, &
!!$      AtomIndex=>config%AtomIndex, nlocal=>config%nlocal)
!!$    boxinv=1._pr/box
    ePot=0._dp
    ax=0._dp
    ay=0._dp
    az=0._dp

!!$    if(.not. allocated(Dihedral))return
!!$    ntypes=size(Dihedral)
!!$    do dtype=1,ntypes
!!$      select case(trim(Dihedral(dtype)%Potential%style))
!!$      case ('opls')
!!$        k1=Dihedral(dtype)%Potential%arg(1)
!!$        k2=Dihedral(dtype)%Potential%arg(2)
!!$        k3=Dihedral(dtype)%Potential%arg(3)
!!$        k4=Dihedral(dtype)%Potential%arg(4)
!!$        do i=1,Dihedral(dtype)%Total
!!$          gid1=Dihedral(dtype)%AtomNumber(1,i)
!!$          gid2=Dihedral(dtype)%AtomNumber(2,i)
!!$          gid3=Dihedral(dtype)%AtomNumber(3,i)
!!$          gid4=Dihedral(dtype)%AtomNumber(4,i)
!!$          atm1=AtomIndex(gid1)
!!$          if(atm1 == 0)cycle
!!$          atm2=AtomIndex(gid2)
!!$          atm3=AtomIndex(gid3)
!!$          atm4=AtomIndex(gid4)
!!$          count_local=0
!!$          if(atm1 <= nlocal) count_local=count_local+1
!!$          if(atm2 <= nlocal) count_local=count_local+1
!!$          if(atm3 <= nlocal) count_local=count_local+1
!!$          if(atm4 <= nlocal) count_local=count_local+1
!!$          if(count_local == 0)cycle
!!$          type1=AtomType(gid1)
!!$          type2=AtomType(gid2)
!!$          type3=AtomType(gid3)
!!$          type4=AtomType(gid4)
!!$          r12(1)=rx(atm1)-rx(atm2)
!!$          r12(2)=ry(atm1)-ry(atm2)
!!$          r12(3)=rz(atm1)-rz(atm2)
!!$          r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
!!$          r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
!!$          r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
!!$          r23(1)=rx(atm2)-rx(atm3)
!!$          r23(2)=ry(atm2)-ry(atm3)
!!$          r23(3)=rz(atm2)-rz(atm3)
!!$          r23(1)=r23(1)-box*real(floor(r23(1)*boxinv+0.5_pr),pr)
!!$          r23(2)=r23(2)-box*real(floor(r23(2)*boxinv+0.5_pr),pr)
!!$          r23(3)=r23(3)-box*real(floor(r23(3)*boxinv+0.5_pr),pr)
!!$          r34(1)=rx(atm3)-rx(atm4)
!!$          r34(2)=ry(atm3)-ry(atm4)
!!$          r34(3)=rz(atm3)-rz(atm4)
!!$          r34(1)=r34(1)-box*real(floor(r34(1)*boxinv+0.5_pr),pr)
!!$          r34(2)=r34(2)-box*real(floor(r34(2)*boxinv+0.5_pr),pr)
!!$          r34(3)=r34(3)-box*real(floor(r34(3)*boxinv+0.5_pr),pr)
!!$
!!$          mvec=CROSS_PRODUCT(r12,r23)
!!$          m=sqrt(mvec(1)**2+mvec(2)**2+mvec(3)**2)
!!$          mvec=mvec/m
!!$          nvec=CROSS_PRODUCT(r23,r34)
!!$          n=sqrt(nvec(1)**2+nvec(2)**2+nvec(3)**2)
!!$          nvec=nvec/n
!!$
!!$          cosphi=dot_product(mvec,nvec)
!!$          cos2phi=2._pr*cosphi**2-1._pr
!!$          cos3phi=4._pr*cosphi**3-3._pr*cosphi
!!$          cos4phi=2._pr*cos2phi**2-1._pr
!!$
!!$          f1=CROSS_PRODUCT(nvec,mvec)
!!$          f1=CROSS_PRODUCT(mvec,f1)/m
!!$          f2=CROSS_PRODUCT(mvec,nvec)
!!$          f2=CROSS_PRODUCT(nvec,f2)/n
!!$
!!$          force1=CROSS_PRODUCT(r23,f1)
!!$          force2=CROSS_PRODUCT(f1,(r12+r23))+CROSS_PRODUCT(r34,f2)
!!$          force3=CROSS_PRODUCT(f2,(r34+r23))+CROSS_PRODUCT(r12,f1)
!!$          force4=CROSS_PRODUCT(r23,f2)
!!$
!!$          ePot=ePot+0.5_pr*(k1*(1+cosphi)+k2*(1-cos2phi)+k3*(1+cos3phi)+k4*(1-cos4phi))*count_local/4._pr
!!$          fij=0.5_pr*k1-2._pr*k2*cosphi+k3*(6._pr*cosphi**2-1.5_pr)-8._pr*k4*cos2phi*cosphi
!!$
!!$          if(atm1 <= nlocal)then
!!$            ax(atm1)=ax(atm1)+fij*force1(1)*MassInv(type1)
!!$            ay(atm1)=ay(atm1)+fij*force1(2)*MassInv(type1)
!!$            az(atm1)=az(atm1)+fij*force1(3)*MassInv(type1)
!!$          end if
!!$          if(atm2 <= nlocal)then
!!$            ax(atm2)=ax(atm2)+fij*force2(1)*MassInv(type2)
!!$            ay(atm2)=ay(atm2)+fij*force2(2)*MassInv(type2)
!!$            az(atm2)=az(atm2)+fij*force2(3)*MassInv(type2)
!!$          end if
!!$          if(atm3 <= nlocal)then
!!$            ax(atm3)=ax(atm3)+fij*force3(1)*MassInv(type3)
!!$            ay(atm3)=ay(atm3)+fij*force3(2)*MassInv(type3)
!!$            az(atm3)=az(atm3)+fij*force3(3)*MassInv(type3)
!!$          end if
!!$          if(atm4 <= nlocal)then
!!$            ax(atm4)=ax(atm4)+fij*force4(1)*MassInv(type4)
!!$            ay(atm4)=ay(atm4)+fij*force4(2)*MassInv(type4)
!!$            az(atm4)=az(atm4)+fij*force4(3)*MassInv(type4)
!!$          end if
!!$
!!$        end do
!!$      end select
!!$    end do
!!$    end associate
  end subroutine Forces_dihedral

  subroutine Forces_improper(config,box,ax,ay,az,ePot)
    type(config_object), intent(in) :: config
    real(pr), intent(in) :: box
    real(dp), dimension(:), intent(out) :: ax, ay, az
    real(dp), intent(out) :: ePot

    integer :: i, itype, type1, type2, type3, type4, ntypes
    integer :: atm1, atm2, atm3, atm4, gid1, gid2, gid3, gid4
    integer :: count_local
    real(pr) :: K, K2, K4
    integer :: d
    real(pr) :: fij, cosphi, cos2phi, cos3phi, cos4phi, m, n, dsq, msq, TP
    real(pr), dimension(3) :: r12, r23, r34, r13, r24, mvec, nvec
    real(pr), dimension(3) :: f1, f2, force1, force2, force3, force4
    real(pr) :: boxinv

!!$    associate(rx=>config%rx, ry=>config%ry, rz=>config%rz, AtomType=>config%AtomType, &
!!$      AtomIndex=>config%AtomIndex, nlocal=>config%nlocal)
!!$    boxinv=1._pr/box
    ePot=0._dp
    ax=0._dp
    ay=0._dp
    az=0._dp

!!$    if(.not. allocated(Improper))return
!!$    ntypes=size(Improper)
!!$    do itype=1,ntypes
!!$      select case(trim(Improper(itype)%Potential%style))
!!$      case ('cvff_2')
!!$        K=Improper(itype)%Potential%arg(1)
!!$        d=Improper(itype)%Potential%iarg(1)
!!$        do i=1,Improper(itype)%Total
!!$          gid1=Improper(itype)%AtomNumber(1,i)
!!$          gid2=Improper(itype)%AtomNumber(2,i)
!!$          gid3=Improper(itype)%AtomNumber(3,i)
!!$          gid4=Improper(itype)%AtomNumber(4,i)
!!$          atm1=AtomIndex(gid1)
!!$          if(atm1 == 0)cycle
!!$          atm2=AtomIndex(gid2)
!!$          atm3=AtomIndex(gid3)
!!$          atm4=AtomIndex(gid4)
!!$          count_local=0
!!$          if(atm1 <= nlocal) count_local=count_local+1
!!$          if(atm2 <= nlocal) count_local=count_local+1
!!$          if(atm3 <= nlocal) count_local=count_local+1
!!$          if(atm4 <= nlocal) count_local=count_local+1
!!$          if(count_local == 0)cycle
!!$          type1=AtomType(gid1)
!!$          type2=AtomType(gid2)
!!$          type3=AtomType(gid3)
!!$          type4=AtomType(gid4)
!!$          r12(1)=rx(atm1)-rx(atm2)
!!$          r12(2)=ry(atm1)-ry(atm2)
!!$          r12(3)=rz(atm1)-rz(atm2)
!!$          r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
!!$          r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
!!$          r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
!!$          r23(1)=rx(atm2)-rx(atm3)
!!$          r23(2)=ry(atm2)-ry(atm3)
!!$          r23(3)=rz(atm2)-rz(atm3)
!!$          r23(1)=r23(1)-box*real(floor(r23(1)*boxinv+0.5_pr),pr)
!!$          r23(2)=r23(2)-box*real(floor(r23(2)*boxinv+0.5_pr),pr)
!!$          r23(3)=r23(3)-box*real(floor(r23(3)*boxinv+0.5_pr),pr)
!!$          r34(1)=rx(atm3)-rx(atm4)
!!$          r34(2)=ry(atm3)-ry(atm4)
!!$          r34(3)=rz(atm3)-rz(atm4)
!!$          r34(1)=r34(1)-box*real(floor(r34(1)*boxinv+0.5_pr),pr)
!!$          r34(2)=r34(2)-box*real(floor(r34(2)*boxinv+0.5_pr),pr)
!!$          r34(3)=r34(3)-box*real(floor(r34(3)*boxinv+0.5_pr),pr)
!!$
!!$          mvec=CROSS_PRODUCT(r12,r23)
!!$          m=sqrt(mvec(1)**2+mvec(2)**2+mvec(3)**2)
!!$          mvec=mvec/m
!!$          nvec=CROSS_PRODUCT(r23,r34)
!!$          n=sqrt(nvec(1)**2+nvec(2)**2+nvec(3)**2)
!!$          nvec=nvec/n
!!$
!!$          cosphi=dot_product(mvec,nvec)
!!$          cos2phi=2._pr*cosphi**2-1._pr
!!$
!!$          f1=CROSS_PRODUCT(nvec,mvec)
!!$          f1=CROSS_PRODUCT(mvec,f1)/m
!!$          f2=CROSS_PRODUCT(mvec,nvec)
!!$          f2=CROSS_PRODUCT(nvec,f2)/n
!!$
!!$          force1=CROSS_PRODUCT(r23,f1)
!!$          force2=CROSS_PRODUCT(f1,(r12+r23))+CROSS_PRODUCT(r34,f2)
!!$          force3=CROSS_PRODUCT(f2,(r34+r23))+CROSS_PRODUCT(r12,f1)
!!$          force4=CROSS_PRODUCT(r23,f2)
!!$
!!$          ePot=ePot+K*(1._pr+d*cos2phi)*count_local/4._pr
!!$          fij=4._pr*K*d*cosphi
!!$
!!$          if(atm1 <= nlocal)then
!!$            ax(atm1)=ax(atm1)+fij*force1(1)*MassInv(type1)
!!$            ay(atm1)=ay(atm1)+fij*force1(2)*MassInv(type1)
!!$            az(atm1)=az(atm1)+fij*force1(3)*MassInv(type1)
!!$          end if
!!$          if(atm2 <= nlocal)then
!!$            ax(atm2)=ax(atm2)+fij*force2(1)*MassInv(type2)
!!$            ay(atm2)=ay(atm2)+fij*force2(2)*MassInv(type2)
!!$            az(atm2)=az(atm2)+fij*force2(3)*MassInv(type2)
!!$          end if
!!$          if(atm3 <= nlocal)then
!!$            ax(atm3)=ax(atm3)+fij*force3(1)*MassInv(type3)
!!$            ay(atm3)=ay(atm3)+fij*force3(2)*MassInv(type3)
!!$            az(atm3)=az(atm3)+fij*force3(3)*MassInv(type3)
!!$          end if
!!$          if(atm4 <= nlocal)then
!!$            ax(atm4)=ax(atm4)+fij*force4(1)*MassInv(type4)
!!$            ay(atm4)=ay(atm4)+fij*force4(2)*MassInv(type4)
!!$            az(atm4)=az(atm4)+fij*force4(3)*MassInv(type4)
!!$          end if
!!$
!!$        end do
!!$      case ('distance')
!!$        K2=Improper(itype)%Potential%arg(1)
!!$        K4=Improper(itype)%Potential%arg(2)
!!$        do i=1,Improper(itype)%Total
!!$          gid1=Improper(itype)%AtomNumber(1,i)
!!$          gid2=Improper(itype)%AtomNumber(2,i)
!!$          gid3=Improper(itype)%AtomNumber(3,i)
!!$          gid4=Improper(itype)%AtomNumber(4,i)
!!$          atm1=AtomIndex(gid1)
!!$          if(atm1 == 0)cycle
!!$          atm2=AtomIndex(gid2)
!!$          atm3=AtomIndex(gid3)
!!$          atm4=AtomIndex(gid4)
!!$          count_local=0
!!$          if(atm1 <= nlocal) count_local=count_local+1
!!$          if(atm2 <= nlocal) count_local=count_local+1
!!$          if(atm3 <= nlocal) count_local=count_local+1
!!$          if(atm4 <= nlocal) count_local=count_local+1
!!$          if(count_local == 0)cycle
!!$          type1=AtomType(gid1)
!!$          type2=AtomType(gid2)
!!$          type3=AtomType(gid3)
!!$          type4=AtomType(gid4)
!!$          r12(1)=rx(atm1)-rx(atm2)
!!$          r12(2)=ry(atm1)-ry(atm2)
!!$          r12(3)=rz(atm1)-rz(atm2)
!!$          r12(1)=r12(1)-box*real(floor(r12(1)*boxinv+0.5_pr),pr)
!!$          r12(2)=r12(2)-box*real(floor(r12(2)*boxinv+0.5_pr),pr)
!!$          r12(3)=r12(3)-box*real(floor(r12(3)*boxinv+0.5_pr),pr)
!!$          r23(1)=rx(atm2)-rx(atm3)
!!$          r23(2)=ry(atm2)-ry(atm3)
!!$          r23(3)=rz(atm2)-rz(atm3)
!!$          r23(1)=r23(1)-box*real(floor(r23(1)*boxinv+0.5_pr),pr)
!!$          r23(2)=r23(2)-box*real(floor(r23(2)*boxinv+0.5_pr),pr)
!!$          r23(3)=r23(3)-box*real(floor(r23(3)*boxinv+0.5_pr),pr)
!!$          r34(1)=rx(atm3)-rx(atm4)
!!$          r34(2)=ry(atm3)-ry(atm4)
!!$          r34(3)=rz(atm3)-rz(atm4)
!!$          r34(1)=r34(1)-box*real(floor(r34(1)*boxinv+0.5_pr),pr)
!!$          r34(2)=r34(2)-box*real(floor(r34(2)*boxinv+0.5_pr),pr)
!!$          r34(3)=r34(3)-box*real(floor(r34(3)*boxinv+0.5_pr),pr)
!!$          r13=r12+r23
!!$          r24=r23+r34
!!$
!!$          mvec=CROSS_PRODUCT(r23,r34)
!!$          msq=mvec(1)**2+mvec(2)**2+mvec(3)**2
!!$          TP=dot_product(r12,mvec)/msq
!!$          nvec=TP*mvec
!!$          dsq=(dot_product(r12,mvec))**2/msq
!!$
!!$          force1=2._pr*nvec
!!$          force2=-2._pr*TP*CROSS_PRODUCT(r13-nvec,r34)
!!$          force3=2._pr*TP*CROSS_PRODUCT(r12-nvec,r24)
!!$          force4=-2._pr*TP*CROSS_PRODUCT(r12-nvec,r23)
!!$
!!$          ePot=ePot+(K2*dsq+K4*dsq*dsq)*count_local/4._pr
!!$          fij=-K2-2._pr*K4*dsq
!!$
!!$          if(atm1 <= nlocal)then
!!$            ax(atm1)=ax(atm1)+fij*force1(1)*MassInv(type1)
!!$            ay(atm1)=ay(atm1)+fij*force1(2)*MassInv(type1)
!!$            az(atm1)=az(atm1)+fij*force1(3)*MassInv(type1)
!!$          end if
!!$          if(atm2 <= nlocal)then
!!$            ax(atm2)=ax(atm2)+fij*force2(1)*MassInv(type2)
!!$            ay(atm2)=ay(atm2)+fij*force2(2)*MassInv(type2)
!!$            az(atm2)=az(atm2)+fij*force2(3)*MassInv(type2)
!!$          end if
!!$          if(atm3 <= nlocal)then
!!$            ax(atm3)=ax(atm3)+fij*force3(1)*MassInv(type3)
!!$            ay(atm3)=ay(atm3)+fij*force3(2)*MassInv(type3)
!!$            az(atm3)=az(atm3)+fij*force3(3)*MassInv(type3)
!!$          end if
!!$          if(atm4 <= nlocal)then
!!$            ax(atm4)=ax(atm4)+fij*force4(1)*MassInv(type4)
!!$            ay(atm4)=ay(atm4)+fij*force4(2)*MassInv(type4)
!!$            az(atm4)=az(atm4)+fij*force4(3)*MassInv(type4)
!!$          end if
!!$
!!$        end do
!!$      end select
!!$    end do
!!$
!!$    end associate
  end subroutine Forces_improper

end module forces

