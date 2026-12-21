module forcefield
  use json_module, only: json_file, json_core, json_value
  use consts, only: pr, dp, TO_KCAL, K_COULOMB, PI, lstrlen, strlen
  use utils, only: InputFileError
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none
  public
  save

  character(len=:), dimension(:), allocatable :: Name
  real(pr), dimension(:), allocatable :: Mass, Charge, MassInv

  !============================================================================================================
  !** non bonded interaction
  integer :: NumberOfAtomTypes
  ! Integer codes for pair_type_idx: 1=lj, 2=lj/mdf, 3=buck, 4=buck/mdf, 5=coul
  integer, parameter :: PAIR_LJ=1, PAIR_LJ_MDF=2, PAIR_BUCK=3, PAIR_BUCK_MDF=4, PAIR_COUL=5
  integer, parameter :: PAIR_SW2=6, PAIR_MW=7

  type :: pair_potential_object
    character(len=strlen), dimension(:,:), allocatable :: pair_style
    integer,  dimension(:,:), allocatable :: pair_type_idx
    !** lj
    real(pr), dimension(:,:), allocatable :: epsilon, sigmasq
    !** buck
    real(pr), dimension(:,:), allocatable :: A, rho, C
    !** charge
    real(pr), dimension(:,:), allocatable :: q1q2
  end type pair_potential_object
  type(pair_potential_object) :: PairPotential

  !** mW water (Molinero and Moore, J. Phys. Chem. B 113, 4008 (2009)): one particle per
  !** molecule with the Stillinger-Weber potential
  !**   phi2 = A eps [B (sigma/r)^4 - 1] exp(sigma/(r - a sigma))
  !**   phi3 = lambda eps (cos(theta) - costheta0)^2 exp(gamma sigma/(r_ij - a sigma))
  !**                                               exp(gamma sigma/(r_ik - a sigma))
  !** epsilon, sigma and lambda can be set in the force-field file; the values here are
  !** the defaults. One atom type only. epsilon is stored in the internal energy unit.
  type :: mw_object
    logical  :: used=.false.
    integer  :: atype=0                      ! the atom type that interacts through mw
    real(dp) :: epsilon=6.189_dp/TO_KCAL
    real(dp) :: sigma=2.3925_dp
    real(dp) :: lambda=23.15_dp
    real(dp) :: gamma=1.2_dp
    real(dp) :: a=1.8_dp
    real(dp) :: costheta0=-1._dp/3._dp
    real(dp) :: A2=7.049556277_dp            ! A of phi2
    real(dp) :: B2=0.6022245584_dp           ! B of phi2
    real(dp) :: rcut=1.8_dp*2.3925_dp        ! a*sigma
  end type mw_object
  type(mw_object) :: MW

  !** sw2: the two-body term phi2 of the mW form alone (same A, B and a), with epsilon and
  !** sigma of the pair in PairPotential%epsilon and %sigmasq. For pairs without a
  !** three-body term, such as mW water with united-atom methane and methane with methane
  !** (Jacobson and Molinero, J. Phys. Chem. B 114, 7302 (2010)).
  !** SW2_rcut_max is the largest cutoff a*sigma of the sw2 pairs, 0 if there are none.
  real(dp) :: SW2_rcut_max=0._dp

  !============================================================================================================
  !** bonded interaction
  type :: bond_potential_object
    character(len=:), allocatable  :: style
    real(pr), dimension(10)        :: arg=0._pr
    integer, dimension(5)          :: iarg=0._pr
  end type bond_potential_object
  type(bond_potential_object), dimension(:), allocatable :: BondPotential, AnglePotential, DihedralPotential, ImproperPotential

  !============================================================================================================
  !** rigid three-site water templates (constrained with SETTLE)
  type :: rigid_water_object
    real(pr) :: r_OH=0._pr       !** O-H distance
    real(pr) :: theta_HOH=0._pr  !** H-O-H angle in degrees
  end type rigid_water_object
  type(rigid_water_object), dimension(:), allocatable :: RigidWater

  !============================================================================================================

  private :: pair_potential_object, bond_potential_object
  private :: ReadPairPotential, ReadBondPotential, ReadAnglePotential, ReadDihedralPotential, ReadImproperPotential
contains

  !=============================================================================================================
  subroutine ReadForcefield(forcefield_file)
    character(len=*), intent(in) :: forcefield_file 

    type(json_file) :: json
    type(json_core) :: jCore
    type(json_value), pointer :: p0, p1, p2
    logical :: is_found
    character(len=lstrlen) :: tag
    character(len=:), allocatable :: string
    integer :: i, n_entries, ntypes
    integer, dimension(2) :: pair
    character(len=5), allocatable :: pair_name(:)
    integer :: atype, atm

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(forcefield_file))
    call json%get_core(jCore)
    call json%get(p0)

    tag="Atom type"
    call jCore%get(p0,tag,p1,is_found)
    if(.not. is_found)call InputFileError(tag,forcefield_file)
    call jCore%info(p1,n_children=ntypes)
    NumberOfAtomTypes=ntypes
    allocate(character(len=10) :: Name(ntypes))
    allocate(Mass(ntypes), MassInv(ntypes), Charge(ntypes))

    allocate(PairPotential%pair_style(ntypes,ntypes))
    allocate(PairPotential%pair_type_idx(ntypes,ntypes))
    PairPotential%pair_type_idx=0
    !** lj
    allocate(PairPotential%sigmasq(ntypes,ntypes), PairPotential%epsilon(ntypes,ntypes))
    PairPotential%sigmasq=0._pr
    PairPotential%epsilon=0._pr
    !** buck
    allocate(PairPotential%A(ntypes,ntypes), PairPotential%rho(ntypes,ntypes), PairPotential%C(ntypes,ntypes))
    PairPotential%A=0._pr
    PairPotential%rho=1._pr
    PairPotential%C=0._pr
    !** charge
    allocate(PairPotential%q1q2(ntypes,ntypes))
    PairPotential%q1q2=0._pr

    do atm=1,ntypes
      call jCore%get_child(p1,atm,p2)

      tag="Name"
      call jCore%get(p2,tag,string,is_found)
      if(.not. is_found)call InputFileError(tag,forcefield_file)
      Name(atm)=trim(string)

      tag="Mass"
      call jCore%get(p2,tag,Mass(atm),is_found)
      if(.not. is_found)call InputFileError(tag,forcefield_file)
      MassInv(atm)=1._pr/Mass(atm)

      tag="Charge"
      call jCore%get(p2,tag,Charge(atm),is_found)
      if(.not. is_found)call InputFileError(tag,forcefield_file)
    end do
    
    tag="Pair potential"
    call jCore%get(p0,tag,p1,is_found)
    if(.not. is_found)call InputFileError(tag,forcefield_file)
    call jCore%info(p1,n_children=n_entries)
    do i=1,n_entries
      call jCore%get_child(p1,i,p2)

      tag='Pair'
      call jCore%get(p2,tag,pair_name,is_found)
      if(.not. is_found)call InputFileError(tag,forcefield_file)
      do atype=1,NumberOfAtomTypes
        if(Name(atype)==pair_name(1))pair(1)=atype
        if(Name(atype)==pair_name(2))pair(2)=atype
      end do
      call ReadPairPotential(jCore,p2,pair)
    end do

    tag="Bond potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(BondPotential(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='bond_style'
        call jCore%get(p2,tag,BondPotential(i)%style,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        call ReadBondPotential(jCore,p2,BondPotential(i))
      end do
    end if

    tag="Angle potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(AnglePotential(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='angle_style'
        call jCore%get(p2,tag,AnglePotential(i)%style,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        call ReadAnglePotential(jCore,p2,AnglePotential(i))
      end do
    end if

    tag="Dihedral potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(DihedralPotential(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='dihedral_style'
        call jCore%get(p2,tag,DihedralPotential(i)%style,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        call ReadDihedralPotential(jCore,p2,DihedralPotential(i))
      end do
    end if

    tag="Improper potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(ImproperPotential(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='improper_style'
        call jCore%get(p2,tag,ImproperPotential(i)%style,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        call ReadImproperPotential(jCore,p2,ImproperPotential(i))
      end do
    end if

    tag="Rigid water"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(RigidWater(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='r_OH'
        call jCore%get(p2,tag,RigidWater(i)%r_OH,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        tag='theta_HOH'
        call jCore%get(p2,tag,RigidWater(i)%theta_HOH,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
      end do
    end if

    call json%destroy()

  end subroutine ReadForcefield

  !=============================================================================
  subroutine ReadPairPotential(jCore,p,pair)
    type(json_core), intent(inout)           :: jCore
    type(json_value), pointer                :: p
    integer, dimension(2), intent(in)        :: pair

    logical :: is_found
    real(Kind=pr)   :: sigma,epsilon
    real(Kind=pr)   :: A, rho, C
    real(dp)        :: val
    character(len=:), allocatable :: string

    call jCore%get(p,"pair_style",string,is_found)
    PairPotential%pair_style(pair(1),pair(2))=trim(string)
    PairPotential%pair_style(pair(2),pair(1))=trim(string)
    select case(trim(PairPotential%pair_style(pair(1),pair(2))))
    case ('lj','lj/mdf')
      call jCore%get(p,"sigma",sigma,is_found)
      call jCore%get(p,"epsilon",epsilon,is_found)
      PairPotential%sigmasq(pair(1),pair(2))=sigma**2
      PairPotential%sigmasq(pair(2),pair(1))=sigma**2
      PairPotential%epsilon(pair(1),pair(2))=epsilon/TO_KCAL
      PairPotential%epsilon(pair(2),pair(1))=epsilon/TO_KCAL
    case ('buck','buck/mdf')
      call jCore%get(p,"A",A,is_found)
      call jCore%get(p,"rho",rho,is_found)
      call jCore%get(p,"C",C,is_found)
      PairPotential%A(pair(1),pair(2))=A/TO_KCAL
      PairPotential%A(pair(2),pair(1))=A/TO_KCAL
      PairPotential%rho(pair(1),pair(2))=rho
      PairPotential%rho(pair(2),pair(1))=rho
      PairPotential%C(pair(1),pair(2))=C/TO_KCAL
      PairPotential%C(pair(2),pair(1))=C/TO_KCAL
    case ('coul')
      ! pure Coulomb — q1q2 already computed below; no extra parameters
    case ('sw2')
      call jCore%get(p,"sigma",sigma,is_found)
      if(is_found)call jCore%get(p,"epsilon",epsilon,is_found)
      if(.not. is_found)then
        write(error_unit,'(a)')'pair_style sw2: "epsilon" and "sigma" are required'
        stop
      end if
      PairPotential%sigmasq(pair(1),pair(2))=sigma**2
      PairPotential%sigmasq(pair(2),pair(1))=sigma**2
      PairPotential%epsilon(pair(1),pair(2))=epsilon/TO_KCAL
      PairPotential%epsilon(pair(2),pair(1))=epsilon/TO_KCAL
      SW2_rcut_max=max(SW2_rcut_max,MW%a*real(sigma,dp))
    case ('mw')
      !** mW water: optional epsilon (kcal/mol), sigma (A) and lambda; defaults in MW
      if(pair(1) /= pair(2))then
        write(error_unit,'(a)')'pair_style mw: the two atoms of the pair must be of the same type'
        stop
      end if
      if(MW%used)then
        write(error_unit,'(a)')'pair_style mw: only one atom type can use it'
        stop
      end if
      MW%used=.true.
      MW%atype=pair(1)
      call jCore%get(p,"epsilon",val,is_found)
      if(is_found)MW%epsilon=val/TO_KCAL
      call jCore%get(p,"sigma",val,is_found)
      if(is_found)MW%sigma=val
      call jCore%get(p,"lambda",val,is_found)
      if(is_found)MW%lambda=val
      MW%rcut=MW%a*MW%sigma
    case default
      write(error_unit,'(2a)')'unknown pair_style in the force-field file: ',trim(string)
      stop
    end select
    !** integer type code for fast dispatch in nlist_create
    select case(trim(PairPotential%pair_style(pair(1),pair(2))))
    case ('lj');       PairPotential%pair_type_idx(pair(1),pair(2))=PAIR_LJ
                       PairPotential%pair_type_idx(pair(2),pair(1))=PAIR_LJ
    case ('lj/mdf');   PairPotential%pair_type_idx(pair(1),pair(2))=PAIR_LJ_MDF
                       PairPotential%pair_type_idx(pair(2),pair(1))=PAIR_LJ_MDF
    case ('buck');     PairPotential%pair_type_idx(pair(1),pair(2))=PAIR_BUCK
                       PairPotential%pair_type_idx(pair(2),pair(1))=PAIR_BUCK
    case ('buck/mdf'); PairPotential%pair_type_idx(pair(1),pair(2))=PAIR_BUCK_MDF
                       PairPotential%pair_type_idx(pair(2),pair(1))=PAIR_BUCK_MDF
    case ('coul');     PairPotential%pair_type_idx(pair(1),pair(2))=PAIR_COUL
                       PairPotential%pair_type_idx(pair(2),pair(1))=PAIR_COUL
    case ('sw2');      PairPotential%pair_type_idx(pair(1),pair(2))=PAIR_SW2
                       PairPotential%pair_type_idx(pair(2),pair(1))=PAIR_SW2
    case ('mw');       PairPotential%pair_type_idx(pair(1),pair(2))=PAIR_MW
                       PairPotential%pair_type_idx(pair(2),pair(1))=PAIR_MW
    end select
    !** coul
    PairPotential%q1q2(pair(1),pair(2))=K_COULOMB*Charge(pair(1))*Charge(pair(2))
    PairPotential%q1q2(pair(2),pair(1))=K_COULOMB*Charge(pair(1))*Charge(pair(2))

  end subroutine ReadPairPotential

  !=============================================================================================================
  subroutine ReadBondPotential(jCore,p,BondPotential)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p
    type(bond_potential_object), intent(inout) :: BondPotential

    logical :: is_found

    select case (trim(BondPotential%style))
    case ('rigid')
      call jCore%get(p,'r0',BondPotential%arg(1),is_found)
    case ('harmonic')
      call jCore%get(p,'r0',BondPotential%arg(1),is_found)
      call jCore%get(p,'k',BondPotential%arg(2),is_found)
      BondPotential%arg(2)=BondPotential%arg(2)/TO_KCAL
    case Default
      write(0,'(2a,i5,4x,2a)')__FILE__,':',__LINE__, &
        'Unknown Bond Potential ',trim(BondPotential%style)
      stop
    end select
  end subroutine ReadBondPotential

  !=============================================================================================================
  subroutine ReadAnglePotential(jCore,p,AnglePotential)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p
    type(bond_potential_object), intent(inout) :: AnglePotential

    logical :: is_found

    select case (trim(AnglePotential%style))
    case ('rigid')
      call jCore%get(p,'theta0',AnglePotential%arg(1),is_found)
      call jCore%get(p,'r0',AnglePotential%arg(2),is_found)
    case ('harmonic')
      call jCore%get(p,'theta0',AnglePotential%arg(1),is_found)
      call jCore%get(p,'k',AnglePotential%arg(2),is_found)
      AnglePotential%arg(1)=AnglePotential%arg(1)*PI/180._pr
      AnglePotential%arg(2)=AnglePotential%arg(2)/TO_KCAL
    case ('cosine/squared')
      call jCore%get(p,'theta0',AnglePotential%arg(1),is_found)
      call jCore%get(p,'k',AnglePotential%arg(2),is_found)
      AnglePotential%arg(1)=cos(AnglePotential%arg(1)*PI/180._pr)
      AnglePotential%arg(2)=AnglePotential%arg(2)/TO_KCAL
    case Default
      write(0,'(2a,i5,4x,2a)')__FILE__,':',__LINE__, &
        'Unknown Angle Potential ',trim(AnglePotential%style)
      stop
    end select
  end subroutine ReadAnglePotential

  !=============================================================================================================
  subroutine ReadDihedralPotential(jCore,p,DihedralPotential)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p
    type(bond_potential_object), intent(inout) :: DihedralPotential

    logical :: is_found

    select case (trim(DihedralPotential%style))
    case ('opls')
      call jCore%get(p,'K1',DihedralPotential%arg(1),is_found)
      call jCore%get(p,'K2',DihedralPotential%arg(2),is_found)
      call jCore%get(p,'K3',DihedralPotential%arg(3),is_found)
      call jCore%get(p,'K4',DihedralPotential%arg(4),is_found)
      DihedralPotential%arg(1:4)=DihedralPotential%arg(1:4)/TO_KCAL
    case Default
      write(0,'(2a,i5,4x,2a)')__FILE__,':',__LINE__, &
        'Unknown Dihedral Potential ',trim(DihedralPotential%style)
      stop
    end select
  end subroutine ReadDihedralPotential

  !=============================================================================================================
  subroutine ReadImproperPotential(jCore,p,ImproperPotential)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p
    type(bond_potential_object), intent(inout) :: ImproperPotential

    logical :: is_found

    select case (trim(ImproperPotential%style))
    case ('cvff_2')
      call jCore%get(p,'K',ImproperPotential%arg(1),is_found)
      call jCore%get(p,'d',ImproperPotential%iarg(1),is_found)
      ImproperPotential%arg(1)=ImproperPotential%arg(1)/TO_KCAL
    case ('distance')
      call jCore%get(p,'K2',ImproperPotential%arg(1),is_found)
      call jCore%get(p,'K4',ImproperPotential%arg(2),is_found)
      ImproperPotential%arg(1)=ImproperPotential%arg(1)/TO_KCAL
      ImproperPotential%arg(2)=ImproperPotential%arg(2)/TO_KCAL
    case Default
      write(0,'(2a,i5,4x,2a)')__FILE__,':',__LINE__, &
        'Unknown Improper Potential ',trim(ImproperPotential%style)
      stop
    end select
  end subroutine ReadImproperPotential

end module forcefield
