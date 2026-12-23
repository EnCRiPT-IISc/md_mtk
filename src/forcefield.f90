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
  integer, parameter :: PAIR_SW2=6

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

  !** Stillinger-Weber form of mW water (Molinero and Moore, J. Phys. Chem. B 113, 4008
  !** (2009)), split into its two terms:
  !**   pair style sw2        phi2 = A eps [B (sigma/r)^4 - 1] exp(sigma/(r - a sigma))
  !**   three-body style sw3  phi3 = lambda eps (cos(theta) - costheta0)^2
  !**                                exp(gamma sigma/(r_ij - a sigma)) exp(gamma sigma/(r_ik - a sigma))
  !** A, B, a, gamma and costheta0 are fixed. sw2 has epsilon and sigma of the pair of
  !** types in SW2_epsilon and SW2_sigma; it is also the style of pairs without a
  !** three-body term, such as mW water with united-atom methane (Jacobson and Molinero,
  !** J. Phys. Chem. B 114, 7302 (2010)). SW2_rcut_max is the largest cutoff a*sigma of
  !** the sw2 pairs, 0 if there are none.
  real(dp), parameter :: SW_bigA=7.049556277_dp, SW_bigB=0.6022245584_dp, SW_acut=1.8_dp
  real(dp), parameter :: SW_gamma=1.2_dp, SW_costheta0=-1._dp/3._dp
  real(dp) :: SW2_rcut_max=0._dp
  !** epsilon (internal unit) and sigma of the sw2 pairs in double precision, 0 for other pairs
  real(dp), dimension(:,:), allocatable :: SW2_epsilon, SW2_sigma

  !============================================================================================================
  !** three-body interactions ("Three-body potential" in the force-field file)
  !** ThreeBody_rcut(t1,t2): atoms of types t1 and t2 closer than this are neighbors in a
  !** three-body style and go into the full list of the neighbor list; 0 if they are not.

  !** sw3: one atom type; epsilon in the internal energy unit
  type :: sw3_object
    logical  :: used=.false.
    integer  :: atype=0
    real(dp) :: epsilon=0._dp, sigma=0._dp, lambda=0._dp
    real(dp) :: rcut=0._dp                   ! a*sigma
  end type sw3_object
  type(sw3_object) :: SW3

  !** tersoff, in the form of LAMMPS (pair_style tersoff):
  !**   E = 1/2 sum_i sum_j fC(r_ij) [A exp(-lambda1 r_ij) - b_ij B exp(-lambda2 r_ij)]
  !**   b_ij = (1 + beta^n zeta_ij^n)^(-1/2n)
  !**   zeta_ij = sum_k fC(r_ik) g(theta_ijk) exp[lambda3^m (r_ij - r_ik)^m]
  !**   g(theta) = gamma (1 + c^2/d^2 - c^2/(d^2 + (costheta0 - cos(theta))^2))
  !**   fC = 1 below R-D, 0 above R+D, 1/2 - 1/2 sin(pi/2 (r-R)/D) between
  !** One set of parameters for each ordered triplet of types (i, j, k), i the central atom:
  !** p(i,j,j) holds the two-body parameters of the pair i-j, p(i,j,k) those of the term of
  !** atom k in zeta_ij. A and B are stored in the internal energy unit.
  type :: tersoff_param
    logical  :: set=.false.
    integer  :: m=3
    real(dp) :: gamma=0, lambda3=0, c=0, d=1, costheta0=0, n=1, beta=0, lambda2=0, B=0
    real(dp) :: Rc=0, Dc=1, lambda1=0, A=0   ! Rc, Dc: R and D of the cutoff function
    real(dp) :: cut=0, cutsq=0               ! R+D
    real(dp) :: c1=0, c2=0, c3=0, c4=0       ! limits of beta*zeta for the forms of b_ij
  end type tersoff_param
  type :: tersoff_object
    logical :: used=.false.
    logical, allocatable :: is_type(:)       ! atom types that interact through tersoff
    type(tersoff_param), allocatable :: p(:,:,:)
  end type tersoff_object
  type(tersoff_object) :: Tersoff

  logical :: has_threebody=.false.
  real(dp), dimension(:,:), allocatable :: ThreeBody_rcut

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

  !============================================================================================================

  private :: pair_potential_object, bond_potential_object
  private :: ReadThreeBodyPotential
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
    PairPotential%pair_style=''
    allocate(ThreeBody_rcut(ntypes,ntypes))
    ThreeBody_rcut=0._dp
    allocate(SW2_epsilon(ntypes,ntypes), SW2_sigma(ntypes,ntypes))
    SW2_epsilon=0._dp
    SW2_sigma=0._dp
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
    
    !** the pair potentials; the section can be left out if all interactions are in
    !** "Three-body potential"
    tag="Pair potential"
    call jCore%get(p0,tag,p1,is_found)
    n_entries=0
    if(is_found)call jCore%info(p1,n_children=n_entries)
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

    tag="Three-body potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=n_entries)
      do i=1,n_entries
        call jCore%get_child(p1,i,p2)
        call ReadThreeBodyPotential(jCore,p2)
      end do
      call FinishThreeBody
    end if
    if(.not. has_threebody .and. .not. any(PairPotential%pair_type_idx /= 0))then
      write(error_unit,'(2a)')'no "Pair potential" and no "Three-body potential" in ',trim(forcefield_file)
      stop
    end if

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
  !** One entry of "Three-body potential": {"style": "sw3" or "tersoff", "Elements": [three
  !** atom-type names, the central atom first], parameters}.
  subroutine ReadThreeBodyPotential(jCore,p)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer      :: p

    logical :: is_found
    character(len=:), allocatable :: style
    character(len=10), allocatable :: elem(:)
    integer :: t(3), k, atype
    real(dp) :: val
    type(tersoff_param) :: q

    call jCore%get(p,"style",style,is_found)
    if(.not. is_found)call stop_threebody('an entry has no "style"')
    call jCore%get(p,"Elements",elem,is_found)
    if(.not. is_found)call stop_threebody('an entry has no "Elements"')
    if(size(elem) /= 3)call stop_threebody('"Elements" must name three atom types')
    t=0
    do k=1,3
      do atype=1,NumberOfAtomTypes
        if(trim(Name(atype)) == trim(elem(k)))t(k)=atype
      end do
      if(t(k) == 0)call stop_threebody('unknown atom type in "Elements": '//trim(elem(k)))
    end do

    select case(trim(style))
    case ('sw3')
      !** three-body Stillinger-Weber term among atoms of one type. lambda is required;
      !** epsilon (kcal/mol) and sigma (A) default to those of the sw2 pair of that type
      if(t(2) /= t(1) .or. t(3) /= t(1))call stop_threebody('sw3: the three elements must be the same atom type')
      if(SW3%used)call stop_threebody('sw3: only one atom type can use it')
      SW3%used=.true.
      SW3%atype=t(1)
      call jCore%get(p,"lambda",val,is_found)
      if(.not. is_found)call stop_threebody('sw3: "lambda" is required')
      SW3%lambda=val
      SW3%epsilon=SW2_epsilon(t(1),t(1))
      SW3%sigma=SW2_sigma(t(1),t(1))
      call jCore%get(p,"epsilon",val,is_found)
      if(is_found)SW3%epsilon=val/TO_KCAL
      call jCore%get(p,"sigma",val,is_found)
      if(is_found)SW3%sigma=val
      if(SW3%sigma <= 0._dp)call stop_threebody( &
        'sw3: give "epsilon" and "sigma", or an sw2 entry for this atom type in "Pair potential"')
      SW3%rcut=SW_acut*SW3%sigma

    case ('tersoff')
      if(.not. Tersoff%used)then
        Tersoff%used=.true.
        allocate(Tersoff%is_type(NumberOfAtomTypes))
        Tersoff%is_type=.false.
        allocate(Tersoff%p(NumberOfAtomTypes,NumberOfAtomTypes,NumberOfAtomTypes))
      end if
      if(Tersoff%p(t(1),t(2),t(3))%set)call stop_threebody('tersoff: the triplet '// &
        trim(elem(1))//' '//trim(elem(2))//' '//trim(elem(3))//' is given twice')
      Tersoff%is_type(t)=.true.
      q%set=.true.
      call tersoff_get("m",val);         q%m=nint(val)
      if(abs(val-1._dp) > 1.e-6_dp .and. abs(val-3._dp) > 1.e-6_dp)call stop_threebody('tersoff: m must be 1 or 3')
      call tersoff_get("gamma",q%gamma)
      call tersoff_get("lambda3",q%lambda3)
      call tersoff_get("c",q%c)
      call tersoff_get("d",q%d)
      call tersoff_get("costheta0",q%costheta0)
      call tersoff_get("n",q%n)
      call tersoff_get("beta",q%beta)
      call tersoff_get("lambda2",q%lambda2)
      call tersoff_get("B",q%B)
      call tersoff_get("cutoff_R",q%Rc)
      call tersoff_get("cutoff_D",q%Dc)
      call tersoff_get("lambda1",q%lambda1)
      call tersoff_get("A",q%A)
      if(q%c < 0._dp .or. q%d < 0._dp .or. q%n < 0._dp .or. q%beta < 0._dp .or. q%lambda2 < 0._dp .or. &
         q%B < 0._dp .or. q%Rc < 0._dp .or. q%Dc < 0._dp .or. q%Dc > q%Rc .or. q%lambda1 < 0._dp .or. q%A < 0._dp) &
        call stop_threebody('tersoff: a parameter of '//trim(elem(1))//' '//trim(elem(2))//' '//trim(elem(3))// &
                            ' is out of range')
      q%A=q%A/TO_KCAL
      q%B=q%B/TO_KCAL
      q%cut=q%Rc+q%Dc
      q%cutsq=q%cut**2
      !** limits used by b_ij, as in LAMMPS
      if(q%n > 0._dp)then
        q%c1=(2._dp*q%n*1.e-16_dp)**(-1._dp/q%n)
        q%c2=(2._dp*q%n*1.e-8_dp)**(-1._dp/q%n)
        q%c3=1._dp/q%c2
        q%c4=1._dp/q%c1
      end if
      Tersoff%p(t(1),t(2),t(3))=q

    case default
      call stop_threebody('unknown style: '//trim(style))
    end select

  contains
    subroutine tersoff_get(key,value)
      character(len=*), intent(in) :: key
      real(dp), intent(out) :: value
      logical :: found
      call jCore%get(p,key,value,found)
      if(.not. found)call stop_threebody('tersoff: "'//key//'" is missing for '// &
        trim(elem(1))//' '//trim(elem(2))//' '//trim(elem(3)))
    end subroutine tersoff_get
  end subroutine ReadThreeBodyPotential

  subroutine stop_threebody(message)
    character(len=*), intent(in) :: message
    write(error_unit,'(2a)')'"Three-body potential": ',message
    stop
  end subroutine stop_threebody

  !** After all entries are read: checks and the table of list ranges
  subroutine FinishThreeBody
    integer :: i, j, k

    if(SW3%used)then
      ThreeBody_rcut(SW3%atype,SW3%atype)=SW3%rcut
      if(Tersoff%used)then
        if(Tersoff%is_type(SW3%atype))call stop_threebody('an atom type cannot use both sw3 and tersoff')
      end if
    end if
    if(Tersoff%used)then
      do i=1,NumberOfAtomTypes
        if(.not. Tersoff%is_type(i))cycle
        do j=1,NumberOfAtomTypes
          if(.not. Tersoff%is_type(j))cycle
          do k=1,NumberOfAtomTypes
            if(.not. Tersoff%is_type(k))cycle
            if(.not. Tersoff%p(i,j,k)%set)call stop_threebody('tersoff: no entry for the triplet '// &
              trim(Name(i))//' '//trim(Name(j))//' '//trim(Name(k)))
            !** r_ij is tested against the cutoff of (i,j,j), r_ik against that of (i,j,k)
            ThreeBody_rcut(i,k)=max(ThreeBody_rcut(i,k),Tersoff%p(i,j,k)%cut)
            ThreeBody_rcut(k,i)=max(ThreeBody_rcut(k,i),Tersoff%p(i,j,k)%cut)
          end do
        end do
      end do
    end if
    has_threebody=any(ThreeBody_rcut > 0._dp)
  end subroutine FinishThreeBody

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
      call jCore%get(p,"sigma",val,is_found)
      if(is_found)then
        SW2_sigma(pair(1),pair(2))=val
        SW2_sigma(pair(2),pair(1))=val
        call jCore%get(p,"epsilon",val,is_found)
      end if
      if(.not. is_found)then
        write(error_unit,'(a)')'pair_style sw2: "epsilon" and "sigma" are required'
        stop
      end if
      SW2_epsilon(pair(1),pair(2))=val/TO_KCAL
      SW2_epsilon(pair(2),pair(1))=val/TO_KCAL
      SW2_rcut_max=max(SW2_rcut_max,SW_acut*SW2_sigma(pair(1),pair(2)))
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
