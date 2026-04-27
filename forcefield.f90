module forcefield
  use json_module, only: json_file, json_core, json_value
  use consts, only: pr, dp, AVOGADRO_NUMBER, UNIT_ENERGY, K_COULOMB, PI, lstrlen
  use utils, only: InputFileError
  implicit none
  private

  character(len=:), dimension(:), allocatable :: Name
  real(pr), dimension(:), allocatable :: Mass, Charge, MassInv

  !============================================================================================================
  !** Forcefield 
  type :: PotentialModelInfo
    character(len=:), allocatable  :: style
    integer                        :: number
    real(pr), dimension(10)        :: arg=0._pr
    integer, dimension(5)          :: iarg=0._pr
  end type PotentialModelInfo
  !============================================================================================================
  
  !** non bonded interaction
  integer :: NumberOfAtomTypes
  type(PotentialModelInfo), dimension(:,:), allocatable :: PairPotential

  !** bonded interaction
  type :: BondedInteractions
    type(PotentialModelInfo) :: Potential
    integer :: Total=0
    integer, dimension(:,:), allocatable :: AtomNumber
  end type BondedInteractions
  type(BondedInteractions), dimension(:), allocatable :: Bond, Angle, Dihedral, Improper

  public :: Name, Mass, Charge, MassInv
  public :: PairPotential, Bond, Angle, Dihedral, Improper
  public :: ReadForcefield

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
    integer, dimension(:), allocatable :: pair
    integer :: atm

    call json%initialize(case_sensitive_keys=.false.)
    call json%load_file(trim(forcefield_file))
    call json%get_core(jCore)
    call json%get(p0)

    tag="Atom type"
    call jCore%get(p0,tag,p1,is_found)
    if(.not. is_found)call InputFileError(tag,forcefield_file)
    call jCore%info(p1,n_children=NumberOfAtomTypes)
    allocate(character(len=10) :: Name(NumberOfAtomTypes))
    allocate(Mass(NumberOfAtomTypes), &
             MassInv(NumberOfAtomTypes), &
             Charge(NumberOfAtomTypes), &
             PairPotential(NumberOfAtomTypes,NumberOfAtomTypes))
    do atm=1,NumberOfAtomTypes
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
      call jCore%get(p2,tag,pair,is_found)
      if(.not. is_found)call InputFileError(tag,forcefield_file)

      call ReadPairPotential(jCore,p2,PairPotential(pair(1),pair(2)),pair)

      PairPotential(pair(2),pair(1))%style=PairPotential(pair(1),pair(2))%style
      PairPotential(pair(2),pair(1))%number=PairPotential(pair(1),pair(2))%number
      PairPotential(pair(2),pair(1))%arg=PairPotential(pair(1),pair(2))%arg
      PairPotential(pair(2),pair(1))%iarg=PairPotential(pair(1),pair(2))%iarg
    end do

    tag="Bond potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(Bond(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='bond_style'
        call jCore%get(p2,tag,Bond(i)%Potential%style,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        call ReadBondPotential(jCore,p2,Bond(i)%Potential)
      end do
    end if

    tag="Angle potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(Angle(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='angle_style'
        call jCore%get(p2,tag,Angle(i)%Potential%style,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        call ReadAnglePotential(jCore,p2,Angle(i)%Potential)
      end do
    end if

    call json%destroy()

    tag="Dihedral potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(Dihedral(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='dihedral_style'
        call jCore%get(p2,tag,Dihedral(i)%Potential%style,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        call ReadDihedralPotential(jCore,p2,Dihedral(i)%Potential)
      end do
    end if

    tag="Improper potential"
    call jCore%get(p0,tag,p1,is_found)
    if(is_found)then
      call jCore%info(p1,n_children=ntypes)
      allocate(Improper(ntypes))
      do i=1,ntypes
        call jCore%get_child(p1,i,p2)

        tag='improper_style'
        call jCore%get(p2,tag,Improper(i)%Potential%style,is_found)
        if(.not. is_found)call InputFileError(tag,forcefield_file)
        call ReadImproperPotential(jCore,p2,Improper(i)%Potential)
      end do
    end if


    call json%destroy()

  end subroutine ReadForcefield

  !=============================================================================
  subroutine ReadPairPotential(jCore,p,PairPotential,pair)
    type(json_core), intent(inout)           :: jCore
    type(json_value), pointer                :: p
    type(PotentialModelInfo), intent(inout)  :: PairPotential
    integer, dimension(2), intent(in)        :: pair

    logical :: is_found
    real(Kind=pr)   :: sigma,epsilon
    real(Kind=pr)   :: A, rho, C

    call jCore%get(p,"sigma",sigma,is_found)
    call jCore%get(p,"epsilon",epsilon,is_found)
    PairPotential%arg(1)=sigma
    PairPotential%arg(2)=(epsilon*4184._pr/AVOGADRO_NUMBER)/UNIT_ENERGY
    PairPotential%arg(3)=sigma**2
    PairPotential%arg(4)=K_COULOMB*Charge(pair(1))*Charge(pair(2))

  end subroutine ReadPairPotential

  !=============================================================================================================
  subroutine ReadBondPotential(jCore,p,BondPotential)
    type(json_core), intent(inout) :: jCore
    type(json_value), pointer :: p
    type(PotentialModelInfo), intent(inout) :: BondPotential

    logical :: is_found

    select case (trim(BondPotential%style))
    case ('rigid')
      call jCore%get(p,'r0',BondPotential%arg(1),is_found)
    case ('harmonic')
      call jCore%get(p,'r0',BondPotential%arg(1),is_found)
      call jCore%get(p,'k',BondPotential%arg(2),is_found)
      BondPotential%arg(2)=(BondPotential%arg(2)*4184._pr/AVOGADRO_NUMBER)/UNIT_ENERGY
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
    type(PotentialModelInfo), intent(inout) :: AnglePotential

    logical :: is_found

    select case (trim(AnglePotential%style))
    case ('rigid')
      call jCore%get(p,'theta0',AnglePotential%arg(1),is_found)
      call jCore%get(p,'r0',AnglePotential%arg(2),is_found)
    case ('harmonic')
      call jCore%get(p,'theta0',AnglePotential%arg(1),is_found)
      call jCore%get(p,'k',AnglePotential%arg(2),is_found)
      AnglePotential%arg(1)=AnglePotential%arg(1)*PI/180._pr
      AnglePotential%arg(2)=(AnglePotential%arg(2)*4184._pr/AVOGADRO_NUMBER)/UNIT_ENERGY
    case ('cosine/squared')
      call jCore%get(p,'theta0',AnglePotential%arg(1),is_found)
      call jCore%get(p,'k',AnglePotential%arg(2),is_found)
      AnglePotential%arg(1)=cos(AnglePotential%arg(1)*PI/180._pr)
      AnglePotential%arg(2)=(AnglePotential%arg(2)*4184._pr/AVOGADRO_NUMBER)/UNIT_ENERGY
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
    type(PotentialModelInfo), intent(inout) :: DihedralPotential

    logical :: is_found

    select case (trim(DihedralPotential%style))
    case ('opls')
      call jCore%get(p,'K1',DihedralPotential%arg(1),is_found)
      call jCore%get(p,'K2',DihedralPotential%arg(2),is_found)
      call jCore%get(p,'K3',DihedralPotential%arg(3),is_found)
      call jCore%get(p,'K3',DihedralPotential%arg(4),is_found)
      DihedralPotential%arg(1:4)=(DihedralPotential%arg(1:4)*4184._pr/AVOGADRO_NUMBER)/UNIT_ENERGY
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
    type(PotentialModelInfo), intent(inout) :: ImproperPotential

    logical :: is_found

    select case (trim(ImproperPotential%style))
    case ('cvff_2')
      call jCore%get(p,'K',ImproperPotential%arg(1),is_found)
      call jCore%get(p,'d',ImproperPotential%iarg(1),is_found)
      ImproperPotential%arg(1)=(ImproperPotential%arg(1)*4184._PR/AVOGADRO_NUMBER)/UNIT_ENERGY
    case ('distance')
      call jCore%get(p,'K2',ImproperPotential%arg(1),is_found)
      call jCore%get(p,'K4',ImproperPotential%arg(2),is_found)
      ImproperPotential%arg(1)=(ImproperPotential%arg(1)*4184._PR/AVOGADRO_NUMBER)/UNIT_ENERGY
      ImproperPotential%arg(2)=(ImproperPotential%arg(2)*4184._PR/AVOGADRO_NUMBER)/UNIT_ENERGY
    case Default
      write(0,'(2a,i5,4x,2a)')__FILE__,':',__LINE__, &
        'Unknown Improper Potential ',trim(ImproperPotential%style)
      stop
    end select
  end subroutine ReadImproperPotential

end module forcefield
