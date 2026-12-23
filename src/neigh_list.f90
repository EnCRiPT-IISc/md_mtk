submodule(mtk_class) neigh_list
  use, intrinsic :: iso_fortran_env, only: error_unit
  use mpi_f08, only: MPI_Allreduce, MPI_LOGICAL, MPI_LOR
  use consts, only: PI
  use forcefield, only: PairPotential, PAIR_LJ, PAIR_LJ_MDF, PAIR_BUCK, PAIR_BUCK_MDF, PAIR_COUL, PAIR_SW2, &
    has_threebody, ThreeBody_rcut, NumberOfAtomTypes, SW2_sigma, SW_acut
  implicit none

contains

  module subroutine nlist_init(nlist,mtk)
    class(neighbor_list), intent(inout) :: nlist
    type(mtk_object), intent(inout) :: mtk

    integer :: max_buf, local_n
    real(pr) :: neigh_vol

    associate(rskin=>nlist%rskin, rskinsq=>nlist%rskinsq, neigh_skin=>nlist%neigh_skin, &
      cell=>nlist%cell, ncells=>nlist%ncells)

      rskin=mtk%rcut+mtk%neigh_skin
      rskinsq=rskin**2

      !** cell grid for the box length
      call nlist%set_cells(mtk)

      local_n=size(mtk%rx)
      allocate(nlist%ccell(local_n), nlist%cidx(local_n), &
               nlist%cx(local_n), nlist%cy(local_n), nlist%cz(local_n))

      neigh_vol=(4._pr/3._pr*PI*rskin**3)
      max_buf=2*int(mtk%density*neigh_vol)

      !** lj
      if(any(PairPotential%pair_style == 'lj'))then
        allocate(nlist%Total_lj(local_n), nlist%list_lj(max_buf,local_n))
        nlist%Total_lj=0
        nlist%list_lj=0
      end if
      !** lj/mdf
      if(any(PairPotential%pair_style == 'lj/mdf'))then
        allocate(nlist%Total_lj_mdf(local_n), nlist%list_lj_mdf(max_buf,local_n))
        nlist%Total_lj_mdf=0
        nlist%list_lj_mdf=0
      end if
      !** buck
      if(any(PairPotential%pair_style == 'buck'))then
        allocate(nlist%Total_buck(local_n), nlist%list_buck(max_buf,local_n))
        nlist%Total_buck=0
        nlist%list_buck=0
      end if
      !** buck/mdf
      if(any(PairPotential%pair_style == 'buck/mdf'))then
        allocate(nlist%Total_buck_mdf(local_n), nlist%list_buck_mdf(max_buf,local_n))
        nlist%Total_buck_mdf=0
        nlist%list_buck_mdf=0
      end if
      !** coul
      if(any(PairPotential%pair_style == 'coul'))then
        allocate(nlist%Total_coul(local_n), nlist%list_coul(max_buf,local_n))
        nlist%Total_coul=0
        nlist%list_coul=0
      end if
      !** sw2
      if(any(PairPotential%pair_style == 'sw2'))then
        allocate(nlist%Total_sw2(local_n), nlist%list_sw2(max_buf,local_n))
        nlist%Total_sw2=0
        nlist%list_sw2=0
      end if
      !** three-body styles: a full list (see nlist_create), so twice the room of the
      !** half lists
      if(has_threebody)then
        allocate(nlist%Total_3b(local_n), nlist%list_3b(2*max_buf,local_n))
        nlist%Total_3b=0
        nlist%list_3b=0
      end if

      allocate(nlist%dx(local_n), nlist%dy(local_n), nlist%dz(local_n))
      nlist%dx=nlist%neigh_skin
      nlist%dy=nlist%neigh_skin
      nlist%dz=nlist%neigh_skin

      call nlist%create(mtk)

    end associate

  end subroutine nlist_init

  !** Cell grid of the neighbor list for the present box length: the cells are at least
  !** rskin/2 wide and divide the box exactly. Called at start-up (after rskin is set)
  !** and when the box changes; the cell arrays are allocated again if the number of
  !** cells has changed. The lists themselves are not touched: call create afterwards.
  module subroutine nlist_set_cells(nlist,mtk)
    class(neighbor_list), intent(inout) :: nlist
    type(mtk_object), intent(in) :: mtk

    integer :: ncells_old

    ncells_old=-1
    if(allocated(nlist%cstart))ncells_old=nlist%ncells

    nlist%cell=nlist%rskin/2._pr
    nlist%ncells=int(mtk%box/nlist%cell)
    nlist%cell=mtk%box/real(nlist%ncells,pr)

    if(nlist%ncells /= ncells_old)then
      if(allocated(nlist%cstart))deallocate(nlist%cstart, nlist%cfill)
      !** cells -2..ncells+1 per dimension (two ghost layers on each side)
      allocate(nlist%cstart(0:(nlist%ncells+4)**3), nlist%cfill(0:(nlist%ncells+4)**3-1))
    end if
  end subroutine nlist_set_cells

  module subroutine nlist_create(nlist,mtk)
    class(neighbor_list), intent(inout) :: nlist
    type(mtk_object), intent(inout) :: mtk

    integer :: j, iy, iz, ixlo, ixhi
    integer :: inx, iny, inz
    integer :: atm, atm1, atm2
    integer :: nc, ncell_tot, c, row, ntot, id1, id2, ne, ptype, buf_3b, ierr
    real(pr) :: x1, y1, z1, lo, dmin, dz2, dyz2, xr, tol
    integer :: k_lj, k_lj_mdf, k_buck, k_buck_mdf, k_coul, k_sw2, k_3b
    real(pr) :: rxij, ryij, rzij, rijsq
    real(pr) :: r3bsq(NumberOfAtomTypes,NumberOfAtomTypes), rsw2sq(NumberOfAtomTypes,NumberOfAtomTypes)
    integer :: type1, type2
    logical :: has_lj, has_lj_mdf, has_buck, has_buck_mdf, has_coul, has_sw2

    !** compute style flags once — never change at runtime
    has_lj      = any(PairPotential%pair_style == 'lj')
    has_lj_mdf  = any(PairPotential%pair_style == 'lj/mdf')
    has_buck     = any(PairPotential%pair_style == 'buck')
    has_buck_mdf = any(PairPotential%pair_style == 'buck/mdf')
    has_coul     = any(PairPotential%pair_style == 'coul')
    has_sw2      = any(PairPotential%pair_style == 'sw2')

    associate( &
      cell         => nlist%cell,         ncells       => nlist%ncells,       &
      rskinsq      => nlist%rskinsq,                                           &
      cstart       => nlist%cstart,       cfill        => nlist%cfill,        &
      ccell        => nlist%ccell,        cidx         => nlist%cidx,         &
      cx => nlist%cx, cy => nlist%cy,     cz           => nlist%cz,           &
      nexcl        => nlist%nexcl,        excl         => nlist%excl,         &
      dx => nlist%dx, dy => nlist%dy,     dz           => nlist%dz,           &
      rx => mtk%rx,   ry => mtk%ry,       rz           => mtk%rz,             &
      AtomId       => mtk%AtomId,         AtomType     => mtk%AtomType,       &
      nlocal       => mtk%nlocal,         nghosts      => mtk%nghosts,        &
      boxh         => mtk%boxh)

      !** build cell list: counting sort of local+ghost atoms by cell. The sort is
      !** stable, so atoms inside a cell stay in index order (locals, then ghosts).
      nc=ncells+4
      ncell_tot=nc**3
      ntot=nlocal+nghosts
      cstart=0
      do atm=1,nlocal
        inx=max(0,min(floor((rx(atm)+boxh)/cell),ncells-1))
        iny=max(0,min(floor((ry(atm)+boxh)/cell),ncells-1))
        inz=max(0,min(floor((rz(atm)+boxh)/cell),ncells-1))
        c=(inx+2)+nc*((iny+2)+nc*(inz+2))
        ccell(atm)=c
        cstart(c+1)=cstart(c+1)+1
      end do
      do atm=nlocal+1,ntot
        inx=max(-2,min(floor((rx(atm)+boxh)/cell),ncells+1))
        iny=max(-2,min(floor((ry(atm)+boxh)/cell),ncells+1))
        inz=max(-2,min(floor((rz(atm)+boxh)/cell),ncells+1))
        c=(inx+2)+nc*((iny+2)+nc*(inz+2))
        ccell(atm)=c
        cstart(c+1)=cstart(c+1)+1
      end do
      do c=1,ncell_tot
        cstart(c)=cstart(c)+cstart(c-1)
      end do
      cfill=cstart(0:ncell_tot-1)
      do atm=1,ntot
        c=ccell(atm)
        cfill(c)=cfill(c)+1
        j=cfill(c)
        cidx(j)=atm
        cx(j)=rx(atm)
        cy(j)=ry(atm)
        cz(j)=rz(atm)
      end do

      !** build neighbor list (local atoms only)
      !** list_* entries beyond Total_*(atm) are stale and never read, so the
      !** lists are not zeroed here.
      !** A pair of two local atoms is listed once (atm2 > atm1). A pair of a local
      !** atom and a ghost is seen by two ranks (or twice by one rank that is its own
      !** neighbor), each time with the other atom as the ghost. It is listed only
      !** once, chosen from the global IDs so that both sides agree without
      !** communication: the atom with the smaller ID lists the pair if the sum of the
      !** IDs is even, the other one if it is odd. An atom and its own periodic image
      !** are told apart by position. The force on the ghost goes back to its owner
      !** in ghost_force_reverse.
      !** The three-body styles have a list of their own, list_3b, which is a full
      !** list: their terms need all the neighbors of the central atom. Every atom,
      !** local or ghost, within ThreeBody_rcut of the two types plus the skin is
      !** listed on the local atom. This is decided independently of the pair lists, so
      !** a pair of types can have a pair style and a three-body style.
      !** For each local atom the 5x5 rows of cells around it are scanned. A row whose
      !** cells are all further than rskin in y,z is skipped, and the x range of a row
      !** is cut to the cells the cutoff sphere can reach. Cells of a row are contiguous
      !** in the sorted arrays, so each row is one sweep. tol guards against rounding;
      !** the atom's own row and cell are always kept because binning clamps positions.
      tol=1.e-3_pr*cell
      !** an sw2 pair is listed up to its own cutoff (1.8 sigma of the pair) plus the skin
      rsw2sq=(real(SW_acut*SW2_sigma,pr)+mtk%neigh_skin)**2
      r3bsq=0._pr
      buf_3b=0
      if(has_threebody)then
        where(ThreeBody_rcut > 0._dp)r3bsq=(real(ThreeBody_rcut,pr)+mtk%neigh_skin)**2
        buf_3b=size(nlist%list_3b,1)
      end if
      do atm1=1,nlocal
        x1=rx(atm1); y1=ry(atm1); z1=rz(atm1)
        inx=max(0,min(floor((x1+boxh)/cell),ncells-1))
        iny=max(0,min(floor((y1+boxh)/cell),ncells-1))
        inz=max(0,min(floor((z1+boxh)/cell),ncells-1))
        id1=AtomId(atm1)
        ne=nexcl(id1)
        type1=AtomType(id1)   !** hoist: constant for entire inner loop

        k_lj=0; k_lj_mdf=0; k_buck=0; k_buck_mdf=0; k_coul=0; k_sw2=0; k_3b=0
        do iz=inz-2,inz+2
          dz2=0._pr
          if(iz /= inz)then
            lo=real(iz,pr)*cell-boxh
            dmin=max(0._pr,lo-z1-tol,z1-(lo+cell)-tol)
            dz2=dmin**2
            if(dz2 > rskinsq)cycle
          end if
          do iy=iny-2,iny+2
            dyz2=dz2
            if(iy /= iny)then
              lo=real(iy,pr)*cell-boxh
              dmin=max(0._pr,lo-y1-tol,y1-(lo+cell)-tol)
              dyz2=dz2+dmin**2
              if(dyz2 > rskinsq)cycle
            end if
            xr=sqrt(rskinsq-dyz2)+tol
            ixlo=min(inx,max(inx-2,floor((x1-xr+boxh)/cell)))
            ixhi=max(inx,min(inx+2,floor((x1+xr+boxh)/cell)))
            row=2+nc*((iy+2)+nc*(iz+2))
            do j=cstart(row+ixlo)+1,cstart(row+ixhi+1)
              atm2=cidx(j)
              if(atm2 <= atm1)then
                !** only the full list of the three-body styles takes pairs in both directions
                if(.not. has_threebody .or. atm2 == atm1)cycle
              end if
              rxij=x1-cx(j)
              ryij=y1-cy(j)
              rzij=z1-cz(j)
              rijsq=rxij**2+ryij**2+rzij**2
              if(rijsq < rskinsq)then
                !** skip bonded partners (1-2, 1-3, 1-4) of atm1
                if(ne > 0)then
                  if(any(excl(1:ne,id1) == AtomId(atm2)))cycle
                end if
                id2=AtomId(atm2)
                type2=AtomType(id2)
                if(rijsq < r3bsq(type1,type2))then
                  k_3b=k_3b+1
                  if(k_3b > buf_3b)then
                    write(error_unit,'(a,i0,a)')' neighbor list: more than ',buf_3b, &
                      ' three-body neighbors of one atom (density much higher than at the start ?)'
                    call MPI_Abort(CART_COMM,1,ierr)
                  end if
                  nlist%list_3b(k_3b,atm1)=atm2
                end if
                ptype=PairPotential%pair_type_idx(type1,type2)
                if(ptype == 0)cycle
                if(atm2 < atm1)cycle
                if(atm2 > nlocal)then
                  if(id1 /= id2)then
                    if((id1 < id2) .neqv. (iand(id1+id2,1) == 0))cycle
                  else if(rzij /= 0._pr)then
                    if(rzij > 0._pr)cycle
                  else if(ryij /= 0._pr)then
                    if(ryij > 0._pr)cycle
                  else
                    if(rxij > 0._pr)cycle
                  end if
                end if
                select case (ptype)
                case (PAIR_LJ)
                  k_lj=k_lj+1
                  nlist%list_lj(k_lj,atm1)=atm2
                case (PAIR_LJ_MDF)
                  k_lj_mdf=k_lj_mdf+1
                  nlist%list_lj_mdf(k_lj_mdf,atm1)=atm2
                case (PAIR_BUCK)
                  k_buck=k_buck+1
                  nlist%list_buck(k_buck,atm1)=atm2
                case (PAIR_BUCK_MDF)
                  k_buck_mdf=k_buck_mdf+1
                  nlist%list_buck_mdf(k_buck_mdf,atm1)=atm2
                case (PAIR_COUL)
                  k_coul=k_coul+1
                  nlist%list_coul(k_coul,atm1)=atm2
                case (PAIR_SW2)
                  if(rijsq < rsw2sq(type1,type2))then
                    k_sw2=k_sw2+1
                    nlist%list_sw2(k_sw2,atm1)=atm2
                  end if
                end select
              end if
            end do
          end do
        end do
        if(has_lj)      nlist%Total_lj(atm1)=k_lj
        if(has_lj_mdf)  nlist%Total_lj_mdf(atm1)=k_lj_mdf
        if(has_buck)    nlist%Total_buck(atm1)=k_buck
        if(has_buck_mdf)nlist%Total_buck_mdf(atm1)=k_buck_mdf
        if(has_coul)    nlist%Total_coul(atm1)=k_coul
        if(has_sw2)     nlist%Total_sw2(atm1)=k_sw2
        if(has_threebody)nlist%Total_3b(atm1)=k_3b
        dx(atm1)=0._pr
        dy(atm1)=0._pr
        dz(atm1)=0._pr
      end do

    end associate

  end subroutine nlist_create

  module subroutine nlist_update(nlist,mtk)
    class(neighbor_list), intent(inout) :: nlist
    type(mtk_object), intent(inout) :: mtk

    integer :: atm, ierr
    logical :: rebuild, rebuild_any

    rebuild=.false.
    do atm=1,mtk%nlocal
      if((nlist%dx(atm)**2+nlist%dy(atm)**2+nlist%dz(atm)**2) > (0.5_pr*mtk%neigh_skin)**2)then
        rebuild=.true.
        exit
      end if
    end do

    call mpi_allreduce(rebuild, rebuild_any, 1, MPI_LOGICAL, MPI_LOR, CART_COMM, ierr)
    if(rebuild_any)then
      call mtk%migrate_particles
      call mtk%ghost_exchange
      call mtk%build_atom_index_map
      call mtk%build_rigid_local
      call mtk%check_bonded_ghosts
      call nlist%create(mtk)
    else
      call mtk%ghost_update
    end if

  end subroutine nlist_update

end submodule neigh_list
