submodule(mtk_class) neigh_list
  use mpi
  use consts, only: PI
  use forcefield, only: PairPotential, PAIR_LJ, PAIR_LJ_MDF, PAIR_BUCK, PAIR_BUCK_MDF, PAIR_COUL, PAIR_SW2, PAIR_MW
  implicit none

contains

  module subroutine nlist_init(nlist,mtk)
    class(neighbor_list), intent(inout) :: nlist
    type(mtk_object), intent(inout) :: mtk

    integer :: max_buf, local_n
    real(pr) :: neigh_vol, cell_vol

    associate(rskin=>nlist%rskin, rskinsq=>nlist%rskinsq, neigh_skin=>nlist%neigh_skin, &
      cell=>nlist%cell, ncells=>nlist%ncells)

      rskin=mtk%rcut+mtk%neigh_skin
      rskinsq=rskin**2

      cell=rskin/2._pr
      ncells=int(mtk%box/cell)
      cell=mtk%box/real(ncells,pr)

      cell_vol=cell**3
      max_buf=2*(mtk%density*cell_vol)
      allocate(nlist%clist(max_buf,-2:ncells+1,-2:ncells+1,-2:ncells+1), &
                 nlist%clist_total(-2:ncells+1,-2:ncells+1,-2:ncells+1))

      neigh_vol=(4._pr/3._pr*PI*rskin**3)
      max_buf=2*int(mtk%density*neigh_vol)
      local_n=size(mtk%rx)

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
      !** mw
      if(any(PairPotential%pair_style == 'mw'))then
        allocate(nlist%Total_mw(local_n), nlist%list_mw(max_buf,local_n))
        nlist%Total_mw=0
        nlist%list_mw=0
      end if

      allocate(nlist%dx(local_n), nlist%dy(local_n), nlist%dz(local_n))
      nlist%dx=nlist%neigh_skin
      nlist%dy=nlist%neigh_skin
      nlist%dz=nlist%neigh_skin

      call nlist%create(mtk)

    end associate

  end subroutine nlist_init

  module subroutine nlist_create(nlist,mtk)
    class(neighbor_list), intent(inout) :: nlist
    type(mtk_object), intent(inout) :: mtk

    integer :: i, ix, iy, iz
    integer :: inx, iny, inz
    integer :: atm, atm1, atm2
    integer :: k_lj, k_lj_mdf, k_buck, k_buck_mdf, k_coul, k_sw2, k_mw
    real(pr) :: rxij, ryij, rzij, rijsq
    integer :: type1, type2
    logical :: has_lj, has_lj_mdf, has_buck, has_buck_mdf, has_coul, has_sw2, has_mw

    !** compute style flags once — never change at runtime
    has_lj      = any(PairPotential%pair_style == 'lj')
    has_lj_mdf  = any(PairPotential%pair_style == 'lj/mdf')
    has_buck     = any(PairPotential%pair_style == 'buck')
    has_buck_mdf = any(PairPotential%pair_style == 'buck/mdf')
    has_coul     = any(PairPotential%pair_style == 'coul')
    has_sw2      = any(PairPotential%pair_style == 'sw2')
    has_mw       = any(PairPotential%pair_style == 'mw')

    associate( &
      cell         => nlist%cell,         ncells       => nlist%ncells,       &
      rskinsq      => nlist%rskinsq,                                           &
      clist        => nlist%clist,        clist_total  => nlist%clist_total,  &
      special_bond => nlist%special_bond,                                      &
      dx => nlist%dx, dy => nlist%dy,     dz           => nlist%dz,           &
      rx => mtk%rx,   ry => mtk%ry,       rz           => mtk%rz,             &
      AtomId       => mtk%AtomId,         AtomType     => mtk%AtomType,       &
      nlocal       => mtk%nlocal,         nghosts      => mtk%nghosts,        &
      boxh         => mtk%boxh)

      !** build cell list
      clist_total=0
      do atm=1,nlocal
        inx=max(0,min(floor((rx(atm)+boxh)/cell),ncells-1))
        iny=max(0,min(floor((ry(atm)+boxh)/cell),ncells-1))
        inz=max(0,min(floor((rz(atm)+boxh)/cell),ncells-1))
        clist_total(inx,iny,inz)=clist_total(inx,iny,inz)+1
        clist(clist_total(inx,iny,inz),inx,iny,inz)=atm
      end do
      do atm=nlocal+1,nlocal+nghosts
        inx=max(-2,min(floor((rx(atm)+boxh)/cell),ncells+1))
        iny=max(-2,min(floor((ry(atm)+boxh)/cell),ncells+1))
        inz=max(-2,min(floor((rz(atm)+boxh)/cell),ncells+1))
        clist_total(inx,iny,inz)=clist_total(inx,iny,inz)+1
        clist(clist_total(inx,iny,inz),inx,iny,inz)=atm
      end do

      !** build neighbor list (local atoms only)
      if(has_lj)      nlist%list_lj=0
      if(has_lj_mdf)  nlist%list_lj_mdf=0
      if(has_buck)    nlist%list_buck=0
      if(has_buck_mdf)nlist%list_buck_mdf=0
      if(has_coul)    nlist%list_coul=0
      if(has_sw2)     nlist%list_sw2=0
      if(has_mw)      nlist%list_mw=0
      do atm1=1,nlocal
        inx=max(0,min(floor((rx(atm1)+boxh)/cell),ncells-1))
        iny=max(0,min(floor((ry(atm1)+boxh)/cell),ncells-1))
        inz=max(0,min(floor((rz(atm1)+boxh)/cell),ncells-1))
        type1=AtomType(AtomId(atm1))   !** hoist: constant for entire inner loop

        k_lj=0; k_lj_mdf=0; k_buck=0; k_buck_mdf=0; k_coul=0; k_sw2=0; k_mw=0;
        do iz=inz-2,inz+2
          do iy=iny-2,iny+2
            do ix=inx-2,inx+2
              do i=1,clist_total(ix,iy,iz)
                atm2=clist(i,ix,iy,iz)
                if(atm2 <= atm1)cycle
                if(special_bond(AtomId(atm1),AtomId(atm2)))cycle
                rxij=rx(atm1)-rx(atm2)
                ryij=ry(atm1)-ry(atm2)
                rzij=rz(atm1)-rz(atm2)
                rijsq=rxij**2+ryij**2+rzij**2
                if(rijsq < rskinsq)then
                  type2=AtomType(AtomId(atm2))
                  select case (PairPotential%pair_type_idx(type1,type2))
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
                    k_sw2=k_sw2+1
                    nlist%list_sw2(k_sw2,atm1)=atm2
                  case (PAIR_MW)
                    k_mw=k_mw+1
                    nlist%list_mw(k_mw,atm1)=atm2
                  end select
                end if
              end do
            end do
          end do
        end do
        if(has_lj)      nlist%Total_lj(atm1)=k_lj
        if(has_lj_mdf)  nlist%Total_lj_mdf(atm1)=k_lj_mdf
        if(has_buck)    nlist%Total_buck(atm1)=k_buck
        if(has_buck_mdf)nlist%Total_buck_mdf(atm1)=k_buck_mdf
        if(has_coul)    nlist%Total_coul(atm1)=k_coul
        if(has_sw2)     nlist%Total_sw2(atm1)=k_sw2
        if(has_mw)      nlist%Total_mw(atm1)=k_mw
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
      if((nlist%dx(atm)**2+nlist%dy(atm)**2+nlist%dz(atm)**2) > 0.5_pr*mtk%neigh_skin)then
        rebuild=.true.
        exit
      end if
    end do

    call mpi_allreduce(rebuild, rebuild_any, 1, MPI_LOGICAL, MPI_LOR, CART_COMM, ierr)
    if(rebuild_any)then
      call mtk%migrate_particles
      call mtk%ghost_exchange
      call mtk%build_atom_index_map
      call nlist%create(mtk)
    else
      call ghost_update(mtk)
    end if

  end subroutine nlist_update

end submodule neigh_list
