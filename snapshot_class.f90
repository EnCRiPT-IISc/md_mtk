submodule(mtk_class) snapshot_class
  implicit none

contains
  module subroutine init_snapshot(mtk,snapshot)
    class(mtk_object), intent(in) :: mtk
    type(mtk_snapshot), intent(out) :: snapshot

    !** allocate arrays
    snapshot%AtomId=mtk%AtomId
    snapshot%rx=mtk%rx
    snapshot%ry=mtk%ry
    snapshot%rz=mtk%rz
    snapshot%ax=mtk%ax
    snapshot%ay=mtk%ay
    snapshot%az=mtk%az
  end subroutine init_snapshot

  module subroutine save_snapshot(mtk,snapshot)
    class(mtk_object), intent(in) :: mtk
    type(mtk_snapshot), intent(inout) :: snapshot

    integer :: nlocal

    nlocal=mtk%nlocal
    snapshot%nlocal=nlocal
    snapshot%AtomId(1:nlocal)=mtk%AtomId(1:nlocal)
    snapshot%rx(1:nlocal)=mtk%rx(1:nlocal)
    snapshot%ry(1:nlocal)=mtk%ry(1:nlocal)
    snapshot%rz(1:nlocal)=mtk%rz(1:nlocal)

    snapshot%ax=mtk%ax
    snapshot%ay=mtk%ay
    snapshot%az=mtk%az
    snapshot%ePot=mtk%ePot

  end subroutine save_snapshot

  module subroutine restore_snapshot(mtk,snapshot)
    class(mtk_object), intent(inout) :: mtk
    type(mtk_snapshot), intent(in) :: snapshot

    integer :: nlocal

    nlocal=snapshot%nlocal
    mtk%nlocal=nlocal
    mtk%AtomId(1:nlocal)=snapshot%AtomId(1:nlocal)
    mtk%rx(1:nlocal)=snapshot%rx(1:nlocal)
    mtk%ry(1:nlocal)=snapshot%ry(1:nlocal)
    mtk%rz(1:nlocal)=snapshot%rz(1:nlocal)

    mtk%ax=snapshot%ax
    mtk%ay=snapshot%ay
    mtk%az=snapshot%az
    mtk%ePot=snapshot%ePot

    call mtk%ghost_exchange
    call mtk%build_atom_index_map
    call build_rigid_local(mtk)
    call nlist%create(mtk)

  end subroutine restore_snapshot

end submodule snapshot_class
