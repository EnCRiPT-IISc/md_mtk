submodule(mtk_class) snapshot_class
  !*************************************************************************************
  !** Snapshot of the configuration, for hybrid Monte Carlo: save_snapshot before a     **
  !** trial trajectory, restore_snapshot if the trial is rejected.                      **
  !**                                                                                   **
  !** A snapshot holds, for the local atoms of each rank: IDs, positions, all six       **
  !** acceleration columns, the potential energies and the displacement since the last  **
  !** neighbor-list build, and the box length. Velocities are not saved: the caller draws new ones after    **
  !** every trial (generate_velocities, constrain_velocities, scatter_velocities).      **
  !** Ghost atoms and neighbor lists are rebuilt on restore.                            **
  !*************************************************************************************
  implicit none

contains
  !** Allocates the snapshot arrays with the sizes of the object's arrays
  module subroutine init_snapshot(mtk,snapshot)
    class(mtk_object), intent(in) :: mtk
    type(mtk_snapshot), intent(out) :: snapshot

    snapshot%nlocal=0
    snapshot%ePot=0._dp
    snapshot%box=mtk%box
    snapshot%AtomId=mtk%AtomId
    snapshot%rx=mtk%rx
    snapshot%ry=mtk%ry
    snapshot%rz=mtk%rz
    snapshot%ax=mtk%ax
    snapshot%ay=mtk%ay
    snapshot%az=mtk%az
    snapshot%dx=nlist%dx
    snapshot%dy=nlist%dy
    snapshot%dz=nlist%dz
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
    snapshot%box=mtk%box

    snapshot%dx(1:nlocal)=nlist%dx(1:nlocal)
    snapshot%dy(1:nlocal)=nlist%dy(1:nlocal)
    snapshot%dz(1:nlocal)=nlist%dz(1:nlocal)

  end subroutine save_snapshot

  module subroutine restore_snapshot(mtk,snapshot)
    class(mtk_object), intent(inout) :: mtk
    type(mtk_snapshot), intent(in) :: snapshot

    integer :: nlocal

    !** back to the box of the saved configuration, if it was changed since (set_box
    !** returns at once otherwise): the saved atoms lie in the sub-domains of that box
    call mtk%set_box(snapshot%box)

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

    !** The saved atoms keep their saved owners (no migration, so that the saved
    !** accelerations stay aligned with the atoms); ghosts and lists are rebuilt.
    call mtk%ghost_exchange
    call mtk%build_atom_index_map
    call mtk%build_rigid_local
    call nlist%create(mtk)

    !** nlist%create has zeroed the displacement counters, but the saved atoms had
    !** already moved since they were last inside their owner's sub-domain. Put the
    !** saved counters back, so that the next rebuild (and migration) comes when it
    !** would have come without the restore. Otherwise an atom could drift up to a
    !** full skin from its sub-domain: pairs near the cutoff could be missed and the
    !** SPME brick margin exceeded.
    nlist%dx(1:nlocal)=snapshot%dx(1:nlocal)
    nlist%dy(1:nlocal)=snapshot%dy(1:nlocal)
    nlist%dz(1:nlocal)=snapshot%dz(1:nlocal)

  end subroutine restore_snapshot

end submodule snapshot_class
