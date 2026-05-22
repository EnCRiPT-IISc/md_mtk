# fillbrick refactor: replacing MPI_Allgatherv in SPME

## Goal

Replace `MPI_Iallgatherv` of `Qinv_full` (880 KB global collective) with a
nearest-neighbour 6-face grid ghost exchange (fillbrick), matching LAMMPS PPPM.
Expected benefit: ~2.6–2.8× speedup at 4 ranks vs current 2.13×; dominant at 16+ ranks.

## The three pieces

### 1. fft2brick remap (the hard part)

FFTW-MPI divides z-planes across all ranks linearly (`local_0_start`, `local_n0`).
The spatial Cartesian domain (set by `mpi_dims_create`) is 3D and generally won't
align — e.g. 4 ranks with `dims=[2,2,1]` gives all 4 ranks the same z-extent but
different xy-subsets, while FFTW-MPI gives each a Kf/4 z-slab.

Two paths:
- **General `remap3d`** (what LAMMPS implements): ~200-300 lines of P2P alltoall
  redistribution machinery. Non-trivial.
- **Force 1D z-only decomposition** (`dims=[1,1,nprocs]`): FFTW-MPI z-slabs align
  exactly with spatial z-slabs. No remap needed. Requires changing `setup_mpi_domain`
  and `mpi_dims_create` to always produce a 1D z layout.

### 2. Grid ghost exchange — fillbrick (~100 lines, moderate)

After the remap, each rank has its local brick of `Qinv`. It needs `order-1 = 3`
planes from each face neighbour. Structurally the same as `ghost_exchange` /
`ghost_update` in `mpi_domain.f90`, but for a grid instead of atoms.
~80-120 new lines.

### 3. Force interpolation reindexing (~30-50 lines changed)

Currently `Qinv_full(ix,iy,iz)` with global indices (forces.f90:1088).
Changes to `Qinv_brick(ix-ix_lo+1+ng, iy-iy_lo+1+ng, iz-iz_lo+1+ng)` with
local indices + ghost offset `ng=3`. Straightforward but needs careful mod-wrapping
for atoms near domain boundaries.

## Effort estimate

| Component | Effort |
|-----------|--------|
| 1D z-only spatial decomp (eliminates remap) | ~1 day |
| Grid ghost exchange | ~1-2 days |
| Force interpolation reindexing | ~half day |
| **General 3D remap** (alternative to 1D simplification) | ~1 week |

## Recommended path

Constrain to **1D z decomposition** by changing `mpi_dims_create` to use
`[1, 1, nprocs]`, eliminating the remap entirely. Then add the grid ghost exchange
and reindex force interpolation.

Net: ~200-250 new/changed lines across `forces.f90` and `mpi_domain.f90`, ~3-4 days.

Downside: pair-force parallelism also becomes 1D in z, reducing ghost-exchange
efficiency for atoms at higher rank counts. Acceptable at ~3000 atoms.

## Data volume comparison (Kf=38, order=4, 4 ranks)

| Method | Data/rank | Sync scope |
|--------|-----------|------------|
| Current `MPI_Iallgatherv` | 880 KB recv | global barrier |
| fillbrick ghost exchange | ~138 KB total | 6 nearest neighbours only |
