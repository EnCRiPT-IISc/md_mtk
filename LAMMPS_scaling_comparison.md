# LAMMPS PPPM vs md_mtk_mpi SPME: Scaling Comparison

## Observed scaling (Apple Silicon, 2000 steps, ~3000 atoms)

| Ranks | md_mtk_mpi | LAMMPS |
|-------|-----------|--------|
| 1     | 1.00×     | 1.00×  |
| 4     | 2.13×     | 3.19×  |

---

## Root cause of the gap: grid ghost exchange vs MPI_Allgatherv

After the inverse FFT, LAMMPS PPPM does **not** broadcast the full Kf³ electric field
grid to all ranks. Instead it uses a nearest-neighbor ghost exchange (`fillbrick`)
applied to the grid — the same pattern it uses for atom ghosts in real space.

```
LAMMPS:   6-face ghost exchange  →  O(Kf² × order)  per face
md_mtk:   MPI_Allgatherv         →  O(Kf³)           global collective
```

For Kf=38, order=4, 3 electric field components (Ex, Ey, Ez):

| Step | Operation | Data/rank | Sync scope |
|------|-----------|-----------|------------|
| Force interp setup | `MPI_Allgatherv(Qinv_full)` | **880 KB recv** | all-nprocs barrier |
| LAMMPS `fillbrick` | 6-face P2P ghost exchange | **~312 KB** | 6 nearest neighbours only |

LAMMPS communicates ~2.8× less data and avoids a global synchronisation barrier.
Each rank waits only for its 6 face neighbours, not all nprocs.

---

## Why LAMMPS can use a ghost exchange

LAMMPS PPPM operates throughout in a **domain-aligned "brick" coordinate system**:

1. **Charge spreading** — accumulates onto a local `density_brick` array (the domain's
   grid region only). A `brick2fft` point-to-point remap moves data to the FFT
   decomposition. No Kf³ global zeroing or reduction.

2. **Forward FFT** — LAMMPS's own `fft3d` wrapper uses 2D pencil decomposition
   internally; remapping is point-to-point, not all-to-all reduction.

3. **Backward FFT** — produces `vd{x,y,z}_brick` (E-field) on each rank's local grid
   region. A `fillbrick` ghost exchange populates the 3-plane-deep halo needed by
   atoms within the B-spline support of domain boundaries.

4. **Force interpolation** — reads only `v*_brick[local + 3 ghost planes]`.
   No full-grid array is ever needed.

Every LAMMPS grid communication step is O(Kf²) nearest-neighbour; ours is O(Kf³) global.

---

## Pair force contribution to the gap

On Apple Silicon, LAMMPS does not use AVX-512 or Intel-specific pair kernels.
Both codes run comparable NEON/scalar pair kernels. The pair force performance gap
is small; the scaling difference is dominated by the PPPM communication structure.

---

## What would close the gap in md_mtk_mpi

The MPI_Allgatherv is the root cause. The non-blocking Change B (MPI_Iallgatherv)
hides only ~22 µs of it (limited by the ~1000-pair intramolecular compute window).
To match LAMMPS the code would need:

1. **Align FFT z-slab with spatial z-domain** — ensure each rank's atoms fall
   primarily within its own FFTW-MPI z-slab after the inverse FFT.

2. **Replace MPI_Allgatherv with a 6-face grid ghost exchange** — after the backward
   FFT, communicate only the `order-1 = 3` Qinv z-planes needed by atoms within
   B-spline range of each domain boundary. Send/recv volume drops from 880 KB
   (global) to ~52 KB × 6 faces = 312 KB (local), and from a global collective
   to nearest-neighbour P2P.

This is equivalent to implementing LAMMPS's `fillbrick` pattern, and accounts for
the majority of the 3.19× vs 2.13× gap.

---

## Estimated improvement at higher rank counts (InfiniBand HDR100 cluster)

| Ranks | Current scaling | After fillbrick | Projected improvement |
|-------|-----------------|-----------------|-----------------------|
| 4     | 2.13×           | ~2.6–2.8×       | +0.5–0.7×             |
| 16    | ~3–4×           | ~6–8×           | significant           |
| 64    | limited by Allgatherv (~880 KB constant) | scales with domain | dominant |

At 16+ ranks the constant-cost Allgatherv becomes the dominant bottleneck;
the grid ghost exchange scales as O(Kf²/nprocs_z) and remains a minor fraction.
