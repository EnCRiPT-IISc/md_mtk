# Plan: multi-hop atom ghosts, then targeted SPME grid transfer

Supersedes an earlier 1D z-only "fillbrick" proposal (document since removed). The 3D Cartesian
atom decomposition and the FFTW-MPI z-slab FFT are both kept.

## Why

1. **Rank-count restriction.** `setup_mpi_domain` aborts when any sub-domain is not wider
   than `rskin = rcut + neigh_skin` (11 Å), because atom ghost exchange reaches only the
   nearest neighbour. With the 39.8 Å box, any layout with 4 or more domains along one
   axis aborts (5, 7, 10, 16, 24 ranks, ...).
2. **Full-grid collectives in SPME.** Every step, each rank
   - zeroes and sends a `Kf³` complex buffer through `MPI_Alltoallv` (charge spreading), and
   - receives the full `Kf³` complex grid through `MPI_Iallgatherv` (`Qinv_full`).
   Both cost `16·Kf³` bytes per rank per step regardless of rank count: 1.02 MB at Kf = 40,
   16 MB at Kf = 100.

The two steps are independent. Step 1 touches only `mpi_domain.f90`; step 2 touches
`forces.f90` plus two small declarations. Each is verified on its own.

## Step 1: multi-hop atom ghost exchange (`mpi_domain.f90`)

### Design

- `nhop(d) = ceiling(rskin / width(d))` hops per dimension, computed in `setup_mpi_domain`.
  `nhop = 1` reproduces the current behaviour exactly.
- Replace the abort on `width <= rskin` with an abort on `width <= neigh_skin`
  (migration still moves an atom at most one domain per rebuild).
- `ghost_exchange`, per dimension `d`:
  - hop 1: scan all atoms present at the start of the dimension (locals plus ghosts from
    earlier dimensions), as now.
  - hop h > 1: scan only the ghosts received in hop h-1. Those received from the high
    side with `coord < domlo(d) + rskin` are forwarded to the low neighbour; those
    received from the low side with `coord > domhi(d) - rskin` are forwarded to the high
    neighbour. Periodic wrap offsets are applied on every send, as now.
- Saved metadata gains a hop index: `ns_lo_sv`, `ns_hi_sv`, `nr_lo_sv`, `nr_hi_sv`,
  `recv_lo_slot`, `recv_hi_slot` become `(nhop_max, 3)`. The send-index lists `idx_lo`,
  `idx_hi` stay one list per dimension, concatenated over hops (`max_buf*nhop_max` long).
- `ghost_update` replays the same hop loop; hops must run in order because hop h forwards
  positions received in hop h-1.
- `migrate_particles`, the cell list, the pair kernels and the bonded code are unchanged.
- Remove the unused `ghost_d3_req`.

### Verification

- 4 ranks (2×2×1, `nhop = 1` everywhere): `sim.log` identical to the pre-change run.
- 16 ranks (4×2×2, `nhop = 2` in x) and 5 ranks (5×1×1): step-0 energy within
  0.02 kcal/mol of the 4-rank value; total energy conserved over 2000 steps to the same
  level as the 4-rank run.

## Step 2: targeted SPME grid transfer (`forces.f90`)

### Design

Each rank keeps a real-valued **brick** of the grid covering what its own atoms touch,
and exchanges only the brick/slab overlaps with the FFT owners.

- **Brick extent.** Per dimension, in unwrapped grid indices measured from r = 0
  (the existing grid origin is kept):
  - `glo = floor(Kf*(domlo - margin)/box) - 3`, `ghi = floor(Kf*(domhi + margin)/box)`
  - `n = min(ghi - glo + 1, Kf)`; a brick that would exceed the box is the full periodic
    range.
  - `margin = sqrt(0.5*neigh_skin) + 0.5*box/Kf`: the drift allowed by the rebuild test in
    `nlist_update`, plus half a grid spacing. The 3 extra planes below are the 4th-order
    B-spline stencil, which reaches `floor(u)-3 .. floor(u)`.
  - Brick-local index of global plane `g`: `modulo(g - glo, Kf) + 1`.
- **Ownership tables** (filled once in `Initialize_spme4` with `MPI_Allgather`):
  - `fft_box(2,3,0:nprocs-1)`: the grid box each rank holds for the FFT. With slabs this
    is full x and y and `local_0_start .. local_0_start+local_n0-1` in z. Nothing else
    in the transfer code assumes slabs, so a pencil FFT would only refill this table.
  - `brick_lo(3,0:nprocs-1)`, `brick_n(3,0:nprocs-1)`.
- **Transfer lists.** For every (brick rank r, FFT rank s) pair, the message is the cells
  of r's brick whose wrapped global index lies in s's FFT box, in brick order. Both sides
  build the same list at setup:
  - brick side: linear indices into its brick, per FFT rank;
  - FFT side: linear indices into its slab, per brick rank.
  Empty pairs are skipped. The r = s pair is copied without MPI.
- **Per step:**
  1. Zero the brick, spread local atoms onto it (replaces `Q_slab`/`spme_sbuf` spreading).
  2. Brick → slab: pack per FFT rank, `MPI_Isend`/`MPI_Irecv`, the slab owner **adds**
     received values into `Q_slab` (replaces `MPI_Alltoallv`).
  3. Forward FFT, energy, PSI multiply, backward FFT: unchanged.
  4. Slab → brick: the slab owner packs `real(Qinv_slab)` per brick rank and sends; the
     self-energy and intramolecular loops run while messages are in flight, then
     `MPI_Waitall` and unpack into the brick (replaces `MPI_Iallgatherv`).
  5. Force interpolation reads the brick through per-atom local index tables
     `(4,3)`, instead of `Qinv_full(ix,iy,iz)`.
- **Guard.** In the spreading loop, abort with a clear message if an atom's stencil falls
  outside the brick (only possible if an atom drifts further than `margin`).
- **Data sent** is `real(dp)`, 8 bytes per point: charges are real and only the real part
  of the back-transformed grid is used.
- **Shared variables.** `domlo`, `domhi` move from the `mpi_domain` submodule to private
  module variables in `mtk_class.f90` (next to `myrank, nprocs, CART_COMM`) so the
  `forces` submodule can see them. `Initialize_spme4` gains a `neigh_skin` argument.
- **Removed:** `Qinv_full`, `spme_sbuf`, `spme_rbuf`, `slab_counts`, `slab_displs`,
  `spme_recv_counts`, `spme_recv_displs`, `iallgv_req`.

### Expected data volume (Kf = 40, 4 ranks, 2×2×1)

| | now | after |
|---|---|---|
| Sent per rank, spreading | 0.77 MB (mostly zeros) | about 0.17 MB |
| Received per rank, back-transfer | 1.02 MB | about 0.23 MB |

(Brick is 27×27×40 cells of 8 bytes; a quarter of it stays on the rank.)

### Verification

- 1, 2, 3, 4 ranks: step-0 energy within 0.02 kcal/mol of `benchmark/sim.log`; energy
  conserved over 2000 steps.
- 5, 8, 16 ranks (uneven FFTW slabs, multi-hop layouts): same checks.
- Wall time at 1–4 ranks before and after, same machine, same inputs.

## Results (2026-12-02, both steps implemented)

Benchmark inputs, 2000 steps, Apple M-series laptop (4 performance + 6 efficiency cores).

### Correctness

| Ranks | Layout | Hops | Step-0 total energy | Total energy at step 2000 |
|---|---|---|---|---|
| 1 | 1×1×1 | 1 | -21525.0044 | -21525.40 |
| 2 | 2×1×1 | 1 | -21525.0041 | -21525.57 |
| 3 | 3×1×1 | 1 | -21525.0043 | -21525.36 |
| 4 | 2×2×1 | 1 | -21525.0036 | -21525.36 |
| 5 | 5×1×1 | 2 | -21525.0043 | -21525.48 |
| 8 | 2×2×2 | 1 | -21525.0038 | -21525.28 |
| 16 | 4×2×2 | 2 | -21525.0037 | -21525.42 |

- Reference (`benchmark/sim.log`, 4 ranks): -21525.0036 at step 0, -21525.21 at step 2000.
- After step 1 alone, `sim.log` at 2, 3, 4 and 8 ranks was byte-identical to the
  pre-change code.
- 7 ranks (2 hops) and 11 ranks (4 hops, one rank with zero FFT planes) were run for 500
  steps with the same agreement.
- At 4 ranks the new code tracks the old trajectory to 4–5 significant digits over the
  first 100 steps; later divergence is the expected chaotic growth of rounding differences.

### Wall time, old vs new (three alternating runs each)

| Ranks | Old (s) | New (s) |
|---|---|---|
| 2 | 13.2, 14.2, 14.3 | 13.7, 13.9, 14.0 |
| 3 | 12.6, 12.9, 12.9 | 12.7, 12.8, 12.8 |
| 4 | 10.9, 10.8, 10.9 | 10.4, 10.6, 10.8 |

The grid transfer gives about 2% at 4 ranks and nothing measurable at 2–3 ranks. The
2.6–2.8× estimate of the earlier fillbrick proposal did not hold: on shared memory at Kf = 40 the
full-grid collectives were not the bottleneck. The change removes a cost that grows as
Kf³ (16 MB per rank per step at Kf = 100) and that would be more expensive on a network
interconnect; neither was measured here.

`CLAUDE.md` has been updated to describe the new ghost exchange and SPME data flow.
