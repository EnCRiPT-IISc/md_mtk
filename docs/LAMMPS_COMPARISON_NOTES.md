# MD-MTK vs LAMMPS on SPC/Fw water: findings and open items

Notes from the investigation of 2026-12-02/03 into why LAMMPS outperformed MD-MTK on the
Linux machine. Test case: `SPC_Fw/` (6000 atoms, 39.012 Å box, cutoff 9 Å, skin 2 Å,
timestep 1 fs, 2000 steps, RESPA with 10 inner loops: bonds and angles inner, pair and
k-space outer). LAMMPS input: `SPC_Fw/in.lmp`.

Machines:
- **Mac**: Apple M-series laptop, 4 performance + 6 efficiency cores, Open MPI 5.
- **Linux**: 2 × Xeon Gold 6132 (14 cores per socket, hyper-threading, AVX-512, 2 NUMA
  nodes), gfortran/gcc 13.3 with Intel MPI 2021.14, LAMMPS 10 Sep 2025 (KISS FFT).

## Conclusion

LAMMPS was faster on Linux for four reasons, none of them NUMA. All are fixed
(final state: commit 2eef8bc plus a rebuilt FFTW):

1. **FFTW on the Linux machine had been built without optimisation** (`gcc -fPIC`, no
   `-O` level). Rebuilding it with FFTW's default flags (`-O3 ...`) cut the two FFTs per
   step from 5.8 s each to 0.8 s each at one rank.
2. **`FFTW_ESTIMATE` planning** made it worse. `FFTW_MEASURE` halved the FFT time on
   Linux (no effect on the Mac). Now the default in `forces.f90`.
3. **Bonded forces were computed in full on every rank**, so they did not scale
   (3.8 s at 8–14 ranks). Fixed by skipping terms with no local atom.
4. **Ghost data was sent by MPI from a rank to itself** whenever a dimension had one
   domain. With Intel MPI this cost about 19 s at one rank. Fixed by copying directly.

Final wall times on Linux (start-up included):

| | 1 rank | 8 ranks | 14 ranks (7 per socket) |
|---|---|---|---|
| MD-MTK, start of the investigation | 90.1 | 17.0 | 14.4 (one socket) |
| MD-MTK, final | 47.0 | 8.8 | 6.7 |
| LAMMPS | 68.9 (loop) | 12.4 | 8.7 |

MD-MTK is now 32% faster than LAMMPS at one rank, 29% at 8 ranks and 23% at 14 ranks.
LAMMPS still scales slightly better from 8 to 14 ranks (1.43× against about 1.3×).

The tables in the next two sections are intermediate measurements taken along the way.

## Linux timings (seconds, 2000 steps, ranks pinned)

Loop time:

| | 1 rank | 14 ranks, one socket |
|---|---|---|
| MD-MTK, `FFTW_ESTIMATE`, unoptimised FFTW | 88.8 | 12.9 |
| MD-MTK, `FFTW_MEASURE` | 75.9 | 11.1 |
| MD-MTK, `FFTW_MEASURE` + FFTW rebuilt at `-O3` | 65.9 | 10.0 |
| LAMMPS | 68.9 | 9.1 |

Breakdown after the FFT fixes (MD-MTK from the timer build, rank 0; LAMMPS from its
timing table, with Neigh and Comm added together):

| Part | Ours, 1 rank | LAMMPS, 1 rank | Ours, 14 ranks | LAMMPS, 14 ranks |
|---|---|---|---|---|
| Pair | 28.2 | 42.6 | 3.1 | 3.8 |
| SPME / PPPM | 7.5 | 18.8 | 1.8 | 2.9 |
| Bonded | 5.4 | 2.7 | 3.8 | 0.24 |
| Neighbour build + ghost comm | 23.3 | 3.2 | 1.2 | 2.0 |
| Loop | 65.9 | 68.9 | 10.0 | 9.1 |

MD-MTK across rank counts, before the FFT fixes (rank 0):

| Ranks | Grid | Loop | Pair | SPME | Bonded | Update |
|---|---|---|---|---|---|---|
| 1 | 1×1×1 | 88.9 | 28.2 | 30.5 | 5.4 | 23.3 |
| 8 | 2×2×2 | 15.7 | 5.0 | 5.6 | 3.8 | 1.0 |
| 12 | 3×2×2 | 14.5 | 3.6 | 5.9 | 3.9 | 1.0 |
| 14 | 7×2×1 | 13.1 | 3.0 | 5.0 | 3.8 | 1.2 |

SPME stages at one rank (seconds):

| Stage | Linux, original | Linux, FFT fixed | Mac |
|---|---|---|---|
| Forward FFT | 11.9 | 0.83 | 0.57 |
| Backward FFT | 12.8 | 0.78 | 0.61 |
| Charge spreading | 2.1 | 2.1 | 0.67 |
| Force interpolation | 2.1 | 2.1 | 0.75 |
| Everything else | 1.6 | 1.7 | 0.57 |

Earlier runs with 4 inner RESPA loops (`all_14.log`, `per_7.log` of 15:36) are a
different workload and must not be compared with the tables above.

## Mac timings (seconds, SPC_Fw, 2000 steps)

| State of the code | 1 rank | 2 ranks | 4 ranks |
|---|---|---|---|
| Before this work (commit e93ea79) | 26.6 | 16.3 | 13.1 |
| Neighbour-list zeroing removed | 25.6 | 15.2 | 11.8 |
| New neighbour search | 23.8 | 14.3 | 10.9 |
| Stage A + Stage B (inner-step ghost traffic) | 23.4 | 14.1 | about 10.6 |

LAMMPS on the Mac at 4 ranks: 10.7 s. Run-to-run spread at 4 ranks is about ±0.4 s on
this laptop. Timer breakdown at 4 ranks: pair about 4.2 s, SPME 1.6–1.9 s, bonded
1.15–1.29 s (13.7% of the loop), rebuild + ghost update 1.4–1.6 s.

## Changes made (commit 2ebf3db)

- **Neighbour list** (`neigh_list.f90`): no more zeroing of the full `list_*` arrays at
  each rebuild; atoms counting-sorted by cell into contiguous arrays; rows of cells beyond
  `rskin` skipped and the x range of each row trimmed; distance test before the
  `special_bond` lookup. Neighbour order is unchanged, so results are bit-identical.
- **Stage A** (`integrate.f90`): the rebuild test (scan + `MPI_Allreduce`) runs only on
  RESPA iterations where pair or SPME forces are due.
- **Stage B** (`mpi_domain.f90`, `forces.f90`): bonded-only iterations refresh only the
  ghosts within `rbond` of the sub-domain (`ghost_update_bonded`); `rbond` = largest
  bonded-term span in the starting configuration + `neigh_skin` (3.85 Å for SPC/Fw).
  `check_bonded_ghosts` aborts at a rebuild if a needed ghost is not in that set. About
  22% of ghosts are refreshed at 4 ranks. Verified bit-identical to a full update for the
  refreshed ghosts over 300 steps at 4 and 16 ranks.
- **FFT planning** (`forces.f90`): `FFTW_MEASURE` in place of `FFTW_ESTIMATE`.

Stages A and B gave no measurable gain on the Mac and only a marginal one at 24 ranks on
Linux.

## Items found during the investigation (1–3 done, 4 open)

1. **Bonded forces do not scale** (3.8 s at 8, 12 and 14 ranks on Linux; LAMMPS 0.24 s).
   `compute_forces_bond` / `_angle` / `_dihedral` / `_improper` compute every term in the
   system on every rank; only the final force update is guarded by `local`. Fix: add
   `if(.not. any(local)) cycle` after `local` is set in each routine. Projected saving at
   14 ranks: about 3.3 s (10.0 s to roughly 6.7 s).
   - **Done (commit 27de6d0).** Output is bit-identical at 1, 2 and 4 ranks. On the Mac
     at 4 ranks bonded time went from 1.35–1.46 s to 0.64–0.65 s; no change at one rank.
     On Linux, wall time 9.5 s at 8 ranks and 7.5 s at 14 (LAMMPS: 12.4 s and 8.7 s).
   - The same code reads `rx(0)` when an atom is not on the rank (`ghost_index` = 0).
     Nothing is written, but it is the likely source of the "IEEE_INVALID_FLAG
     IEEE_DIVIDE_BY_ZERO" messages. The skip removes it.
2. **Neighbour build is slow at one rank on Linux** (23.3 s; Mac 3.7 s; LAMMPS 3.2 s
   including comm). Suspected cause, not confirmed: the `special_bond` table is
   6000 × 6000 logicals (about 144 MB per rank) with one random lookup per neighbour pair.
   Proposed fix: short per-atom exclusion lists. Swapping the table indices made no
   difference on the Mac.
   - **Done (commit d95e781).** The table is replaced by `nlist%nexcl` / `nlist%excl`.
     Output is bit-identical at 1, 2 and 4 ranks (SPC_Fw) and at 4 ranks (benchmark). Peak
     memory at one rank on the Mac fell from 577 MB to 440 MB; no speed change there
     beyond noise. On Linux, wall time 8.8 s, 7.7 s and 6.9 s at 8, 12 and 14 ranks. The
     one-rank run on Linux, which would confirm the cache explanation, has not been done.
3. **Self-communication through Intel MPI (found 2026-12-03).** The 23 s "neighbour
   build" at one rank on Linux was not the neighbour build: with one domain along a
   dimension a rank is its own neighbour, and the ghost exchange sent about 200 KB to
   itself with `MPI_Sendrecv` on every inner iteration. With Intel MPI's default
   transport (`tcp` provider) that is very slow. `I_MPI_FABRICS=shm` cut the one-rank
   wall time from 65.7 s to 46.7 s (LAMMPS: 68.9 s loop).
   - **Done (commit 2eef8bc):** `exch_n`, `exch_r`,
     `exch_i` in `mpi_domain.f90` copy directly when the neighbour is the rank itself.
     Used by `ghost_exchange`, `ghost_update`, `ghost_update_bonded` and
     `migrate_particles`. Output is bit-identical at 1, 2, 3, 4, 5, 7 and 8 ranks; no
     timing change on the Mac. On Linux: one rank 65.7 s to 47.0 s; 14 ranks (7 per
     socket) 6.9 s to 6.67 s.
   - With the fix, `I_MPI_FABRICS=shm` makes no further difference (6.67 s either way
     at 14 ranks), so it does not need to be set.
   - Pinning: 14 ranks on one socket take 7.7 s, 7 per socket 6.67 s. Split ranks across
     both sockets (`I_MPI_PIN_PROCESSOR_LIST=0-6,14-20` for 14 ranks).
   - The exclusion lists (item 2) did not change the one-rank loop time; the cache
     explanation given there was wrong. Their multi-rank wall-time gain was probably
     start-up (the old table was allocated and scanned on every rank).
4. **Optional, smaller:** real-to-complex FFTs (halves FFT work), `FFTW_MPI_TRANSPOSED_OUT`
   to skip transposes in multi-rank runs, per-rank bonded lists, atom reordering by cell
   (Meloni et al. 2007), cluster-pair kernels (Páll and Hess 2013).

## Hypotheses that were tested and dropped

- **NUMA.** With ranks pinned, 7 + 7 across two sockets was faster (10.3 s) than 14 on one
  socket (11.8 s), in both codes. Remote memory is not the problem. The one-socket penalty
  is either lower turbo frequency or shared cache/bandwidth; not separated.
- **Duplicated cross-boundary pair work / thin slabs at 14 ranks.** Pair forces scale 9.6×
  on 14 ranks and beat LAMMPS; 14 ranks is faster than 12.
- **FFTW lacking SIMD.** It had AVX, AVX2 and AVX-512 codelets; the problem was `-O0`.
- **Grid size (40 vs 36) and B-spline order (4 vs 5).** Worth a few percent at most; not
  changed. Our Ewald parameter is 0.377 Å⁻¹ against 0.335 Å⁻¹ in LAMMPS, so the two codes
  are not at identical accuracy.

## How to reproduce on Linux

The per-part breakdowns above came from a temporary timer build: `MPI_Wtime()` calls
around each force routine and the neighbour-list update in `nve_run` (`integrate.f90`),
and around each stage of `compute_forces_spme4` (`forces.f90`), printed per rank at the
end of the run. The patch was not kept; it changed no physics and is simple to recreate.

Pinned runs (Intel MPI; CPUs 0–13 are socket 0, 14–27 socket 1):

```bash
export OMP_NUM_THREADS=1
rm -f sim.log; numactl --physcpubind=0 --membind=0 ./simulate
rm -f sim.log; env I_MPI_PIN=1 I_MPI_PIN_PROCESSOR_LIST=0-13 mpirun -n 14 ./simulate
rm -f sim.log; env I_MPI_PIN=1 I_MPI_PIN_PROCESSOR_LIST=0-6,14-20 mpirun -n 14 ./simulate

numactl --physcpubind=0 --membind=0 lmp -in in.lmp -log lmp_1.log
env I_MPI_PIN=1 I_MPI_PIN_PROCESSOR_LIST=0-13 mpirun -n 14 lmp -in in.lmp -log lmp_14_one_socket.log
```

FFTW build check and rebuild:

```bash
ldd ./simulate | grep -i fftw
strings /usr/local/lib/libfftw3.so.3 | grep -m1 "^fftw-3"     # SIMD sets
strings /usr/local/lib/libfftw3.so.3 | grep -m3 -e "gcc"       # must show -O3

./configure --prefix=/usr/local --enable-shared --enable-mpi \
            --enable-sse2 --enable-avx --enable-avx2 --enable-avx512 CC=gcc MPICC=mpicc
make -j 14 && sudo make install        # do not set CFLAGS
```

## Latest Linux wall times (seconds, start-up included)

| | 8 ranks | 12 ranks | 14 ranks |
|---|---|---|---|
| Original build | 17.0 | 15.8 | 14.4 |
| FFTW fixed + bonded skip | 9.5 | not run | 7.5 |
| + exclusion lists | 8.8 | 7.7 | 6.9 |
| + self-copy fix | not rerun | not rerun | 6.67 |
| LAMMPS | 12.4 | not run | 8.7 |

## Files from this investigation

- The three papers on atom reordering and cluster pair lists were kept in an untracked `FastMD/` folder, removed on 2026-12-09: Comput. Phys. Commun. article S0010465513001975; Eastman, J. Comput. Chem. 2009, "Efficient nonbonded interactions for molecular dynamics on a graphics processing unit"; J. Chem. Phys. 126, 121102 (2007).

The Linux result logs, the timer patches, the CPU description (`lscpu.info`) and the
source package sent to the Linux machine were deleted on 2026-12-03; their figures are in
the tables above.
