# MD-MTK — MPI molecular dynamics code

Fortran/C molecular dynamics code with 3D Cartesian MPI domain decomposition.
Test system: 3000 SPC/Fw water molecules, NVE ensemble.

## Build & run

```bash
make                        # builds ./simulate and libmd_mtk.dylib (-O3 -march=native)
make clean                  # removes *.o *.mod *.smod *.so *.dylib simulate
./simulate                  # nprocs=1 (direct, no mpirun)
mpirun -n 4 ./simulate      # multi-rank
```

Compiler: `mpifort` / `mpicc`. External dependencies: FFTW3, jsonfortran (under `~/.local` and `/opt/homebrew`).

Input files read at startup: `input.json`, `config.json`, `forcefield.json`.
Output written to `sim.log` (appended, not overwritten — delete before a fresh run).

## Verification

The reference benchmark in `benchmark/sim.log` was produced with **4 MPI processes**, 2000 steps.

```bash
mpirun -n 4 ./simulate
diff sim.log benchmark/sim.log
```

Step-0 total energy should match within ~1e-3 kcal/mol. Trajectory divergence after step 0 is expected (Lyapunov chaos) — check energy conservation, not trajectory identity.

## Profiling (macOS)

Run `./simulate` directly (not via `mpirun`) so the PID is unambiguous:

```bash
./simulate &
sample $! 18 -file /tmp/md_profile.txt
```

## Architecture

### Precision
`pr = real32` (single) for positions, velocities, B-spline coefficients.
`dp = real64` (double) for energy accumulation and accelerations.
Both defined in `consts.f90`.

### File map

| File | Role |
|------|------|
| `main.f90` | Entry point — calls `mtk%init` then `mtk%nve_run` |
| `mtk_class.f90` | Top-level module: defines `mtk_object`, `neighbor_list`, `mtk_snapshot`; all procedure interfaces live here |
| `initial.f90` | Submodule: `mtk_init`, `read_input`, `read_config` |
| `integrate.f90` | Submodule: RESPA velocity-Verlet NVE integrator (`nve_run`) |
| `forces.f90` | Submodule: SPME4, pair dispatch, bond, angle, dihedral, improper |
| `forces_sse.c` | Vectorised LJ+Coulomb pair kernel (SSE2 / NEON via `sse2neon.h`) |
| `mpi_domain.f90` | Submodule: 3D Cartesian domain decomp; ghost exchange and migration |
| `neigh_list.f90` | Submodule: cell-list neighbor builder with skin criterion |
| `velocity.f90` | Submodule: `generate_velocities`, `zero_linear_momentum`, `compute_kinetic_energy` |
| `snapshot_class.f90` | Submodule: `init_snapshot`, `save_snapshot`, `restore_snapshot` |
| `forcefield.f90` | FF parameter tables loaded from `forcefield.json` |
| `consts.f90` | Physical constants and unit conversion factors |
| `random.f90` | RNG utilities |
| `utils.f90` | General utilities |
| `fftw3_mod.f90` | Thin FFTW3 Fortran wrapper |

### MPI domain decomposition (`mpi_domain.f90`)
- 3D Cartesian grid; `dims` auto-set by `mpi_dims_create`.
- Ghost extent = `rcut + neigh_skin` in each direction.
- Full rebuild path: `migrate_particles` → `ghost_exchange` → `build_atom_index_map` → `nlist%create`.
- Non-rebuild path: `ghost_update` reuses saved send/recv metadata (`ns_lo_sv`, `ns_hi_sv`, `nr_lo_sv`, `nr_hi_sv`).
- `local_index(gid)` / `ghost_index(gid)` — O(1) global-ID → local array index maps, rebuilt each step.

### RESPA integrator (`integrate.f90`)
- Multi-timescale velocity-Verlet. Force components are indexed 1–6 corresponding to the six `respa` level factors from `input.json`.
- `respa` array from input (e.g. `"loop factors": [4]`) sets inner-loop multiplicity; `respa_factor(i)` scales the half-kick for each force class.
- Accelerations (`ax/ay/az`) are a `(nlocal, 6)` array — one column per force class.

### SPME electrostatics (`forces.f90`)
- 4th-order B-spline charge spreading onto a `Kf×Kf×Kf` grid (Kf ≈ box/1.2, even).
- Each rank spreads its local atoms; `MPI_Allreduce` assembles the global `Q` grid.
- Forward FFT → multiply by `PSI` → backward FFT → force interpolation.
- B-spline coefficients (`A`, `AAX`) are **recomputed** in the force-interpolation pass from the fractional coordinate `u`; the old `dQdx(3,4,4,4,nlocal)` staging array was eliminated (commit `3e5eeb1`) — this saved ~26 MB/step of memory traffic and dropped `Forces_spme4` from 25.5% to 5.1% of total runtime.
- Self-energy and intramolecular corrections accumulated into `ePot_self`, then `MPI_Allreduce`'d once.

### Pair kernel (`forces_sse.c`)
- Outer loop over local atoms (index `< nlocal`).
- Local–local pairs: full energy, Newton's 3rd law.
- Local–ghost pairs: half energy, force on local atom only.
- Vectorised 4-at-a-time inner loop (SSE2 / NEON); scalar tail for remainder.

### Energy splitting for bonded interactions
For bonds/angles spanning MPI boundaries, energy is divided by the number of local atoms in the interaction (`u/2` for bonds, `u/3` for angles) and each rank accumulates its share, avoiding per-interaction Allreduces.

## sim.log column layout

```
step  KE_trans  KE_rot  0  0  ePot_elec  ePot_bond  ePot_angle  ePot_total
```

Units: kcal/mol throughout.

## Known issues / deferred work

- **nprocs=2 energy drift**: ~224 kcal/mol drift over 500 steps seen in earlier testing; root cause not resolved.
- **nprocs=1 intermittent OOB crash** (`neigh_list.f90:129`): cell index exceeded `ncells+1` bound with `-O3`; not reproduced with `-O2`; not yet fixed.
- `Forces_dihedral` and `Forces_improper` are stubbed out (body commented with `!!$`).
