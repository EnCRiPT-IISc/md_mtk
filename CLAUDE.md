# MD-MTK — MPI molecular dynamics code

Fortran/C molecular dynamics code with 3D Cartesian MPI domain decomposition.
Test system: CaCO3 in SPC/Fw water (6050 atoms, 39.8 Å cubic box, Kf=40), NVE ensemble.

## Folder layout

| Folder | Contents |
|--------|----------|
| `src/` | All source files (`*.f90`, `forces_avx.c`, `consts.inc`) |
| `build/` | The `Makefile` (tracked) and, after a build, the object files and the internal module files (`*.mod`, `*.smod`); an optional untracked `Makefile.local` |
| `bin/` | `simulate` (generated) |
| `lib/` | `libmd_mtk.dylib` on macOS, `libmd_mtk.so` on Linux (generated) |
| `include/` | `md_mtk.mod`, the only module file a driver needs (generated) |
| `tests/` | `test_settle.f90` |
| `examples/` | `CaCO3/`, `SPC_Fw/`, `SPC_E/`, `mW/`, `mW_methane/`, `Si_tersoff/`: input files and the matching LAMMPS inputs |
| `driver/` | Example drivers that use the library. `q6_driver.f90`: MD in blocks, `sys%neighbors` after each block, mean Steinhardt q6 to `q6.dat`; its `compute_q6` is a placeholder that returns zeros. Not built by the `Makefile`; the build command is in the file's header |
| `utils/` | `lammps2mtk.py`: LAMMPS input file (with its `read_data` file) → `input.json`, `forcefield.json` and `config.json` in the current folder, including rigid water from `fix shake`, `pair_style sw` as `sw2` and `sw3`, and `pair_style tersoff` (`cd examples/X && ../../utils/lammps2mtk.py lammps/in.lmp`; asks for the atom-type names; the optional `--input`/`-i`, `--config`/`-c` and `--forcefield`/`-f` give the three files other names, which must end in `.json`, and the input file then names the other two by their path relative to its own folder; details in the script's header) |
| `docs/` | Notes and plans from earlier work |

`bin/`, `lib/` and `include/` are created by the build and are not tracked. File names in the rest of this document are given without the folder: sources are in `src/`, notes in `docs/`.

## Build & run

```bash
make                        # builds bin/simulate, the shared library in lib/ and include/md_mtk.mod
make info                   # shows the system, compiler, flags and paths in use
make install                # copies md_mtk.mod and the library under PREFIX (default ~/.local)
make test_settle            # builds build/test_settle
make clean                  # removes everything the build made in build/, bin/, lib/ and include/
cd examples/CaCO3
../../bin/simulate                # nprocs=1 (direct, no mpirun)
mpirun -n 4 ../../bin/simulate    # multi-rank
```

The build is described in `build/Makefile`; the `Makefile` in the top folder only passes its targets on (`make -C build`), so `make` works in either place. One `build/Makefile` serves both machines. It picks its settings from `uname` and the variable `COMPILER`: macOS with `gnu` (`mpifort`/`mpicc`, Open MPI) and Linux with `intel` (`mpiifx`/`mpiicx`, Intel MPI). gfortran on Linux is not offered because Intel MPI has no `mpi_f08` module for it. Machine-specific paths and flags go in an untracked `build/Makefile.local` (for example `FFTW_DIR`, `JSON_INC`, `JSON_LIB`, `EXTRA_F_FLAG`), not in the `Makefile`.

Sources are found through `VPATH = ../src`. Module files are written where the compiler runs (`build/`); only `md_mtk.mod` is copied to `include/`. A new source file needs its object in `OBJECTS` and a dependency line in `build/Makefile`.

External dependencies: FFTW3 with MPI support, jsonfortran.

Input files read at startup from the folder the program is run in: `input.json`, `config.json`, `forcefield.json`.
The energies are written there to a log named after the configuration file: `sim.<name>.log` for `"Config file" : "<name>.json"` (so `sim.config.log` for `config.json`). A folder in the configuration file's name is dropped; the log is always in the folder of the run. Starting the program replaces an existing log of that name; later `run` calls in the same process append to it. `LogFile` is set in `read_input`.

`"Print frequency"` in `input.json` is the interval between lines of the log; 0 sets `PrintLog` to false, and then nothing is written, not even the starting energies. `lammps2mtk.py` also writes a `"Dump frequency"` key (from the LAMMPS `dump` command), which the code does not read yet.

## Verification and benchmark systems

Six example systems in `examples/`, each with the MD-MTK inputs (`input.json`, `config.json`, `forcefield.json`) and a `lammps/` folder with the matching LAMMPS input and data file:

| Folder | System |
|--------|--------|
| `CaCO3/` | CaCO3 in SPC/Fw water, 6050 atoms; `buck/mdf`, `lj/mdf` and `lj` pairs, RESPA |
| `SPC_Fw/` | 2000 flexible SPC/Fw waters, RESPA |
| `SPC_E/` | 2000 rigid SPC/E waters (SETTLE in MD-MTK, `fix shake` in LAMMPS) |
| `mW/` | 2000 mW water particles (pair style `sw2` and three-body style `sw3`; `pair_style sw` with `mW.sw` in LAMMPS), no charges, `"kspace": false`, 5 fs time step |
| `mW_methane/` | 1900 mW water and 100 united-atom methane particles (`sw2` for all three pairs, `sw3` for water; `pair_style sw` with `mW_methane.sw` in LAMMPS), cutoff 7.344 Å |
| `Si_tersoff/` | 512 silicon atoms, diamond lattice with random displacements of up to 0.05 Å per coordinate, box 21.724 Å (three-body style `tersoff`, no `"Pair potential"` section; `pair_style tersoff` with `Si.tersoff` of LAMMPS, units metal), cutoff 3.2 Å, 1 fs time step |

To run one:

```bash
cd examples/CaCO3
mpirun -n 4 ../../bin/simulate
```

There is no stored reference log. Checks:
- `CaCO3/`, first line of `sim.config.log` (total energy, last column), Apple M-series, commit a15a7d1: −21524.7406 on 1 rank. Other rank counts should agree within about 0.005 kcal/mol (rank counts differed by up to 0.002 on the earlier `benchmark/` inputs; this was not re-measured here). `CaCO3/input.json` runs 2000 steps, as the LAMMPS input does.
- The vector pair kernels differ from the scalar code by about 0.016 kcal/mol in this number (scalar: −21524.7251). That agreement is partly a cancellation of errors; see `docs/PAIR_KERNEL_ACCURACY_NOTES.md`.
- Trajectories diverge after the first steps (Lyapunov chaos) — check energy conservation, not trajectory identity.
- `mW/`, first line of `sim.config.log`: potential energy (column `pair`) −20180.4849 on 1 to 4 ranks; LAMMPS (`lmp` 10 Sep 2025) gives −20180.4852, as does the run with `MDMTK_SW2_SCALAR=1` (the difference is the single precision of the `sw2` kernel). It is about −10.09 kcal/mol per particle. The total energy differs from LAMMPS because the starting velocities do.
- `mW_methane/`, first line of `sim.config.log`: potential energy −19096.8408 on 1 to 4 ranks (−19096.8412 with `MDMTK_SW2_SCALAR=1`); LAMMPS gives −19096.8414.
- `Si_tersoff/`, first line of `sim.config.log`: potential energy −54442.9339 on 1 to 4 ranks; LAMMPS gives −2360.869053 eV, which is −54442.934 kcal/mol (1 eV = 23.060548 kcal/mol, the factor of `lammps2mtk.py`).

LAMMPS is installed on the Mac as `~/.local/bin/lmp` (it needs `DYLD_LIBRARY_PATH=$HOME/.local/lib` when started from a shell without it).

The earlier `benchmark/` folder (removed 2026-12-09) held the same configuration as `CaCO3/` with two differences in `forcefield.json`: Ca–O and O–O were plain `buck`, and the oxygen masses were 15.099 (a typo). Numbers quoted for "the benchmark" in this file and in the notes files (step-0 energy −21525.0036 at 4 ranks) refer to those inputs; `benchmark/forcefield.json` and `benchmark/sim.log` are in the git history before that date.

## MPI scaling (Apple M-series, shared memory, 2000 steps, 6050 atoms)

Inputs of the former `benchmark/` folder (see above), wall time including start-up, median of three runs,
measured 2026-12-08 at commit ad4ca3a (pair forces by reverse communication, real-to-complex
SPME FFTs). Plain MD through the library (`sys%init`, `sys%run`), which is what `main.f90`
runs at present.

| Ranks | Grid  | Time (s) | Speedup | Efficiency |
|-------|-------|----------|---------|------------|
| 1     | 1×1×1 | 17.33    | 1.00×   | 100%       |
| 2     | 2×1×1 | 9.33     | 1.86×   | 92.9%      |
| 3     | 3×1×1 | 7.49     | 2.31×   | 77.1%      |
| 4     | 2×2×1 | 6.34     | 2.73×   | 68.3%      |

The laptop has 4 performance and 6 efficiency cores, so runs above 4 ranks are not
comparable. Run-to-run spread is about ±0.5 s.

Before that commit (2026-12-03, commit 0c474a9) the times were 19.72, 10.89, 9.53 and
7.48 s: pairs that cross a rank boundary were computed on both ranks, and the FFTs were
complex.

What limits efficiency at 3–4 ranks is the **small grain size**: about 1500 atoms per rank at 4 ranks, each with about 6 ghost atoms per local atom. The neighbor build and ghost updates do not shrink in proportion.

For results on a 2-socket Xeon machine and the comparison with LAMMPS, see `docs/LAMMPS_COMPARISON_NOTES.md`. Points from that work that matter when running elsewhere:
- Build FFTW with optimisation (do not set `CFLAGS` when configuring it); an unoptimised FFTW made the FFTs about 7× slower.
- Pin ranks, and on a 2-socket machine split them across both sockets.

## Profiling (macOS)

Run `simulate` directly (not via `mpirun`) so the PID is unambiguous:

```bash
../../bin/simulate &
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
| `main.f90` | Driver — uses only the module `md_mtk`; runs plain MD (`sys%run`, `sys%write_config`) and stops; the hybrid Monte Carlo loop follows the `stop` and is not reached at present |
| `md_mtk.f90` | Module `md_mtk`: the library's public interface (`md_system`), with its implementation in a submodule in the same file |
| `mtk_class.f90` | Top-level module: defines `mtk_object`, `neighbor_list`, `mtk_snapshot`; all procedure interfaces live here |
| `initial.f90` | Submodule: `mtk_init`, `read_input`, `read_config` |
| `integrate.f90` | Submodule: RESPA velocity-Verlet NVE integrator (`nve_run`) |
| `forces.f90` | Submodule: SPME4 (`Initialize_spme4`, and `spme_set_box` for what depends on the box), `compute_forces_nonbonded` with `compute_forces_pair` (C kernels; `forces_sw2`, the Fortran reference of the `sw2` kernel) and `compute_forces_threebody` (`forces_sw3`, `forces_tersoff`), bond, angle, dihedral, improper; `mtk_molecules` |
| `forces_avx.c` | Vectorised pair kernels: `lj` (SSE2/AVX-512), `lj/mdf`, `buck`, `buck/mdf`, `coul`, `sw2` (AVX-512 primary, native NEON 4-wide on aarch64, SSE 4-wide on x86) |
| `mpi_domain.f90` | Submodule: 3D Cartesian domain decomp; ghost exchange and migration; `set_box`, `box_range` |
| `neigh_list.f90` | Submodule: cell-list neighbor builder with skin criterion; `nlist_set_cells` sets the cell grid for the box |
| `settle.f90` | Submodule: rigid three-site water (input checks, local molecule list, SETTLE position and velocity stages) |
| `settle_kern.f90` | Module `settle_kernels`: the SETTLE arithmetic for one molecule, in double precision, no dependence on the rest of the code |
| `test_settle.f90` | Standalone test of the kernels in `tests/` (`make test_settle && build/test_settle`) |
| `velocity.f90` | Submodule: `generate_velocities`, `zero_linear_momentum`, `compute_kinetic_energy` |
| `snapshot_class.f90` | Submodule: `init_snapshot`, `save_snapshot`, `restore_snapshot` (for hybrid Monte Carlo) |
| `forcefield.f90` | FF parameter tables loaded from `forcefield.json`: `PairPotential`, the three-body tables `SW3` and `Tersoff`, bonded terms |
| `consts.f90`, `consts.inc` | Physical constants and unit conversion factors (the definitions are in the include file) |
| `random.f90` | RNG utilities |
| `utils.f90` | General utilities |
| `fftw3_mod.f90` | Thin FFTW3 Fortran wrapper |

Bonded partners (1-2, 1-3, 1-4) are kept out of the neighbor lists through per-atom exclusion lists `nlist%excl(1:nexcl(gid),gid)` (global IDs, sorted, built in `build_bonded_list`). `SpecialBondList` (unique pairs, used by the SPME intramolecular correction) is derived from them.

### MPI domain decomposition (`mpi_domain.f90`)
- 3D Cartesian grid; `dims` auto-set by `mpi_dims_create`.
- Ghost extent = `rcut + neigh_skin` in each direction.
- **Multi-hop ghost exchange**: a sub-domain may be thinner than the ghost extent. `nhop(d) = ceiling(rskin/width)` hops are done per dimension; hop h>1 forwards the ghosts received in hop h-1 that the next domain still needs. Setup aborts only if a sub-domain is not wider than `neigh_skin` (migration moves an atom at most one domain per rebuild).
- Full rebuild path: `migrate_particles` → `ghost_exchange` → `build_atom_index_map` → `nlist%create`.
- Non-rebuild path: `ghost_update` reuses saved send/recv metadata (`ns_lo_sv`, `ns_hi_sv`, `nr_lo_sv`, `nr_hi_sv`, indexed `(hop, dim)`) and replays the hops in order.
- **Rebuild test only when non-bonded forces are due** (`integrate.f90`): `nlist%update` (drift scan + `MPI_Allreduce`, then rebuild or `ghost_update`) runs on RESPA iterations where pair or SPME is computed. Bonded-only iterations call `ghost_update_bonded`, which refreshes only the "fresh" ghosts: those within `rbond` of the sub-domain (about 22% of ghosts for SPC/Fw at 4 ranks). All other ghost positions are stale until the next full update.
  - `rbond` = largest distance between two atoms of one bonded term in the starting configuration + `neigh_skin` (`set_bonded_ghost_range`).
  - `ghost_exchange` builds the short lists (`bidx_*`, `bslot_*`, `ghost_fresh`); `check_bonded_ghosts` aborts at a rebuild if a bonded partner of a local atom is not a fresh ghost.
  - `ghost_index` prefers a fresh image when an atom has several ghost images on a rank.
- All ghost and migration exchanges go through `exch_n`/`exch_r`/`exch_i`, which copy directly when a rank is its own neighbor (one domain along that dimension) and use `MPI_Sendrecv` otherwise. Self-messages are very slow with some MPI transports (Intel MPI with the `tcp` provider).
- `domlo`/`domhi` (sub-domain bounds) are private module variables in `mtk_class.f90` so that both `mpi_domain` and `forces` can see them.
- `local_index(gid)` / `ghost_index(gid)` — O(1) global-ID → local array index maps, rebuilt each step.

### Rigid water (`settle.f90`, `settle_kern.f90`)
- Input: a `"Rigid water"` template in `forcefield.json` (`r_OH`, `theta_HOH` in degrees) and a flat `"Rigid waters"` list in `config.json` with records `template, O, H1, H2`. Atoms of a rigid water must not appear in `Bonds`/`Angles`. Example in `examples/SPC_E/`; `examples/SPC_E/make_config.py` converts a flexible-water config.
- **Whole-molecule ownership**: a rigid molecule belongs to the rank whose sub-domain contains its oxygen. `distribute_particles` and `migrate_particles` decide by the oxygen and move all three atoms together, with the same periodic shift. All three atoms are therefore local on one rank; the constraint needs no communication and no minimum image.
- A hydrogen can lie up to `rigid_dmax` (O–H distance) outside its rank's sub-domain. The ghost extent in `mpi_domain.f90` and the SPME brick margin are widened by `rigid_dmax`; it is zero when there are no rigid molecules, and all results are then unchanged. The cell list needs no change because binning clamps positions to the grid.
- `rigid_init` (start-up, before the decomposition) makes each molecule whole and places it exactly on its template, keeping centre of mass, plane and bisector; it aborts if an atom has to move more than 0.5 Å. The placement loop is `rigid_place`, also used by `scatter_positions`. `build_rigid_local` rebuilds the list of local index triples after every `build_atom_index_map`.
- Integrator: `settle_positions` after the drift (analytic SETTLE, plus the matching velocity correction) and `settle_velocities` after the last half-kick (removes relative velocity along the bonds). Together they are the exact RATTLE step, so velocity Verlet stays time-reversible. Both run every inner RESPA iteration.
- Arithmetic is in `real64` on coordinates relative to the old oxygen position; bond lengths are held to about 2e-6 Å, the precision of the `real32` position arrays.
- `settle_positions` does not use the drifted `real32` positions. It puts the old molecule exactly on its template, redoes the drift in double precision, and feeds only that constraint displacement into the velocities. Correcting the stored 1e-6 Å rounding error directly would divide it by the time step and kick the velocities at random every step; with RESPA inner steps of 0.125 fs that heated the system by 2.4 kcal/mol per ps.
- Exclusions: `build_bonded_list` adds the three atom pairs of each rigid water, so the pair lists and the SPME intramolecular correction treat them like bonded pairs.
- Starting velocities: on rank 0, right after `generate_velocities` and `zero_linear_momentum` and before the scatter, `rigid_start_velocities` projects the global velocities onto the constraints (`constrain_velocities`) and rescales them to the target temperature with `3N - 3*nrigid - 3` degrees of freedom. It must come after the momentum removal, which changes O and H velocities by different amounts. The starting velocities do not depend on the number of ranks.
- Velocities drawn during a run (hybrid Monte Carlo): `gather_positions` on all ranks, then on rank 0 `generate_velocities` and `constrain_velocities(rx,ry,rz,vx,vy,vz)`, then `scatter_velocities`. `constrain_velocities` only projects; it does not rescale and does nothing without rigid molecules.
- Test hook: `MDMTK_RIGID_NO_CONSTRAINT=1` keeps whole-molecule ownership but applies no constraint. With the molecules' bonds and angles also in the input, it must reproduce the flexible run.
- Not implemented: massless sites (TIP4P/TIP5P), constraints on other molecules, the constraint virial.

### Library interface (`md_mtk.f90`)
- A driver needs only `md_mtk.mod` and the library. The module's declaration part uses no other module of the code (only `iso_fortran_env` and `MPI_Comm` from `mpi_f08`); the submodule `md_mtk_impl` is where `mtk_class`, `forcefield` and `random` are used.
- The constants live in `consts.inc`, which both `consts.f90` and `md_mtk.f90` include. `md_mtk` is public by default, so a driver gets all of them (`pr`, `dp`, `PI`, `UNIT_*`, ...) from `md_mtk.mod`. Add new constants to `consts.inc`, not to `consts.f90`. `TO_KCAL` there converts an energy from the internal unit to kcal/mol; use it (multiply or divide) instead of writing out `UNIT_ENERGY*AVOGADRO_NUMBER/4184`. Keep it that way: a `use` of a project module in the declaration part would make compilers that do not copy module contents (ifx) ask for that module's `.mod` file too.
- `md_system` methods: `init`, `run`, `energy`, `new_velocities`, `save_state`, `restore_state`, `positions`, `set_positions`, `set_box`, `box_limits`, `molecules`, `atoms`, `neighbors`, `cutoff`, `write_config`, `natoms`, `natom_types`, `type_name`, `type_index`, `box_length`, `random_number`. Energies are in kcal/mol.
- `set_positions(x,y,z)` (`md_set_positions`) is the inverse of `positions`: global arrays indexed by atom ID, read on rank 0. It calls `scatter_positions` (`mpi_domain.f90`), which wraps the atoms into the box, puts rigid waters whole and on their template (`rigid_place`, shared with `rigid_init`), assigns every atom to a rank from scratch (no migration: the positions can be anywhere), carries the velocities along by atom ID, resets `rbond`, rebuilds ghosts, index maps, the rigid list and the neighbor lists, and recomputes all forces and energies. Velocities of rigid molecules are projected onto the constraints for the new orientations (`settle_velocities`), which lowers the kinetic energy; draw new velocities afterwards if that matters.
- `set_box(box,x,y,z)` (`md_set_box`) changes the box length and replaces the positions, for Monte Carlo volume moves: `mtk%set_box(box)` (`mpi_domain.f90`) and then `scatter_positions`. `mtk%set_box` redoes what start-up derived from the box: `boxinv`, `boxh`, `vol`; the sub-domain bounds, wrap shifts and ghost hops (`set_domain_bounds`, shared with `setup_mpi_domain`); the cell grid of the neighbor list (`nlist%set_cells`, which reallocates `cstart` and `cfill` when the number of cells changes); and the box-dependent part of SPME (`spme_set_box`: `PSI`, the brick of each rank and its transfer lists). It does not touch positions or owners, so it must be followed by `scatter_positions` or by the rest of `restore_snapshot`. Limits, both for the same reason (what was sized at start-up): the box must lie in the range given by `box_range` (`BOX_CHANGE_MAX`, 5%, on either side of `box_start`, the box of the config file; a driver reads the range with `box_limits` and should check before it calls `set_box`), and the number of ghost hops may not exceed the start-up `nhop_max`; either aborts with a message. `mtk%density` and all buffer sizes stay those of start-up (there are no overflow checks on the ghost and neighbor-list buffers, hence the limit). The SPME mesh size `Kf` is fixed at start-up on purpose: if it followed the box, the energy would jump where `ceiling(box)` changes and a Metropolis test on a volume change would be wrong.
- `molecules(mol,n_mol)` (`md_molecules`, body `mtk_molecules` in `forces.f90`, where the bond lists are): union of the pairs in `Bond` and of the atoms of each rigid water; numbered in the order of the lowest atom ID. Angles and dihedrals are not used: they only join atoms that bonds already join.
- `new_velocities(temperature)`: the optional argument (K) replaces the module variable `Temperature` of `mtk_class` before the velocities are drawn. The change is permanent: later calls without the argument use it. There is no `kT` method: a driver chooses the temperature, passes it to `new_velocities` and computes `kT` itself (`T/UNIT_TEMPERATURE*TO_KCAL` in kcal/mol, as in `main.f90`). `md_mtk_impl` imports the variable as `mtk_temperature` because the dummy argument has the same name.
- `atoms(ids,types)` (`md_atoms`) returns the global ID and the type of every atom, on all ranks. IDs are the position of the atom in the config file (`AtomId_g(i)=i`), which is also the index used by `positions` and `set_positions`. For this, `AtomType` and `AtomId_g` are public components of `mtk_object`.
- `type_name(itype)` returns the name of an atom type as given in `forcefield.json` (trimmed, allocatable length) and `type_index(name)` the type number for a name, 0 if there is none (case-sensitive). Both read `Name` of the module `forcefield` and work on all ranks. A driver should get its type numbers from `type_index` instead of hard-coding positions in the `"Atom type"` list; the name of atom `i` is `type_name(types(i))` with `types` from `atoms`.
- `neighbors(rmax,first,list,dx,dy,dz,center_type,neighbor_type)` (`md_neighbors`) gives a driver the neighbors of every atom within `rmax`, for structural analysis (coordination numbers, Steinhardt order parameters). The arrays are allocated by the routine and filled on rank 0, indexed by atom ID: the neighbors of atom `i` are `list(first(i):first(i+1)-1)`, with the vector from `i` to each neighbor in `dx, dy, dz`. It is a full list (each pair appears for both atoms), includes bonded partners and ignores the pair styles; the optional types restrict the central atoms and the neighbors. Each of the two is one type number or a rank-1 array of them (`center_type=[1,3]`); they are assumed-rank dummies (`integer, optional :: center_type(..)`, sorted out with `select rank`) and reach `gather_neighbors` as one logical flag per atom type. Use only whole-array expressions on them: gfortran 15 gives such a dummy a lower bound of 0 for some actual arguments. It does not use the pair lists of the forces (half lists, split by style, without bonded partners): `gather_neighbors` (`mpi_domain.f90`) runs its own cell search on each rank over the local and ghost atoms and gathers the result. `rmax` must not exceed the pair cutoff (`cutoff()`), because the ghost shell is only complete up to there; for this `rcut` is a public component of `mtk_object`.
- One system per process: the `mtk_object`, its snapshot and the global work arrays are saved variables of the submodule, because `mtk_class` itself keeps state in module variables. A second `init` aborts.
- Name clash to know (gfortran with Open MPI): a submodule must not import again from `mpi_f08` a name its parent module already imported, and Open MPI's `mpi_f08` also exports `iso_c_binding` names. Hence the `only:` lists in `mtk_class.f90`, `forces.f90` and `md_mtk.f90`.

### Hybrid Monte Carlo and snapshots (`main.f90`, `snapshot_class.f90`)
- `main.f90` runs plain MD and stops before this loop at present; comment out the plain-MD block (the lines from `call sys%run()` to `stop`) to run it.
- Loop in `main.f90` (through the `md_mtk` wrappers): `get_energy`, `nve_run(nsteps)`, `get_energy`, Metropolis test on the change in total energy (rank 0, result broadcast), then `save_snapshot` (accepted) or `restore_snapshot` (rejected), then new velocities. The velocities are neither rescaled nor stripped of their net momentum: the test needs Maxwell-Boltzmann momenta.
- `mtk_snapshot` holds, for each rank's local atoms: IDs, positions, the six acceleration columns (`real64`, as in `mtk_object`), `ePot`, and the neighbor-list displacement counters `nlist%dx/dy/dz`, and the box length. Velocities are not saved.
- `restore_snapshot` first calls `mtk%set_box(snapshot%box)`, which returns at once unless `set_box` has changed the box since the save; the saved atoms lie in the sub-domains of the saved box. Checked on the nacl example of the hmc driver (2000 rigid waters, 40 ions; 1 and 4 ranks): after `set_box` the potential energy equals that of a fresh start from a config file with the new box and positions to 3e-4 kcal/mol (the 6 decimals of the file), also when the number of neighbor-list cells changes (39.16 to 38.30 A); a restore gives back the old energy and positions exactly.
- `restore_snapshot` does not migrate (the saved accelerations must stay aligned with the atoms) and does not recompute forces. It rebuilds ghosts, index maps, the rigid list and the neighbor lists, then puts the saved displacement counters back, because `nlist%create` zeroes them while the atoms have already moved since they were last inside their owner's sub-domain.

### RESPA integrator (`integrate.f90`)
- Multi-timescale velocity-Verlet. Force components are indexed 1–6 corresponding to the six `respa` level factors from `input.json`.
- `respa` array from input (e.g. `"loop factors": [4]`) sets inner-loop multiplicity; `respa_factor(i)` scales the half-kick for each force class.
- Accelerations (`ax/ay/az`) are a `(nlocal, 6)` array — one column per force class.

### SPME electrostatics (`forces.f90`)
- 4th-order B-spline charge spreading onto a `Kf×Kf×Kf` grid (Kf ≈ box/1.0, even).
- **Distributed slab FFT via FFTW-MPI**: each rank owns `local_n0` contiguous z-planes of the grid.
  - Each rank spreads local atoms onto its own real-valued **brick** `Qbrick`: the part of the grid its atoms touch (sub-domain + 3 stencil planes below + an atom-drift margin), stored 1D with periodic local indexing (`brick_lo`, `brick_n`, `brick_stencil`).
  - Brick → FFT layout: each rank sends every FFT rank only the brick cells that rank owns (`MPI_Isend`/`MPI_Irecv`, precomputed index lists `b_idx`/`f_idx`); owners sum into `Q_slab`. The messages are single precision (`MPI_REAL`): the B-spline weights that fill and read the grid are `real32`, so nothing is lost.
  - **Real-to-complex FFTs in transposed layout.** `Q_slab(x,y,z)` is real, with `Kf+2` entries along x (FFTW's r2c padding; `f_idx` uses that stride). `Qinv_slab(x,z,y)` is its transform: x = 1..`Kf/2+1`, all z, and this rank's y-planes (`local_n1`, `local_1_start`).
  - `fftw_mpi_execute_dft_r2c(Plan_f, Q_slab, Qinv_slab)` — forward, planned with `FFTW_MPI_TRANSPOSED_OUT`.
  - k-space energy: `fac * sum psi_wgt(i) * PSI * |Qinv_slab|^2` accumulated locally, then `MPI_Allreduce`. `psi_wgt` is 1 for the first and last x index and 2 for the others (the half of k-space that is not stored).
  - PSI multiply: `Qinv_slab = PSI * Qinv_slab`.
  - `fftw_mpi_execute_dft_c2r(Plan_b, Qinv_slab, Q_slab)` — backward, planned with `FFTW_MPI_TRANSPOSED_IN`; the result is real.
  - FFT layout → brick: the same lists in reverse return `Q_slab` to each brick; non-blocking, overlapped with the self-energy and intramolecular loops. Force interpolation reads `Qbrick`.
  - Compared with complex transforms in the natural layout, this halves the FFT work and data and drops one global transpose per direction. One forward + backward pair on the 40³ grid (2×64-core EPYC): 200 / 265 / 190 µs before, 89 / 78 / 70 µs after, at 8 / 16 / 24 ranks.
- The transfer lists are built once in `Initialize_spme4` by `brick_box_overlap` from each rank's brick and each rank's FFT box (`fft_box`). The FFT layout enters only through `fft_box`, so a pencil FFT would only need to fill that table differently.
- The spreading loop aborts with an error if an atom's stencil falls outside the brick (atom drifted further than the margin half the neighbor skin + half a grid spacing, which mirrors the rebuild test in `nlist_update`).
- PSI (influence function) computed only for each rank's k-slab in `Initialize_spme4`, in the layout of `Qinv_slab`. Its expression is symmetric in the three directions, so the transposed layout changes only the loop bounds.
- B-spline coefficients (`A`, `AAX`) are **recomputed** in the force-interpolation pass from the fractional coordinate `u`; the old `dQdx(3,4,4,4,nlocal)` staging array was eliminated (commit `3e5eeb1`).
- Self-energy and intramolecular corrections accumulated into `ePot_self`, then `MPI_Allreduce`'d once.
- Key: use the `fftw_mpi_execute_*` routines (not `fftw_execute_*`) for MPI plans — the serial new-array execute silently produces zeros on MPI plans.

### Pair kernels (`forces_avx.c`)
Non-bonded forces (force class 5) are computed by `compute_forces_nonbonded` in `forces.f90`, which is what `nve_run`, `mtk_init` and `scatter_positions` call. It zeroes the work arrays `pair_ax/ay/az` and `ePot(5)`, calls `compute_forces_pair` (the pair styles of `"Pair potential"`) and then `compute_forces_threebody` (the styles of `"Three-body potential"`, see below), calls `ghost_force_reverse` once for both, and copies the local part to column 5 of `ax/ay/az`. The two routines only add to the work arrays and the energy; neither can be called on its own.

Six C kernels, all called from `compute_forces_pair`:

| Function | Style | Tables |
|----------|-------|--------|
| `forces_lj_avx_` | `lj` | `epsilon`, `sigmasq`, `q1q2` |
| `forces_lj_mdf_avx_` | `lj/mdf` | `epsilon`, `sigmasq`, `q1q2` + `r_mdf`, `rcut` |
| `forces_buck_avx_` | `buck` | `A`, `rho`, `C`, `q1q2` |
| `forces_buck_mdf_avx_` | `buck/mdf` | `A`, `rho`, `C`, `q1q2` + `r_mdf`, `rcut` |
| `forces_coul_avx_` | `coul` | `q1q2` only (pure Coulomb, no short-range term) |
| `forces_sw2_avx_` | `sw2` | `sw2_tab` (see the three-body section); no Coulomb term, own accuracy rules |

All kernels share the same loop structure:
- **x86 AVX-512**: 16-wide AVX-512 inner loop → SSE 4-wide tail → scalar tail
- **aarch64 (Apple Silicon)**: native NEON 4-wide inner loop (`<arm_neon.h>`, FMA) → scalar tail; uses `fast_exp_neon` / `fast_erfc_neon` instead of `sse2neon.h`
- **x86 non-AVX-512**: SSE 4-wide → scalar tail

Accuracy of the vector loops (reciprocal estimates in the square root and in `erfc`, measured on NEON, to be tested on x86): see `docs/PAIR_KERNEL_ACCURACY_NOTES.md`. The step-0 agreement with the scalar code is partly a cancellation of two errors; do not fix one of them alone.

Outer loop over local atoms; inner loop over neighbors. Every pair, local–local or local–ghost, gets its full energy and Newton's 3rd law on both atoms. Kernels accumulate into Fortran-zeroed arrays — they do not reset them on entry.

**Cross-boundary pairs are computed once** (reverse communication):
- `nlist_create` lists a local–ghost pair on one rank only, chosen from the global IDs so that both sides agree without communication: the atom with the smaller ID lists the pair if the sum of the IDs is even, the other one if it is odd. An atom and its own periodic image are told apart by position. The rule also holds when a rank is its own neighbor (1 rank, or one domain along a dimension).
- The kernels get the work arrays `pair_ax/ay/az` (`forces.f90`), which cover local and ghost slots; `compute_forces_nonbonded` then calls `ghost_force_reverse` (`mpi_domain.f90`) and copies the local part to column 5 of `ax/ay/az`.
- `ghost_force_reverse` is `ghost_update` run backwards with the same saved metadata: dimensions and hops in reverse order, the slots that received positions send forces (`real64`, through `exch_d`), and the atoms of `idx_lo`/`idx_hi` accumulate what comes back.
- The full ghost shell is still needed on every side, because either rank may be the one that lists a pair.
- Measured on SPC/E water (6000 atoms, 2×64-core EPYC, 10000 steps, 2026-12-08): 32.5 → 27.0 s at 8 ranks, 20.6 → 17.5 s at 16, 15.4 → 13.3 s at 24. With the r2c FFTs and single-precision grid messages on top: 25.4, 15.1 and 11.4 s.

### Three-body potentials (`compute_forces_threebody` in `forces.f90`)
A potential with three-body terms is not a pair style. It has its own section in `forcefield.json`, `"Three-body potential"`, with entries `{"style": ..., "Elements": [three type names], ...}`, read by `ReadThreeBodyPotential` (`forcefield.f90`). Styles: `sw3` and `tersoff`. `"Pair potential"` is optional (absent for a pure Tersoff system); a force field with neither section stops the program. Pair styles and three-body styles are independent: a pair of types can have a pair style (for example `lj`), a three-body style, both (mW: `sw2` and `sw3`) or neither.
- **Neighbor list**: `nlist_create` routes each pair twice, independently. A pair whose two types are within `ThreeBody_rcut(type1,type2)` + skin goes into `list_3b`, a **full list**: every such neighbor of a local atom, local or ghost, is listed on that atom, because a three-body term needs all neighbors of the central atom. Then, if the pair has a pair style, it goes into that style's half list as before. `list_3b` has twice the buffer of the half lists and `nlist_create` aborts if it overflows (the half lists have no such check). `has_threebody` and `ThreeBody_rcut` (`forcefield`) are set by `FinishThreeBody`; without three-body styles the full list is not allocated and the reverse half of the pair loop is skipped.
- Each rank computes the terms whose central atom is local and puts the forces on all atoms of the triplet, ghosts included, in `pair_ax/ay/az`; `ghost_force_reverse` returns the ghost entries. No ID rule is needed: a central atom is local on exactly one rank.
- Start-up (`initial.f90`) aborts if `"Cutoff distance"` is below `maxval(ThreeBody_rcut)` (1.8σ for `sw3`, the largest R + D for `tersoff`) or below `SW2_rcut_max`; the ghost shell is only complete up to the cutoff.
- `nlist%neigh_skin` is never set (it is zero); use `mtk%neigh_skin`.
- A type cannot use both `sw3` and `tersoff`.

**mW water: `sw2` + `sw3`.** The monatomic water model of Molinero and Moore (J. Phys. Chem. B 113, 4008, 2009) is the Stillinger-Weber form, split between the two sections:
- Two-body term, pair style `sw2` (C kernel `forces_sw2_avx_`, called by `compute_forces_pair`; see the next item): `{"Pair": ["mW","mW"], "pair_style": "sw2", "epsilon": 6.189, "sigma": 2.3925}`; `epsilon` (kcal/mol) and `sigma` (Å) are required. They are kept in double precision in `SW2_epsilon` (internal unit) and `SW2_sigma` of `forcefield`; taking σ from the single-precision `PairPotential%sigmasq` changed the mW energy by 0.0005 kcal/mol. `list_sw2` is a half list (each pair once, ID rule across rank boundaries); a pair is listed only within its own cutoff 1.8σ plus the skin, not the cutoff of the input. Pairs closer than σ/100 to their cutoff are skipped: the exponential is below e⁻¹⁰⁰ there.
- **`sw2` kernel** (`forces_sw2_avx_` in `forces_avx.c`): single precision, the same three paths as the other kernels, scalar tail in double. `forces_sw2` in `forces.f90` is the double-precision Fortran version, kept as the reference and used when the environment variable `MDMTK_SW2_SCALAR` is set (read once, at the first call).
  - It uses exact square roots and divisions and its own exponential with a degree-7 polynomial (`sw2_exp_*`), not the reciprocal estimates and the degree-5 `fast_exp_*` of the other kernels.
  - The constants come as (hi, lo) pairs in `sw2_tab(8,type1,type2)` (`forces.f90`): Aε, σ, aσ and Bσ⁴, each as a single-precision value and the remainder of the double-precision value. Without the lo parts the energy of `examples/mW` was off by a constant 0.010 kcal/mol: a constant rounded to single precision is wrong by the same few 1e-8 for every pair, while the rounding of the distances averages out. With them the offset is 0.0003 kcal/mol (mW) and 0.0004 (mW_methane), steady along a run. Do not drop them to save the loads; they cost no measurable time.
  - Checked 2026-12-23 (Apple M-series, NEON): energy against the brute-force sum, a constant 0.0003 to 0.0004 kcal/mol over 300 and 600 steps on 4 ranks; total-energy fluctuation at 2.5, 5 and 10 fs equal to that of the Fortran routine (mW: 0.032, 0.126, 0.513 against 0.033, 0.124, 0.537). A standalone test on random pairs of two types gives the energy to 3e-8 relative and the forces to 6e-7 relative, for the NEON build and for the SSE build run under Rosetta. The AVX-512 path compiles (`clang -arch x86_64 -mavx512f`) but has not been run.
  - Trajectories on different rank counts now diverge after some hundred steps (single-precision sums in a different order), as for the other kernels; with the Fortran routine 1 and 4 ranks gave the same log to the digits printed.
- Three-body term, style `sw3` (`forces_sw3`): `{"style": "sw3", "Elements": ["mW","mW","mW"], "lambda": 23.15}`; the three names must be the same type and there can be one `sw3` entry only. `lambda` is required; `epsilon` and `sigma` default to those of the `sw2` pair of that type and can be given instead. Stored in `SW3` (type `sw3_object`). `forces_sw3` collects, for each local atom of that type, the neighbors of that type inside 1.8σ with unit vector, 1/r and exponential factor, then loops over pairs of them. The gradient on each neighbor is collected in small arrays indexed by the position in that neighbor list (`fnx/fny/fnz`) and goes to `pair_ax/ay/az` after the loops, so that the inner loop touches only contiguous arrays; it carries `!$omp simd reduction(...)` for its four sums (energy and the gradient on the outer neighbor) and gfortran vectorizes it (2 doubles per NEON vector; check with `make EXTRA_F_FLAG=-fopt-info-vec`). The directive needs `-fopenmp-simd` (gfortran) or `-qopenmp-simd` (ifx), which are in `OPT_FLAG`; they enable only `simd` directives, no threading, and this is the only one in the code. The ifx build of this loop has not been tested.
- The constants a = 1.8, γ = 1.2, cos θ0 = −1/3, A and B are parameters of `forcefield` (`SW_acut`, `SW_gamma`, `SW_costheta0`, `SW_bigA`, `SW_bigB`; the names avoid `SW_a`/`SW_A`, which Fortran cannot tell apart).
- `sw2` alone serves pairs without a three-body term: mW water with united-atom methane and methane with methane (Jacobson and Molinero, J. Phys. Chem. B 114, 7302, 2010). The methane values in `examples/mW_methane` (water–methane 0.180 and 4.00, methane–methane 0.340 and 4.08, mass 16.04) were written from memory of that paper and should be checked against it.
- The earlier pair style `mw` (one routine `forces_mw` for both terms, parameters in `MW`) no longer exists; an input with `"pair_style": "mw"` stops with "unknown pair_style".
- Checked 2026-12-23 after the split, with the Fortran `forces_sw2` (Apple M-series): step-0 energies −20180.4852 and −19096.8412, identical on 1 and 4 ranks; energy against a brute-force sum over all pairs and triplets to 3e-6 kcal/mol (`mW`, 300 steps) and 1e-6 (`mW_methane`, 600 steps), including rebuilds and `set_positions`, on 1 and 4 ranks; total energy conserved over 2000 steps of 5 fs. Not repeated from 2026-12-21 (single routine): forces against LAMMPS, and the fluctuation at three time steps (0.033, 0.12 and 0.54 kcal/mol at 2.5, 5 and 10 fs for mW).
- Timing, 2000 steps of 5 fs, with the `sw2` kernel and the vectorized loop of `forces_sw3` (2026-12-23): `mW` 1.97 s on 1 rank and 0.66 s on 4; `mW_methane` 2.3 s and 0.77 s. With the Fortran `forces_sw2` instead of the kernel: 2.2 and 0.69 to 0.73 s, 2.7 and 0.84 s. Before the loop was restructured the split cost 10 to 20%: 2.6 and 0.80 s, 3.05 and 0.91 s. The single routine `forces_mw`, which shared the distances of the two terms, took 2.2 and 0.73 s, 3.1 and 0.81 s. LAMMPS, 1 rank: 4.0 s and 9.1 s. The energies along 2000 steps and the brute-force comparison are the same to the digits printed before and after the restructuring.
- `mW` with these two styles is usable for any one-element Stillinger-Weber material with the standard a, γ, A, B, such as silicon.

**Tersoff (`forces_tersoff`).** The LAMMPS form of `pair_style tersoff`, for any number of elements:
E = ½ Σ_i Σ_j f_C(r_ij) [A exp(−λ1 r_ij) − b_ij B exp(−λ2 r_ij)], b_ij = (1 + βⁿ ζ_ijⁿ)^(−1/2n), ζ_ij = Σ_k f_C(r_ik) g(θ_ijk) exp[λ3ᵐ (r_ij − r_ik)ᵐ], g = γ (1 + c²/d² − c²/(d² + (cos θ0 − cos θ)²)); f_C falls from 1 to 0 between R − D and R + D as ½ − ½ sin(π(r − R)/2D).
- One entry per ordered triplet of types, as in a LAMMPS potential file: `{"style": "tersoff", "Elements": [i, j, k], "m", "gamma", "lambda3", "c", "d", "costheta0", "n", "beta", "lambda2", "B", "cutoff_R", "cutoff_D", "lambda1", "A"}`. A and B are in kcal/mol; `m` is 1 or 3. The cutoff keys are not `R` and `D` because the JSON keys are read without regard to case and `D` would be `d`. Stored in `Tersoff%p(i,j,k)` (type `tersoff_param`; the components are `Rc`, `Dc` for the same reason). The two-body parameters of a pair i–j are those of the entry (i, j, j); n, β, λ2, B, λ1, A of an entry with j ≠ k are not used. Every triplet of the types that appear in a `tersoff` entry must be given.
- For each local atom i and each neighbor j the routine computes half the repulsion of the pair (the other half comes with j as the central atom) and ½ b_ij f_A, with ζ_ij summed over the other neighbors k; i, j and every k get their force. The limiting forms of b_ij for large and small βζ (`c1`..`c4`) and the cap of ±69.0776 on the exponent in ζ are those of LAMMPS. Double precision, plain Fortran, not vectorised.
- Checked 2026-12-23 against LAMMPS (`lmp` 10 Sep 2025; Apple M-series) on 512-atom diamond Si (`Si.tersoff`, m = 3) and zincblende SiC (`SiC.tersoff`, two elements), random displacements up to 0.15 Å: starting energy to 1e-8 relative (the digits of the eV conversion); one-step displacements from rest against the LAMMPS forces to 1.3e-6 Å (the rounding of the positions); potential energy along 200 steps from rest to 2e-5 eV, and for SiC along 2000 steps to 1e-4 eV; the same numbers on 1 and 4 ranks. Total-energy fluctuation for Si: 0.021, 0.070 and 0.26 kcal/mol at 0.5, 1 and 2 fs.
- SiC with `SiC.tersoff` conserves energy poorly (drift of 0.9 kcal/mol in 2000 steps of 1 fs at 300 K), and LAMMPS shows the same drift step for step: second neighbors at 3.08 Å move in and out of the Si–Si switching range (2.7 to 3.0 Å), where f_C has a discontinuous second derivative. It is a property of the potential.
- `examples/Si_tersoff`: 2000 steps take 0.60 s on 1 rank and 0.30 s on 4 (LAMMPS, 1 rank: 0.70 s).
- Not done: the variants `tersoff/mod`, `tersoff/zbl`; a non-cubic box (the code has cubic boxes only); the virial.

`lammps2mtk.py` converts both LAMMPS styles from the potential file named in `pair_coeff * * file element ...` (`potential_file`, shared by `set_sw` and `set_tersoff`). `sw`: every pair becomes `sw2` and the one element with a three-body term gets an `sw3` entry; it stops if the file does not fit what the two styles fix (a, A, B, p, q; γ and cos θ0 for the three-body element; λ = 0 in every entry with another element); the cutoff of `input.json` is the largest 1.8σ. `tersoff`: one entry per triplet of atom types, A and B converted from eV with units metal, no `"Pair potential"` section, cutoff the largest R + D. Checked 2026-12-23: the files generated from the LAMMPS inputs of `examples/mW`, `examples/mW_methane`, `examples/Si_tersoff` and the SiC test give the starting energies quoted here. Silicon with `Si.sw` (units metal, 216 atoms) gave −21151.5954 kcal/mol against −21151.5955 in LAMMPS with the earlier `mw` output (2026-12-21); not repeated.

The MDF taper applies a smooth polynomial to zero the potential between `r_mdf` and `rcut`:
`fx = (1-x)³(1+3x+6x²)`, `x = (r-r_mdf)/(rcut-r_mdf)`, applied to both U and F.

### Energy splitting for bonded interactions
For bonds/angles spanning MPI boundaries, energy is divided by the number of local atoms in the interaction (`u/2` for bonds, `u/3` for angles) and each rank accumulates its share, avoiding per-interaction Allreduces.

## Energy log (`sim.<config name>.log`) column layout

```
step  bond  angle  dihedral  improper  pair  SPME  kinetic  total
```

The first six are the potential energies of the six force classes (`ePot(1:6)`, same order as the RESPA levels); `pair` includes the real-space Ewald term and `SPME` the reciprocal-space term with the self and intramolecular corrections. `total` is their sum plus the kinetic energy.

Units: kcal/mol throughout.
