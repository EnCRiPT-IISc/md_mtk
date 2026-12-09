# Plan: rigid three-site water with SETTLE

Status: implemented on 2026-12-04 with whole-molecule ownership. Results and the
differences from this plan are at the end; the sections in between are the plan as
proposed.

## Goal and scope

Add rigid three-site water (SPC, SPC/E, TIP3P) to MD-MTK using SETTLE with a velocity
stage, so that the velocity-Verlet/RESPA integrator stays time-reversible.

In scope:
- Rigid water molecules with three massive sites, alone or mixed with flexible species
  (for example rigid water around flexible carbonate).
- 1 to N ranks, including multi-hop layouts.

Out of scope, but the design must not block them:
- Massless sites (TIP4P, TIP5P).
- Constraints on other molecules (RATTLE), general rigid bodies.
- Thermostats, barostats and the constraint virial.

Requirement: an input without rigid molecules must give a `sim.log` byte-identical to
the current code.

## Main design decision: a molecule lives on one rank

Today every atom is owned by the rank whose sub-domain contains it, and ghosts carry
positions only. SETTLE needs the old positions, new positions and velocities of all three
atoms. Two ways to provide them:

| | Whole-molecule ownership (proposed) | Per-atom ownership |
|---|---|---|
| Owner of a rigid molecule | The rank that contains its oxygen | Each atom separately |
| Extra communication per step | None | Two small exchanges (ghost positions after the drift, ghost velocities after the kick) |
| Constraint solved | Once, on one rank | On every rank that owns one of the atoms |
| Other changes | Ghost shell wider by the O–H distance (about 1 Å); migration and wrapping keyed on the oxygen | Ghost velocity storage and a new exchange routine |
| Massless sites later | Local, no extra work | Need their own exchange |

Whole-molecule ownership is proposed. Its cost is about 10% more ghost atoms; in return
the constraint code is purely local and the same structure serves TIP4P/TIP5P later.

Consequences of whole-molecule ownership:

- A hydrogen can lie up to `d_max` outside its rank's sub-domain, and up to `d_max`
  outside the periodic box. `d_max` is the largest distance from the key atom (oxygen) to
  another atom of the molecule over all templates (1.0 Å for SPC/E).
- Atoms of a molecule are always stored with the same periodic shift, so SETTLE needs no
  minimum-image logic.
- With no rigid molecules `d_max = 0` and every changed code path reduces to the current
  one.

## Input format

`forcefield.json`: one template per water model.

```json
"Rigid water" : [{"Name" : "SPC/E", "r_OH" : 1.0, "theta_HOH" : 109.47}]
```

`config.json`: one flat list, same style as `Bonds` and `Angles`. Each record is
template, O, H1, H2.

```json
"Rigid waters" : [1, 1, 2, 3,
                  1, 4, 5, 6, ...]
```

- Atoms of a rigid water must not appear in `Bonds` or `Angles` (checked at start-up).
- `input.json` is unchanged. The presence of `Rigid waters` switches the feature on.
- The record layout leaves room for extra site indices when massless sites are added.

## Algorithm

Per inner RESPA iteration, with `dt_in = dt/respa_steps`:

1. First half-kicks (unchanged).
2. Save old positions; drift `r = r + dt_in*v` (unchanged).
3. **SETTLE, position stage.** For each local rigid water: from the old (constrained)
   triangle and the drifted (unconstrained) positions, compute the constrained positions
   analytically (Miyamoto and Kollman 1992). Add `(r_constrained - r_unconstrained)/dt_in`
   to the velocities.
4. Accumulate the neighbour-list displacement from the constrained positions (this line
   moves below step 3).
5. Rebuild test or ghost update, then forces (unchanged).
6. Second half-kicks (unchanged).
7. **SETTLE, velocity stage.** For each local rigid water: remove the relative velocity
   along the three bonds. This is a 3×3 linear system per molecule, solved in closed form.

Notes:
- Steps 3 and 7 together are the exact solution of the RATTLE equations, so the scheme is
  time-reversible and symplectic to rounding.
- The arithmetic is done in `real64` on coordinates taken relative to the old oxygen
  position, then stored back to the `real32` arrays. Bond lengths are then held to
  `real32` storage precision (about 1e-6 Å) and the error does not accumulate, because
  each step rebuilds the triangle from the template.
- Rigid waters carry no bonded forces, so RESPA levels 1–4 do nothing for them. The
  constraint calls sit at the innermost level and are valid for any `respa` setting.

## Implementation steps

Each step is verified before the next and is a separate commit.

### Step 1: SETTLE kernels (`settle.f90`, new submodule)

- `settle_setup`: derive the triangle parameters from `r_OH`, `theta_HOH` and the masses.
- `settle_positions`, `settle_velocities`: loop over a list of local index triples.
- A standalone test program (not part of `simulate`) for one molecule:
  - bond lengths after the position stage equal the template to 1e-12 (in double);
  - results agree with an iterative RATTLE converged to 1e-14;
  - forward N steps, reverse the velocities, N steps back returns to the start to rounding.

### Step 2: input, exclusions, start-up checks

- `forcefield.f90`: read `Rigid water` templates.
- `initial.f90` (`read_config`): read `Rigid waters`; build `mol_of(gid)` (0 for atoms not
  in a rigid molecule), `mol_atoms(3,nmol)` and `mol_tmpl(nmol)`; wrap each molecule into
  the box by its oxygen, applying the same shift to its hydrogens.
- `forces.f90` (`build_bonded_list`): add the O–H1, O–H2 and H1–H2 pairs of each rigid
  water to the exclusion lists. `SpecialBondList`, and with it the SPME intramolecular
  correction, follows automatically.
- Start-up checks: no rigid atom in `Bonds`/`Angles`; first atom heavier than the other
  two, which have equal mass; each molecule's geometry compared with its template. The
  molecule is then placed exactly on the template (same centre of mass, plane and
  bisector). The largest deviation is printed; a deviation above 0.3 Å aborts with the
  molecule number.

### Step 3: whole-molecule ownership (`mpi_domain.f90`, `neigh_list.f90`, `forces.f90`)

- `distribute_particles`: the owner of a rigid atom is the rank containing its oxygen.
- `migrate_particles`: per dimension, first record the decision (stay, low, high) of each
  local oxygen by molecule; every atom of the molecule then follows that decision. Atoms
  outside rigid molecules decide for themselves as now. The periodic shift at the box
  edge is applied to all three atoms alike.
- Ghost extent: where `mpi_domain.f90` uses `rskin = rcut + neigh_skin` to select ghosts,
  count hops and size buffers, use `rskin + d_max`. The pair-list cutoff is unchanged.
- Cell grid (`nlist_init`, `nlist_create`): the grid has two layers of cells outside the
  box. A local hydrogen just outside the box searches one layer further, so the number of
  outside layers becomes `2 + ceiling(d_max/cell)`.
- SPME brick (`Initialize_spme4`): add `d_max` to the brick margin, so the stencil guard
  does not fire for a hydrogen outside the sub-domain.
- New `build_rigid_local`, called after `build_atom_index_map` at every rebuild: lists the
  local index triples of the molecules whose oxygen is local, and aborts if a partner is
  not local.
- Check done on this step alone: a debug switch turns on whole-molecule ownership for the
  existing flexible SPC/Fw input (molecules taken from the angle list), with no
  constraints. Step-0 energy and energy conservation must match the per-atom-ownership
  run at 1, 2, 4, 5 and 8 ranks. This tests the ownership change separately from SETTLE.

### Step 4: integrator and velocities (`integrate.f90`, `velocity.f90`, `initial.f90`)

- `nve_run`: add the two SETTLE calls and move the displacement accumulation, as in the
  algorithm above. The calls are skipped when there are no rigid molecules.
- Initial velocities: after generation and scattering, apply the velocity stage once,
  then rescale to the target temperature using the constrained number of degrees of
  freedom (three fewer per rigid water).
- Kinetic energy needs no change; the degrees-of-freedom count used for temperature does.

### Step 5: example and documentation

- `SPC_E/` example inputs, converted from the SPC/Fw configuration (a small script
  drops the water bonds and angles and writes `Rigid waters`).
- `CLAUDE.md`: file map entry, ownership rule, where the constraint calls sit.

## Verification

1. **Regression.** Inputs without rigid molecules: `sim.log` byte-identical to the
   current binary for `benchmark/` (4 ranks) and `SPC_Fw/` (1, 2 and 4 ranks).
2. **Constraint accuracy.** SPC/E box of 2000 waters: largest bond-length and H–H
   deviation over a run, printed by a debug check; expected about 1e-6 Å.
3. **Energy conservation.** NVE at 1 fs and at 2 fs for 20 ps on one rank; drift per
   nanosecond reported next to the flexible SPC/Fw figure at 1 fs.
4. **Parallel consistency.** 1, 2, 4, 5 (multi-hop), 8 and 16 ranks: same step-0 energy
   within the usual 0.02 kcal/mol and the same conservation.
5. **Mixed system.** The `benchmark/` CaCO3 system with its water made rigid: runs and
   conserves energy with flexible carbonate and rigid water together.
6. **Against LAMMPS.** The same SPC/E configuration with `fix shake` (or `fix rattle`):
   step-0 energy components, then average temperature, potential energy and the O–O
   radial distribution function over a short run.
7. **Cost.** Wall time at 1 and 4 ranks against the flexible run, with the share spent in
   SETTLE and the effect of the wider ghost shell stated separately.

## Risks

- **Hidden assumptions that a local atom is inside its sub-domain.** Three places are
  known (ghost selection, cell grid, SPME brick). Step 3's flexible-water check is there
  to catch any others before constraints are added.
- **Single-precision storage.** Constraint error is set by `real32` positions. If the
  2 fs drift is poor, the fallback is to keep the three atoms' positions relative to the
  oxygen in double inside the rigid-molecule list.
- **Initial geometry.** Snapping a flexible-water configuration onto a rigid template
  changes the step-0 energy; a short equilibration is needed before comparisons.

## Results (2026-12-04)

Mac laptop, 2000 waters (6000 atoms), 39.0 A box, starting from the SPC/Fw configuration
placed on the SPC/E template. Inputs in `SPC_E/`.

### Differences from the plan

- **Cell grid unchanged.** Binning already clamps positions to the grid, and ghosts
  beyond the outer layer are clamped into it, so a hydrogen just outside the box finds
  all its neighbours. Only the ghost extent and the SPME brick margin were widened.
- **Position stage redoes the drift in double precision.** The first version corrected
  the 1e-6 A rounding error of the stored positions and divided it by the time step,
  which kicked the velocities at random. With four RESPA inner loops at 0.5 fs the energy
  rose by 2.4 kcal/mol per ps. The stage now puts the old molecule exactly on its
  template, drifts it in double precision and uses only that constraint displacement for
  the velocities. The drift disappeared. This replaces the fallback listed under Risks.
- **Template-distance limit is 0.5 A, not 0.3 A.** Placing the flexible SPC/Fw
  configuration on the SPC/E template moves atoms by up to 0.20 A.
- **The ownership-only test uses an environment variable**, `MDMTK_RIGID_NO_CONSTRAINT=1`,
  with the bonds and angles left in the config next to `Rigid waters`.

### Checks

| Check | Result |
|---|---|
| Kernel test (`make test_settle`) | Bond lengths to 2e-15 A; agrees with iterative SHAKE to 3e-14 A for drifts up to 0.1 A; 500-step trajectory retraces itself to 2e-11 A after velocity reversal |
| Regression, no rigid molecules | `sim.log` byte-identical for SPC/Fw at 1 and 4 ranks |
| Ownership only, flexible SPC/Fw | Step-0 energy -14654.1346 at 1, 2, 4, 5, 8 ranks (per-atom ownership: -14654.1345); same energy band over 2000 steps |
| Rigid SPC/E, 2 fs, 2000 steps | Step-0 energy -18309.3221 at 1, 2, 4, 5, 8, 16 ranks; total energy within -18311.2 to -18309.1 at every rank count |
| Constraint accuracy | Largest O-H and H-H error in the final configuration 2.7e-6 A |
| Drift, 4 ranks, 2 fs, 20 ps | Fitted slope 0.008 kcal/mol per ps (total energy -18310, kinetic about 3650) |
| RESPA, four inner loops, 0.5 fs | Flat within 0.15 kcal/mol, same as without RESPA |
| Mixed system (`benchmark/` CaCO3, flexible carbonate, rigid water, RESPA) | Step-0 energy -23439.3694 (1 rank) and -23439.3689 (4 ranks); flat within 0.2 kcal/mol over 2000 steps |
| LAMMPS `fix shake`, same configuration | Step-0 potential energy -21861.83 against -21863.35 here (0.007%). Over 2000 steps at 2 fs with different starting velocities: mean temperature 306.0 K in both, mean potential energy -21969 (LAMMPS) and -21958 (here) |

Not done: the O-O radial distribution function comparison with LAMMPS, and any test on
the Linux machine.

### Wall time (2000 steps, Mac)

| | 1 rank | 4 ranks |
|---|---|---|
| Flexible SPC/Fw, 1 fs outer step, 10 inner loops | 23.0 s | 8.4 s |
| Rigid SPC/E, 1 fs | 20.6 s | 7.5 s |
| Rigid SPC/E, 2 fs | 23.6 s | 8.9 s |

A step costs about the same as before. The gain is the 2 fs step: twice the simulated
time for the same wall time. The 2 fs run is slightly slower per step than the 1 fs run
because the neighbour lists are rebuilt more often.
