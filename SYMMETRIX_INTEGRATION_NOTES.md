# Symmetrix and MD-MTK: assessment notes

Written 2026-12-03. Source: the READMEs and the library `CMakeLists.txt` of
<https://github.com/wcwitt/symmetrix> (main branch, release 0.3.1, last commit
25 November 2026). The C++ headers were not read, so function signatures and the exact
form of the library's inputs are unverified.

## Summary

- Symmetrix runs on CPU.
- Integrating it with MD-MTK is feasible. The work is mostly on the MD-MTK side (reverse
  force communication and a full neighbour list), not in calling the library.
- MD-MTK does not need to be ported to a GPU first. Do the integration on CPU; Symmetrix
  carries its own GPU path.
- Before any integration work, time a MACE model in LAMMPS on the Linux machine to see
  whether the throughput is acceptable.

## What Symmetrix is

- A C++ library that evaluates MACE and NequIP machine-learned potentials, including the
  foundation models (MACE-MP-0, MACE-OFF23, MPA-0, NequIP-OAM and others).
- Models are exported from PyTorch to a JSON file (`symmetrix_extract_mace`,
  `symmetrix_extract_nequip`), so there is no PyTorch dependency at run time. The JSON
  must be generated with the same Symmetrix version that runs the simulation.
- Interfaces: C++ library, Python (ASE calculator), LAMMPS pair styles
  (`symmetrix/mace`, `symmetrix/nequip` and variants). No C or Fortran interface.
- The foundation-model pair styles and PolarMACE are labelled experimental.

## CPU support

- **Plain CPU path:** Kokkos is optional (`SYMMETRIX_KOKKOS`, on by default). Without it,
  each MPI rank runs on `OMP_NUM_THREADS` OpenMP threads.
- **Kokkos path:** Serial, OpenMP and CUDA backends are named.
- **MPI vs threads:** the README says "On CPUs, MPI processes are faster than OpenMP
  threads", which suits MD-MTK's pure-MPI design.
- **ARM:** the latest commits are an aarch64 build fix, so it should build on the Mac as
  well as on the Xeon machine.
- **Precision:** double by default, with float32 variants.
- **Build:** C++20 (GCC 11 or newer), CMake 3.20 or newer. `-march=native` and
  `-ffast-math` are on by default in Release builds.
- **Licence:** the library is MIT; the LAMMPS pair style is GPLv2.
- No CPU benchmarks were found in the repository.

## Integration with MD-MTK

### What fits

- MD-MTK already links C kernels. A thin `extern "C"` wrapper around the Symmetrix MACE
  class, called from `forces.f90` through `iso_c_binding`, is the natural route. The
  wrapper has to be written.
- The LAMMPS pair style in `pair_symmetrix/` is a working template for what the wrapper
  must pass in (types, positions, neighbour lists) and get back (energies, forces).
- The model replaces the pair, SPME and bonded terms entirely, so it would be a new force
  style, not an addition to the existing ones. Only PolarMACE needs a k-space grid.

### What has to change in MD-MTK

1. **Reverse communication of forces.** The pair kernels put force on the local atom only
   and compute cross-boundary pairs on both ranks. A many-body model produces forces on
   ghost atoms that must be sent back to their owners and summed. MD-MTK has no such
   path; it would be `ghost_update` run backwards over the saved lists.
2. **Message passing across ranks.** MACE has two interaction layers, so an atom's energy
   depends on atoms up to twice the model cutoff away. Two options, matching the two
   modes of the LAMMPS pair style:
   - Widen the ghost shell to twice the model cutoff (10–12 Å for a 5–6 Å model). Simple,
     and the multi-hop ghost exchange already supports it, but many ghosts must be
     evaluated.
   - Exchange per-atom features between the layers (`mpi_message_passing`). The ghost
     shell stays thin, but the wrapper needs a callback into MD-MTK's ghost exchange in
     the middle of an evaluation.
3. **Full neighbour list.** The model needs every neighbour of every atom it evaluates,
   at the model cutoff, with no exclusions. `nlist_create` would need a second mode; the
   cell sort can be reused.
4. **Units and types.** Models work in eV and Å and identify atoms by atomic number.
   MD-MTK uses kcal/mol and force-field type indices. Positions are `real32` in MD-MTK,
   so they need converting, or the float32 model variant must be used.
5. **RESPA.** There is one expensive force and nothing cheap to split off, so the
   multi-timestep scheme gives no benefit. The run becomes plain velocity-Verlet at
   about 0.5–1 fs.

### Cost

From general experience with MACE (not measured here), expect it to be orders of
magnitude slower per step than the current force field. The 6050-atom benchmark would go
from seconds to hours on the laptop. Measure before investing in the integration.

## Should MD-MTK be ported to a GPU first?

No.

- **The GPU work that matters is already inside Symmetrix.** With a MACE model, nearly all
  the run time is in the model evaluation. MD-MTK's integrator, neighbour build and ghost
  exchange can stay on the CPU and hand positions and neighbour lists to the library each
  step.
- **A GPU port of MD-MTK speeds up the wrong code for this purpose.** It means rewriting
  the pair kernels, SPME spreading and interpolation, the FFT and the bonded terms. None
  of those run when a MACE model supplies the forces.
- **The MD-MTK changes Symmetrix needs are the same either way.** They are host-side
  logic, and CPU is the cheaper place to get them right, with LAMMPS running the same
  model as a reference.
- **The CPU integration shows whether a GPU is needed at all.** Switching the Symmetrix
  build to CUDA afterwards is a build option plus a change in the wrapper, not a redesign
  of MD-MTK.

Caveats:

- **Wrapper interface.** It is not yet known whether the Symmetrix Kokkos classes accept
  plain host arrays or need Kokkos views. That decides how thin the wrapper can be for
  the GPU case. Check the headers before committing to a design.
- **Hardware.** The CUDA path needs an NVIDIA GPU. The Mac cannot use it.

The answer changes only if the goal is faster classical simulations. A GPU port of MD-MTK
is then a worthwhile project in its own right, but it is separate from Symmetrix and much
larger, and neither should wait for the other.

## Suggested order of work

1. Build Symmetrix with its LAMMPS pair style on the Linux machine (it requires the
   10 September 2025 LAMMPS release or newer) and time a MACE model on the SPC/Fw box
   with 14 ranks.
2. If the throughput is acceptable: read the C++ headers, then write the C wrapper and
   run it on one rank, checking energies and forces against LAMMPS.
3. Add reverse force communication with the wide ghost shell for multi-rank runs.
4. Add feature exchange between layers only if the ghost overhead proves significant.
5. Consider the Symmetrix CUDA build if an NVIDIA GPU is available.
