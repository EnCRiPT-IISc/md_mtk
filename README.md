# MD-MTK

A molecular dynamics code in Fortran and C, parallelised with MPI by 3D domain decomposition.
It can be run as a program or called as a library from your own driver.

## Features

- Constant-energy (NVE) dynamics with a multiple-time-step (RESPA) velocity-Verlet integrator
- Smooth particle-mesh Ewald electrostatics with distributed FFTs (FFTW-MPI)
- Pair potentials: Lennard-Jones and Buckingham, each with an optional MDF taper, in
  vectorised kernels (AVX-512, SSE, NEON)
- Harmonic bonds and angles, OPLS dihedrals, improper terms
- Rigid three-site water (SETTLE)
- A library interface (`md_mtk` module) for driving the simulation from another program,
  for example for hybrid Monte Carlo

## Requirements

- An MPI Fortran and C compiler: gfortran with Open MPI on macOS, or Intel oneAPI
  (`ifx`, `icx`, Intel MPI) on Linux
- [FFTW3](https://www.fftw.org) built with MPI support
- [JSON-Fortran](https://github.com/jacobwilliams/json-fortran)

## Build

```bash
make            # bin/simulate, the shared library in lib/, include/md_mtk.mod
make install    # copies the module and the library to ~/.local (change with PREFIX=...)
make info       # shows the compiler, flags and paths in use
```

Paths to FFTW and JSON-Fortran that differ from the defaults go in a file
`build/Makefile.local`, for example:

```make
FFTW_DIR = /opt/fftw-3.3.10
JSON_INC = /opt/json-fortran/include
JSON_LIB = /opt/json-fortran/lib
```

## Run

The program reads `input.json`, `config.json` and `forcefield.json` from the folder it is
started in and writes the energies to `sim.config.log` (the log is named after the
configuration file: `sim.<name>.log` for `<name>.json`).

```bash
cd examples/CaCO3
mpirun -n 4 ../../bin/simulate
```

Each line of the log holds the step number and, in kcal/mol, the bond, angle, dihedral,
improper, pair and reciprocal-space energies, the kinetic energy and the total.

## Examples

| Folder | System |
|---|---|
| `examples/CaCO3` | Calcium carbonate in flexible SPC/Fw water, 6050 atoms |
| `examples/SPC_Fw` | 2000 flexible SPC/Fw water molecules |
| `examples/SPC_E` | 2000 rigid SPC/E water molecules |

Each folder also has a `lammps/` subfolder with the equivalent LAMMPS input, for comparison.

## Converting a LAMMPS set-up

`utils/lammps2mtk.py` writes `input.json`, `forcefield.json` and `config.json` into the
current folder from a LAMMPS input file and the data file it reads:

```bash
utils/lammps2mtk.py lammps/in.lmp
```

It asks for a name for each atom type. The supported styles and the conditions on the
LAMMPS files are listed at the top of the script.

## Using the library

A driver needs only the module `md_mtk` and the installed library:

```fortran
program driver
  use md_mtk
  use mpi_f08, only: mpi_init, mpi_finalize, MPI_COMM_WORLD
  implicit none
  type(md_system) :: sys
  real(dp) :: pe, ke
  integer :: ierr

  call mpi_init(ierr)
  call sys%init('input.json', MPI_COMM_WORLD)
  call sys%run(1000)              ! 1000 steps
  call sys%energy(pe, ke)         ! kcal/mol
  call sys%write_config()
  call mpi_finalize(ierr)
end program driver
```

```bash
mpifort -I ~/.local/include/md_mtk driver.f90 -L ~/.local/lib -lmd_mtk -Wl,-rpath,$HOME/.local/lib
```

`src/main.f90` is a longer example, and `src/md_mtk.f90` lists all the methods.

## Layout

| Folder | Contents |
|---|---|
| `src/` | Source code |
| `build/` | Makefile; object files after a build |
| `examples/` | Input files for the three systems above |
| `utils/` | Conversion script |
| `tests/` | Test of the rigid-water routines (`make test_settle`) |
| `docs/` | Development notes |
