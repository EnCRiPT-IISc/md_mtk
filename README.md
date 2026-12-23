# MD-MTK

A molecular dynamics code in Fortran and C, parallelised with MPI by 3D domain decomposition.
It can be run as a program or called as a library from your own driver.

## Features

- Constant-energy (NVE) dynamics with a multiple-time-step (RESPA) velocity-Verlet integrator
- Smooth particle-mesh Ewald electrostatics with distributed FFTs (FFTW-MPI)
- Pair potentials: Lennard-Jones and Buckingham, each with an optional MDF taper, and
  the two-body Stillinger-Weber term (`sw2`), in vectorised kernels (AVX-512, SSE, NEON)
- Harmonic bonds and angles, OPLS dihedrals, improper terms
- Rigid three-site water (SETTLE)
- Three-body potentials, given in their own section of `forcefield.json` and computed
  after the pair potentials: Stillinger-Weber for mW monatomic water (pair style `sw2`
  with the three-body style `sw3`), also with united-atom methane, and Tersoff
  (style `tersoff`, one or more elements); see [Three-body potentials](#three-body-potentials)
- A library interface (`md_mtk` module) for driving the simulation from another program,
  for example for hybrid Monte Carlo
- Neighbors of every atom within a chosen radius, available to the driver for structural
  analysis during a run (coordination numbers, Steinhardt order parameters)
- Changes of the box length from the driver, and the list of molecules, for Monte Carlo
  volume moves at constant pressure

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
| `examples/mW` | 2000 mW (monatomic) water particles |
| `examples/mW_methane` | 1900 mW water and 100 united-atom methane particles |
| `examples/Si_tersoff` | 512 silicon atoms, Tersoff potential |

Each folder also has a `lammps/` subfolder with the equivalent LAMMPS input, for comparison.

## Three-body potentials

Potentials with three-body terms have their own section in `forcefield.json`,
`"Three-body potential"`. Each entry names a style and three atom types. The pair
potentials are computed first and the three-body potentials after them; a system can have
either or both. Such systems usually have no charges and run with `"kspace": false` in
`input.json`.

**mW water** (Stillinger-Weber) is split between the two sections: the two-body term is
the pair style `sw2` and the three-body term the style `sw3`.

```json
"Pair potential"       : [{"Pair": ["mW", "mW"], "pair_style": "sw2", "epsilon": 6.189, "sigma": 2.3925}],
"Three-body potential" : [{"style": "sw3", "Elements": ["mW", "mW", "mW"], "lambda": 23.15}]
```

- `epsilon` is in kcal/mol and `sigma` in Å. The other constants of the model (a = 1.8,
  γ = 1.2, cos θ0 = −1/3, A, B) are fixed. `sw3` takes `epsilon` and `sigma` from the
  `sw2` entry of the same type, and there can be one `sw3` entry only.
- `sw2` alone is used for pairs without a three-body term, such as water–methane and
  methane–methane in `examples/mW_methane`.
- `"Cutoff distance"` in `input.json` must be at least 1.8 times the largest `sigma`.
- The `sw2` kernel works in single precision; on `examples/mW` its energy differs from
  the double-precision routine by 0.0003 kcal/mol. Setting the environment variable
  `MDMTK_SW2_SCALAR` selects the double-precision routine.

**Tersoff** has no pair part: the `"Pair potential"` section is left out, and
`"Three-body potential"` holds one entry for every ordered triplet of the elements, as in
a LAMMPS potential file.

```json
"Three-body potential" : [{"style": "tersoff", "Elements": ["Si", "Si", "Si"],
                           "m": 3, "gamma": 1.0, "lambda3": 1.3258, "c": 4.8381, "d": 2.0417, "costheta0": 0.0,
                           "n": 22.956, "beta": 0.33675, "lambda2": 1.3258, "B": 2199.3536444,
                           "cutoff_R": 3.0, "cutoff_D": 0.2, "lambda1": 3.2394, "A": 75285.7710556}]
```

- The functional form and the meaning of the parameters are those of `pair_style tersoff`
  in LAMMPS. `A` and `B` are in kcal/mol (1 eV = 23.060548 kcal/mol), lengths in Å;
  `cutoff_R` and `cutoff_D` are R and D of the potential file, and `m` is 1 or 3.
- `"Cutoff distance"` must be at least the largest R + D.
- The variants `tersoff/mod` and `tersoff/zbl` are not available.

Energies and forces of both potentials agree with LAMMPS on the example systems
(`examples/mW`, `examples/mW_methane`, `examples/Si_tersoff`), and Tersoff also on
two-element silicon carbide.

## Converting a LAMMPS set-up

`utils/lammps2mtk.py` writes `input.json`, `forcefield.json` and `config.json` into the
current folder from a LAMMPS input file and the data file it reads:

```bash
utils/lammps2mtk.py lammps/in.lmp
```

It asks for a name for each atom type. The supported styles and the conditions on the
LAMMPS files are listed at the top of the script.

The three files can be given other names, each with its own option; a name must end in
`.json`:

```bash
utils/lammps2mtk.py lammps/in.lmp --input run1.json --config si.json --forcefield si_ff.json
```

The options are independent and have the short forms `-i`, `-c` and `-f`. The input file
refers to the other two by the names given. `bin/simulate` always reads `input.json`, so
another name for the input file is for a driver that passes it to `init`; the energy log
is named after the configuration file (`sim.si.log` here).

Pair styles it converts: `lj/cut`, `lj/cut/coul/long`, `lj/mdf`, `buck`, `buck/coul/long`,
`buck/mdf` (also inside `hybrid` and `hybrid/overlay`), `sw` and `tersoff`. For the last
two it reads the potential file named in `pair_coeff`. With `sw`, every pair becomes the
two-body style `sw2` and the element with a three-body term gets an `sw3` entry in
`"Three-body potential"`; this covers mW water, mW water with united-atom methane, and
one-element Stillinger-Weber materials with the standard constants, such as silicon.
With `tersoff`, every triplet of elements becomes a `tersoff` entry there, with the
energies converted to kcal/mol.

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

`src/main.f90` is a longer example, and `src/md_mtk.f90` lists all the methods. Further
example drivers are in `driver/`.

### Neighbors for structural analysis

`neighbors` returns, for every atom, the atoms within a radius and the vectors to them:

```fortran
integer, allocatable  :: first(:), list(:)
real(pr), allocatable :: dx(:), dy(:), dz(:)

call sys%neighbors(3.5_pr, first, list, dx, dy, dz)

if(myrank == 0)then
  do i = 1, sys%natoms()
    do k = first(i), first(i+1)-1
      ! list(k) is a neighbor of atom i; (dx(k), dy(k), dz(k)) points from i to it
    end do
  end do
end if
```

- The arrays are allocated by the routine and filled on rank 0 only. Atoms are numbered as
  in the configuration file.
- The list is full (each pair appears for both atoms) and includes bonded partners.
- The radius (in Å) must not exceed the pair cutoff, which `sys%cutoff()` returns.
- `center_type` and `neighbor_type` restrict the central atoms and the neighbors to some
  atom types. Each is one type number or an array of them. `sys%type_index(name)` gives
  the number of the type with that `"Name"` in `forcefield.json` (0 if there is none), and
  `sys%type_name(itype)` the name of a type. Atoms of other types get an empty list.

```fortran
! Na and Cl neighbors of each Na and Cl
Na = sys%type_index('Na')
Cl = sys%type_index('Cl')
call sys%neighbors(6.0_pr, first, list, dx, dy, dz, center_type=[Na,Cl], neighbor_type=[Na,Cl])
```

`driver/q6_driver.f90` is a complete driver built on this routine. It runs MD in blocks and
computes the Steinhardt q6 order parameter after each block; the q6 calculation itself
(`compute_q6`) is still a placeholder.

### Changing the volume

`set_box` gives the system a new box length together with new positions, for the volume
move of a constant-pressure Monte Carlo simulation. The driver scales the positions
itself; `molecules` tells it which atoms belong together, so that a molecule can be
moved as a whole:

```fortran
integer, allocatable :: mol(:)
integer :: n_mol

allocate(mol(sys%natoms()))
call sys%molecules(mol, n_mol)             ! mol(i): molecule of atom i
call sys%save_state                        ! the state to return to
call sys%positions(x, y, z)
! ... scale x, y, z for the new box (on rank 0) ...
call sys%set_box(new_box, x, y, z)         ! all ranks; forces and energy are recomputed
call sys%energy(pe, ke)
! accepted: call sys%save_state      rejected: call sys%restore_state
```

- A molecule is a set of atoms joined by `"Bonds"` of the config file, or the three atoms
  of one of its `"Rigid waters"`; an atom without bonds is a molecule of its own.
- `restore_state` returns to the box of the saved state as well as to its positions.
- The box stays cubic. Its length may not differ by more than 5% from that of the config
  file: the buffers and the SPME mesh are sized for that box at start-up, and the mesh is
  kept so that the energy is a smooth function of the volume. For a larger change, write
  the configuration and start again from it. `set_box` aborts the program for a box
  outside this range; `box_limits(box_min, box_max)` gives the range, so that a driver
  can check a proposed box first and end its run in good order.
- The library has no long-range correction for the Lennard-Jones energy beyond the
  cutoff, so a density found at constant pressure is that of the truncated potential.

## Layout

| Folder | Contents |
|---|---|
| `src/` | Source code |
| `build/` | Makefile; object files after a build |
| `examples/` | Input files for the systems above |
| `driver/` | Example drivers that use the library |
| `utils/` | Conversion script |
| `tests/` | Test of the rigid-water routines (`make test_settle`) |
| `docs/` | Development notes |
