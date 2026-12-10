# Accuracy of the vector pair kernels (`src/forces_avx.c`)

Paths: the code was reorganised on 2026-12-09, after the measurements. Sources are in
`src/`, the example inputs in `examples/` (so `CaCO3/` below is `examples/CaCO3/`), and
the program is `bin/simulate`.

Notes from 2026-12-09, measured on an Apple M-series laptop (the NEON path) at commit a15a7d1.
**No code was changed.** The x86 paths were read but not run; the last section says what to
test on an x86 machine.

## Summary

- The formulas of all pair styles are right. `lj/mdf` and `buck/mdf` were checked in detail:
  energy, force with the derivative of the taper, untapered Ewald real-space term, cutoffs,
  Newton's third law. They agree with the LAMMPS definitions.
- The scalar tail loops agree with a double-precision reference to about 1e-6 relative.
- The NEON 4-wide loops are about 50 times less accurate (5–8e-5 relative in energy and force
  at short range). Two reciprocal estimates are each refined by only one Newton step:
  1. the reciprocal square root of r² (`vrsqrteq_f32`), in all five kernels;
  2. the reciprocal `1/(1+0.3275911x)` inside `fast_erfc_neon` (`vrecpeq_f32`).
- The two errors have opposite signs in the total energy and nearly cancel. The step-0 energy
  therefore looks good (0.016 kcal/mol from scalar) although the individual pair forces are not.
  Fixing only one of the two makes the total energy worse.
- The x86 loops have a good reciprocal square root, but their `erfc` reciprocal has **no**
  Newton step at all. By the instruction specifications it is less accurate than the NEON one.
  Not measured.

## Note on inputs

The whole-system numbers below were measured with the inputs of the `benchmark/` folder,
which was removed on 2026-12-09. It held the configuration of `CaCO3/` with Ca–O and O–O as
plain `buck` (now `buck/mdf`) and oxygen masses of 15.099 (now 15.999). With the `CaCO3/`
inputs all energies are higher by about 0.265 kcal/mol (0.038 from the taper, the rest
kinetic energy from the masses), and the differences between builds are the same: original
−21524.7406, scalar −21524.7251, both reciprocal fixes −21524.6761. The x86 test plan at the
end uses the `CaCO3/` inputs.

## Where the approximations are

| Path | Reciprocal square root | Reciprocal inside `erfc` |
|---|---|---|
| NEON (`__aarch64__`) | `vrsqrteq_f32` (about 8 bits) + 1 Newton step | `vrecpeq_f32` (about 8 bits) + 1 Newton step |
| AVX-512 | `_mm512_rsqrt14_ps` (14 bits) + 1 Newton step | `_mm512_rcp14_ps` (14 bits), no step |
| SSE (tail of the AVX-512 loops; main loop on x86 without AVX-512) | `_mm_rsqrt_ps` (12 bits) + 1 Newton step | `_mm_rcp_ps` (12 bits), no step |
| Scalar tail | `sqrtf` | `erfcf` |

Expected relative error of the result:

- 8 bits + 1 step: up to about 1e-5 (measured: this is the problem on NEON).
- 12 or 14 bits + 1 step: about 1e-7 or better (single precision). Nothing to fix.
- 14 bits, no step: up to 6e-5 (`2^-14`).
- 12 bits, no step: up to 3.7e-4 (`1.5 * 2^-12`).

All three paths also share two approximations that are the same everywhere:

- `erfc` by Abramowitz & Stegun 7.1.26 (the code comments say 7.1.28), absolute error up to 1.5e-7;
- `exp` by a degree-5 Taylor polynomial after range reduction, relative error up to about 2.4e-6.

## Measurements on NEON

### Single pairs

One atom at the origin, neighbours at distance r from 2.0 to 9.3 Å in steps of 0.0073 Å,
`alpha` = 0.3 Å⁻¹, taper from 8 to 9 Å. With 3 neighbours only the scalar tail runs; with 4 or
7 the vector loop runs. Reference: the same expressions in double precision, force by central
difference of the energy. Parameters from `CaCO3/forcefield.json` (O–O, Ca–O, C–Ow `buck/mdf`;
Ca–Ow `lj/mdf`), each with charge product 0 and −2.28 e².

Largest relative error over the scan (it is always at the short end, r ≈ 2.0–2.1 Å):

| Build | Uncharged pairs, U and F | Charged pairs, absolute error in U (kcal/mol) |
|---|---|---|
| Scalar tail | about 1e-6 | below 1e-4 |
| Original vector loop | 5e-5 to 8e-5 | 2.4e-3 to 9.5e-3 |
| + second Newton step for the square root | 1.4e-6 to 3e-6 | 2.5e-3 |
| + second Newton step in `fast_erfc_neon` | 1.4e-6 to 3e-6 | 2.5e-4 |
| + two more terms in `fast_exp_neon` | 1e-6 to 2e-6 | 8e-5 |

Example of size: O–O `buck/mdf` at 2.0 Å, F = 344 kcal/mol/Å, error 0.016 in the original
loop and 0.0009 with the two fixes.

In the taper region (8–9 Å) the original loop already agrees with the reference to 5–6
digits, and energy and force are exactly zero beyond 9 Å.

### Whole system: step-0 total energy

Inputs of the former `benchmark/` folder (6050 atoms; see the note on inputs above), 1 rank,
last column of the first line of `sim.log` (now `sim.config.log`). That column is the total energy, kinetic part
included; the kinetic energy is the same in all builds, so the differences are differences
of the pair energy.
"Scalar" is a build with the vector loops switched off, so every pair goes through
`sqrtf`, `erfcf` and `expf`.

| Build | Total energy (kcal/mol) | Difference from scalar |
|---|---|---|
| Scalar | −21524.9901 | 0 |
| Original | −21525.0063 | −0.016 |
| Square root: 2 Newton steps | −21524.8188 | +0.171 |
| Square root and `erfc` reciprocal: 2 steps each | −21524.9411 | +0.049 |
| The above + degree-7 `exp` | −21524.9455 | +0.045 |
| Original + degree-7 `exp` only | −21524.8235 | +0.167 |
| `benchmark/sim.log` (4 ranks, from May 2026) | −21525.0036 | −0.014 |

Contribution of each approximation to the total, from the differences above:

| Approximation | Shift of the energy (kcal/mol) |
|---|---|
| Square root, 1 Newton step | −0.187 |
| `erfc` reciprocal, 1 Newton step | +0.122 |
| `erfc` formula (A&S) | +0.045 |
| `exp` polynomial, degree 5 | +0.004 |
| Sum | −0.016 |

So the 0.017 kcal/mol tolerance quoted in `CLAUDE.md` is a cancellation, not the size of the
individual errors. The +0.045 from the `erfc` formula cannot be removed without a better
`erfc` approximation.

### Cost

Former `benchmark/` inputs, 2000 steps, plain MD, wall time including start-up, binaries run
alternately, median.

| Build | 1 rank (s) | 4 ranks (s) |
|---|---|---|
| Original | 17.65 (6 runs) | 6.07 (3 runs) |
| Square root: 2 steps | 18.18 (6 runs) | 6.14 (3 runs) |
| + `erfc` reciprocal: 2 steps | 18.45 (3 runs) | not measured |
| + degree-7 `exp` | 18.64 (3 runs) | not measured |

Run-to-run spread is about ±0.5 s, so only the 1-rank differences (3% to 5.6%) are resolved.

### The changes that were tried (NEON)

Square root, five places (one per kernel):

```c
float32x4_t rsqrt = vrsqrteq_f32(rijsq);
rsqrt = vmulq_f32(rsqrt, vrsqrtsq_f32(vmulq_f32(rijsq, rsqrt), rsqrt));
rsqrt = vmulq_f32(rsqrt, vrsqrtsq_f32(vmulq_f32(rijsq, rsqrt), rsqrt));   /* added */
```

`fast_erfc_neon`:

```c
float32x4_t t = vrecpeq_f32(denom);
t = vmulq_f32(t, vrecpsq_f32(t, denom));
t = vmulq_f32(t, vrecpsq_f32(t, denom));   /* added */
```

Replacing the two lines by `vdivq_f32(vdupq_n_f32(1.f), denom)` gives the same energy
(−21524.9410).

`fast_exp_neon`, degree 7: start the Horner chain from `1/5040`, then `1/720`, then the
existing `1/120`.

### Recommendation for NEON

Apply the square-root and the `erfc`-reciprocal steps together, never one alone. Forces are
then accurate to a few 1e-6 for all pair types, at about 4.5% on one rank. The extra `exp`
terms are not worth their cost. The reference energies in `CLAUDE.md` would need updating
(the energy moves by about +0.065 kcal/mol).

Status: reverted, pending the x86 test below, so that both machines are changed together.

## What to test on x86

Nothing below has been run. The questions are whether the missing Newton step in
`fast_erfc_ps_512` and `fast_erfc_ps` matters as much as the table of expected errors
suggests, and what the step costs.

### 1. Scalar reference

Replace `src/forces_avx.c` by a version in which the vector loops never run, build, and
keep the program under another name:

```bash
cp src/forces_avx.c /tmp/forces_avx.orig.c
sed -e 's/for (; k <= tot - 16; k += 16) {/for (; 0; ) {/' \
    -e 's/for (; k <= tot - 4; k += 4) {/for (; 0; ) {/' /tmp/forces_avx.orig.c > src/forces_avx.c
make && cp bin/simulate bin/simulate_scalar
git checkout src/forces_avx.c && make
```

Run the `CaCO3/` inputs with `"Number of timesteps": 0` on 1 rank and read the last column
of the first line of `sim.config.log`. It should be close to −21524.7251 (the NEON machine's scalar
value for these inputs; the libm functions differ slightly between machines).

### 2. Original x86 build

Same run with the unmodified file. On NEON this gives −21524.7406, which is −0.016 from
scalar. If the x86 value is as close as that, the agreement may again be a cancellation;
step 3 tells.

### 3. Newton step in the `erfc` reciprocal

AVX-512, in `fast_erfc_ps_512`:

```c
__m512 d = _mm512_fmadd_ps(_mm512_set1_ps(0.3275911f), x, _mm512_set1_ps(1.f));
__m512 t = _mm512_rcp14_ps(d);
t = _mm512_mul_ps(t, _mm512_fnmadd_ps(d, t, _mm512_set1_ps(2.f)));   /* t*(2 - d*t) */
```

SSE, in `fast_erfc_ps`:

```c
__m128 d = _mm_add_ps(_mm_set1_ps(1.f), _mm_mul_ps(_mm_set1_ps(0.3275911f), x));
__m128 t = _mm_rcp_ps(d);
t = _mm_mul_ps(t, _mm_sub_ps(_mm_set1_ps(2.f), _mm_mul_ps(d, t)));
```

(A true division, `_mm512_div_ps` / `_mm_div_ps`, is the alternative.)

Expected if the reasoning holds: the step-0 energy lands near scalar + 0.045 to + 0.05, as the
NEON build with both fixes does (−21524.6761 for the `CaCO3/` inputs), because what is left is the `erfc` formula and the `exp`
polynomial, which are identical on all paths.

### 4. Cost

Time the `CaCO3/` inputs (2000 steps) with and without the change, several runs each, binaries
alternated.

### 5. Single-pair test (optional)

A small C program can call a kernel directly: one local atom, `nn` neighbours at distance r,
one atom type, and a comparison with the double-precision expression. On AVX-512 use at least
16 neighbours to reach the 16-wide loop, 4 to 15 for the SSE loop, and 1 to 3 for the scalar
tail. The kernel argument lists are at the top of each function in `forces_avx.c`.
