# Precision Modes

By default, OUxSBLI computes everything in FP64 (double precision). Three `config.fypp`
switches change this:

| Switch | Values | What it changes |
|---|---|---|
| `PREC` | `'FP64'` (default), `'DF'`, `'FP32'` | Precision of the whole solver state: conservative variables, RK stages, primitives and fluxes |
| `KEEP_PREC` | `'FP64'` (default), `'MIXED'` | Arithmetic inside the KEEP flux only; the state stays FP64 |
| `WENO_PREC` | `'FP64'` (default), `'W32P64'`, `'MIXED'` | Arithmetic inside the WENO5-Z reconstruction only; the state stays FP64 |

If a switch is not in `config.fypp`, its default applies, so existing cases run in FP64
unchanged. To use a mode, add one `#:set` line and rebuild.

Measured accuracy and cost are on the [Precision Results](precision_results.md) page.

---

## Which solver supports what

| Mode | `3D_solver` | `2D_solver` | `3D_solver_curv` |
|---|---|---|---|
| `PREC = 'DF'` | yes | yes | no |
| `PREC = 'FP32'` | no | yes | no |
| `KEEP_PREC = 'MIXED'` | yes | no | no |
| `WENO_PREC = 'W32P64'` | yes | yes | no (WENO is not wired into curv) |
| `WENO_PREC = 'MIXED'` | yes | yes | no |

### What each mode stores in which precision

| Mode | State, RK stages, fluxes | Metrics, coefficients, constants | Arithmetic |
|---|---|---|---|
| `PREC = 'FP64'` | real(8) | real(8) | FP64 |
| `PREC = 'DF'` | double-float `type(fltflt)` (two FP32 values, ~FP64 accuracy; [FmaX](https://github.com/htymjun/FmaX)) | real(8) (2D kernels: pre-split into two FP32 values) | mostly FP32 instructions, operating on pairs (a few real(8) constants are still split on the FP64 pipe) |
| `PREC = 'FP32'` | real(4) | real(4) | FP32 only; no FP64 instruction in any kernel |
| `KEEP_PREC = 'MIXED'` | real(8) | real(8) | KEEP flux: FP64 point flux of the left cell + FP32 deviation (difference-first form) |
| `WENO_PREC = 'W32P64'` | real(8) | real(8) | WENO: FP32 smoothness indicators and weights, FP64 polynomials and combination |
| `WENO_PREC = 'MIXED'` | real(8) | real(8) | WENO: FP32 weights and increments on an FP64 base |

Under `PREC = 'DF'` and `'FP32'`, the conversion from and to FP64 happens only when data are
uploaded to the GPU and written out. The output files therefore keep their format, and
`OUTPUT_PRECISION` (4 or 8 bytes in the VTK files) is chosen independently of `PREC`.

---

## How to set it

### Double-float (`PREC = 'DF'`), 3D or 2D

Add one line to the case's `config.fypp`, for example `3D_solver/ETGV/config.fypp`:

```python
#:set PREC = 'DF'
```

Then rebuild:

```bash
cd 3D_solver/ETGV
cmake -B build && cmake --build build -j
cd build && mpirun -n 2 ./a.out
```

CMake reads the `PREC` line itself and does two extra things for DF builds:

* it compiles `extern/FmaX/FmaX/fltflt.f90`, which is a git submodule. If that directory is
  empty, fetch it first:

    ```bash
    git submodule update --init
    ```

* it replaces `-fast` with `-O1 -Mflushz`. nvfortran at `-O2` silently drops updates of
  double-float array elements; the kernels run at the same speed at `-O1`.

The line must be a plain `#:set PREC = 'DF'` at the start of a line; CMake matches it with
a regular expression.

!!! warning "HPC SDK version for 3D DF builds"
    With HPC SDK 25.5, 3D cases whose `set.f90` does arithmetic on the state inside
    `!$cuf` loops (for example SWTBLI, BL, OS, STZ) do not build with `PREC = 'DF'`.
    They build with HPC SDK 26.5. The 2D solver builds every case with 25.5.

### Single precision (`PREC = 'FP32'`), 2D only

```python
#:set PREC = 'FP32'
```

The case's `mod_globals.f90` must select a 4-byte sensor kind when `PREC_FP32` is defined.
Every case shipped in `2D_solver/` already has these lines:

```fortran
#ifdef PREC_FP32
  integer, parameter         :: sp          = kind(1.e0) ! PREC = 'FP32' (config.fypp)
#else
  integer, parameter         :: sp          = kind(1.d0) ! single or double
#endif
```

If they are missing (for example in a new case built from an older template), compilation
stops at `fp32_needs_sp_4` in `mod_constant.f90`, with an invalid-kind error.

In the case's own `set.f90`, device code must not mix real(8) literals into FP32
arithmetic. Use the `REAL_T` (state) and `REAL_W` (metrics and constants) macros that
CMake defines, and declare constants as `REAL_W, parameter` locals, as the shipped cases do.

### Mixed KEEP (`KEEP_PREC = 'MIXED'`), 3D KEEP only

```python
#:set SCHEME    = 'KEEP'
#:set KEEP_PREC = 'MIXED'
```

The state stays FP64 and the scheme stays conservative. Every KEEP kernel (periodic, walls,
COMMZ, fused KEEP+NS) supports it.

### WENO precision (`WENO_PREC`), 3D and 2D

`WENO_PREC` only affects the WENO5-Z reconstruction, so it needs `RECON = 'WENO'`, which
in turn needs `ORDER = 6` and `SCHEME = 'SLAU'` or `'Hybrid'`:

```python
#:set SCHEME    = 'SLAU'
#:set ORDER     = 6
#:set RECON     = 'WENO'
#:set WENO_PREC = 'W32P64'   # or 'MIXED'
```

With `RECON = 'MUSCL'` (the default), `WENO_PREC` is accepted but has no effect.

### From Python

The `Case` API accepts the lowercase names and adds missing `#:set` lines to the copied
`config.fypp`:

```python
from ouxsbli import Case

case = Case(source="3D_solver/ETGV", workdir="/tmp/etgv_df", prec="DF")
case.build()
case.run(nranks=2)

Case(source="2D_solver/EVC", workdir="/tmp/evc_fp32", prec="FP32")
Case(source="3D_solver/ETGV", workdir="/tmp/etgv_mix", keep_prec="MIXED")
Case(source="2D_solver/EVC", workdir="/tmp/evc_weno", scheme="SLAU",
     recon="WENO", weno_prec="W32P64")
```

To run an existing test in another mode without editing it, set `OUXSBLI_CONFIG`. It adds
its comma-separated overrides to every `Case` the test creates:

```bash
OUXSBLI_CONFIG=prec=df pytest ouxsbli/tests/test_etgv.py
OUXSBLI_CONFIG=keep_prec=mixed pytest ouxsbli/tests/test_etgv.py
```

---

## Allowed combinations

`src/mod_constant.f90.fypp` checks the combinations when fypp runs and stops the build
with the message shown here:

| Rule | Message |
|---|---|
| `PREC` is `'FP64'`, `'DF'` or `'FP32'`; `KEEP_PREC` is `'FP64'` or `'MIXED'` | `PREC must be 'FP64', 'DF' or 'FP32'; KEEP_PREC 'FP64' or 'MIXED'` |
| `PREC = 'DF'` or `'FP32'` needs `KEEP_PREC = 'FP64'` and `WENO_PREC = 'FP64'` | `PREC=DF/FP32 replace the mixed modes: KEEP_PREC and WENO_PREC must be 'FP64'` |
| `PREC = 'FP32'` only in `2D_solver` | `PREC='FP32' is implemented in 2D_solver only` |
| `KEEP_PREC = 'MIXED'` only in `3D_solver` | `KEEP_PREC is implemented in 3D_solver only` |
| `KEEP_PREC = 'MIXED'` needs `SCHEME = 'KEEP'` | `KEEP_PREC needs SCHEME=KEEP` |
| `WENO_PREC` is `'FP64'`, `'W32P64'` or `'MIXED'` | `WENO_PREC must be 'FP64', 'W32P64' or 'MIXED'` |
| `RECON = 'WENO'` needs `ORDER = 6` | `RECON=WENO (WENO5-Z, 6-point window) needs ORDER=6` |
| `RECON = 'WENO'` needs `SCHEME = 'SLAU'` or `'Hybrid'` | `RECON=WENO only affects the SLAU-family face reconstruction: needs SCHEME=SLAU or Hybrid` |

Values are case-sensitive: write `'DF'`, not `'df'`. (The Python `Case` API normalises the
case for you.)

---

## Which mode to use

Measured on an RTX PRO 6000 Blackwell (FP64:FP32 = 1:64) and an RTX 4060 Laptop; details on
the [Precision Results](precision_results.md) page.

| Mode | Error against FP64 | Speed |
|---|---|---|
| `PREC = 'DF'` | 1e-15 to 1e-13 relative after 40 steps (plain SLAU or KEEP); same grid-convergence errors as FP64 | KEEP6 kernels 0.73x the FP64 time on a GPU with slow FP64; slower than FP64 on GPUs with fast FP64 (H100, GH200) |
| `PREC = 'FP32'` (2D) | 1e-7 to 1e-5 relative after 40 steps | no FP64 work at all |
| `KEEP_PREC = 'MIXED'` | equal to FP64 for KEEP2; L2(rho) floors at about 3e-10 for KEEP4 and KEEP6 (Euler vortex) | no gain for KEEP6 (1.01x), slower for KEEP2 (1.47x) |
| `WENO_PREC = 'W32P64'` | follows FP64 to the printed digits, 5th order | fewer instructions than FP64 WENO |
| `WENO_PREC = 'MIXED'` | floors at about 3e-10 (reconstruction alone) | |

Guidance:

* On a GPU with fast FP64 (H100, GH200, A100), FP64 is expected to be fastest. Keep the
  default.
* On a GPU with slow FP64 (consumer and workstation cards), `PREC = 'DF'` gives FP64-level
  results at lower cost for high-order KEEP.
* Use `PREC = 'FP32'` where errors of 1e-6 are acceptable (quick parameter scans, very large
  2D runs).
* `KEEP_PREC = 'MIXED'` is a research option: it does not reach FP64 accuracy at high order
  and does not save time for KEEP6.

!!! note "HR-SLAU2 differs at 1e-9 to 1e-3 under DF and FP32"
    The HR-SLAU2 wiggle detector is a 0/1 switch on the sign of products of pressure
    differences. Where those products are exactly 0 in FP64 (symmetry planes, uniform
    regions), DF or FP32 rounding makes them about ±1e-30 and the switch flips. Runs with
    `SLAU_VARIANT = 'HRSLAU2'` therefore differ from FP64 at 1e-9 to 1e-3. This is not an error
    of the precision mode: to compare a DF or FP32 run against FP64, use
    `SLAU_VARIANT = 'SLAU'`.

!!! note "Tests under FP32"
    With `OUXSBLI_CONFIG=prec=fp32`, `test_evc` (KEEP4/6 order: the vortex density
    amplitude 2e-7 is at FP32 rounding) and the velocity profile check of `test_bl` fail.
    Their tolerances are written for FP64 and are not changed.

---

## Precision tests

| Test | What it checks |
|---|---|
| `ouxsbli/tests/test_prec_2d.py` (`slow`, ~18 min) | 2D `PREC = 'DF'` / `'FP32'` against FP64 (40 steps of ST, OS, BL, EVC Hybrid, EVC WENO+LF): DF < 1e-11, FP32 < 1e-4, and no FP64 instruction in the FP32 SASS |
| `ouxsbli/tests/test_prec_difffp32.py` (`slow`) | DF and `KEEP_PREC = 'MIXED'` against FP64. Two rules: the 3D Euler vortex at n = 64/128/256 must keep FP64's error (within 1.5x) and order (within 0.1), and a long ETGV run must stay inside `test_etgv`'s bounds as long as FP64 does. DF passes; MIXED fails the vortex rule for KEEP4/6 |
| `python -m ouxsbli.analysis.bench_prec --n 256 --steps 20` | cost per step and SASS instruction census of the KEEP kernels |

```bash
pytest -m slow ouxsbli/tests/test_prec_2d.py
```
