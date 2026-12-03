# Configuration Guide

OUxSBLI uses [fypp](https://fypp.readthedocs.io/) to specialise Fortran source at build time. Compile-time choices — physics model, convective scheme, spatial order, boundary conditions — live in `config.fypp` inside each case directory. A separate `mod_globals.f90` holds grid size, physical parameters, and GPU thread-block sizes.

## How It Works

```
config.fypp          ← edit this to change physics/scheme/BCs
     │
     ▼ cmake --build (fypp runs automatically)
src/calc_flux_base.f90.fypp ──► build/calc_flux_base.f90
src/calc_time_dev.f90.fypp  ──► build/calc_time_dev.f90
src/mod_constant.f90.fypp   ──► build/mod_constant.f90
     ...
```

CMake detects changes to `config.fypp` and re-runs fypp on every affected template. The generated `.f90` files in `build/` are overwritten on each build — **do not edit them directly**.

---

## config.fypp Reference

All compile-time options are set here. A switch that is not in `config.fypp` takes the
default in the "If omitted" column; "required" means every case must set it. Values are
case-sensitive (`'DF'`, not `'df'`).

### Physics and discretisation

| Variable | Values | If omitted | Solvers | Effect |
|----------|--------|------------|---------|--------|
| `VISC` | `'Euler'`, `'NS'`, `'LES'` | required | all | Physics model |
| `SCHEME` | `'KEEP'`, `'SLAU'`, `'Hybrid'` | required | all | Convective flux scheme |
| `ORDER` | `2`, `4`, `6` | required | all | Spatial accuracy (convective + viscous stencils, ghost cells) |
| `VISC_ORDER` | `2`, `4`, `6` | 3D: `ORDER`; 2D: `4` if `ORDER` ≥ 4, else `2` | all | Viscous stencil order |
| `TVD` | `'none'`, `'tvd'`, `'hybrid'` | required | all | TVD limiter for MUSCL reconstruction |
| `SLAU_VARIANT` | `'SLAU'`, `'HRSLAU2'` | required | all | SLAU flux variant |
| `RECON` | `'MUSCL'`, `'WENO'` | `'MUSCL'` | 3D, 2D | SLAU-family face reconstruction. `'WENO'` (WENO5-Z) needs `ORDER = 6` and `SCHEME = 'SLAU'` or `'Hybrid'` |
| `RIEMANN` | `'SLAU'`, `'LF'` | `'SLAU'` | 3D, 2D | Face flux of the SLAU-family kernels: SLAU (`SLAU_VARIANT`) or local Lax-Friedrichs. `'LF'` needs `SCHEME = 'SLAU'` or `'Hybrid'` |
| `RK` | `3`, `4` | required | all | Runge-Kutta stages (TVD-RK3 or classical RK4) |
| `RESCALE` | `True`, `False` | required | all (`True`: 3D only) | SBLI reference-state rescaling |

### Precision

See [Precision Modes](precision.md) for how to use these and which combinations are allowed.

| Variable | Values | If omitted | Solvers | Effect |
|----------|--------|------------|---------|--------|
| `PREC` | `'FP64'`, `'DF'`, `'FP32'` | `'FP64'` | DF: 3D, 2D; FP32: 2D | Precision of the whole solver state. `'DF'`: double-float (FmaX); `'FP32'`: single precision |
| `KEEP_PREC` | `'FP64'`, `'MIXED'` | `'FP64'` | 3D | KEEP flux in difference-first mixed precision (FP64 state). Needs `SCHEME = 'KEEP'`, `PREC = 'FP64'` |
| `WENO_PREC` | `'FP64'`, `'W32P64'`, `'MIXED'` | `'FP64'` | 3D, 2D | Precision inside WENO5-Z. Has an effect only with `RECON = 'WENO'`; needs `PREC = 'FP64'` |
| `OUTPUT_PRECISION` | `4`, `8` | `4` | all | VTK output float size (real*4 or real*8). Independent of `PREC`. Single precision cannot resolve 6th-order convergence trends or tight Cf tolerances, so the EVC/BL/OS validation tests set `8` |

### Boundaries, parallelisation, I/O

| Variable | Values | If omitted | Solvers | Effect |
|----------|--------|------------|---------|--------|
| `BC_X` | `True`, `False` | `True` | all | Wall/inflow BCs in x (`False` → periodic) |
| `BC_Y` | `True`, `False` | `True` | all | Same for y |
| `BC_Z` | `True`, `False` | `False` | 3D | Same for z |
| `COMMZ` | `True`, `False` | `False` | 3D | z-direction MPI halo decomposition with overlapped communication. Cannot be combined with `RESCALE = True` |
| `MPI` | `'CPU'`, `'GPU'` | `'CPU'` | 3D | z-halo transport with `COMMZ`: through pinned host buffers (`'CPU'`) or device buffers passed to a CUDA-aware MPI (`'GPU'`) |
| `BC_FORCING` | `True`, `False` | `False` | 3D (SWLBLI) | Time-dependent blowing/suction strip in `set_bc`. `RESCALE = True` unsupported |
| `RESTART` | `True`, `False` | required | all | Read the initial condition from a checkpoint |
| `ORDER_IO` | int | — | all | Ghost-cell count for I/O interpolation; set it to `ORDER // 2 - 1` |

### 2D_solver only

| Variable | Values | If omitted | Effect |
|----------|--------|------------|--------|
| `VISCOSITY` | `'Sutherland'`, `'Const'` | `'Sutherland'` | Viscosity law; `'Const'` uses `mu0` from `mod_globals.f90` |
| `SOURCE` | `True`, `False` | `False` | Cell sources (body force, friction, cooling). Needs `VISC = 'NS'` and periodic x and y; the case supplies `set_force` and `fric`, `cool`, `p0` |
| `OUTPUT_RAW` | `True`, `False` | `False` | Write the interior state as raw float64 `data/Q#####.dat` instead of VTK |
| `FLUCT` | `True`, `False` | `False` | Thermal fluctuations (Landau-Lifshitz stochastic fluxes). Needs `VISC = 'NS'`, `VISCOSITY = 'Const'`, `VISC_ORDER = 2`, `RK = 3`, periodic x and y; `kB` and `seed` in `mod_globals.f90` |

The build stops with a message from `src/mod_constant.f90.fypp` when a combination is not
allowed (for example `RECON = 'WENO'` with `ORDER = 4`).

### Example: NSTGV config.fypp

```python
#:set VISC         = 'NS'
#:set SCHEME       = 'SLAU'
#:set ORDER        = 6
#:set BC_X         = False
#:set BC_Y         = False
#:set BC_Z         = False
#:set RESCALE      = False
#:set RK           = 3
#:set COMMZ        = False
#:set RESTART      = False
#:set TVD          = 'hybrid'
#:set SLAU_VARIANT = 'HRSLAU2'
#:set ORDER_IO     = ORDER // 2 - 1
#:set OUTPUT_PRECISION = 4
```

---

## mod_globals.f90 Reference

This file is **not** preprocessed by fypp. Edit it directly; it is compiled as plain Fortran.

### Grid

| Parameter | Description |
|-----------|-------------|
| `nx`, `ny`, `nz` | Number of grid points (including ghost cells) |
| `Lx`, `Ly`, `Lz` | Domain lengths |

### Physical parameters

| Parameter | Description |
|-----------|-------------|
| `Re` | Reynolds number |
| `M0` | Mach number |
| `gamma` | Ratio of specific heats |
| `Pr` | Prandtl number |
| `R` | Gas constant (J/kg/K) |

### Time stepping

| Parameter | Description |
|-----------|-------------|
| `CFL` | CFL number (sets `dt` implicitly) |
| `dt` | Time-step size |
| `np` | Output interval (steps between VTK writes) |
| `nt` | Total number of output intervals (total steps = `np * nt`) |

### GPU thread-block sizes

| Parameter | Kernel direction | Typical value |
|-----------|-----------------|---------------|
| `threadsE` | x-direction flux | `dim3(32,1,1)` |
| `threadsF` | y-direction flux | `dim3(32,4,1)` |
| `threadsG` | z-direction flux | `dim3(32,1,4)` |
| `threadsEv` | x-direction viscous | `dim3(32,1,1)` |
| `threadsFv` | y-direction viscous | `dim3(32,4,1)` |
| `threadsGv` | z-direction viscous | `dim3(32,1,4)` |

Thread-block sizes must be tuned to the GPU architecture and grid size for best occupancy.

---

## Internal Dispatch Encoding (mod_constant.f90)

`src/mod_constant.f90.fypp` is generated per-case into `build/mod_constant.f90`. It encodes `config.fypp` choices as Fortran `parameter` constants using the **type kind** (not the value) as a dispatch flag. All values are `0`; only the kind matters at compile time.

| Parameter | kind=2 | kind=4 | kind=8 |
|-----------|--------|--------|--------|
| `id_visc` (integer) | Euler | Navier-Stokes | LES |
| `id_accuracy` (integer) | 2nd order | 4th order | 6th order |
| `id_tvd` (integer) | no TVD | tvd | hybrid |
| `id_slau` (integer) | SLAU | HRSLAU2 | LF (`RIEMANN = 'LF'`) |
| `id_rescale` (integer) | off | on | — |
| `id_bc_x/y/z` (integer) | periodic | wall/inflow | — |
| `id_scheme` | integer(2) = KEEP | real(2) = SLAU | real(8) = Hybrid |

`id_recal` (restart flag) is a Fortran `logical` (`.true.` / `.false.`).

---

## Rebuild Workflow

After editing `config.fypp`:

```bash
cmake --build build -j
```

CMake detects the change and re-runs fypp on every affected template before recompiling. A full rebuild is not needed — only the changed modules are recompiled.

After editing `mod_globals.f90`:

```bash
cmake --build build -j
```

The module is recompiled and all files that `use mod_globals` are relinked.

---

## Worked Example: Switch NSTGV from SLAU to Hybrid Scheme

The Hybrid scheme blends KEEP and SLAU using the Ducros dilatation sensor — it is well-suited to flows with mixed smooth and shocked regions.

1. Open `3D_solver/NSTGV/config.fypp`.
2. Change the `SCHEME` line:

```diff
-#:set SCHEME = 'SLAU'
+#:set SCHEME = 'Hybrid'
```

3. Rebuild:

```bash
cd 3D_solver/NSTGV
cmake --build build -j
```

4. Run:

```bash
cd build && mpirun -n 2 ./a.out
```

CMake automatically selects `calc_hybrid_kernel.f90.fypp` and `calc_hybrid_kernel_internal.f90.fypp` for compilation. No other files need to be changed.

---

## Adding a New Case

### 3D Cartesian

```bash
cp -r 3D_solver/NSTGV 3D_solver/MYCASE
```

Then edit:
1. `mod_globals.f90` — grid size, domain lengths, physical parameters, thread blocks
2. `set.f90` — grid generation, initial conditions, boundary condition calls
3. `config.fypp` — VISC, SCHEME, ORDER, BC_X/Y/Z, etc.
4. `calc.sh` — MPI rank count

Build and run:

```bash
cd 3D_solver/MYCASE
cmake -B build && cmake --build build -j
cd build && mpirun -n 2 ./a.out
```

### 2D

```bash
cp -r 2D_solver/OS 2D_solver/MYCASE
```

Same edit pattern. Run with `mpirun -n 2 ./a.out`: the even rank computes and the odd rank writes the output, so a single rank produces no files.
