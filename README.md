# PeleC Argon Shock — M≈5.03 Normal Shock in Argon

Reproduces the SPLAY `argon_shock_ppm_navier_stokes` reference case (n=2000,
PPM + full Navier-Stokes) in PeleC as a quasi-1D problem (2D domain, periodic y).

---

## Changes to the PeleC/AMReX source tree

These are the **only** modifications to files outside `pelec_argon_case/`.
Everything else is self-contained in this directory.

### 1. `PeleC/Submodules/PelePhysics/Source/PhysicsConstants.H`  ← **required**

Two constants were changed from their air defaults to argon values:

```cpp
// Before (air defaults):
static constexpr amrex::Real gamma = 1.4;
static constexpr amrex::Real AIRMW = 28.97;

// After (argon):
static constexpr amrex::Real gamma = 5.0 / 3.0;  // monatomic
static constexpr amrex::Real AIRMW = 39.948;      // g/mol
```

`AIRMW` is used by the `GammaLaw` EOS for all thermodynamic quantities
(e.g. `p = ρ R_specific T`, `c_v = R_specific / (γ−1)`).  Without this change
the EOS uses the wrong molecular weight and all temperatures/pressures are wrong.

`gamma` is also read from the input file via `eos.gamma`, but `PhysicsConstants.H`
sets the compile-time default used internally throughout PeleC and PelePhysics.

### 2. `pelec_argon_case/prob.H`  (problem-local, no PeleC source change)

Custom problem-specific functions implemented via PeleC's extension hooks:

| Function | Purpose |
|---|---|
| `pc_initdata` | Tanh blending between post-shock (left) and pre-shock (right) states |
| `bcnormal` | Fixed post-shock inflow on the left (`Hard`) boundary |
| `ProblemSpecificFunctions::problem_modify_transport_coeffs` | 4th-order polynomial argon viscosity μ(T) and conductivity λ(T) replacing the ConstTransport placeholder |

The transport polynomials (valid 200–5000 K) match those used by SPLAY
(`transport_coeffs.hpp`), converted from SI to CGS:

```
μ(T) [g/(cm·s)] = 2.3566e-5 + 7.2985e-7·T − 1.1049e-10·T² + ...
λ(T) [erg/(cm·s·K)] = 187.68 + 5.8041·T − 8.7878e-4·T² + ...
```

`UMZ` (z-momentum) is guarded with `#if AMREX_SPACEDIM == 3` so the same
`prob.H` compiles for both DIM=2 and DIM=3.

---

## Directory contents

```
pelec_argon_case/
  GNUmakefile              Build configuration (DIM=2, MPI, GammaLaw, Constant transport)
  Make.package             Registers prob.H, prob_parm.H, prob.cpp with the build system
  prob.H                   pc_initdata, bcnormal, power-law transport override
  prob_parm.H              ProbParmDevice struct (IC/BC state values)
  prob.cpp                 amrex_probinit (reads inputs file → prob_parm)
  argon_shock_n2000.inp    Runtime inputs (geometry, numerics, output, problem params)
  process_pelec.py         Post-processing: reads AMReX plotfile, saves .npy, plots profile
```

---

## Build

Prerequisites: GCC (or Clang via `mpicxx`), Open MPI, GNU Make.

```bash
cd pelec_argon_case
make -j8
```

Key `GNUmakefile` settings:

| Variable | Value | Reason |
|---|---|---|
| `DIM` | `2` | Quasi-1D: y is a dummy periodic direction; 2D is ~4× faster than 3D at same nx |
| `USE_MPI` | `TRUE` | Parallel execution across cores |
| `Eos_Model` | `GammaLaw` | Ideal gas with compile-time γ and MW |
| `Transport_Model` | `Constant` | Placeholder; overridden at runtime by `prob.H` power-law |
| `USE_EB` | *(auto)* | Compiled in by default; uses `all_regular` geometry (no geometry overhead) |

The build produces `PeleC2d.gnu.MPI.ex`.

To rebuild from scratch after changing `DIM` or any compile-time constant:

```bash
make realclean && make -j8
```

---

## Run

```bash
mpirun -np 8 ./PeleC2d.gnu.MPI.ex argon_shock_n2000.inp > run.log 2>&1 &
```

Adjust `-np` to match available physical cores.  Expected runtime: **~1 minute**
on 8 cores (13,056 steps × ~4 ms/step).

### Critical input parameters

| Parameter | Value | Why |
|---|---|---|
| `pelec.fixed_dt = 1.789e-13` | Fixed timestep [s] | PeleC's adaptive dt enforces the 3D parabolic stability criterion (dt ∝ dx²/3D_thermal), which is 9× smaller than the convective CFL at this resolution. Setting `fixed_dt` to the convective CFL value matches SPLAY's `viscous_dt: false` behaviour. |
| `pelec.use_flattening = 0` | Disable CW84 flattening | Flattening reverts the PPM reconstruction to 1st-order at shocks, smearing the resolved structure. Must be off to see the physical shock thickness. |
| `pelec.ppm_type = 1` | PPM reconstruction | Matches SPLAY `inviscid_scheme: ppm`. |
| `pelec.diffuse_vel = 1` | Viscous stress | Navier-Stokes (not Euler). |
| `pelec.diffuse_temp = 1` | Heat conduction | Navier-Stokes. |
| `amr.n_cell = 2000 2` | Grid | 2000 cells in x (Δx=3.8 nm), 2 in y (dummy periodic). |
| `amr.blocking_factor = 2` | Box sizing | Minimum divisor compatible with 2 y-cells. |
| `amr.max_grid_size = 128` | Box splitting | Creates ~16 boxes; each MPI process gets 1–2. |

### Physical setup (CGS units in inputs file)

| Quantity | Post-shock (left) | Pre-shock (right) |
|---|---|---|
| Pressure | 1.5688×10⁸ dyne/cm² | 5×10⁶ dyne/cm² |
| Temperature | 2632.25 K | 300 K |
| Velocity | 116 890 cm/s | 0 |
| Density | 0.028635 g/cm³ | 0.008008 g/cm³ |

Domain: 7.6004 µm × 0.76 µm (x × y).  Shock initialized at x=3 µm with a
tanh half-width of 50 nm.  Stop time: 2.3352 ns (shock exits just before 2.8 ns).

---

## Post-processing

```bash
# Process final plotfile, save .npy files and figure
python3 process_pelec.py plt13055 --save pelec_shock.png

# Specify a different window width [µm]
python3 process_pelec.py plt13055 --window 0.2 --save pelec_shock_wide.png

# Auto-find latest plt*
python3 process_pelec.py --save pelec_shock.png
```

`process_pelec.py` requires only `numpy` and `matplotlib` (no `yt` or `amrex`
Python package needed — it reads the AMReX binary format directly).

### Output files

| File | Contents |
|---|---|
| `pelec_shock.npz` | All arrays bundled: load with `np.load('pelec_shock.npz')` |
| `x_m.npy` | Cell-centre x coordinates [m] |
| `x_rel_um.npy` | x − x_shock [µm], centred where T = 1500 K |
| `rho_kgm3.npy` | Density [kg/m³] |
| `p_Pa.npy` | Pressure [Pa] |
| `T_K.npy` | Temperature [K] |
| `u_ms.npy` | x-velocity [m/s] |

The script also prints the 10–90% ΔT shock thickness (expected ~40–50 nm at n=2000).
