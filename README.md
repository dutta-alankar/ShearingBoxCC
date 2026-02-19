# Cloud Crushing in a Stratified Shearing Box

A 3D hydrodynamic simulation of a dense cool cloud being disrupted by an ambient wind, embedded in a stratified galactic-disk shearing-box environment. The project is built on the [PLUTO](http://plutocode.ph.unito.it/) astrophysical gas-dynamics code.

---

## Physics Overview

The simulation models the **cloud-crushing problem** in the context of a galactic fountain. A spherical cold cloud (radius $R_\mathrm{cl}$) is launched vertically through the hot diffuse medium of the galactic disk. The gas dynamics are evolved in a **co-rotating shearing-box frame** that captures differential galactic rotation without simulating the full disk.

Key physical ingredients:

| Feature | Setting |
|---|---|
| Hydrodynamics | 3D compressible Euler equations (`HD`) |
| Geometry | Cartesian |
| Equation of state | Ideal gas, $\gamma = 5/3$ |
| Stratification | Vertical ($z$) density/pressure profile $\propto e^{-z^2/H^2}$ |
| Shearing box | Galactic differential rotation via Coriolis + tidal body forces |
| Radiative cooling | Tabulated cooling (`cooltable.dat`) |
| Tracer fluid | Passive scalar marking cloud material |
| Reconstruction | Linear (Van Leer limiter) |
| Time stepping | Runge–Kutta 2 (`RK2`) |
| Riemann solver | HLLC |

---

## Problem Parameters

Tuneable parameters set in `pluto.ini` and consumed through `g_inputParam[]`:

| Parameter | Symbol | Default value | Description |
|---|---|---|---|
| `MACH` | $\mathcal{M}$ | 1.5 | Mach number of the cloud relative to the hot background |
| `CHI` | $\chi$ | 100 | Cloud-to-background density contrast |
| `TCL` | $T_\mathrm{cl}$ | $2\times10^4$ K | Cloud temperature (also the cooling-function floor) |
| `HEIGHT` | — | 5.0 kpc | Vertical height of the cloud centre above the midplane |

Derived physical scales (computed by `prob-prepare.py`):

| Quantity | Expression | Value |
|---|---|---|
| Background temperature | $T_\mathrm{wind} = \chi\,T_\mathrm{cl}$ | $2\times10^6$ K |
| Cloud cooling time | $t_\mathrm{cool,mix}$ | set by `tcoolmBtcc` = 0.1 |
| Cloud radius | $R_\mathrm{cl}$ | derived from $t_\mathrm{cool,mix}$ and $v_\mathrm{wind}$ |
| Crush time | $t_\mathrm{cc} = \sqrt{\chi}\,R_\mathrm{cl}/v_\mathrm{wind}$ | $\sim\sqrt{100}$ code units |

---

## Code Units

Defined in `definitions.h` and derived in `prob-prepare.py`:

| Unit | Symbol | Value |
|---|---|---|
| Density | `UNIT_DENSITY` | $3.090\times10^{-27}$ g cm$^{-3}$ |
| Length | `UNIT_LENGTH` | $4.734\times10^{20}$ cm ($\approx153$ pc) |
| Velocity | `UNIT_VELOCITY` | $3.171\times10^{7}$ cm s$^{-1}$ ($\approx317$ km s$^{-1}$) |

One code length unit equals the cloud radius $R_\mathrm{cl}$.

---

## Shearing-Box Parameters

Galactic orbital parameters at a galactocentric radius of ~6 kpc, derived using the McGaugh galaxy rotation-curve model (see `McGaughGalaxyModel.py`):

| Constant | Symbol | Value | Description |
|---|---|---|---|
| `SB_OMEGA` | $\Omega_0$ | $1.92\times10^{-2}$ (code) | Local orbital angular frequency |
| `SB_Q` | $q$ | 1.03 | Shear parameter $q = -d\ln\Omega/d\ln R$ |

The pressure scale height is $H = \sqrt{2/\gamma}\,c_s/\Omega_0$.

---

## Computational Domain

Configured in `pluto.ini`:

| Direction | Range (code units) | Cells | Boundary conditions |
|---|---|---|---|
| $x$ (radial) | $[-8, +8]$ $R_\mathrm{cl}$ | 256 | Shearing-box (both ends) |
| $y$ (azimuthal) | $[-8, +8]$ $R_\mathrm{cl}$ | 256 | Periodic |
| $z$ (vertical) | $[20, 80]$ $R_\mathrm{cl}$ | 960 | User-defined (outflow) |

The vertical domain is offset so the cloud launch point ($z \approx$ `HEIGHT`) sits well inside the box. The domain is not centred on the midplane; it captures the upper galactic halo region into which the cloud is ejected.

---

## Initial Conditions (`init.c`)

- **Background**: Stratified density and pressure following $\rho, p \propto \exp\!\left(-\tfrac{z^2 - z_0^2}{H^2}\right)$, where $z_0$ is the cloud offset.
- **Cloud**: A sphere of radius $1\,R_\mathrm{cl}$ centred at `HEIGHT`, with density enhanced by factor $\chi = 100$ relative to the background at the same height.
- **Velocity**:
  - Shear flow: $v_y = -q\,\Omega_0\,x$
  - Cloud launched with unit vertical velocity ($v_z = 1$ code unit) to model upward motion through the disk-halo interface.
  - Background gas has only small-amplitude noise ($10^{-6}$).
- **Tracer**: Set to 1 inside the cloud, 0 outside.
- **Boundaries**: Top and bottom ($z$) boundaries copy the inner-most active-cell values and maintain background stratification; a temperature floor at $T_\mathrm{cl}$ is enforced on both.

---

## Radiative Cooling (`radiat.c`)

Cooling is handled via a tabulated function read from `cooltable.dat` at runtime. The cooling rate applied is:

$$\dot{e}_\mathrm{cool} = -n_H^2\,\Lambda(T)\;\times\;\underbrace{\left(1 - \cosh^{-1}\!\left[\left(\tfrac{T}{T_\mathrm{floor}}\right)^{12}\right]\right)}_{\text{floor cutoff}}\;\times\;\underbrace{\cosh^{-1}\!\left[\left(\tfrac{T}{T_\mathrm{ceil}}\right)^{12}\right]}_{\text{ceiling cutoff}}$$

where $T_\mathrm{floor} = T_\mathrm{cl}$ (from `TCL`) and $T_\mathrm{ceil} = \chi\,T_\mathrm{cl}$ (the wind temperature). This prevents the background wind from cooling. The effective cooling curve can be visualised with `cooling-cut.py`.

---

## User-Defined Output Variables (`userdef_output.c`)

Four derived fields are saved alongside the primitive variables:

| Variable name | Quantity | Expression |
|---|---|---|
| `Temp` | Temperature | $T = (p/\rho)\,\mu m_p / k_B$ [K] |
| `ndens` | Number density | $n = \rho / (\mu m_p)$ [cm$^{-3}$] |
| `PbykB` | Pressure / $k_B$ | $p\,\rho_\mathrm{u}\,v_\mathrm{u}^2 / k_B$ [K cm$^{-3}$] |
| `mach` | Mach number | $|\mathbf{v}| / c_s$ |

---

## Optional Frame Boost (`apply_boost.c`)

When `BOOST YES` is set in `definitions.h`, the simulation frame is periodically shifted to track the rising cloud centre of mass. Each timestep:

1. The tracer-weighted vertical centre-of-mass velocity $v_{z,\mathrm{cl}}$ is computed via MPI reduction.
2. If the highest tracer-tagged cell approaches the top of the domain (within 90% of the box height), the entire velocity field is boosted by $-v_{z,\mathrm{cl}}$.
3. A cumulative displacement `g_boost_travel` adjusts all height-dependent quantities (gravity, stratification, boundary conditions).

This allows the cloud to be followed throughout its trajectory without domain remapping.

---

## Galaxy Rotation Curve Model (`McGaughGalaxyModel.py`)

`McGaughGalaxyModel` implements the McGaugh (2018/2019) Milky Way mass model using the Radial Acceleration Relation (RAR / MOND interpolation function) to fit the observed rotation curve. Components:

- **Bulge**: Hernquist profile ($M_\mathrm{bulge} = 1.1\times10^{10}\ M_\odot$, $a = 0.7$ kpc)
- **Stellar disk**: Freeman exponential disk ($M_* = 4.67\times10^{10}\ M_\odot$, $R_d = 2.15$ kpc)
- **Gas disk**: Extended exponential disk ($M_\mathrm{gas} = 1.2\times10^{10}\ M_\odot$, $R_g = 7$ kpc)
- **RAR correction**: $g_\mathrm{obs} = g_N / [1 - e^{-\sqrt{g_N/a_0}}]$

The class exposes `get_omega(r)`, `get_q(r)`, and `get_v_total(r)` for querying local orbital parameters at any galactocentric radius.

---

## Simulation Preparation (`prob-prepare.py`)

Run before building/running PLUTO to calculate and print the correct code-unit values. It:

1. Computes physical cloud radius $R_\mathrm{cl}$ from the cooling time constraint $t_\mathrm{cool,mix}/t_\mathrm{cc} = 0.1$.
2. Derives `UNIT_DENSITY`, `UNIT_LENGTH`, `UNIT_VELOCITY` for insertion into `definitions.h`.
3. Queries `McGaughGalaxyModel` for $\Omega$, $q$, and scale height $H$ at the chosen galactocentric radius (default 6 kpc) and height (5 kpc).
4. Prints recommended values for `SB_OMEGA`, `SB_Q`, `HEIGHT`, grid extents, and stop time.

---

## Output

| File/dir | Content |
|---|---|
| `snapshots/` | Binary double (`dbl`), VTK, and HDF5 (`.flt.h5`) dumps; also stores `definitions.h` and `pluto.ini` at run start |
| `Log_Files/` | Per-processor log files (`MULTIPLE_LOG_FILES YES`) |
| `analysis` cadence | Every 0.25 code time units |
| VTK cadence | Every 1.0 code time unit |

---

## Build & Run

### Dependencies

| Library | Version used |
|---|---|
| GCC | 10 |
| OpenMPI | 4 |
| HDF5 (MPI) | 1.12.0 |
| GSL | 2.4 |

### Build

```bash
cd /path/to/ShearingBoxCC
python PLUTO/setup.py   # configure (if needed)
make -j$(nproc)
```

The custom `local_make` appends HDF5 flags and links `apply_boost.o` automatically.

### Run (HPC — MPA Garching `freya` cluster)

```bash
sbatch slurm-script
```

The SLURM script requests **8 nodes × 40 tasks = 320 MPI ranks** on the `p.24h` partition. It automatically creates `snapshots/` and `Log_Files/` directories and copies the configuration files alongside the output.

---

## Repository Structure

```
ShearingBoxCC/
├── definitions.h        # Compile-time physics & unit switches
├── init.c               # Initial & boundary conditions, body force
├── radiat.c             # Tabulated radiative cooling source term
├── userdef_output.c     # User-defined derived output quantities
├── apply_boost.c        # Optional frame-boost to track rising cloud
├── main.c               # Entry point (wraps PLUTO main)
├── pluto.ini            # Runtime grid, solver, output, and parameter settings
├── local_make           # Extra compiler/linker flags (HDF5, boost object)
├── local_pluto.h        # Declarations for boost globals
├── local_gvars.h        # Definitions of boost global variables
├── prob-prepare.py      # Pre-run helper: compute code units & grid parameters
├── cooling-cut.py       # Visualise effective cooling curve with T cutoffs
├── McGaughGalaxyModel.py# Milky Way rotation curve model (McGaugh + RAR)
├── cooltable.dat        # Tabulated cooling function Λ(T)
├── slurm-script         # SLURM job submission script (MPA freya cluster)
├── simple-vis.pvsm      # ParaView state file for quick visualisation
└── PLUTO/               # PLUTO source tree (unmodified upstream)
```
