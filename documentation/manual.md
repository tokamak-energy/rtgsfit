# RT-GSFit manual

RT-GSFit (Real-Time Grad-Shafranov Fit) reconstructs the plasma equilibrium of a tokamak, in well
under a millisecond, from magnetic measurements and PF coil currents. It ran in the ST40 Plasma
Control System (PCS) for shape control in the November 2025 campaign. This manual describes
RT-GSFit v2: the algorithm, the names used for every quantity, the C library, the Python package
that builds the preshot and replays pulses, and how data is stored.

Contents

1. [Overview](#1-overview)
2. [Conventions](#2-conventions)
3. [Glossary](#3-glossary)
4. [The algorithm](#4-the-algorithm)
5. [The preshot](#5-the-preshot)
6. [The C library](#6-the-c-library)
7. [The Python package](#7-the-python-package)
8. [Settings](#8-settings)
9. [Storage: MDSplus and local files](#9-storage-mdsplus-and-local-files)
10. [Verification](#10-verification)
11. [Migrating from v1](#11-migrating-from-v1)
12. [Future work](#12-future-work)
13. [References](#13-references)

The names of every stored quantity are listed in [data_dictionary.md](data_dictionary.md), which is
generated from `python/rtgsfit/data_dictionary.py`. The coding style is in
[style_guide.md](style_guide.md).

---

## 1. Overview

RT-GSFit is split in two, because a real-time code must do as little as possible while the plasma
is running:

| | Preshot (before the pulse) | Real time (every PCS cycle) |
|---|---|---|
| Language | Python (`python/rtgsfit`) | C (`c/src`) |
| Inputs | Machine description, sensor geometry, settings | `constraint_measured`, `coil_current`, last `psi_norm` and `mask` |
| Work | Greens functions, the Grad-Shafranov operator, weighted response matrices, ... | One least-squares fit, one Poisson solve, null and boundary search |
| Output | The preshot: `PRESHOT.*` in MDSplus, compiled into C as constants | The equilibrium of this cycle |
| Allocation | Any | None: all memory is static |

The preshot is computed by a **database reader** (GSFit for ST40, FreeGSNKE + GSFit for the
MAST-U-like example, or the built-in analytic model), stored by a **database writer** (MDSplus,
local `.npz` or C source), and then compiled into `librtgsfit.so`, or into the PCS, as `const`
arrays and `enum` sizes. RT-GSFit has the same layout as [GSFit](https://github.com/tokamak-energy/gsfit):
hierarchical JSON settings, `database_readers/` and `database_writers/`, and results stored with GSFit's
IMAS-style node names.

A **replay** runs the compiled C library from Python on recorded (or synthetic) measurements,
exactly as the PCS would, and stores every input and output. The tests are replays (section 10).

RT-GSFit iterates *in time*: each call to `rtgsfit()` does one Picard iteration, starting from the
`psi_norm` and `mask` of the previous call. At the PCS cycle rate the equilibrium changes little
from one call to the next, so one iteration per cycle is enough to track it. A replay with
`replay/repeat > 1` calls `rtgsfit()` several times per time slice, to study convergence.

## 2. Conventions

**Coordinates.** Right-handed cylindrical (R, phi, Z), COCOS 13 [Sauter and Medvedev 2013]. Flux
`psi` is total poloidal flux in weber in every newly built case, including the analytic reference,
synthetic flux-loop measurements, preshot and C solver. Exported fluxes are also in weber.
`PRESHOT.INFO:PSI_TO_WB` is 1 for new preshots; 2 pi is supported only for older analytic
archives that used Wb/rad. Raw `INPUT` signals and embedded legacy preshot tables retain their
original units for reproducing those historical calls.
`INPUT:COCOS` identifies the exported convention; `INPUT:SCHEMA` identifies this result contract,
independently of the software's v2 version.
The poloidal angle increases counterclockwise from the outboard mid-plane.

**Units.** SI everywhere: m, A, Wb, T, A/m², s. Units are stored with every node.

**Grid.** The grid is rectangular with `N_R` columns at `GRID:R` and `N_Z` rows at `GRID:Z`,
uniformly spaced by `GRID:D_R` and `GRID:D_Z`. Grid arrays are stored flat, row-major `[N_Z, N_R]`:
grid point `(i_r, i_z)` has the flat index `i_z * N_R + i_r`. In Python,
`psi.reshape(N_Z, N_R)` gives the 2D array, and the results already store it as `[N_TIME, N_Z, N_R]`.

**Edge order.** The grid edge has `N_EDGE = 2 N_R + 2 N_Z - 4` points. They start at the
bottom-left corner `(R_min, Z_min)`, go up the left side, right along the top, down the right side
and left along the bottom: clockwise in the (R, Z) plane. v1 called the edge `LTRB`
(left-top-right-bottom); the order is unchanged.

**Matrices.** Written `[rows, columns]` and stored row-major in C and Python, except `fit_matrix`,
which is column-major because LAPACK expects that. Every preshot matrix follows this rule, so a mapping is always
`y = M x`. MATLAB reads MDSplus arrays column-major and so sees their transpose; the PCS transposes the two it needs,
`CONSTRAINT:SIGNAL2CON` and `COIL:SIGNAL2CUR`, once when it loads them (section 11.2).

**Sizes.** Every array size has a name `N_...` (section 6.3), and every C function takes an array
together with its length.

## 3. Glossary

The fit solves `fit_matrix fit_dof ≈ fit_target`. Descriptive names supersede issue #68's
`a_matrix`, `x_vec` and `b_vec`; only the fitted unknowns are degrees of freedom. X-points are `xpt`.
See also the [source and variable reference](code_reference.md).

A *signal* (`mag_signal`, `coil_signal`) is named after a PCS channel; a *constraint* or *coil current* is named after a
row of the preshot (`CONSTRAINT:NAMES`, `COIL:NAMES`). `rtgsfit()` takes only the latter: the caller maps the signals
with `CONSTRAINT:SIGNAL2CON` and `COIL:SIGNAL2CUR` first (section 4.1).

| Symbol (code name) | Size | Definition |
|---|---|---|
| `mag_signal` | `N_MAG_SIGNAL` | PCS magnetic signals, in the order of `PRESHOT.CONSTRAINT:MAG_SIGNALS`. They include signals used only to replace faulty sensors. The caller maps them to `constraint_measured`; C never sees them. (v1: `meas_pcs`) |
| `coil_signal` | len(`COIL:COIL_SIGNALS`) | PCS coil signals, in the order of `PRESHOT.COIL:COIL_SIGNALS` (PSU currents, Rogowski wires). The caller maps them to `coil_current`; C never sees them. |
| `coil_current` | `N_COIL` | PF coil circuit currents passed to `rtgsfit()`: `coil_current = COIL:SIGNAL2CUR @ coil_signal`. (v1: `coil_curr`) |
| `constraint_measured` | `N_CONSTRAINT` | Constraint values from the measurements, passed to `rtgsfit()`: `constraint_measured = CONSTRAINT:SIGNAL2CON @ mag_signal`. Flux loops, then Bp probes, then Rogowski coils. |
| `constraint_reconstructed` | `N_CONSTRAINT` | The same constraints computed from the fitted equilibrium. |
| `fit_target` | `N_FIT_TARGET` | Right-hand side of the least-squares problem: the weighted constraints minus the coil contribution, then `N_REG` zeros for the regularisation rows. (v1: `meas`) |
| `fit_matrix` | `[N_FIT_TARGET, N_FIT_DOF]` | The weighted response of every row of `fit_target` to every entry of `fit_dof`. (v1: `g_coef_meas_w`) |
| `fit_dof` | `N_FIT_DOF` | Fitted values in physical units, not weighted: `N_PLASMA` plasma DOFs, then `N_PASSIVE` passive DOFs. (v1: `coef`) |
| `fit_prediction` | `N_FIT_TARGET` | `fit_matrix fit_dof`, the prediction of `fit_target`. (v1: `meas_model`) |
| `basis` | `[N_PLASMA, N_GRID]` | Plasma current basis functions (section 4.2). |
| `j_phi` | `N_GRID` | Toroidal plasma current density. |
| `psi` | `N_GRID` | Total poloidal flux: coils + passives + plasma. (v1: `flux_total`) |
| `psi_plasma` | `N_GRID` | Flux of the plasma current alone. (v1: `flux_pls`) |
| `psi_norm` | `N_GRID` | Normalised flux: 0 on the magnetic axis, 1 on the boundary and outside the plasma. (v1: `flux_norm`) |
| `mask` | `N_GRID` | 1 inside the plasma core, 0 outside. |
| `axis_psi`, `axis_r`, `axis_z` | scalar | The magnetic axis: the o-point with the largest `psi`. (v1: `mag_axis_flux`, `r_mag_axis`, `z_mag_axis`) |
| `xpt_r`, `xpt_z`, `xpt_psi`, `xpt_n` | `N_XPT_MAX` | X-points, sorted by descending `psi`; only the first `xpt_n` are valid. (v1: `xpt_flux`) |
| `limiter_psi` | scalar | The largest `psi` on the limiter points visible from the axis. |
| `boundary_psi` | scalar | Flux on the plasma boundary. (v1: `flux_boundary`, `lcfs_flux`) |
| `xpt_diverted` | scalar | 1 if an x-point sets the boundary, 0 if the plasma is limited. |
| `ip` | scalar | Plasma current. (v1: `plasma_current`) |
| `chi_sq_magnetic`, `chi_sq_total` | scalar | `sum (fit_target - fit_prediction)²` over the constraint rows, and over every row. (v1: `chi_sq_err`) |
| `edge` | `N_EDGE` | The grid points on the edge of the grid. (v1: `LTRB`) |
| `G_...` | | Greens functions: `X:G_Y` is the response of X to unit Y, e.g. `GRID:G_COIL` is `psi` on the grid per ampere in each coil. |

## 4. The algorithm

The method follows LIUQE [Moret et al. 2015]. One call of `rtgsfit()` does the 12 steps below
(they are numbered in `c/src/rtgsfit.c` and timed separately, section 6.4).

### 4.1 Constraints and `fit_target`

The caller maps two sets of signals before calling `rtgsfit()`. Rows are outputs and columns are
inputs. For one time step:

    constraint_measured = mag_signal_to_constraint @ mag_signal
    coil_current        = coil_signal_to_current   @ coil_signal

| Mapping | RTGSFIT preshot node | PCS Simulink Gain (parameter) |
|---|---|---|
| `mag_signal_to_constraint` | `CONSTRAINT:SIGNAL2CON` | `signal2con` (`RTGSFIT_signal2con`) |
| `coil_signal_to_current` | `COIL:SIGNAL2CUR` | `signal2cur` (`RTGSFIT_signal2cur`) |

Both matrices stay in the preshot so their rows match the Greens functions. The short names fit the
12-character MDSplus limit. The PCS transposes each matrix once on read for the Simulink `K*u`
gains (section 11.2). The PSS template therefore needs `RTGSFIT.SIGNAL2CON` and `RTGSFIT.SIGNAL2CUR`
in Gain orientation. A working sensor can pass straight through; a faulty Rogowski can instead be
estimated from neighbouring flux-loop voltages. Either way,
`constraint_measured` is the value supplied to the fit; `constraint_reconstructed` is the fitted
value for the same constraint, in the same units. The coil mapping describes wiring, not a sensor fault.

`prepare_fit_target()` in `c/src/measurement_processing.c` does the rest of this step.
It takes the coil response and weights as explicit checked array/length pairs, and has no preshot
dependency. The coils' contribution is known, so it is subtracted, and every row is weighted by
`FIT:WEIGHT = 1 / uncertainty`:

    fit_target[i] = FIT:WEIGHT[i] (constraint_measured[i] - (CONSTRAINT:G_COIL coil_current)[i])   for i < N_CONSTRAINT
    fit_target[i] = 0                                                                              for the N_REG regularisation rows

The historical name `b_vec` meant this weighted right-hand side, not the DOFs and not a
magnetic-field vector. Weighting scales the target and the matching rows of `fit_matrix`;
it does not scale the unknown `fit_dof`. The four distinct spaces are:

| Quantity | Stored result | Interpretation |
|---|---|---|
| `constraint_measured` | `CONSTRAINTS.<family>.ALL:MEASURED` | Sensor-replaced measurements in physical units, with the coil contribution still included |
| `fit_target` | `FIT:TARGET` | Coil-subtracted measurements divided by uncertainties, plus zero regularisation targets |
| `fit_dof` | `FIT:DOF_VALUES` | Fitted plasma and passive amplitudes in their physical units; identified by `DOF_NAMES` and `DOF_UNITS` |
| `fit_prediction` | `FIT:PREDICTION` | Weighted model response in the same row space as `fit_target`, including regularisation |

`N_FIT_TARGET` counts equations; `N_FIT_DOF` counts unknowns. They need not be equal.
LAPACK overwrites its RHS buffer with the solution, but the solver uses a disposable
`fit_target_lapack` copy so the original weighted target remains available for residuals.

### 4.2 Current model

`GRID:MASK_LIMITER` is a **fixed geometry mask**, not the instantaneous plasma shape and not
just an exclusion of the outer grid edge. It is 1 where plasma current is geometrically allowed
and 0 in excluded regions. For ST40, GSFit supplies the ELMAG vacuum-vessel contour; the mask
includes its interior plus grid points within half a grid diagonal of limiter samples.
The separate, evolving `mask` identifies the plasma core from the reconstructed flux.

Inside the plasma core (`mask` = 1 and `GRID:MASK_LIMITER` = 1) the toroidal current density is

    j_phi = fit_dof[0] basis_0 + fit_dof[1] basis_1 + fit_dof[2] basis_2

| `fit_dof` name | Basis function | Meaning |
|---|---|---|
| `P_PRIME` | `(1 - psi_norm) R` | p' term of the Grad-Shafranov equation, linear in `psi_norm` |
| `FF_PRIME_MU0` | `(1 - psi_norm) / R` | FF' / mu0 amplitude |
| `DELTA_Z` | `∂psi_norm / ∂Z` | A rigid vertical shift of the current; stabilises the vertical position |

and zero outside. The `psi_norm` and `mask` are those of the previous call, so the problem is
linear in `fit_dof`. This is the transpose of `T_yg` in eq. 61 of Moret et al.

The second coefficient is the old FF' amplitude divided by mu0. Multiplying it by mu0 recovers
the old amplitude (`FIT:FF_PRIME` in the offline output). `GRID:INV_R` no longer contains mu0;
`EDGE:INV_MU0_R` still does, because the Poisson boundary calculation requires it. The first
three coefficients have units A/m^3, A/m and A/m respectively, so they must not be labelled
dimensionless. `FIT:DOF_UNITS` records this mixed-unit contract.

The passive structures (vessel, passive plates, ...) have `N_PASSIVE` degrees of freedom: currents
in individual passive elements, or eigenmodes of the vessel such as `IVC_EIG_01`. They are the last
entries of `fit_dof`. Regularisation rows (`N_REG`) penalise passive currents that the measurements
do not constrain.
`PRESHOT.FIT:DOF_UNITS` records the unit of every plasma and passive DOF. For GSFit passives, an
eigenmode amplitude is in amperes; a constant-current-density amplitude is in A/m^2. The result
`FIT:DOF_UNITS` is copied from that preshot metadata.

### 4.3 The least-squares fit

    fit_matrix = [ FIT:G_GRID basisᵀ | FIT:G_PASSIVE ]        [N_FIT_TARGET, N_FIT_DOF]

`FIT:G_GRID [N_FIT_TARGET, N_GRID]` is the weighted response of `fit_target` to the current in each grid cell,
including the cell area `d_r d_z`, so the plasma columns are a single matrix product with the
`basis [N_PLASMA, N_GRID]`. The passive columns, `FIT:G_PASSIVE [N_FIT_TARGET, N_PASSIVE]`, do not
depend on the plasma and are fixed at preshot. Then

    minimise |fit_matrix fit_dof - fit_target|²

is solved with LAPACK `dgelss` (SVD). The workspace is static and generous enough for LAPACK's
blocked algorithm, so the result is identical to `LAPACKE_dgelss()` but with no allocation.

### 4.4 Plasma current and residual

    j_phi = sum_k fit_dof[k] basis_k,     ip = d_r d_z sum j_phi
    current_centroid_r = sum(j_phi R) / sum(j_phi)   (only if |ip| > SETTINGS:IP_MIN)
    fit_prediction = fit_matrix fit_dof
    chi_sq_magnetic = sum over constraint rows of (fit_target - fit_prediction)²
    constraint_reconstructed = CONSTRAINT:G_COIL coil_current + fit_prediction / FIT:WEIGHT

### 4.5 Poisson solve: the plasma flux

Both solvers answer the same question: given the fitted plasma current density `j_phi`,
what magnetic flux `psi_plasma` does it produce at each point of the R-Z grid? The equation
at an interior point relates its flux to the flux at its four neighbours. What changed is
how we solve those coupled equations, not the current, the grid or the boundary condition.

**The Grad-Shafranov equation.** Write $\psi$ for `psi_plasma`, the **total poloidal flux
in Wb** (COCOS 13). With the fitted current density as its source, the equation is

$$
\Delta^*\psi =
R\frac{\partial}{\partial R}\left(\frac{1}{R}\frac{\partial\psi}{\partial R}\right)
+ \frac{\partial^2\psi}{\partial Z^2}
= -2\pi\mu_0 R j_\phi .
$$

For flux per radian, `psi_per_radian = psi_plasma / (2 pi)` (COCOS 3 with the same
coordinate/sign conventions), the right-hand side would instead be `-mu0 R j_phi`.
That is not the convention of new analytic runs. The analytic large-aspect-ratio test uses
a Laplacian approximation to `Δ*`, but retains the same total-flux factor of `2 pi`.

The solve uses free-boundary conditions (psi produced by `j_phi` alone). Following von Hagenow and Lackner
(Moret et al. section 4.2):

1. Solve with `psi_plasma = 0` on the edge (a fixed-boundary solve).
2. Its normal derivative on the edge is a surface current. The edge Greens function
   `EDGE:G_EDGE` turns that into the true `psi_plasma` on the edge.
3. Solve again with that Dirichlet boundary condition.

**1. The five-point equation (old and new).** Let $i$ index radius and $j$ height, so
$\psi_{j,i}=\psi(R_i,Z_j)$, in the same order as the C grid. Multiply the equation by
$\Delta Z^2$. At each interior point the finite-difference equation is

$$
\underbrace{a_i^-(\psi_{j,i-1}-\psi_{j,i})+a_i^+(\psi_{j,i+1}-\psi_{j,i})}_{\text{radial differences}}
+\underbrace{\psi_{j-1,i}-2\psi_{j,i}+\psi_{j+1,i}}_{\text{vertical second difference}}
= f_{j,i}.
$$

Here the radial weights are `POISSON:R_MINUS` and `POISSON:R_PLUS`, and the source is
the current at that grid point:

$$
a_i^\pm=\left(\frac{\Delta Z}{\Delta R}\right)^2\frac{R_i}{R_i\pm\Delta R/2},
\qquad f_{j,i}=-2\pi\mu_0 R_i\,\Delta Z^2\,j_\phi(R_i,Z_j).
$$

The analytic test's Laplacian instead has $a_i^+=a_i^-=(\Delta Z/\Delta R)^2$.
On the grid edge the flux is prescribed (identity rows). The **old banded LU solver**
put all these equations in one matrix and factorised it before the pulse. At each solve
it reordered the right-hand side and swept forward through the lower factor and backward
through the upper factor to recover the grid-point values.

**2. The same equation in vertical sine modes (new solver).** For each fixed-boundary
solve, first subtract the known edge contributions from the right-hand side; call the
result $g_{j,i}$. Only the interior values are now unknown, with no unknown contribution
on the edges. At each radius, take the discrete sine transform over the interior heights.
With $M=N_Z-1$ vertical intervals, its definition for any interior column $v$ is

$$
S_{j,k}=\sin(\pi jk/M),\qquad
\widehat v_{k,i}=\sum_{j=1}^{M-1}S_{j,k}\,v_{j,i},\qquad k=1,\ldots,M-1.
$$

The key is what the **same vertical second difference** does to one sine pattern:

$$
S_{j-1,k}-2S_{j,k}+S_{j+1,k}=\lambda_k S_{j,k},\qquad
\lambda_k=-4\sin^2\!\left(\frac{\pi k}{2M}\right).
$$

For example, with just two interior heights, the sine patterns are proportional to
$(1,1)$ and $(1,-1)$. Their vertical second differences are $-1(1,1)$ and $-3(1,-1)$:
the shape stays the same, only its multiplier changes. The radial weights depend on $i$
but not on $j$, so they pass straight through the transform. The five-point equation
therefore becomes, for **each fixed mode $k$**,

$$
a_i^-\,\widehat\psi_{k,i-1}
+(\lambda_k-a_i^--a_i^+)\widehat\psi_{k,i}
+a_i^+\,\widehat\psi_{k,i+1}=\widehat g_{k,i}.
$$

Only $i-1$, $i$ and $i+1$ appear (omit an edge neighbour already included in $g$).
This is one tridiagonal system along **R**, not a solve at one particular **Z**.
On the ST40 grid ($N_R=33$, $N_Z=65$) there are
**63 independent systems with 31 radial unknowns each**. The C code solves them by
forward and backward sweeps (the Thomas algorithm; the systems are strictly diagonally
dominant). The inverse transform puts the patterns back together:
$\psi_{j,i}=(2/M)\sum_{k=1}^{M-1} S_{j,k}\widehat\psi_{k,i}$ in the interior.
The transforms are matrix products. All modes are kept, so the two solvers agree up to
round-off; this is not smoothing or a coarser grid. See [section 6.4](#64-timing) for
measured timings and PRs #103 and #105 for related solver work.

The sine table and the Thomas pivots depend only on the grid and the stencil.
`c/src/poisson_tables.c` computes them when the preshot is compiled into C, so they are not
stored in MDSplus. The C call forms `poisson_rhs = -POISSON_RHS_SCALE * j_phi`, where

    POISSON_RHS_SCALE = 2 pi mu0 R d_z²                 (all newly built cases)

For legacy archives only, the general scale is `(2 pi / INFO:PSI_TO_WB) mu0 R d_z²`. The name
`POISSON_RHS_SCALE` deliberately describes its role rather than calling it `mu0_R`:
it includes the grid-spacing and flux-normalisation factors, not just `mu0 R`.
`INFO:MU0` remains the physical permeability, without any factor of `2 pi`.

The analytic filament Green's function is `-mu0 R_source ln(rho/d)` in Wb/A. Its
Hagenow edge matrix is that Green's function divided by `2 pi`, matching GSFit's edge
convention with `EDGE:INV_MU0_R`. Flux-loop weights are `1/(2 pi)` to preserve the
physical uncertainties of the historical test, so the least-squares objective is unchanged.
The immutable v1 reference is converted explicitly when compared against total-flux results.
The [analytic derivation](analytic_solution/analytic_solution.pdf) uses the same total-flux notation.

### 4.6 Total flux

    psi = GRID:G_COIL coil_current + GRID:G_PASSIVE fit_dof[N_PLASMA:] + psi_plasma

Sections 4.7 to 4.9 assume that `psi` is largest on the magnetic axis, as it is for positive plasma
current. They work on the oriented flux

    psi_oriented = SETTINGS:IP_SIGN psi

and `psi` below means `psi_oriented`. `SETTINGS:IP_SIGN`, +1 or -1, is the sign of the plasma current,
chosen before the pulse; it is not taken from the fitted `ip`. The outputs `psi`, `axis_psi`,
`boundary_psi` and `xpt_psi` are physical flux: the last three are multiplied by `SETTINGS:IP_SIGN`
again before `rtgsfit()` returns.

A fitted current with `SETTINGS:IP_SIGN ip < SETTINGS:IP_MIN`, too small or of the other sign (such
as vessel current after the plasma has gone), is not a plasma, and the status includes
`RTGSFIT_ERR_IP_BELOW_MIN`. Sections 4.7 to 4.9 still run, so that the run time does not depend on
the current, but the `mask` and `psi_norm` they compute are discarded. The ST40 presets set
`IP_MIN` to 40 kA, the plasma current below which the PCS supervisor returns to zero; the analytic
and FreeGSNKE presets use 1 kA. See [negative current](negative_current.md).

### 4.7 Magnetic axis and x-points

Every grid cell inside the limiter is examined from each of its four corners: `psi` is expanded to
second order about the corner, and the stationary point of the expansion is accepted if it lies in
the cell. A positive Hessian determinant is an o-point, a negative one an x-point;
`|det| > SETTINGS:TOLERANCE` is required. The o-point with the largest `psi` is the magnetic axis.

X-points hidden behind another x-point, as seen from the axis, are removed: x-point `j` is removed
unless it is on the core side of every other x-point `i`, where "core side" is the half-plane
through `i` perpendicular to the line from `i` to the axis. The rest are sorted by descending `psi`.

### 4.8 Plasma boundary

`limiter_psi` is the largest `psi`, interpolated bilinearly (`LIMITER:GRID_INDEX`,
`LIMITER:GRID_WEIGHT`), over the limiter points that are on the core side of every x-point. Then

    diverted_psi = XPT_FRACTION xpt_psi[0] + (1 - XPT_FRACTION) axis_psi
    diverted if diverted_psi > limiter_psi:  boundary_psi = diverted_psi,  else boundary_psi = limiter_psi

`SETTINGS:XPT_FRACTION` (e.g. 0.999) sets the boundary just inside the separatrix, so the flood
fill does not leak out through the x-point.

### 4.9 Plasma core and normalised flux

The core is flood-filled (4-connected) from the grid point nearest the axis, over points with
`psi > boundary_psi`, inside the limiter, and on the core side of every x-point. Then

    psi_norm = (psi - axis_psi) / (boundary_psi - axis_psi)   inside the core, 1 elsewhere

`psi_norm` and `mask` are the input of the next call. If the status is non-zero (section 4.10), they
are left unchanged, so the next call restarts from the last good equilibrium.

### 4.10 Status

`rtgsfit()` returns a bitwise OR of these flags; 0 is success. Values 1 to 32 are those of v1's
`lcfs_err_code`.

| Value | Name | Meaning |
|---|---|---|
| 0 | `RTGSFIT_OK` | Success |
| 1 | `RTGSFIT_ERR_AXIS_EQUALS_BOUNDARY` | `\|boundary_psi - axis_psi\| < SETTINGS:TOLERANCE` |
| 2 | `RTGSFIT_ERR_NO_AXIS` | No magnetic axis found (for example, no plasma current) |
| 4 | `RTGSFIT_ERR_TOO_MANY_XPTS` | `N_XPT_MAX` x-points found before the search ended |
| 8 | `RTGSFIT_ERR_TOO_MANY_OPTS` | Reserved (v1 compatibility) |
| 16 | `RTGSFIT_ERR_AXIS_OUTSIDE_CORE` | The grid point nearest the axis is not in the core |
| 32 | `RTGSFIT_ERR_BOUNDARY_ABOVE_AXIS` | `boundary_psi > axis_psi` in oriented flux (section 4.6) |
| 64 | `RTGSFIT_ERR_ARGUMENT_SIZE` | An array length does not match the preshot, or a null pointer |
| 128 | `RTGSFIT_ERR_LAPACK` | `dgelss` returned non-zero `lapack_info` |
| 256 | `RTGSFIT_ERR_FIT_INVALID_ARGUMENT` | Negative LAPACK info; OR-ed with 128 |
| 512 | `RTGSFIT_ERR_FIT_NO_CONVERGENCE` | Positive LAPACK info; OR-ed with 128 |
| 1024 | `RTGSFIT_ERR_FIT_NONFINITE_INPUT` | Nonfinite matrix/target rejected before LAPACK |
| 2048 | `RTGSFIT_ERR_FIT_RESOURCE_FAILURE` | LAPACKE work/transpose memory error (-1010/-1011); OR-ed with 128 |
| 4096 | `RTGSFIT_ERR_IP_BELOW_MIN` | `SETTINGS:IP_SIGN ip < SETTINGS:IP_MIN`: no plasma (section 4.6) |

They are stored at `GLOBAL:STATUS`; `rtgsfit.library.describe_status()` turns a value into names.
Unknown bits remain visible. Raw `FIT:LAPACK_INFO` is retained: a positive value is a count of
unconverged off-diagonal elements, not a small fixed enumeration. Negative values identify an
invalid argument or a LAPACKE error; the raw value preserves the exact distinction.

### 4.11 Post-processing (Python only)

After the replay loop, `collect_results` calls the offline `post_processing` module. The same
API accepts captured `Signals` and `SliceResult` objects without rerunning the solver.
`capture.read_capture(path).to_results()` reads those objects and their embedded preshot from a
native NetCDF capture (section 7.6), then calls the same `collect_results`. No database operations or derived-output
calculations are added to the live C call or Python replay loop.

Products include the boundary outline and shape, poloidal area/perimeter and axisymmetric volume,
R/Z poloidal fields from flux derivatives, weighted fit targets/predictions/residuals (including
regularisation), per-sensor residuals and chi-square contributions, family sums and passive-current
amplitudes. Failed slices receive NaN for these derived reconstructions, not plausible zeros.
Contours and their geometry are grid-resolution approximations. Fields use
`B_R = -d(psi)/dZ / (2 pi R)` and `B_Z = d(psi)/dR / (2 pi R)` with exported psi in Wb.

`CHI_SQ_MAG` sums squared weighted residuals over actual magnetic constraints. `CHI_SQ_TOTAL`
also includes passive-current regularisation penalties (`CHI_SQ_REG`). Neither is automatically
a reduced chi-square: no division by a degrees-of-freedom count is performed. No q, toroidal-field,
pressure or stored-energy profiles are invented without their required physics inputs.

**Bounding point, divertor legs and secondary separatrix** (`separatrix.py`). These are GSFit's
`BOUNDARY.BOUNDING`, `SOL` and `SEC_XPT` nodes, with the same layout, so the same plots work for
both codes. They are computed for successful slices only; failed slices get NaN and `CONTOUR:N = 0`.

* `BOUNDARY.BOUNDING` is the active x-point `XPT.ALL[0]` when diverted. When limited, it is the
  limiter point that set `limiter_psi` (section 4.8), chosen with the same rule as the C code.
* `SOL.HFS` and `SOL.LFS` are the divertor legs. They are the two branches of
  `psi = psi(XPT.ALL[0])` that leave the active x-point away from the magnetic axis.
* `SEC_XPT.{HFS,LFS}_{LOWER,UPPER}` are the four branches through the secondary x-point. This is
  the first other x-point of `XPT.ALL` that is on the other side of the axis (above or below) and
  inside the vessel. When there is none, `SEC_XPT` is empty.

`psi` is interpolated with a bicubic spline. Each x-point is refined to `grad(psi) = 0` on the
spline by Newton's method. Its branches leave along the asymptotes of the Hessian and are integrated
along the flux surface (RK4, step 0.5 of the smaller grid spacing), projected back onto the
x-point's flux after every step. A branch ends where it first crosses the vessel, which is its
`STRIKE_POINT`. If it leaves the grid or returns to its x-point first, it has no strike point (NaN).
The vessel is the leading closed loop of `PRESHOT.LIMITER`, up to the first point that repeats the
first point. Isolated tile points after the loop still count for the limited bounding point, but
not as vessel. Without a closed loop, as in the analytic preshot, no branches are traced. Each
contour starts at its x-point and ends at its strike point. It is stored NaN padded in `N_LEG =
2 (N_R + N_Z)` points and is resampled if longer. These outputs do not change the C call or the
preshot, and they are not computed for legacy v1 results.

For ST40 pulse 14928 at 131.5 ms (`V2FULL01`), compared with GSFit `RUN04`, the branch labels and
directions agree. The two x-points differ by 1.4 to 1.6 cm and the six strike points by 0.3 to
1.9 cm, which reflects the different equilibria rather than the tracing. All 94 diverted slices
of that replay have both legs and all four `SEC_XPT` branches, each ending on the vessel. The 137
successful slices take 4.3 s in total.

## 5. The preshot

The preshot is every quantity that does not depend on the measurements. It is defined node by node
in `data_dictionary.py` and stored at `PRESHOT.<GROUP>:<NODE>`; in C the same quantity is the
constant `<GROUP>_<NODE>`.

| Group | Contents |
|---|---|
| `SIZES` | Array sizes; `enum` constants in C |
| `GRID` | Grid, fixed allowed-plasma mask, coil and passive Greens functions on the grid |
| `EDGE` | Edge points, and the edge Greens function for the free-boundary condition |
| `LIMITER` | Limiter points and their interpolation stencils |
| `POISSON` | Right-hand-side scale and stencil coefficients of the discrete Grad-Shafranov operator |
| `CONSTRAINT` | Sensor replacement and coil Greens functions of the constraints |
| `FIT` | Weights and weighted response matrices of the least-squares problem |
| `SETTINGS` | `XPT_FRACTION`, `TOLERANCE`, `IP_MIN`, `IP_SIGN` |
| `COIL` | Names and the mapping from coil signals to PF coil currents |
| `INITIAL` | `psi_norm` and `mask` for the first call |
| `INFO` | Archived settings (JSON for new builds) and the reader that made the preshot |

Machine-specific readers provide only the physics (`preshot.PreshotInputs`: Greens functions,
weights, geometry); `preshot.assemble_preshot()` derives everything else (Poisson stencil, weighted
matrices, interpolation stencils, ...) in one place, and `Preshot` checks every node against the
data dictionary and every size relation (the same relations as the `_Static_assert`s in
`c/src/preshot.h`).

**Making a test preshot for ST40** (TE network):

Use private development pulse space, not the shared PCS preshot pulse 99000230.
The C-generator test uses 52000230 `TEST07`; choose an unused test run (`TEST_NEW`
below) rather than overwriting that fixture. Adapt the pulse number to your own allocated private
space when using this example.

    python -m rtgsfit preshot st40_tepcs --set 'writers/names=["rtgsfit_mdsplus"]' \
        --set writers/rtgsfit_mdsplus/pulse=52000230 \
        --set writers/rtgsfit_mdsplus/enabled=true --set writers/rtgsfit_mdsplus/run_name=TEST_NEW

This runs GSFit with the `st40_setup_for_rtgsfit` settings (`preshot/builder = gsfit`) and writes
`PRESHOT` to the `RTGSFIT` tree. Test the C-only build with that private preshot:

    make -C c SHOT=52000230 RUN_NAME=TEST_NEW

which runs the C generator `c/tools/write_preshot.c` (section 6.6). It reads `PRESHOT` with the MDSplus
C library, writes `c/src/preshot_sizes.h` and `c/src/preshot_data.c`, and compiles `c/build/librtgsfit.so`.
[Example 02](../examples/example_02_build_preshot_st40_tepcs/README.md) builds the ST40 preshot step by
step, checks it against `PRESHOT21`, and describes how a new campaign preshot is published for the PCS.

**The ST40 stored preshots** are in `RTGSFIT` 99000230:

| Run | Mode | Coil era | MC coil inputs |
|---|---|---|---|
| `PRESHOT21` | `st40_tepcs` | MCVC, pulses from 12551 | Legacy mapping names; MCT = MC wire; MCB = MC wire + MCVC |
| `PRESHOT22` | `st40_tepcs` | no MCVC, pulses before 12551 | Legacy mapping names; MCT = MCB = MC wire |
| `PRESHOT23` | `st40_magrun16` | both | Legacy mapping names; MCT and MCB = their PSU2COIL channels |
| `PRESHOT24` | `st40_tepcs` | MCVC, pulses from 12551 | Current schema; copy of PRESHOT21 |
| `PRESHOT25` | `st40_tepcs` | no MCVC, pulses before 12551 | Current schema; copy of PRESHOT22 |
| `PRESHOT26` | `st40_magrun16` | both | Current schema; copy of PRESHOT23 |

`PRESHOT21`–`23` store `CONSTRAINT:REPLACEMENT` and `COIL:SIGNAL2COIL`; `PRESHOT24`–`26` store
`CONSTRAINT:SIGNAL2CON` and `COIL:SIGNAL2CUR`. Readers accept either complete pair without changing
the matrix values or axes (section 11.5). All six use the v2 schema and `SETTINGS:IP_MIN` = 40 kA
(section 4.6). `PRESHOT21` and `PRESHOT22` were built by GSFit from the pulse 14922 machine
description with `st40_tepcs` settings. `PRESHOT22` removes `I_MCVC_PSU` and its coil-matrix entries;
the remaining numerical preshot data matches `PRESHOT21` to round-off. The coil matrix is capture
metadata, not part of the solver checksum, so both have C checksum `DE6017FB`. `PRESHOT24` and
`PRESHOT25` have the same checksums as their sources; `PRESHOT26` has checksum `224E8B43`.
`PRESHOT24` is the packaged `st40_tepcs` default; select `PRESHOT25` for older TEPCS replays
(section 7.3). The PCS selects its own run and matching RT-GSFit revision in `config-ci.yml`.
`PRESHOT18`, `PRESHOT19` and
`PRESHOT20` hold the same data as `PRESHOT21`, `PRESHOT22` and `PRESHOT23` but with `IP_MIN` = 1 kA.
`PRESHOT15`, `PRESHOT16` and `PRESHOT17` also lack `SETTINGS:IP_SIGN`;
`PRESHOT12`, `PRESHOT13` and `PRESHOT14` also store the Poisson operator
as banded LU factors, from before the sine-transform solver (section 11.5). Python still reads them, as
`IP_SIGN = +1`, but the C generator, and so the PCS, cannot. `PRESHOT09`, `PRESHOT10` and `PRESHOT11` also store the coil matrix as
`COIL:MATRIX` [N_COIL_SIGNAL, N_COIL], the transpose of `COIL:SIGNAL2COIL` (section 11.5), which the current code
cannot read. `PRESHOT06`, `PRESHOT07` and `PRESHOT08` also use the old names `SIZES:N_MEAS`, `MEAS:NAMES` and
`COIL:SIGNALS`. `PRESHOT04` and `PRESHOT05` use the old names too, and store `COIL:MATRIX` in a pre-release
orientation. `PRESHOT26` is the packaged `st40_magrun16` default, which PPAC uses
(section 7.5). It was built by GSFit from the pulse 14816 machine description with
`st40_magrun16` settings (`rtgsfit preshot st40_magrun16` rebuilds it). PSU2COIL gives every PF
coil's current in both coil eras, so GSFit builds the same preshot (C checksum `224E8B43`) for
pulses 11089, 12711, 13251, 14211, 14551 and 14816. The v1 runs of 99000230 (e.g. `RUN19`) cannot be read by v2.
Earlier private builds are in pulse 52014922: `RUN19` was written by an early v1, `RUN20` by v1,
`RUN21` by an earlier v2 that lacks the required units metadata, and `RUN22` matches `PRESHOT04` but
for its archived settings and round-off (about 3e-16) in the Poisson LU factors, so its C checksum
differs. v1 and v2 trees are not interchangeable (the node names changed, section 11).

## 6. The C library

### 6.1 Layout

| File | Contents |
|---|---|
| `rtgsfit.h` | The public interface: `rtgsfit()`, status flags, sizes, timers |
| `rtgsfit.c` | The 12 steps of section 4; the only file that includes the preshot |
| `preshot.h` | `extern` declarations of every preshot constant, and `_Static_assert`s on the sizes |
| `preshot_sizes.h`, `preshot_data.c` | Generated, not committed: the sizes and data of the active preshot (section 6.6) |
| `grid.h` | `struct rtgsfit_grid` and grid helpers |
| `argument_check.h` | `RTGSFIT_CHECK_SIZE` and `RTGSFIT_CHECK_MIN_SIZE` |
| `current_basis.c` | Section 4.2 |
| `measurement_processing.c` | Section 4.1: coil subtraction and weighting |
| `least_squares.c` | Section 4.3: LAPACK `dgelss` without allocation |
| `poisson_solver.c` | Section 4.5 |
| `finite_difference.c` | ∂/∂Z on the grid, and the normal derivative on the edge |
| `magnetic_nulls.c` | Section 4.7 |
| `plasma_boundary.c` | Sections 4.8 and 4.9 |
| `timing.c` | Per-section CPU timers (`TIMING=1`) |

Every module except `rtgsfit.c` takes all its data as arguments, so it can be unit-tested on any
grid (`c/tests`).

### 6.2 Interface

```c
int32_t rtgsfit(const double constraint_measured[], const int32_t n_constraint_measured,
                const double coil_current[], const int32_t n_coil_current,
                double psi_norm[], const int32_t n_psi_norm,     /* in and out */
                int32_t mask[], const int32_t n_mask,            /* in and out */
                double psi[], const int32_t n_psi,
                double j_phi[], const int32_t n_j_phi,
                double fit_dof[], const int32_t n_fit_dof,
                double constraint_reconstructed[], const int32_t n_constraint_reconstructed,
                double xpt_r[], const int32_t n_xpt_r,
                double xpt_z[], const int32_t n_xpt_z,
                double xpt_psi[], const int32_t n_xpt_psi,
                int32_t *xpt_n, int32_t *xpt_diverted,
                double *ip, double *axis_psi, double *axis_r, double *axis_z,
                double *boundary_psi, double *current_centroid_r, double *current_centroid_z,
                double *chi_sq_magnetic, double *chi_sq_total, int32_t *lapack_info);
```

Each length is passed by value. Its `const` qualifier prevents reassignment inside the function;
callers can still pass ordinary integer variables or literals, and the calling convention is unchanged.
By contrast, `const double constraint_measured[]` prevents writes through `constraint_measured` to the input
elements.
The state and output buffers remain writable.

Every array is followed by its length, which is checked against the preshot on every call; a
mismatch returns `RTGSFIT_ERR_ARGUMENT_SIZE` before anything is written. The full description of
each argument is in `c/src/rtgsfit.h`.

The same array-then-length rule applies to private helpers. Nonempty null buffers and negative
lengths are rejected. Poisson operator buffers also carry individual lengths checked against the
grid, and permutation indices are range-checked before indexing. These checks cannot detect a
caller lying about an allocation's actual size; callers must supply truthful element counts.

#### Calling the writer from PCS

After the pulse, call [`rtgsfit_capture_write()`](../c/src/capture.h) once. All arguments are
inputs to the writer: `INPUT` and `OUTPUT` describe the buffers relative to the **solver**.
The writer reads both sets, creates the NetCDF file at `path`, and returns a status code.
[Example 01, step 6](../examples/example_01_run_full_pipeline_pcs_mock/example_01_run_full_pipeline_pcs_mock.ipynb)
is an executable `ctypes` call with the same argument types and buffer layout as the C caller.

**What changed from v1?** The PCS call was
`rtgsfit_data_to_netcdf(rtgsfit_bus_array, istep, pcs_data->pulseNo, rtgsfit_time)`.
During the pulse PCS copied one Simulink output bus per call and saved its timestamp. After the
pulse the PCS-specific writer extracted 20 named bus fields, wrote time separately, added the
compiled R/Z coordinates and chose `results/rtgsfit_results_<pulse>.nc`. The caller did not
describe any buffer types or dimensions.

The v2 writer is shared with replay and does not know the Simulink bus layout. PCS still supplies
the actual call count and timestamps, but now passes the destination and provenance explicitly,
and supplies one contiguous buffer per variable (including time). With an array of per-call buses,
that means packing fields **after** the pulse, not making NetCDF calls in the real-time loop.
The additional fields (e.g. original coil signals, `j_phi` and x-points) and embedded preshot let
offline processing use the actual inputs and results without rerunning the solver. PCS does not
need to reread or describe the preshot.

| Argument | C type | What PCS supplies |
|---|---|---|
| `path` | `const char *` | Destination `.nc` file for this pulse, in an existing directory. |
| `settings_json` | `const char *` | JSON **text**. If unchanged, pass `INFO_SETTINGS` from [`preshot.h`](../c/src/preshot.h), the compiled value of `PRESHOT.INFO:SETTINGS`; no MDSplus read is needed. Otherwise pass the effective JSON. |
| `preshot_source` | `const char *` | Build shot and run, e.g. `"RTGSFIT shot 99000230 PRESHOT24"`, not the experimental pulse number. |
| `code_version` | `const char *` | RT-GSFit release or revision actually deployed in PCS. |
| `timing_enabled` | `int32_t` | `1` if per-section timing was buffered for every call; otherwise `0`. |
| `n_time` | `int32_t` | `istep`: actual buffered calls, including failures, **not** allocated capacity `N_iter`. |
| `variables` | `const struct rtgsfit_capture_variable[]` | One descriptor for each of the five solver inputs and 22 outputs in the [file contract](#76-native-netcdf-captures-replay-and-pcs). Add `OUTPUT/timing` and `OUTPUT/timing_sections` only when timed. No `PRESHOT` descriptors. |
| `n_variables` | `int32_t` | Number of descriptors: 27 without timing, 29 with timing. |

For example, `INPUT/time` points to `istep` doubles; `OUTPUT/psi` points to
`(size_t)istep * N_Z * N_R` doubles in `[time][z][r]` order. `n_values` counts **elements**,
not bytes. Each buffer must be contiguous and remain valid until the writer returns. A field in
an array of per-cycle bus structs is strided: buffer that field separately or pack it after the pulse.

```c
/* Untimed run, settings unchanged, variables[] describes the 27 filled buffers. */
const int32_t n_variables = (int32_t)(sizeof variables / sizeof variables[0]);
const int32_t status = rtgsfit_capture_write(path, INFO_SETTINGS, preshot_source, code_version,
                                             0, istep, variables, n_variables);
```

Check `status` before starting the after-pulse import. On failure, report the status and the
message from `rtgsfit_capture_last_error()`.

### 6.3 Sizes

The sizes are `enum` constants in the generated `preshot_sizes.h`, so they are true compile-time
constants and every array has a fixed size (issue #97; `const int` is not a constant expression in
C). `rtgsfit_get_sizes()` returns them in the order of `enum rtgsfit_size_index`, and
`rtgsfit_get_preshot_checksum()` returns `PRESHOT_CHECKSUM`, a CRC-32 of the preshot data, so a caller
can check that the library was built from the preshot it expects. Python's `Rtgsfit` checks both.

### 6.4 Timing

Built with `TIMING=1`, `rtgsfit_timing_get()` returns the thread CPU time of each step, summed since
`rtgsfit_timing_reset()`. A replay stores them per call at `TIMING:DURATION`, and
`rtgsfit replay` prints their statistics. The benchmark `pytest --te-network --timing
tests/test_timing.py` converges each vs-GSFit ST40 case, times 1,000 calls from the converged
state, and writes the per-section mean, median, std, min, max, p95 and p99, with the commit and
host, to a new `c/cache/timing/rtgsfit_timing_<UTC time>.csv` for each run. Typical medians on an
x86 workstation (one OpenBLAS thread):

| Case | Grid | `rtgsfit()` total | Poisson solve |
|---|---|---|---|
| ST40 | 33 × 65 | 0.57 ms | 0.14 ms |
| FreeGSNKE MAST-U-like | 65 × 129 | 4.9 ms | 1.1 ms |

The sine-transform Poisson solve (section 4.5) is 2.6 and 2.9 times faster on these grids than the
banded LU solve it replaced (0.38 and 3.1 ms on the same host).

### 6.5 Real-time properties

* No memory is allocated: all intermediate arrays are static. As a result `rtgsfit()` is not
  re-entrant; call it from one thread at a time.
* On x86, `rtgsfit()` sets flush-to-zero and denormals-are-zero in MXCSR, because denormal
  arithmetic is very slow.
* The library links to OpenBLAS (CBLAS and LAPACK). Pin it to one thread
  (`OPENBLAS_NUM_THREADS=1`) on a real-time core. If NumPy in the same process uses MKL, set
  `MKL_THREADING_LAYER=SEQUENTIAL` to avoid conflicts between the two thread pools.

### 6.6 Building

    make -C c SHOT=99000230 RUN_NAME=PRESHOT24 # the campaign preshot
    make -C c preshot SHOT=99000230 RUN_NAME=PRESHOT24 # only write the preshot sources, as the PCS does
    make -C c PRESHOT_FILE=<path>              # read the preshot from a file written by Python, then compile
    make -C c                                  # compile the active preshot in c/src
    make -C c test                             # C unit tests; no preshot needed
    make -C c DEBUG=1 TIMING=1 ARCH_FLAGS=...
    make -C c clean                            # remove c/build and the generated preshot

The `st40_tepcs` replays and tests use `RTGSFIT` 99000230, `PRESHOT24` for the MCVC era.
The notebooks retain its numerical equivalent `PRESHOT21` with the earlier mapping names (section 5).
[Example 01](../examples/example_01_run_full_pipeline_pcs_mock/README.md) reads PRESHOT21 and mocks the
full PCS capture pipeline, with local results by default and opt-in private MDSplus writes.
[Example 02](../examples/example_02_build_preshot_st40_tepcs/README.md) rebuilds PRESHOT21 from GSFit,
compares it with the stored copy and compiles it with `PRESHOT_FILE`, with opt-in private MDSplus writes.
The C-generator test uses private pulse 52000230 `TEST07`. No test or tutorial writes to the shared
99000230 pulse. Publishing a campaign preshot there is a separate deployment action, never a test or
tutorial side effect.

The code is strict ISO C11 (`-std=c11`; v1 used `-std=gnu11`) and requires `double` to have the
binary64 format used by the C API and LAPACK; the public `rtgsfit.h` checks its size, radix,
precision and exponent range at compile time. In ISO mode GCC doesn't turn `a*b + c` into a single
fused multiply-add instruction, so `-march=native` doesn't change the rounding in RT-GSFit's own
code (OpenBLAS has its own kernels). ISO mode also hides POSIX additions to standard headers, such
as `clock_gettime()` in `<time.h>`, so the two files that use POSIX functions request them with
`_POSIX_C_SOURCE`: `timing.c` and `capture.c` (`open()`, `getpid()`, `unlink()`).
The sources therefore compile unchanged with `-std=c99`, `-std=c11` or `-std=gnu11`. It compiles
without warnings with
`-Wall -Wextra -Wpedantic -Wshadow -Wvla -Wstrict-prototypes`. `-Wvla` guarantees that no
variable-length arrays are used.

The Makefile also requires `cmp`, provided by `diffutils` (`dnf install diffutils` on Rocky Linux),
to check whether the build flags have changed without rebuilding unchanged objects.

**The preshot generator.** The preshot is compiled into the library. `c/tools/write_preshot.c`, built by
make as `c/build/write_preshot`, writes it as `c/src/preshot_sizes.h` (the sizes, as an `enum`) and
`c/src/preshot_data.c` (every array as a `const` initialiser, in read-only data, and
`PRESHOT_CHECKSUM`). Both are gitignored. The generator is C, so the PCS build needs no Python. It
has two sources:

* **MDSplus** (`SHOT`, `RUN_NAME`, and optionally `MDSPLUS_SERVER`, default `smaug`): reads
  `\RTGSFIT::TOP.<RUN_NAME>.PRESHOT` with the MDSplus C library (`MDSPLUS_DIR`, default
  `/usr/local/mdsplus`); make builds this variant as `c/build/write_preshot_mdsplus`. This is how a
  preshot written by `rtgsfit preshot` (section 5) reaches the PCS.
* **A preshot file** (`PRESHOT_FILE`): for preshots that exist only in Python, such as the analytic
  and FreeGSNKE ones. `rtgsfit.database_writers.c_source.write_preshot_file` writes it: a header
  line, `SOURCE <INFO:SOURCE>`, then for every C node a line `GROUP:NAME float64|int32 <count>`
  followed by the raw little-endian values, and `END`. `build_library`, the replay and
  `rtgsfit write-c-preshot` do this, writing `c/build/preshot.bin`.

The generator has its own table of the 47 C nodes; `write_preshot --list` prints it, and a test checks
it against the data dictionary. It reads and checks everything (the size of every node, finite values)
before writing anything, and rewrites a file only if its content changes, so make recompiles only
`rtgsfit.c` and `preshot_data.c`, and only when the preshot changed. A changed preshot takes about
3 s to compile for ST40, and 10 s for the 65 × 129 analytic grid.

There is one active preshot, the last one generated, so run one build at a time. Python reloads the
library when it is rebuilt; an `Rtgsfit` object created before then raises an error.

**Integrating into the PCS.** Generate the preshot, then compile `c/src/*.c` (which includes the
generated `preshot_data.c`) with `c/src` on the include path, link OpenBLAS, and call `rtgsfit()` once
per cycle with `psi_norm` and `mask` kept between calls and initialised from `PRESHOT.INITIAL`. The v2
signature differs from v1 (section 11), so the Simulink wrapper must be updated.

## 7. The Python package

```
python/rtgsfit/
├── __main__.py           command line interface
├── settings/             JSON settings and shared schema: analytic/, st40_magrun16/, st40_tepcs/, freegsnke/
├── data_dictionary.py    every stored quantity; generates RTGSFIT.csv and data_dictionary.md
├── preshot.py            Preshot, assemble_preshot(), validation
├── library.py            builds and loads librtgsfit.so (ctypes); Rtgsfit, describe_status()
├── replay.py             read preshot -> read signals -> call rtgsfit() -> collect -> write
├── ppac.py               RtgsfitReplay: post-shot replay of one ST40 pulse for PPAC (section 7.5)
├── results.py            Results, and collect_results()
├── boundary.py           post-processed boundary outline and shape (section 4.11)
├── separatrix.py         post-processed bounding point, divertor legs, secondary separatrix (4.11)
├── database_readers/     analytic, local, gsfit, freegsnke, rtgsfit_mdsplus, st40_magrun16, st40_tepcs
└── database_writers/     local, c_source, rtgsfit_mdsplus
```

**Installation.** Developers install a checkout in editable mode (`uv pip install -e ".[dev]"`) and
build in its `c/`. Elsewhere, for example in PPAC, install a release tag without a checkout; it is not
on PyPI:

    pip install "git+https://github.com/tokamak-energy/rtgsfit@v0.2.0"

The wheel carries the C sources as `rtgsfit/_c`. The installation may be read-only or shared, so it
is never built in: on first use the package copies them to `~/.cache/rtgsfit/c-<hash>/`
(`$XDG_CACHE_HOME/rtgsfit/` if set), one copy per version of the sources, and builds there. Either
way the host needs gcc, make, diffutils, OpenBLAS with LAPACKE and the netCDF C library (section 6.6),
which pip cannot install. `RTGSFIT_C_DIR` selects another C directory. CI installs the wheel built
from the sdist, as pip does from GitHub, and replays from it without writing into the installation.

### 7.1 Command line

    rtgsfit list-settings
    rtgsfit replay analytic
    rtgsfit replay st40_magrun16 --set replay/pulse=14211 --set replay/time_end=0.2
    rtgsfit replay st40_tepcs --set replay/pulse=13343 --set replay/time_end=0.2
    rtgsfit preshot st40_tepcs
    rtgsfit write-c-preshot --pulse 99000230 --run-name PRESHOT24
    rtgsfit write-csv path/to/standard_utility/csv_files/RTGSFIT.csv
    rtgsfit write-data-dictionary documentation/data_dictionary.md

`rtgsfit` is `python -m rtgsfit`. `--set PATH=VALUE` overrides any setting; the settings schema
(section 8) gives its type.

### 7.2 From Python

```python
from rtgsfit.settings import load_settings
from rtgsfit.replay import replay

settings = load_settings("st40_magrun16").copy_with({"replay/pulse": 14211, "replay/time_end": 0.2})
results = replay(settings)                  # no writers are run
results["GLOBAL.IP"]                         # [N_TIME]
results["PROFILES_2D.R_Z.PSI"]               # [N_TIME, N_Z, N_R]
results.nested["CONSTRAINTS"]["BP_PROBE"]["ALL"]["RECONSTRUCT"]
```

`replay(settings, preshot=..., signals=...)` replaces the readers, for example to replay modified
measurements. `run_replay(settings)` also runs the writers. The replay makes its preshot the active
one (section 6.6): it writes `c/src/preshot_sizes.h` and `c/src/preshot_data.c` and compiles
`c/build/librtgsfit.so`, in the repository (for an installed package, in its cache copy; section 7)
whatever the working directory. Replaying the same preshot
again compiles nothing. From Python, `build_library(preshot)` does the same and returns the library
path, and `Rtgsfit.build(preshot)` also loads it.

### 7.3 Database readers

A reader provides a preshot (`PreshotReader.read_preshot`), measurements (`SignalsReader.read_signals`),
or both.

| Reader | Preshot | Signals | Needs |
|---|---|---|---|
| `analytic` | yes | yes | nothing: a circular large-aspect-ratio plasma with an exact solution |
| `local` | yes | | a preshot `.npz` written by the `local` writer |
| `rtgsfit_mdsplus` | yes | | the `RTGSFIT` MDSplus tree (TE network) |
| `gsfit` | yes | | GSFit, and the data its settings read |
| `st40_magrun16` | | yes | ST40 processed MAG RUN16 signals and PSU2COIL (TE network) |
| `st40_tepcs` | | yes | TEPCS raw counts and per-pulse PSS calibration (TE network) |
| `freegsnke` | yes | yes | FreeGSNKE and GSFit: synthetic MAST-U-like equilibrium |

**The two ST40 modes.** Each has a settings directory, a signals reader and a test file
(`tests/test_<mode>.py`) of the same name:

| Mode | Measurements | Coil currents | Preshot | For |
|---|---|---|---|---|
| `st40_magrun16` (default) | processed MAG RUN16 (`*_PROCESS`) | PSU2COIL, `BEST` run | `RTGSFIT` 99000230: `PRESHOT26` (both coil eras) | post-shot replays (PPAC); comparison with GSFit |
| `st40_tepcs` | TEPCS counts, calibrated as the PCS does | PSU and MC wire signals from TEPCS | `RTGSFIT` 99000230: `PRESHOT24` (MCVC, default) or `PRESHOT25` (no MCVC) | what the PCS would compute |

`st40_magrun16` gives RT-GSFit the inputs that GSFit's post-shot reconstructions fit. GSFIT RUN04,
like GSFit's default settings in PPAC, reads the MAG RUN16 signals after offset and drift correction
and digital filtering, and the PSU2COIL `BEST` coil currents. The preshot, `PRESHOT26` (section 5),
was built by GSFit from the packaged settings `st40_magrun16/gsfit` and pulse 14816's machine
description (`gsfit/pulse`). These are RUN04's settings with one change: p' and FF'
have one degree of freedom each, as in RT-GSFit. So the two codes differ only by their grid and
algorithm (section 10). A pulse needs MAG RUN16, which exists for pulse 11089 and from about 12680,
with gaps, and PSU2COIL.

`PRESHOT.CONSTRAINT:MAG_SIGNALS` keep the PCS names: `PSI_FLOOP_007` reads
`\MAG::TOP.RUN16.FLOOP.L007:PSI_PROCESS` (MDSplus node names have at most 12 characters, so GSFit's
`PSI_PROCESSED` is the node `PSI_PROCESS`). `COIL:COIL_SIGNALS` are `I_<COIL>_PSU2COIL`, the current of
the PSU2COIL channel that carries the PF coils of `gsfit/coils/groups/<COIL>`, so the coil matrix is
the identity. Before pulse 12551, MCB and MCT are in series in one PSU2COIL channel, which both
coils then read, so every coil era uses the same settings. The reader fails if PSU2COIL drives a PF
coil that no group has, or a group's coils are in different channels. Signals are linearly
interpolated onto the replay times. Replay times outside the range recorded by every signal are
dropped. The signals are read with `mdsthin` directly, without `st40_database` or the native MDSplus
Python bindings; GSFit's preshot build uses `st40_database`.

`st40_tepcs` approximates the PCS inputs by calibrating recorded counts using the pulse's PSS, then
applying the current PCS offset/drift and magnetic compensation when PSS contains the required
metadata. If all PSS MAG metadata is absent, it uses calibrated TEPCS without magnetic or drift
corrections and records that the historical correction is unknown; partial or inconsistent metadata
is an error. Like the PCS, each cycle reads every channel's last sample before the cycle time, counting
samples from the start of the record. It does not use the stored digitiser times to choose the sample:
ACQ2106_033's drift from the sample count, by 34 µs at 0.6 s in pulse 14211. Apart from the
offset/drift subtraction, which the PCS did not yet do in November 2025, this reproduces exactly the
live inputs of most pulses from that campaign. In the others the PCS read the magnetic sensors one
sample (10 µs) later. It needs the full requested interval and the earlier drift-calibration window,
and does not fill gaps. Its replay times must be on the PCS's 50 µs cycle (`(t + 1.1 s) / 50 µs` an
integer). By default it replays every 1 ms from 6 ms. The PCS read its inputs on whole milliseconds,
but it stores when each step finished, 0.7–0.8 ms after the read. The default `PRESHOT24` and its coil
matrix are for the MCVC era, from pulse 12551. Before then `I_MCVC_PSU` does not exist: select the
stored no-MCVC `PRESHOT25`, where MCB, like MCT, carries the `I_ROG_MCWIRE` current. No preshot
rebuild is needed:

    rtgsfit replay st40_tepcs --set replay/pulse=11089 \
        --set preshot/rtgsfit_mdsplus/run_name=PRESHOT25

The workbench's two-mode example selects these runs automatically by pulse. The packaged
`st40_tepcs` preset remains explicitly configured for `PRESHOT24`; changing only `replay/pulse`
does not switch its preshot.

### 7.4 Database writers

| Writer | Preshot | Results | Notes |
|---|---|---|---|
| `local` | `.npz` | `.npz` | keys are data dictionary keys, e.g. `GLOBAL.IP`; no pickling |
| `c_source` | `c/src/preshot_sizes.h`, `c/src/preshot_data.c` | | makes the preshot the active one; needs make and a C compiler |
| `rtgsfit_mdsplus` | `PRESHOT` | everything | needs `writers/rtgsfit_mdsplus/enabled = true` |

A results file or tree contains the whole preshot, the effective settings JSON, the code version and the raw
`mag_signal` and `coil_signal`, so every replay can be reproduced from its own output.

For the `local` writer, relative `path` and `preshot_path` values are resolved under the repository's
gitignored `c/cache/`, or `~/.cache/rtgsfit/outputs/` for a package installed without a checkout
(`RTGSFIT_CACHE_DIR` overrides both), not the working directory. A leading `~` in configured paths
is expanded to the user's home directory before resolving relative paths. For example, the
analytic preset writes `c/cache/rtgsfit_analytic.npz`. Absolute paths remain explicit exports and are
used unchanged.
The low-level `write_npz(path, ...)` function uses its caller-supplied path unchanged.

Both tree creation and writing explicitly pass `use_mdsthin=True` to `standard_utility`.
The MDSplus server remains the storage backend; no native MDSplus client installation is required.

### 7.5 Post-shot replays in PPAC

`rtgsfit.RtgsfitReplay` (`ppac.py`) replays one ST40 pulse in the `st40_magrun16` mode (section 7.3).
Its constructor matches PPAC's `neo_ppac/slurm_python_job.py`. It recomputes the pulse after the
event; it does not import what the PCS computed during the pulse.

```python
from rtgsfit import RtgsfitReplay

controller = RtgsfitReplay(pulseNo=14816, run_name="RUN01_POST", run_description="...",
                           pulseNo_write=14816, link_run_to_best=True)
results = controller.run()
```

The run defaults to `RUN01_POST` of the `RTGSFIT` tree and is linked to `BEST`, making the replay
available to downstream analyses that consume the preferred RT-GSFit result.

`run()` uses no state from earlier pulses:

1. it reads the stored preshot `PRESHOT26` of `RTGSFIT` 99000230 (section 5), GSFit's build from
   the packaged `st40_magrun16/gsfit` settings, which is the same for every pulse;
2. it reads the processed MAG RUN16 signals and the PSU2COIL coil currents (`st40_magrun16`);
3. it compiles the preshot in a private temporary copy of `c/` (`library.isolated_build()`), so
   concurrent jobs and the repository's active preshot (section 6.6) are untouched, and calls
   `rtgsfit()` every millisecond over the PCS's window;
4. it writes the results, which contain the preshot, settings and input signals, to the `RTGSFIT`
   tree.

All other settings come from the `st40_magrun16` configuration. `write_to_mds=False` skips the MDSplus
write, `settings=` changes the base configuration, and `overrides=` (slash-separated paths) is
applied last. For example, a survey that keeps local files:

```python
for pulse in (14211, 14816):
    RtgsfitReplay(pulseNo=pulse, write_to_mds=False, verbose=False, overrides={
        "writers/names": ["local"],
        "writers/local/path": f"ppac/{pulse}.npz",
        "capture/path": f"ppac/{pulse}.nc",
    }).run()
```

Relative paths are under `c/cache/` (section 7.4). The `.nc` capture is written before processing.

**Time window.** The PCS enables RT-GSFit for PCS clock times 1.1055 s to 1.7 s
(`RT_Diagnostics.c`; the PCS clock starts at pulse time `MDL_T_OFFSET_S` = −1.1 s). Each time it is
enabled, it starts from the initial `psi_norm` and `mask`. Its RT-GSFit thread reads the inputs on
whole milliseconds, so the first step reads them at 6 ms (`RTGSFIT` RUN01 of the November 2025 pulses).
`RtgsfitReplay` therefore starts at 6 ms and replays every 1 ms, from the preshot's initial conditions.
Do not start earlier: on
pulse 14922 a replay from 0 ms locks onto a one-cell "plasma" (area 0.0006 m², χ²_MAG ≈ 2.5e4 against
≈ 2.6e2) that keeps status 0 for the whole pulse. Replays from 4 ms or later all converge to the
same equilibrium. The replay stops at 350 ms rather than the PCS's 600 ms. ST40 plasmas have ended by
then: sampling every tenth pulse from 10651 to 14928, the inside-vessel Rogowski current of the longest
pulses (12158, 13511, 13663, 14433, 14455) is still 24–95 kA at 300 ms but gone by 320–340 ms.

**Status 0 is not proof of a plasma.** A slice whose fitted current exceeds `SETTINGS:IP_MIN`
(section 4.6) can still lock onto a small current filament with status 0. With `IP_MIN` = 1 kA, the
`st40_tepcs` replay of 14926 found a 1.7 kA core of two grid cells at 510 ms, after the plasma had
gone. The 40 kA of `PRESHOT23` reports such slices as `IP_BELOW_MIN`: in a replay of 14922 to
600 ms the status-0 slices end at 262 ms with the plasma (267 ms with 1 kA), and no later slice has
status 0. Use `GLOBAL.AREA`, `GLOBAL.IP` and `CONSTRAINTS.CHI_SQ_MAG` together with `GLOBAL.STATUS`.
The PCS has the same behaviour.

**Data quality.** `DATA_Q` uses the standard five-level score convention:

| Score | Meaning | Permitted use |
|---|---|---|
| −2 | Missing data: no data present in MDS, so no data quality score | No data to assess |
| −1 | Invalid data | Must not be communicated internally or externally |
| 0 | Default flag: data not yet validated | Must not be communicated internally or externally |
| 1 | Automatically validated data | Quick internal analyses; not external publication or communication |
| 2 | Data validated in detail | External communication and more complicated analysis |

RT-GSFit applies a conservative policy; successful execution is **not** automatic validation:

- `SCORE_1D` is **0** where `GLOBAL:STATUS` is 0, and **−1** where the solver status is nonzero.
  Status 0 still does not establish physical validity or plasma presence.
- The overall `SCORE` is **0** if any slices remain unvalidated, even if other slices are invalid.
  Inspect `SCORE_1D` to identify those invalid times; an overall 0 does not make every slice usable.
- The overall `SCORE` is **−1** if all slices are invalid, and **−2** if no equilibrium data is produced.
- Scores **1** and **2** are reserved for actual validation and are not assigned by the replay.

`SCORE_INFO` explains the overall score, including its communication restrictions. `RESULTS` records
input provenance (for example `MAG RUN16 processed signals and PSU2COIL BEST (RUN06)`) and solver-status
counts; the per-slice solver status is in `GLOBAL:STATUS`. A `BEST` link selects a run; it does not
validate the data or override these restrictions.

Missing or unusable input data produces a quality-only run with **SCORE = −2**, because no equilibrium
data is produced, and the error in `DATA_Q:RESULTS`; the original error is then raised. It never links
that run to `BEST` or overwrites an existing run. Other failures propagate without a quality-only run.
If MDSplus writing is disabled, the input error is raised without creating a report in MDSplus.
This policy applies to newly generated reports; existing MDSplus runs are not automatically rescored.

**Dependencies.** PPAC passes
`link_run_to_best=True` to every Python package whose entry does not set it, which matches the
replay's default:

```python
RTGSFIT_REPLAY=dict(
    package_name="rtgsfit",
    class_name="RtgsfitReplay",
    dependencies=["PSU2COIL"],
    chain=1,
    tree=["RTGSFIT"],
    engine="python_package",
    run_name="RUN01_POST",
    run_description="RT-GSFit post-shot replay",
),
```

The PPAC environment needs rtgsfit installed, normally with
`pip install "git+https://github.com/tokamak-energy/rtgsfit@v0.2.0"` (section 7), and gcc, make,
diffutils, OpenBLAS and the netCDF C library, because each run compiles the preshot in a
private copy of the C sources (`isolated_build`). It also needs `mdsthin` and a
`standard_utility` whose `RTGSFIT.csv` matches the data dictionary (section 7.4); GSFit is only needed
to rebuild the preshot. The replay reads
what PPAC's own GSFit run reads, MAG RUN16 and PSU2COIL `BEST`, so it has the same dependency,
`PSU2COIL`.

Every pulse uses the geometry and sensor list of `PRESHOT26`, and MAG RUN16 is **not** an automatic
dead-sensor mask. GSFit's `include` flags and weights remain those of the packaged settings. A change
to the machine description needs a new stored preshot (section 5).
Missing or nonfinite inputs fail rather than being silently dropped.

### 7.6 Native NetCDF captures: replay and PCS

The capture is **before** offline processing: native flux units, original input channels and
all C outputs, including unsuccessful calls. It is not an alternative encoding of the processed
results tree. The intended shared path is:

    replay or PCS logger -> native NetCDF -> Capture -> collect_results -> result writers

The replay's optional `capture/path` writes this file after the last C call and before any
offline processing. Relative paths are under `c/cache/`; absolute paths are used unchanged.
Early-stop settings shorten the capture to exactly the calls made. The file is published by an
atomic rename, so a failed write does not replace an existing capture. A post-processing failure
leaves the completed native capture available for another attempt.

```sh
rtgsfit replay analytic --set capture/path=analytic.nc
rtgsfit post-process c/cache/analytic.nc
rtgsfit post-process c/cache/analytic.nc --set writers/local/path=reprocessed.npz
```

`post-process` writes `<capture>_processed.npz` beside the capture by default, even if the
archived replay settings enabled database writers. Only `writers/` overrides are accepted:
changing a grid or time range cannot change an already captured C call. To write MDSplus, select
`writers/names=["rtgsfit_mdsplus"]` and explicitly enable/configure that writer as usual.
The archived `INPUT:SETTINGS` and `INPUT:CODE_VERSION` remain the original capture's provenance.

```python
from rtgsfit.capture import read_capture

capture = read_capture("c/cache/analytic.nc")
results = capture.to_results()  # no solver, compiler or database access
```

#### Logger contract (`rtgsfit-capture-6`)

Use **NetCDF-4**, not the old classic-format v1 file. The shared C writer is `c/src/capture.c`,
declared in `c/src/capture.h`; replay calls it through ctypes, and a PCS logger can call the same
function after buffering its slices. The Python reader and offline processing are in
`python/rtgsfit/capture.py`. The reader also accepts `rtgsfit-capture-5`, checking its checksum
against the original mapping names before returning the current names. The old
`flux_total`/`coef`/`meas_model` files are explicitly rejected rather than guessed or padded.

Root attributes:

| Attribute | Value |
|---|---|
| `schema` | `rtgsfit-capture-6` |
| `flux_convention` | `native` |
| `settings_json` | Effective RT-GSFit JSON settings |
| `preshot_source` | Original preshot provenance |
| `solver_checksum` | CRC-32 of the preshot compiled into the C solver |
| `preshot_checksum` | CRC-32 of all preshot values embedded in the capture |
| `code_version` | Version of the code that produced the captured C outputs |
| `timing_enabled` | int32 0 or 1; applies to every captured call |

Root dimensions are `Preshot.symbolic_sizes()`, plus `N_TIME` (actual number of calls) and
`N_TIMING` (length of `rtgsfit.library.TIMING_SECTIONS`). Zero-size dimensions, such as
`N_PASSIVE` or `N_REG`, use zero-length unlimited NetCDF4 dimensions; do not write dummy elements.

For the C arguments and buffer layout, see [Calling the writer from PCS](#calling-the-writer-from-pcs).
The writer derives dimensions and writes the complete preshot from the values compiled into `librtgsfit`.
Those include 17 size entries, 30 solver nodes and 14 capture metadata/initial-state nodes. The
writer stores `rtgsfit_get_preshot_checksum()` as `solver_checksum` and computes `preshot_checksum`
over all 61 preshot entries. Python checks that the capture metadata matches the compiled library
before writing, then recomputes both checksums when reading. These CRC-32 checks detect accidental
mismatch or corruption; they are not cryptographic authentication.

The three groups are:

* `PRESHOT`: the **complete** preshot data dictionary, with subgroups such as `GRID`, `FIT`
  and `INFO`. Store numeric nodes as their specified int32/float64 type and text as NetCDF4
  strings. This binds the capture to its actual preshot, not a later `BEST` run.
* `INPUT`: `time[N_TIME]`, the PCS channels `mag_signal[N_TIME,N_MAG_SIGNAL]` and
  `coil_signal[N_TIME,N_COIL_SIGNAL]`, and the actual `rtgsfit()` arguments
  `constraint_measured[N_TIME,N_CONSTRAINT]` and `coil_current[N_TIME,N_COIL]`, all float64. The
  arguments must match `CONSTRAINT:SIGNAL2CON @ mag_signal` and `COIL:SIGNAL2CUR @ coil_signal`. Log
  both the original channels and the actual arguments, not just one reconstructed from the other.
* `OUTPUT`: the fields of the C-call `SliceResult`, named as in that Python/C interface:

| Output variables | Dimensions (after `N_TIME`) | Type |
|---|---|---|
| `psi`, `psi_norm`, `j_phi` | `N_Z,N_R` | float64 |
| `mask` | `N_Z,N_R` | int32 |
| `fit_dof` | `N_FIT_DOF` | float64 |
| `constraint_reconstructed` | `N_CONSTRAINT` | float64 |
| `xpt_r`, `xpt_z`, `xpt_psi` | `N_XPT_MAX` | float64 |
| `status`, `lapack_info`, `xpt_n`, `xpt_diverted` | scalar per time | int32 |
| `ip`, `axis_psi`, `axis_r`, `axis_z`, `boundary_psi` | scalar per time | float64 |
| `current_centroid_r`, `current_centroid_z`, `chi_sq_magnetic`, `chi_sq_total` | scalar per time | float64 |

When timing is enabled, also include `OUTPUT/timing[N_TIME,N_TIMING]` (float64 seconds) and
`OUTPUT/timing_sections[N_TIMING]` (strings in `TIMING_SECTIONS` order). Omit both when disabled.
Grid arrays use the C row-major order `i_z * N_R + i_r`.
Log `j_phi` directly: recomputing it from the saved, updated `psi_norm` would use the wrong
iteration state. Retain invalid/nonfinite C outputs and their status codes without substituting
plausible values. Offline products mask unsuccessful slices.

Readback checks the schema, dimensions, types, preshot hash, sensor replacement and coil-current mapping.
The sensor replacement is checked to rounding relative to `|mag_signal| @ |SIGNAL2CON.T|`, because the PCS may sum
the terms in another order.
It does not rerun C or infer missing outputs. `Capture.to_results()` makes fresh result arrays,
so repeated processing cannot double-convert the native flux. The magnetic field calculation
remains the existing finite-difference derivative of captured flux; Green-function fields are
not part of this capture change.

## 8. Settings

Settings are ordinary JSON objects. `load_settings(name)` loads
`python/rtgsfit/settings/<name>/rtgsfit.json`, or a supplied JSON file path.
Numbers, booleans, strings and arrays use native JSON types, and coil matrices are arrays of rows.

`settings/settings.schema.json` defines types, allowed values, descriptions and units once.
The loader validates against the packaged schema, independent of the editor's `$schema` hint.
VS Code uses the same schema for completion, hover documentation and diagnostics. Unknown fields,
duplicate keys, invalid types, nonfinite numbers and invalid ranges are rejected with an error.
JSON comments and trailing commas are not supported.

Each configuration is self-contained.
Effective JSON, including CLI overrides, is archived in `INPUT:SETTINGS` and, for newly built
preshots, `PRESHOT.INFO:SETTINGS`. `Settings.json_text` validates and serialises current values.
GSFit's own settings, selected by `gsfit/settings_path`, belong to GSFit and are not part of this schema.

Override paths are slash-separated. Values are JSON literals, with unquoted strings allowed:

```sh
rtgsfit replay analytic --set replay/time_step=0.002 --set build/timing=true
rtgsfit replay analytic --set 'writers/names=["local"]' --set writers/local/path=run.npz
rtgsfit replay path/to/run.json --set replay/pulse=14211
```

The shared schema supplies the type of every setting, including optional ones such as `build/debug`.
Use the bundled JSON presets as templates for private runs; copy the schema hint
with an adjusted relative path if needed, or use the workspace schema association.

| Section | Contents |
|---|---|
| `preshot` | `reader`, optional `builder`, and the boundary settings that go into `PRESHOT.SETTINGS` |
| `signals` | `reader` and its options |
| `replay` | `pulse`, `time_start`, `time_end`, `time_step`, `repeat`, `stop_on_status`, `stop_below_ip` |
| `build` | `timing`, `arch_flags` |
| `capture` | Optional `path` for a native NetCDF capture before offline processing |
| `writers` | `names`, and one section per writer |
| `analytic`, `gsfit`, `freegsnke` | Reader-specific options: grid, sensors, coils, initial guess |

## 9. Storage: MDSplus and local files

Results use GSFit's IMAS-style layout (`GLOBAL:IP`, `GLOBAL.MAG_AXIS:R`, `PROFILES_2D.R_Z:PSI`,
`CONSTRAINTS.FLUX_LOOP.ALL:MEASURED`, ...), so scripts written for GSFit also read RT-GSFit. The
`RTGSFIT` tree is defined by `standard_utility/csv_files/RTGSFIT.csv`, which is generated by
`python -m rtgsfit write-csv` and must be kept identical to it. A local `.npz` has the same
physics and preshot nodes (keys such as `PROFILES_2D.R_Z.PSI`). Every such node is listed in
[data_dictionary.md](data_dictionary.md).

MDSplus also has the common run metadata created by `standard_utility`. For both preshots and results,
the writer fills missing `CODE_VERSION` fields with the RT-GSFit version, Git commit (blank outside a Git
checkout, e.g. a wheel install), installed Python packages, host, user, Python version and UTC write time.
`MATLAB` is `N/A` for this Python writer.
Caller-supplied fields are preserved. The physics viewer displays the timestamp in its configured time
zone. It is write metadata, not a plasma time or a replacement for the archived settings and code
version in `INPUT`.

Node names are at most 12 characters (an MDSplus limit). The tests check that the CSV, the C header
and the data dictionary agree.

### Relationship to the IMAS Data Dictionary

This is a GSFit-compatible storage layout, **not a validated IMAS IDS serialization**. The
[upstream equilibrium schema](https://github.com/iterorganization/IMAS-Data-Dictionary/blob/develop/schemas/equilibrium/dd_equilibrium.xsd)
defines structures, arrays of structures, coordinates, units and COCOS transformations, not just
names. Examples of the distinction:

| RT-GSFit storage | IMAS equilibrium path |
|---|---|
| `GLOBAL.IP[time]` | `equilibrium.time_slice[i].global_quantities.ip` |
| `GLOBAL.MAG_AXIS.R[time]` | `equilibrium.time_slice[i].global_quantities.magnetic_axis.r` |
| `BOUNDARY.PSI[time]` | `equilibrium.time_slice[i].boundary.psi` |
| `PROFILES_2D.R_Z.PSI[time, z, r]` | `equilibrium.time_slice[i].profiles_2d[j].psi`, with explicit grid coordinates |
| `CONSTRAINTS.BP_PROBE.ALL` | `equilibrium.time_slice[i].constraints.b_field_pol_probe[k]` |

Our time-major arrays, shortened MDSplus names, regularisation diagnostics and preshot matrices
are application-specific. New analytic data already use Wb; older Wb/rad archives require conversion.
An exporter must target a specific dictionary version and validate
coordinates, dimensions, units, sign conventions and required metadata. No such exporter exists
yet. The JSON settings schema is application-specific, not the IMAS equilibrium schema.
Choosing JSON for configuration neither prevents a future IMAS exporter nor makes the stored
results a validated IMAS IDS.

## 10. Verification

The tests are replays: the same code path as `rtgsfit replay`.

| Test | Where | What it checks |
|---|---|---|
| C unit tests | `c/tests`, `tests/test_c_core.py` | Least squares vs LAPACKE, Poisson vs a dense solve, finite differences, nulls, boundary, flood fill, argument checks |
| Analytic replay | `tests/test_analytic_replay.py` | `psi` within 1 %, `b_theta` and `j_phi` vs the exact solution; Ip, axis, circular boundary; monotonic convergence; zero current gives `NO_AXIS`; bit-for-bit agreement with v1 |
| Data dictionary, settings, I/O, CLI | `tests/test_*.py` | Names, CSV, generated docs, round trips, preshot validation, enum sizes |
| FreeGSNKE | `tests/test_freegsnke.py` | FreeGSNKE's p' and FF' are linear in `psi_norm` (`alpha_m = alpha_n = 1`), as in RT-GSFit, on the same grid: Ip to 1e-4, `psi` at the axis and boundary to 2e-3 relative, axis to 0.7 mm, `psi` to 1.8e-3 Wb and `j_phi` to 3e3 A/m² everywhere, `P_PRIME` and `FF_PRIME_MU0` to 0.4 % of FreeGSNKE's coefficients; diverted. Needs the `[freegsnke]` extra and a FreeGSNKE checkout at `~/github/freegsnke` for its machine files; CI clones the tag matching the installed FreeGSNKE and runs `pytest --require-freegsnke`, which fails rather than skips if either is missing |
| ST40, `st40_magrun16` | `tests/test_st40_magrun16.py` (offline + TE network) | Offline: node names, the PSU2COIL channel of each coil group in both coil eras, interpolation, dropped times and missing nodes. TE network: the stored preshot PRESHOT26 equals a fresh GSFit build (as for PRESHOT24); the reader gives RT-GSFit exactly the measurements and coil currents GSFit fits (pulses 11089, 14816); vs GSFit for pulses 11089, 14211 and 14816 at 30 and 100 ms: topology, Ip, axis, `psi` at the axis and boundary, every sensor and the IVC eigenmode currents, to 2-3 times the largest difference (below); a `RtgsfitReplay` of 14816 to 100 ms |
| ST40, `st40_tepcs` | `tests/test_st40_tepcs.py` (offline + TE network) | Offline: PSS calibration, drift and magnetic compensation, sample counting with a fast stored clock, missing metadata and records. TE network: the campaign preshot PRESHOT24 equals a fresh GSFit build (floats to round-off, and the archived `preshot` and `gsfit` settings); a replay of pulse 14922 to 100 ms succeeds; fixed-time reconstructions of 11089, 14211 and 14816 at 30 and 100 ms check solver status, plasma current, boundary and topology |
| ST40 timing | `tests/test_timing.py` (TE network, `--timing`) | 1,000 converged calls per case (`st40_tepcs`, pulses 13343, 13345, 13346 at 30 and 100 ms) succeed; sections add up to `TOTAL`; statistics written to `c/cache/timing/` (§6.4) |

Both ST40 suites repeat each fixed time ten times to converge; these are not ten different
time slices. The six cases cover both coil eras and both boundary topologies:

| Pulse | Coil era / TEPCS preshot | 30 ms (0.03 s) | 100 ms (0.1 s) |
|---|---|---|---|
| 11089 | No MCVC / PRESHOT25 | Wall-limited | Wall-limited |
| 14211 | MCVC / PRESHOT24 | Wall-limited | Wall-limited |
| 14816 | MCVC / PRESHOT24 | Wall-limited | Diverted |

The tests assert these topologies, including GSFit's classification in `st40_magrun16`.
`st40_tepcs` fits different inputs from processed MAG, so it is not an identical-input comparison
against GSFit. Where historical PSS compensation metadata are missing, the reader reports the
calibration-only limitation rather than claiming exact historical PCS equivalence.

The tests marked `figures` draw what the analytic, FreeGSNKE and ST40 tests compare, so that a
pass can be checked by eye. They are skipped unless `--figures` is given, so CI never draws them:

    pytest --figures -m figures                  # analytic and FreeGSNKE
    pytest --te-network --figures -m figures     # and both ST40 modes, every case

To run both ST40 suites, including their numerical assertions and figures:

    pytest --te-network --figures tests/test_st40_magrun16.py tests/test_st40_tepcs.py

`-m figures` selects only the figure tests; the other tests are reported as **deselected**, not
failed. Omit `-m figures` to run the numerical tests as well: `pytest --te-network --figures`.

Each run writes PNG and PDF files to a new directory `tests/figures/<UTC time>/` (gitignored), with
`run.txt` recording the time, commit, host and command; an earlier run's directory is never
overwritten. The figures compare RT-GSFit's first, second and last iterations with the reference
(the exact solution, FreeGSNKE or GSFit), with the test's tolerances drawn where it has them.
TEPCS figures instead show the reconstruction alone and residuals against its own measurements:

| Figure | Suites | Shows |
|---|---|---|
| `psi`, `j_phi` | analytic, FreeGSNKE, ST40 MAGRUN16 | Contours, boundaries, axes and x-points over the machine; below, RT-GSFit - reference |
| `psi`, `j_phi` | ST40 TEPCS | Reconstruction maps with the limiter, boundary, axis, x-points and topology; no reference or difference map |
| `constraints` | all | Every magnetic constraint: measured, reconstructed and reference where available; then RT-GSFit's last iteration minus each |
| `convergence` | analytic, FreeGSNKE, ST40 MAGRUN16 | Change of `psi` per iteration, `chi_sq`, relative errors of Ip and `psi` at the axis and boundary, the axis position and `psi` at the axis and boundary |
| `midplane` | analytic | `psi`, `b_theta` and `j_phi` along the grid row nearest the plasma centre, against the exact solution |
| `ivc_eigenmodes`, `passive_currents` | ST40 MAGRUN16 | The fitted IVC eigenmode currents, and the current density and net current of each passive |

ST40 vs GSFit (`st40_magrun16`), the largest difference of RT-GSFit's last iteration over the six
cases (the test's tolerance in brackets): Ip 5.0e-5 relative (1.5e-4); the axis 0.76 mm in R
(2 mm) and 0.47 mm in Z (1.2 mm); `psi` at the axis 2.3e-3 Wb (6e-3) and at the boundary 1.2e-3 Wb
(3e-3); flux loops 9.2e-4 Wb (2.5e-3), Bp probes 3.0e-3 T (6e-3), Rogowski coils 1.3 A (3 A); IVC
eigenmode currents 0.95 A (2.5 A). RT-GSFit's residuals are therefore GSFit's to within these; the
largest is 1.7e-2 Wb for the flux loops (tested to 4.5e-2), 9.9e-2 T for the Bp probes (0.2) and
351 A for the Rogowski coils (750). The two codes use different grids (RT-GSFit
33x65, GSFit 81x161), so `psi` and `j_phi` are compared only in the figures, interpolated onto
RT-GSFit's grid.

Identical inputs do not make the two algorithms identical. RT-GSFit solves the finite-difference
Poisson problem for its fitted plasma current (including the vertical-shift basis), then adds
unshifted coil and passive flux. GSFit instead sums Green's functions and applies its vertical
correction to the total grid flux, including coils and passives, although its magnetic fitting
matrix's vertical-shift column only uses the plasma current.
For pulse 13345 at 100 ms, in an earlier comparison with GSFit on RT-GSFit's 33x65 grid, the
maximum flux difference was 4.685e-3 Wb after 40 RT-GSFit iterations. Subtracting only GSFit's
coil/passive shift from its output map reduced that maximum to 1.222e-3 Wb on the 33x65 grid; on a
63x125 grid, the corresponding residual was 5.682e-4 Wb.
This identifies a contribution from GSFit's external-flux shift and is consistent with a remaining
discretisation difference; it does not isolate every contribution. The subtraction is a diagnostic,
not a rerun of a corrected GSFit solver. Neither solver nor the test tolerances are changed by it.

The analytic solution and the large-aspect-ratio mutual inductances used by the analytic reader are
derived in [analytic_solution.pdf](analytic_solution/analytic_solution.pdf) and
[mutual_inductance.pdf](mutual_inductance/mutual_inductance.pdf) (LaTeX sources alongside).

The analytic regression against v1 needs one detail: v1 wrote the analytic sensor positions to text
files with 6 decimals and read them back, so its measurements differ by about 1e-7. The fit is
ill-conditioned along `P_PRIME` and `DELTA_Z`, which amplifies this to 0.03 % in `fit_dof`. The test
rebuilds v1's rounded measurements, and then agrees with v1 to 1e-4 on every output.

## 11. Migrating from v1

v1 is the code released up to v0.1.2; v2 is release v0.2.0 onwards.

### 11.1 Repository

| v1 | v2 |
|---|---|
| `src/` | `c/src/` |
| `src/constants.c` (generated) | `c/src/preshot_sizes.h` + `preshot_data.c` (generated, not committed) |
| `utility/mdsplus_const_to_file.py` | `c/tools/write_preshot.c`, run by `make -C c SHOT=... RUN_NAME=...` (no Python) |
| `tests/rtgsfit_verify_analytic` | `tests/test_analytic_replay.py` + `database_readers/analytic` |
| `tests/rtgsfit_vs_gsfit` | `tests/test_st40_magrun16.py` + `database_readers/gsfit` |
| `replay_rtgsfit_st40` (GitLab) | `rtgsfit replay st40_magrun16` or `st40_tepcs`; `RtgsfitReplay` for PPAC; private analysis in `rtgsfit_workbench` |
| PRESHOT node written by `replay_rtgsfit_st40` | `rtgsfit preshot st40_tepcs` |

### 11.2 Preshot constants

| v1 C constant / MDSplus node | v2 node (C name `GROUP_NODE`) |
|---|---|
| `N_FLUX_LOOPS` / `N_F_LOOPS` | `SIZES:N_FLUX_LOOP` |
| `N_BP_PROBES` | `SIZES:N_BP_PROBE` |
| `N_ROGOWSKI_COILS` / `N_ROG_COILS` | `SIZES:N_ROGOWSKI` |
| `N_LTRB` | `SIZES:N_EDGE` |
| `N_COEF` | `SIZES:N_FIT_DOF` |
| `N_PLS` | `SIZES:N_PLASMA` |
| `N_VESS` | `SIZES:N_PASSIVE` |
| `N_SENS_PCS` | `SIZES:N_MAG_SIGNAL` |
| v1 `N_MEAS` (constraints + regularisation) | `SIZES:N_FIT_TARGET` |
| `N_LIMIT` | `SIZES:N_LIMITER` |
| `N_LCFS_MAX` | removed (the outline is post-processed) |
| `FRAC` | `SETTINGS:XPT_FRACTION` |
| `THRESH` | `SETTINGS:TOLERANCE` |
| `DR`, `DZ`, `R_VEC`, `Z_VEC` | `GRID:D_R`, `GRID:D_Z`, `GRID:R`, `GRID:Z` |
| `R_GRID`, `Z_GRID` | `GRID:R_FLAT`, `GRID:Z_FLAT` |
| `INV_R_MU0` | `GRID:INV_R` (mu0 removed; FF' coefficient rescaled) |
| `MASK_LIM` | `GRID:MASK_LIMITER` |
| `G_GRID_COIL`, `G_GRID_VESSEL` | `GRID:G_COIL`, `GRID:G_PASSIVE` |
| `INV_R_LTRB_MU0` / `INV_R_L_MU0` | `EDGE:INV_MU0_R` |
| `G_LTRB` | `EDGE:G_EDGE` |
| `LIMIT_R`, `LIMIT_Z` | `LIMITER:R`, `LIMITER:Z` |
| `LIMIT_IDX`, `LIMIT_WEIGHT` / `LIMIT_W` | `LIMITER:GRID_INDEX`, `LIMITER:GRID_WEIGHT` |
| `R_MU0_DZ2` | `POISSON:RHS_SCALE` |
| `LOWER_BAND`, `UPPER_BAND`, `PERM_IDX` | `POISSON:R_PLUS`, `POISSON:R_MINUS` (the stencil; section 11.5) |
| `SENS_NAMES` | `CONSTRAINT:MAG_SIGNALS` |
| `SENSOR_REPLACEMENT_MATRIX` / `SENS_REP_MAT` | `CONSTRAINT:SIGNAL2CON` |
| `G_MEAS_COIL` / `GREENS.MEAS_COIL` | `CONSTRAINT:G_COIL` |
| `WEIGHT` | `FIT:WEIGHT` |
| `G_GRID_MEAS_WEIGHT` / `GREENS.GRID_MEAS_W` | `FIT:G_GRID` (transposed) |
| `G_COEF_MEAS_WEIGHT` / `GREENS.COEF_MEAS_W` | `FIT:G_PASSIVE` (passive DOFs only, transposed) |
| `COEF_NAMES` | `FIT:DOF_NAMES` |
| `MEAS_NAMES` | `FIT:TARGET_NAMES` (full names, e.g. `L001` → `PSI_FLOOP_001`) |
| `COIL_NAMES`, `COIL_SIGNALS` | `COIL:NAMES`, `COIL:COIL_SIGNALS` |
| `COIL_MATRIX` | `COIL:SIGNAL2CUR` (transposed relative to v1, see below) |
| `INITIAL_COND.FLUX_NORM`, `INITIAL_COND.MASK` | `INITIAL:PSI_NORM`, `INITIAL:MASK` |

`COIL:SIGNAL2CUR` is stored [N_COIL, N_COIL_SIGNAL] (`coil_current = SIGNAL2CUR @ coil_signal`), like every
other matrix and like the settings' `gsfit/coils/matrix`. It is the transpose of v1's `COIL_MATRIX`, which v1 stored
so that MATLAB, reading MDSplus arrays column-major, saw [N_COIL, N_COIL_SIGNAL] directly. The PCS now transposes it
once in `pss/initialise_rtgsfit.m`, as it transposes `CONSTRAINT:SIGNAL2CON`, so `RTGSFIT_signal2cur * coil_signal` in
MATLAB/Simulink is unchanged. `PRESHOT21`'s matrix is the transpose of v1 `RUN10`'s. The node was renamed rather
than transposed in place, so a preshot with the old orientation fails to load instead of giving wrong currents.

ST40's MCVC-era matrix is 8 × 8, so the size checks in `pss/initialise_rtgsfit.m` can't catch a transposed
matrix. It would silently give wrong currents: SOL would come from the MCVC PSU and MCB from the PSH PSU.
`rtgsfit()` only receives the coil currents and can't detect this, but `rtgsfit post-process` rejects a capture whose
`coil_current` isn't `COIL:SIGNAL2CUR @ coil_signal`.

`CONSTRAINT:SIGNAL2CON` is stored [N_CONSTRAINT, N_MAG_SIGNAL] (`constraint_measured = SIGNAL2CON @ mag_signal`),
like `COIL:SIGNAL2CUR`, so MATLAB reads its transpose and the PCS transposes it back. It is 56 × 56 for ST40 TEPCS, so a
size check can't catch a transposed matrix either. The PCS checks by name that every constraint that is also a
magnetic signal has a unit row, which catches a wrong signal order. It does not catch a transposed `PRESHOT21`
matrix: its six replaced Rogowski coils use only the six extra flux-loop voltages, so the matrix is the identity
except for a 6 × 6 block. `rtgsfit post-process` rejects a capture whose `constraint_measured` isn't
`CONSTRAINT:SIGNAL2CON @ mag_signal`.

### 11.3 `rtgsfit()` arguments

| v1 | v2 |
|---|---|
| `meas_pcs` | `constraint_measured`; the caller applies `CONSTRAINT:SIGNAL2CON` to `mag_signal` first (section 11.4) |
| `coil_curr` | `coil_current` |
| `flux_norm`, `flux_total` | `psi_norm`, `psi` |
| `coef` | `fit_dof` |
| `meas_model`, `n_meas_model` | `constraint_reconstructed` (`fit_prediction` is internal) |
| | `j_phi`, `chi_sq_total` (new) |
| `chi_sq_err` | `chi_sq_magnetic` |
| `flux_boundary`, `plasma_current` | `boundary_psi`, `ip` |
| `r_mag_axis`, `z_mag_axis`, `mag_axis_flux` | `axis_r`, `axis_z`, `axis_psi` |
| `r_cur_centroid`, `z_cur_centroid` | `current_centroid_r`, `current_centroid_z` |
| `xpt_flux`, `xpt_arrays_size` | `xpt_psi`, and one length per array |
| `lcfs_r`, `lcfs_z`, `lcfs_n` | removed: v1 already returned zeros |
| `lcfs_err_code` (output) | the return value |
| `lapack_dgelss_info` | `lapack_info` |

### 11.4 Behaviour changes

* Every array argument has a length, checked on every call; sizes are `enum` constants.
* The status is returned rather than written to `lcfs_err_code`, and includes
  `ARGUMENT_SIZE` and `LAPACK`. On failure, `psi_norm` and `mask` are unchanged (as in v1);
  `boundary_psi` is still reported if it was found.
* `st40_tepcs` does not use PSU2COIL in either v1 or v2. It reads the TEPCS signals using the PSS
  calibration, as the PCS does. The lower Ip seen in the v2 replay of pulse 14925 was caused by the
  preshot, not a change to the algorithm or PSU-current correction: the old v1 PCS configuration uses
  `RUN10`, whose `I_ROG_INIVC000` Greens are 2–3% smaller than the newer `RUN19` (v1 schema), which
  matches v2's `PRESHOT21`. Prefer `RUN19`/`PRESHOT24` for current-era PCS work; `st40_magrun16` uses
  PSU2COIL coil currents as described in section 7.3.
* The caller applies the sensor replacement, as it already applied the coil matrix: `rtgsfit()` takes
  `constraint_measured = CONSTRAINT:SIGNAL2CON @ mag_signal` [`N_CONSTRAINT`] instead of `mag_signal`, and no longer
  returns `constraint_measured`, so it only fits. The PCS applies the replacement with a Simulink Gain block beside
  the coil matrix; a replay uses `Signals.constraint_measured()`. Captures keep both (`rtgsfit-capture-4` moves
  `constraint_measured` from `OUTPUT` to `INPUT`). `CONSTRAINT:SIGNAL2CON` and
  `CONSTRAINT:MAG_SIGNALS` are still built with the Greens functions, so their rows always match.
* The boundary outline and shape are computed in Python after the replay.
* The analytic test uses exact sensor positions (v1 rounded them to 6 decimals).

### 11.5 Original v2 preshots and fit names

New preshots use `N_FIT_TARGET`, `N_FIT_DOF`, `FIT:TARGET_NAMES`, `FIT:DOF_NAMES`
and `GRID:INV_R`. Results use `FIT:DOF_VALUES`; the old `FIT:X_VEC` name is not
written alongside it. Existing local preshots with the original v2 sizes are explicitly migrated
on loading. For remote original-v2 preshots, select
`preshot/rtgsfit_mdsplus/legacy_schema=true`.
Migration converts metadata and the inverse-R basis; it does not modify the remote tree.
Use `legacy_schema=false` when reading a newly generated preshot.
Migration requires `FIT:DOF_UNITS`: it does not infer missing passive units. The old `RUN21`
does not have this node and must be rebuilt under a new run name. The bundled ST40 settings now
read 99000230 `PRESHOT24` (TEPCS) or `PRESHOT26` (MAG RUN16) with `legacy_schema=false`.

The earlier coefficient-named v2 layout is now DOF-named: `N_FIT_COEF` becomes
`N_FIT_DOF`, `FIT:COEF_NAMES` becomes `FIT:DOF_NAMES`, and result nodes
`FIT:COEFFICIENTS`/`COEF_UNITS` become `FIT:DOF_VALUES`/`DOF_UNITS`.
`Preshot.from_nested()` accepts the earlier coefficient-named preshot without rescaling its
arrays.

The fit Greens functions `FIT:A_GRID [N_GRID, N_FIT_TARGET]` and `FIT:A_PASSIVE [N_PASSIVE,
N_FIT_TARGET]` are now `FIT:G_GRID` and `FIT:G_PASSIVE`, stored `[N_FIT_TARGET, source]` like every
other Greens function. `Preshot.from_nested()` transposes the old arrays, so the content hash is
unchanged. The result x-points `XPOINTS.ALL` are now `XPT.ALL`, as in GSFit, and the unit of
`CONSTRAINTS.PF_PASSIVE.ALL:RECONSTRUCT` is `mixed` (see `FIT:DOF_UNITS`). This layout was
identified as `rtgsfit-7`. `rtgsfit-6` was `rtgsfit-5` plus the post-processed
`BOUNDARY.BOUNDING`, `SOL` and `SEC_XPT` nodes (section 4.11). Regenerate stored preshots
before reading them through the current non-legacy MDSplus schema.

The PCS magnetic signals were called `meas`; they are now `mag_signal`, matching `coil_signal`.
`SIZES:N_MEAS` becomes `SIZES:N_MAG_SIGNAL`, `MEAS:NAMES` becomes `CONSTRAINT:MAG_SIGNALS` and
`COIL:SIGNALS` becomes `COIL:COIL_SIGNALS`, so each list of signal names sits beside the matrix whose
columns it names (`CONSTRAINT:SIGNAL2CON`, `COIL:SIGNAL2CUR`) and has the same name as the argument
it orders. The result node
`INPUT:MEAS` becomes `INPUT:MAG_SIGNAL` (`rtgsfit-7`), and the capture variable `meas` becomes
`mag_signal` (`rtgsfit-capture-3`). The `rtgsfit()` argument was renamed `mag_signal` and has since been replaced by
`constraint_measured` (section 11.4). Preshots with the old names are not migrated: `PRESHOT06`, `PRESHOT07` and
`PRESHOT08` were rewritten unchanged as `PRESHOT09`, `PRESHOT10` and `PRESHOT11`.

The coil matrix `COIL:MATRIX` [N_COIL_SIGNAL, N_COIL] (`coil_current = coil_signal @ MATRIX`) becomes its transpose
`COIL:SIGNAL2COIL` [N_COIL, N_COIL_SIGNAL] (`coil_current = SIGNAL2COIL @ coil_signal`), so every preshot matrix is
row-major with `y = M x` (section 11.2). It is not migrated either: `PRESHOT09`, `PRESHOT10` and `PRESHOT11` were
rewritten as `PRESHOT12`, `PRESHOT13` and `PRESHOT14`, with only this node changed. The solver checksums are
unchanged, because the C library does not use the coil matrix.

The Poisson LU factors `POISSON:LOWER_BAND`, `UPPER_BAND` and `PERMUTATION` become the stencil
coefficients `POISSON:R_PLUS` and `R_MINUS` (section 4.5); the solver computes its tables from them
when the preshot is compiled. Python migrates a preshot with LU factors by checking which operator
(Grad-Shafranov or Laplacian) they reproduce, and rejects it if neither matches. The C generator does
not migrate, so `PRESHOT12`, `PRESHOT13` and `PRESHOT14` were rewritten as `PRESHOT17`, `PRESHOT15` and
`PRESHOT16`, with only the Poisson nodes changed, and the private fixture 52000230 `TEST05` as `TEST06`.

`SETTINGS:IP_SIGN` is new: the sign of the plasma current, fixed before the pulse, which orients the
flux for the axis and boundary search (section 4.6). Python reads a preshot without it as
`IP_SIGN = +1`, the only direction earlier preshots were built for; the C generator needs the node,
so `PRESHOT15`, `PRESHOT16` and `PRESHOT17` were rewritten as `PRESHOT18`, `PRESHOT19` and
`PRESHOT20`, and `TEST06` as `TEST07`, with only `IP_SIGN` added.
Captures (`rtgsfit-capture-5`) embed the new nodes; earlier captures are rejected.

`SETTINGS:IP_MIN` now also decides whether there is a plasma (status `IP_BELOW_MIN`, section 4.6),
not only whether the current centroid is computed. The ST40 presets raise it from 1 kA to 40 kA, so
`PRESHOT18`, `PRESHOT19` and `PRESHOT20` were rewritten as `PRESHOT21`, `PRESHOT22` and `PRESHOT23`
with only `IP_MIN` changed. The older runs still load and compile.

`PRESHOT24`–`26` use `CONSTRAINT:SIGNAL2CON` and `COIL:SIGNAL2CUR` instead of
`CONSTRAINT:REPLACEMENT` and `COIL:SIGNAL2COIL`. This is a rename only, **not** the earlier
`COIL:MATRIX` transpose. They were published as new runs; the original runs are unchanged.
Python, the C generator and PCS read either complete pair from MDSplus; mixed names are rejected.
The C generator writes the new symbols for both pairs and also reads version 3 binary preshot files
(new files are version 4). Results (`rtgsfit-8`) and captures (`rtgsfit-capture-6`) embed the new names.
The packaged Python defaults now select `PRESHOT24` and `PRESHOT26`. Update the PCS source pin and
PRESHOT run together when rolling out the matching C reader. `BEST` remains `RUN19`.

Old result archives are not silently relabelled: their coefficient and native analytic flux
conventions differ. Reprocess a complete capture or explicitly convert those conventions.
Regenerate the external RTGSFIT CSV before writing the new result schema; the writer checks
that it matches. No legacy nodes are deleted automatically.

## 12. Future work

* More plasma degrees of freedom (higher-order p' and FF'), and other constraints (MSE, pressure).
* Gaps and the boundary outline in C, if the PCS needs them.

## 13. References

* J.-M. Moret et al., "Tokamak equilibrium reconstruction code LIUQE and its real time
  implementation", Fusion Eng. Des. 91 (2015) 1. doi:10.1016/j.fusengdes.2014.09.019
* O. Sauter and S. Yu. Medvedev, "Tokamak coordinate conventions: COCOS", Comput. Phys. Commun. 184
  (2013) 293. doi:10.1016/j.cpc.2012.09.010
* GSFit: <https://github.com/tokamak-energy/gsfit>
* FreeGSNKE: <https://github.com/FusionComputingLab/freegsnke>
* IMAS Data Dictionary: <https://imas-data-dictionary.readthedocs.io/>
