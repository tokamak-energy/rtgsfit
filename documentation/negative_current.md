# Negative plasma current

`rtgsfit()` reconstructs equilibria with either sign of plasma current. The coordinate convention
is still COCOS 13: a negative current is a reversed current, not a different coordinate system.

## How it works

Most of `rtgsfit()` is linear in the currents: the Green's-function sums, the least-squares fit, the
Poisson solve and the total flux (manual sections 4.3 to 4.6). Signed coil, passive and plasma
currents pass through them unchanged, and the fitted DOF values take either sign.

The axis, x-point, boundary and core searches (sections 4.7 to 4.9) are not linear. They assume that
`psi` is largest on the magnetic axis, which is true for positive current, because
`Δ* psi = -2 pi mu0 R j_phi`. For negative current `psi` is smallest on the axis. Rather than
changing every comparison, `rtgsfit()` gives those steps the oriented flux:

    orientation  = -1 if ip < 0, else +1
    psi_oriented = orientation psi

| Step | Why the oriented flux is enough |
|---|---|
| Magnetic axis and x-points | Negating `psi` leaves the null positions and the sign of the Hessian determinant (o-point or x-point) unchanged; the axis is the largest `psi_oriented` |
| X-point order and filter | Sorted by descending `psi_oriented`; the core-side test is purely geometric |
| Limiter `psi` and boundary choice | Largest `psi_oriented` on the core side, as for positive current |
| Core flood fill | `psi_oriented > boundary_psi_oriented` |
| Normalised flux | `(psi - axis_psi) / (boundary_psi - axis_psi)` is the same for `psi` and `-psi` |
| Current centroid | Computed when `|ip| > SETTINGS:IP_MIN`; the ratio `sum(j_phi R) / sum(j_phi)` is sign-neutral |

The physical flux is never overwritten. `psi` is returned as computed, and `axis_psi`,
`boundary_psi` and `xpt_psi` are multiplied by `orientation` again before `rtgsfit()` returns, on the
error paths too. `xpt_*` are sorted by descending oriented flux, so the innermost x-point is still
first. `RTGSFIT_ERR_BOUNDARY_ABOVE_AXIS` means that the boundary is beyond the axis in oriented
flux: `boundary_psi > axis_psi` for positive current, `<` for negative current.

`psi_norm` and `mask`, which carry the Picard state from one call to the next, do not depend on the
sign. The current can therefore reverse between calls and the next call starts from the same state.

The Python post-processing is sign-neutral too. `boundary_shape()` traces the oriented flux, so the
outline runs the same way for either sign. `separatrix()` takes the orientation from
`sign(axis_psi - boundary_psi)`.

Positive-current results are bit-for-bit unchanged: multiplying by +1 is exact.

## Near zero current

`rtgsfit()` never returns early because the current is small. Every step runs at every call, so
the run time does not depend on the plasma current; the PCS needs a steady cycle time.

The orientation follows the sign of the fitted current, `ip < 0`, so the search is symmetric. When
`|ip| <= SETTINGS:IP_MIN` the fit is dominated by noise and the sign of the current, and so the
orientation, can change from call to call. That is harmless to the state, which is sign-neutral, but
the results there should not be used for control, whatever the orientation:

* At exactly zero plasma current there is usually no o-point, and the status is `NO_AXIS`
  (`test_zero_current_fails_cleanly`).
* At small current of either sign the search can report an o-point of the vacuum field instead of
  the plasma's.

Other choices are possible, and can be changed without touching the linear parts:

| Policy | For | Against |
|---|---|---|
| `-1` if `ip < 0` (implemented) | Symmetric; simplest to explain | The orientation follows noise near zero (harmless to the state, which is sign-neutral) |
| `-1` if `ip < -IP_MIN` | Unchanged for every `ip >= 0`; the orientation flips only for a clearly negative current | Asymmetric near zero: small negative currents are searched as positive |
| Flag `NO_AXIS` when `|ip| <= IP_MIN`, after every step has run | The caller cannot use a near-zero equilibrium by mistake; timing unchanged | Hides equilibria the search did find; changes the v1 behaviour at small positive current |
| Hysteresis on the orientation | Stable through noise | Needs state held by the caller, a new argument of `rtgsfit()` |

## Tests

* `tests/test_analytic_replay.py::test_negative_current_is_the_exact_mirror` replays the analytic
  equilibrium with every measurement and coil current negated at alternate calls, starting
  negative. `ip`, all fluxes, fields, `j_phi`, the DOF values and the predicted constraints are
  exactly negated. The axis, x-point positions, mask, normalised flux, boundary outline, chi-square
  and status are bit-for-bit identical. It repeats this at 500 A, below `SETTINGS:IP_MIN`, where
  the orientation still follows the sign of `ip`.
* `tests/test_separatrix.py` runs the diverted and limited separatrix tests with `psi` negated.
* `tests/test_analytic_replay.py::test_zero_current_fails_cleanly` checks zero current.

## Still to do

* Validate against an independent negative-current equilibrium, for example from GSFit or
  FreeGSNKE, with a diverted plasma.
* Audit the rest of the PCS. A first look at the generated code (`RT_Diagnostics.c`,
  `Control_Variables.c`) found no sign assumption on the RT-GSFit side: the input switch follows the
  enable/reset flag, not ip, and the `Sat_Ip_RTGSFIT` limits are symmetric, ±2 MA. PCS logic that
  does not use RT-GSFit, such as plasma detection or phase changes, may still assume positive current.
