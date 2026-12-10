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

    psi_oriented = SETTINGS:IP_SIGN psi

`PRESHOT.SETTINGS:IP_SIGN`, +1 or -1, is the sign of the plasma current. It is set before the pulse
(`preshot/boundary/ip_sign` in the settings), with the coil programming that sets the direction of
the current.

| Step | Why the oriented flux is enough |
|---|---|
| Magnetic axis and x-points | Negating `psi` leaves the null positions and the sign of the Hessian determinant (o-point or x-point) unchanged; the axis is the largest `psi_oriented` |
| X-point order and filter | Sorted by descending `psi_oriented`; the core-side test is purely geometric |
| Limiter `psi` and boundary choice | Largest `psi_oriented` on the core side, as for positive current |
| Core flood fill | `psi_oriented > boundary_psi_oriented` |
| Normalised flux | `(psi - axis_psi) / (boundary_psi - axis_psi)` is the same for `psi` and `-psi` |
| Current centroid | Computed when `|ip| > SETTINGS:IP_MIN`; the ratio `sum(j_phi R) / sum(j_phi)` is sign-neutral |

The physical flux is never overwritten. `psi` is returned as computed, and `axis_psi`,
`boundary_psi` and `xpt_psi` are multiplied by `SETTINGS:IP_SIGN` again before `rtgsfit()` returns,
on the error paths too. `xpt_*` are sorted by descending oriented flux, so the innermost x-point is still
first. `RTGSFIT_ERR_BOUNDARY_ABOVE_AXIS` means that the boundary is beyond the axis in oriented
flux: `boundary_psi > axis_psi` for positive current, `<` for negative current.

The Python post-processing is sign-neutral too. `boundary_shape()` traces the oriented flux, so the
outline runs the same way for either sign. `separatrix()` takes the orientation from
`sign(axis_psi - boundary_psi)`.

Positive-current results are bit-for-bit unchanged: multiplying by +1 is exact. Preshots written
before `SETTINGS:IP_SIGN` existed are read by Python with `IP_SIGN = +1`; the C generator needs the node.

## Current of the other sign

A fitted current against `SETTINGS:IP_SIGN` finds no plasma: the search looks for the wrong
extremum, and the status is usually `BOUNDARY_ABOVE_AXIS`. This is deliberate. After ST40 pulse
14926 terminates (about 264 ms), the fit still finds about -15 kA, current in the vessel that the
fit attributes to the plasma. With the orientation taken from the sign of `ip`, the replay of that
pulse (example 01) reported a status-0 "plasma" at R = 0.68 m from 264 to 300 ms. With
`IP_SIGN = +1` all of those calls fail, as they did before negative current was supported.

## Near zero current

`rtgsfit()` never returns early because the current is small. Every step runs at every call, so
the run time does not depend on the plasma current; the PCS needs a steady cycle time.

* At exactly zero plasma current there is usually no o-point, and the status is `NO_AXIS`
  (`test_zero_current_fails_cleanly`).
* At small current the search can report an o-point of the vacuum field instead of the plasma's.
  Status 0 alone does not prove that there is a plasma.

Other choices were considered:

| Policy | For | Against |
|---|---|---|
| `SETTINGS:IP_SIGN`, fixed before the pulse (implemented) | Current of the other sign is never a plasma; no new `rtgsfit()` argument; the PCS block is unchanged | A pulse with the other sign needs its own preshot |
| `-1` if `ip < 0` | Symmetric; needs no setting | Vessel current after termination is reported as a plasma (pulse 14926 above) |
| `-1` if `ip < -IP_MIN` | Unchanged for every `ip >= 0` | Same problem for any negative current above `IP_MIN` |
| A `rtgsfit()` argument set by the PCS each pulse | No new preshot run for the other sign | A new input of the PCS block |

## Tests

* `tests/test_analytic_replay.py::test_negative_current_is_the_exact_mirror` replays the analytic
  equilibrium with `SETTINGS:IP_SIGN = -1` and every measurement and coil current negated. `ip`,
  all fluxes, fields, `j_phi`, the DOF values and the predicted constraints are exactly negated. The
  axis, x-point positions, mask, normalised flux, boundary outline, chi-square and status are
  bit-for-bit identical.
* `tests/test_analytic_replay.py::test_current_of_the_other_sign_finds_no_plasma` replays the
  negated equilibrium with `SETTINGS:IP_SIGN = +1`; every call fails.
* `tests/test_separatrix.py` runs the diverted and limited separatrix tests with `psi` negated.
* `tests/test_analytic_replay.py::test_zero_current_fails_cleanly` checks zero current.

## Still to do

* Validate against an independent negative-current equilibrium, for example from GSFit or
  FreeGSNKE, with a diverted plasma.
* Audit the rest of the PCS. A first look at the generated code (`RT_Diagnostics.c`,
  `Control_Variables.c`) found no sign assumption on the RT-GSFit side: the input switch follows the
  enable/reset flag, not ip, and the `Sat_Ip_RTGSFIT` limits are symmetric, ±2 MA. PCS logic that
  does not use RT-GSFit, such as plasma detection or phase changes, may still assume positive current.
