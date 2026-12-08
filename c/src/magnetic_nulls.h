/*
 * Magnetic nulls: points where grad(psi) = 0. The o-point with the largest psi is the magnetic
 * axis; the saddle points are x-points. For negative plasma current, `rtgsfit()` passes -psi, so
 * that the axis is still the largest.
 */
#ifndef RTGSFIT_MAGNETIC_NULLS_H
#define RTGSFIT_MAGNETIC_NULLS_H

#include <stdint.h>

#include "grid.h"

/*
 * Locate the magnetic axis and the x-points of psi.
 *
 * Each grid cell is examined from each of its four corners that lie inside the limiter. psi is
 * expanded to second order about the corner, and the stationary point of that expansion is
 * accepted if it lies inside the cell. If several corners give a null, the one closest to its
 * corner is used. A positive Hessian determinant means an o-point; a negative one, an x-point.
 * `tolerance` must be finite and positive; the Hessian determinant must exceed it in magnitude.
 *
 * psi[n_psi], mask_limiter[n_mask_limiter] are grid arrays.
 * xpt_r, xpt_z, and xpt_psi are output buffers; their lengths n_xpt_r, n_xpt_z, and n_xpt_psi
 * must match. *xpt_n receives the number of valid entries, up to the buffer capacity. Coordinates
 * use the grid's units; xpt_psi uses the same units as psi.
 * *axis_found is 1 if an o-point was found, and then axis_r, axis_z, axis_psi are set.
 *
 * Returns RTGSFIT_ERR_TOO_MANY_XPTS and stops as soon as *xpt_n reaches the buffer capacity.
 */
int32_t magnetic_nulls_find(const struct rtgsfit_grid *grid,
                            const double psi[],
                            const int32_t n_psi,
                            const int32_t mask_limiter[],
                            const int32_t n_mask_limiter,
                            double tolerance,
                            int32_t *axis_found,
                            double *axis_r,
                            double *axis_z,
                            double *axis_psi,
                            double xpt_r[],
                            const int32_t n_xpt_r,
                            double xpt_z[],
                            const int32_t n_xpt_z,
                            double xpt_psi[],
                            const int32_t n_xpt_psi,
                            int32_t *xpt_n);

/*
 * Set *is_core_side to 1 if (r, z) is on the same side as the magnetic axis of every x-point,
 * where "side"
 * is the half-plane through the x-point perpendicular to the line joining it to the axis.
 * Only the first xpt_n entries are used. Returns a status, not a boolean.
 */
int32_t magnetic_nulls_is_core_side(double r,
                                    double z,
                                    double axis_r,
                                    double axis_z,
                                    const double xpt_r[],
                                    const int32_t n_xpt_r,
                                    const double xpt_z[],
                                    const int32_t n_xpt_z,
                                    int32_t xpt_n,
                                    int32_t *is_core_side);

/*
 * Remove x-points that are hidden behind another x-point, as seen from the magnetic axis:
 * x-point j is removed if it is not on the core side of some other x-point i. The remaining
 * x-points keep their order and *xpt_n is reduced.
 *
 * keep[n_keep] is integer workspace with n_keep >= *xpt_n.
 */
int32_t magnetic_nulls_filter_xpts(double axis_r,
                                   double axis_z,
                                   double xpt_r[],
                                   const int32_t n_xpt_r,
                                   double xpt_z[],
                                   const int32_t n_xpt_z,
                                   double xpt_psi[],
                                   const int32_t n_xpt_psi,
                                   int32_t *xpt_n,
                                   int32_t keep[],
                                   const int32_t n_keep);

/* Sort the first xpt_n x-points by descending psi. */
int32_t magnetic_nulls_sort_xpts(double xpt_r[],
                                 const int32_t n_xpt_r,
                                 double xpt_z[],
                                 const int32_t n_xpt_z,
                                 double xpt_psi[],
                                 const int32_t n_xpt_psi,
                                 int32_t xpt_n);

#endif /* RTGSFIT_MAGNETIC_NULLS_H */
