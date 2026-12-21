/*
 * Tables of the sine-transform Poisson solver (see poisson_solver.h).
 *
 * They depend only on the grid and the radial stencil, so c/tools/write_preshot.c computes them
 * once, when the preshot is compiled, and writes them into preshot_data.c. This file is therefore
 * not part of librtgsfit, and does not need BLAS.
 */
#ifndef RTGSFIT_POISSON_TABLES_H
#define RTGSFIT_POISSON_TABLES_H

#include <stdint.h>

#include "grid.h"

/*
 * Fill the tables from r_plus[n_r] and r_minus[n_r], the coefficients of psi[i_r + 1] and
 * psi[i_r - 1] in the d_z^2-scaled five-point operator. Only interior values (0 < i_r < n_r - 1)
 * are used; they must be positive. With n_mode = n_z - 2 and n_inner = n_r - 2:
 *   sine[n_mode][n_mode]        sine[k][j] = sin(pi (k + 1) (j + 1) / (n_z - 1)), symmetric
 *   inv_pivot[n_inner][n_mode]  1 / pivot of the tridiagonal elimination in R of each mode
 *   upper[n_inner][n_mode]      the eliminated super-diagonal, r_plus * inv_pivot (0 in the last row)
 */
int32_t poisson_tables(const struct rtgsfit_grid *grid,
                       const double r_plus[],
                       const int32_t n_r_plus,
                       const double r_minus[],
                       const int32_t n_r_minus,
                       double sine[],
                       const int32_t n_sine,
                       double inv_pivot[],
                       const int32_t n_inv_pivot,
                       double upper[],
                       const int32_t n_upper);

#endif /* RTGSFIT_POISSON_TABLES_H */
