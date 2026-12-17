/*
 * Free-boundary Poisson solver for the poloidal flux produced by the plasma current.
 *
 * We solve  Delta* psi = -mu0 R j_phi  on the rectangular grid, with the free-boundary condition
 * that psi is produced by j_phi alone. The method follows von Hagenow and Lackner, as described
 * in Moret et al. 2015, section 4.2:
 *   1. Solve with psi = 0 on the edge of the grid.
 *   2. From the normal derivative of that solution on the edge, the edge Green's function gives
 *      the true psi on the edge.
 *   3. Solve again, with that psi as the Dirichlet condition on the edge.
 *
 * The 5-point finite-difference operator, scaled by d_z^2, is
 *   psi[i_z + 1] + psi[i_z - 1] + r_plus psi[i_r + 1] + r_minus psi[i_r - 1]
 *       - (2 + r_plus + r_minus) psi
 * at interior points, with identity rows on the edge. Its coefficients do not depend on Z, so a
 * discrete sine transform in Z separates it into one tridiagonal system in R per mode. A
 * fixed-boundary solve is a sine transform (a matrix product with `sine`), a tridiagonal solve
 * per mode with the eliminated coefficients `inv_pivot` and `upper`, and the inverse transform.
 * The tables are computed at preshot compile time by `poisson_tables()` (poisson_tables.h).
 */
#ifndef RTGSFIT_POISSON_SOLVER_H
#define RTGSFIT_POISSON_SOLVER_H

#include <stdint.h>

#include "grid.h"

struct poisson_operator
{
    struct rtgsfit_grid grid;
    const double *r_plus; /* [n_r] coefficient of psi[i_r + 1]; edge values are unused */
    int32_t n_r_plus;
    const double *r_minus; /* [n_r] coefficient of psi[i_r - 1]; edge values are unused */
    int32_t n_r_minus;
    const double *sine; /* [(n_z - 2) * (n_z - 2)] */
    int32_t n_sine;
    const double *inv_pivot; /* [(n_r - 2) * (n_z - 2)] */
    int32_t n_inv_pivot;
    const double *upper; /* [(n_r - 2) * (n_z - 2)] */
    int32_t n_upper;
    const double *edge_inv_mu0_r; /* [n_edge] 1 / (mu0 R) on the edge */
    int32_t n_edge_inv_mu0_r;
    const double *edge_g_edge; /* [n_edge * n_edge] psi on the edge per unit edge current */
    int32_t n_edge_g_edge;
};

/* Return the number of doubles of workspace needed by `poisson_solve_free_boundary()`. */
static inline int32_t poisson_work_size(const struct rtgsfit_grid *grid)
{
    return 2 * grid_n_grid(grid) + 2 * grid_n_edge(grid);
}

/*
 * Solve `A * psi = rhs`, where `A` is the five-point discretization of the Grad-Shafranov
 * operator scaled by `d_z^2`. For a plasma solve, interior `rhs` values are
 * `-POISSON_RHS_SCALE * j_phi`. The edge rows of `A` are identity rows, so edge entries of `rhs`
 * are the prescribed Dirichlet values of `psi`.
 *
 * `rhs` is input data and is not modified (unless it is `psi`); `work` is scratch space.
 * rhs[n_rhs] and psi[n_psi] are grid arrays (length n_grid); work[n_work] needs n_grid doubles.
 */
int32_t poisson_solve_fixed_boundary(const struct poisson_operator *op,
                                     const double rhs[],
                                     const int32_t n_rhs,
                                     double psi[],
                                     const int32_t n_psi,
                                     double work[],
                                     const int32_t n_work);

/*
 * Solve the free-boundary problem.
 *
 * rhs[n_rhs] is -POISSON_RHS_SCALE * j_phi on the grid, with
 * POISSON_RHS_SCALE = (2 pi / INFO:PSI_TO_WB) mu0 R d_z^2 (INFO:PSI_TO_WB = 1 for new preshots).
 * Its edge values are ignored (treated as zero).
 * psi[n_psi] receives the plasma psi on the grid. work[n_work] must hold at least
 * `poisson_work_size()` doubles.
 */
int32_t poisson_solve_free_boundary(const struct poisson_operator *op,
                                    const double rhs[],
                                    const int32_t n_rhs,
                                    double psi[],
                                    const int32_t n_psi,
                                    double work[],
                                    const int32_t n_work);

#endif /* RTGSFIT_POISSON_SOLVER_H */
