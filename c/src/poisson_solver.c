#include "poisson_solver.h"

#include <cblas.h>
#include <string.h>

#include "finite_difference.h"

static int32_t operator_check(const struct poisson_operator *op)
{
    if (!op)
    {
        return RTGSFIT_ERR_ARGUMENT_SIZE;
    }
    const int32_t status = grid_check(&op->grid);
    if (status != RTGSFIT_OK)
    {
        return status;
    }
    const int32_t n_mode = op->grid.n_z - 2;
    const int32_t n_inner = op->grid.n_r - 2;
    const int32_t n_edge = grid_n_edge(&op->grid);
    RTGSFIT_CHECK_SIZE(op->n_r_plus, op->grid.n_r);
    RTGSFIT_CHECK_SIZE(op->n_r_minus, op->grid.n_r);
    RTGSFIT_CHECK_SIZE(op->n_sine, (int64_t)n_mode * n_mode);
    RTGSFIT_CHECK_SIZE(op->n_inv_pivot, (int64_t)n_inner * n_mode);
    RTGSFIT_CHECK_SIZE(op->n_upper, (int64_t)n_inner * n_mode);
    RTGSFIT_CHECK_SIZE(op->n_edge_inv_mu0_r, n_edge);
    RTGSFIT_CHECK_SIZE(op->n_edge_g_edge, (int64_t)n_edge * n_edge);
    RTGSFIT_CHECK_ARRAY(op->r_plus, op->n_r_plus);
    RTGSFIT_CHECK_ARRAY(op->r_minus, op->n_r_minus);
    RTGSFIT_CHECK_ARRAY(op->sine, op->n_sine);
    RTGSFIT_CHECK_ARRAY(op->inv_pivot, op->n_inv_pivot);
    RTGSFIT_CHECK_ARRAY(op->upper, op->n_upper);
    RTGSFIT_CHECK_ARRAY(op->edge_inv_mu0_r, op->n_edge_inv_mu0_r);
    RTGSFIT_CHECK_ARRAY(op->edge_g_edge, op->n_edge_g_edge);
    return RTGSFIT_OK;
}

int32_t poisson_solve_fixed_boundary(const struct poisson_operator *op,
                                     const double rhs[],
                                     const int32_t n_rhs,
                                     double psi[],
                                     const int32_t n_psi,
                                     double work[],
                                     const int32_t n_work)
{
    const int32_t status = operator_check(op);
    if (status != RTGSFIT_OK)
    {
        return status;
    }
    const int32_t n_r = op->grid.n_r;
    const int32_t n_z = op->grid.n_z;
    const int32_t n_grid = grid_n_grid(&op->grid);
    const int32_t n_mode = n_z - 2;
    const int32_t n_inner = n_r - 2;
    RTGSFIT_CHECK_SIZE(n_rhs, n_grid);
    RTGSFIT_CHECK_SIZE(n_psi, n_grid);
    RTGSFIT_CHECK_MIN_SIZE(n_work, n_grid);
    RTGSFIT_CHECK_ARRAY(rhs, n_rhs);
    RTGSFIT_CHECK_ARRAY(psi, n_psi);
    RTGSFIT_CHECK_ARRAY(work, n_work);

    /* The edge rows are identity rows: the edge of rhs is the edge of psi. */
    if (psi != rhs)
    {
        memcpy(psi, rhs, sizeof(double) * (size_t)n_grid);
    }
    /* Move the known edge values to the right-hand side of the neighbouring interior equations. */
    double *interior = &psi[grid_index(&op->grid, 1, 1)];
    for (int32_t i_r = 1; i_r < n_r - 1; i_r++)
    {
        psi[grid_index(&op->grid, i_r, 1)] -= psi[grid_index(&op->grid, i_r, 0)];
        psi[grid_index(&op->grid, i_r, n_z - 2)] -= psi[grid_index(&op->grid, i_r, n_z - 1)];
    }
    for (int32_t i_z = 1; i_z < n_z - 1; i_z++)
    {
        double *row = &psi[grid_index(&op->grid, 0, i_z)];
        row[1] -= op->r_minus[1] * row[0];
        row[n_r - 2] -= op->r_plus[n_r - 2] * row[n_r - 1];
    }

    /* Sine transform in Z: work[i][k] = sum_j interior[j][i] sine[j][k] (sine is symmetric). */
    cblas_dgemm(CblasRowMajor,
                CblasTrans,
                CblasNoTrans,
                n_inner,
                n_mode,
                n_mode,
                1.0,
                interior,
                n_r,
                op->sine,
                n_mode,
                0.0,
                work,
                n_mode);

    /* The tridiagonal solve in R of every mode; the inner loops run over the modes. */
    for (int32_t k = 0; k < n_mode; k++)
    {
        work[k] *= op->inv_pivot[k];
    }
    for (int32_t i = 1; i < n_inner; i++)
    {
        const double r_minus = op->r_minus[i + 1];
        double *row = &work[(size_t)i * n_mode];
        const double *previous = row - n_mode;
        const double *inv_pivot = &op->inv_pivot[(size_t)i * n_mode];
        for (int32_t k = 0; k < n_mode; k++)
        {
            row[k] = (row[k] - r_minus * previous[k]) * inv_pivot[k];
        }
    }
    for (int32_t i = n_inner - 2; i >= 0; i--)
    {
        double *row = &work[(size_t)i * n_mode];
        const double *next = row + n_mode;
        const double *upper = &op->upper[(size_t)i * n_mode];
        for (int32_t k = 0; k < n_mode; k++)
        {
            row[k] -= upper[k] * next[k];
        }
    }

    /* Inverse sine transform, sine^-1 = 2 / (n_z - 1) sine, into the interior of psi. */
    cblas_dgemm(CblasRowMajor,
                CblasNoTrans,
                CblasTrans,
                n_mode,
                n_inner,
                n_mode,
                2.0 / (double)(n_z - 1),
                op->sine,
                n_mode,
                work,
                n_mode,
                0.0,
                interior,
                n_r);
    return RTGSFIT_OK;
}

/*
 * Visit the edge of the grid in edge order (see `finite_difference_edge_d_dn()`), and
 * copy `edge_values[i_edge]` into `grid_values` at that point, or zero it if `edge_values` is NULL.
 */
static int32_t set_edge(const struct rtgsfit_grid *grid,
                        const double edge_values[],
                        const int32_t n_edge_values,
                        double grid_values[],
                        const int32_t n_grid_values)
{
    RTGSFIT_CHECK_SIZE(n_grid_values, grid_n_grid(grid));
    RTGSFIT_CHECK_SIZE(n_edge_values, edge_values ? grid_n_edge(grid) : 0);
    RTGSFIT_CHECK_ARRAY(grid_values, n_grid_values);
    const int32_t n_r = grid->n_r;
    const int32_t n_z = grid->n_z;
    int32_t i_edge = 0;

    for (int32_t i_z = 0; i_z < n_z; i_z++)
    {
        grid_values[grid_index(grid, 0, i_z)] = edge_values ? edge_values[i_edge] : 0.0;
        i_edge++;
    }
    for (int32_t i_r = 1; i_r < n_r - 1; i_r++)
    {
        grid_values[grid_index(grid, i_r, n_z - 1)] = edge_values ? edge_values[i_edge] : 0.0;
        i_edge++;
    }
    for (int32_t i_z = n_z - 1; i_z >= 0; i_z--)
    {
        grid_values[grid_index(grid, n_r - 1, i_z)] = edge_values ? edge_values[i_edge] : 0.0;
        i_edge++;
    }
    for (int32_t i_r = n_r - 2; i_r >= 1; i_r--)
    {
        grid_values[grid_index(grid, i_r, 0)] = edge_values ? edge_values[i_edge] : 0.0;
        i_edge++;
    }
    return RTGSFIT_OK;
}

int32_t poisson_solve_free_boundary(const struct poisson_operator *op,
                                    const double rhs[],
                                    const int32_t n_rhs,
                                    double psi[],
                                    const int32_t n_psi,
                                    double work[],
                                    const int32_t n_work)
{
    const int32_t status = operator_check(op);
    if (status != RTGSFIT_OK)
    {
        return status;
    }
    const int32_t n_grid = grid_n_grid(&op->grid);
    const int32_t n_edge = grid_n_edge(&op->grid);
    RTGSFIT_CHECK_SIZE(n_rhs, n_grid);
    RTGSFIT_CHECK_SIZE(n_psi, n_grid);
    RTGSFIT_CHECK_MIN_SIZE(n_work, poisson_work_size(&op->grid));
    RTGSFIT_CHECK_ARRAY(rhs, n_rhs);
    RTGSFIT_CHECK_ARRAY(psi, n_psi);
    RTGSFIT_CHECK_ARRAY(work, n_work);

    double *rhs_work = work;
    double *solve_work = work + n_grid;
    double *edge_d_psi_dn = work + 2 * n_grid;
    double *edge_psi = edge_d_psi_dn + n_edge;

    /* 1. Fixed-boundary solve with psi = 0 on the edge. */
    memcpy(rhs_work, rhs, sizeof(double) * (size_t)n_grid);
    int32_t err = set_edge(&op->grid, NULL, 0, rhs_work, n_grid);
    if (err != RTGSFIT_OK)
    {
        return err;
    }
    err = poisson_solve_fixed_boundary(op, rhs_work, n_grid, psi, n_grid, solve_work, n_grid);
    if (err != RTGSFIT_OK)
    {
        return err;
    }

    /*
     * 2. The fixed-boundary solution corresponds to a surface current on the edge proportional to
     *    d(psi)/dn / (mu0 R). Removing that current gives psi on the edge via the edge Green's
     *    function (signs and the d_r, d_z factors are folded into EDGE_G_EDGE at preshot).
     */
    err = finite_difference_edge_d_dn(&op->grid, psi, n_grid, edge_d_psi_dn, n_edge);
    if (err != RTGSFIT_OK)
    {
        return err;
    }
    for (int32_t i = 0; i < n_edge; i++)
    {
        edge_d_psi_dn[i] *= op->edge_inv_mu0_r[i];
    }
    cblas_dgemv(CblasRowMajor,
                CblasNoTrans,
                n_edge,
                n_edge,
                1.0,
                op->edge_g_edge,
                n_edge,
                edge_d_psi_dn,
                1,
                0.0,
                edge_psi,
                1);

    /* 3. Fixed-boundary solve with the free-boundary psi on the edge. */
    err = set_edge(&op->grid, edge_psi, n_edge, rhs_work, n_grid);
    if (err != RTGSFIT_OK)
    {
        return err;
    }
    return poisson_solve_fixed_boundary(op, rhs_work, n_grid, psi, n_grid, solve_work, n_grid);
}
