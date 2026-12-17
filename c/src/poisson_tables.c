#include "poisson_tables.h"

#include <math.h>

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
                       const int32_t n_upper)
{
    const int32_t status = grid_check(grid);
    if (status != RTGSFIT_OK)
    {
        return status;
    }
    const int32_t n_r = grid->n_r;
    const int32_t n_mode = grid->n_z - 2;
    const int32_t n_inner = n_r - 2;
    RTGSFIT_CHECK_SIZE(n_r_plus, n_r);
    RTGSFIT_CHECK_SIZE(n_r_minus, n_r);
    RTGSFIT_CHECK_SIZE(n_sine, (int64_t)n_mode * n_mode);
    RTGSFIT_CHECK_SIZE(n_inv_pivot, (int64_t)n_inner * n_mode);
    RTGSFIT_CHECK_SIZE(n_upper, (int64_t)n_inner * n_mode);
    RTGSFIT_CHECK_ARRAY(r_plus, n_r_plus);
    RTGSFIT_CHECK_ARRAY(r_minus, n_r_minus);
    RTGSFIT_CHECK_ARRAY(sine, n_sine);
    RTGSFIT_CHECK_ARRAY(inv_pivot, n_inv_pivot);
    RTGSFIT_CHECK_ARRAY(upper, n_upper);
    for (int32_t i_r = 1; i_r < n_r - 1; i_r++)
    {
        if (!(r_plus[i_r] > 0.0) || !(r_minus[i_r] > 0.0) || !isfinite(r_plus[i_r]) ||
            !isfinite(r_minus[i_r]))
        {
            return RTGSFIT_ERR_ARGUMENT_SIZE;
        }
    }

    const double pi = acos(-1.0);
    const int64_t n_interval = n_mode + 1;
    for (int32_t k = 0; k < n_mode; k++)
    {
        for (int32_t j = 0; j < n_mode; j++)
        {
            /* Reduce the angle modulo 2 pi exactly, in integers, before converting it. */
            const int64_t angle = ((int64_t)(k + 1) * (j + 1)) % (2 * n_interval);
            sine[(size_t)k * n_mode + j] = sin(pi * (double)angle / (double)n_interval);
        }
    }

    /*
     * Mode k of psi[i_z + 1] - 2 psi[i_z] + psi[i_z - 1] is lambda psi_k, so each mode is the
     * tridiagonal system
     *   r_minus x[i_r - 1] + (lambda - r_plus - r_minus) x[i_r] + r_plus x[i_r + 1] = y[i_r].
     * It is strictly diagonally dominant (lambda < 0), so elimination needs no pivoting.
     */
    for (int32_t k = 0; k < n_mode; k++)
    {
        const double half_angle_sine = sin(0.5 * pi * (double)(k + 1) / (double)n_interval);
        const double lambda = -4.0 * half_angle_sine * half_angle_sine;
        double previous_upper = 0.0;
        for (int32_t i = 0; i < n_inner; i++)
        {
            const int32_t i_r = i + 1;
            const double pivot =
                lambda - r_plus[i_r] - r_minus[i_r] - r_minus[i_r] * previous_upper;
            const size_t index = (size_t)i * n_mode + k;
            inv_pivot[index] = 1.0 / pivot;
            previous_upper = (i + 1 < n_inner) ? r_plus[i_r] * inv_pivot[index] : 0.0;
            upper[index] = previous_upper;
        }
    }
    return RTGSFIT_OK;
}
