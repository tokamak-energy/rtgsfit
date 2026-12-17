/*
 * The preshot: every quantity RT-GSFit needs that can be computed before the pulse.
 *
 * The sizes are defined as enum constants in `preshot_sizes.h` and the data in `preshot_data.c`.
 * Both are generated in this directory by c/tools/write_preshot.c (run by c/Makefile), from the
 * preshot in MDSplus under PRESHOT or from a preshot file written by Python, and are not
 * version-controlled. The C name `GROUP_NODE` corresponds to the MDSplus node
 * `PRESHOT.GROUP:NODE`. See the manual for the definition of each quantity.
 *
 * Matrices are stored row-major, `[rows][columns]`, and flattened.
 */
#ifndef RTGSFIT_PRESHOT_H
#define RTGSFIT_PRESHOT_H

#include <stdint.h>

#include "current_basis.h"
#include "plasma_boundary.h"
#include "preshot_sizes.h"

/* N_COIL must be nonzero; optional dimensions are padded to avoid zero-length C arrays. */
#define PRESHOT_AT_LEAST_ONE(n) ((n) > 0 ? (n) : 1)

/* CRC-32 of every size and node value (see write_preshot.c), to identify the compiled preshot */
extern const uint32_t PRESHOT_CHECKSUM;

/* GRID: the computational grid */
extern const double GRID_R[N_R];                  /* [m] */
extern const double GRID_Z[N_Z];                  /* [m] */
extern const double GRID_D_R;                     /* [m] */
extern const double GRID_D_Z;                     /* [m] */
extern const double GRID_R_FLAT[N_GRID];          /* [m] R at each grid point */
extern const double GRID_Z_FLAT[N_GRID];          /* [m] Z at each grid point */
extern const double GRID_INV_R[N_GRID];           /* [1/m] 1 / R */
extern const int32_t GRID_MASK_LIMITER[N_GRID];   /* 1 in the allowed plasma region, 0 elsewhere */
extern const double GRID_G_COIL[N_GRID * N_COIL]; /* psi per ampere of coil current */
/* [N_GRID][N_PASSIVE] psi per unit passive DOF; units for each column follow FIT:DOF_UNITS. */
extern const double GRID_G_PASSIVE[N_GRID * PRESHOT_AT_LEAST_ONE(N_PASSIVE)];

/* Capture metadata not needed by the solver. */
extern const char *const CONSTRAINT_NAMES[N_CONSTRAINT];
extern const char *const CONSTRAINT_MAG_SIGNALS[N_MAG_SIGNAL];
extern const char *const FIT_TARGET_NAMES[N_FIT_TARGET];
extern const char *const FIT_DOF_NAMES[N_FIT_DOF];
extern const char *const FIT_DOF_UNITS[N_FIT_DOF];
extern const char *const COIL_NAMES[N_COIL];
extern const char *const COIL_COIL_SIGNALS[PRESHOT_AT_LEAST_ONE(N_COIL_SIGNAL)];
extern const double COIL_SIGNAL2CUR[N_COIL * PRESHOT_AT_LEAST_ONE(N_COIL_SIGNAL)];
extern const double INITIAL_PSI_NORM[N_GRID];
extern const int32_t INITIAL_MASK[N_GRID];
extern const char *const INFO_SETTINGS;
extern const double INFO_MU0;
extern const double INFO_PSI_TO_WB;
extern const char *const INFO_SOURCE;

/* EDGE: the edge of the grid, in edge order */
extern const double EDGE_R[N_EDGE];
extern const double EDGE_Z[N_EDGE];
extern const double EDGE_INV_MU0_R[N_EDGE];
extern const double EDGE_G_EDGE[N_EDGE * N_EDGE];

/* LIMITER: the limiter points and their bilinear interpolation stencil on the grid */
extern const double LIMITER_R[N_LIMITER];
extern const double LIMITER_Z[N_LIMITER];
extern const int32_t LIMITER_GRID_INDEX[N_LIMITER * PLASMA_BOUNDARY_N_INTERP];
extern const double LIMITER_GRID_WEIGHT[N_LIMITER * PLASMA_BOUNDARY_N_INTERP];

/* POISSON: the finite-difference Grad-Shafranov operator (see poisson_solver.h) */
/* (2 pi / INFO:PSI_TO_WB) mu0 R d_z^2; rhs = -POISSON_RHS_SCALE * j_phi */
extern const double POISSON_RHS_SCALE[N_GRID];
extern const double POISSON_R_PLUS[N_R];  /* coefficient of psi[i_r + 1], scaled by d_z^2 */
extern const double POISSON_R_MINUS[N_R]; /* coefficient of psi[i_r - 1], scaled by d_z^2 */
/* Sine-transform tables, derived from R_PLUS and R_MINUS by write_preshot (poisson_tables.h) */
extern const double POISSON_SINE[(N_Z - 2) * (N_Z - 2)];
extern const double POISSON_INV_PIVOT[(N_R - 2) * (N_Z - 2)];
extern const double POISSON_UPPER[(N_R - 2) * (N_Z - 2)];

/* CONSTRAINT: from the PCS measurements to the constraints */
extern const double CONSTRAINT_G_COIL[N_CONSTRAINT * N_COIL];
extern const double CONSTRAINT_SIGNAL2CON[N_CONSTRAINT * N_MAG_SIGNAL];

/* FIT: the weighted least-squares problem, fit_matrix fit_dof = fit_target */
extern const double FIT_WEIGHT[N_FIT_TARGET];
extern const double FIT_G_GRID[N_FIT_TARGET * N_GRID]; /* includes FIT_WEIGHT and d_r d_z */
extern const double FIT_G_PASSIVE[N_FIT_TARGET * PRESHOT_AT_LEAST_ONE(N_PASSIVE)];

/* SETTINGS: scalar algorithm settings */
extern const double SETTINGS_XPT_FRACTION;
extern const double SETTINGS_TOLERANCE;
/* [A] smallest SETTINGS_IP_SIGN * ip of a plasma, and smallest |ip| with a current centroid */
extern const double SETTINGS_IP_MIN;
/* sign of the plasma current, +1 or -1: the axis is the extremum of SETTINGS_IP_SIGN * psi */
extern const double SETTINGS_IP_SIGN;

_Static_assert(N_GRID == N_R * N_Z, "N_GRID must equal N_R * N_Z");
_Static_assert(N_EDGE == 2 * N_R + 2 * N_Z - 4, "N_EDGE must equal 2 N_R + 2 N_Z - 4");
_Static_assert(N_R >= 4 && N_Z >= 4, "the grid needs at least 4 points in each direction");
_Static_assert(N_CONSTRAINT == N_FLUX_LOOP + N_BP_PROBE + N_ROGOWSKI,
               "N_CONSTRAINT must equal N_FLUX_LOOP + N_BP_PROBE + N_ROGOWSKI");
_Static_assert(N_FIT_TARGET == N_CONSTRAINT + N_REG,
               "N_FIT_TARGET must equal N_CONSTRAINT + N_REG");
_Static_assert((int)N_PLASMA == (int)CURRENT_BASIS_N_DOF, "N_PLASMA must match the current basis");
_Static_assert(N_FIT_DOF == N_PLASMA + N_PASSIVE, "N_FIT_DOF must equal N_PLASMA + N_PASSIVE");
_Static_assert(N_FIT_TARGET >= N_FIT_DOF, "the least-squares problem must not be under-determined");
_Static_assert(N_LIMITER >= 1 && N_COIL >= 1 && N_MAG_SIGNAL >= 1 && N_XPT_MAX >= 1,
               "N_LIMITER, N_COIL, N_MAG_SIGNAL and N_XPT_MAX must be at least 1");

#endif /* RTGSFIT_PRESHOT_H */
