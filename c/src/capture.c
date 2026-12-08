/*
 * We build with -std=c11 (plain ISO C), but this file also uses POSIX functions: open(), close(),
 * getpid() and unlink(). POSIX asks programs to request them with this line (glibc declares them
 * anyway). It must come before every #include, as our own headers include system headers.
 */
#define _POSIX_C_SOURCE 200809L

#include "capture.h"

#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <netcdf.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "argument_check.h"
#include "preshot.h"
#include "rtgsfit.h"

#if !defined(__BYTE_ORDER__) || __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error "capture checksums use little-endian numeric bytes"
#endif

#define CAPTURE_SCHEMA     "rtgsfit-capture-4"
#define CAPTURE_ERROR_SIZE 512

static char capture_error[CAPTURE_ERROR_SIZE];
static atomic_uint_fast64_t temporary_counter = 0;
static const char preshot_prefix[] = "PRESHOT/";

/* In the order of enum rtgsfit_size_index, the order in which rtgsfit_get_sizes() fills sizes. */
static const char *const size_names[RTGSFIT_SIZE_COUNT] = {
    "N_R",
    "N_Z",
    "N_GRID",
    "N_EDGE",
    "N_LIMITER",
    "N_COIL",
    "N_MAG_SIGNAL",
    "N_FLUX_LOOP",
    "N_BP_PROBE",
    "N_ROGOWSKI",
    "N_CONSTRAINT",
    "N_REG",
    "N_FIT_TARGET",
    "N_PLASMA",
    "N_PASSIVE",
    "N_FIT_DOF",
    "N_XPT_MAX",
};

static const char *const dim_n_r[] = {"N_R"};
static const char *const dim_n_z[] = {"N_Z"};
static const char *const dim_n_grid[] = {"N_GRID"};
static const char *const dim_n_edge[] = {"N_EDGE"};
static const char *const dim_n_limiter[] = {"N_LIMITER"};
static const char *const dim_n_coil[] = {"N_COIL"};
static const char *const dim_n_mag_signal[] = {"N_MAG_SIGNAL"};
static const char *const dim_n_constraint[] = {"N_CONSTRAINT"};
static const char *const dim_n_fit_target[] = {"N_FIT_TARGET"};
static const char *const dim_n_fit_dof[] = {"N_FIT_DOF"};
static const char *const dim_n_coil_signal[] = {"N_COIL_SIGNAL"};
static const char *const dim_n_timing[] = {"N_TIMING"};
static const char *const dim_grid_coil[] = {"N_GRID", "N_COIL"};
static const char *const dim_grid_passive[] = {"N_GRID", "N_PASSIVE"};
static const char *const dim_edge_edge[] = {"N_EDGE", "N_EDGE"};
static const char *const dim_limiter_interp[] = {"N_LIMITER", "N_INTERP"};
static const char *const dim_coil_signal2coil[] = {"N_COIL", "N_COIL_SIGNAL"};
static const char *const dim_constraint_coil[] = {"N_CONSTRAINT", "N_COIL"};
static const char *const dim_constraint_mag_signal[] = {"N_CONSTRAINT", "N_MAG_SIGNAL"};
static const char *const dim_fit_target_grid[] = {"N_FIT_TARGET", "N_GRID"};
static const char *const dim_fit_target_passive[] = {"N_FIT_TARGET", "N_PASSIVE"};
static const char *const dim_grid_r[] = {"N_GRID", "N_R"};
static const char *const dim_grid_upper[] = {"N_GRID", "N_R_PLUS_2"};
static const char *const dim_time[] = {"N_TIME"};
static const char *const dim_time_mag_signal[] = {"N_TIME", "N_MAG_SIGNAL"};
static const char *const dim_time_coil_signal[] = {"N_TIME", "N_COIL_SIGNAL"};
static const char *const dim_time_coil[] = {"N_TIME", "N_COIL"};
static const char *const dim_time_grid[] = {"N_TIME", "N_Z", "N_R"};
static const char *const dim_time_fit_dof[] = {"N_TIME", "N_FIT_DOF"};
static const char *const dim_time_constraint[] = {"N_TIME", "N_CONSTRAINT"};
static const char *const dim_time_xpt[] = {"N_TIME", "N_XPT_MAX"};
static const char *const dim_time_timing[] = {"N_TIME", "N_TIMING"};

/* n_values is left 0 here: prepare_capture_variables() sets it from the dimensions. */
#define CAPTURE_NODE(group_, name_, type_, ndims_, dims_, values_)                                 \
    {group_, name_, type_, ndims_, dims_, values_, 0}
#define CAPTURE_SCALAR(group_, name_, type_, values_)                                              \
    CAPTURE_NODE(group_, name_, type_, 0, NULL, values_)

struct rtgsfit_capture_dimension
{
    const char *name;
    size_t size;
};

enum
{
    N_CAPTURE_DIMENSIONS = RTGSFIT_SIZE_COUNT + 5
};

/*
 * The preshot nodes compiled into librtgsfit. The writer takes them from the library rather than
 * from the caller, so the capture always holds the values the solver used.
 */
static const struct rtgsfit_capture_variable compiled_nodes[] = {
    CAPTURE_NODE("PRESHOT/GRID", "R", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_r, GRID_R),
    CAPTURE_NODE("PRESHOT/GRID", "Z", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_z, GRID_Z),
    CAPTURE_SCALAR("PRESHOT/GRID", "D_R", RTGSFIT_CAPTURE_FLOAT64, &GRID_D_R),
    CAPTURE_SCALAR("PRESHOT/GRID", "D_Z", RTGSFIT_CAPTURE_FLOAT64, &GRID_D_Z),
    CAPTURE_NODE("PRESHOT/GRID", "R_FLAT", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_grid, GRID_R_FLAT),
    CAPTURE_NODE("PRESHOT/GRID", "Z_FLAT", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_grid, GRID_Z_FLAT),
    CAPTURE_NODE("PRESHOT/GRID", "INV_R", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_grid, GRID_INV_R),
    CAPTURE_NODE("PRESHOT/GRID",
                 "MASK_LIMITER",
                 RTGSFIT_CAPTURE_INT32,
                 1,
                 dim_n_grid,
                 GRID_MASK_LIMITER),
    CAPTURE_NODE("PRESHOT/GRID", "G_COIL", RTGSFIT_CAPTURE_FLOAT64, 2, dim_grid_coil, GRID_G_COIL),
    CAPTURE_NODE("PRESHOT/GRID",
                 "G_PASSIVE",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_grid_passive,
                 GRID_G_PASSIVE),
    CAPTURE_NODE("PRESHOT/EDGE", "R", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_edge, EDGE_R),
    CAPTURE_NODE("PRESHOT/EDGE", "Z", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_edge, EDGE_Z),
    CAPTURE_NODE("PRESHOT/EDGE",
                 "INV_MU0_R",
                 RTGSFIT_CAPTURE_FLOAT64,
                 1,
                 dim_n_edge,
                 EDGE_INV_MU0_R),
    CAPTURE_NODE("PRESHOT/EDGE", "G_EDGE", RTGSFIT_CAPTURE_FLOAT64, 2, dim_edge_edge, EDGE_G_EDGE),
    CAPTURE_NODE("PRESHOT/LIMITER", "R", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_limiter, LIMITER_R),
    CAPTURE_NODE("PRESHOT/LIMITER", "Z", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_limiter, LIMITER_Z),
    CAPTURE_NODE("PRESHOT/LIMITER",
                 "GRID_INDEX",
                 RTGSFIT_CAPTURE_INT32,
                 2,
                 dim_limiter_interp,
                 LIMITER_GRID_INDEX),
    CAPTURE_NODE("PRESHOT/LIMITER",
                 "GRID_WEIGHT",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_limiter_interp,
                 LIMITER_GRID_WEIGHT),
    CAPTURE_NODE("PRESHOT/POISSON",
                 "RHS_SCALE",
                 RTGSFIT_CAPTURE_FLOAT64,
                 1,
                 dim_n_grid,
                 POISSON_RHS_SCALE),
    CAPTURE_NODE("PRESHOT/POISSON",
                 "LOWER_BAND",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_grid_r,
                 POISSON_LOWER_BAND),
    CAPTURE_NODE("PRESHOT/POISSON",
                 "UPPER_BAND",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_grid_upper,
                 POISSON_UPPER_BAND),
    CAPTURE_NODE("PRESHOT/POISSON",
                 "PERMUTATION",
                 RTGSFIT_CAPTURE_INT32,
                 1,
                 dim_n_grid,
                 POISSON_PERMUTATION),
    CAPTURE_NODE("PRESHOT/CONSTRAINT",
                 "G_COIL",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_constraint_coil,
                 CONSTRAINT_G_COIL),
    CAPTURE_NODE("PRESHOT/CONSTRAINT",
                 "REPLACEMENT",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_constraint_mag_signal,
                 CONSTRAINT_REPLACEMENT),
    CAPTURE_NODE("PRESHOT/FIT", "WEIGHT", RTGSFIT_CAPTURE_FLOAT64, 1, dim_n_fit_target, FIT_WEIGHT),
    CAPTURE_NODE("PRESHOT/FIT",
                 "G_GRID",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_fit_target_grid,
                 FIT_G_GRID),
    CAPTURE_NODE("PRESHOT/FIT",
                 "G_PASSIVE",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_fit_target_passive,
                 FIT_G_PASSIVE),
    CAPTURE_SCALAR("PRESHOT/SETTINGS",
                   "XPT_FRACTION",
                   RTGSFIT_CAPTURE_FLOAT64,
                   &SETTINGS_XPT_FRACTION),
    CAPTURE_SCALAR("PRESHOT/SETTINGS", "TOLERANCE", RTGSFIT_CAPTURE_FLOAT64, &SETTINGS_TOLERANCE),
    CAPTURE_SCALAR("PRESHOT/SETTINGS", "IP_MIN", RTGSFIT_CAPTURE_FLOAT64, &SETTINGS_IP_MIN),
    CAPTURE_NODE("PRESHOT/CONSTRAINT",
                 "NAMES",
                 RTGSFIT_CAPTURE_STRING,
                 1,
                 dim_n_constraint,
                 CONSTRAINT_NAMES),
    CAPTURE_NODE("PRESHOT/CONSTRAINT",
                 "MAG_SIGNALS",
                 RTGSFIT_CAPTURE_STRING,
                 1,
                 dim_n_mag_signal,
                 CONSTRAINT_MAG_SIGNALS),
    CAPTURE_NODE("PRESHOT/FIT",
                 "TARGET_NAMES",
                 RTGSFIT_CAPTURE_STRING,
                 1,
                 dim_n_fit_target,
                 FIT_TARGET_NAMES),
    CAPTURE_NODE("PRESHOT/FIT",
                 "DOF_NAMES",
                 RTGSFIT_CAPTURE_STRING,
                 1,
                 dim_n_fit_dof,
                 FIT_DOF_NAMES),
    CAPTURE_NODE("PRESHOT/FIT",
                 "DOF_UNITS",
                 RTGSFIT_CAPTURE_STRING,
                 1,
                 dim_n_fit_dof,
                 FIT_DOF_UNITS),
    CAPTURE_NODE("PRESHOT/COIL", "NAMES", RTGSFIT_CAPTURE_STRING, 1, dim_n_coil, COIL_NAMES),
    CAPTURE_NODE("PRESHOT/COIL",
                 "COIL_SIGNALS",
                 RTGSFIT_CAPTURE_STRING,
                 1,
                 dim_n_coil_signal,
                 COIL_COIL_SIGNALS),
    CAPTURE_NODE("PRESHOT/COIL",
                 "SIGNAL2COIL",
                 RTGSFIT_CAPTURE_FLOAT64,
                 2,
                 dim_coil_signal2coil,
                 COIL_SIGNAL2COIL),
    CAPTURE_NODE("PRESHOT/INITIAL",
                 "PSI_NORM",
                 RTGSFIT_CAPTURE_FLOAT64,
                 1,
                 dim_n_grid,
                 INITIAL_PSI_NORM),
    CAPTURE_NODE("PRESHOT/INITIAL", "MASK", RTGSFIT_CAPTURE_INT32, 1, dim_n_grid, INITIAL_MASK),
    CAPTURE_SCALAR("PRESHOT/INFO", "SETTINGS", RTGSFIT_CAPTURE_STRING, &INFO_SETTINGS),
    CAPTURE_SCALAR("PRESHOT/INFO", "MU0", RTGSFIT_CAPTURE_FLOAT64, &INFO_MU0),
    CAPTURE_SCALAR("PRESHOT/INFO", "PSI_TO_WB", RTGSFIT_CAPTURE_FLOAT64, &INFO_PSI_TO_WB),
    CAPTURE_SCALAR("PRESHOT/INFO", "SOURCE", RTGSFIT_CAPTURE_STRING, &INFO_SOURCE),
};

/*
 * The order in which checksum_preshot() visits the nodes after PRESHOT/SIZES. The Python reader
 * recomputes the checksum in the order of rtgsfit.data_dictionary.PRESHOT_NODES, so the two orders
 * must be the same.
 */
static const struct
{
    const char *group;
    const char *name;
} preshot_node_order[] = {
    {"PRESHOT/GRID", "R"},
    {"PRESHOT/GRID", "Z"},
    {"PRESHOT/GRID", "D_R"},
    {"PRESHOT/GRID", "D_Z"},
    {"PRESHOT/GRID", "R_FLAT"},
    {"PRESHOT/GRID", "Z_FLAT"},
    {"PRESHOT/GRID", "INV_R"},
    {"PRESHOT/GRID", "MASK_LIMITER"},
    {"PRESHOT/GRID", "G_COIL"},
    {"PRESHOT/GRID", "G_PASSIVE"},
    {"PRESHOT/EDGE", "R"},
    {"PRESHOT/EDGE", "Z"},
    {"PRESHOT/EDGE", "INV_MU0_R"},
    {"PRESHOT/EDGE", "G_EDGE"},
    {"PRESHOT/LIMITER", "R"},
    {"PRESHOT/LIMITER", "Z"},
    {"PRESHOT/LIMITER", "GRID_INDEX"},
    {"PRESHOT/LIMITER", "GRID_WEIGHT"},
    {"PRESHOT/POISSON", "RHS_SCALE"},
    {"PRESHOT/POISSON", "LOWER_BAND"},
    {"PRESHOT/POISSON", "UPPER_BAND"},
    {"PRESHOT/POISSON", "PERMUTATION"},
    {"PRESHOT/CONSTRAINT", "NAMES"},
    {"PRESHOT/CONSTRAINT", "G_COIL"},
    {"PRESHOT/CONSTRAINT", "REPLACEMENT"},
    {"PRESHOT/CONSTRAINT", "MAG_SIGNALS"},
    {"PRESHOT/FIT", "TARGET_NAMES"},
    {"PRESHOT/FIT", "DOF_NAMES"},
    {"PRESHOT/FIT", "DOF_UNITS"},
    {"PRESHOT/FIT", "WEIGHT"},
    {"PRESHOT/FIT", "G_GRID"},
    {"PRESHOT/FIT", "G_PASSIVE"},
    {"PRESHOT/SETTINGS", "XPT_FRACTION"},
    {"PRESHOT/SETTINGS", "TOLERANCE"},
    {"PRESHOT/SETTINGS", "IP_MIN"},
    {"PRESHOT/COIL", "NAMES"},
    {"PRESHOT/COIL", "COIL_SIGNALS"},
    {"PRESHOT/COIL", "SIGNAL2COIL"},
    {"PRESHOT/INITIAL", "PSI_NORM"},
    {"PRESHOT/INITIAL", "MASK"},
    {"PRESHOT/INFO", "SETTINGS"},
    {"PRESHOT/INFO", "MU0"},
    {"PRESHOT/INFO", "PSI_TO_WB"},
    {"PRESHOT/INFO", "SOURCE"},
};

enum root_group_id
{
    ROOT_GROUP_PRESHOT,
    ROOT_GROUP_INPUT,
    ROOT_GROUP_OUTPUT,
    N_ROOT_GROUPS,
};

struct root_group_info
{
    enum root_group_id id;
    const char *name;
};

static const struct root_group_info root_group_info[] = {
    {ROOT_GROUP_PRESHOT, "PRESHOT"},
    {ROOT_GROUP_INPUT, "INPUT"},
    {ROOT_GROUP_OUTPUT, "OUTPUT"},
};

enum
{
    N_PRESHOT_PREFIX = sizeof(preshot_prefix) - 1,
    N_COMPILED_NODES = sizeof(compiled_nodes) / sizeof(compiled_nodes[0]),
    N_CAPTURE_METADATA_NODES = 14,
    N_PRESHOT_NODES = sizeof(preshot_node_order) / sizeof(preshot_node_order[0]),
};
_Static_assert(sizeof(root_group_info) / sizeof(root_group_info[0]) == N_ROOT_GROUPS,
               "capture root-group IDs must cover the root-group table");
_Static_assert(N_PRESHOT_NODES + RTGSFIT_SIZE_COUNT == 61,
               "capture preshot order must cover the complete data dictionary");
_Static_assert(N_COMPILED_NODES == N_PRESHOT_NODES,
               "capture writer must compile every non-size preshot node");

#undef CAPTURE_SCALAR
#undef CAPTURE_NODE

/*
 * Update a CRC-32: a 32-bit fingerprint of some bytes that almost certainly changes if any byte
 * changes. It is the standard CRC-32 of zlib, gzip and PNG, so the Python reader can recompute it
 * with `zlib.crc32`. Start with `crc` = 0 and pass each result back in to fingerprint data in
 * pieces. 0xEDB88320 is the standard CRC-32 polynomial with its bits reversed, because this form
 * takes the lowest bit of each byte first; inverting the CRC on entry and exit is also part of the
 * standard. It works one bit at a time, which is slower than the table in c/tools/write_preshot.c,
 * but it runs once per capture, outside the real-time loop.
 */
static uint32_t crc32_update(uint32_t crc, const void *data, const size_t size)
{
    const unsigned char *bytes = data;
    crc = ~crc;
    for (size_t i = 0; i < size; i++)
    {
        crc ^= bytes[i];
        for (int bit = 0; bit < 8; bit++)
        {
            crc = (crc & 1u) ? 0xEDB88320u ^ (crc >> 1) : crc >> 1;
        }
    }
    return ~crc;
}

struct capture_type_info
{
    nc_type netcdf_type;
    const char *checksum_name;
};

static int get_capture_type_info(const enum rtgsfit_capture_type type,
                                 struct capture_type_info *info)
{
    switch (type)
    {
        case RTGSFIT_CAPTURE_FLOAT64:
            *info = (struct capture_type_info){NC_DOUBLE, "float64"};
            return 0;
        case RTGSFIT_CAPTURE_INT32:
            *info = (struct capture_type_info){NC_INT, "int32"};
            return 0;
        case RTGSFIT_CAPTURE_STRING:
            *info = (struct capture_type_info){NC_STRING, "str"};
            return 0;
        default:
            return -1;
    }
}

/* Sets `*index` to the variable's index, or -1 if there is none. */
static int32_t find_variable(const struct rtgsfit_capture_variable variables[],
                             const int32_t n_variables,
                             const char *group,
                             const char *name,
                             int32_t *index)
{
    RTGSFIT_CHECK_ARRAY(variables, n_variables);
    *index = -1;
    for (int32_t i = 0; i < n_variables; i++)
    {
        if (variables[i].group == NULL || variables[i].name == NULL)
        {
            continue;
        }
        if (strcmp(variables[i].group, group) == 0 && strcmp(variables[i].name, name) == 0)
        {
            *index = i;
            break;
        }
    }
    return RTGSFIT_OK;
}

/*
 * Add one node to the preshot CRC: its key and type name, each with its terminating NUL, then its
 * values as little-endian bytes, with each string preceded by its length as 8 bytes. The NULs and
 * lengths mark where each item ends, so, for example, the strings "AB", "C" and "A", "BC" give
 * different checksums. `_full_preshot_checksum` in python/rtgsfit/capture.py repeats this encoding,
 * so change both together.
 */
static int32_t checksum_variable(uint32_t checksum,
                                 const struct rtgsfit_capture_variable *variable,
                                 const char *key,
                                 uint32_t *result)
{
    struct capture_type_info type_info;
    if (get_capture_type_info(variable->type, &type_info) != 0)
    {
        snprintf(capture_error,
                 sizeof(capture_error),
                 "unsupported type for %s/%s",
                 variable->group,
                 variable->name);
        return -1;
    }
    checksum = crc32_update(checksum, key, strlen(key) + 1);
    checksum = crc32_update(checksum, type_info.checksum_name, strlen(type_info.checksum_name) + 1);
    switch (variable->type)
    {
        case RTGSFIT_CAPTURE_FLOAT64:
            checksum =
                crc32_update(checksum, variable->values, variable->n_values * sizeof(double));
            break;
        case RTGSFIT_CAPTURE_INT32:
            checksum =
                crc32_update(checksum, variable->values, variable->n_values * sizeof(int32_t));
            break;
        case RTGSFIT_CAPTURE_STRING:
        {
            const char *const *values = variable->values;
            for (size_t i = 0; i < variable->n_values; i++)
            {
                const uint64_t length = strlen(values[i]);
                checksum = crc32_update(checksum, &length, sizeof(length));
                checksum = crc32_update(checksum, values[i], (size_t)length);
            }
            break;
        }
    }
    *result = checksum;
    return 0;
}

static size_t compiled_dimension_size(const char *name)
{
    if (strcmp(name, "N_COIL") == 0)
    {
        return N_COIL;
    }
    if (strcmp(name, "N_MAG_SIGNAL") == 0)
    {
        return N_MAG_SIGNAL;
    }
    if (strcmp(name, "N_CONSTRAINT") == 0)
    {
        return N_CONSTRAINT;
    }
    if (strcmp(name, "N_FIT_TARGET") == 0)
    {
        return N_FIT_TARGET;
    }
    if (strcmp(name, "N_FIT_DOF") == 0)
    {
        return N_FIT_DOF;
    }
    if (strcmp(name, "N_GRID") == 0)
    {
        return N_GRID;
    }
    if (strcmp(name, "N_COIL_SIGNAL") == 0)
    {
        return N_COIL_SIGNAL;
    }
    return 0;
}

uint32_t rtgsfit_capture_metadata_checksum(void)
{
    uint32_t checksum = 0;
    char key[128];
    for (size_t i = N_COMPILED_NODES - N_CAPTURE_METADATA_NODES; i < N_COMPILED_NODES; i++)
    {
        struct rtgsfit_capture_variable variable = compiled_nodes[i];
        variable.n_values = 1;
        for (size_t j = 0; j < variable.n_dimensions; j++)
        {
            variable.n_values *= compiled_dimension_size(variable.dimensions[j]);
        }
        snprintf(key, sizeof(key), "%s.%s", variable.group, variable.name);
        for (char *character = key; *character != '\0'; character++)
        {
            if (*character == '/')
            {
                *character = '.';
            }
        }
        if (checksum_variable(checksum, &variable, key, &checksum) != 0)
        {
            return 0;
        }
    }
    return checksum;
}

/* Sets `*result` to the CRC over the complete preshot, or 0 if a preshot node is missing. */
static int32_t checksum_preshot(const struct rtgsfit_capture_variable variables[],
                                const int32_t n_variables,
                                uint32_t *result)
{
    RTGSFIT_CHECK_ARRAY(variables, n_variables);
    *result = 0;
    uint32_t checksum = 0;
    char key[128];
    for (size_t i = 0; i < RTGSFIT_SIZE_COUNT; i++)
    {
        int32_t index;
        const int32_t status =
            find_variable(variables, n_variables, "PRESHOT/SIZES", size_names[i], &index);
        if (status != RTGSFIT_OK || index < 0)
        {
            return status;
        }
        snprintf(key, sizeof(key), "PRESHOT.SIZES.%s", size_names[i]);
        if (checksum_variable(checksum, &variables[index], key, &checksum) != 0)
        {
            return -1;
        }
    }
    for (size_t i = 0; i < N_PRESHOT_NODES; i++)
    {
        int32_t index;
        const int32_t status = find_variable(variables,
                                             n_variables,
                                             preshot_node_order[i].group,
                                             preshot_node_order[i].name,
                                             &index);
        if (status != RTGSFIT_OK || index < 0)
        {
            return status;
        }
        snprintf(key,
                 sizeof(key),
                 "%s.%s",
                 preshot_node_order[i].group,
                 preshot_node_order[i].name);
        /* Python's keys use dots: group PRESHOT/GRID and name R give PRESHOT.GRID.R. */
        for (char *character = key; *character != '\0'; character++)
        {
            if (*character == '/')
            {
                *character = '.';
            }
        }
        if (checksum_variable(checksum, &variables[index], key, &checksum) != 0)
        {
            return -1;
        }
    }
    *result = checksum;
    return RTGSFIT_OK;
}

const char *rtgsfit_capture_last_error(void)
{
    return capture_error;
}

static int32_t set_error(const char *message)
{
    snprintf(capture_error, sizeof(capture_error), "%s", message);
    return -1;
}

static int32_t set_netcdf_error(const char *operation, const int status)
{
    snprintf(capture_error, sizeof(capture_error), "%s: %s", operation, nc_strerror(status));
    return -1;
}

/* A variable belongs in INPUT, OUTPUT or one subgroup of PRESHOT, such as PRESHOT/GRID. */
static int valid_group(const char *group)
{
    if (strcmp(group, "INPUT") == 0 || strcmp(group, "OUTPUT") == 0)
    {
        return 1;
    }
    if (strncmp(group, preshot_prefix, N_PRESHOT_PREFIX) != 0)
    {
        return 0;
    }
    const char *subgroup = group + N_PRESHOT_PREFIX;
    return subgroup[0] != '\0' && strchr(subgroup, '/') == NULL;
}

/* Each PRESHOT subgroup is created the first time a variable uses it. */
static int get_variable_group(const int root_groups[],
                              const int32_t n_root_groups,
                              const struct rtgsfit_capture_variable *variable,
                              int *group_id)
{
    RTGSFIT_CHECK_SIZE(n_root_groups, N_ROOT_GROUPS);
    if (strcmp(variable->group, "INPUT") == 0)
    {
        *group_id = root_groups[ROOT_GROUP_INPUT];
        return NC_NOERR;
    }
    if (strcmp(variable->group, "OUTPUT") == 0)
    {
        *group_id = root_groups[ROOT_GROUP_OUTPUT];
        return NC_NOERR;
    }
    const char *name = variable->group + N_PRESHOT_PREFIX;
    int status = nc_inq_ncid(root_groups[ROOT_GROUP_PRESHOT], name, group_id);
    if (status == NC_ENOGRP)
    {
        status = nc_def_grp(root_groups[ROOT_GROUP_PRESHOT], name, group_id);
    }
    return status;
}

static int find_dimension(const struct rtgsfit_capture_dimension dimensions[],
                          const int32_t n_dimensions,
                          const int root,
                          const char *name,
                          int *dimension_id,
                          size_t *size)
{
    RTGSFIT_CHECK_ARRAY(dimensions, n_dimensions);
    for (int32_t i = 0; i < n_dimensions; i++)
    {
        if (strcmp(dimensions[i].name, name) == 0)
        {
            *size = dimensions[i].size;
            return nc_inq_dimid(root, name, dimension_id);
        }
    }
    return NC_EBADDIM;
}

static int validate_variable(const struct rtgsfit_capture_variable *variable,
                             const struct rtgsfit_capture_dimension dimensions[],
                             const int32_t n_dimensions)
{
    RTGSFIT_CHECK_ARRAY(dimensions, n_dimensions);
    if (variable->group == NULL || variable->group[0] == '\0' || variable->name == NULL ||
        variable->name[0] == '\0' || !valid_group(variable->group) ||
        (variable->n_dimensions != 0 && variable->dimensions == NULL))
    {
        return set_error("invalid capture variable descriptor");
    }
    if (variable->n_dimensions > NC_MAX_VAR_DIMS)
    {
        return set_error("capture variable exceeds NetCDF's maximum rank");
    }
    struct capture_type_info type_info;
    if (get_capture_type_info(variable->type, &type_info) != 0)
    {
        snprintf(capture_error,
                 sizeof(capture_error),
                 "unsupported type for %s/%s",
                 variable->group,
                 variable->name);
        return -1;
    }
    /*
     * Multiply the lengths of all the dimensions to get the number of values, so start at 1.
     * A scalar has no dimensions, so it keeps the starting value of 1.
     */
    size_t expected_values = 1;
    for (size_t i = 0; i < variable->n_dimensions; i++)
    {
        size_t dimension_size = 0;
        int found = 0;
        if (variable->dimensions[i] == NULL)
        {
            return set_error("capture variable is missing a dimension name");
        }
        for (int32_t j = 0; j < n_dimensions; j++)
        {
            if (strcmp(variable->dimensions[i], dimensions[j].name) == 0)
            {
                dimension_size = dimensions[j].size;
                found = 1;
                break;
            }
        }
        if (!found)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "unknown dimension %s for %s/%s",
                     variable->dimensions[i],
                     variable->group,
                     variable->name);
            return -1;
        }
        if (dimension_size != 0 && expected_values > SIZE_MAX / dimension_size)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "element count overflows for %s/%s",
                     variable->group,
                     variable->name);
            return -1;
        }
        expected_values *= dimension_size;
    }
    if (expected_values != variable->n_values ||
        (variable->values == NULL && variable->n_values != 0))
    {
        snprintf(capture_error,
                 sizeof(capture_error),
                 "element count or data pointer is invalid for %s/%s",
                 variable->group,
                 variable->name);
        return -1;
    }
    if (variable->type == RTGSFIT_CAPTURE_STRING)
    {
        const char *const *values = variable->values;
        for (size_t i = 0; i < variable->n_values; i++)
        {
            if (values[i] == NULL)
            {
                snprintf(capture_error,
                         sizeof(capture_error),
                         "null string in %s/%s",
                         variable->group,
                         variable->name);
                return -1;
            }
        }
    }
    return 0;
}

/*
 * The capture is written to a temporary file and renamed to `path` at the end, so a reader never
 * sees a half-written capture and a failed write leaves any existing file unchanged. The temporary
 * file is in the same directory because rename() is atomic only within one file system. The
 * process ID and the atomic counter make its name unique across processes and threads, and O_EXCL
 * ensures an existing file is never reused.
 */
static int make_temporary_path(const char *path, char **temporary)
{
    const long process_id = (long)getpid();
    const int maximum_length = snprintf(NULL, 0, "%s.tmp.%ld.%llu", path, process_id, ULLONG_MAX);
    if (maximum_length < 0)
    {
        return set_error("cannot size temporary capture path");
    }
    const size_t capacity = (size_t)maximum_length + 1;
    char *candidate = malloc(capacity);
    if (candidate == NULL)
    {
        return set_error("out of memory creating temporary capture path");
    }

    for (int attempt = 0; attempt < 100; attempt++)
    {
        const uint64_t counter = atomic_fetch_add(&temporary_counter, 1);
        const int length = snprintf(candidate,
                                    capacity,
                                    "%s.tmp.%ld.%llu",
                                    path,
                                    process_id,
                                    (unsigned long long)counter);
        if (length < 0 || (size_t)length >= capacity)
        {
            free(candidate);
            return set_error("cannot format temporary capture path");
        }
        const int descriptor = open(candidate, O_CREAT | O_EXCL | O_WRONLY, 0600);
        if (descriptor >= 0)
        {
            close(descriptor);
            *temporary = candidate;
            return 0;
        }
        if (errno != EEXIST)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "cannot create %s: %s",
                     candidate,
                     strerror(errno));
            free(candidate);
            return -1;
        }
    }
    free(candidate);
    return set_error("could not create a unique temporary capture file");
}

static int validate_capture_arguments(const char *path,
                                      const char *settings_json,
                                      const char *preshot_source,
                                      const char *code_version,
                                      const int32_t timing_enabled,
                                      const int32_t n_time,
                                      const struct rtgsfit_capture_variable variables[],
                                      const int32_t n_variables)
{
    RTGSFIT_CHECK_MIN_SIZE(n_time, 0);
    RTGSFIT_CHECK_ARRAY(variables, n_variables);
    if (path == NULL || path[0] == '\0')
    {
        return set_error("invalid capture arguments");
    }
    if (settings_json == NULL || preshot_source == NULL || code_version == NULL)
    {
        return set_error("invalid capture arguments");
    }
    if (variables == NULL || n_variables == 0)
    {
        return set_error("invalid capture arguments");
    }
    if (n_variables > INT32_MAX - RTGSFIT_SIZE_COUNT - N_COMPILED_NODES)
    {
        return set_error("invalid capture arguments");
    }
    if (timing_enabled != 0 && timing_enabled != 1)
    {
        return set_error("invalid capture arguments");
    }
    return 0;
}

/*
 * The supplied dimensions are internal, but validate them before serialising compiled arrays.
 */
static int validate_capture_dimensions(const struct rtgsfit_capture_dimension dimensions[],
                                       const int32_t n_dimensions,
                                       const int32_t compiled_sizes[RTGSFIT_SIZE_COUNT],
                                       const int32_t n_time)
{
    RTGSFIT_CHECK_ARRAY(dimensions, n_dimensions);
    for (size_t size_index = 0; size_index < RTGSFIT_SIZE_COUNT; size_index++)
    {
        int found_size = 0;
        for (int32_t j = 0; j < n_dimensions; j++)
        {
            if (strcmp(dimensions[j].name, size_names[size_index]) == 0)
            {
                if (dimensions[j].size != (size_t)compiled_sizes[size_index])
                {
                    snprintf(capture_error,
                             sizeof(capture_error),
                             "dimension %s does not match the compiled solver",
                             size_names[size_index]);
                    return -1;
                }
                found_size = 1;
                break;
            }
        }
        if (!found_size)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "capture is missing dimension %s",
                     size_names[size_index]);
            return -1;
        }
    }

    const struct
    {
        const char *name;
        size_t expected;
    } derived_dimensions[] = {
        {"N_INTERP", PLASMA_BOUNDARY_N_INTERP},
        {"N_R_PLUS_2", (size_t)compiled_sizes[RTGSFIT_SIZE_N_R] + 2},
        {"N_COIL_SIGNAL", N_COIL_SIGNAL},
        {"N_TIME", (size_t)n_time},
        {"N_TIMING", RTGSFIT_TIMER_COUNT},
    };
    for (size_t derived_index = 0;
         derived_index < sizeof(derived_dimensions) / sizeof(derived_dimensions[0]);
         derived_index++)
    {
        int found_derived = 0;
        for (int32_t j = 0; j < n_dimensions; j++)
        {
            if (strcmp(dimensions[j].name, derived_dimensions[derived_index].name) == 0)
            {
                if (dimensions[j].size != derived_dimensions[derived_index].expected)
                {
                    snprintf(capture_error,
                             sizeof(capture_error),
                             "dimension %s is inconsistent",
                             derived_dimensions[derived_index].name);
                    return -1;
                }
                found_derived = 1;
                break;
            }
        }
        if (!found_derived)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "capture is missing dimension %s",
                     derived_dimensions[derived_index].name);
            return -1;
        }
    }
    return 0;
}

static int build_capture_dimensions(
    const int32_t n_time,
    struct rtgsfit_capture_dimension dimensions[N_CAPTURE_DIMENSIONS],
    int32_t compiled_sizes[RTGSFIT_SIZE_COUNT])
{
    if (rtgsfit_get_sizes(compiled_sizes, RTGSFIT_SIZE_COUNT) != 0)
    {
        return set_error("cannot get the compiled solver dimensions");
    }
    for (size_t i = 0; i < RTGSFIT_SIZE_COUNT; i++)
    {
        dimensions[i] =
            (struct rtgsfit_capture_dimension){size_names[i], (size_t)compiled_sizes[i]};
    }
    size_t i = RTGSFIT_SIZE_COUNT;
    dimensions[i++] = (struct rtgsfit_capture_dimension){"N_INTERP", PLASMA_BOUNDARY_N_INTERP};
    dimensions[i++] =
        (struct rtgsfit_capture_dimension){"N_R_PLUS_2",
                                           (size_t)compiled_sizes[RTGSFIT_SIZE_N_R] + 2};
    dimensions[i++] = (struct rtgsfit_capture_dimension){"N_COIL_SIGNAL", N_COIL_SIGNAL};
    dimensions[i++] = (struct rtgsfit_capture_dimension){"N_TIME", (size_t)n_time};
    dimensions[i++] = (struct rtgsfit_capture_dimension){"N_TIMING", RTGSFIT_TIMER_COUNT};
    if (i != N_CAPTURE_DIMENSIONS)
    {
        return set_error("internal capture dimension count is inconsistent");
    }
    return 0;
}

struct required_capture_variable
{
    const char *group;
    const char *name;
    enum rtgsfit_capture_type type;
    size_t n_dimensions;
    const char *const *dimensions;
};

#define REQUIRED_VARIABLE(group_, name_, type_, dims_)                                             \
    {group_, name_, type_, sizeof(dims_) / sizeof((dims_)[0]), dims_}

static const struct required_capture_variable required_capture_variables[] = {
    REQUIRED_VARIABLE("INPUT", "time", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("INPUT", "mag_signal", RTGSFIT_CAPTURE_FLOAT64, dim_time_mag_signal),
    REQUIRED_VARIABLE("INPUT",
                      "constraint_measured",
                      RTGSFIT_CAPTURE_FLOAT64,
                      dim_time_constraint),
    REQUIRED_VARIABLE("INPUT", "coil_signal", RTGSFIT_CAPTURE_FLOAT64, dim_time_coil_signal),
    REQUIRED_VARIABLE("INPUT", "coil_current", RTGSFIT_CAPTURE_FLOAT64, dim_time_coil),
    REQUIRED_VARIABLE("OUTPUT", "status", RTGSFIT_CAPTURE_INT32, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "psi", RTGSFIT_CAPTURE_FLOAT64, dim_time_grid),
    REQUIRED_VARIABLE("OUTPUT", "psi_norm", RTGSFIT_CAPTURE_FLOAT64, dim_time_grid),
    REQUIRED_VARIABLE("OUTPUT", "mask", RTGSFIT_CAPTURE_INT32, dim_time_grid),
    REQUIRED_VARIABLE("OUTPUT", "j_phi", RTGSFIT_CAPTURE_FLOAT64, dim_time_grid),
    REQUIRED_VARIABLE("OUTPUT", "fit_dof", RTGSFIT_CAPTURE_FLOAT64, dim_time_fit_dof),
    REQUIRED_VARIABLE("OUTPUT",
                      "constraint_reconstructed",
                      RTGSFIT_CAPTURE_FLOAT64,
                      dim_time_constraint),
    REQUIRED_VARIABLE("OUTPUT", "xpt_r", RTGSFIT_CAPTURE_FLOAT64, dim_time_xpt),
    REQUIRED_VARIABLE("OUTPUT", "xpt_z", RTGSFIT_CAPTURE_FLOAT64, dim_time_xpt),
    REQUIRED_VARIABLE("OUTPUT", "xpt_psi", RTGSFIT_CAPTURE_FLOAT64, dim_time_xpt),
    REQUIRED_VARIABLE("OUTPUT", "xpt_n", RTGSFIT_CAPTURE_INT32, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "xpt_diverted", RTGSFIT_CAPTURE_INT32, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "ip", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "axis_psi", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "axis_r", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "axis_z", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "boundary_psi", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "current_centroid_r", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "current_centroid_z", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "chi_sq_magnetic", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "chi_sq_total", RTGSFIT_CAPTURE_FLOAT64, dim_time),
    REQUIRED_VARIABLE("OUTPUT", "lapack_info", RTGSFIT_CAPTURE_INT32, dim_time),
};

static int validate_required_capture_variables(const struct rtgsfit_capture_variable variables[],
                                               const int32_t n_variables,
                                               const int32_t timing_enabled)
{
    RTGSFIT_CHECK_ARRAY(variables, n_variables);
    const size_t base_count =
        sizeof(required_capture_variables) / sizeof(required_capture_variables[0]);
    const size_t expected_count = base_count + (timing_enabled ? 2 : 0);
    if ((size_t)n_variables != expected_count)
    {
        snprintf(capture_error,
                 sizeof(capture_error),
                 "capture needs %zu INPUT/OUTPUT variables, got %d",
                 expected_count,
                 n_variables);
        return -1;
    }

    for (int32_t i = 0; i < n_variables; i++)
    {
        if (variables[i].group == NULL || variables[i].name == NULL ||
            (strcmp(variables[i].group, "INPUT") != 0 && strcmp(variables[i].group, "OUTPUT") != 0))
        {
            return set_error("capture variables must belong to INPUT or OUTPUT");
        }
        int found = 0;
        for (size_t j = 0; j < base_count; j++)
        {
            const struct required_capture_variable *const required = &required_capture_variables[j];
            if (strcmp(variables[i].group, required->group) == 0 &&
                strcmp(variables[i].name, required->name) == 0)
            {
                if (variables[i].type != required->type ||
                    variables[i].n_dimensions != required->n_dimensions)
                {
                    snprintf(capture_error,
                             sizeof(capture_error),
                             "wrong type or rank for %s/%s",
                             required->group,
                             required->name);
                    return -1;
                }
                for (size_t k = 0; k < required->n_dimensions; k++)
                {
                    if (variables[i].dimensions == NULL || variables[i].dimensions[k] == NULL ||
                        strcmp(variables[i].dimensions[k], required->dimensions[k]) != 0)
                    {
                        snprintf(capture_error,
                                 sizeof(capture_error),
                                 "wrong dimensions for %s/%s",
                                 required->group,
                                 required->name);
                        return -1;
                    }
                }
                found = 1;
                break;
            }
        }
        if (!found && timing_enabled && strcmp(variables[i].group, "OUTPUT") == 0 &&
            (strcmp(variables[i].name, "timing") == 0 ||
             strcmp(variables[i].name, "timing_sections") == 0))
        {
            const enum rtgsfit_capture_type expected_type = strcmp(variables[i].name, "timing") == 0
                                                                ? RTGSFIT_CAPTURE_FLOAT64
                                                                : RTGSFIT_CAPTURE_STRING;
            const size_t expected_rank = strcmp(variables[i].name, "timing") == 0 ? 2 : 1;
            const char *const *expected_dims =
                strcmp(variables[i].name, "timing") == 0 ? dim_time_timing : dim_n_timing;
            if (variables[i].type != expected_type || variables[i].n_dimensions != expected_rank ||
                variables[i].dimensions == NULL || variables[i].dimensions[0] == NULL ||
                strcmp(variables[i].dimensions[0], expected_dims[0]) != 0 ||
                (expected_rank == 2 && (variables[i].dimensions[1] == NULL ||
                                        strcmp(variables[i].dimensions[1], expected_dims[1]) != 0)))
            {
                snprintf(capture_error,
                         sizeof(capture_error),
                         "wrong type or dimensions for OUTPUT/%s",
                         variables[i].name);
                return -1;
            }
            found = 1;
        }
        if (!found)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "unexpected capture variable %s/%s",
                     variables[i].group,
                     variables[i].name);
            return -1;
        }
    }

    for (size_t i = 0; i < base_count; i++)
    {
        int found = 0;
        for (int32_t j = 0; j < n_variables; j++)
        {
            if (strcmp(variables[j].group, required_capture_variables[i].group) == 0 &&
                strcmp(variables[j].name, required_capture_variables[i].name) == 0)
            {
                found = 1;
                break;
            }
        }
        if (!found)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "capture is missing required variable %s/%s",
                     required_capture_variables[i].group,
                     required_capture_variables[i].name);
            return -1;
        }
    }
    if (timing_enabled)
    {
        for (int i = 0; i < 2; i++)
        {
            const char *name = i == 0 ? "timing" : "timing_sections";
            int found = 0;
            for (int32_t j = 0; j < n_variables; j++)
            {
                if (strcmp(variables[j].group, "OUTPUT") == 0 &&
                    strcmp(variables[j].name, name) == 0)
                {
                    found = 1;
                    break;
                }
            }
            if (!found)
            {
                snprintf(capture_error,
                         sizeof(capture_error),
                         "capture is missing required variable OUTPUT/%s",
                         name);
                return -1;
            }
        }
    }
    return 0;
}

#undef REQUIRED_VARIABLE

struct capture_preparation
{
    int32_t compiled_sizes[RTGSFIT_SIZE_COUNT];
    struct rtgsfit_capture_variable size_variables[RTGSFIT_SIZE_COUNT];
    struct rtgsfit_capture_variable *variables;
    int32_t n_variables;
    uint32_t full_preshot_checksum;
};

static int prepare_capture_variables(const struct rtgsfit_capture_dimension dimensions[],
                                     const int32_t n_dimensions,
                                     const int32_t n_time,
                                     const int32_t timing_enabled,
                                     const struct rtgsfit_capture_variable input_variables[],
                                     const int32_t n_input_variables,
                                     struct capture_preparation *preparation)
{
    RTGSFIT_CHECK_ARRAY(dimensions, n_dimensions);
    RTGSFIT_CHECK_ARRAY(input_variables, n_input_variables);
    if (rtgsfit_get_sizes(preparation->compiled_sizes, RTGSFIT_SIZE_COUNT) != 0)
    {
        return set_error("cannot get the compiled solver dimensions");
    }
    if (validate_capture_dimensions(dimensions,
                                    n_dimensions,
                                    preparation->compiled_sizes,
                                    n_time) != 0 ||
        validate_required_capture_variables(input_variables, n_input_variables, timing_enabled) !=
            0)
    {
        return -1;
    }

    preparation->n_variables = n_input_variables + RTGSFIT_SIZE_COUNT + N_COMPILED_NODES;
    preparation->variables =
        calloc((size_t)preparation->n_variables, sizeof(*preparation->variables));
    if (preparation->variables == NULL)
    {
        return set_error("out of memory preparing compiled preshot variables");
    }
    /* Layout: size scalars, compiled preshot nodes, then caller-supplied variables. */
    struct rtgsfit_capture_variable *const compiled_preshot_variables =
        preparation->variables + RTGSFIT_SIZE_COUNT;
    struct rtgsfit_capture_variable *const input_variable_start =
        compiled_preshot_variables + N_COMPILED_NODES;
    for (size_t i = 0; i < RTGSFIT_SIZE_COUNT; i++)
    {
        preparation->size_variables[i] = (struct rtgsfit_capture_variable){
            .group = "PRESHOT/SIZES",
            .name = size_names[i],
            .type = RTGSFIT_CAPTURE_INT32,
            .n_dimensions = 0,
            .dimensions = NULL,
            .values = &preparation->compiled_sizes[i],
            .n_values = 1,
        };
        preparation->variables[i] = preparation->size_variables[i];
    }
    memcpy(compiled_preshot_variables, compiled_nodes, sizeof(compiled_nodes));
    memcpy(input_variable_start,
           input_variables,
           (size_t)n_input_variables * sizeof(*input_variables));

    for (size_t i = 0; i < RTGSFIT_SIZE_COUNT + N_COMPILED_NODES; i++)
    {
        struct rtgsfit_capture_variable *variable = &preparation->variables[i];
        /*
         * Multiply the lengths of all the dimensions to get the number of values, so start at 1.
         * A scalar has no dimensions, so it keeps the starting value of 1.
         */
        size_t count = 1;
        for (size_t j = 0; j < variable->n_dimensions; j++)
        {
            size_t dimension_size = 0;
            for (int32_t k = 0; k < n_dimensions; k++)
            {
                if (strcmp(variable->dimensions[j], dimensions[k].name) == 0)
                {
                    dimension_size = dimensions[k].size;
                    break;
                }
            }
            count *= dimension_size;
        }
        variable->n_values = count;
    }

    for (int32_t i = 0; i < preparation->n_variables; i++)
    {
        if (validate_variable(&preparation->variables[i], dimensions, n_dimensions) != 0)
        {
            return -1;
        }
    }
    if (checksum_preshot(preparation->variables,
                         preparation->n_variables,
                         &preparation->full_preshot_checksum) != RTGSFIT_OK)
    {
        return set_error("cannot checksum the capture preshot");
    }
    return 0;
}

int32_t rtgsfit_capture_write(const char *path,
                              const char *settings_json,
                              const char *preshot_source,
                              const char *code_version,
                              const int32_t timing_enabled,
                              const int32_t n_time,
                              const struct rtgsfit_capture_variable input_variables[],
                              const int32_t n_input_variables)
{
    capture_error[0] = '\0';
    RTGSFIT_CHECK_ARRAY(input_variables, n_input_variables);
    struct rtgsfit_capture_dimension dimensions[N_CAPTURE_DIMENSIONS];
    int32_t dimension_sizes[RTGSFIT_SIZE_COUNT];
    const int argument_status = validate_capture_arguments(path,
                                                           settings_json,
                                                           preshot_source,
                                                           code_version,
                                                           timing_enabled,
                                                           n_time,
                                                           input_variables,
                                                           n_input_variables);
    if (argument_status != 0)
    {
        return argument_status;
    }
    if (build_capture_dimensions(n_time, dimensions, dimension_sizes) != 0)
    {
        return -1;
    }
    int status;
    int root = -1;
    int groups[N_ROOT_GROUPS];
    char *temporary = NULL;
    struct capture_preparation preparation = {0};
    if (prepare_capture_variables(dimensions,
                                  N_CAPTURE_DIMENSIONS,
                                  n_time,
                                  timing_enabled,
                                  input_variables,
                                  n_input_variables,
                                  &preparation) != 0)
    {
        free(preparation.variables);
        return -1;
    }
    struct rtgsfit_capture_variable *combined_variables = preparation.variables;
    const struct rtgsfit_capture_variable *variables = combined_variables;
    const int32_t n_variables = preparation.n_variables;
    const uint32_t full_preshot_checksum = preparation.full_preshot_checksum;

    if (make_temporary_path(path, &temporary) != 0)
    {
        free(preparation.variables);
        return -1;
    }
    status = nc_create(temporary, NC_NETCDF4 | NC_CLOBBER, &root);
    if (status != NC_NOERR)
    {
        set_netcdf_error("cannot create NetCDF-4 capture", status);
        goto failed;
    }

    status = nc_put_att_text(root, NC_GLOBAL, "schema", strlen(CAPTURE_SCHEMA), CAPTURE_SCHEMA);
    if (status == NC_NOERR)
    {
        status = nc_put_att_text(root, NC_GLOBAL, "flux_convention", strlen("native"), "native");
    }
    if (status == NC_NOERR)
    {
        status =
            nc_put_att_text(root, NC_GLOBAL, "settings_json", strlen(settings_json), settings_json);
    }
    if (status == NC_NOERR)
    {
        status = nc_put_att_text(root,
                                 NC_GLOBAL,
                                 "preshot_source",
                                 strlen(preshot_source),
                                 preshot_source);
    }
    if (status == NC_NOERR)
    {
        status =
            nc_put_att_text(root, NC_GLOBAL, "code_version", strlen(code_version), code_version);
    }
    /*
     * solver_checksum covers only the values compiled into librtgsfit, so it identifies the build;
     * preshot_checksum covers every preshot node in this file, including the supplied ones.
     */
    if (status == NC_NOERR)
    {
        const uint32_t checksum = rtgsfit_get_preshot_checksum();
        status = nc_put_att_uint(root, NC_GLOBAL, "solver_checksum", NC_UINT, 1, &checksum);
    }
    if (status == NC_NOERR)
    {
        status = nc_put_att_uint(root,
                                 NC_GLOBAL,
                                 "preshot_checksum",
                                 NC_UINT,
                                 1,
                                 &full_preshot_checksum);
    }
    if (status == NC_NOERR)
    {
        status = nc_put_att_int(root, NC_GLOBAL, "timing_enabled", NC_INT, 1, &timing_enabled);
    }
    if (status != NC_NOERR)
    {
        set_netcdf_error("cannot write capture metadata", status);
        goto failed;
    }

    for (int32_t i = 0; i < N_CAPTURE_DIMENSIONS; i++)
    {
        if (dimensions[i].name == NULL || dimensions[i].name[0] == '\0')
        {
            set_error("capture dimension has no name");
            goto failed;
        }
        for (int32_t j = 0; j < i; j++)
        {
            if (strcmp(dimensions[i].name, dimensions[j].name) == 0)
            {
                snprintf(capture_error,
                         sizeof(capture_error),
                         "duplicate capture dimension %s",
                         dimensions[i].name);
                goto failed;
            }
        }
        /*
         * A size of 0, such as N_PASSIVE without passive structures, becomes an unlimited
         * dimension, which NetCDF stores with length 0. NC_UNLIMITED is itself 0; naming it shows
         * the intent.
         */
        const size_t length = dimensions[i].size == 0 ? NC_UNLIMITED : dimensions[i].size;
        status = nc_def_dim(root, dimensions[i].name, length, NULL);
        if (status != NC_NOERR)
        {
            set_netcdf_error("cannot define capture dimension", status);
            goto failed;
        }
    }

    for (int32_t i = 0; i < N_ROOT_GROUPS; i++)
    {
        const enum root_group_id group_id = root_group_info[i].id;
        status = nc_def_grp(root, root_group_info[i].name, &groups[group_id]);
        if (status != NC_NOERR)
        {
            set_netcdf_error("cannot define capture group", status);
            goto failed;
        }
    }

    int *variable_ids = calloc((size_t)n_variables, sizeof(*variable_ids));
    int **dimension_ids = calloc((size_t)n_variables, sizeof(*dimension_ids));
    int *variable_groups = calloc((size_t)n_variables, sizeof(*variable_groups));
    if (variable_ids == NULL || dimension_ids == NULL || variable_groups == NULL)
    {
        free(variable_ids);
        free(dimension_ids);
        free(variable_groups);
        set_error("out of memory defining capture variables");
        goto failed;
    }

    for (int32_t i = 0; i < n_variables; i++)
    {
        const struct rtgsfit_capture_variable *variable = &variables[i];
        if (variable->group == NULL || variable->name == NULL ||
            (variable->values == NULL && variable->n_values != 0) ||
            !valid_group(variable->group) ||
            (variable->n_dimensions != 0 && variable->dimensions == NULL))
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "invalid capture variable at index %d",
                     (int)i);
            goto variable_failed;
        }
        if (variable->n_dimensions > NC_MAX_VAR_DIMS)
        {
            set_error("capture variable exceeds NetCDF's maximum rank");
            goto variable_failed;
        }
        status = get_variable_group(groups, N_ROOT_GROUPS, variable, &variable_groups[i]);
        if (status != NC_NOERR)
        {
            set_netcdf_error("cannot define capture subgroup", status);
            goto variable_failed;
        }
        struct capture_type_info type_info;
        if (get_capture_type_info(variable->type, &type_info) != 0)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "unsupported type for %s/%s",
                     variable->group,
                     variable->name);
            goto variable_failed;
        }

        dimension_ids[i] = calloc(variable->n_dimensions == 0 ? 1 : variable->n_dimensions,
                                  sizeof(*dimension_ids[i]));
        if (dimension_ids[i] == NULL)
        {
            set_error("out of memory defining capture variable dimensions");
            goto variable_failed;
        }
        /*
         * Multiply the lengths of all the dimensions to get the number of values, so start at 1.
         * A scalar has no dimensions, so it keeps the starting value of 1.
         */
        size_t expected_values = 1;
        for (size_t j = 0; j < variable->n_dimensions; j++)
        {
            size_t dimension_size = 0;
            if (variable->dimensions[j] == NULL)
            {
                snprintf(capture_error,
                         sizeof(capture_error),
                         "missing dimension name for %s/%s",
                         variable->group,
                         variable->name);
                goto variable_failed;
            }
            status = find_dimension(dimensions,
                                    N_CAPTURE_DIMENSIONS,
                                    root,
                                    variable->dimensions[j],
                                    &dimension_ids[i][j],
                                    &dimension_size);
            if (status != NC_NOERR)
            {
                snprintf(capture_error,
                         sizeof(capture_error),
                         "unknown dimension %s for %s/%s",
                         variable->dimensions[j],
                         variable->group,
                         variable->name);
                goto variable_failed;
            }
            if (dimension_size != 0 && expected_values > SIZE_MAX / dimension_size)
            {
                snprintf(capture_error,
                         sizeof(capture_error),
                         "element count overflows for %s/%s",
                         variable->group,
                         variable->name);
                goto variable_failed;
            }
            expected_values *= dimension_size;
        }
        if (expected_values != variable->n_values)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "element count does not match dimensions for %s/%s",
                     variable->group,
                     variable->name);
            goto variable_failed;
        }
        status = nc_def_var(variable_groups[i],
                            variable->name,
                            type_info.netcdf_type,
                            (int)variable->n_dimensions,
                            dimension_ids[i],
                            &variable_ids[i]);
        if (status != NC_NOERR)
        {
            set_netcdf_error("cannot define capture variable", status);
            goto variable_failed;
        }
    }

    /* NetCDF needs every dimension and variable defined before any data is written. */
    status = nc_enddef(root);
    if (status != NC_NOERR)
    {
        set_netcdf_error("cannot finish capture definition", status);
        goto variable_failed;
    }

    for (int32_t i = 0; i < n_variables; i++)
    {
        const struct rtgsfit_capture_variable *variable = &variables[i];
        if (variable->n_values == 0)
        {
            continue;
        }
        if (variable->type == RTGSFIT_CAPTURE_FLOAT64)
        {
            status = nc_put_var_double(variable_groups[i], variable_ids[i], variable->values);
        }
        else if (variable->type == RTGSFIT_CAPTURE_INT32)
        {
            status = nc_put_var_int(variable_groups[i], variable_ids[i], variable->values);
        }
        else
        {
            status = nc_put_var_string(variable_groups[i],
                                       variable_ids[i],
                                       (const char **)variable->values);
        }
        if (status != NC_NOERR)
        {
            snprintf(capture_error,
                     sizeof(capture_error),
                     "cannot write %s/%s: %s",
                     variable->group,
                     variable->name,
                     nc_strerror(status));
            goto variable_failed;
        }
    }

    for (int32_t i = 0; i < n_variables; i++)
    {
        free(dimension_ids[i]);
    }
    free(dimension_ids);
    free(variable_ids);
    free(variable_groups);
    status = nc_close(root);
    root = -1;
    if (status != NC_NOERR)
    {
        set_netcdf_error("cannot close capture", status);
        goto failed;
    }
    if (rename(temporary, path) != 0)
    {
        snprintf(capture_error,
                 sizeof(capture_error),
                 "cannot replace %s: %s",
                 path,
                 strerror(errno));
        goto failed;
    }
    free(temporary);
    free(combined_variables);
    return 0;

variable_failed:
    for (int32_t i = 0; i < n_variables; i++)
    {
        free(dimension_ids[i]);
    }
    free(dimension_ids);
    free(variable_ids);
    free(variable_groups);
failed:
    if (root >= 0)
    {
        nc_close(root);
    }
    if (temporary != NULL)
    {
        unlink(temporary);
        free(temporary);
    }
    free(combined_variables);
    return -1;
}
