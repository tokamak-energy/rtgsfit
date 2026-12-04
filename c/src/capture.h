/*
 * NetCDF capture writer shared by replay and the PCS.
 *
 * The caller buffers variables during the run, then passes their names, dimensions and contiguous
 * data to rtgsfit_capture_write() once the run has finished. Strings are arrays of UTF-8 strings.
 */
#ifndef RTGSFIT_CAPTURE_H
#define RTGSFIT_CAPTURE_H

#include <stddef.h>
#include <stdint.h>

enum rtgsfit_capture_type
{
    RTGSFIT_CAPTURE_FLOAT64 = 1,
    RTGSFIT_CAPTURE_INT32 = 2,
    RTGSFIT_CAPTURE_STRING = 3
};

struct rtgsfit_capture_variable
{
    const char *group;
    const char *name;
    enum rtgsfit_capture_type type;
    size_t n_dimensions;
    const char *const *dimensions;
    const void *values;
    size_t n_values;
};

/*
 * Write an rtgsfit-capture-3 NetCDF-4 file atomically. Dimensions and the complete preshot come
 * from librtgsfit. Pass INFO_SETTINGS (preshot.h) as settings_json if PCS used the preshot settings
 * unchanged. Each entry in `variables` describes one contiguous buffer, not one time slice:
 * INPUT and OUTPUT refer to the solver; both are read-only inputs here. See "Calling the writer
 * from PCS" in documentation/manual.md for the buffer list and a C example. Returns 0 on success,
 * RTGSFIT_ERR_ARGUMENT_SIZE for a negative length or a null array with a positive length, and -1 on
 * any other failure; call rtgsfit_capture_last_error().
 */
int32_t rtgsfit_capture_write(const char *path,
                              const char *settings_json,
                              const char *preshot_source,
                              const char *code_version,
                              int32_t timing_enabled,
                              int32_t n_time,
                              const struct rtgsfit_capture_variable variables[],
                              int32_t n_variables);

/* CRC-32 of the capture metadata compiled alongside the solver preshot. */
uint32_t rtgsfit_capture_metadata_checksum(void);

/* Return the error message from the most recent failed capture write. */
const char *rtgsfit_capture_last_error(void);

#endif
