#include "measurement_processing.h"
#include "test_utilities.h"

static void test_prepare(void)
{
    const double constraint_measured[] = {2.0, 6.0};
    const double coil_current[] = {3.0};
    const double g_coil[] = {2.0, -1.0};
    const double weight[] = {0.5, 2.0, 7.0};
    double coil[2], fit_target[3];

    CHECK(measurement_processing_prepare(constraint_measured,
                                         2,
                                         coil_current,
                                         1,
                                         g_coil,
                                         2,
                                         weight,
                                         3,
                                         coil,
                                         2,
                                         fit_target,
                                         3) == RTGSFIT_OK);
    CHECK_CLOSE(coil[0], 6.0, 0.0);
    CHECK_CLOSE(coil[1], -3.0, 0.0);
    CHECK_CLOSE(fit_target[0], -2.0, 0.0);
    CHECK_CLOSE(fit_target[1], 18.0, 0.0);
    CHECK_CLOSE(fit_target[2], 0.0, 0.0);
}

static void test_prepare_rejects_invalid_buffers(void)
{
    const double constraint_measured[2] = {0.0};
    const double coil_current[1] = {0.0};
    const double g_coil[2] = {0.0};
    const double weight[3] = {0.0};
    double coil[2], fit_target[3];

    for (int32_t i = 0; i < 6; i++)
    {
        for (int32_t delta = -1; delta <= 1; delta += 2)
        {
            int32_t sizes[] = {2, 1, 2, 3, 2, 3};
            sizes[i] += delta;
            coil[0] = fit_target[0] = 123.0;
            CHECK(measurement_processing_prepare(constraint_measured,
                                                 sizes[0],
                                                 coil_current,
                                                 sizes[1],
                                                 g_coil,
                                                 sizes[2],
                                                 weight,
                                                 sizes[3],
                                                 coil,
                                                 sizes[4],
                                                 fit_target,
                                                 sizes[5]) == RTGSFIT_ERR_ARGUMENT_SIZE);
            CHECK_CLOSE(coil[0], 123.0, 0.0);
            CHECK_CLOSE(fit_target[0], 123.0, 0.0);
        }
    }
    CHECK(measurement_processing_prepare(NULL,
                                         2,
                                         coil_current,
                                         1,
                                         g_coil,
                                         2,
                                         weight,
                                         3,
                                         coil,
                                         2,
                                         fit_target,
                                         3) == RTGSFIT_ERR_ARGUMENT_SIZE);
}

int main(void)
{
    RUN_TEST(test_prepare);
    RUN_TEST(test_prepare_rejects_invalid_buffers);
    return test_failures == 0 ? 0 : 1;
}
