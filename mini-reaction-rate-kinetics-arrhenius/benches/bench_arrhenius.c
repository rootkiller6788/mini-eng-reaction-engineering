/**
 * @file bench_arrhenius.c
 * @brief Performance benchmarks for Arrhenius computations
 */

#include "arrhenius.h"
#include "reaction_rate.h"
#include "rate_integration.h"
#include <stdio.h>
#include <time.h>
#include <math.h>

#define N_ITER 1000000

static double get_time_sec(void)
{
    return (double)clock() / CLOCKS_PER_SEC;
}

int main(void)
{
    printf("=== Arrhenius Module Benchmarks ===\n\n");

    ArrheniusParams params = {1.0e13, 100000.0, 298.0, 0, 0.0};
    RateConstant rc;
    double t_start, t_end;
    volatile double sum = 0.0;

    /* Benchmark: rate_constant */
    t_start = get_time_sec();
    for (int i = 0; i < N_ITER; i++) {
        arrhenius_rate_constant(&params, 300.0 + i*0.00001, &rc);
        sum += rc.k;
    }
    t_end = get_time_sec();
    printf("arrhenius_rate_constant: %d calls in %.3f s (%.0f ns/call)\n",
           N_ITER, t_end - t_start,
           (t_end - t_start) * 1e9 / N_ITER);

    /* Benchmark: nth_order_rate */
    t_start = get_time_sec();
    for (int i = 0; i < N_ITER; i++) {
        sum += reaction_rate_nth_order(0.01, 1.0 + i*0.000001, 1.5);
    }
    t_end = get_time_sec();
    printf("reaction_rate_nth_order: %d calls in %.3f s (%.0f ns/call)\n",
           N_ITER, t_end - t_start,
           (t_end - t_start) * 1e9 / N_ITER);

    /* Benchmark: half_life */
    t_start = get_time_sec();
    for (int i = 0; i < N_ITER; i++) {
        sum += reaction_half_life(0.01, 1.0 + i*0.00001, 1.0);
    }
    t_end = get_time_sec();
    printf("reaction_half_life:     %d calls in %.3f s (%.0f ns/call)\n",
           N_ITER, t_end - t_start,
           (t_end - t_start) * 1e9 / N_ITER);

    /* Benchmark: dataset add */
    KineticDataset ds;
    kinetic_dataset_init(&ds, 100);
    t_start = get_time_sec();
    for (int i = 0; i < 10000; i++) {
        kinetic_dataset_add(&ds, 300.0 + i*0.01, 0.001 + i*0.00001, 1.0);
    }
    t_end = get_time_sec();
    printf("kinetic_dataset_add:    10000 adds in %.3f s (%.0f ns/add)\n",
           t_end - t_start, (t_end - t_start) * 1e9 / 10000);

    /* Benchmark: linear fit */
    ArrheniusFit fit;
    t_start = get_time_sec();
    for (int i = 0; i < 10000; i++) {
        arrhenius_fit_linear(&ds, &fit);
        sum += fit.Ea;
    }
    t_end = get_time_sec();
    printf("arrhenius_fit_linear:  10000 fits in %.3f s (%.0f us/fit) [n=%zu]\n",
           t_end - t_start, (t_end - t_start) * 1e6 / 10000, ds.n);
    kinetic_dataset_free(&ds);

    /* Prevent compiler from optimizing away results */
    printf("\nChecksum: %.6f\n", sum);

    return 0;
}
