/*
 * example_three_way_catalyst.c -- Automotive Three-Way Catalyst
 *
 * L6/L7: TWC simultaneously oxidizes CO and hydrocarbons while reducing NOx.
 * A Pt/Pd/Rh catalyst on cordierite monolith operates near λ=1.0.
 *
 * Key reactions:
 *   CO + 1/2 O₂ → CO₂
 *   CxHy + (x+y/4) O₂ → x CO₂ + y/2 H₂O
 *   NO + CO → 1/2 N₂ + CO₂
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "csr_core.h"
#include <string.h>
#include "csr_reactor.h"

int main(void) {
    printf("=== Three-Way Catalytic Converter ===\n\n");

    /* TWC parameters */
    csr_twc_params_t twc;
    memset(&twc, 0, sizeof(twc));
    twc.Pt_loading_gpL = 1.5;
    twc.Pd_loading_gpL = 2.0;
    twc.Rh_loading_gpL = 0.3;
    twc.light_off_temp_CO_K = 450.0;
    twc.light_off_temp_HC_K = 520.0;
    twc.light_off_temp_NOx_K = 480.0;

    printf("Catalyst composition:\n");
    printf("  Pt: %.1f g/L, Pd: %.1f g/L, Rh: %.1f g/L\n",
           twc.Pt_loading_gpL, twc.Pd_loading_gpL, twc.Rh_loading_gpL);
    printf("  Light-off T (CO): %.0f K, (HC): %.0f K, (NOx): %.0f K\n\n",
           twc.light_off_temp_CO_K, twc.light_off_temp_HC_K,
           twc.light_off_temp_NOx_K);

    /* Simulate conversion vs temperature at λ=1.0 */
    double lambda = 1.0;
    double space_vel = 30000.0;

    printf("Conversion vs Temperature (lambda=%.2f, SV=%.0f h^-1):\n",
           lambda, space_vel);
    printf("  T(K)    CO%%     HC%%    NOx%%\n");
    printf("  ------  ------  ------  ------\n");

    for (double T = 350.0; T <= 750.0; T += 50.0) {
        double conv_CO, conv_HC, conv_NOx;
        csr_twc_conversion(&twc, T, lambda, space_vel,
                          &conv_CO, &conv_HC, &conv_NOx);
        printf("  %6.0f  %6.1f  %6.1f  %6.1f\n",
               T, conv_CO*100, conv_HC*100, conv_NOx*100);
    }

    /* Lambda sweep at 600K */
    printf("\nLambda sweep at 600 K:\n");
    printf("  lambda  CO%%     HC%%    NOx%%\n");
    printf("  ------  ------  ------  ------\n");

    for (double lam = 0.96; lam <= 1.04; lam += 0.01) {
        double conv_CO, conv_HC, conv_NOx;
        csr_twc_conversion(&twc, 600.0, lam, space_vel,
                          &conv_CO, &conv_HC, &conv_NOx);
        printf("  %6.2f  %6.1f  %6.1f  %6.1f\n",
               lam, conv_CO*100, conv_HC*100, conv_NOx*100);
    }

    printf("\nNote: Optimal operation at lambda = 0.99-1.01\n");
    printf("  Lean (lambda>1): good CO/HC oxidation, poor NOx reduction\n");
    printf("  Rich (lambda<1): good NOx reduction, poor CO/HC oxidation\n");

    return 0;
}
