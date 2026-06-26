/*
 * example_tpd_analysis.c -- Temperature Programmed Desorption Analysis
 *
 * L5/L6: TPD is a key technique for characterizing surface binding
 * energies. This example simulates TPD spectra and extracts kinetic
 * parameters using the Redhead method.
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "csr_core.h"
#include <string.h>
#include "csr_analysis.h"

int main(void) {
    printf("=== Temperature Programmed Desorption Analysis ===\n\n");

    /* Simulate TPD of CO from Pt(111) */
    csr_tpd_params_t params;
    memset(&params, 0, sizeof(params));
    params.heating_rate_Kps = 2.0;        /* 2 K/s */
    params.initial_coverage = 0.8;         /* 0.8 ML */
    params.A_des_s1 = 1e13;               /* typical for CO */
    params.E_des_kJ_per_mol = 135.0;       /* CO on Pt(111) */
    params.T_start_K = 300.0;
    params.T_end_K = 700.0;
    params.n_points = 200;

    printf("Experimental parameters:\n");
    printf("  Heating rate: %.1f K/s\n", params.heating_rate_Kps);
    printf("  Initial CO coverage: %.2f ML\n", params.initial_coverage);
    printf("  Temperature range: %.0f - %.0f K\n\n",
           params.T_start_K, params.T_end_K);

    /* Simulate first-order TPD */
    csr_tpd_spectrum_t *spec = csr_tpd_spectrum_alloc(params.n_points);
    csr_tpd_simulate_first_order(&params, spec);

    printf("Simulated TPD Results:\n");
    printf("  Peak temperature: %.1f K\n", spec->T_peak_K);
    printf("  Peak desorption rate: %.4e ML/s\n", spec->peak_rate);
    printf("  Integrated coverage: %.4f ML\n",
           csr_tpd_integral_coverage(spec));

    /* Redhead analysis */
    double E_redhead = csr_redhead_desorption_energy(
        spec->T_peak_K, params.heating_rate_Kps, params.A_des_s1);
    printf("\nRedhead Analysis:\n");
    printf("  E_des (Redhead) = %.1f kJ/mol\n", E_redhead);
    printf("  E_des (true)    = %.1f kJ/mol\n", params.E_des_kJ_per_mol);
    printf("  Error: %.1f kJ/mol\n\n",
           fabs(E_redhead - params.E_des_kJ_per_mol));

    /* Compare first-order vs second-order */
    printf("Order comparison (same Ea = 135 kJ/mol):\n");
    printf("  n=1 peak T: %.1f K\n", spec->T_peak_K);

    params.desorption_order = 2.0;
    csr_tpd_simulate_second_order(&params, spec);
    printf("  n=2 peak T: %.1f K (symmetric, shifts with coverage)\n\n",
           spec->T_peak_K);

    /* Heating rate effect */
    printf("Heating rate effect on peak temperature:\n");
    printf("  beta(K/s)  T_peak(K)  E_Redhead(kJ/mol)\n");
    printf("  ---------  ---------  -----------------\n");

    for (double beta = 1.0; beta <= 20.0; beta *= 2.0) {
        params.heating_rate_Kps = beta;
        params.desorption_order = 1.0;
        csr_tpd_simulate_first_order(&params, spec);
        double E_r = csr_redhead_desorption_energy(
            spec->T_peak_K, beta, params.A_des_s1);
        printf("  %9.1f  %9.1f  %17.1f\n",
               beta, spec->T_peak_K, E_r);
    }

    printf("\nNote: Higher heating rates shift T_peak to higher T,\n");
    printf("  but Redhead analysis recovers the true E_des.\n");

    csr_tpd_spectrum_free(spec);
    return 0;
}
