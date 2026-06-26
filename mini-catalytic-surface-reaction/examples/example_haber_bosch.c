/*
 * example_haber_bosch.c -- Haber-Bosch Ammonia Synthesis on Fe Catalyst
 *
 * L6/L7: Industrial ammonia synthesis is the prototypical catalytic
 * surface reaction. N₂ dissociatively adsorbs on Fe, then hydrogenates
 * stepwise to NH₃. The rate-determining step is N₂ dissociation.
 *
 * Temkin-Pyzhev rate equation:
 *   r = k₁·P_N₂·(P_H₂³/P_NH₃²)^α - k₂·(P_NH₃²/P_H₂³)^(1-α)
 *
 * Typical conditions: 400-500°C, 150-300 bar, Fe-K₂O-Al₂O₃ catalyst.
 */

#include <stdio.h>
#include <math.h>
#include "csr_core.h"
#include <string.h>
#include "csr_kinetics.h"

int main(void) {
    printf("=== Haber-Bosch Ammonia Synthesis ===\n\n");

    /* Fe catalyst properties */
    csr_catalyst_t fe_cat;
    csr_catalyst_init(&fe_cat, "Fe-K2O-Al2O3", "Fe", "Al2O3",
                       15.0, CSR_SITE_DENSITY_FE110, 0.02);

    printf("Catalyst: %s\n", fe_cat.name);
    printf("Active phase: %s on %s\n", fe_cat.active_phase, fe_cat.support_material);
    printf("BET area: %.1f m²/g\n", fe_cat.bet_surface_area_m2pg);
    printf("Site density: %.2e sites/m²\n", fe_cat.site_density_m2);
    printf("Metal dispersion: %.3f\n\n", fe_cat.metal_dispersion);

    /* Operating conditions */
    double T_K = 723.15;  /* 450°C */
    double P_total = 250e5;  /* 250 bar */
    double P_N2 = 0.25 * P_total;
    double P_H2 = 0.75 * P_total;
    double P_NH3 = 0.05 * P_total;

    printf("Operating conditions:\n");
    printf("  Temperature: %.0f K (%.0f °C)\n", T_K, T_K - 273.15);
    printf("  Total pressure: %.0f bar\n", P_total / 1e5);
    printf("  P_N2: %.0f bar, P_H2: %.0f bar, P_NH3: %.0f bar\n\n",
           P_N2/1e5, P_H2/1e5, P_NH3/1e5);

    /* N₂ dissociative adsorption */
    double K_N2 = csr_equilibrium_constant(5e-8, -70.0, T_K);
    double theta_N = csr_langmuir_dissociative_coverage(K_N2, P_N2);
    printf("N₂ dissociative adsorption:\n");
    printf("  K_N2(%.0f K) = %.2e Pa⁻¹\n", T_K, K_N2);
    printf("  θ_N = %.4f (N* coverage)\n\n", theta_N);

    /* Arrhenius rate for N₂ dissociation (RDS) */
    double k_diss = csr_arrhenius_rate(1e11, 110.0, T_K);
    printf("N₂ dissociation rate constant:\n");
    printf("  k_diss(%.0f K) = %.2e s⁻¹ (Ea = 110 kJ/mol)\n\n", T_K, k_diss);

    /* Apparent activation energy */
    csr_lh_params_t lh_params;
    memset(&lh_params, 0, sizeof(lh_params));
    lh_params.k_surface_s1 = 1e11;
    lh_params.Ea_surface_kJ_per_mol = 110.0;
    lh_params.K_A_Pa1 = 5e-8;
    lh_params.K_B_Pa1 = 1e-6;
    lh_params.delta_H_A_kJ_per_mol = -70.0;
    lh_params.delta_H_B_kJ_per_mol = -40.0;
    lh_params.is_dissociative_A = 1;

    double Ea_app = csr_apparent_activation_energy(&lh_params, T_K, P_N2, P_H2);
    printf("Apparent activation energy: %.1f kJ/mol\n", Ea_app);
    printf("  (True Ea = 110 kJ/mol, modified by adsorption enthalpies)\n\n");

    /* TOF estimation */
    double rate = csr_lh_rate_dissociative(&lh_params, P_N2, P_H2, T_K);
    double active_area = csr_surface_area_active(&fe_cat);
    double tof = csr_compute_tof(rate * active_area,
                                 fe_cat.site_density_m2, active_area);
    printf("Estimated TOF: %.2e s⁻¹\n", tof);
    printf("  (Literature: 1-10 s⁻¹ at industrial conditions)\n");

    return 0;
}
