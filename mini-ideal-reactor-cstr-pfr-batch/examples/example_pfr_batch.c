/**
 * @file example_pfr_batch.c
 * @brief Example: PFR and Batch reactor design for saponification reaction
 *
 * L6 Engineering Problem: Ethyl acetate saponification
 *   CH₃COOC₂H₅ + NaOH → CH₃COONa + C₂H₅OH
 *
 * Second-order kinetics (first-order in each reactant).
 *
 * Reference: Levenspiel (1999), Example 5.4
 * Course: Berkeley CHM ENG 150A, Cambridge 4M12
 */

#include "ideal_reactor.h"
#include "design_equation.h"
#include "kinetics.h"
#include "reactor_comparison.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

int main(void)
{
    printf("╔════════════════════════════════════════════════╗\n");
    printf("║  PFR & Batch Sizing — Ethyl Acetate Saponification ║\n");
    printf("╚════════════════════════════════════════════════╝\n\n");

    /* Problem:
     * CH₃COOC₂H₅ (A) + NaOH (B) → CH₃COONa (C) + C₂H₅OH (D)
     * Second-order: -r_A = k * C_A * C_B
     * k = 0.11 m³/(mol·min) at 25°C
     *
     * Equimolar feed: C_A0 = C_B0 = 100 mol/m³
     * Target conversion: X = 0.90
     */

    double k = 0.11 / 60.0; /* Convert to m³/(mol·s): 0.11/60 = 0.001833 */
    double Ca0 = 100.0;
    double Cb0 = 100.0;
    double v0 = 0.0001; /* 0.1 L/s = 3.6e-4 m³/h */
    double X_target = 0.90;

    printf("Reaction: CH₃COOC₂H₅ + NaOH → CH₃COONa + C₂H₅OH\n");
    printf("Kinetics: -r_A = k·C_A·C_B, k = %.6f m³/(mol·s)\n", k);
    printf("Feed: C_A0 = C_B0 = %.0f mol/m³\n", Ca0);
    printf("Target: X = %.2f\n\n", X_target);

    ArrheniusParams arr = arrhenius_create(1.0, 0.0, 0.0, 298.0);
    RateLaw rl = rate_law_create(k, 1.0, 1.0, arr);
    rl.overall_order = 2.0;
    Stoichiometry stoich = stoich_create(1.0, 1.0, 1.0, 1.0);
    ReactorFeed feed = feed_create(Ca0, Cb0, 0.0, 0.0, v0, 298.0, 101325.0);

    /* ── PFR Design ── */
    printf("══════════ PFR Design ══════════\n");

    /* For equimolar 2nd-order: -r_A = k*C_A0²*(1-X)²
     * PFR: τ = X/(k*C_A0*(1-X)) */
    double tau_pfr = X_target / (k * Ca0 * (1.0 - X_target));
    double V_pfr = tau_pfr * v0;
    double X_pfr_check = pfr_conversion_second_order(k, Ca0, tau_pfr);

    printf("  τ_PFR = X/(k·C_A0·(1-X)) = %.2f s = %.2f min\n",
           tau_pfr, tau_pfr / 60.0);
    printf("  V_PFR = %.5f m³ = %.2f L\n", V_pfr, V_pfr * 1000.0);
    printf("  Verified X = %.6f\n\n", X_pfr_check);

    /* PFR axial profile */
    IdealReactor pfr = pfr_create(V_pfr, M_PI*0.01*0.01, V_pfr/(M_PI*0.01*0.01),
                                   v0, feed, rl, stoich);
    pfr.space_time = tau_pfr;

    int n_pts = 20;
    double profile[21];
    (void)pfr_axial_profile(&pfr, &feed, profile, n_pts);
    printf("  PFR Axial Concentration Profile (C_A along length):\n");
    printf("  ┌──────────┬────────────┬──────────┐\n");
    printf("  │   z/L    │ C_A (mol/m³)│    X     │\n");
    printf("  ├──────────┼────────────┼──────────┤\n");
    for (int i = 0; i <= n_pts; i += 2) {
        double zL = (double)i / (double)n_pts;
        printf("  │  %.2f    │  %9.2f  │  %.4f  │\n",
               zL, profile[i], 1.0 - profile[i]/Ca0);
    }
    printf("  └──────────┴────────────┴──────────┘\n\n");

    /* ── Batch Reactor Design ── */
    printf("══════════ Batch Reactor Design ══════════\n");

    /* Batch time for 2nd-order equimolar:
     * t = X/(k*C_A0*(1-X)) — same as τ_PFR for constant density! */
    double t_batch = batch_time_second_order(k, Ca0, X_target);
    double X_batch_check = batch_conversion_second_order(k, Ca0, t_batch);

    printf("  t_batch = X/(k·C_A0·(1-X)) = %.2f s = %.2f min = %.2f h\n",
           t_batch, t_batch / 60.0, t_batch / 3600.0);
    printf("  For second-order: t_batch = τ_PFR (constant volume)\n");
    printf("  Verified X(t) = %.6f\n\n", X_batch_check);

    /* Batch time vs conversion */
    printf("  Batch Time vs Conversion:\n");
    printf("  ┌─────────┬────────────┬────────────┐\n");
    printf("  │    X    │  t (min)   │  t (h)     │\n");
    printf("  ├─────────┼────────────┼────────────┤\n");

    double X_batch_vals[] = {0.50, 0.70, 0.80, 0.90, 0.95, 0.99};
    for (int i = 0; i < 6; i++) {
        double Xb = X_batch_vals[i];
        double tb = batch_time_second_order(k, Ca0, Xb);
        printf("  │  %.2f   │  %9.1f │  %9.2f │\n",
               Xb, tb / 60.0, tb / 3600.0);
    }
    printf("  └─────────┴────────────┴────────────┘\n\n");

    /* ── CSTR vs PFR Comparison ── */
    printf("══════════ CSTR vs PFR Comparison ══════════\n");

    double ratio_09 = cstr_pfr_volume_ratio_nth(2.0, 0.90, 0.0);
    double ratio_095 = cstr_pfr_volume_ratio_nth(2.0, 0.95, 0.0);
    double ratio_099 = cstr_pfr_volume_ratio_nth(2.0, 0.99, 0.0);

    printf("  For second-order reaction:\n");
    printf("  ┌─────────┬──────────────┐\n");
    printf("  │    X    │ V_CSTR/V_PFR │\n");
    printf("  ├─────────┼──────────────┤\n");
    printf("  │  0.90   │    %8.2f   │\n", ratio_09);
    printf("  │  0.95   │    %8.2f   │\n", ratio_095);
    printf("  │  0.99   │    %8.2f   │\n", ratio_099);
    printf("  └─────────┴──────────────┘\n");
    printf("  → At 99%% conversion, CSTR needs 100x more volume than PFR!\n");
    printf("  → This is why PFRs are preferred for high-conversion processes.\n\n");

    /* ── Cost & Productivity ── */
    printf("══════════ Economic Comparison ══════════\n");

    double V_cstr_90 = cstr_volume_nth_order(k, Ca0, v0, 0.90, 2.0);
    double prod_pfr = reactor_productivity(feed.molar_flow_A, 0.90, V_pfr);
    double prod_cstr = reactor_productivity(feed.molar_flow_A, 0.90, V_cstr_90);

    printf("  At X = 0.90:\n");
    printf("    PFR  volume: %.5f m³, productivity: %.4f mol/(m³·s)\n",
           V_pfr, prod_pfr);
    printf("    CSTR volume: %.5f m³, productivity: %.4f mol/(m³·s)\n",
           V_cstr_90, prod_cstr);
    printf("    Cost ratio (CSTR/PFR): %.2f× (six-tenths: %.2f×)\n",
           V_cstr_90 / V_pfr,
           pow(V_cstr_90 / V_pfr, 0.6));

    printf("\n═══════════════════════════════════════════\n");
    printf("  PFR & Batch sizing complete.\n");
    printf("  PFR τ = %.1f min (continuous)\n", tau_pfr / 60.0);
    printf("  Batch t = %.1f min (batch cycle)\n", t_batch / 60.0);
    printf("═══════════════════════════════════════════\n");

    return 0;
}
