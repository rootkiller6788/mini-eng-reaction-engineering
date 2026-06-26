/**
 * @file example_cstr_sizing.c
 * @brief Example: CSTR sizing for first- and second-order reactions
 *
 * L6 Engineering Problem: Sizing a CSTR for the hydrolysis of acetic anhydride
 *   (CH₃CO)₂O + H₂O → 2 CH₃COOH
 *
 * First-order in acetic anhydride (pseudo-first-order with excess water).
 *
 * Reference: Levenspiel (1999), Example 5.2
 * Course: MIT 10.37, Stanford CHEMENG 170
 */

#include "ideal_reactor.h"
#include "design_equation.h"
#include "kinetics.h"
#include "energy_balance.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

int main(void)
{
    printf("╔══════════════════════════════════════════════════╗\n");
    printf("║  CSTR Sizing Example — Acetic Anhydride Hydrolysis ║\n");
    printf("╚══════════════════════════════════════════════════╝\n\n");

    /* Problem statement:
     * Feed: C_A0 = 1000 mol/m³, v0 = 0.001 m³/s (1 L/s)
     * Kinetics: k = 0.01 s⁻¹ (first-order at 25°C)
     * Target conversion: X = 0.80 (80%)
     *
     * Determine: Required CSTR volume and check commercial feasibility.
     */

    /* Step 1: Set up the reaction system */
    printf("Step 1: Define reaction system\n");
    printf("  Reaction: (CH₃CO)₂O + H₂O → 2 CH₃COOH\n");
    printf("  Kinetics: pseudo-first-order, k = 0.01 s⁻¹ at 298 K\n\n");

    ArrheniusParams arr = arrhenius_create(1.0, 0.0, 0.0, 298.15);
    RateLaw rl = rate_law_create(0.01, 1.0, 0.0, arr);
    Stoichiometry stoich = stoich_create(1.0, 1.0, 2.0, 0.0);
    ReactorFeed feed = feed_create(1000.0, 55000.0, 0.0, 0.0,
                                    0.001, 298.15, 101325.0);

    /* Step 2: Compute Damköhler number for target conversion */
    printf("Step 2: Determine required space time\n");
    double X_target = 0.80;
    /* For CSTR: X = k*tau/(1+k*tau) → tau = X/(k*(1-X)) */
    double tau_required = X_target / (rl.rate_constant * (1.0 - X_target));
    double Da_required = rl.rate_constant * tau_required;
    printf("  Target conversion:  X = %.2f\n", X_target);
    printf("  Required Damköhler:  Da = k*tau = %.2f\n", Da_required);
    printf("  Required space time: τ = %.1f s\n", tau_required);
    printf("  (Da > 1 means reaction is fast relative to flow)\n\n");

    /* Step 3: Size the CSTR */
    printf("Step 3: Calculate reactor volume\n");
    double V_required = tau_required * feed.volumetric_flow;
    printf("  V = τ * v0 = %.1f s * %.4f m³/s = %.3f m³ = %.0f L\n",
           tau_required, feed.volumetric_flow, V_required, V_required * 1000.0);

    IdealReactor cstr = cstr_create(V_required, feed.volumetric_flow,
                                     feed, rl, stoich);
    double X_check = cstr_conversion_first_order(rl.rate_constant,
                                                   cstr.space_time);
    printf("  Verification: X_calc = %.6f (expected %.2f)\n\n", X_check, X_target);

    /* Step 4: Compare with alternative conversions */
    printf("Step 4: CSTR performance across conversion range\n");
    printf("  ┌─────────┬──────────┬──────────┬──────────┐\n");
    printf("  │    X    │ τ (s)    │ V (m³)   │  V (L)   │\n");
    printf("  ├─────────┼──────────┼──────────┼──────────┤\n");

    double X_vals[] = {0.50, 0.80, 0.90, 0.95, 0.99};
    for (int i = 0; i < 5; i++) {
        double X = X_vals[i];
        double tau = X / (rl.rate_constant * (1.0 - X));
        double V = tau * feed.volumetric_flow;
        printf("  │  %.2f   │ %8.1f │ %8.3f │ %8.0f │\n", X, tau, V, V * 1000.0);
    }
    printf("  └─────────┴──────────┴──────────┴──────────┘\n\n");

    /* Step 5: Second-order comparison */
    printf("Step 5: Compare with second-order kinetics (2A → products)\n");
    RateLaw rl2 = rate_law_create(0.001, 2.0, 0.0, arr); /* k in m³/(mol·s) */
    double X_s2 = cstr_conversion_second_order(rl2.rate_constant,
                                                feed.concentration_A,
                                                cstr.space_time);
    printf("  Second-order (same V=%.1f m³): X = %.4f\n", V_required, X_s2);
    printf("  Required V for X=0.80 (2nd-order): %.3f m³\n",
           X_target * feed.volumetric_flow
           / (rl2.rate_constant * feed.concentration_A
              * (1.0 - X_target) * (1.0 - X_target)));
    printf("  → Second-order needs much larger V at high X!\n\n");

    /* Step 6: Temperature sensitivity */
    printf("Step 6: Effect of temperature on required volume\n");
    ArrheniusParams arr_ea = arrhenius_create(1e7, 60000.0, 0.0, 298.15);
    printf("  Ea = 60 kJ/mol\n");
    printf("  ┌─────────┬──────────┬──────────┐\n");
    printf("  │  T (K)  │ k (s⁻¹)  │ V for 80%% │\n");
    printf("  ├─────────┼──────────┼──────────┤\n");

    double T_vals[] = {280.0, 298.0, 310.0, 330.0, 350.0};
    for (int i = 0; i < 5; i++) {
        double k_T = arrhenius_rate_constant(&arr_ea, T_vals[i]);
        double tau_T = X_target / (k_T * (1.0 - X_target));
        double V_T = tau_T * feed.volumetric_flow;
        printf("  │  %.0f   │ %8.4f  │ %8.0f L │\n",
               T_vals[i], k_T, V_T * 1000.0);
    }
    printf("  └─────────┴──────────┴──────────┘\n");
    printf("  → 70 K rise reduces required volume by ~30x!\n\n");

    /* Step 7: Cost estimate */
    printf("Step 7: Economic considerations\n");
    double ref_vol = 1.0;      /* 1 m³ reference */
    double ref_cost = 50000.0; /* $50,000 for 1 m³ SS reactor */
    double cost_est = ref_cost * pow(V_required / ref_vol, 0.6);
    printf("  Base CSTR volume:  %.2f m³\n", V_required);
    printf("  Estimated cost:    $%.0f (six-tenths rule)\n", cost_est);
    printf("  Productivity:      %.2f mol/(m³·s)\n",
           feed.molar_flow_A * X_target / V_required);

    printf("\n═══════════════════════════════════════════\n");
    printf("  CSTR sizing complete. Key takeaway:\n");
    printf("  For first-order reaction at X=80%%,\n");
    printf("  Da = 4, τ = 400 s, V = 0.4 m³\n");
    printf("═══════════════════════════════════════════\n");

    return 0;
}
