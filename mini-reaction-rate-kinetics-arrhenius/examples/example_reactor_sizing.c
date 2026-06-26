/**
 * @file example_reactor_sizing.c
 * @brief Example: Temperature Optimization for Parallel Reactions
 *
 * This example demonstrates the use of Arrhenius selectivity analysis
 * for optimizing reactor temperature when competing parallel reactions
 * are present. This is a classic problem in chemical reaction engineering.
 *
 * Scenario: A feedstock A undergoes two parallel first-order reactions:
 *   A -> B (desired, Ea1 = 120 kJ/mol, A1 = 1e14 s^-1)
 *   A -> C (undesired, Ea2 = 60 kJ/mol, A2 = 1e9 s^-1)
 *
 * Since Ea1 > Ea2, the desired reaction is favored at HIGH temperature.
 * We determine the optimal operating temperature and compare reactor
 * types (CSTR vs PFR) for the given selectivity constraints.
 *
 * Reference: Levenspiel, Chemical Reaction Engineering, 3rd Ed, Ch. 7
 */

#include "arrhenius.h"
#include "reaction_rate.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("========================================\n");
    printf(" Reactor Temperature Optimization\n");
    printf("   for Competing Parallel Reactions\n");
    printf("========================================\n\n");

    /* Kinetics of competing reactions */
    double A1 = 1.0e14, Ea1 = 120.0e3;  /* Desired: A -> B */
    double A2 = 1.0e9,  Ea2 = 60.0e3;   /* Undesired: A -> C */

    ArrheniusParams desired   = {A1, Ea1, 298.0, 0, 0.0};
    ArrheniusParams undesired = {A2, Ea2, 298.0, 0, 0.0};

    printf("Reaction kinetics:\n");
    printf("  A -> B (desired):   A1 = %.1e s^-1, Ea1 = %.0f kJ/mol\n",
           A1, Ea1/1000.0);
    printf("  A -> C (undesired): A2 = %.1e s^-1, Ea2 = %.0f kJ/mol\n",
           A2, Ea2/1000.0);
    printf("  Ea(desired) > Ea(undesired) -> high T favors B\n\n");

    /* Temperature scan */
    printf("========================================\n");
    printf(" Temperature Scan: Selectivity (B/C)\n");
    printf("========================================\n");
    printf("  T [degC]    k1 [s^-1]      k2 [s^-1]      S = k1/k2\n");
    printf("  --------    ---------      ---------      ---------\n");

    double temps[] = {300.0, 400.0, 500.0, 600.0, 700.0, 800.0};
    for (int i = 0; i < 6; i++) {
        double T = temps[i];
        RateConstant rc1, rc2;
        arrhenius_rate_constant(&desired, T, &rc1);
        arrhenius_rate_constant(&undesired, T, &rc2);
        double sel = rc1.k / rc2.k;

        printf("  %.0f degC    %.3e      %.3e      %.2f\n",
               T - 273.15, rc1.k, rc2.k, sel);
    }

    /* Optimal temperature for a target selectivity */
    printf("\n========================================\n");
    printf(" Optimal Temperature for Target Selectivity\n");
    printf("========================================\n");

    double S_targets[] = {1.0, 10.0, 100.0, 1000.0};
    for (int i = 0; i < 4; i++) {
        double T_opt;
        arrhenius_optimal_selectivity_temperature(A1, Ea1, A2, Ea2,
                                                   S_targets[i], &T_opt);
        printf("  For S = k_B/k_C = %.0f: T_opt = %.0f degC\n",
               S_targets[i], T_opt - 273.15);
    }

    /* Reactor sizing comparison */
    printf("\n========================================\n");
    printf(" Reactor Sizing: CSTR vs PFR\n");
    printf(" at T_opt for S=100 (%.0f degC)\n", 0.0);
    printf("========================================\n");

    double T_operating;
    arrhenius_optimal_selectivity_temperature(A1, Ea1, A2, Ea2,
                                               100.0, &T_operating);

    ArrheniusParams total_params;
    /* Total consumption: k_total = k1 + k2, but for sizing we use k1
     * since B is the desired product */
    total_params = desired;
    total_params.Ea = Ea1;

    double X_target = 0.95;  /* 95% conversion of A */

    /* CSTR */
    double tau_cstr;
    arrhenius_cstr_residence_time(&total_params, T_operating,
                                   X_target, &tau_cstr);
    printf("  CSTR: X=%.0f%% -> residence time tau = %.1f s\n",
           X_target*100.0, tau_cstr);

    /* PFR */
    double T_pfr;
    arrhenius_pfr_temperature(&total_params, X_target, tau_cstr, &T_pfr);
    printf("  PFR:  tau=%.1f s -> required T = %.0f degC\n",
           tau_cstr, T_pfr - 273.15);

    /* Compare volumes for same T */
    RateConstant rc_op;
    arrhenius_rate_constant(&total_params, T_operating, &rc_op);

    /* PFR: tau = -ln(1-X)/k */
    double tau_pfr = -log(1.0 - X_target) / rc_op.k;
    /* CSTR: tau = X/(k*(1-X)) */
    double tau_cstr_T = X_target / (rc_op.k * (1.0 - X_target));

    printf("\n  At T = %.0f degC, k = %.3e s^-1:\n",
           T_operating - 273.15, rc_op.k);
    printf("  PFR  residence time: %.1f s\n", tau_pfr);
    printf("  CSTR residence time: %.1f s\n", tau_cstr_T);
    printf("  V_CSTR / V_PFR = %.1f\n\n", tau_cstr_T / tau_pfr);

    printf("Conclusion:\n");
    printf("  - PFR requires %.1fx less volume than CSTR for same conversion.\n",
           tau_cstr_T / tau_pfr);
    printf("  - High temperature operation (%.0f degC) maximizes desired\n",
           T_operating - 273.15);
    printf("    product selectivity by exploiting the larger activation\n");
    printf("    energy of the desired pathway.\n");

    return 0;
}
