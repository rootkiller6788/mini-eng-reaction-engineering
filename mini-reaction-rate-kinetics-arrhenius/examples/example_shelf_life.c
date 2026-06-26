/**
 * @file example_shelf_life.c
 * @brief Example: Pharmaceutical Shelf-Life Prediction Using Arrhenius
 *
 * This example demonstrates ICH Q1A-compliant shelf-life prediction
 * for a pharmaceutical product using accelerated aging data.
 *
 * Scenario: A drug product shows 2.5% degradation after 3 months at
 * 40 degC/75% RH (accelerated condition). Using the Arrhenius equation
 * with Ea = 83.6 kJ/mol (typical for drug degradation), predict the
 * shelf life (t_90, time to 10% degradation) at 25 degC/60% RH
 * (long-term storage) and at 5 degC (refrigerated).
 *
 * Reference: ICH Q1A(R2) Stability Testing of New Drug Substances
 *            Waterman & Adami (2005) Pharm. Res. 22:1499
 */

#include "arrhenius.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("========================================\n");
    printf(" Pharmaceutical Shelf-Life Prediction\n");
    printf("    (ICH Q1A Arrhenius Method)\n");
    printf("========================================\n\n");

    /* Degradation rate parameters (industry-typical values) */
    double Ea_degradation = 83.6e3;  /* J/mol (~20 kcal/mol) */
    double A_factor = 2.5e12;        /* s^-1 */
    ArrheniusParams degradation_params = {A_factor, Ea_degradation, 298.0, 0, 0.0};

    /* Accelerated aging data */
    double T_stress  = 313.15;  /* 40 degC = 313.15 K */
    double t_stress  = 90.0;    /* 3 months = 90 days */
    double degradation = 0.025; /* 2.5% degradation */

    /* Storage temperatures */
    double T_longterm = 298.15;  /* 25 degC = 298.15 K */
    double T_fridge   = 278.15;  /* 5 degC = 278.15 K (refrigerated) */
    double T_frozen   = 253.15;  /* -20 degC = 253.15 K (frozen) */

    printf("Accelerated aging data:\n");
    printf("  Temperature: %.1f degC (%.1f K)\n", T_stress - 273.15, T_stress);
    printf("  Duration:    %.0f days\n", t_stress);
    printf("  Degradation: %.1f%%\n\n", degradation * 100.0);

    /* Compute rate constant at stress temperature */
    RateConstant rc_stress;
    arrhenius_rate_constant(&degradation_params, T_stress, &rc_stress);
    printf("Rate constant at 40 degC: k = %.4e s^-1\n\n", rc_stress.k);

    /* Compute shelf life at each storage temperature */
    double shelf_life_25C, shelf_life_5C, shelf_life_m20C;

    arrhenius_shelf_life(&degradation_params, T_stress, T_longterm,
                          degradation, t_stress, &shelf_life_25C);
    arrhenius_shelf_life(&degradation_params, T_stress, T_fridge,
                          degradation, t_stress, &shelf_life_5C);
    arrhenius_shelf_life(&degradation_params, T_stress, T_frozen,
                          degradation, t_stress, &shelf_life_m20C);

    printf("========================================\n");
    printf(" PREDICTED SHELF LIFE (t_90)\n");
    printf("========================================\n");
    printf("  Storage at 25 degC (room temp): %.0f days (%.1f years)\n",
           shelf_life_25C, shelf_life_25C / 365.25);
    printf("  Storage at  5 degC (fridge):    %.0f days (%.1f years)\n",
           shelf_life_5C, shelf_life_5C / 365.25);
    printf("  Storage at -20 degC (frozen):   %.0f days (%.1f years)\n",
           shelf_life_m20C, shelf_life_m20C / 365.25);

    /* Acceleration factors */
    double af_25C, af_5C, af_m20C;
    arrhenius_acceleration_factor(&degradation_params, T_stress, T_longterm, &af_25C);
    arrhenius_acceleration_factor(&degradation_params, T_stress, T_fridge, &af_5C);
    arrhenius_acceleration_factor(&degradation_params, T_stress, T_frozen, &af_m20C);

    printf("\nAcceleration Factors (relative to 25 degC):\n");
    printf("  40->25 degC: %.1fx slower\n", af_25C);
    printf("  40-> 5 degC: %.1fx slower\n", af_5C);
    printf("  40->-20 degC: %.1fx slower\n", af_m20C);

    /* Temperature sensitivity */
    double dlnk_dT, doubling_dT;
    arrhenius_sensitivity(&degradation_params, T_longterm, &dlnk_dT, &doubling_dT);
    printf("\nTemperature sensitivity at 25 degC:\n");
    printf("  d(ln k)/dT = %.4f K^-1\n", dlnk_dT);
    printf("  Rate doubles every ~%.1f K\n", doubling_dT);

    printf("\nInterpretation:\n");
    if (shelf_life_25C > 730.0) {
        printf("  >> Room temp shelf life > 2 years: meets ICH criteria.\n");
    } else {
        printf("  >> Room temp shelf life < 2 years: consider refrigerated storage.\n");
    }

    return 0;
}
