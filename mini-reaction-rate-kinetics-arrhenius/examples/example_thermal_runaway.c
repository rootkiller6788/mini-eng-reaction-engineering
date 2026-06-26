/**
 * @file example_thermal_runaway.c
 * @brief Example: Thermal Runaway Risk Assessment for a Batch Reactor
 *
 * This example demonstrates the Semenov thermal stability analysis
 * applied to an industrial batch reactor carrying out an exothermic
 * reaction. We evaluate the risk of thermal runaway using the
 * Stoessel criticality classification and Zurich hazard methodology.
 *
 * Scenario: A 2 m^3 batch reactor is used for a nitration reaction
 * (strongly exothermic, dH = -400 kJ/mol). The jacket cooling has
 * UA = 500 W/K, and the normal operating temperature is 80 degC.
 * We assess whether the process is inherently safe or requires
 * additional safeguards.
 *
 * Reference: Stoessel, F. (2008) Thermal Safety of Chemical Processes
 *            Barton & Rogers (1997) Chemical Reaction Hazards, 2nd Ed
 */

#include "thermal_safety.h"
#include "arrhenius.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("========================================\n");
    printf(" Thermal Runaway Risk Assessment\n");
    printf("   Semenov Theory + Stoessel Method\n");
    printf("========================================\n\n");

    /* Reactor and reaction parameters (nitration example) */
    SemenovParams reactor;
    reactor.arrhenius.A = 5.0e10;      /* s^-1 */
    reactor.arrhenius.Ea = 100.0e3;    /* J/mol */
    reactor.arrhenius.has_modified = 0;
    reactor.arrhenius.m = 0.0;
    reactor.delta_H_rxn = -400.0e3;    /* J/mol (strongly exothermic) */
    reactor.C_A0 = 4000.0;             /* mol/m^3 (4 M) */
    reactor.V = 2.0;                   /* m^3 */
    reactor.UA = 500.0;                /* W/K (jacket cooling) */
    reactor.T_ambient = 353.15;        /* 80 degC jacket temperature */
    reactor.rho = 1100.0;              /* kg/m^3 */
    reactor.Cp = 2200.0;               /* J/(kg*K) */
    reactor.order = 1.0;

    printf("Reactor parameters:\n");
    printf("  Volume:           %.1f m^3\n", reactor.V);
    printf("  Initial conc:     %.0f mol/m^3\n", reactor.C_A0);
    printf("  delta_H_rxn:      %.0f kJ/mol\n",
           reactor.delta_H_rxn / 1000.0);
    printf("  UA (jacket):      %.0f W/K\n", reactor.UA);
    printf("  Jacket temp:      %.1f degC\n\n",
           reactor.T_ambient - 273.15);

    /* 1. Adiabatic temperature rise */
    double delta_T_ad = (-reactor.delta_H_rxn) * reactor.C_A0
                        / (reactor.rho * reactor.Cp);
    printf("Adiabatic temperature rise: %.1f K\n", delta_T_ad);
    printf("Maximum adiabatic temp:     %.1f degC\n\n",
           reactor.T_ambient + delta_T_ad - 273.15);

    /* 2. Semenov stability analysis */
    printf("--- Semenov Stability Analysis ---\n");
    ThermalSafetyResult result;
    semonov_stability_analysis(&reactor, &result);

    printf("  Number of steady states: %d\n", result.n_steady_states);
    printf("  Semenov number psi:      %.4f\n", result.psi);

    double psi_crit = 1.0 / exp(1.0);
    printf("  Critical psi (1/e):      %.4f\n", psi_crit);

    if (result.psi < psi_crit) {
        printf("  psi < 1/e: SAFE (single stable steady state)\n");
    } else if (fabs(result.psi - psi_crit) < 1e-4) {
        printf("  psi = 1/e: CRITICAL (at ignition boundary)\n");
    } else {
        printf("  psi > 1/e: RUNAWAY POSSIBLE (multiple steady states)\n");
    }

    /* 3. Semenov critical condition */
    printf("\n--- Critical Ignition Condition ---\n");
    ThermalSafetyResult crit_result;
    semonov_critical_condition(&reactor, &crit_result);
    printf("  Critical ambient temp:  %.1f degC\n",
           crit_result.T_critical - 273.15);
    printf("  Margin of safety:       %.1f K\n",
           crit_result.margin_of_safety);

    /* 4. Adiabatic TMR */
    printf("\n--- Adiabatic Time-to-Maximum-Rate ---\n");
    double process_T = 373.15;  /* 100 degC (process temperature) */
    AdiabaticTMR tmr;
    adiabatic_tmr_zero_order(&reactor, process_T, &tmr);

    printf("  At process T = %.1f degC:\n", process_T - 273.15);
    printf("  TMR_ad = %.2f hours\n", tmr.tmr_ad / 3600.0);

    int crit_class = stoessel_criticality_class(tmr.tmr_ad);
    const char *class_names[] = {"", "Class 1 (Low)", "Class 2 (Moderate)",
                                  "Class 3 (High)", "Class 4 (Critical)",
                                  "Class 5 (Extreme)"};
    printf("  Stoessel class: %s\n", class_names[crit_class]);

    /* 5. T_D24: Temperature for TMR = 24 hours */
    printf("\n--- T_D24 (TMR = 24 hr) ---\n");
    double T_D24;
    thermal_safety_T_D24(&reactor, &T_D24);
    printf("  T_D24 = %.1f degC\n", T_D24 - 273.15);
    printf("  Process T - T_D24 = %.1f K\n",
           process_T - T_D24);
    if (process_T > T_D24) {
        printf("  WARNING: Process operates above T_D24!\n");
        printf("  Emergency measures required per IChemE guidelines.\n");
    } else {
        printf("  Process below T_D24: adequate safety margin.\n");
    }

    /* 6. Zurich risk assessment */
    printf("\n--- Zurich Hazard Assessment ---\n");
    int risk_level;
    double dT_ad, tmr_at_proc;
    thermal_safety_risk_assessment(&reactor, process_T, &risk_level,
                                    &dT_ad, &tmr_at_proc);

    const char *risk_names[] = {"Low", "Medium", "High", "Extreme"};
    printf("  Adiabatic delta_T: %.0f K\n", dT_ad);
    printf("  TMR at process T:  %.1f hr\n", tmr_at_proc / 3600.0);
    printf("  Risk level:        %s\n", risk_names[risk_level]);

    /* 7. Frank-Kamenetskii for solid storage */
    printf("\n--- Frank-Kamenetskii (Solid Storage) ---\n");
    FK_Params fk;
    fk.arrhenius = reactor.arrhenius;
    fk.delta_H_rxn = reactor.delta_H_rxn;
    fk.C_A0 = reactor.C_A0;
    fk.k_thermal = 0.3;       /* W/(m*K) (organic solid) */
    fk.T_surface = 298.15;    /* 25 degC */
    fk.half_thickness = 0.5;  /* 0.5 m storage container */
    fk.geometry = FK_SPHERE;
    fk.order = 1.0;

    double delta;
    fk_delta_parameter(&fk, &delta);
    double delta_crit_sphere = 3.322;
    printf("  FK delta = %.4f (sphere critical = %.4f)\n",
           delta, delta_crit_sphere);
    if (delta < delta_crit_sphere) {
        printf("  delta < delta_crit: safe for self-heating storage.\n");
    } else {
        printf("  delta > delta_crit: thermal explosion hazard!\n");
    }

    /* Safe dimension */
    double r_crit;
    fk_critical_dimension(&fk, &r_crit);
    printf("  Maximum safe radius: %.3f m\n", r_crit);

    printf("\n========================================\n");
    printf(" Summary & Recommendations:\n");
    printf("========================================\n");
    printf("  1. Adiabatic temp rise: %.0f K (severity: %s)\n",
           dT_ad, dT_ad > 200.0 ? "HIGH" : "MODERATE");
    printf("  2. Stoessel class: %s\n", class_names[crit_class]);
    printf("  3. Risk level: %s\n", risk_names[risk_level]);
    printf("  4. Storage hazard: delta/delta_crit = %.2f\n",
           delta / delta_crit_sphere);

    if (risk_level >= 2) {
        printf("\n  ** RECOMMENDATIONS **\n");
        printf("  - Install emergency quench system\n");
        printf("  - Use reaction calorimetry to validate kinetic model\n");
        printf("  - Reduce batch size or increase jacket UA\n");
        printf("  - Consider semi-batch operation (dosing control)\n");
    }

    return 0;
}
