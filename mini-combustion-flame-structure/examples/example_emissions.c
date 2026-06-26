/**
 * @file example_emissions.c
 * @brief Example: Combustion emissions analysis
 *
 * L7 Application: Compare emissions from different combustor types.
 *
 * Demonstrates:
 *   - Thermal NOx formation (Zeldovich mechanism)
 *   - CO oxidation analysis
 *   - Soot formation tendency
 *   - Emission indices for different engine types
 *   - Toyota/Hyundai automotive emissions context
 */
#include "flame_types.h"
#include "flame_emissions.h"
#include "flame_structure.h"
#include <stdio.h>
#include <math.h>

static void analyze_combustor(const char *label, CombustorType type,
                               double T_in, double P, double phi,
                               double tau, double m_dot) {
    printf("\n--- %s ---\n", label);
    CombustorParameters cp = {type, label, 0.1, T_in, P, m_dot, phi, tau, 10.0};
    EmissionIndices ei;

    if (flame_compute_emissions(&cp, &ei) == 0) {
        printf("  Conditions: Tin=%.0fK, P=%.1f bar, phi=%.2f, tau=%.1f ms\n",
               T_in, P / 1e5, phi, tau * 1000);
        printf("  EI NOx  = %.1f g/kg\n", ei.ei_nox);
        printf("  EI CO   = %.1f g/kg\n", ei.ei_co);
        printf("  EI UHC  = %.4f g/kg\n", ei.ei_uhc);
        printf("  EI CO2  = %.0f g/kg\n", ei.ei_co2);

        /* NOx rate analysis */
        double o2_conc = 3.0;   /* mol/m3 */
        double n2_conc = 28.0;  /* mol/m3 */
        double o_conc = flame_o_atom_equilibrium(2000, o2_conc);
        double nox_rate = flame_nox_thermal_rate(2000, o_conc, n2_conc);
        printf("  Thermal NOx rate at 2000K = %.2e mol/(m3*s)\n", nox_rate);
        printf("  NOx mass rate = %.3f g/s\n", ei.ei_nox * m_dot / 1000);
    }
}

int main(void) {
    printf("=== Combustion Emissions Analysis ===\n");
    printf("Cross-platform comparison: Gas Turbine, SI Engine, CI Engine\n");

    /* 1. Thermal NOx formation sensitivity */
    printf("\n--- 1. Thermal NOx Temperature Sensitivity ---\n");
    printf("  T [K]    O_eq [mol/m3]   NOx rate [mol/(m3*s)]\n");
    for (int t = 1800; t <= 2600; t += 200) {
        double o_eq = flame_o_atom_equilibrium(t, 3.0);
        double rate = flame_nox_thermal_rate(t, o_eq, 28.0);
        printf("  %4d     %.4e       %.4e\n", t, o_eq, rate);
    }

    /* 2. CO oxidation */
    printf("\n--- 2. CO Oxidation Analysis ---\n");
    double oh_conc = flame_oh_equilibrium(1800, 5.0, 3.0);
    double co_conc = 0.05;  /* mol/m3 */
    double co_rate = flame_co_oxidation_rate(1800, co_conc, oh_conc);
    double co_eq = flame_co_equilibrium(0.1, 0.05, 0.1,
        flame_water_gas_shift_Kp(1800));
    printf("  At 1800 K: OH = %.4e mol/m3\n", oh_conc);
    printf("  CO oxidation rate = %.4e mol/(m3*s)\n", co_rate);
    printf("  CO equilibrium = %.4e mol/m3\n", co_eq);

    /* 3. Soot formation */
    printf("\n--- 3. Soot Formation Tendency ---\n");
    FuelType fuels[] = {FUEL_METHANE, FUEL_ETHANE, FUEL_PROPANE,
                        FUEL_N_OCTANE, FUEL_DIESEL};
    const char *names[] = {"Methane", "Ethane", "Propane",
                           "n-Octane", "Diesel"};
    for (int i = 0; i < 5; i++) {
        double phi_crit = 1.8 / sqrt((i < 4) ? (i + 1.0) : 12.0);
        printf("  %-10s phi_crit = %.2f, soots at phi=2.0: %s\n",
               names[i], phi_crit,
               flame_sooting_tendency(fuels[i], 2.0) ? "YES" : "NO");
    }

    /* 4. Combustor comparison */
    printf("\n--- 4. Combustor Comparison ---\n");
    /* Aircraft gas turbine: Boeing 787 GEnx-like */
    analyze_combustor("Boeing 787 GEnx (Cruise)",
        COMBUSTOR_TYPE_GAS_TURBINE_ANNULAR, 850, 35e5, 0.35, 0.006, 2.5);
    /* Automotive SI engine: Toyota-like */
    analyze_combustor("Toyota SI Engine (Highway)",
        COMBUSTOR_TYPE_SI_ENGINE, 400, 1e5, 1.0, 0.030, 0.005);
    /* Industrial furnace */
    analyze_combustor("Industrial Furnace",
        COMBUSTOR_TYPE_INDUSTRIAL_FURNACE, 300, 1e5, 0.85, 0.5, 0.1);

    /* 5. Residence time effect on NOx */
    printf("\n--- 5. Residence Time Effect on NOx ---\n");
    double ei_ref = 10.0;
    printf("  Residence time scaling: EI_NOx ~ tau^n\n");
    for (int i = 1; i <= 5; i++) {
        double tau = 0.002 * i;
        double ei = flame_nox_residence_time_correction(
            ei_ref, tau, 0.005, 0.5);
        printf("  tau=%.1f ms -> EI_NOx = %.1f g/kg\n",
               tau * 1000, ei);
    }

    printf("\n=== Emissions Analysis Complete ===\n");
    return 0;
}
