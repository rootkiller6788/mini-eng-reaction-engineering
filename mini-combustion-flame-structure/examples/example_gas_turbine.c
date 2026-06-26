/**
 * @file example_gas_turbine.c
 * @brief Example: Gas turbine combustor flame analysis
 *
 * L7 Application: Analyze flame stability and emissions for
 * a representative gas turbine combustor.
 *
 * Demonstrates:
 *   - Flame stabilization (bluff-body)
 *   - Blow-off velocity computation
 *   - Extinction strain rate
 *   - Turbulent combustion regime (Borghi diagram)
 *   - NASA/Boeing-relevant operating conditions
 *
 * Reference conditions inspired by CFM56/LEAP engine family.
 */
#include "flame_types.h"
#include "flame_stability.h"
#include "flame_turbulent.h"
#include "flame_emissions.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Gas Turbine Combustor Flame Analysis ===\n");
    printf("Representative of CFM LEAP-1B (Boeing 737 MAX)\n\n");

    /* Operating conditions */
    double p_compressor = 22.0e5;   /* 22 bar (compressor exit) */
    double t_inlet = 780.0;          /* 780 K */
    double mass_flow = 0.15;         /* kg/s per fuel nozzle */
    double phi_global = 0.45;       /* Overall lean */
    double sl = 0.45;               /* m/s (methane-air at 780K, 22 bar) */
    double delta_l = 3.0e-5;        /* m */
    double alpha = 3.5e-5;          /* m2/s */

    /* ============= 1. Flame Stabilization ============= */
    printf("--- 1. Flame Stabilization (Bluff-Body) ---\n");
    double d_bluff = 0.015;  /* 15 mm V-gutter */
    double d_quench = flame_quenching_distance(delta_l, 10.0);
    double c_empirical = 3.5;  /* For V-gutter geometry */

    double u_bo = flame_blowoff_bluff_body(sl, d_bluff, d_quench, c_empirical);
    printf("Bluff-body diameter     = %.1f mm\n", d_bluff * 1000.0);
    printf("Quenching distance      = %.2f mm\n", d_quench * 1000.0);
    printf("Laminar burning vel     = %.2f m/s\n", sl);
    printf("Blow-off velocity       = %.1f m/s\n", u_bo);
    printf("Flow velocity (est.)    = %.0f m/s\n", 50.0);
    printf("Stability margin        = %.1f%%\n",
           (u_bo - 50.0) / u_bo * 100.0);

    /* ============= 2. Flame Extinction ============= */
    printf("\n--- 2. Extinction Analysis ---\n");
    double kappa_ext = flame_extinction_strain_rate(sl, alpha);
    printf("Extinction strain rate  = %.0f 1/s\n", kappa_ext);
    printf("Typical strain in recirc = %.0f 1/s\n", 200.0);
    printf("Strain margin           = %.1f%%\n",
           (kappa_ext - 200.0) / kappa_ext * 100.0);

    /* ============= 3. Turbulent Combustion Regime ============= */
    printf("\n--- 3. Turbulent Combustion Regime ---\n");
    double u_prime = 5.0;       /* m/s */
    double l_integral = 0.02;   /* m */
    double nu = 2.0e-5;         /* m2/s */

    TurbulentFlameState ts;
    if (flame_compute_turbulent_state(sl, delta_l, alpha,
        u_prime, l_integral, nu, &ts) == 0) {
        printf("u/SL = %.1f\n", u_prime / sl);
        printf("l_int/deltaL = %.0f\n", l_integral / delta_l);
        printf("Re_t = %.0f\n", ts.re_t);
        printf("Da = %.1f\n", ts.da);
        printf("Ka = %.2f\n", ts.ka);
        printf("Borghi regime: ");
        switch (ts.regime) {
            case TURB_REGIME_CORRUGATED: printf("Corrugated flamelets\n"); break;
            case TURB_REGIME_WRINKLED: printf("Wrinkled flamelets\n"); break;
            case TURB_REGIME_THIN_RXNS: printf("Thin reaction zones\n"); break;
            case TURB_REGIME_BROKEN_RXNS: printf("Broken reaction zones\n"); break;
            default: printf("Other\n");
        }
        printf("ST (Peters) = %.2f m/s\n", ts.st);
    }

    /* ============= 4. Emissions ============= */
    printf("\n--- 4. Emissions Estimate ---\n");
    CombustorParameters cp = {
        COMBUSTOR_TYPE_GAS_TURBINE_ANNULAR,
        "CFM LEAP-1B", 0.15, t_inlet,
        p_compressor, mass_flow, phi_global, 0.007, 8.0
    };
    EmissionIndices ei;
    if (flame_compute_emissions(&cp, &ei) == 0) {
        printf("EI NOx  = %.1f g/kg_fuel\n", ei.ei_nox);
        printf("EI CO   = %.1f g/kg_fuel\n", ei.ei_co);
        printf("EI UHC  = %.4f g/kg_fuel\n", ei.ei_uhc);
        printf("EI CO2  = %.0f g/kg_fuel\n", ei.ei_co2);
        printf("EI Soot = %.4f g/kg_fuel\n", ei.ei_soot);
        printf("\nFuel flow: %.2f kg/s, NOx: %.3f g/s\n",
               mass_flow / 16.0, ei.ei_nox * mass_flow / 16.0);
    }

    printf("\n=== Gas Turbine Analysis Complete ===\n");
    return 0;
}
