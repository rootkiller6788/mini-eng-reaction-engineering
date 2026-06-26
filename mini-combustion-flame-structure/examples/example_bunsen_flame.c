/**
 * @file example_bunsen_flame.c
 * @brief Example: Bunsen burner premixed flame analysis
 *
 * L6 Canonical Problem: Compute laminar burning velocity
 * from Bunsen cone angle measurements.
 *
 * Demonstrates:
 *   - Mallard-Le Chatelier thermal theory
 *   - Metghalchi-Keck empirical correlation
 *   - Bunsen cone angle method
 *   - Flame thickness and Zeldovich number
 */
#include "flame_types.h"
#include "flame_speed.h"
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Bunsen Burner Premixed Flame Analysis ===\n");
    printf("Fuel: Methane (CH4) + Air, phi=1.05, Tu=300K, P=1atm\n\n");

    FuelType fuel = FUEL_METHANE;
    double phi = 1.05;
    double tu = 300.0;
    double p_atm = 1.0;

    /* 1. Compute laminar burning velocity via Metghalchi-Keck */
    double sl_mk = flame_speed_metghalchi_keck(fuel, phi, tu, p_atm);
    printf("1. Metghalchi-Keck correlation:\n");
    printf("   SL = %.2f cm/s = %.4f m/s\n", sl_mk, sl_mk / 100.0);

    /* 2. Bunsen cone method */
    double v_unburned = 1.2;  /* m/s */
    double alpha_deg = asin(sl_mk / 100.0 / v_unburned) * 180.0 / M_PI;
    double sl_cone = flame_speed_bunsen_cone(v_unburned, alpha_deg);
    printf("\n2. Bunsen cone method:\n");
    printf("   Unburned velocity = %.2f m/s\n", v_unburned);
    printf("   Half-cone angle = %.1f deg\n", alpha_deg);
    printf("   SL from cone = %.4f m/s\n", sl_cone);

    /* 3. Thermal theory */
    double k = 0.08;       /* W/(m*K) */
    double rho_u = 1.18;   /* kg/m3 */
    double cp = 1200.0;    /* J/(kg*K) */
    double ti = 800.0;     /* K - ignition temperature */
    double tb = 2226.0;    /* K - adiabatic flame temp */
    double w_dot = 150.0;  /* kg/(m3*s) */

    double sl_mlc = flame_speed_mallard_le_chatelier(
        k, rho_u, cp, tu, ti, tb, w_dot);
    printf("\n3. Mallard-Le Chatelier thermal theory:\n");
    printf("   SL = %.4f m/s (historical model, ~30%% accuracy)\n", sl_mlc);

    /* 4. Flame structure */
    double alpha = flame_thermal_diffusivity(tu, 101325.0, 29.0, cp, k);
    double sl_ms = sl_mk / 100.0;
    double delta_l = flame_thickness_thermal(alpha, sl_ms);
    printf("\n4. Flame structure:\n");
    printf("   Thermal diffusivity alpha = %.2e m2/s\n", alpha);
    printf("   Flame thickness deltaL = %.2e m = %.3f mm\n",
           delta_l, delta_l * 1000.0);

    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    double ze = flame_zeldovich_number(fp->e_activation, tb, tu);
    printf("   Zeldovich number Ze = %.1f\n", ze);
    printf("   Reaction zone thickness deltaR = %.2e m = %.3f mm\n",
           delta_l / ze, delta_l / ze * 1000.0);

    /* 5. Laminar flame state */
    LaminarFlameState state;
    if (flame_compute_laminar_state(fuel, phi, tu, 101325.0, &state) == 0) {
        printf("\n5. Complete laminar flame state:\n");
        printf("   Tu = %.0f K, Tb = %.0f K\n", state.tu, state.tb);
        printf("   SL = %.4f m/s\n", state.sl);
        printf("   deltaL = %.2e m\n", state.delta_l);
        printf("   Le = %.2f, Ze = %.1f\n", state.le, state.ze);
        printf("   Mass burning flux = %.3f kg/(m2*s)\n",
               state.mass_burning_flux);
        printf("   Peak heat release = %.2e W/m3\n", state.q_dot_max);
    }

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
