/**
 * @file example_diffusion_flame.c
 * @brief Example: Laminar jet diffusion flame (Burke-Schumann)
 *
 * L6 Canonical Problem: Solve Burk-Schumann flame geometry
 * for a co-flow configuration and analyze the mixture fraction field.
 *
 * Demonstrates:
 *   - Burke-Schumann flame height
 *   - Mixture fraction profile
 *   - Temperature from mixture fraction (fast chemistry)
 *   - Overventilated vs underventilated classification
 */
#include "flame_types.h"
#include "flame_structure.h"
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Laminar Jet Diffusion Flame (Burke-Schumann) ===\n\n");

    /* Configuration: methane (inner tube) + air (co-flow) */
    BurkeSchumannFlame flame = {
        .r_inner = 0.005,     /* 5 mm inner tube */
        .r_outer = 0.050,     /* 50 mm outer tube */
        .v_fuel  = 0.3,       /* 30 cm/s fuel stream */
        .v_ox    = 0.2,       /* 20 cm/s co-flow */
        .d_coeff = 2.0e-5,    /* Mass diffusivity [m2/s] */
        .flame_height = 0,
        .flame_width = 0,
        .is_overventilated = 0
    };

    printf("Geometry:\n");
    printf("  Inner tube radius = %.1f mm\n", flame.r_inner * 1000.0);
    printf("  Outer tube radius = %.1f mm\n", flame.r_outer * 1000.0);
    printf("  Fuel velocity      = %.2f m/s\n", flame.v_fuel);
    printf("  Co-flow velocity   = %.2f m/s\n", flame.v_ox);

    /* Solve Burke-Schumann */
    int rc = flame_burke_schumann_solve(&flame);
    if (rc != 0) {
        printf("Error solving Burke-Schumann flame.\n");
        return 1;
    }

    printf("\nSolution:\n");
    printf("  Overventilated     = %s\n",
           flame.is_overventilated ? "YES" : "NO (underventilated)");
    printf("  Flame height       = %.3f m = %.1f mm\n",
           flame.flame_height, flame.flame_height * 1000.0);
    printf("  Flame width        = %.3f mm\n",
           flame.flame_width * 1000.0);

    /* Mixture fraction at various positions */
    double z_st = 0.065;  /* Stoichiometric Z for methane-air */
    printf("\nMixture fraction field (Z_st = %.3f):\n", z_st);
    printf("  %-10s %-10s %-10s %-10s\n", "x [mm]", "r [mm]", "Z", "T [K]");

    double t_st = 2226.0;  /* Stoichiometric flame temperature */
    double tu = 300.0;
    double tf = 300.0;

    for (int i = 1; i <= 5; i++) {
        double x = flame.flame_height * i / 5.0;
        for (int j = 0; j <= 2; j++) {
            double r = flame.r_inner * j;
            double z = flame_burke_schumann_Z(r, x, &flame);
            double t = flame_temperature_from_mixture_fraction(
                z, z_st, tu, t_st, tf);
            printf("  %-10.1f %-10.1f %-10.4f %-10.0f\n",
                   x * 1000.0, r * 1000.0, z, t);
        }
    }

    /* Compare with empirical correlation: L_f ~ Q * (Z_st) */
    printf("\nEmpirical comparison:\n");
    double vol_flow = M_PI * flame.r_inner * flame.r_inner * flame.v_fuel;
    printf("  Volumetric flow rate = %.2e m3/s\n", vol_flow);
    printf("  L_f / (Q/D) = %.2f\n",
           flame.flame_height * flame.d_coeff / vol_flow / M_PI);

    printf("\n=== Analysis Complete ===\n");
    return 0;
}
