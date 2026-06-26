/**
 * @file scale_up_demo.c
 * @brief Interactive demonstration of scale-up rule comparison
 *
 * Shows the effect of different scale-up strategies on key
 * engineering parameters: impeller speed, power input, mixing
 * time, and heat transfer capacity as a function of scale.
 *
 * Knowledge: L5 Engineering Methods, L6 Engineering Problems
 */

#include "scale_up_core.h"
#include "scale_up_rules.h"
#include "similarity_analysis.h"
#include "dimensionless_groups.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void demo_strategy_comparison(void)
{
    printf("\n╔══════════════════════════════════════════════════════╗\n");
    printf("║  SCALE-UP STRATEGY COMPARISON DEMO                   ║\n");
    printf("╚══════════════════════════════════════════════════════╝\n\n");

    /* Lab scale: 1 L */
    ReactorGeometry lab = reactor_geometry_lab_default(0.001);
    double v_lab = reactor_volume(&lab);

    OperatingConditions lab_cond;
    memset(&lab_cond, 0, sizeof(lab_cond));
    lab_cond.fluid_density    = 1000.0;
    lab_cond.fluid_viscosity  = 0.001;
    lab_cond.impeller_speed   = 10.0;
    lab_cond.specific_heat    = 4180.0;
    lab_cond.thermal_conductivity = 0.6;
    lab_cond.surface_tension  = 0.072;

    MixingCharacteristics lab_mix = compute_mixing_characteristics(
        &lab, &lab_cond);

    printf("Lab scale: %.0f mL, Re=%.0f, P/V=%.0f W/m3, t_mix=%.3f s\n\n",
           v_lab * 1e6, lab_mix.reynolds_mixing,
           lab_mix.power_per_volume, lab_mix.mixing_time);

    printf("%-6s  %-25s  %10s %10s %10s %10s\n",
           "λ", "Strategy", "N[rps]", "P/V[W/m3]", "t_mix[s]", "Re[-]");
    printf("%-6s  %-25s  %10s %10s %10s %10s\n",
           "------", "-----------------------", "------", "------", "------", "------");

    /* Sweep over scale ratios */
    double lambdas[] = {1.0, 3.0, 10.0, 30.0, 100.0};
    ScaleUpStrategy strats[] = {
        SCALE_UP_CONSTANT_POWER_PER_VOLUME,
        SCALE_UP_CONSTANT_TIP_SPEED,
        SCALE_UP_CONSTANT_MIXING_TIME
    };
    const char *strat_names[] = {"P/V=const", "u_tip=const", "t_mix=const"};

    for (int si = 0; si < 3; si++) {
        for (int li = 0; li < 5; li++) {
            double lambda = lambdas[li];
            if (lambda < 1.01) {
                /* lab scale itself */
                printf("%-6.0f  %-25s  %10.3f %10.0f %10.3f %10.0f\n",
                       lambda, strat_names[si],
                       lab_cond.impeller_speed,
                       lab_mix.power_per_volume,
                       lab_mix.mixing_time,
                       lab_mix.reynolds_mixing);
                continue;
            }

            double target_v = v_lab * lambda * lambda * lambda;
            ScaleUpState state = scale_up_state_init(
                &lab, target_v, strats[si], REACTOR_TYPE_BATCH,
                SCALE_TRANSITION_LAB_TO_PRODUCTION);
            ReactorGeometry prod_geom = state.production;
            OperatingConditions prod_cond = scale_up_operating_conditions(
                &lab_cond, &lab, &state);
            MixingCharacteristics prod_mix = compute_mixing_characteristics(
                &prod_geom, &prod_cond);

            printf("%-6.0f  %-25s  %10.3f %10.0f %10.3f %10.0f\n",
                   lambda, strat_names[si],
                   prod_cond.impeller_speed,
                   prod_mix.power_per_volume,
                   prod_mix.mixing_time,
                   prod_mix.reynolds_mixing);
        }
        printf("\n");
    }
}

static void demo_av_ratio_effect(void)
{
    printf("╔══════════════════════════════════════════════════════╗\n");
    printf("║  A/V RATIO: THE SCALE-UP BOTTLENECK                  ║\n");
    printf("╚══════════════════════════════════════════════════════╝\n\n");

    printf("%-8s  %10s  %12s  %12s  %15s\n",
           "Volume", "D [m]", "A [m2]", "A/V [1/m]", "Q_cool [kW]");
    printf("%-8s  %10s  %12s  %12s  %15s\n",
           "--------", "------", "------", "--------", "---------------");

    double volumes[] = {0.001, 0.01, 0.1, 1.0, 10.0, 100.0};

    for (int i = 0; i < 6; i++) {
        ReactorGeometry g = reactor_geometry_lab_default(volumes[i]);
        double v = reactor_volume(&g);
        double a = reactor_wetted_area(&g);
        double av = reactor_area_to_volume(&g);
        /* Cooling capacity at ΔT=30K, U=300 W/m2K */
        double q_cool = 300.0 * a * 30.0;

        printf("%-8.0fL  %10.3f  %12.3f  %12.2f  %15.1f\n",
               v * 1000.0, g.tank_diameter, a, av, q_cool / 1000.0);
    }

    printf("\nNote: While volume increases 100,000x, cooling capacity\n");
    printf("      increases only ~2,150x due to A/V decrease.\n");
}

static void demo_dimensionless_groups_table(void)
{
    printf("\n╔══════════════════════════════════════════════════════╗\n");
    printf("║  KEY DIMENSIONLESS GROUPS IN REACTOR SCALE-UP        ║\n");
    printf("╚══════════════════════════════════════════════════════╝\n\n");

    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Symbol", "Name", "Formula", "Scale-Up Relevance");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "------", "------------------", "-------------", "----------------------------");

    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Re", "Reynolds", "ρNd²/μ", "Flow regime (laminar/turbulent)");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Fr", "Froude", "N²d/g", "Surface vortex formation");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "We", "Weber", "ρN²d³/σ", "Bubble/drop breakup");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Np", "Power number", "P/ρN³d⁵", "Power draw prediction");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Da", "Damköhler", "t_mix/t_rxn", "Mixing vs reaction");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Pr", "Prandtl", "ν/α", "Heat transfer regime");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Sc", "Schmidt", "ν/D_AB", "Mass transfer regime");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Nu", "Nusselt", "hD/k", "Heat transfer coefficient");
    printf("%-8s  %-20s  %-15s  %-30s\n",
           "Sh", "Sherwood", "k_Ld/D_AB", "Mass transfer coefficient");
}

int main(void)
{
    printf("╔══════════════════════════════════════════════════════╗\n");
    printf("║  REACTOR SCALE-UP DEMONSTRATION                      ║\n");
    printf("║  mini-scale-up-laboratory-to-production               ║\n");
    printf("╚══════════════════════════════════════════════════════╝\n");

    demo_strategy_comparison();
    demo_av_ratio_effect();
    demo_dimensionless_groups_table();

    printf("\n Demonstration complete.\n");
    return 0;
}