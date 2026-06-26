/**
 * @file example_cstr_scaleup.c
 * @brief End-to-end example: Scale-up of a continuous stirred tank reactor
 *
 * Demonstrates CSTR scale-up with residence time distribution considerations.
 * Unlike batch reactors, CSTRs have continuous flow, and the RTD affects
 * conversion. At scale, bypassing and dead zones can emerge.
 *
 * Knowledge: L6 Engineering Problems, L7 Applications
 */

#include "scale_up_core.h"
#include "scale_up_rules.h"
#include "similarity_analysis.h"
#include "dimensionless_groups.h"
#include "regime_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void)
{
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║  CSTR SCALE-UP: 1 L Lab → 1,000 L Production            ║\n");
    printf("║  First-order reaction with Da analysis                  ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n\n");

    /* Lab scale: 1 L CSTR */
    ReactorGeometry lab_geom = reactor_geometry_lab_default(0.001);
    double v_lab = reactor_volume(&lab_geom);

    OperatingConditions lab_cond;
    memset(&lab_cond, 0, sizeof(lab_cond));
    lab_cond.temperature      = 323.15;
    lab_cond.impeller_speed   = 10.0;    /* 600 rpm */
    lab_cond.fluid_density    = 1000.0;
    lab_cond.fluid_viscosity  = 0.001;
    lab_cond.specific_heat    = 4180.0;
    lab_cond.thermal_conductivity = 0.6;
    lab_cond.feed_flow_rate   = 1.67e-7; /* τ = V/Q = 0.001/1.67e-7 = 6000s */
    lab_cond.surface_tension  = 0.072;

    double tau_lab = v_lab / lab_cond.feed_flow_rate;
    printf("Lab CSTR: V=%.0f mL, τ=%.0f s (%.1f min)\n",
           v_lab * 1e6, tau_lab, tau_lab/60.0);

    /* Reaction: first-order, k = 0.001 s⁻¹, Da_I = kτ/(1+kτ) */
    double k = 0.0005;
    double conv_lab = k * tau_lab / (1.0 + k * tau_lab);
    printf("Lab conversion X = %.3f (%.1f%%)\n", conv_lab, conv_lab * 100.0);

    /* Scale to 1000 L, keeping same space time */
    double target_v = 1.0;
    double lambda = scale_up_ratio_from_volume(v_lab, target_v);

    ReactorGeometry prod_geom = reactor_geometry_scale(&lab_geom, lambda);

    /* Compare scale-up strategies for CSTR */
    printf("\n── Strategy Comparison for CSTR Scale-Up ──\n");
    printf("%-25s %10s %10s %10s %10s\n",
           "Strategy", "N[rps]", "Re[-]", "P/V[W/m3]", "t_mix[s]");
    printf("%-25s %10s %10s %10s %10s\n",
           "--------------------", "------", "------", "--------", "--------");

    ScaleUpStrategy strats[] = {SCALE_UP_CONSTANT_POWER_PER_VOLUME,
                                 SCALE_UP_CONSTANT_TIP_SPEED,
                                 SCALE_UP_CONSTANT_MIXING_TIME};
    for (int i = 0; i < 3; i++) {
        ScaleUpState state = scale_up_state_init(&lab_geom, target_v, strats[i],
            REACTOR_TYPE_CSTR, SCALE_TRANSITION_LAB_TO_PILOT);
        OperatingConditions pcond = scale_up_operating_conditions(
            &lab_cond, &lab_geom, &state);
        MixingCharacteristics pmix = compute_mixing_characteristics(
            &prod_geom, &pcond);
        printf("%-25s %10.3f %10.0f %10.0f %10.2f\n",
               scale_up_strategy_name(strats[i]),
               pcond.impeller_speed,
               pmix.reynolds_mixing,
               pmix.power_per_volume,
               pmix.mixing_time);
    }

    /* CSTR RTD effect: at scale, mixing may deviate from ideal CSTR */
    printf("\n── CSTR Performance at Scale ──\n");
    ScaleUpState pv_state = scale_up_state_init(&lab_geom, target_v,
        SCALE_UP_CONSTANT_POWER_PER_VOLUME, REACTOR_TYPE_CSTR,
        SCALE_TRANSITION_LAB_TO_PILOT);
    OperatingConditions pv_cond = scale_up_operating_conditions(
        &lab_cond, &lab_geom, &pv_state);
    MixingCharacteristics prod_mix = compute_mixing_characteristics(
        &prod_geom, &pv_cond);

    /* New space time at production (same as lab) */
    pv_cond.feed_flow_rate = target_v / tau_lab;
    double tau_prod = target_v / pv_cond.feed_flow_rate;
    printf("Production τ = %.0f s (same as lab)\n", tau_prod);

    /* Damkoehler analysis */
    double t_rxn = 1.0 / k;
    double da_prod = prod_mix.mixing_time / t_rxn;
    printf("Da (mixing) = %.4f (%.3f at lab)\n", da_prod,
           (10.0 / k) /* approximate lab t_mix */ / t_rxn);

    /* Conversion with mixing imperfection:
       For Da > 0.01, mixing affects conversion.
       Effective conversion: X_eff = X_ideal / (1 + Da) approximation */
    double conv_ideal = k * tau_prod / (1.0 + k * tau_prod);
    double conv_eff = conv_ideal / (1.0 + da_prod);
    printf("Conversion ideal:  %.4f\n", conv_ideal);
    printf("Conversion w/ mix: %.4f\n", conv_eff);
    printf("Mixing penalty:    %.1f%%\n",
           (conv_ideal - conv_eff) / conv_ideal * 100.0);

    /* Geometric similarity check */
    GeometricSimilarityReport geo = analyze_geometric_similarity(
        &lab_geom, &prod_geom);
    printf("\nGeometric similarity RMS deviation: %.4f\n",
           geo.rms_total_deviation);
    printf("Geometric similarity level: %s\n",
           geo.level == GEOM_SIMILARITY_PERFECT ? "PERFECT" :
           geo.level == GEOM_SIMILARITY_GOOD ? "GOOD" : "NEEDS REVIEW");

    printf("\n╔══════════════════════════════════════════════════════════╗\n");
    printf("║  CSTR SCALE-UP COMPLETE                                  ║\n");
    printf("║  λ = %.0f, Da change: %.1fx                               ║\n",
           lambda, da_prod / (10.0 / k / t_rxn));
    printf("╚══════════════════════════════════════════════════════════╝\n");

    return 0;
}