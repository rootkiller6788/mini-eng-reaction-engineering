/**
 * @file example_batch_scaleup.c
 * @brief End-to-end example: Scale-up of a batch exothermic reaction
 *
 * Demonstrates the full scale-up workflow for an exothermic batch
 * reactor from 10 L laboratory to 10,000 L production.
 *
 * Key learning: heat removal is the limiting factor at scale
 * due to the A/V ratio decreasing by a factor of ~10.
 *
 * Knowledge: L6 Engineering Problems, L7 Applications
 *
 * References:
 *   - Levenspiel, O. (1999) Ch. 11: "Heat Effects"
 *   - Stoessel, F. (2008) "Thermal Safety of Chemical Processes"
 */

#include "scale_up_core.h"
#include "similarity_analysis.h"
#include "scale_up_rules.h"
#include "pilot_plant_design.h"
#include "regime_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void)
{
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║  BATCH REACTOR SCALE-UP: 10 L → 10,000 L                ║\n");
    printf("║  Exothermic n-th order reaction                         ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n\n");

    /* ================================================================
     * Step 1: Define laboratory scale (10 L)
     * ================================================================ */
    printf("── Step 1: Laboratory Scale Definition ──\n");

    ReactorGeometry lab_geom = reactor_geometry_lab_default(0.01);
    double v_lab = reactor_volume(&lab_geom);

    OperatingConditions lab_cond;
    memset(&lab_cond, 0, sizeof(lab_cond));
    lab_cond.temperature      = 353.15;  /* 80°C */
    lab_cond.pressure         = 101325.0;
    lab_cond.impeller_speed   = 8.33;    /* 500 rpm */
    lab_cond.fluid_density    = 1050.0;
    lab_cond.fluid_viscosity  = 0.0008;
    lab_cond.specific_heat    = 3800.0;
    lab_cond.thermal_conductivity = 0.55;
    lab_cond.surface_tension  = 0.068;

    printf("  Lab volume:        %.1f L\n", v_lab * 1000.0);
    printf("  Tank diameter:     %.3f m\n", lab_geom.tank_diameter);
    printf("  Impeller diameter: %.3f m\n", lab_geom.impeller_diameter);

    /* Lab mixing characteristics */
    MixingCharacteristics lab_mix = compute_mixing_characteristics(
        &lab_geom, &lab_cond);
    printf("  Re_mixing:         %.0f\n", lab_mix.reynolds_mixing);
    printf("  Power input:       %.1f W\n", lab_mix.power_input);
    printf("  P/V:               %.0f W/m^3\n", lab_mix.power_per_volume);
    printf("  Mixing time:       %.2f s\n", lab_mix.mixing_time);
    printf("  A/V ratio:         %.1f 1/m\n", reactor_area_to_volume(&lab_geom));

    /* ================================================================
     * Step 2: Select scale-up strategy
     * ================================================================ */
    printf("\n── Step 2: Strategy Selection ──\n");

    /* Reaction kinetics */
    ReactionKinetics rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.rate_constant      = 0.002;    /* 1/s, first-order */
    rxn.activation_energy  = 85000.0;  /* 85 kJ/mol */
    rxn.reaction_order     = 1.0;
    rxn.heat_of_reaction   = -180000.0; /* -180 kJ/mol (exothermic) */
    rxn.feed_concentration = 2500.0;    /* mol/m^3 */
    rxn.desired_conversion = 0.95;

    double t_rxn = characteristic_reaction_time(
        rxn.rate_constant, rxn.feed_concentration, rxn.reaction_order);
    printf("  Reaction time t_rxn:   %.1f s\n", t_rxn);
    printf("  Mixing time t_mix:     %.1f s\n", lab_mix.mixing_time);
    printf("  Da (mixing/rxn):       %.3f\n",
           lab_mix.mixing_time / t_rxn);

    /* Regime analysis */
    RegimeMap lab_regime = analyze_regime(&rxn, &lab_mix, NULL, NULL, &lab_geom);
    regime_map_print(&lab_regime, stdout);

    /* ================================================================
     * Step 3: Apply scale-up rules
     * ================================================================ */
    printf("\n── Step 3: Scale-Up Rule Comparison ──\n");

    double target_volume = 10.0; /* 10,000 L */
    double lambda = scale_up_ratio_from_volume(v_lab, target_volume);
    printf("  Scale ratio λ:          %.1f\n", lambda);
    printf("  Volume ratio:            %.0f\n", target_volume / v_lab);

    ReactorGeometry prod_geom = reactor_geometry_scale(&lab_geom, lambda);
    double a_v_lab  = reactor_area_to_volume(&lab_geom);
    double a_v_prod = reactor_area_to_volume(&prod_geom);
    printf("  A/V lab:                %.1f 1/m\n", a_v_lab);
    printf("  A/V production:         %.1f 1/m\n", a_v_prod);
    printf("  A/V ratio decrease:     %.1fx\n", a_v_lab / a_v_prod);

    /* Compare different scale-up rules */
    printf("\n  %-25s %12s %12s %12s\n",
           "Strategy", "N_prod[rps]", "P/V[W/m3]", "t_mix[s]");
    printf("  %-25s %12s %12s %12s\n",
           "----------------------", "-----------", "-----------", "-----------");

    ScaleUpStrategy strategies[] = {
        SCALE_UP_CONSTANT_POWER_PER_VOLUME,
        SCALE_UP_CONSTANT_TIP_SPEED,
        SCALE_UP_CONSTANT_REYNOLDS,
        SCALE_UP_CONSTANT_MIXING_TIME,
        SCALE_UP_CONSTANT_SHEAR
    };
    int n_strat = sizeof(strategies) / sizeof(strategies[0]);

    for (int i = 0; i < n_strat; i++) {
        ScaleUpState state = scale_up_state_init(
            &lab_geom, target_volume, strategies[i],
            REACTOR_TYPE_BATCH, SCALE_TRANSITION_LAB_TO_PRODUCTION);

        OperatingConditions prod_cond = scale_up_operating_conditions(
            &lab_cond, &lab_geom, &state);

        MixingCharacteristics prod_mix = compute_mixing_characteristics(
            &prod_geom, &prod_cond);

        printf("  %-25s %12.3f %12.0f %12.2f\n",
               scale_up_strategy_name(strategies[i]),
               prod_cond.impeller_speed,
               prod_mix.power_per_volume,
               prod_mix.mixing_time);
    }

    /* ================================================================
     * Step 4: Heat transfer check
     * ================================================================ */
    printf("\n── Step 4: Heat Transfer Capacity Check ──\n");

    /* Heat generation at lab scale */
    double q_gen_lab = fabs(rxn.heat_of_reaction) * rxn.rate_constant *
                       rxn.feed_concentration * v_lab;
    printf("  Heat gen at lab:       %.0f W\n", q_gen_lab);

    /* Heat generation at production scale */
    double q_gen_prod = q_gen_lab * (target_volume / v_lab);
    printf("  Heat gen at prod:      %.0f W (%.1f kW)\n",
           q_gen_prod, q_gen_prod/1000.0);

    /* Available heat transfer at production */
    /* Estimate U from lab conditions using constant P/V N_prod */
    ScaleUpState pv_state = scale_up_state_init(
        &lab_geom, target_volume, SCALE_UP_CONSTANT_POWER_PER_VOLUME,
        REACTOR_TYPE_BATCH, SCALE_TRANSITION_LAB_TO_PRODUCTION);
    OperatingConditions pv_cond = scale_up_operating_conditions(
        &lab_cond, &lab_geom, &pv_state);

    double u_prod = compute_heat_transfer_coeff_jacket(
        pv_cond.fluid_density, pv_cond.fluid_viscosity,
        pv_cond.specific_heat, pv_cond.thermal_conductivity,
        pv_cond.impeller_speed, prod_geom.impeller_diameter,
        prod_geom.tank_diameter, pv_cond.fluid_viscosity * 1.2);

    double a_prod = reactor_wetted_area(&prod_geom);
    double delta_t_cooling = lab_cond.temperature - 293.15; /* 20°C cooling */

    printf("  U at production:       %.0f W/(m^2·K)\n", u_prod);
    printf("  A at production:       %.1f m^2\n", a_prod);
    printf("  UA at production:      %.0f W/K\n", u_prod * a_prod);

    double q_rem_prod = u_prod * a_prod * delta_t_cooling;
    printf("  Heat removal capacity: %.0f W (%.1f kW)\n",
           q_rem_prod, q_rem_prod/1000.0);
    printf("  Cooling margin:        %.2f\n", q_rem_prod / q_gen_prod);

    /* Semenov safety check */
    double a_req = required_heat_transfer_area(q_gen_prod, u_prod,
                                                delta_t_cooling, 0.5);
    printf("  Required area:         %.1f m^2\n", a_req);
    printf("  Available area:        %.1f m^2\n", a_prod);
    if (a_prod >= a_req) {
        printf("  ✓ Heat transfer adequate\n");
    } else {
        printf("  ✗ HEAT TRANSFER INADEQUATE — need coil or external loop!\n");
    }

    int runaway = check_thermal_runaway_risk(q_gen_prod, rxn.activation_energy,
                                              u_prod, a_prod, lab_cond.temperature);
    printf("  Runaway risk:          %s\n",
           runaway == 0 ? "Safe" : runaway == 1 ? "Marginal" : "DANGER");

    /* ================================================================
     * Step 5: Regime shift prediction
     * ================================================================ */
    printf("\n── Step 5: Regime Shift Prediction ──\n");

    MixingCharacteristics prod_mix_pv = compute_mixing_characteristics(
        &prod_geom, &pv_cond);

    /* Production heat transfer parameters */
    HeatTransferScale prod_ht;
    memset(&prod_ht, 0, sizeof(prod_ht));
    prod_ht.heat_transfer_coeff = u_prod;
    prod_ht.heat_transfer_area  = a_prod;
    prod_ht.heat_transfer_capacity = u_prod * a_prod;
    prod_ht.heat_generation_rate = q_gen_prod;

    RegimeMap prod_regime = analyze_regime(&rxn, &prod_mix_pv,
                                            NULL, &prod_ht, &prod_geom);
    regime_map_print(&prod_regime, stdout);

    RegimeTransition trans = predict_regime_transition(
        &lab_regime, &prod_regime, &lab_geom, &prod_geom);
    regime_transition_print(&trans, stdout);

    ScaleUpStrategy recommended = regime_recommend_strategy(
        &lab_regime, &trans);
    printf("  Recommended strategy:  %s\n",
           scale_up_strategy_name(recommended));

    /* ================================================================
     * Step 6: Pilot plant recommendation
     * ================================================================ */
    printf("\n── Step 6: Pilot Plant Recommendation ──\n");

    int n_steps = scale_up_steps_required(v_lab, target_volume, 100.0);
    printf("  Scale-up steps needed: %d\n", n_steps);

    PilotPlantDesign pilot = pilot_plant_design_geometric_mean(
        &lab_geom, target_volume, 100.0);
    pilot_plant_design_print(&pilot, stdout);

    /* Simulate pilot validation */
    PilotPlantDataPoint lab_data[3];
    PilotPlantDataPoint pilot_data[3];
    for (int i = 0; i < 3; i++) {
        lab_data[i].conversion  = 0.93 + 0.01 * i;
        lab_data[i].selectivity = 0.88;
        lab_data[i].yield       = lab_data[i].conversion * lab_data[i].selectivity;
        pilot_data[i].conversion  = 0.91 + 0.01 * i;
        pilot_data[i].selectivity = 0.86;
        pilot_data[i].yield = pilot_data[i].conversion * pilot_data[i].selectivity;
    }

    ScaleUpValidation val = validate_scale_up(lab_data, 3, pilot_data, 3, 0.05);
    printf("  Pilot validation:      %s\n",
           val.is_validated ? "PASSED" : "FAILED");
    printf("  Confidence score:      %.2f\n", val.confidence_score);

    /* ================================================================
     * Summary
     * ================================================================ */
    printf("\n╔══════════════════════════════════════════════════════════╗\n");
    printf("║  SCALE-UP SUMMARY                                       ║\n");
    printf("╠══════════════════════════════════════════════════════════╣\n");
    printf("║  Lab: 10 L → Production: 10,000 L (λ = %.0f)             ║\n", lambda);
    printf("║  Strategy: %-42s ║\n", scale_up_strategy_name(recommended));
    printf("║  A/V decrease: %.0fx — HEAT TRANSFER IS CRITICAL         ║\n",
           a_v_lab / a_v_prod);
    printf("║  %s                       ║\n", trans.recommendation);
    printf("╚══════════════════════════════════════════════════════════╝\n");

    return 0;
}