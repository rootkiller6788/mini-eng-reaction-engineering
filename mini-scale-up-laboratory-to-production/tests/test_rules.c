/**
 * @file test_rules.c
 * @brief Tests for scale-up rules, pilot plant, and regime analysis
 *
 * Covers: scale-up rule computation, mixing characteristics,
 * pilot plant design, regime analysis, heat transfer checks.
 */

#include "scale_up_core.h"
#include "scale_up_rules.h"
#include "pilot_plant_design.h"
#include "regime_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#define TEST_PASS() printf("  PASS: %s\n", __func__)
#define TEST_ASSERT(cond, msg) do { \
    if (!(cond)) { fprintf(stderr, "  FAIL: %s — %s\n", __func__, msg); \
                   exit(1); } \
} while(0)

/* ------------------------------------------------------------------ */
static void test_scale_up_rule_get(void)
{
    ScaleUpRule rule = scale_up_rule_get(SCALE_UP_CONSTANT_POWER_PER_VOLUME);
    TEST_ASSERT(fabs(rule.exponent_n - (-2.0/3.0)) < 0.01,
                "P/V rule exponent = -2/3");
    TEST_ASSERT(rule.is_recommended_for_single_phase == 1,
                "P/V recommended for single phase");

    rule = scale_up_rule_get(SCALE_UP_CONSTANT_TIP_SPEED);
    TEST_ASSERT(fabs(rule.exponent_n - (-1.0)) < 0.01,
                "Tip speed exponent = -1");

    rule = scale_up_rule_get(SCALE_UP_CONSTANT_REYNOLDS);
    TEST_ASSERT(fabs(rule.exponent_n - (-2.0)) < 0.01,
                "Re exponent = -2");

    rule = scale_up_rule_get(SCALE_UP_CONSTANT_MIXING_TIME);
    TEST_ASSERT(fabs(rule.exponent_n - 0.0) < 0.01,
                "t_mix exponent = 0");
    TEST_PASS();
}

static void test_compute_n_prod(void)
{
    double n_lab = 5.0, d_lab = 0.1, d_prod = 1.0;

    double n_prod = scale_up_compute_n_prod(n_lab, d_lab, d_prod,
        SCALE_UP_CONSTANT_POWER_PER_VOLUME);
    /* N_prod = 5 * (0.1/1.0)^(2/3) = 5 * 0.2154 = 1.077 */
    double expected = 5.0 * pow(0.1, 2.0/3.0);
    TEST_ASSERT(fabs(n_prod - expected) < 0.01, "P/V N_prod");

    n_prod = scale_up_compute_n_prod(n_lab, d_lab, d_prod,
        SCALE_UP_CONSTANT_TIP_SPEED);
    TEST_ASSERT(fabs(n_prod - 0.5) < 0.01, "Tip speed: N_prod = 5*0.1 = 0.5");
    TEST_PASS();
}

static void test_power_input(void)
{
    double P = compute_power_input(5.0, 1000.0, 5.0, 0.1);
    TEST_ASSERT(P > 0.0, "Power must be positive");
    /* P = 5 * 1000 * 125 * 1e-5 = 6.25 W */
    TEST_ASSERT(fabs(P - 6.25) < 0.1, "Power ~ 6.25W for lab scale");
    TEST_PASS();
}

static void test_mixing_time(void)
{
    double tm = compute_mixing_time_turbulent(0.3, 0.1, 5.0, 5.0);
    TEST_ASSERT(tm > 0.0 && tm < 60.0, "t_mix reasonable (1-30s)");

    double tm_lam = compute_mixing_time_laminar(0.5);
    TEST_ASSERT(fabs(tm_lam - 100.0) < 0.1, "t_mix_laminar = 50/0.5 = 100s");
    TEST_PASS();
}

static void test_kla_vant_riet(void)
{
    double kla = compute_kla_vant_riet(1000.0, 0.01);
    TEST_ASSERT(kla > 0.0, "kLa positive");
    /* kLa = 0.026 * 1000^0.4 * 0.01^0.5 = 0.026*15.85*0.1 = 0.0412 */
    double expected = 0.026 * pow(1000.0, 0.4) * pow(0.01, 0.5);
    TEST_ASSERT(fabs(kla - expected) < 0.001, "kLa correct");
    TEST_PASS();
}

static void test_kolmogorov_length(void)
{
    double eta = compute_kolmogorov_length(0.001, 1000.0, 1000.0);
    TEST_ASSERT(eta > 1e-6 && eta < 1e-3, "Kolmogorov scale 1-1000 um");
    TEST_PASS();
}

static void test_adiabatic_temp_rise(void)
{
    double deltaT = compute_adiabatic_temp_rise(-100000.0, 1000.0, 1000.0, 4180.0);
    TEST_ASSERT(fabs(deltaT - 23.92) < 0.1,
                "DeltaT_ad = 1e5*1000/(1000*4180) ~ 23.9K");
    TEST_PASS();
}

static void test_heat_transfer_coeff(void)
{
    double h = compute_heat_transfer_coeff_jacket(
        1000.0, 0.001, 4180.0, 0.6, 5.0, 0.1, 0.3, 0.0012);
    TEST_ASSERT(h > 100.0 && h < 5000.0,
                "h reasonable for jacketed vessel (100-5000 W/m2K)");
    TEST_PASS();
}

static void test_cooling_margin(void)
{
    double margin = scale_up_cooling_margin(1000.0, 1000.0, 300.0, 50.0, 20.0);
    /* Q_gen = 1000 * 1000 = 1e6 W, Q_rem = 300*50*20 = 300000 W */
    /* margin = 0.3: insufficient! */
    TEST_ASSERT(margin < 1.0, "cooling insufficient at 1000x volume");
    TEST_PASS();
}

static void test_mixing_characteristics(void)
{
    ReactorGeometry geom = reactor_geometry_lab_default(0.01);
    OperatingConditions cond;
    memset(&cond, 0, sizeof(cond));
    cond.fluid_density = 1000.0;
    cond.fluid_viscosity = 0.001;
    cond.impeller_speed = 5.0;

    MixingCharacteristics mc = compute_mixing_characteristics(&geom, &cond);
    TEST_ASSERT(mc.reynolds_mixing > 10000.0, "lab scale is turbulent");
    TEST_ASSERT(mc.power_number > 1.0, "power number meaningful");
    TEST_ASSERT(mc.mixing_time > 0.0, "mixing time computed");
    TEST_ASSERT(mc.kolmogorov_length > 0.0, "kolmogorov scale computed");
    TEST_PASS();
}

static void test_pilot_plant_design_geometric_mean(void)
{
    ReactorGeometry lab = reactor_geometry_lab_default(0.01);
    PilotPlantDesign pilot = pilot_plant_design_geometric_mean(&lab, 10.0, 100.0);

    TEST_ASSERT(pilot.volume > 0.01 && pilot.volume < 10.0,
                "pilot volume between lab and production");
    double v_lab = reactor_volume(&lab);
    TEST_ASSERT(pilot.volume > v_lab, "pilot > lab");
    TEST_ASSERT(pilot.volume_ratio_to_prod > 1.0,
                "production/pilot > 1");
    TEST_PASS();
}

static void test_pilot_plant_intermediate_volumes(void)
{
    double *vols = pilot_plant_optimal_intermediate_volumes(0.01, 100.0, 2);
    TEST_ASSERT(vols != NULL, "volumes allocated");
    TEST_ASSERT(vols[0] > 0.01, "first intermediate > lab");
    TEST_ASSERT(vols[1] > vols[0], "volumes monotonically increasing");
    TEST_ASSERT(vols[1] < 100.0, "last intermediate < production");
    free(vols);
    TEST_PASS();
}

static void test_estimate_reactor_cost(void)
{
    double cost = estimate_reactor_cost(0.01, 50000.0, 10.0, 0.6);
    /* cost = 50000 * (10/0.01)^0.6 = 50000 * 1000^0.6 = 50000 * 63.1 */
    double expected = 50000.0 * pow(1000.0, 0.6);
    TEST_ASSERT(fabs(cost - expected) < 0.01, "six-tenths rule");
    TEST_PASS();
}

static void test_regime_analysis(void)
{
    ReactionKinetics rxn;
    memset(&rxn, 0, sizeof(rxn));
    rxn.rate_constant = 0.01;
    rxn.reaction_order = 1.0;
    rxn.feed_concentration = 1000.0;

    ReactorGeometry geom = reactor_geometry_lab_default(0.01);
    OperatingConditions cond;
    memset(&cond, 0, sizeof(cond));
    cond.fluid_density = 1000.0;
    cond.fluid_viscosity = 0.001;
    cond.impeller_speed = 5.0;
    cond.specific_heat = 4180.0;

    MixingCharacteristics mix = compute_mixing_characteristics(&geom, &cond);

    RegimeMap map = analyze_regime(&rxn, &mix, NULL, NULL, &geom);
    TEST_ASSERT(map.reaction_time_scale > 0.0, "reaction time computed");
    TEST_ASSERT(map.mixing_time_scale > 0.0, "mixing time computed");
    /* t_rxn = 1/0.01 = 100s, t_mix ~ seconds */
    TEST_ASSERT(map.reaction_time_scale > map.mixing_time_scale,
                "kinetics slower than mixing at lab scale => kinetics controlled");
    TEST_PASS();
}

static void test_regime_transition_prediction(void)
{
    /* Lab: kinetics controlled (Da < 1) */
    RegimeMap lab_map, prod_map;
    memset(&lab_map, 0, sizeof(lab_map));
    memset(&prod_map, 0, sizeof(prod_map));
    lab_map.dominant_regime = REGIME_KINETICS_CONTROLLED;
    prod_map.dominant_regime = REGIME_HEAT_TRANSFER_CONTROLLED;

    ReactorGeometry lab_geom = reactor_geometry_lab_default(0.01);
    ReactorGeometry prod_geom = reactor_geometry_scale(&lab_geom, 10.0);

    RegimeTransition trans = predict_regime_transition(
        &lab_map, &prod_map, &lab_geom, &prod_geom);
    TEST_ASSERT(trans.will_regime_shift == 1, "regime shift detected");
    TEST_ASSERT(trans.severity > 0.5, "shift is severe");
    TEST_PASS();
}

static void test_thermal_runaway_check(void)
{
    int risk = check_thermal_runaway_risk(50000.0, 80000.0, 300.0, 10.0, 350.0);
    TEST_ASSERT(risk == 2, "high risk: large heat gen, small area");
    TEST_PASS();
}

static void test_regime_recommend_strategy(void)
{
    RegimeMap map;
    memset(&map, 0, sizeof(map));
    map.dominant_regime = REGIME_MASS_TRANSFER_CONTROLLED;

    ScaleUpStrategy strat = regime_recommend_strategy(&map, NULL);
    TEST_ASSERT(strat == SCALE_UP_CONSTANT_KLA,
                "mass transfer limited => constant kLa");
    TEST_PASS();
}

int main(void)
{
    printf("=== Scale-Up Rules & Regime Tests ===\n");

    test_scale_up_rule_get();
    test_compute_n_prod();
    test_power_input();
    test_mixing_time();
    test_kla_vant_riet();
    test_kolmogorov_length();
    test_adiabatic_temp_rise();
    test_heat_transfer_coeff();
    test_cooling_margin();
    test_mixing_characteristics();
    test_pilot_plant_design_geometric_mean();
    test_pilot_plant_intermediate_volumes();
    test_estimate_reactor_cost();
    test_regime_analysis();
    test_regime_transition_prediction();
    test_thermal_runaway_check();
    test_regime_recommend_strategy();

    printf("\nAll tests PASSED.\n");
    return 0;
}