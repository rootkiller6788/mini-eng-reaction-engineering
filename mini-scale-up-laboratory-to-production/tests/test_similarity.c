/**
 * @file test_similarity.c
 * @brief Tests for similarity analysis and core scale-up functions
 *
 * Covers: geometric similarity, kinematic similarity, dynamic similarity,
 * thermal similarity, chemical similarity, and dimensionless groups.
 */

#include "scale_up_core.h"
#include "similarity_analysis.h"
#include "scale_up_rules.h"
#include "dimensionless_groups.h"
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
static void test_reactor_geometry_lab_default(void)
{
    ReactorGeometry g = reactor_geometry_lab_default(0.01); /* 10 L */
    TEST_ASSERT(g.tank_diameter > 0.0, "tank_diameter must be positive");
    TEST_ASSERT(g.tank_height > g.tank_diameter, "H > D for standard tank");
    TEST_ASSERT(g.impeller_diameter < g.tank_diameter, "d < D");
    TEST_ASSERT(g.n_baffles == 4, "standard 4 baffles");
    TEST_ASSERT(g.n_impellers == 1, "default single impeller");

    double vol = reactor_volume(&g);
    TEST_ASSERT(fabs(vol - 0.01) < 0.001, "10L lab volume check");
    TEST_PASS();
}

static void test_reactor_geometry_scale(void)
{
    ReactorGeometry lab = reactor_geometry_lab_default(0.01);
    ReactorGeometry prod = reactor_geometry_scale(&lab, 10.0);

    TEST_ASSERT(fabs(prod.tank_diameter - lab.tank_diameter * 10.0) < 1e-6,
                "diameter scales linearly");
    TEST_ASSERT(fabs(prod.impeller_diameter - lab.impeller_diameter * 10.0) < 1e-6,
                "impeller scales linearly");
    TEST_ASSERT(prod.n_baffles == lab.n_baffles,
                "baffle count preserved");

    double v_lab = reactor_volume(&lab);
    double v_prod = reactor_volume(&prod);
    double ratio = v_prod / v_lab;
    TEST_ASSERT(fabs(ratio - 1000.0) < 1.0,
                "volume scales as lambda^3 = 1000x");
    TEST_PASS();
}

static void test_reactor_area_to_volume(void)
{
    ReactorGeometry g = reactor_geometry_lab_default(0.01);
    double av = reactor_area_to_volume(&g);
    TEST_ASSERT(av > 0.0, "A/V must be positive");

    ReactorGeometry g_big = reactor_geometry_scale(&g, 10.0);
    double av_big = reactor_area_to_volume(&g_big);
    TEST_ASSERT(av_big < av, "A/V decreases at larger scale");
    TEST_PASS();
}

static void test_scale_up_ratio(void)
{
    double lambda = scale_up_ratio_from_volume(0.01, 10.0);
    TEST_ASSERT(fabs(lambda - 10.0) < 0.01,
                "1000x volume => lambda=10");
    TEST_ASSERT(fabs(scale_up_ratio_from_volume(1.0, 8.0) - 2.0) < 0.01,
                "8x volume => lambda=2");
    TEST_PASS();
}

static void test_scale_up_steps_required(void)
{
    int n = scale_up_steps_required(0.001, 10.0, 100.0);
    TEST_ASSERT(n >= 2, "lab 1L to 10000L needs at least 2 steps at 100x ratio");

    n = scale_up_steps_required(0.01, 0.10, 100.0);
    TEST_ASSERT(n == 1, "10x volume in one step");
    TEST_PASS();
}

static void test_geometric_similarity_deviation(void)
{
    ReactorGeometry a = reactor_geometry_lab_default(0.01);
    ReactorGeometry b = reactor_geometry_scale(&a, 5.0);

    double dev = geometric_similarity_deviation(&a, &b);
    TEST_ASSERT(dev < 0.001, "perfect geometric similarity => deviation ~ 0");
    TEST_PASS();
}

static void test_reynolds_mixing(void)
{
    double re = compute_reynolds_mixing(1000.0, 0.001, 5.0, 0.1);
    TEST_ASSERT(re > 0.0, "Re must be positive");
    /* Re = 1000 * 5 * 0.01 / 0.001 = 50000 */
    double expected = 1000.0 * 5.0 * 0.1 * 0.1 / 0.001;
    TEST_ASSERT(fabs(re - expected) < 0.1, "Re computed correctly");
    TEST_ASSERT(fabs(re - 50000.0) < 100.0, "Re ≈ 50000 for typical lab");
    TEST_PASS();
}

static void test_classify_mixing_regime(void)
{
    TEST_ASSERT(classify_mixing_regime(5.0) == FLOW_REGIME_LAMINAR, "Re=5 => laminar");
    TEST_ASSERT(classify_mixing_regime(500.0) == FLOW_REGIME_TRANSITIONAL, "Re=500 => trans");
    TEST_ASSERT(classify_mixing_regime(50000.0) == FLOW_REGIME_FULLY_TURBULENT, "Re=50k => turb");
    TEST_PASS();
}

static void test_prandtl_number(void)
{
    double pr = compute_prandtl(4180.0, 0.001, 0.6);
    TEST_ASSERT(fabs(pr - 6.97) < 0.1, "Pr for water ~ 7");
    TEST_PASS();
}

static void test_nusselt_jacketed(void)
{
    double nu = compute_nusselt_jacketed_vessel(50000.0, 7.0, 0.001, 0.0012);
    TEST_ASSERT(nu > 100.0, "Nu should be substantial for turbulent flow");
    TEST_PASS();
}

static void test_dimensionless_groups_set(void)
{
    ReactorGeometry geom = reactor_geometry_lab_default(0.01);
    OperatingConditions cond;
    memset(&cond, 0, sizeof(cond));
    cond.fluid_density = 1000.0;
    cond.fluid_viscosity = 0.001;
    cond.impeller_speed = 5.0;
    cond.surface_tension = 0.072;
    cond.specific_heat = 4180.0;
    cond.thermal_conductivity = 0.6;
    cond.feed_flow_rate = 1.0e-5;

    MixingCharacteristics mix = compute_mixing_characteristics(&geom, &cond);

    DimensionlessGroupSet dgs = compute_dimensionless_groups(
        &geom, &cond, &mix, 1e-9, 1e-4, 500.0, 100.0);

    TEST_ASSERT(dgs.reynolds_mixing > 1000.0, "Re > 1000");
    TEST_ASSERT(dgs.power_number > 1.0, "Np meaningful");
    TEST_ASSERT(dgs.prandtl > 1.0, "Pr > 1");
    TEST_ASSERT(dgs.schmidt > 0.0, "Sc computed");
    TEST_PASS();
}

static void test_similarity_report_null_safety(void)
{
    /* All similarity functions should handle NULL gracefully */
    GeometricSimilarityReport geo = analyze_geometric_similarity(NULL, NULL);
    TEST_ASSERT(geo.level == GEOM_SIMILARITY_NONE, "NULL handling");

    KinematicSimilarityReport kin = analyze_kinematic_similarity(
        NULL, NULL, NULL, NULL);
    TEST_ASSERT(kin.result == DYN_SIMILARITY_FAILED, "NULL kin");
    TEST_PASS();
}

static void test_scale_up_state_init_validate(void)
{
    ReactorGeometry lab = reactor_geometry_lab_default(0.01);
    ScaleUpState state = scale_up_state_init(
        &lab, 10.0, SCALE_UP_CONSTANT_POWER_PER_VOLUME,
        REACTOR_TYPE_BATCH, SCALE_TRANSITION_LAB_TO_PRODUCTION);

    int err = scale_up_state_validate(&state);
    TEST_ASSERT(err == 0, "valid state returns 0");
    TEST_ASSERT(fabs(state.scale_ratio_diameter - 10.0) < 0.05,
                "1000x volume => lambda ~ 10");
    TEST_PASS();
}

int main(void)
{
    printf("=== Scale-Up Similarity & Core Tests ===\n");

    test_reactor_geometry_lab_default();
    test_reactor_geometry_scale();
    test_reactor_area_to_volume();
    test_scale_up_ratio();
    test_scale_up_steps_required();
    test_geometric_similarity_deviation();
    test_reynolds_mixing();
    test_classify_mixing_regime();
    test_prandtl_number();
    test_nusselt_jacketed();
    test_dimensionless_groups_set();
    test_similarity_report_null_safety();
    test_scale_up_state_init_validate();

    printf("\nAll tests PASSED.\n");
    return 0;
}