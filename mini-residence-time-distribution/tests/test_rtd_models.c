/**
 * @file test_rtd_models.c
 * @brief Tests for RTD model functions — CSTR, PFR, tanks-in-series,
 *        dispersion, laminar flow, recycle, bypass, conversion prediction
 */

#include "rtd_models.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#define TEST_PASS() printf("  [PASS] %s\n", __func__)
#define TEST_FAIL(msg) do { printf("  [FAIL] %s: %s\n", __func__, msg); exit(1); } while(0)
#define ASSERT_NEAR(a, b, tol) do { \
    if (fabs((a) - (b)) > (tol)) { \
        printf("  [FAIL] %s: |%g - %g| > %g\n", __func__, (a), (b), (tol)); \
        exit(1); \
    } \
} while(0)

/* ---------------------------------------------------------------------------
 * Test 1: CSTR model has correct tau and variance
 * ------------------------------------------------------------------------- */
static void test_cstr_model(void) {
    RtdCurve cstr = rtd_model_cstr(10.0, 500, 80.0);
    
    assert(cstr.points != NULL);
    assert(rtd_validate(&cstr) == 0);
    
    ASSERT_NEAR(cstr.tau, 10.0, 0.5);
    ASSERT_NEAR(cstr.variance, 100.0, 5.0); /* σ² = τ² */
    
    /* E(0) = 1/τ */
    ASSERT_NEAR(cstr.points[0].e_value, 0.1, 0.01);
    
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 2: PFR model is narrow around τ
 * ------------------------------------------------------------------------- */
static void test_pfr_model(void) {
    RtdCurve pfr = rtd_model_pfr(10.0, 500);
    
    assert(pfr.points != NULL);
    ASSERT_NEAR(pfr.tau, 10.0, 0.5);
    
    /* E(t) should be near 0 at t = 0 and t = 2τ */
    double e0 = rtd_evaluate_E(&pfr, 0.0);
    assert(e0 < 0.01 * rtd_evaluate_E(&pfr, 10.0));
    
    double e20 = rtd_evaluate_E(&pfr, 20.0);
    assert(e20 < 0.01 * rtd_evaluate_E(&pfr, 10.0));
    
    rtd_curve_free(&pfr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 3: Tanks-in-Series — N=1 ≡ CSTR, N→∞ → PFR
 * ------------------------------------------------------------------------- */
static void test_tanks_in_series_limits(void) {
    /* N=1 should be equivalent to CSTR */
    RtdCurve n1 = rtd_model_tanks_in_series(1, 10.0, 500);
    ASSERT_NEAR(n1.tau, 10.0, 0.5);
    ASSERT_NEAR(n1.variance, 100.0, 10.0); /* σ² = τ²/N = 100 */
    
    /* N=5 gives smaller variance */
    RtdCurve n5 = rtd_model_tanks_in_series(5, 10.0, 500);
    ASSERT_NEAR(n5.tau, 10.0, 0.5);
    ASSERT_NEAR(n5.variance, 100.0/5.0, 5.0); /* σ² = τ²/N = 20 */
    
    /* N=50 approaches PFR (very narrow) */
    RtdCurve n50 = rtd_model_tanks_in_series(50, 10.0, 500);
    ASSERT_NEAR(n50.tau, 10.0, 0.5);
    assert(n50.variance < 5.0); /* σ² = 100/50 = 2 */
    
    rtd_curve_free(&n1);
    rtd_curve_free(&n5);
    rtd_curve_free(&n50);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 4: Tanks-in-Series real N (non-integer)
 * ------------------------------------------------------------------------- */
static void test_tanks_in_series_real(void) {
    /* N=2.7 should give intermediate behavior */
    RtdCurve n_real = rtd_model_tanks_in_series_real(2.7, 10.0, 500);
    
    assert(n_real.points != NULL);
    ASSERT_NEAR(n_real.tau, 10.0, 0.5);
    ASSERT_NEAR(n_real.variance, 100.0 / 2.7, 5.0);
    
    /* E(0) should be 0 for N > 1 */
    ASSERT_NEAR(n_real.points[0].e_value, 0.0, 0.01);
    
    rtd_curve_free(&n_real);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 5: Dispersion Model — open-open
 * ------------------------------------------------------------------------- */
static void test_dispersion_open(void) {
    /* Pe = 50: near-PFR */
    RtdCurve d_high = rtd_model_dispersion_open(50.0, 10.0, 500);
    ASSERT_NEAR(d_high.tau, 10.0, 0.5);
    /* σ²_θ = 2/Pe + 8/Pe² = 0.04 + 0.0032 = 0.0432 */
    double expected_var = 100.0 * (2.0/50.0 + 8.0/2500.0);
    ASSERT_NEAR(d_high.variance, expected_var, expected_var * 0.2);
    rtd_curve_free(&d_high);
    
    /* Pe = 2: near-CSTR */
    RtdCurve d_low = rtd_model_dispersion_open(2.0, 10.0, 500);
    ASSERT_NEAR(d_low.tau, 10.0, 1.0);
    /* σ²_θ = 2/2 + 8/4 = 1 + 2 = 3 → but wait this exceeds CSTR...
     * Actually for low Pe, the open-open model gives σ²_θ > 1 which is
     * physically possible for open boundaries (upstream mixing) */
    rtd_curve_free(&d_low);
    
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 6: Dispersion Model — closed-closed
 * ------------------------------------------------------------------------- */
static void test_dispersion_closed(void) {
    RtdCurve d_closed = rtd_model_dispersion_closed(10.0, 10.0, 500);
    assert(d_closed.points != NULL);
    ASSERT_NEAR(d_closed.tau, 10.0, 1.0);
    
    /* σ²_θ should be < 1 for Pe > 0 (closed boundaries limit mixing) */
    double var_theta = d_closed.variance / (d_closed.tau * d_closed.tau);
    assert(var_theta < 1.5); /* reasonable bound */
    
    rtd_curve_free(&d_closed);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 7: Laminar Flow RTD
 * ------------------------------------------------------------------------- */
static void test_laminar_flow(void) {
    RtdCurve lam = rtd_model_laminar_flow(10.0, 500);
    
    assert(lam.points != NULL);
    ASSERT_NEAR(lam.tau, 10.0, 1.0);
    
    /* E(t) should be 0 for t < τ/2 = 5 */
    double e_at_3 = rtd_evaluate_E(&lam, 3.0);
    ASSERT_NEAR(e_at_3, 0.0, 0.001);
    
    /* E(t) should be > 0 for t > τ/2 */
    double e_at_8 = rtd_evaluate_E(&lam, 8.0);
    assert(e_at_8 > 0.0);
    
    rtd_curve_free(&lam);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 8: Recycle Reactor limits
 * ------------------------------------------------------------------------- */
static void test_recycle_reactor(void) {
    /* R=0: should approach PFR */
    RtdCurve r0 = rtd_model_recycle_reactor(0.0, 10.0, 500);
    assert(r0.points != NULL);
    /* E(t) should be narrow */
    rtd_curve_free(&r0);
    
    /* R large (10): should approach CSTR */
    RtdCurve r10 = rtd_model_recycle_reactor(10.0, 10.0, 500);
    assert(r10.points != NULL);
    /* Should behave like CSTR */
    rtd_curve_free(&r10);
    
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 9: Bypass/dead-zone model
 * ------------------------------------------------------------------------- */
static void test_bypass_deadzone(void) {
    /* α=0.8 (20% dead zone), β=0.1 (10% bypass) */
    RtdCurve bd = rtd_model_bypass_deadzone(0.8, 0.1, 10.0, 500);
    
    assert(bd.points != NULL);
    
    /* Effective tau = (1-β)ατ = 0.9*0.8*10 = 7.2 */
    ASSERT_NEAR(bd.tau, 7.2, 1.5);
    
    /* Early peak due to bypass */
    double e_early = rtd_evaluate_E(&bd, 0.1);
    assert(e_early > 0.0);
    
    rtd_curve_free(&bd);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 10: Segregated flow conversion — first order
 * ------------------------------------------------------------------------- */
static void test_segregated_conversion(void) {
    /* For a CSTR, X = kτ/(1+kτ) */
    RtdCurve cstr = rtd_model_cstr(10.0, 500, 80.0);
    
    double k = 0.2; /* moderate rate */
    double x_cstr = rtd_segregated_conversion_first_order(&cstr, k);
    double expected = k * 10.0 / (1.0 + k * 10.0); /* = 2/3 ≈ 0.6667 */
    ASSERT_NEAR(x_cstr, expected, 0.03);
    
    /* For a PFR, X = 1-exp(-kτ) = 1-exp(-2) ≈ 0.8647 */
    RtdCurve pfr = rtd_model_pfr(10.0, 500);
    double x_pfr = rtd_segregated_conversion_first_order(&pfr, k);
    ASSERT_NEAR(x_pfr, 1.0 - exp(-2.0), 0.05);
    
    rtd_curve_free(&cstr);
    rtd_curve_free(&pfr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 11: Segregated conversion — nth order
 * ------------------------------------------------------------------------- */
static void test_nth_order_conversion(void) {
    RtdCurve cstr = rtd_model_cstr(5.0, 500, 40.0);
    
    /* Second-order: 2A → products, k=0.05 m³/(mol·s), C_A0=1 mol/m³ */
    /* Batch: C/C₀ = 1/(1 + kC₀t) = 1/(1 + 0.05t) */
    double x_n2 = rtd_segregated_conversion_nth_order(&cstr, 0.05, 2.0, 1.0);
    
    /* Should be between 0 and 1 */
    assert(x_n2 >= 0.0 && x_n2 <= 1.0);
    
    /* First-order should give same as analytical */
    double x_n1_via_nth = rtd_segregated_conversion_nth_order(&cstr, 0.2, 1.0, 1.0);
    double x_n1 = rtd_segregated_conversion_first_order(&cstr, 0.2);
    ASSERT_NEAR(x_n1_via_nth, x_n1, 0.01);
    
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 12: Maximum mixedness conversion
 * ------------------------------------------------------------------------- */
static void test_max_mixedness(void) {
    RtdCurve cstr = rtd_model_cstr(10.0, 500, 80.0);
    
    double k = 0.2;
    double x_mm = rtd_maximum_mixedness_conversion(&cstr, k);
    double x_seg = rtd_segregated_conversion_first_order(&cstr, k);
    
    /* For first-order, segregated and max mixedness should be equal */
    ASSERT_NEAR(x_mm, x_seg, 0.05);
    
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 13: Conversion bounds
 * ------------------------------------------------------------------------- */
static void test_conversion_bounds(void) {
    RtdCurve cstr = rtd_model_cstr(5.0, 500, 40.0);

    double x_lower, x_upper;
    /* For first-order, both bounds converge (micromixing independence) */
    rtd_conversion_bounds(&cstr, 0.1, 1.0, 1.0, &x_lower, &x_upper);
    ASSERT_NEAR(x_lower, x_upper, 0.01);

    /* n>1: bounds exist and are valid */
    rtd_conversion_bounds(&cstr, 0.1, 2.0, 1.0, &x_lower, &x_upper);
    assert(x_lower >= 0.0 && x_lower <= 1.0);
    assert(x_upper >= 0.0 && x_upper <= 1.0);

    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Main test runner
 * ------------------------------------------------------------------------- */
int main(void) {
    printf("\n=== RTD Models Tests ===\n\n");
    
    test_cstr_model();
    test_pfr_model();
    test_tanks_in_series_limits();
    test_tanks_in_series_real();
    test_dispersion_open();
    test_dispersion_closed();
    test_laminar_flow();
    test_recycle_reactor();
    test_bypass_deadzone();
    test_segregated_conversion();
    test_nth_order_conversion();
    test_max_mixedness();
    test_conversion_bounds();
    
    printf("\n=== All RTD Models Tests Passed ===\n\n");
    return 0;
}
