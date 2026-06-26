/**
 * @file test_rtd_core.c
 * @brief Tests for core RTD functions — construction, normalization, moments
 *
 * Tests verify mathematical properties:
 *   - E(t) ≥ 0 for all t
 *   - ∫₀∞ E(t) dt = 1 (normalization)
 *   - F(t) monotonically increasing
 *   - τ computed accurately
 *   - σ² computed accurately
 */

#include "rtd_core.h"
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
 * Test 1: CSTR RTD has correct analytical properties
 *
 * For ideal CSTR with τ=10:
 *   E(0) = 1/τ = 0.1
 *   F(t) = 1 - exp(-t/τ)
 *   F(τ) = 1 - exp(-1) ≈ 0.6321
 *   σ² = τ² = 100
 *   σ²_θ = 1
 * ------------------------------------------------------------------------- */
static void test_cstr_analytical_properties(void) {
    /* Build manual CSTR E(t) = (1/10)*exp(-t/10) */
    size_t n = 1000;
    double *times = (double*)malloc(n * sizeof(double));
    double *e_vals = (double*)malloc(n * sizeof(double));
    assert(times != NULL && e_vals != NULL);
    
    double t_max = 80.0; /* 8τ */
    double dt = t_max / (double)(n - 1);
    
    for (size_t i = 0; i < n; i++) {
        times[i] = (double)i * dt;
        e_vals[i] = 0.1 * exp(-times[i] / 10.0);
    }
    
    RtdCurve curve = rtd_curve_create(times, e_vals, n);
    
    /* Check data integrity */
    assert(rtd_validate(&curve) == 0);
    
    /* Check normalization: area ≈ 1 */
    double area = 0.0;
    for (size_t i = 0; i < curve.n_points - 1; i++) {
        area += 0.5 * (curve.points[i].e_value + curve.points[i+1].e_value) *
                (curve.points[i+1].time - curve.points[i].time);
    }
    ASSERT_NEAR(area, 1.0, 0.05);
    
    /* Check F(τ) = 1 - exp(-1) */
    double f_tau = rtd_evaluate_F(&curve, 10.0);
    ASSERT_NEAR(f_tau, 1.0 - exp(-1.0), 0.02);
    
    /* Check F(t) monotonic */
    int monotonic = 1;
    for (size_t i = 1; i < curve.n_points; i++) {
        if (curve.points[i].f_value < curve.points[i-1].f_value - 1e-12) {
            monotonic = 0;
            break;
        }
    }
    if (!monotonic) TEST_FAIL("F(t) not monotonic");
    
    /* Check τ ≈ 10 */
    ASSERT_NEAR(curve.tau, 10.0, 0.5);
    
    /* Check σ² ≈ 100 */
    ASSERT_NEAR(curve.variance, 100.0, 5.0);
    
    /* Check E(t) ≥ 0 */
    for (size_t i = 0; i < curve.n_points; i++) {
        assert(curve.points[i].e_value >= -1e-15);
    }
    
    /* Check median ≈ τ·ln(2) = 6.9315 */
    double median = rtd_median_time(&curve);
    ASSERT_NEAR(median, 10.0 * log(2.0), 1.0);
    
    /* Check modal time = 0 for CSTR */
    double modal = rtd_modal_time(&curve);
    ASSERT_NEAR(modal, 0.0, dt * 2.0);
    
    /* Check internal age distribution */
    RtdInternalAge ia = rtd_internal_age_distribution(&curve);
    assert(ia.i_value != NULL);
    /* I(0) = 1/τ = 0.1 */
    ASSERT_NEAR(ia.i_value[0], 0.1, 0.01);
    rtd_internal_age_free(&ia);
    
    /* Check intensity function at t=0: λ(0) = E(0)/1 = 0.1 */
    double *lambda = rtd_intensity_function(&curve);
    assert(lambda != NULL);
    ASSERT_NEAR(lambda[0], 0.1, 0.01);
    free(lambda);
    
    /* Check dimensionless conversion */
    RtdDimensionless rd = rtd_to_dimensionless(&curve);
    assert(rd.theta != NULL);
    ASSERT_NEAR(rd.variance_theta, 1.0, 0.1);
    rtd_dimensionless_free(&rd);
    
    /* Check washout function */
    double *washout = rtd_washout_function(&curve);
    assert(washout != NULL);
    ASSERT_NEAR(washout[0], 1.0, 0.01); /* W(0) = 1 */
    free(washout);
    
    /* Check fraction in interval */
    double frac = rtd_fraction_in_interval(&curve, 0.0, 10.0);
    ASSERT_NEAR(frac, 1.0 - exp(-1.0), 0.02);
    
    rtd_curve_free(&curve);
    free(times);
    free(e_vals);
    
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 2: PFR RTD approximations
 * ------------------------------------------------------------------------- */
static void test_pfr_properties(void) {
    RtdCurve pfr = rtd_model_pfr(10.0, 500);
    
    assert(rtd_validate(&pfr) == 0);
    
    /* Tau should be ~10 */
    ASSERT_NEAR(pfr.tau, 10.0, 1.0);
    
    /* Modal time should be near tau */
    double modal = rtd_modal_time(&pfr);
    ASSERT_NEAR(modal, 10.0, 1.0);
    
    /* F(t) near 0 for t < tau */
    double f_before = rtd_evaluate_F(&pfr, 5.0);
    assert(f_before < 0.1);
    
    /* F(t) near 1 for t > tau */
    double f_after = rtd_evaluate_F(&pfr, 15.0);
    assert(f_after > 0.9);
    
    /* Variance should be very small */
    assert(pfr.variance < 1.0);
    
    rtd_curve_free(&pfr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 3: Mean residence time from arbitrary data
 * ------------------------------------------------------------------------- */
static void test_mean_residence_time(void) {
    size_t n = 100;
    double *t = (double*)malloc(n * sizeof(double));
    double *e = (double*)malloc(n * sizeof(double));
    
    /* CSTR-like E(t) with known tau=5 */
    for (size_t i = 0; i < n; i++) {
        t[i] = (double)i * 0.5;
        e[i] = (1.0 / 5.0) * exp(-t[i] / 5.0);
    }
    
    double tau = rtd_mean_residence_time(t, e, n);
    ASSERT_NEAR(tau, 5.0, 0.5);
    
    free(t); free(e);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 4: Variance computation
 * ------------------------------------------------------------------------- */
static void test_variance_computation(void) {
    size_t n = 500;
    double *t = (double*)malloc(n * sizeof(double));
    double *e = (double*)malloc(n * sizeof(double));
    
    /* CSTR: analytical variance = τ² = 25 */
    double tau_exact = 5.0;
    for (size_t i = 0; i < n; i++) {
        t[i] = (double)i * 0.1;
        e[i] = (1.0 / tau_exact) * exp(-t[i] / tau_exact);
    }
    
    RtdCurve curve = rtd_curve_create(t, e, n);
    double var = rtd_variance(&curve);
    
    /* Variance should be ~τ² = 25 */
    ASSERT_NEAR(var, 25.0, 3.0);
    
    rtd_curve_free(&curve);
    free(t); free(e);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 5: Statistical moments
 * ------------------------------------------------------------------------- */
static void test_moments(void) {
    size_t n = 1000;
    double *t = (double*)malloc(n * sizeof(double));
    double *e = (double*)malloc(n * sizeof(double));
    
    double tau = 8.0;
    for (size_t i = 0; i < n; i++) {
        t[i] = (double)i * 0.1;
        e[i] = (1.0 / tau) * exp(-t[i] / tau);
    }
    
    RtdCurve curve = rtd_curve_create(t, e, n);
    RtdMoments mm = rtd_compute_moments(&curve);
    
    /* μ₀ = 1 */
    ASSERT_NEAR(mm.mu0, 1.0, 0.05);
    
    /* μ₁ = τ = 8 */
    ASSERT_NEAR(mm.mu1, 8.0, 0.5);
    
    /* σ² = μ₂ - μ₁² */
    double sigma2_check = mm.mu2 - mm.mu1 * mm.mu1;
    ASSERT_NEAR(sigma2_check, tau * tau, 10.0);
    
    /* Skewness of exponential = 2 */
    ASSERT_NEAR(mm.skew, 2.0, 0.5);
    
    /* Excess kurtosis of exponential = 6 */
    ASSERT_NEAR(mm.kurtosis, 6.0, 3.0);
    
    rtd_curve_free(&curve);
    free(t); free(e);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 6: Edge cases — null, empty, single-point
 * ------------------------------------------------------------------------- */
static void test_edge_cases(void) {
    /* Null curve */
    assert(rtd_validate(NULL) == 1);
    
    /* Empty curve */
    RtdCurve empty;
    memset(&empty, 0, sizeof(RtdCurve));
    assert(rtd_validate(&empty) == 1);
    
    /* Single point */
    double t1[] = {1.0};
    double e1[] = {1.0};
    RtdCurve c1 = rtd_curve_create(t1, e1, 0);
    /* n_points=0 should be handled */
    rtd_curve_free(&c1);
    
    /* Zero tau */
    double t2[] = {0.0, 1.0};
    double e2[] = {0.0, 0.0};
    RtdCurve c2 = rtd_curve_create(t2, e2, 2);
    /* Should not crash */
    rtd_curve_free(&c2);
    
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 7: Dimensionless RTD
 * ------------------------------------------------------------------------- */
static void test_dimensionless_rtd(void) {
    RtdCurve cstr = rtd_model_cstr(5.0, 500, 40.0);
    RtdDimensionless rd = rtd_to_dimensionless(&cstr);
    
    assert(rd.theta != NULL);
    assert(rd.e_theta != NULL);
    
    /* E(θ=0) = 1 for CSTR */
    ASSERT_NEAR(rd.e_theta[0], 1.0, 0.05);
    
    /* σ²_θ = 1 for CSTR */
    ASSERT_NEAR(rd.variance_theta, 1.0, 0.1);
    
    rtd_dimensionless_free(&rd);
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 8: Evaluate E(t) and F(t) at arbitrary times
 * ------------------------------------------------------------------------- */
static void test_evaluate_functions(void) {
    RtdCurve cstr = rtd_model_cstr(20.0, 1000, 160.0);
    
    /* E(0) = 1/20 = 0.05 */
    double e0 = rtd_evaluate_E(&cstr, 0.0);
    ASSERT_NEAR(e0, 0.05, 0.005);
    
    /* F(0) = 0 */
    double f0 = rtd_evaluate_F(&cstr, 0.0);
    ASSERT_NEAR(f0, 0.0, 0.01);
    
    /* F(20) = 1 - exp(-1) ≈ 0.632 */
    double f20 = rtd_evaluate_F(&cstr, 20.0);
    ASSERT_NEAR(f20, 1.0 - exp(-1.0), 0.03);
    
    /* F(100) ≈ 1 */
    double f100 = rtd_evaluate_F(&cstr, 100.0);
    ASSERT_NEAR(f100, 1.0, 0.01);
    
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 9: Fraction in interval
 * ------------------------------------------------------------------------- */
static void test_fraction_interval(void) {
    RtdCurve cstr = rtd_model_cstr(10.0, 1000, 80.0);
    
    /* Fraction from 0 to τ: should be about 0.632 */
    double frac = rtd_fraction_in_interval(&cstr, 0.0, 10.0);
    ASSERT_NEAR(frac, 1.0 - exp(-1.0), 0.03);
    
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 10: Validation — non-monotonic time
 * ------------------------------------------------------------------------- */
static void test_validation_non_monotonic(void) {
    double t[] = {0.0, 2.0, 1.0, 3.0}; /* non-monotonic */
    double e[] = {0.1, 0.05, 0.02, 0.01};
    RtdCurve c = rtd_curve_create(t, e, 4);
    int valid = rtd_validate(&c);
    assert(valid == 4); /* non-monotonic error */
    rtd_curve_free(&c);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Main test runner
 * ------------------------------------------------------------------------- */
int main(void) {
    printf("\n=== RTD Core Tests ===\n\n");
    
    test_cstr_analytical_properties();
    test_pfr_properties();
    test_mean_residence_time();
    test_variance_computation();
    test_moments();
    test_edge_cases();
    test_dimensionless_rtd();
    test_evaluate_functions();
    test_fraction_interval();
    test_validation_non_monotonic();
    
    printf("\n=== All RTD Core Tests Passed ===\n\n");
    return 0;
}
