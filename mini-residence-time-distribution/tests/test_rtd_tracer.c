/**
 * @file test_rtd_tracer.c
 * @brief Tests for tracer experiment methods and RTD extraction
 */

#include "rtd_tracer.h"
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
 * Test 1: Pulse response for CSTR
 *
 * For ideal pulse of mass M into CSTR with flow Q and τ=V/Q:
 *   C_out(t) = (M/Q)·(1/τ)·exp(-t/τ) = (M/V)·exp(-t/τ)
 * ------------------------------------------------------------------------- */
static void test_pulse_response_cstr(void) {
    RtdCurve cstr = rtd_model_cstr(10.0, 500, 80.0);
    
    double M = 1.0;   /* 1 mol tracer */
    double Q = 0.001; /* 0.001 m³/s */
    
    TracerResponse resp = tracer_pulse_response(&cstr, M, Q, 200);
    
    assert(resp.time != NULL);
    assert(resp.concentration != NULL);
    
    /* C_out(0) = M/V = M/(Qτ) = 1.0/(0.001*10) = 100 mol/m³ */
    double expected_c0 = M / (Q * 10.0);
    ASSERT_NEAR(resp.concentration[0], expected_c0, expected_c0 * 0.1);
    
    /* Mass balance should pass */
    assert(resp.is_valid == 1);
    assert(fabs(resp.mass_balance_error) < 5.0);
    
    tracer_response_free(&resp);
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 2: Step-up response for CSTR
 *
 * For step to C₀: C_out(t) = C₀·(1 - exp(-t/τ))
 * ------------------------------------------------------------------------- */
static void test_step_up_response(void) {
    RtdCurve cstr = rtd_model_cstr(10.0, 500, 80.0);
    
    TracerResponse resp = tracer_step_up_response(&cstr, 1.0, 200);
    
    assert(resp.concentration != NULL);
    
    /* C_out(τ) = 1 - exp(-1) ≈ 0.632 */
    double conc_at_tau = 0.0;
    for (size_t i = 0; i < resp.n_samples; i++) {
        if (fabs(resp.time[i] - 10.0) < 0.5) {
            conc_at_tau = resp.concentration[i];
            break;
        }
    }
    ASSERT_NEAR(conc_at_tau, 1.0 - exp(-1.0), 0.05);
    
    tracer_response_free(&resp);
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 3: Step-down (washout) response
 *
 * C_out(t) = C₀·exp(-t/τ) for CSTR
 * ------------------------------------------------------------------------- */
static void test_step_down_response(void) {
    RtdCurve cstr = rtd_model_cstr(10.0, 500, 80.0);
    
    TracerResponse resp = tracer_step_down_response(&cstr, 1.0, 200);
    
    assert(resp.concentration != NULL);
    
    /* C_out(0) = C₀ = 1.0 */
    ASSERT_NEAR(resp.concentration[0], 1.0, 0.01);
    
    /* C_out(τ) = exp(-1) ≈ 0.368 */
    double conc_at_tau = 0.0;
    for (size_t i = 0; i < resp.n_samples; i++) {
        if (fabs(resp.time[i] - 10.0) < 0.5) {
            conc_at_tau = resp.concentration[i];
            break;
        }
    }
    ASSERT_NEAR(conc_at_tau, exp(-1.0), 0.05);
    
    tracer_response_free(&resp);
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 4: Extract RTD from pulse data
 * ------------------------------------------------------------------------- */
static void test_extract_rtd_pulse(void) {
    /* Generate synthetic pulse data for CSTR */
    size_t n = 200;
    double *t = (double*)malloc(n * sizeof(double));
    double *c = (double*)malloc(n * sizeof(double));
    
    double tau = 10.0;
    double Q = 0.001;
    double M = 1.0;
    
    for (size_t i = 0; i < n; i++) {
        t[i] = (double)i * 0.4;
        c[i] = (M / (Q * tau)) * exp(-t[i] / tau);
    }
    
    RtdCurve extracted = tracer_extract_rtd_pulse(t, c, n, Q, M);
    
    assert(extracted.points != NULL);
    ASSERT_NEAR(extracted.tau, tau, 1.5);
    
    rtd_curve_free(&extracted);
    free(t); free(c);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 5: Extract RTD from step-up data
 * ------------------------------------------------------------------------- */
static void test_extract_rtd_step_up(void) {
    size_t n = 200;
    double *t = (double*)malloc(n * sizeof(double));
    double *c = (double*)malloc(n * sizeof(double));
    
    double tau = 10.0;
    double C0 = 2.0;
    
    for (size_t i = 0; i < n; i++) {
        t[i] = (double)i * 0.4;
        c[i] = C0 * (1.0 - exp(-t[i] / tau));
    }
    
    RtdCurve extracted = tracer_extract_rtd_step_up(t, c, n, C0);
    
    assert(extracted.points != NULL);
    /* Tau should be approximately 10 */
    ASSERT_NEAR(extracted.tau, tau, 3.0);
    
    rtd_curve_free(&extracted);
    free(t); free(c);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 6: Mass balance verification
 * ------------------------------------------------------------------------- */
static void test_mass_balance(void) {
    size_t n = 500;
    double *t = (double*)malloc(n * sizeof(double));
    double *c = (double*)malloc(n * sizeof(double));
    
    double tau = 5.0;
    double Q = 0.01;
    double M = 2.0;
    
    /* Exact CSTR pulse response: C = (M/(Qτ)) exp(-t/τ) */
    for (size_t i = 0; i < n; i++) {
        t[i] = (double)i * 0.1;
        c[i] = (M / (Q * tau)) * exp(-t[i] / tau);
    }
    
    double recovered, error;
    int ok = tracer_mass_balance(t, c, n, Q, M, &recovered, &error);
    
    assert(ok == 1); /* should pass */
    ASSERT_NEAR(recovered, M, 0.2);
    assert(error < 5.0);
    
    free(t); free(c);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 7: Smoother
 * ------------------------------------------------------------------------- */
static void test_savgol_smoother(void) {
    size_t n = 100;
    double *t = (double*)malloc(n * sizeof(double));
    double *c = (double*)malloc(n * sizeof(double));
    
    for (size_t i = 0; i < n; i++) {
        t[i] = (double)i;
        c[i] = 1.0 + 0.1 * sin((double)i * 0.5);
    }
    
    double *smoothed = tracer_smooth_savgol(t, c, n, 3);
    assert(smoothed != NULL);
    /* Smoothed should be close to original for smooth signals */
    ASSERT_NEAR(smoothed[n/2], c[n/2], 0.1);
    
    free(smoothed);
    free(t); free(c);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 8: Baseline correction
 * ------------------------------------------------------------------------- */
static void test_baseline_correction(void) {
    size_t n = 50;
    double *c = (double*)malloc(n * sizeof(double));
    
    /* Linear baseline from 0.5 to 0.0 */
    for (size_t i = 0; i < n; i++) {
        c[i] = 1.0 + 0.5 - 0.5 * (double)i / (double)(n-1);
    }
    
    tracer_correct_baseline(c, n, 0.5, 0.0);
    
    /* After correction, values should be ~1.0 */
    ASSERT_NEAR(c[0], 1.0, 0.01);
    ASSERT_NEAR(c[n-1], 1.0, 0.01);
    
    free(c);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 9: Experimental design
 * ------------------------------------------------------------------------- */
static void test_design_experiment(void) {
    double dt, total;
    tracer_design_experiment(60.0, 100, &dt, &total);
    
    /* Total should be ~5τ = 300 */
    ASSERT_NEAR(total, 300.0, 60.0);
    
    /* dt should be ~τ/20 = 3.0 */
    assert(dt > 0.0 && dt < 10.0);
    
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Test 10: Arbitrary input convolution
 * ------------------------------------------------------------------------- */
static void test_arbitrary_input(void) {
    RtdCurve cstr = rtd_model_cstr(5.0, 300, 40.0);
    
    /* Step input: C_in = 0 for t<0, =1 for t≥0 */
    size_t n_in = 100;
    double *tin = (double*)malloc(n_in * sizeof(double));
    double *cin = (double*)malloc(n_in * sizeof(double));
    
    for (size_t i = 0; i < n_in; i++) {
        tin[i] = (double)i * 0.5;
        cin[i] = 1.0; /* constant 1 = step input */
    }
    
    TracerResponse resp = tracer_arbitrary_response(&cstr, tin, cin, n_in, 0.5, 80);
    
    assert(resp.concentration != NULL);
    
    /* Should approach C₀ = 1 as t → ∞ (F(t) for step) */
    double c_final = resp.concentration[resp.n_samples - 1];
    assert(c_final > 0.9);
    
    tracer_response_free(&resp);
    free(tin); free(cin);
    rtd_curve_free(&cstr);
    TEST_PASS();
}

/* ---------------------------------------------------------------------------
 * Main
 * ------------------------------------------------------------------------- */
int main(void) {
    printf("\n=== RTD Tracer Tests ===\n\n");
    
    test_pulse_response_cstr();
    test_step_up_response();
    test_step_down_response();
    test_extract_rtd_pulse();
    test_extract_rtd_step_up();
    test_mass_balance();
    test_savgol_smoother();
    test_baseline_correction();
    test_design_experiment();
    test_arbitrary_input();
    
    printf("\n=== All RTD Tracer Tests Passed ===\n\n");
    return 0;
}
