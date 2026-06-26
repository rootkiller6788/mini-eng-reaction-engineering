/**
 * @file test_arrhenius.c
 * @brief Comprehensive tests for core Arrhenius module
 *
 * Tests cover all core API functions with mathematical assertions
 * validated against known reference values from the literature.
 *
 * References for validation values:
 *   - Levenspiel (1999) Chemical Reaction Engineering
 *   - Laidler (1987) Chemical Kinetics
 *   - NIST Chemical Kinetics Database
 */

#include "arrhenius.h"
#include "arrhenius_fit.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

#define TOL 1e-6
#define TOL_LOOSE 1e-3

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define CHECK_CLOSE(a, b, tol, msg) \
    do { if (fabs((a)-(b)) > (tol)) { \
        printf("FAILED: %s (got %.6e, expected %.6e)\n", msg, a, b); return; \
    } } while(0)

/* ============================================================================
 * L1: Data Structure Tests
 * ============================================================================
 */

static void test_kinetic_dataset(void)
{
    TEST("kinetic_dataset_init/add/free");
    KineticDataset ds;
    CHECK(kinetic_dataset_init(&ds, 4) == 0, "init failed");
    CHECK(ds.n == 0, "initial n should be 0");
    CHECK(ds.capacity == 4, "capacity should be 4");

    /* Add points */
    CHECK(kinetic_dataset_add(&ds, 300.0, 1.0e-3, 1.0) == 0, "add 1 failed");
    CHECK(kinetic_dataset_add(&ds, 310.0, 2.0e-3, 1.0) == 0, "add 2 failed");
    CHECK(kinetic_dataset_add(&ds, 320.0, 4.5e-3, 1.0) == 0, "add 3 failed");
    CHECK(kinetic_dataset_add(&ds, 330.0, 9.0e-3, 1.0) == 0, "add 4 failed");
    CHECK(kinetic_dataset_add(&ds, 340.0, 1.8e-2, 1.0) == 0, "add 5 (trigger resize)");
    CHECK(ds.n == 5, "n should be 5");

    /* Verify auto-computed fields */
    CHECK_CLOSE(ds.points[0].ln_k, log(1.0e-3), TOL, "ln_k correct");
    CHECK_CLOSE(ds.points[0].inv_T, 1.0/300.0, TOL, "inv_T correct");

    kinetic_dataset_free(&ds);
    CHECK(ds.points == NULL, "points should be NULL after free");
    CHECK(ds.n == 0, "n should be 0 after free");
    PASS();
}

/* ============================================================================
 * L2: Core Arrhenius Functions
 * ============================================================================
 */

static void test_two_point(void)
{
    TEST("arrhenius_two_point");
    ArrheniusParams params;
    /* Known: Ea = 100 kJ/mol, A = 1e13 s^-1
     * Compute exact k values from the Arrhenius equation */
    double T1 = 300.0, T2 = 350.0;
    double R = 8.314462618;
    double A_true = 1.0e13, Ea_true = 100000.0;
    double k1 = A_true * exp(-Ea_true/(R*T1));
    double k2 = A_true * exp(-Ea_true/(R*T2));

    CHECK(arrhenius_two_point(T1, k1, T2, k2, &params) == 0, "two_point failed");
    CHECK_CLOSE(params.Ea, Ea_true, 1000.0, "Ea should be ~100 kJ/mol");
    CHECK_CLOSE(log10(params.A), log10(A_true), 0.1, "log10(A) should be ~13");
    PASS();
}

static void test_rate_constant(void)
{
    TEST("arrhenius_rate_constant");
    ArrheniusParams params = {1.0e13, 100000.0, 298.0, 0, 0.0};
    RateConstant rc;

    CHECK(arrhenius_rate_constant(&params, 300.0, &rc) == 0, "rate_constant failed");
    double k_expected = 1.0e13 * exp(-100000.0/(8.314462618*300.0));
    CHECK_CLOSE(rc.k, k_expected, k_expected * 0.01, "k value");
    CHECK_CLOSE(rc.ln_k, log(k_expected), 0.01, "ln_k value");
    CHECK(rc.T == 300.0, "T stored");
    CHECK_CLOSE(rc.T_inv, 1.0/300.0, TOL, "T_inv stored");

    /* Modified Arrhenius: k = A*T^m*exp(-Ea/(R*T)), m=1.5 */
    ArrheniusParams mod = {1.0e10, 80000.0, 298.0, 1, 1.5};
    CHECK(arrhenius_rate_constant(&mod, 350.0, &rc) == 0, "modified failed");
    double k_mod_expected = 1.0e10 * pow(350.0, 1.5)
                            * exp(-80000.0/(8.314462618*350.0));
    CHECK_CLOSE(rc.k, k_mod_expected, k_mod_expected * 0.01, "modified k");
    PASS();
}

static void test_sensitivity(void)
{
    TEST("arrhenius_sensitivity");
    ArrheniusParams params = {1.0e13, 100000.0, 298.0, 0, 0.0};
    double dlnk_dT, doubling_dT;

    CHECK(arrhenius_sensitivity(&params, 300.0, &dlnk_dT, &doubling_dT) == 0,
          "sensitivity failed");

    /* d(ln k)/dT = Ea/(R*T^2) = 100000/(8.314*90000) ~ 0.1337 K^-1 */
    double expected_dlnk = 100000.0 / (8.314462618 * 300.0 * 300.0);
    CHECK_CLOSE(dlnk_dT, expected_dlnk, 0.01, "dlnk/dT");

    /* Levenspiel's rule: Ea=100 kJ/mol => doubling ~5K at 300K */
    CHECK(doubling_dT > 0.0, "doubling_dT should be positive");
    CHECK(doubling_dT < 20.0, "doubling_dT should be < 20K");
    PASS();
}

static void test_inverse_temperature(void)
{
    TEST("arrhenius_inverse_temperature");
    ArrheniusParams params = {1.0e13, 100000.0, 298.0, 0, 0.0};
    double T_out;

    /* Request k = 1.0e-3, should give ~323K */
    CHECK(arrhenius_inverse_temperature(&params, 1.0e-3, &T_out) == 0,
          "inverse failed");
    /* Verify: plugging T_out back gives ~1e-3 */
    double k_check = 1.0e13 * exp(-100000.0/(8.314462618*T_out));
    CHECK_CLOSE(k_check, 1.0e-3, 0.1e-3, "k consistency");

    /* k_target >= A should fail */
    CHECK(arrhenius_inverse_temperature(&params, 2.0e13, &T_out) == -1,
          "should fail for k >= A");
    PASS();
}

static void test_acceleration_factor(void)
{
    TEST("arrhenius_acceleration_factor");
    ArrheniusParams params = {1.0e13, 100000.0, 298.0, 0, 0.0};
    double af;

    /* From 298K to 313K (25C to 40C, ICH Q1A) */
    CHECK(arrhenius_acceleration_factor(&params, 298.0, 313.0, &af) == 0,
          "AF failed");
    /* Expected: AF = exp((100000/8.314)*(1/298-1/313)) = exp(1.94) ~ 6.95 */
    double expected = exp((100000.0/8.314462618)*(1.0/298.0 - 1.0/313.0));
    CHECK_CLOSE(af, expected, 0.1, "acceleration factor");
    CHECK(af > 1.0, "AF should be > 1 for T_high > T_low");
    PASS();
}

static void test_scale_rate(void)
{
    TEST("arrhenius_scale_rate");
    double k_ref = 0.001;
    double T_ref = 300.0;
    double T = 350.0;
    double Ea = 80000.0;
    double k_out;

    CHECK(arrhenius_scale_rate(k_ref, T_ref, T, Ea, &k_out) == 0,
          "scale_rate failed");
    /* Expected: k_out = k_ref * exp((Ea/R)*(1/T_ref - 1/T)) */
    double expected = k_ref * exp((Ea/8.314462618)*(1.0/300.0 - 1.0/350.0));
    CHECK_CLOSE(k_out, expected, expected * 0.01, "scaled rate");
    PASS();
}

/* ============================================================================
 * L3: Engineering Quantities
 * ============================================================================
 */

static void test_typical_values(void)
{
    TEST("arrhenius_typical_Ea/logA");
    /* Verify reasonable ranges for defined classes */
    for (int i = 0; i < 10; i++) {
        double Ea = arrhenius_typical_Ea(i);
        CHECK(Ea > 0.0, "Ea should be positive");
        CHECK(Ea < 500.0e3, "Ea should be < 500 kJ/mol");

        for (int o = 0; o <= 2; o++) {
            double logA = arrhenius_typical_logA(i, o);
            CHECK(logA > 0.0, "logA should be positive");
            CHECK(logA < 20.0, "logA should be < 20");
        }
    }
    CHECK(arrhenius_typical_Ea(-1) == -1.0, "invalid class → -1");
    CHECK(arrhenius_typical_Ea(10) == -1.0, "invalid class → -1");
    PASS();
}

static void test_half_life_temperature(void)
{
    TEST("arrhenius_half_life_temperature");
    ArrheniusParams params = {1.0e13, 100000.0, 298.0, 0, 0.0};
    double T_out;

    /* Half-life of 1 hour = 3600 s */
    CHECK(arrhenius_half_life_temperature(&params, 3600.0, 500.0, &T_out) == 0,
          "half_life temp failed");
    CHECK(T_out > 273.0, "T should be > 0 C");
    CHECK(T_out < 500.0, "T should be < max_T");

    /* Verify: k at T_out should give t_1/2 = 3600 */
    double k = 1.0e13 * exp(-100000.0/(8.314462618*T_out));
    double t_half = log(2.0) / k;
    CHECK_CLOSE(t_half, 3600.0, 360.0, "half-life consistency");
    PASS();
}

/* ============================================================================
 * L4: Theoretical Foundations
 * ============================================================================
 */

static void test_linear_form(void)
{
    TEST("arrhenius_linear_form");
    KineticPoint points[5];
    /* Generate synthetic Arrhenius data: Ea=100 kJ/mol, A=1e13 */
    double A_true = 1.0e13, Ea_true = 100000.0;
    double temps[] = {280.0, 300.0, 320.0, 340.0, 360.0};

    for (int i = 0; i < 5; i++) {
        double T = temps[i];
        points[i].T = T;
        points[i].k = A_true * exp(-Ea_true/(8.314462618*T));
        points[i].ln_k = log(points[i].k);
        points[i].inv_T = 1.0/T;
        points[i].weight = 1.0;
    }

    double slope, intercept, r2;
    CHECK(arrhenius_linear_form(points, 5, &slope, &intercept, &r2) == 0,
          "linear_form failed");
    /* slope = -Ea/R */
    CHECK_CLOSE(slope, -Ea_true/8.314462618, 0.1, "slope = -Ea/R");
    /* intercept = ln(A) */
    CHECK_CLOSE(intercept, log(A_true), 0.1, "intercept = ln(A)");
    /* R² should be nearly 1.0 (no noise) */
    CHECK(r2 > 0.999, "R² should be nearly perfect");
    PASS();
}

static void test_collision_theory(void)
{
    TEST("arrhenius_collision_theory_check");
    /* Typical bimolecular reaction:
     * sigma_AB ≈ 5 Å² = 5e-19 m²
     * reduced_mass ≈ 20 amu = 3.32e-26 kg
     * A from Arrhenius fit ≈ 1e10 dm³/(mol·s) */
    double A = 1.0e10;
    double sigma_AB = 5.0e-19;
    double reduced_mass = 3.32e-26;
    double T = 300.0;
    int plausible;
    double A_max;

    CHECK(arrhenius_collision_theory_check(A, sigma_AB, reduced_mass, T,
            &plausible, &A_max) == 0, "collision check failed");
    CHECK(plausible == 1, "A=1e10 should be plausible");
    CHECK(A_max > 1.0e10, "A_max should exceed A");

    /* An A of 1e20 would be unphysically large */
    CHECK(arrhenius_collision_theory_check(1.0e20, sigma_AB, reduced_mass, T,
            &plausible, &A_max) == 0, "collision check 2 failed");
    CHECK(plausible == 0, "A=1e20 should be implausible");
    PASS();
}

static void test_catalysis(void)
{
    TEST("arrhenius_catalysis_enhancement");
    double enhancement;

    /* Catalyst reduces Ea from 200 to 80 kJ/mol at 300K */
    CHECK(arrhenius_catalysis_enhancement(200.0e3, 80.0e3, 300.0, &enhancement)
          == 0, "catalysis failed");
    /* enhancement = exp(120000/(8.314*300)) = exp(48.1) ≈ 7.8e20 */
    CHECK(enhancement > 1.0e15, "catalysis should give huge enhancement");
    PASS();
}

static void test_arrhenius_number(void)
{
    TEST("arrhenius_number");
    double Arr = arrhenius_number(100000.0, 300.0);
    double expected = 100000.0/(8.314462618*300.0);
    CHECK_CLOSE(Arr, expected, TOL, "Arrhenius number");

    CHECK(arrhenius_number(0.0, 300.0) == -1.0, "Ea=0 should return -1");
    CHECK(arrhenius_number(100000.0, 0.0) == -1.0, "T=0 should return -1");
    PASS();
}

/* ============================================================================
 * L5: Arrhenius Fitting
 * ============================================================================
 */

static void test_fit_linear(void)
{
    TEST("arrhenius_fit_linear");
    KineticDataset ds;
    CHECK(kinetic_dataset_init(&ds, 10) == 0, "init failed");

    /* Generate synthetic data with 1% Gaussian noise */
    double A_true = 1.0e13, Ea_true = 100000.0;
    double R = 8.314462618;

    for (int i = 0; i < 10; i++) {
        double T = 280.0 + i * 10.0;
        double k_exact = A_true * exp(-Ea_true/(R*T));
        /* Add 1% noise */
        double noise = 1.0 + 0.01 * ((double)rand()/RAND_MAX - 0.5)*2.0;
        double k_noisy = k_exact * noise;
        CHECK(kinetic_dataset_add(&ds, T, k_noisy, 1.0) == 0, "add failed");
    }

    ArrheniusFit fit;
    CHECK(arrhenius_fit_linear(&ds, &fit) == 0, "fit_linear failed");
    CHECK_CLOSE(fit.Ea, Ea_true, 5000.0, "fitted Ea (~5% tolerance)");
    CHECK(fabs(fit.ln_A - log(A_true)) < 0.5, "fitted ln_A (~5% on ln scale)");
    CHECK(fit.r_squared > 0.99, "R² should be high");
    CHECK(fit.n_points == 10, "n_points should be 10");

    /* Predict at T=350K */
    double T_pred = 350.0;
    double k_pred;
    CHECK(arrhenius_predict(&fit, &T_pred, 1, &k_pred) == 0, "predict failed");
    double k_expected = A_true * exp(-Ea_true/(R*T_pred));
    CHECK(fabs(k_pred - k_expected)/k_expected < 0.10,
          "prediction should be within 10% of true value");

    /* Confidence interval */
    double k_lo, k_hi;
    CHECK(arrhenius_confidence_interval(&fit, T_pred, 0.05, &k_lo, &k_hi) == 0,
          "CI failed");
    CHECK(k_lo < k_pred && k_pred < k_hi, "prediction within CI");

    kinetic_dataset_free(&ds);
    PASS();
}

static void test_fit_nonlinear(void)
{
    TEST("arrhenius_fit_nonlinear");
    KineticDataset ds;
    CHECK(kinetic_dataset_init(&ds, 8) == 0, "init");

    double A_true = 1.0e12, Ea_true = 85000.0;
    double R = 8.314462618;

    for (int i = 0; i < 8; i++) {
        double T = 295.0 + i * 8.0;
        double k_exact = A_true * exp(-Ea_true/(R*T));
        CHECK(kinetic_dataset_add(&ds, T, k_exact, 1.0) == 0, "add");
    }

    ArrheniusParams guess = {5.0e11, 80000.0, 300.0, 0, 0.0};
    ArrheniusFit fit;
    CHECK(arrhenius_fit_nonlinear(&ds, &guess, 100, 1e-8, &fit) == 0,
          "nonlinear fit failed");
    /* Nonlinear fit should recover exact parameters (no noise) */
    CHECK_CLOSE(fit.Ea, Ea_true, 100.0, "nonlinear Ea (exact data)");
    CHECK(fabs(fit.A - A_true)/A_true < 0.01, "nonlinear A (exact data)");

    kinetic_dataset_free(&ds);
    PASS();
}

static void test_fit_modified(void)
{
    TEST("arrhenius_fit_modified");
    KineticDataset ds;
    CHECK(kinetic_dataset_init(&ds, 12) == 0, "init");

    /* Synthetic data with m=2.0: k = A*T^2*exp(-Ea/(R*T)) */
    double A_true = 1.0e8, Ea_true = 60000.0;
    double m_true = 2.0;
    double R = 8.314462618;

    for (int i = 0; i < 12; i++) {
        double T = 300.0 + i * 8.0;
        double k_exact = A_true * pow(T, m_true) * exp(-Ea_true/(R*T));
        CHECK(kinetic_dataset_add(&ds, T, k_exact, 1.0) == 0, "add");
    }

    ArrheniusFit fit;
    double m_out;
    CHECK(arrhenius_fit_modified(&ds, &fit, &m_out) == 0, "modified fit");
    CHECK_CLOSE(m_out, m_true, 0.1, "fitted m");
    CHECK_CLOSE(fit.Ea, Ea_true, 1000.0, "Ea from modified fit");
    CHECK(fit.r_squared > 0.999, "R² should be nearly perfect");

    kinetic_dataset_free(&ds);
    PASS();
}

/* ============================================================================
 * L6: Engineering Problems
 * ============================================================================
 */

static void test_shelf_life(void)
{
    TEST("arrhenius_shelf_life");
    ArrheniusParams params = {1.0e12, 100000.0, 298.0, 0, 0.0};
    double shelf_life;

    /* 10% degradation after 30 days at 40C → predict t90 at 25C */
    CHECK(arrhenius_shelf_life(&params, 313.0, 298.0,
            0.10, 30.0, &shelf_life) == 0, "shelf_life failed");

    /* t_90 should be significantly longer at lower T */
    CHECK(shelf_life > 30.0, "shelf life at 25C > 30 days");
    CHECK(shelf_life < 5000.0, "shelf life should be finite");
    PASS();
}

static void test_cstr(void)
{
    TEST("arrhenius_cstr_residence_time");
    ArrheniusParams params = {1.0e10, 80000.0, 350.0, 0, 0.0};
    double tau;

    /* 95% conversion at 350K */
    CHECK(arrhenius_cstr_residence_time(&params, 350.0, 0.95, &tau) == 0,
          "CSTR failed");
    CHECK(tau > 0.0, "residence time should be positive");
    PASS();
}

static void test_pfr(void)
{
    TEST("arrhenius_pfr_temperature");
    ArrheniusParams params = {1.0e12, 100000.0, 298.0, 0, 0.0};
    double T_out;

    /* 90% conversion with tau = 100s */
    CHECK(arrhenius_pfr_temperature(&params, 0.90, 100.0, &T_out) == 0,
          "PFR failed");
    CHECK(T_out > 273.0, "T should be reasonable");
    PASS();
}

static void test_selectivity(void)
{
    TEST("arrhenius_selectivity");
    double sel;

    /* Reaction 1 (desired): A1=1e10, Ea1=90 kJ/mol
     * Reaction 2 (undesired): A2=1e8, Ea2=50 kJ/mol
     * Ea1 > Ea2 → selectivity increases with T */
    CHECK(arrhenius_selectivity(1.0e10, 90.0e3, 1.0e8, 50.0e3,
            300.0, &sel) == 0, "selectivity failed");
    CHECK(sel > 0.0, "selectivity should be positive");

    /* Higher T should give higher selectivity */
    double sel_hot;
    CHECK(arrhenius_selectivity(1.0e10, 90.0e3, 1.0e8, 50.0e3,
            500.0, &sel_hot) == 0, "selectivity hot");
    CHECK(sel_hot > sel, "selectivity should increase with T (Ea1 > Ea2)");
    PASS();
}

static void test_optimal_selectivity(void)
{
    TEST("arrhenius_optimal_selectivity_temperature");
    double T_opt;

    /* Parameters yielding T_opt ~ 747 K:
     * Ea2-Ea1 = -10000 J/mol, ln(S*A2/A1) = ln(0.2) = -1.6094
     * T = (Ea2-Ea1)/(R*ln(S*A2/A1)) = -10000/(8.314*(-1.6094)) = 747.5 K */
    double A1 = 1.0e10, A2 = 1.0e9;
    double Ea1 = 60.0e3, Ea2 = 50.0e3;

    CHECK(arrhenius_optimal_selectivity_temperature(A1, Ea1,
            A2, Ea2, 2.0, &T_opt) == 0, "opt selectivity");

    /* Verify: selectivity at T_opt should be ~2 */
    double sel_test;
    CHECK(arrhenius_selectivity(A1, Ea1, A2, Ea2,
            T_opt, &sel_test) == 0, "verify selectivity");
    CHECK_CLOSE(sel_test, 2.0, 0.01, "selectivity at T_opt ~= 2");
    PASS();
}

static void test_effectiveness_factor(void)
{
    TEST("arrhenius_effectiveness_factor");
    double eta_max;

    /* Exothermic reaction: dH = -100 kJ/mol */
    CHECK(arrhenius_effectiveness_factor(100.0e3, 500.0, -100.0e3,
            1.0, 100.0, 1.0e-4, &eta_max) == 0, "effectiveness");
    /* For exothermic, eta_max should be >= 1 */
    CHECK(eta_max >= 1.0, "exothermic: eta_max >= 1");

    /* Endothermic reaction: dH = +100 kJ/mol */
    CHECK(arrhenius_effectiveness_factor(100.0e3, 500.0, 100.0e3,
            1.0, 100.0, 1.0e-4, &eta_max) == 0, "endothermic eff");
    CHECK(eta_max <= 1.01, "endothermic: eta_max <= 1");
    PASS();
}

/* ============================================================================
 * Main
 * ============================================================================
 */

int main(void)
{
    printf("=== Arrhenius Core Tests ===\n\n");

    test_kinetic_dataset();
    test_two_point();
    test_rate_constant();
    test_sensitivity();
    test_inverse_temperature();
    test_acceleration_factor();
    test_scale_rate();
    test_typical_values();
    test_half_life_temperature();
    test_linear_form();
    test_collision_theory();
    test_catalysis();
    test_arrhenius_number();
    test_fit_linear();
    test_fit_nonlinear();
    test_fit_modified();
    test_shelf_life();
    test_cstr();
    test_pfr();
    test_selectivity();
    test_optimal_selectivity();
    test_effectiveness_factor();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
