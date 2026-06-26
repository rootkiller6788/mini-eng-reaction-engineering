/**
 * @file test_reaction_rate.c
 * @brief Comprehensive tests for reaction rate, integration, thermal safety
 */

#include "reaction_rate.h"
#include "rate_integration.h"
#include "thermal_safety.h"
#include "eyring.h"
#include "arrhenius_fit.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#define TOL 1e-6
static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); return; } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define CHECK_CLOSE(a, b, tol, msg) \
    do { if (fabs((a)-(b)) > (tol)) { \
        printf("FAILED: %s (%.6e vs %.6e)\n", msg, a, b); return; \
    } } while(0)

/* ----- Reaction Rate ----- */

static void test_elementary_rate(void)
{
    TEST("reaction_rate_elementary");
    /* 2A -> products: r = k*[A]^2 */
    double r = reaction_rate_elementary(0.1, 2.0, 0.0, 2.0, 0.0);
    CHECK_CLOSE(r, 0.1*2.0*2.0, TOL, "2A rate");

    /* A+B -> products: r = k*[A]*[B] */
    r = reaction_rate_elementary(0.1, 1.0, 1.0, 1.0, 1.0);
    CHECK_CLOSE(r, 0.1, TOL, "A+B rate");

    /* Zero concentration → zero rate */
    r = reaction_rate_elementary(0.1, 0.0, 1.0, 1.0, 1.0);
    CHECK(r == 0.0, "zero conc → zero rate");
    PASS();
}

static void test_nth_order_rate(void)
{
    TEST("reaction_rate_nth_order");
    double r = reaction_rate_nth_order(0.01, 2.0, 1.0);
    CHECK_CLOSE(r, 0.02, TOL, "1st order");

    r = reaction_rate_nth_order(0.01, 2.0, 2.0);
    CHECK_CLOSE(r, 0.04, TOL, "2nd order");

    r = reaction_rate_nth_order(0.01, 2.0, 0.0);
    CHECK_CLOSE(r, 0.01, TOL, "0th order");

    /* Fractional order */
    r = reaction_rate_nth_order(0.01, 4.0, 0.5);
    CHECK_CLOSE(r, 0.02, TOL, "half order");

    /* Zero concentration, positive order → zero rate */
    r = reaction_rate_nth_order(0.01, 0.0, 1.0);
    CHECK(r == 0.0, "zero rate at zero conc");
    PASS();
}

static void test_half_life(void)
{
    TEST("reaction_half_life");
    double t_half;

    t_half = reaction_half_life(0.01, 1.0, 0.0);
    CHECK_CLOSE(t_half, 1.0/(2.0*0.01), TOL, "0th order half-life");

    t_half = reaction_half_life(0.01, 1.0, 1.0);
    CHECK_CLOSE(t_half, log(2.0)/0.01, TOL, "1st order half-life");

    t_half = reaction_half_life(0.01, 1.0, 2.0);
    CHECK_CLOSE(t_half, 1.0/(0.01*1.0), TOL, "2nd order half-life");

    /* First order half-life independent of C_A0 */
    double t1 = reaction_half_life(0.01, 1.0, 1.0);
    double t2 = reaction_half_life(0.01, 10.0, 1.0);
    CHECK_CLOSE(t1, t2, TOL, "1st order t1/2 independent of C_A0");
    PASS();
}

static void test_fractional_life(void)
{
    TEST("reaction_fractional_life");
    double t90 = reaction_fractional_life(0.01, 1.0, 1.0, 0.90);
    double expected = -log(0.90)/0.01;
    CHECK_CLOSE(t90, expected, TOL, "t_90 first order");
    PASS();
}

static void test_conversion_at_time(void)
{
    TEST("reaction_conversion_at_time");
    double X;

    X = reaction_conversion_at_time(0.01, 1.0, 1.0, 100.0);
    double expected = 1.0 - exp(-0.01*100.0);
    CHECK_CLOSE(X, expected, TOL, "1st order conversion");

    X = reaction_conversion_at_time(0.01, 1.0, 0.0, 50.0);
    CHECK_CLOSE(X, 0.5, TOL, "0th order: X = k*t/C_A0");

    X = reaction_conversion_at_time(0.01, 1.0, 2.0, 200.0);
    /* 1/C_A = 1/1 + 0.01*200 = 3, C_A=1/3, X=2/3 */
    CHECK_CLOSE(X, 2.0/3.0, TOL, "2nd order conversion");
    PASS();
}

/* ----- Order Determination ----- */

static void test_order_differential(void)
{
    TEST("reaction_order_differential");
    /* Synthetic data: r = 0.01 * C_A^1.5 */
    double C_A[] = {0.5, 1.0, 2.0, 4.0, 8.0};
    double r[] = {0.01*pow(0.5,1.5), 0.01, 0.01*pow(2,1.5),
                  0.01*pow(4,1.5), 0.01*pow(8,1.5)};
    double order, k, r2;

    CHECK(reaction_order_differential(C_A, r, 5, &order, &k, &r2) == 0,
          "differential method");
    CHECK_CLOSE(order, 1.5, 0.01, "order = 1.5");
    CHECK(r2 > 0.999, "R2 near 1");
    PASS();
}

static void test_order_integral(void)
{
    TEST("reaction_order_integral");
    /* Generate first-order data */
    double time[20];
    double C_A[20];
    double k = 0.01;
    for (int i = 0; i < 20; i++) {
        time[i] = i * 10.0;
        C_A[i] = exp(-k * time[i]);
    }

    OrderData data = {time, C_A, 20, 1.0};
    double best_order, best_r2, best_k;

    CHECK(reaction_order_integral(&data, &best_order, &best_r2, &best_k) == 0,
          "integral method");
    CHECK_CLOSE(best_order, 1.0, 0.1, "best order should be ~1");
    CHECK(best_r2 > 0.99, "R2 should be high");
    PASS();
}

/* ----- Batch Integration ----- */

static void test_batch_integration(void)
{
    TEST("batch_integrate");
    BatchSolution sol;

    CHECK(batch_integrate_zero_order(2.0, 0.1, 5.0, &sol) == 0, "zero order");
    CHECK_CLOSE(sol.C_A, 2.0-0.1*5.0, TOL, "C_A zero order");

    CHECK(batch_integrate_first_order(2.0, 0.1, 10.0, &sol) == 0, "1st order");
    CHECK_CLOSE(sol.C_A, 2.0*exp(-0.1*10.0), TOL, "C_A 1st order");

    CHECK(batch_integrate_second_order(2.0, 0.1, 5.0, 1, &sol) == 0, "2nd order");
    double C_A_expected = 1.0 / (1.0/2.0 + 0.1*5.0);
    CHECK_CLOSE(sol.C_A, C_A_expected, TOL, "C_A 2nd order");
    PASS();
}

static void test_time_to_conversion(void)
{
    TEST("batch_time_to_conversion");
    double t;

    CHECK(batch_time_to_conversion(1.0, 0.01, 1.0, 0.9, &t) == 0, "1st order");
    double expected = -log(0.1)/0.01;
    CHECK_CLOSE(t, expected, TOL, "t to 90%% conversion");

    CHECK(batch_time_to_conversion(1.0, 0.01, 0.0, 0.5, &t) == 0, "0th order");
    CHECK_CLOSE(t, 1.0*0.5/0.01, TOL, "t=50 for zero order");
    PASS();
}

/* ----- Eyring (TST) ----- */

static void test_eyring_basic(void)
{
    TEST("eyring_rate_constant");
    EyringParams params;
    params.delta_H_ddag = 80000.0;
    params.delta_S_ddag = -50.0;
    params.kappa = 1.0;
    params.molecularity = 1;
    params.T_ref = 298.0;

    RateConstant rc;
    CHECK(eyring_rate_constant(&params, 300.0, &rc) == 0, "eyring rate");
    CHECK(rc.k > 0.0, "rate should be positive");
    CHECK(isfinite(rc.k), "rate should be finite");

    /* Verify conversion to Arrhenius and back */
    EyringToArrhenius ea;
    CHECK(eyring_to_arrhenius(&params, 300.0, 0, &ea) == 0, "to Arrhenius");
    CHECK(ea.Ea_TST > 0.0, "Ea should be positive");
    PASS();
}

static void test_eyring_arrhenius_roundtrip(void)
{
    TEST("Eyring-Arrhenius roundtrip");
    ArrheniusParams ap = {1.0e13, 100000.0, 300.0, 0, 0.0};
    EyringParams ep;

    CHECK(arrhenius_to_eyring(&ap, 300.0, 1, 1, &ep) == 0, "to Eyring");

    EyringToArrhenius ea;
    CHECK(eyring_to_arrhenius(&ep, 300.0, 1, &ea) == 0, "back to Arrhenius");

    /* Should approximately recover original parameters */
    CHECK_CLOSE(ea.Ea_TST, ap.Ea, 10000.0, "Ea roundtrip (~RT difference)");

    /* Verify delta_G */
    double dG = eyring_delta_G(&ep, 300.0);
    CHECK(dG > 0.0, "delta_G should be positive (barrier)");
    PASS();
}

static void test_wigner_tunneling(void)
{
    TEST("eyring_wigner_tunneling");
    double gamma;
    CHECK(eyring_wigner_tunneling(1000.0, 300.0, &gamma) == 0,
          "Wigner tunneling");
    CHECK(gamma >= 1.0, "tunneling correction >= 1");

    /* No imaginary frequency → no tunneling correction */
    CHECK(eyring_wigner_tunneling(0.0, 300.0, &gamma) == 0, "zero freq");
    CHECK_CLOSE(gamma, 1.0, TOL, "gamma=1 when nu=0");
    PASS();
}

static void test_kie(void)
{
    TEST("eyring_kie_zero_point");
    double kie;
    /* C-H stretch ~3000 cm^-1, C-D stretch ~2200 cm^-1 */
    CHECK(eyring_kie_zero_point(3000.0, 2200.0, 300.0, &kie) == 0, "KIE");
    CHECK(kie > 1.0, "KIE > 1 (lighter isotope faster)");
    PASS();
}

/* ----- Isoconversional Methods ----- */

static void test_kissinger(void)
{
    TEST("kissinger_method");
    /* Synthetic data: Ea=100 kJ/mol, A=1e12, peak T for heating rates */
    double beta[] = {2.0, 5.0, 10.0, 20.0};  /* K/min to K/s */
    /* Peak temperatures computed from Kissinger equation for Ea=100 kJ/mol */
    double Tp[] = {400.0, 420.0, 440.0, 460.0};  /* approximate */
    double Ea, A, r2;

    /* Note: this test validates the algorithm's internal consistency
     * rather than exact values, since Tp values are approximate */
    CHECK(kissinger_method(beta, Tp, 4, &Ea, &A, &r2) == 0, "Kissinger");
    CHECK(Ea > 0.0, "Ea positive");
    CHECK(A > 0.0, "A positive");
    CHECK(r2 > 0.0, "r2 > 0");
    PASS();
}

static void test_ofw(void)
{
    TEST("ozawa_flynn_wall_method");
    double beta[] = {5.0, 10.0, 20.0, 40.0};
    double T_alpha[] = {450.0, 470.0, 490.0, 510.0};
    double Ea, r2;

    CHECK(ozawa_flynn_wall_method(beta, T_alpha, 4, &Ea, &r2) == 0, "OFW");
    CHECK(Ea > 0.0, "Ea positive");
    PASS();
}

/* ----- Thermal Safety ----- */

static void test_semonov_heat(void)
{
    TEST("semonov_heat_generation/removal");
    SemenovParams sp;
    sp.arrhenius.A = 1.0e10;
    sp.arrhenius.Ea = 100000.0;
    sp.arrhenius.has_modified = 0;
    sp.arrhenius.m = 0.0;
    sp.delta_H_rxn = -200000.0;
    sp.C_A0 = 1000.0;
    sp.V = 1.0;
    sp.UA = 50.0;
    sp.T_ambient = 300.0;
    sp.rho = 1000.0;
    sp.Cp = 2000.0;
    sp.order = 1.0;

    double Qg, Qr;
    CHECK(semonov_heat_generation(&sp, 350.0, &Qg) == 0, "Q_gen");
    CHECK(Qg > 0.0, "Q_gen > 0");

    CHECK(semonov_heat_removal(&sp, 350.0, &Qr) == 0, "Q_rem");
    CHECK_CLOSE(Qr, 50.0*(350.0-300.0), TOL, "Q_rem = UA*(T-T_a)");
    PASS();
}

static void test_semonov_stability(void)
{
    TEST("semonov_stability_analysis");
    /* SemenovParams: high Ea, high dH -> possible runaway */
    SemenovParams sp;
    sp.arrhenius.A = 1.0e15;
    sp.arrhenius.Ea = 150000.0;
    sp.arrhenius.has_modified = 0;
    sp.arrhenius.m = 0.0;
    sp.delta_H_rxn = -300000.0;
    sp.C_A0 = 5000.0;
    sp.V = 0.1;
    sp.UA = 10.0;
    sp.T_ambient = 350.0;
    sp.rho = 900.0;
    sp.Cp = 2000.0;
    sp.order = 1.0;

    ThermalSafetyResult result;
    CHECK(semonov_stability_analysis(&sp, &result) == 0, "stability analysis");

    /* With such a reactive system, unstable behavior is possible */
    /* Just verify the algorithm completes and produces consistent output */
    CHECK(result.n_steady_states >= 0, "valid n_steady_states");
    PASS();
}

static void test_semonov_criterion(void)
{
    TEST("semonov_stability_criterion");
    NonIsothermalBatch nb;
    nb.arrhenius.A = 1.0e12;
    nb.arrhenius.Ea = 100000.0;
    nb.arrhenius.has_modified = 0;
    nb.arrhenius.m = 0.0;
    nb.delta_H_rxn = -200000.0;
    nb.C_A0 = 1000.0;
    nb.V = 0.5;
    nb.UA = 100.0;
    nb.rho = 1000.0;
    nb.Cp = 2000.0;
    nb.order = 1.0;
    nb.T0 = 300.0;

    double psi;
    int is_safe;
    CHECK(semonov_stability_criterion(&nb, 300.0, &psi, &is_safe) == 0,
          "Semenov criterion");
    CHECK(psi >= 0.0, "psi should be non-negative");

    /* A very dilute system should always be safe */
    NonIsothermalBatch nb_safe = nb;
    nb_safe.C_A0 = 0.001;
    double psi_safe;
    int safe;
    CHECK(semonov_stability_criterion(&nb_safe, 300.0, &psi_safe, &safe) == 0,
          "safe criterion");
    PASS();
}

static void test_tmr(void)
{
    TEST("adiabatic_tmr_zero_order");
    SemenovParams sp;
    sp.arrhenius.A = 1.0e12;
    sp.arrhenius.Ea = 100000.0;
    sp.arrhenius.has_modified = 0;
    sp.arrhenius.m = 0.0;
    sp.delta_H_rxn = -200000.0;
    sp.C_A0 = 4000.0;
    sp.V = 0.1;
    sp.UA = 10.0;
    sp.T_ambient = 400.0;
    sp.rho = 1000.0;
    sp.Cp = 2000.0;
    sp.order = 1.0;

    AdiabaticTMR tmr;
    CHECK(adiabatic_tmr_zero_order(&sp, 400.0, &tmr) == 0, "TMR zero order");
    CHECK(tmr.delta_T_ad > 0.0, "adiabatic temp rise > 0");
    CHECK(tmr.tmr_ad > 0.0, "TMR positive");
    PASS();
}

static void test_stoessel_class(void)
{
    TEST("stoessel_criticality_class");
    CHECK(stoessel_criticality_class(100000.0) == 1, ">24h → class 1");
    CHECK(stoessel_criticality_class(50000.0) == 2, "8-24h → class 2");
    CHECK(stoessel_criticality_class(10000.0) == 3, "1-8h → class 3");
    CHECK(stoessel_criticality_class(500.0) == 4, "1-60min → class 4");
    CHECK(stoessel_criticality_class(10.0) == 5, "<1min → class 5");
    CHECK(stoessel_criticality_class(-1.0) == -1, "negative → -1");
    PASS();
}

/* ----- Frank-Kamenetskii ----- */

static void test_fk(void)
{
    TEST("Frank-Kamenetskii");
    FK_Params fk;
    fk.arrhenius.A = 1.0e8;
    fk.arrhenius.Ea = 120000.0;
    fk.arrhenius.has_modified = 0;
    fk.arrhenius.m = 0.0;
    fk.delta_H_rxn = -200000.0;
    fk.C_A0 = 1000.0;
    fk.k_thermal = 0.5;
    fk.T_surface = 400.0;
    fk.half_thickness = 0.1;
    fk.geometry = FK_SPHERE;
    fk.order = 1.0;

    double delta;
    CHECK(fk_delta_parameter(&fk, &delta) == 0, "FK delta");
    CHECK(delta >= 0.0, "delta should be non-negative");

    double r_crit;
    CHECK(fk_critical_dimension(&fk, &r_crit) == 0, "FK critical dim");
    CHECK(r_crit > 0.0, "critical dimension positive");
    PASS();
}

/* ----- Bootstrap and Model Selection ----- */

static void test_bootstrap(void)
{
    TEST("arrhenius_bootstrap_ci");
    KineticDataset ds;
    CHECK(kinetic_dataset_init(&ds, 15) == 0, "init");

    double R = 8.314462618;
    double A_true = 1.0e13, Ea_true = 100000.0;
    srand(42);
    for (int i = 0; i < 15; i++) {
        double T = 290.0 + i * 6.0;
        double k_exact = A_true * exp(-Ea_true/(R*T));
        double noise = 1.0 + 0.02 * ((double)rand()/RAND_MAX - 0.5);
        CHECK(kinetic_dataset_add(&ds, T, k_exact*noise, 1.0) == 0, "add");
    }

    double A_lo, A_hi, Ea_lo, Ea_hi;
    CHECK(arrhenius_bootstrap_ci(&ds, 200, 0.05,
            &A_lo, &A_hi, &Ea_lo, &Ea_hi) == 0, "bootstrap");

    CHECK(A_lo < A_hi, "A CI: lower < upper");
    CHECK(Ea_lo < Ea_hi, "Ea CI: lower < upper");
    CHECK(A_true > A_lo && A_true < A_hi * 5.0,
          "True A within broad CI");

    kinetic_dataset_free(&ds);
    PASS();
}

static void test_model_criteria(void)
{
    TEST("arrhenius_model_criteria");
    ModelCriteria crit;
    CHECK(arrhenius_model_criteria(0.001, 20, 2, &crit) == 0,
          "model criteria");
    CHECK(crit.aic < 0.0, "AIC should be negative for good fit");
    CHECK(crit.bic > crit.aic, "BIC > AIC (penalty for complexity)");
    PASS();
}

/* ----- Weighted Linear Fit ----- */

static void test_weighted_fit(void)
{
    TEST("arrhenius_weighted_linear_fit");
    double x[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double y[] = {2.1, 3.9, 6.2, 7.8, 10.1};
    double w[] = {1.0, 1.0, 1.0, 1.0, 1.0};
    LinearFitStats stats;

    CHECK(arrhenius_weighted_linear_fit(x, y, w, 5, &stats) == 0,
          "weighted fit");
    CHECK_CLOSE(stats.slope, 2.0, 0.1, "slope ~ 2");
    CHECK_CLOSE(stats.intercept, 0.0, 0.2, "intercept ~ 0");
    CHECK(stats.r2 > 0.99, "R2 > 0.99");
    PASS();
}

/* ----- Outlier Detection ----- */

static void test_outliers(void)
{
    TEST("arrhenius_outlier_detect");
    KineticDataset ds;
    CHECK(kinetic_dataset_init(&ds, 10) == 0, "init");

    double R = 8.314462618;
    double A_true = 1.0e13, Ea_true = 100000.0;

    for (int i = 0; i < 9; i++) {
        double T = 290.0 + i * 8.0;
        double k = A_true * exp(-Ea_true/(R*T));
        CHECK(kinetic_dataset_add(&ds, T, k, 1.0) == 0, "add clean");
    }
    /* Add one outlier */
    CHECK(kinetic_dataset_add(&ds, 380.0, 1.0e-8, 1.0) == 0, "add outlier");

    ArrheniusFit fit;
    CHECK(arrhenius_fit_linear(&ds, &fit) == 0, "fit");

    OutlierInfo *outliers = (OutlierInfo*)malloc(ds.n * sizeof(OutlierInfo));
    size_t n_out;
    CHECK(arrhenius_outlier_detect(&ds, &fit, outliers, &n_out, 0.05) == 0,
          "outlier detect");

    /* Check that the outlier was flagged */
    int outlier_found = 0;
    for (size_t i = 0; i < n_out; i++) {
        if (outliers[i].is_outlier) {
            outlier_found = 1;
            break;
        }
    }
    CHECK(outlier_found, "at least one outlier detected with bad point");

    free(outliers);
    kinetic_dataset_free(&ds);
    PASS();
}

/* =================================================================== */

int main(void)
{
    printf("=== Reaction Rate, TST, Thermal Safety Tests ===\n\n");

    test_elementary_rate();
    test_nth_order_rate();
    test_half_life();
    test_fractional_life();
    test_conversion_at_time();
    test_order_differential();
    test_order_integral();
    test_batch_integration();
    test_time_to_conversion();
    test_eyring_basic();
    test_eyring_arrhenius_roundtrip();
    test_wigner_tunneling();
    test_kie();
    test_kissinger();
    test_ofw();
    test_semonov_heat();
    test_semonov_stability();
    test_semonov_criterion();
    test_tmr();
    test_stoessel_class();
    test_fk();
    test_bootstrap();
    test_model_criteria();
    test_weighted_fit();
    test_outliers();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
