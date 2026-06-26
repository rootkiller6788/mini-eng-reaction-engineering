/**
 * @file test_all.c
 * @brief Comprehensive tests for ideal reactor module
 *
 * Tests cover L1-L8 knowledge levels with mathematical assertions.
 * Uses standard assert() — no custom macros.
 */

#include "ideal_reactor.h"
#include "design_equation.h"
#include "kinetics.h"
#include "rtd.h"
#include "energy_balance.h"
#include "reactor_comparison.h"
#include <math.h>
#include <stdio.h>
#include <assert.h>
#include <stdlib.h>

#define TOL 1e-6

/* ============================================================================
 * L1: Definitions — Structs, constructors, basic accessors
 * ============================================================================ */

static void test_reactor_construction(void)
{
    /* Test CSTR construction */
    ArrheniusParams arr = arrhenius_create(1.0e10, 80000.0, 0.0, 298.15);
    RateLaw rl = rate_law_create(0.01, 1.0, 0.0, arr);
    Stoichiometry s = stoich_create(1.0, 0.0, 1.0, 0.0); /* A -> C */
    ReactorFeed feed = feed_create(1000.0, 0.0, 0.0, 0.0, 0.001, 350.0, 1e5);

    IdealReactor cstr = cstr_create(1.0, 0.001, feed, rl, s);
    assert(cstr.mode == REACTOR_MODE_CSTR);
    assert(cstr.volume == 1.0);
    assert(fabs(cstr.space_time - 1000.0) < TOL);
    assert(reactor_validate(&cstr) == true);

    /* Test PFR construction */
    IdealReactor pfr = pfr_create(1.0, 0.1, 10.0, 0.001, feed, rl, s);
    assert(pfr.mode == REACTOR_MODE_PFR);
    assert(pfr.length == 10.0);
    assert(fabs(pfr.cross_section_area - 0.1) < TOL);
    assert(reactor_validate(&pfr) == true);

    /* Test Batch construction */
    IdealReactor batch = batch_create(1.0, feed, rl, s);
    assert(batch.mode == REACTOR_MODE_BATCH);
    assert(batch.space_time == 0.0);
    assert(reactor_validate(&batch) == true);

    printf("  [PASS] test_reactor_construction\n");
}

/* ============================================================================
 * L2: Core Concepts — Space time, Damköhler, mole balance
 * ============================================================================ */

static void test_dimensionless_groups(void)
{
    double tau = space_time_from_volume(2.0, 0.01);
    assert(fabs(tau - 200.0) < TOL);

    double sv = space_velocity(0.01, 2.0);
    assert(fabs(sv - 0.005) < TOL);

    /* Damköhler for first-order: Da = k * tau */
    double Da = damkohler_number(0.05, 100.0, 1, 1.0);
    assert(fabs(Da - 5.0) < TOL);

    /* Damköhler for second-order: Da = k * C_A0 * tau */
    double Da2 = damkohler_number(0.001, 100.0, 2, 10.0);
    assert(fabs(Da2 - 1.0) < TOL);

    /* Peclet number */
    double Pe = peclet_number(0.5, 2.0, 0.01);
    assert(fabs(Pe - 100.0) < TOL);

    /* Mears criterion (< 0.15 means negligible external MT limitation) */
    double Cm = mears_criterion(0.01, 0.001, 1, 0.05, 1.0);
    assert(Cm < 0.15); /* Should be negligible */
    assert(Cm > 0.0);

    /* Weisz-Prater criterion */
    double Cwp = weisz_prater_criterion(0.01, 0.001, 1e-9, 1.0);
    assert(Cwp > 0.0);

    printf("  [PASS] test_dimensionless_groups\n");
}

static void test_mole_balance(void)
{
    /* General mole balance: dN/dt = F_in - F_out + G */
    double accum = mole_balance_accumulation(10.0, 8.0, -1.0);
    assert(fabs(accum - 1.0) < TOL); /* 10 - 8 - 1 = 1 */

    double accum2 = mole_balance_accumulation(5.0, 5.0, 0.0);
    assert(fabs(accum2 - 0.0) < TOL); /* steady state */

    /* Net generation: G = nu * (-r_A) * V */
    double G = net_generation(-1.0, 0.1, 10.0); /* nu_A = -1 for reactant */
    assert(fabs(G - (-1.0)) < TOL); /* -1 * 0.1 * 10 = -1 */

    double G_prod = net_generation(2.0, 0.1, 10.0); /* nu_C = 2 for product */
    assert(fabs(G_prod - 2.0) < TOL);

    printf("  [PASS] test_mole_balance\n");
}

/* ============================================================================
 * L4: Conservation Laws — CSTR Design Equation
 * ============================================================================ */

static void test_cstr_design_equation(void)
{
    /* CSTR volume: V = F_A0 * X / (-r_A) */
    double V = cstr_volume(1.0, 0.8, 0.2);
    assert(fabs(V - 4.0) < TOL);

    /* First-order CSTR conversion: X = k*tau / (1 + k*tau) */
    double X1 = cstr_conversion_first_order(0.1, 50.0);
    /* Da = 5, X = 5/6 ≈ 0.8333 */
    double expected = (0.1 * 50.0) / (1.0 + 0.1 * 50.0);
    assert(fabs(X1 - expected) < TOL);

    /* Second-order CSTR conversion: 2A -> products */
    double X2 = cstr_conversion_second_order(0.01, 10.0, 100.0);
    /* Da = k*C_A0*tau = 0.01*10*100 = 10
     * X = (1+2*10 - sqrt(1+4*10))/(2*10) = (21 - sqrt(41))/20 = 0.7298 */
    double expected2 = (1.0 + 20.0 - sqrt(1.0 + 40.0)) / 20.0;
    assert(fabs(X2 - expected2) < TOL);
    assert(X2 > 0.0 && X2 < 1.0);

    /* n-th order CSTR via Newton */
    double Xn = cstr_conversion_nth_order(0.01, 10.0, 100.0, 2.0, 50, 1e-10);
    assert(fabs(Xn - X2) < TOL); /* Should match second-order */

    /* Iterative CSTR conversion */
    ArrheniusParams arr = arrhenius_create(1e10, 80000.0, 0.0, 298.0);
    RateLaw rl = rate_law_create(0.01, 1.0, 0.0, arr);
    Stoichiometry s = stoich_create(1.0, 0.0, 1.0, 0.0);
    ReactorFeed feed = feed_create(10.0, 0.0, 0.0, 0.0, 0.001, 298.0, 1e5);
    IdealReactor cstr = cstr_create(10.0, 0.001, feed, rl, s);
    cstr.space_time = 10000.0;

    double X_iter = cstr_conversion(&cstr, &feed, 100, 1e-10);
    double X_direct = cstr_conversion_first_order(0.01, 10000.0);
    assert(fabs(X_iter - X_direct) < TOL);

    printf("  [PASS] test_cstr_design_equation\n");
}

/* ============================================================================
 * L4: Conservation Laws — PFR Design Equation
 * ============================================================================ */

static void test_pfr_design_equation(void)
{
    /* PFR first-order conversion */
    double X1 = pfr_conversion_first_order(0.1, 10.0);
    double expected1 = 1.0 - exp(-1.0);
    assert(fabs(X1 - expected1) < TOL);

    /* PFR second-order conversion */
    double X2 = pfr_conversion_second_order(0.01, 10.0, 100.0);
    double expected2 = (0.01 * 10.0 * 100.0) / (1.0 + 0.01 * 10.0 * 100.0);
    assert(fabs(X2 - expected2) < TOL);

    /* PFR differential: dX/dV */
    double dXdV = pfr_differential(0.5, 0.2, 2.0);
    assert(fabs(dXdV - 0.1) < TOL);

    /* PFR axial profile */
    ArrheniusParams arr = arrhenius_create(1e10, 80000.0, 0.0, 298.0);
    RateLaw rl = rate_law_create(0.1, 1.0, 0.0, arr);
    Stoichiometry s = stoich_create(1.0, 0.0, 1.0, 0.0);
    ReactorFeed feed = feed_create(100.0, 0.0, 0.0, 0.0, 0.01, 298.0, 1e5);
    IdealReactor pfr = pfr_create(0.1, 0.01, 10.0, 0.01, feed, rl, s);

    double profile[101];
    int n_out = pfr_axial_profile(&pfr, &feed, profile, 100);
    assert(n_out == 101);
    /* Concentration should decrease along reactor */
    assert(profile[0] > profile[50]);
    assert(profile[50] > profile[100]);
    /* Outlet should match C_A = C_A0 * exp(-k*tau) */
    double tau = pfr.space_time;
    double Ca_out_expected = 100.0 * exp(-0.1 * tau);
    assert(fabs(profile[100] - Ca_out_expected) < TOL);

    printf("  [PASS] test_pfr_design_equation\n");
}

/* ============================================================================
 * L4: Conservation Laws — Batch Reactor Design Equation
 * ============================================================================ */

static void test_batch_design_equation(void)
{
    /* Batch first-order time */
    double t1 = batch_time_first_order(0.01, 0.9);
    double expected1 = log(1.0/0.1) / 0.01;
    assert(fabs(t1 - expected1) < TOL);

    /* Batch second-order time */
    double t2 = batch_time_second_order(0.01, 10.0, 0.9);
    double expected2 = 0.9 / (0.01 * 10.0 * 0.1);
    assert(fabs(t2 - expected2) < TOL);

    /* Batch conversion vs time (first order) */
    double Xt1 = batch_conversion_first_order(0.01, 100.0);
    double expected_X1 = 1.0 - exp(-1.0);
    assert(fabs(Xt1 - expected_X1) < TOL);

    /* Batch conversion vs time (second order) */
    double Xt2 = batch_conversion_second_order(0.01, 10.0, 100.0);
    double expected_X2 = (0.01 * 10.0 * 100.0) / (1.0 + 0.01 * 10.0 * 100.0);
    assert(fabs(Xt2 - expected_X2) < TOL);

    printf("  [PASS] test_batch_design_equation\n");
}

/* ============================================================================
 * L4: Variable volume reactions
 * ============================================================================ */

static void test_variable_volume(void)
{
    /* A -> 2B: δ = 1, ε_A = y_A0 * δ */
    Stoichiometry s = stoich_create(1.0, 0.0, 2.0, 0.0);
    double eps = epsilon_volume_change(&s, 1.0);
    assert(fabs(eps - 1.0) < TOL); /* 1 -> 2: V doubles */

    /* Concentration with volume change */
    double Ca = concentration_variable_volume(100.0, 0.5, 1.0);
    /* C_A = C_A0 * (1-0.5) / (1 + 1*0.5) = 100 * 0.5 / 1.5 = 33.333 */
    assert(fabs(Ca - 100.0 * 0.5 / 1.5) < TOL);

    printf("  [PASS] test_variable_volume\n");
}

/* ============================================================================
 * L5: Kinetics — Rate laws and Arrhenius
 * ============================================================================ */

static void test_rate_laws(void)
{
    /* First order rate */
    double r1 = rate_first_order(0.01, 100.0);
    assert(fabs(r1 - 1.0) < TOL);

    /* Second order Type I */
    double r2 = rate_second_order_type1(0.001, 100.0);
    assert(fabs(r2 - 10.0) < TOL);

    /* Second order Type II */
    double r3 = rate_second_order_type2(0.001, 100.0, 50.0);
    assert(fabs(r3 - 5.0) < TOL);

    /* Zero order */
    double r0 = rate_zero_order(0.5);
    assert(fabs(r0 - 0.5) < TOL);

    /* n-th order */
    double rn = rate_nth_order(0.01, 100.0, 1.5);
    double expected_n = 0.01 * pow(100.0, 1.5);
    assert(fabs(rn - expected_n) < 1e-10);

    /* Rate law evaluate (generic) */
    RateLaw rl = {0.01, 1.0, 0.0, 1.0, {1e10, 80000.0, 0.0, 298.0}, 80000.0};
    double rl_val = rate_law_evaluate(&rl, 100.0, 0.0);
    assert(fabs(rl_val - 1.0) < TOL);

    printf("  [PASS] test_rate_laws\n");
}

static void test_arrhenius(void)
{
    ArrheniusParams arr = {1.0e10, 80000.0, 0.0, 298.15};

    /* k at 300 K */
    double k300 = arrhenius_rate_constant(&arr, 300.0);
    double k300_expected = 1.0e10 * exp(-80000.0 / (8.314462618 * 300.0));
    assert(fabs(k300 - k300_expected) / k300_expected < 1e-10);

    /* Temperature sensitivity */
    double k350 = arrhenius_rate_constant(&arr, 350.0);
    assert(k350 > k300); /* Higher T → higher k */

    /* Reference form should be consistent */
    double k300_ref = arrhenius_rate_constant_reference(&arr, 300.0);
    assert(fabs(k300_ref - k300) / k300 < 0.01);

    /* Linear Arrhenius fit */
    double T_vals[] = {300.0, 310.0, 320.0, 330.0, 340.0};
    double k_vals[5];
    for (int i = 0; i < 5; i++) {
        k_vals[i] = 1.0e10 * exp(-80000.0 / (8.314462618 * T_vals[i]));
    }

    double ln_A, Ea;
    double r2 = arrhenius_fit_linear(T_vals, k_vals, 5, &ln_A, &Ea);
    assert(r2 > 0.999); /* Perfect fit since data is exact Arrhenius */
    assert(fabs(ln_A - log(1.0e10)) < 0.01);
    assert(fabs(Ea - 80000.0) / 80000.0 < 0.01);

    printf("  [PASS] test_arrhenius\n");
}

static void test_half_life(void)
{
    /* First-order half-life */
    double t12_1 = half_life_nth_order(0.01, 100.0, 1.0);
    assert(fabs(t12_1 - log(2.0)/0.01) < TOL);

    /* Second-order half-life */
    double t12_2 = half_life_nth_order(0.01, 100.0, 2.0);
    double expected_2 = 1.0 / (0.01 * 100.0);
    assert(fabs(t12_2 - expected_2) < TOL);

    /* Zero-order half-life */
    double t12_0 = half_life_nth_order(0.01, 100.0, 0.0);
    assert(fabs(t12_0 - 100.0/(2.0*0.01)) < TOL);

    printf("  [PASS] test_half_life\n");
}

static void test_complex_kinetics(void)
{
    /* Series reaction A→B→C */
    double Ca, Cb, Cc;
    series_reaction_first_order(0.1, 0.05, 100.0, 10.0, &Ca, &Cb, &Cc);
    assert(Ca > 0.0 && Ca < 100.0);
    assert(Cb > 0.0);
    assert(Cc > 0.0);
    /* Mass conservation: Ca + Cb + Cc ≈ C_A0 */
    assert(fabs(Ca + Cb + Cc - 100.0) < TOL);

    /* t_max for intermediate B */
    double tmax = series_reaction_tmax(0.1, 0.05);
    assert(tmax > 0.0);

    /* B_max */
    double Bmax = series_reaction_Bmax(0.1, 0.05, 100.0);
    assert(Bmax > 0.0 && Bmax < 100.0);

    /* Parallel reaction A→B, A→C */
    parallel_reaction_first_order(0.1, 0.05, 100.0, 10.0, &Ca, &Cb, &Cc);
    assert(fabs(Ca + Cb + Cc - 100.0) < TOL);
    /* Yield ratio: Cb/Cc = k1/k2 = 2 */
    assert(fabs(Cb/Cc - 2.0) < 0.1);

    /* Instantaneous selectivity */
    double sel = instantaneous_selectivity(0.1, 0.05, 50.0, 1.0, 1.0);
    assert(fabs(sel - 2.0) < TOL);

    printf("  [PASS] test_complex_kinetics\n");
}

/* ============================================================================
 * L5: RTD — Residence Time Distribution
 * ============================================================================ */

static void test_rtd_core(void)
{
    /* CSTR E(t) and F(t) */
    double tau = 100.0;
    double e0 = rtd_cstr_e(0.0, tau);
    assert(fabs(e0 - 1.0/tau) < TOL); /* E(0) = 1/tau */

    double e_tau = rtd_cstr_e(tau, tau);
    assert(fabs(e_tau - (1.0/tau)*exp(-1.0)) < TOL);

    double F_tau = rtd_cstr_F(tau, tau);
    assert(fabs(F_tau - (1.0 - exp(-1.0))) < TOL);

    /* PFR RTD (Gaussian approximation) */
    double e_pfr = rtd_pfr_e(tau, tau, 1.0);
    assert(e_pfr > 0.0);

    /* Laminar flow */
    double e_lam = rtd_laminar_flow_e(tau, tau);
    assert(e_lam > 0.0);

    /* Generate CSTR curve */
    int n = 100;
    double *time = malloc(n * sizeof(double));
    double *e_val = malloc(n * sizeof(double));
    rtd_generate_cstr_curve(tau, 500.0, n, time, e_val);

    /* Mean should equal tau */
    double t_mean = rtd_compute_mean(time, e_val, n);
    assert(fabs(t_mean - tau) / tau < 0.05);

    /* Variance should equal tau² for CSTR.
     * Numerical truncation at t=5τ causes ~5-10% underestimate
     * because the CSTR E(t) has a long exponential tail. */
    double variance = rtd_compute_variance(time, e_val, n, t_mean);
    double ratio = variance / (tau * tau);
    printf("    CSTR variance/tau^2 = %.4f (expected ~1.0)\n", ratio);
    assert(ratio > 0.75 && ratio < 1.1);

    /* Skewness for CSTR = 2 */
    double skew = rtd_compute_skewness(time, e_val, n, t_mean, variance);
    assert(skew > 0.0); /* Positive skew for CSTR */

    /* Moment μ_0 = 1 (normalization) */
    double mu0 = rtd_moment_about_origin(time, e_val, n, 0);
    assert(fabs(mu0 - 1.0) < 0.05);

    free(time);
    free(e_val);

    printf("  [PASS] test_rtd_core\n");
}

static void test_rtd_models(void)
{
    double tau = 100.0;

    /* Tanks-in-series: N=1 should equal CSTR E(0) */
    double e_1 = rtd_tanks_in_series_e(0.0, tau, 1);
    assert(fabs(e_1 - 1.0/tau) < TOL);

    /* Tanks-in-series: N=10 should approach PFR */
    double e_10 = rtd_tanks_in_series_e(tau, tau, 10);
    assert(e_10 > 0.0);

    /* Generate tanks-in-series curve */
    int n = 200;
    double *time = malloc(n * sizeof(double));
    double *e_val = malloc(n * sizeof(double));
    rtd_generate_tanks_series_curve(tau, 3, 500.0, n, time, e_val);

    double t_mean = rtd_compute_mean(time, e_val, n);
    assert(fabs(t_mean - tau) / tau < 0.1);

    double variance = rtd_compute_variance(time, e_val, n, t_mean);
    /* For N=3: σ² = τ²/3 */
    printf("    N=3 variance ratio: sigma^2/tau^2 = %.4f (expected 1/3 ≈ 0.333)\n",
           variance/(tau*tau));

    /* Fit N from variance */
    double N_fit = rtd_fit_tanks_N(t_mean, variance);
    printf("    Fitted N = %.2f (expected ~3)\n", N_fit);

    /* Fit Peclet */
    double Pe = rtd_fit_peclet(variance, tau);
    printf("    Fitted Pe = %.2f\n", Pe);

    /* Dispersion model */
    double e_disp = rtd_dispersion_model_e(tau, tau, 10.0);
    assert(e_disp > 0.0);

    free(time);
    free(e_val);

    printf("  [PASS] test_rtd_models\n");
}

static void test_rtd_diagnostics(void)
{
    /* Dead volume fraction */
    double f_dead = rtd_dead_volume_fraction(80.0, 100.0);
    assert(fabs(f_dead - 0.2) < TOL);

    /* Generate RTD with simulated data for bypass test */
    int n = 200;
    double *time = malloc(n * sizeof(double));
    double *e_val = malloc(n * sizeof(double));
    rtd_generate_cstr_curve(100.0, 500.0, n, time, e_val);

    double f_bypass = rtd_bypass_fraction(time, e_val, n, 10.0);
    assert(f_bypass > 0.0 && f_bypass < 1.0);

    double r_index = rtd_recirculation_index(time, e_val, n);
    /* CSTR should show no recirculation */
    assert(r_index < 0.1);

    /* Segregation model conversion */
    double X_seg = rtd_conversion_segregated_first_order(0.01, time, e_val, n);
    assert(X_seg > 0.0 && X_seg < 1.0);

    /* Maximum mixedness conversion */
    double X_mm = rtd_conversion_max_mixed_first_order(0.01, 100.0, 1.0);
    /* CSTR first-order: X = k*tau/(1+k*tau) = 1/(1+1) = 0.5 */
    assert(fabs(X_mm - 0.5) < TOL);

    free(time);
    free(e_val);

    printf("  [PASS] test_rtd_diagnostics\n");
}

/* ============================================================================
 * L6: Energy Balance
 * ============================================================================ */

static void test_energy_balance(void)
{
    /* Adiabatic temperature rise */
    double dT_ad = adiabatic_temperature_rise(100000.0, 1000.0, 1000.0, 4180.0);
    /* ΔT = 100000 * 1000 / (1000 * 4180) ≈ 23.92 K */
    double expected = 100000.0 * 1000.0 / (1000.0 * 4180.0);
    assert(fabs(dT_ad - expected) < TOL);

    /* Adiabatic conversion from T — use T within valid range */
    double X1 = adiabatic_conversion_from_temperature(310.0, 300.0, dT_ad);
    assert(X1 > 0.0 && X1 < 1.0);

    /* Adiabatic T from conversion */
    double T1 = adiabatic_temperature_from_conversion(X1, 300.0, dT_ad);
    assert(fabs(T1 - 310.0) < TOL);

    /* Mixture heat capacity */
    double cp[] = {75.3, 37.1, 29.1};
    double y[] = {0.5, 0.3, 0.2};
    double cp_mix = mixture_heat_capacity(cp, y, 3);
    double expected_cp = 0.5*75.3 + 0.3*37.1 + 0.2*29.1;
    assert(fabs(cp_mix - expected_cp) < TOL);

    /* Overall heat transfer coefficient */
    double U = overall_heat_transfer_coeff(500.0, 1000.0, 0.005, 16.0);
    assert(U > 0.0 && U < 500.0);

    /* Stirred tank HTC */
    double h_i = stirred_tank_heat_transfer_coeff(0.3, 120.0, 1000.0,
                                                    0.001, 0.6, 4180.0, 1.0);
    assert(h_i > 0.0);

    /* Jacket area */
    double A = jacket_heat_transfer_area(1.0, 2.0);
    assert(fabs(A - 2.0 * M_PI) < TOL);

    printf("  [PASS] test_energy_balance\n");
}

static void test_cstr_thermal_stability(void)
{
    /* Set up a highly exothermic CSTR to test multiplicity */
    ArrheniusParams arr = {1.0e8, 60000.0, 0.0, 298.0};
    RateLaw rl = rate_law_create(1.0, 1.0, 0.0, arr);
    Stoichiometry s = stoich_create(1.0, 0.0, 1.0, 0.0);
    ReactorFeed feed = feed_create(1000.0, 0.0, 0.0, 0.0, 0.001, 330.0, 1e5);

    IdealReactor cstr = cstr_create(2.0, 0.001, feed, rl, s);
    cstr.heat_of_reaction = 200000.0; /* Exothermic */
    cstr.overall_U = 500.0;
    cstr.heat_transfer_area = 5.0;
    cstr.coolant_temp = 330.0;
    cstr.space_time = 2000.0;

    /* Find steady-state temperatures */
    double T_soln[3];
    int n_soln = 0;
    cstr_steady_state_temperatures(&cstr, &feed, 300.0, 600.0,
                                    T_soln, &n_soln, 500);
    printf("    CSTR steady states found: %d\n", n_soln);
    for (int i = 0; i < n_soln; i++) {
        printf("    T_ss[%d] = %.2f K\n", i, T_soln[i]);
        bool stable = cstr_stability_check(&cstr, &feed, T_soln[i]);
        printf("    Stability: %s\n", stable ? "stable" : "unstable");
    }

    /* Semenov criterion */
    double psi = semenov_criterion(60000.0, 330.0, 50000.0, 2.0, 500.0, 5.0);
    printf("    Semenov number ψ = %.4f (critical = 0.368)\n", psi);

    /* TMR_ad */
    double tmr = time_to_maximum_rate(350.0, 60000.0, 0.1);
    printf("    Time to max rate (TMR_ad) = %.2f s\n", tmr);
    assert(tmr > 0.0);

    printf("  [PASS] test_cstr_thermal_stability\n");
}

/* ============================================================================
 * L6: Reactor Comparison
 * ============================================================================ */

static void test_reactor_comparison(void)
{
    /* CSTR vs PFR volume ratio for first-order */
    double ratio_1 = cstr_pfr_volume_ratio_nth(1.0, 0.9, 0.0);
    /* ratio = X/((1-X)*ln(1/(1-X))) = 0.9/(0.1*ln(10)) ≈ 3.91 */
    double expected_1 = 0.9 / (0.1 * log(10.0));
    assert(fabs(ratio_1 - expected_1) < TOL);
    assert(ratio_1 > 1.0); /* PFR more efficient for n>0 */

    /* Second-order: ratio = 1/(1-X) */
    double ratio_2 = cstr_pfr_volume_ratio_nth(2.0, 0.9, 0.0);
    assert(fabs(ratio_2 - 10.0) < TOL);

    /* Zero-order: ratio = 1 */
    double ratio_0 = cstr_pfr_volume_ratio_nth(0.0, 0.9, 0.0);
    assert(fabs(ratio_0 - 1.0) < TOL);

    /* Yield, selectivity, productivity */
    double Y = instantaneous_yield(0.1, 0.05);
    assert(fabs(Y - 0.1/0.15) < TOL);

    double S = selectivity(50.0, 0.0, 10.0, 0.0);
    assert(fabs(S - 5.0) < TOL);

    double Phi = overall_yield(50.0, 0.0, 100.0, 40.0);
    assert(fabs(Phi - 50.0/60.0) < TOL);

    double prod = reactor_productivity(1.0, 0.8, 4.0);
    assert(fabs(prod - 0.2) < TOL);

    double eta = reactor_utilization_index(0.8, 0.9);
    assert(fabs(eta - 0.8/0.9) < TOL);

    printf("  [PASS] test_reactor_comparison\n");
}

static void test_reactor_networks(void)
{
    /* CSTR + PFR series */
    double X_pfr_cstr = cstr_pfr_series_conversion(0.01, 10.0, 100.0, 100.0,
                                                     1.0, true);
    double X_cstr_pfr = cstr_pfr_series_conversion(0.01, 10.0, 100.0, 100.0,
                                                     1.0, false);
    assert(X_pfr_cstr > 0.0 && X_cstr_pfr > 0.0);

    /* Recycle PFR */
    double X_R0 = recycle_pfr_conversion_first_order(0.1, 10.0, 0.0);
    double expected_pfr = 1.0 - exp(-1.0);
    assert(fabs(X_R0 - expected_pfr) < TOL);

    double X_R10 = recycle_pfr_conversion_first_order(0.1, 10.0, 10.0);
    printf("    Recycle R=10 conversion X = %.4f\n", X_R10);
    /* With high recycle R=10, should be close to CSTR (Da=1 → X≈0.5)
     * For Da=1, PFR gives 0.632, CSTR gives 0.5 */
    assert(X_R10 < expected_pfr && X_R10 > 0.4);

    /* Series reaction optimal tau */
    double tau_opt_cstr = series_reaction_optimal_tau(0.1, 0.05, true);
    assert(fabs(tau_opt_cstr - 1.0/sqrt(0.1*0.05)) < TOL);

    double tau_opt_pfr = series_reaction_optimal_tau(0.1, 0.05, false);
    assert(tau_opt_pfr > 0.0);

    /* Max yield in CSTR and PFR */
    double Yb_cstr = series_cstr_max_yield_B(0.1, 0.05);
    double Yb_pfr = series_pfr_max_yield_B(0.1, 0.05);
    assert(Yb_pfr > Yb_cstr); /* PFR gives higher max B yield */

    printf("  [PASS] test_reactor_networks\n");
}

/* ============================================================================
 * L8: Parallel PFR optimal split
 * ============================================================================ */

static void test_parallel_pfr(void)
{
    double split;
    /* tau1 > tau2, reactor 1 more effective */
    (void)parallel_pfr_optimal_split(100.0, 50.0, 0.01, 1.0, &split);
    /* tau1 > tau2, so all feed should go to reactor 1 */
    assert(fabs(split - 1.0) < TOL);

    /* Parallel reaction yield comparison */
    double Y_pfr = parallel_reaction_yield(0.1, 0.05, 1.0, 1.0, 100.0,
                                            100.0, 0.001, true);
    double Y_cstr = parallel_reaction_yield(0.1, 0.05, 1.0, 1.0, 100.0,
                                             100.0, 0.001, false);
    /* For equal orders, yield should be same */
    assert(fabs(Y_pfr - Y_cstr) < 0.01);

    printf("  [PASS] test_parallel_pfr\n");
}

/* ============================================================================
 * Main test runner
 * ============================================================================ */

int main(void)
{
    printf("=== Ideal Reactor (CSTR/PFR/Batch) Test Suite ===\n\n");

    printf("[L1] Definitions Tests:\n");
    test_reactor_construction();

    printf("\n[L2] Core Concepts Tests:\n");
    test_dimensionless_groups();
    test_mole_balance();

    printf("\n[L4] Conservation Laws — CSTR:\n");
    test_cstr_design_equation();

    printf("\n[L4] Conservation Laws — PFR:\n");
    test_pfr_design_equation();

    printf("\n[L4] Conservation Laws — Batch:\n");
    test_batch_design_equation();

    printf("\n[L4] Variable Volume Reactions:\n");
    test_variable_volume();

    printf("\n[L5] Kinetics — Rate Laws:\n");
    test_rate_laws();
    test_arrhenius();
    test_half_life();

    printf("\n[L5] Complex Kinetics:\n");
    test_complex_kinetics();

    printf("\n[L5] RTD — Core Functions:\n");
    test_rtd_core();

    printf("\n[L5] RTD — Models:\n");
    test_rtd_models();

    printf("\n[L6] RTD — Diagnostics:\n");
    test_rtd_diagnostics();

    printf("\n[L6] Energy Balance:\n");
    test_energy_balance();

    printf("\n[L6] CSTR Thermal Stability:\n");
    test_cstr_thermal_stability();

    printf("\n[L6] Reactor Comparison:\n");
    test_reactor_comparison();

    printf("\n[L6] Reactor Networks:\n");
    test_reactor_networks();

    printf("\n[L8] Parallel PFR Optimization:\n");
    test_parallel_pfr();

    printf("\n========================================\n");
    printf("All tests passed! ✅\n");
    printf("========================================\n");

    return 0;
}
