/**
 * @file design_equation.c
 * @brief Implementation of mole balance design equations for CSTR, PFR, Batch
 *
 * Knowledge coverage:
 *   L4 — General mole balance, net generation
 *   L5 — CSTR design (volume, conversion for 0th/1st/2nd/n-th order)
 *   L5 — PFR design (volume by integration, conversion by RK4, analytic solutions)
 *   L5 — Batch design (reaction time, conversion vs time for 0/1st/2nd order)
 *   L5 — Variable volume (epsilon) corrections for gas-phase reactions
 *   L6 — Levenspiel plot construction and integration
 *
 * Reference: Levenspiel (1999) Ch. 5-6
 */

#include "design_equation.h"
#include "kinetics.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * L4: General mole balance and net generation
 * ========================================================================== */

double mole_balance_accumulation(double inlet_flow, double outlet_flow,
                                  double generation)
{
    /* dN_j/dt = F_j0 - F_j + G_j */
    return inlet_flow - outlet_flow + generation;
}

double net_generation(double stoich_coeff, double reaction_rate, double volume)
{
    /* G_j = nu_j * (-r_A) * V
     * nu_j < 0 for reactants, nu_j > 0 for products */
    return stoich_coeff * reaction_rate * volume;
}

/* ==========================================================================
 * L5: CSTR Design Equations
 * ========================================================================== */

double cstr_volume(double molar_feed_A, double conversion, double rate_at_exit)
{
    /* V = F_A0 * X / (-r_A) */
    if (rate_at_exit <= 0.0) return INFINITY;
    return molar_feed_A * conversion / rate_at_exit;
}

double cstr_conversion(const IdealReactor *reactor, const ReactorFeed *feed,
                        int max_iter, double tol)
{
    /* For non-zero-order, solve X = k * C_A0^{n-1} * tau * (1-X)^n
     * via fixed-point iteration:
     * X_{k+1} = Da * (1 - X_k)^n
     * where Da = k * C_A0^{n-1} * tau */
    if (!reactor || !feed) return 0.0;
    if (reactor->mode != REACTOR_MODE_CSTR) return 0.0;

    double k = reactor->rate_law.rate_constant;
    double n = reactor->rate_law.overall_order;
    double Ca0 = feed->concentration_A;
    double tau = reactor->space_time;

    if (n == 1.0) {
        return cstr_conversion_first_order(k, tau);
    }
    if (n == 2.0 && reactor->rate_law.order_B == 0.0) {
        return cstr_conversion_second_order(k, Ca0, tau);
    }

    /* General n-th order: fixed-point iteration */
    double Da = k * pow(Ca0, n - 1.0) * tau;
    double X = 0.5; /* Initial guess */

    for (int i = 0; i < max_iter; i++) {
        double X_new = Da * pow(1.0 - X, n);
        if (X_new > 1.0) X_new = 0.99;
        if (X_new < 0.0) X_new = 0.0;
        if (fabs(X_new - X) < tol) return X_new;
        X = X_new;
    }
    return X;
}

double cstr_conversion_first_order(double rate_constant, double space_time)
{
    /* X = k*tau / (1 + k*tau) = Da / (1 + Da) */
    double Da = rate_constant * space_time;
    if (Da <= 0.0) return 0.0;
    return Da / (1.0 + Da);
}

double cstr_conversion_second_order(double rate_constant, double conc_A0,
                                     double space_time)
{
    /* For 2A -> products: -r_A = k * C_A^2
     * Design eq: k * C_A0 * tau = X / (1-X)^2
     * Solve: Da*(1-X)^2 = X → Da*X² - (2*Da+1)*X + Da = 0
     *
     * X = (1 + 2*Da - sqrt(1 + 4*Da)) / (2*Da)
     * where Da = k * C_A0 * tau
     */
    double Da = rate_constant * conc_A0 * space_time;
    if (Da <= 0.0) return 0.0;

    double discriminant = 1.0 + 4.0 * Da;
    double sqrt_disc = sqrt(discriminant);
    return (1.0 + 2.0 * Da - sqrt_disc) / (2.0 * Da);
}

double cstr_conversion_nth_order(double rate_constant, double conc_A0,
                                  double space_time, double order_n,
                                  int max_iter, double tol)
{
    /* X = Da * (1-X)^n where Da = k * C_A0^{n-1} * tau
     * Newton's method on f(X) = X - Da*(1-X)^n = 0
     * f'(X) = 1 + n*Da*(1-X)^{n-1} */
    if (order_n <= 0.0 || space_time <= 0.0) return 0.0;

    double Da = rate_constant * pow(conc_A0, order_n - 1.0) * space_time;
    double X = 0.5;

    for (int i = 0; i < max_iter; i++) {
        double one_minus_X = 1.0 - X;
        if (one_minus_X <= 0.0) return 1.0;
        double f = X - Da * pow(one_minus_X, order_n);
        double fp = 1.0 + order_n * Da * pow(one_minus_X, order_n - 1.0);
        if (fabs(fp) < 1e-15) break;
        double X_new = X - f / fp;
        if (X_new < 0.0) X_new = 0.0;
        if (X_new > 1.0) X_new = 0.999;
        if (fabs(X_new - X) < tol) return X_new;
        X = X_new;
    }
    return X;
}

/* ==========================================================================
 * L5: PFR Design Equations
 * ========================================================================== */

double pfr_volume_by_integration(double molar_feed_A, double conversion,
                                  RateFunction rate_fn, const double *params,
                                  int n_params)
{
    /* V = F_A0 * ∫_0^X dX/(-r_A(X)) using Simpson's rule
     *
     * The integrand 1/(-r_A(X)) is the Levenspiel plot ordinate.
     */
    (void)n_params; /* params array length — rate_fn accesses params directly */
    if (conversion <= 0.0 || conversion >= 1.0) return 0.0;
    if (!rate_fn) return 0.0;

    int n = 1000; /* Integration intervals (must be even for Simpson) */
    if (n % 2 != 0) n++;
    double dX = conversion / (double)n;
    double sum = 0.0;

    /* Evaluate at endpoints */
    double rate_0 = rate_fn(0.0, params);
    double rate_end = rate_fn(conversion, params);
    if (rate_0 <= 0.0 || rate_end <= 0.0) return INFINITY;

    sum += 1.0 / rate_0 + 1.0 / rate_end;

    /* Simpson's rule */
    for (int i = 1; i < n; i++) {
        double Xi = i * dX;
        double rate_i = rate_fn(Xi, params);
        if (rate_i <= 0.0) return INFINITY;
        double term = 1.0 / rate_i;
        sum += (i % 2 == 0) ? 2.0 * term : 4.0 * term;
    }

    double integral = (dX / 3.0) * sum;
    return molar_feed_A * integral;
}

/**
 * @brief Helper: dX/dV for PFR RK4 integration
 */
static double pfr_dXdV(double X, double k, double Ca0, double n, double Fa0)
{
    double Ca = Ca0 * (1.0 - X);
    if (Ca <= 0.0) return 0.0;
    return k * pow(Ca, n) / Fa0;
}

double pfr_conversion_rk4(const IdealReactor *reactor, const ReactorFeed *feed,
                           int n_steps)
{
    /* Solve dX/dV = (-r_A)/F_A0 using RK4 */
    if (!reactor || !feed || reactor->mode != REACTOR_MODE_PFR) return 0.0;
    if (n_steps < 1) n_steps = 100;

    double k = reactor->rate_law.rate_constant;
    double Ca0 = feed->concentration_A;
    double n = reactor->rate_law.overall_order;
    double Fa0 = feed->molar_flow_A;
    double V_total = reactor->volume;
    double dV = V_total / (double)n_steps;

    double X = 0.0;

    for (int i = 0; i < n_steps; i++) {
        /* RK4 */
        double k1 = pfr_dXdV(X, k, Ca0, n, Fa0);
        double k2 = pfr_dXdV(X + 0.5 * dV * k1, k, Ca0, n, Fa0);
        double k3 = pfr_dXdV(X + 0.5 * dV * k2, k, Ca0, n, Fa0);
        double k4 = pfr_dXdV(X + dV * k3, k, Ca0, n, Fa0);

        X += (dV / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        if (X >= 1.0) { X = 1.0; break; }
    }

    return (X > 1.0) ? 1.0 : X;
}

double pfr_conversion_first_order(double rate_constant, double space_time)
{
    /* X = 1 - exp(-k*tau) */
    double Da = rate_constant * space_time;
    if (Da <= 0.0) return 0.0;
    return 1.0 - exp(-Da);
}

double pfr_conversion_second_order(double rate_constant, double conc_A0,
                                    double space_time)
{
    /* For 2A->products: C_A = C_A0 / (1 + k*C_A0*tau)
     * X = k*C_A0*tau / (1 + k*C_A0*tau) */
    double Da = rate_constant * conc_A0 * space_time;
    if (Da <= 0.0) return 0.0;
    return Da / (1.0 + Da);
}

double pfr_differential(double conversion, double reaction_rate,
                         double molar_feed_A)
{
    /* dX/dV = (-r_A) / F_A0
     * conversion is reserved for variable-density corrections. */
    (void)conversion;
    if (molar_feed_A <= 0.0) return 0.0;
    return reaction_rate / molar_feed_A;
}

int pfr_axial_profile(const IdealReactor *reactor, const ReactorFeed *feed,
                       double *profile, int n_steps)
{
    /* C_A(z) = C_A0 * exp(-k * z / u) for first-order
     * where u = v0 / A_c */
    if (!reactor || !feed || !profile) return 0;
    if (n_steps < 1) return 0;

    double k = reactor->rate_law.rate_constant;
    double Ca0 = feed->concentration_A;
    double v0 = feed->volumetric_flow;
    double Ac = reactor->cross_section_area;
    double L = reactor->length;

    if (Ac <= 0.0 || v0 <= 0.0) return 0;
    double u = v0 / Ac; /* Superficial velocity */
    double dz = L / (double)n_steps;

    for (int i = 0; i <= n_steps; i++) {
        double z = i * dz;
        double tau_z = z / u; /* Residence time up to position z */
        profile[i] = Ca0 * exp(-k * tau_z);
    }

    return n_steps + 1;
}

/* ==========================================================================
 * L5: Batch Reactor Design Equations
 * ========================================================================== */

/**
 * @brief Helper: compute rate at conversion X for batch integration
 */
static double batch_rate_at_X(const RateLaw *kin, double conc_A0, double X,
                               bool is_const_vol, double epsilon_A)
{
    double Ca, Cb = 0.0;
    if (is_const_vol || epsilon_A == 0.0) {
        Ca = conc_A0 * (1.0 - X);
    } else {
        Ca = conc_A0 * (1.0 - X) / (1.0 + epsilon_A * X);
    }
    if (Ca <= 0.0) return 0.0;
    if (kin->order_B > 0.0) Cb = Ca; /* Simplification: equimolar */
    return rate_law_evaluate(kin, Ca, Cb);
}

double batch_reaction_time(const RateLaw *kin, double conc_A0,
                            double conversion, bool is_const_vol,
                            double epsilon_A)
{
    /* t = C_A0 * ∫_0^X dX / (-r_A(X)) for constant volume
     * t = N_A0 * ∫ dX / ((-r_A) * V(X)) for variable volume
     *
     * We use Simpson's rule integration.
     */
    if (conversion <= 0.0 || conversion >= 1.0 || !kin) return 0.0;

    int n = 1000;
    if (n % 2 != 0) n++;
    double dX = conversion / (double)n;

    double rate0 = batch_rate_at_X(kin, conc_A0, 0.0, is_const_vol, epsilon_A);
    double rate_end = batch_rate_at_X(kin, conc_A0, conversion,
                                       is_const_vol, epsilon_A);
    if (rate0 <= 0.0 || rate_end <= 0.0) return INFINITY;

    double sum = 1.0 / rate0 + 1.0 / rate_end;
    for (int i = 1; i < n; i++) {
        double Xi = i * dX;
        double ri = batch_rate_at_X(kin, conc_A0, Xi, is_const_vol, epsilon_A);
        if (ri <= 0.0) return INFINITY;
        double term = 1.0 / ri;
        sum += (i % 2 == 0) ? 2.0 * term : 4.0 * term;
    }

    double integral = (dX / 3.0) * sum;
    return conc_A0 * integral;
}

double batch_time_first_order(double rate_constant, double conversion)
{
    /* t = (1/k) * ln(1/(1-X)) */
    if (rate_constant <= 0.0 || conversion <= 0.0) return 0.0;
    if (conversion >= 1.0) return INFINITY;
    return log(1.0 / (1.0 - conversion)) / rate_constant;
}

double batch_time_second_order(double rate_constant, double conc_A0,
                                double conversion)
{
    /* t = X / (k * C_A0 * (1-X)) */
    if (rate_constant <= 0.0 || conc_A0 <= 0.0 || conversion <= 0.0) return 0.0;
    if (conversion >= 1.0) return INFINITY;
    return conversion / (rate_constant * conc_A0 * (1.0 - conversion));
}

double batch_conversion_first_order(double rate_constant, double time)
{
    /* X = 1 - exp(-k*t) */
    if (rate_constant <= 0.0) return 0.0;
    return 1.0 - exp(-rate_constant * time);
}

double batch_conversion_second_order(double rate_constant, double conc_A0,
                                      double time)
{
    /* X = k*C_A0*t / (1 + k*C_A0*t) */
    if (rate_constant <= 0.0 || conc_A0 <= 0.0) return 0.0;
    double Da_t = rate_constant * conc_A0 * time;
    return Da_t / (1.0 + Da_t);
}

/* ==========================================================================
 * L5: Variable volume gas-phase reactions
 * ========================================================================== */

double epsilon_volume_change(const Stoichiometry *stoich, double y_A0)
{
    /* ε_A = y_A0 * δ
     * where δ = (sum of product coeff - sum of reactant coeff) / |nu_A|
     *
     * For A -> bB: δ = b - 1
     * For aA + bB -> cC + dD: δ = (c+d - a - b) / a
     */
    if (!stoich || stoich->nu_A >= 0.0) return 0.0;
    double a = -stoich->nu_A; /* Magnitude of A coefficient */
    double delta = stoich->sum_nu / a;
    return y_A0 * delta;
}

double concentration_variable_volume(double conc_A0, double conversion,
                                      double epsilon_A)
{
    /* C_A = C_A0 * (1-X) / (1 + ε_A * X) */
    double denominator = 1.0 + epsilon_A * conversion;
    if (denominator <= 0.0) return 0.0;
    return conc_A0 * (1.0 - conversion) / denominator;
}

/* ==========================================================================
 * L6: Levenspiel Plot — Integration and analysis
 * ========================================================================== */

double levenspiel_ordinate(const RateLaw *kin, double conc_A0,
                            double conversion, bool is_const_vol,
                            double epsilon_A)
{
    /* 1/(-r_A) — the y-axis of the Levenspiel plot */
    double Ca, Cb = 0.0;
    if (is_const_vol || epsilon_A == 0.0) {
        Ca = conc_A0 * (1.0 - conversion);
    } else {
        Ca = concentration_variable_volume(conc_A0, conversion, epsilon_A);
    }

    if (kin->order_B > 0.0) {
        /* Approximate: use stoichiometric ratio for B */
        Cb = Ca; /* Simplified equimolar case */
    }

    double rate = rate_law_evaluate(kin, Ca, Cb);
    if (rate <= 0.0) return INFINITY;
    return 1.0 / rate;
}

double levenspiel_integrate_trapezoidal(const RateLaw *kin, double conc_A0,
                                         double conversion, bool is_const_vol,
                                         double epsilon_A, int n_intervals)
{
    /* V/F_A0 = ∫_0^X dX/(-r_A) using trapezoidal rule */
    if (conversion <= 0.0 || n_intervals < 2) return 0.0;

    double dX = conversion / (double)(n_intervals - 1);
    double sum = 0.0;

    for (int i = 0; i < n_intervals; i++) {
        double Xi = i * dX;
        if (Xi > conversion) Xi = conversion;
        double ord = levenspiel_ordinate(kin, conc_A0, Xi,
                                          is_const_vol, epsilon_A);
        if (isinf(ord)) return INFINITY;

        if (i == 0 || i == n_intervals - 1) {
            sum += 0.5 * ord;
        } else {
            sum += ord;
        }
    }

    return dX * sum;
}

