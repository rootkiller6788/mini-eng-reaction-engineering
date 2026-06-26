/**
 * @file reactor_comparison.c
 * @brief Implementation of reactor comparison and optimization methods
 *
 * Knowledge coverage:
 *   L1 — Yield, selectivity, overall yield definitions
 *   L2 — CSTR vs PFR volume ratio, efficiency concepts
 *   L5 — Reactor network optimization (parallel PFRs, series CSTR+PFR)
 *   L6 — Multiple reactions: series/parallel reaction strategies
 *   L6 — Recycle reactor conversion, productivity, cost scaling
 *
 * Reference: Levenspiel (1999) Ch. 6-7, Trambouze et al. (1988)
 */

#include "reactor_comparison.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ==========================================================================
 * L1: Yield, selectivity, productivity
 * ========================================================================== */

double instantaneous_yield(double rate_desired, double rate_undesired)
{
    /* Y = r_desired / (r_desired + r_undesired)
     * Fraction of consumed reactant converted to desired product. */
    double total = rate_desired + rate_undesired;
    if (total <= 0.0) return 0.0;
    return rate_desired / total;
}

double overall_yield(double conc_C, double conc_C0,
                      double conc_A0, double conc_A)
{
    /* Φ_C = (C_C - C_C0) / (C_A0 - C_A)
     * Integral yield over the reactor. */
    double delta_C = conc_C - conc_C0;
    double delta_A = conc_A0 - conc_A;
    if (delta_A <= 0.0) return 0.0;
    return delta_C / delta_A;
}

double selectivity(double conc_C, double conc_C0,
                    double conc_D, double conc_D0)
{
    /* S_{C/D} = (C_C - C_C0) / (C_D - C_D0) */
    double delta_C = conc_C - conc_C0;
    double delta_D = conc_D - conc_D0;
    if (delta_D <= 0.0) return INFINITY;
    return delta_C / delta_D;
}

/* ==========================================================================
 * L2: CSTR vs PFR volume ratio
 * ========================================================================== */

double cstr_pfr_volume_ratio_nth(double order_n, double conversion, double Da)
{
    /* V_CSTR / V_PFR for n-th order reaction.
     *
     * Da parameter reserved for non-integer order numerical computation.
     *
     * n=0: 1 (same volume)
     * n=1: X/[(1-X)ln(1/(1-X))]
     * n=2: 1/(1-X)
     * n:   (1-(1-X)^{1-n})/((1-n)(1-X)^n X)  [PFR integral formula]
     */
    (void)Da;
    if (conversion <= 0.0 || conversion >= 1.0) return 1.0;

    double n = order_n;
    if (fabs(n) < 1e-10) return 1.0; /* Zero order */

    if (fabs(n - 1.0) < 1e-10) {
        double ln_term = log(1.0 / (1.0 - conversion));
        if (ln_term <= 0.0) return INFINITY;
        return conversion / ((1.0 - conversion) * ln_term);
    }

    if (fabs(n - 2.0) < 1e-10) {
        return 1.0 / (1.0 - conversion);
    }

    double numerator = 1.0 - pow(1.0 - conversion, 1.0 - n);
    double denominator = (1.0 - n) * pow(1.0 - conversion, n) * conversion;
    if (fabs(denominator) < 1e-15) return INFINITY;
    return numerator / denominator;
}

double cstr_volume_nth_order(double k, double C_A0, double v0,
                              double X, double order_n)
{
    /* V_CSTR = v0 * τ_CSTR
     * τ_CSTR = X / (k * C_A0^{n-1} * (1-X)^n) */
    if (X <= 0.0 || X >= 1.0 || k <= 0.0 || C_A0 <= 0.0) return 0.0;

    double Ca_factor = (fabs(order_n - 1.0) < 1e-10)
                       ? 1.0 : pow(C_A0, order_n - 1.0);
    double tau = X / (k * Ca_factor * pow(1.0 - X, order_n));
    return v0 * tau;
}

double pfr_volume_nth_order(double k, double C_A0, double v0,
                             double X, double order_n, int n_intervals)
{
    /* V_PFR = v0 * τ_PFR
     *
     * For n≠1: τ = (1 - (1-X)^{1-n}) / (k * C_A0^{n-1} * (1-n))
     * For n=1: τ = ln(1/(1-X)) / k
     *
     * n_intervals reserved for non-integer order numerical integration.
     */
    (void)n_intervals;
    if (X <= 0.0 || X >= 1.0 || k <= 0.0 || C_A0 <= 0.0) return 0.0;

    double tau;
    double n = order_n;
    double Ca_factor = (fabs(n - 1.0) < 1e-10) ? 1.0 : pow(C_A0, n - 1.0);

    if (fabs(n - 1.0) < 1e-10) {
        tau = log(1.0 / (1.0 - X)) / k;
    } else {
        double numerator = 1.0 - pow(1.0 - X, 1.0 - n);
        double denominator = k * Ca_factor * (1.0 - n);
        if (fabs(denominator) < 1e-15) return INFINITY;
        tau = numerator / denominator;
    }

    return v0 * tau;
}

/* ==========================================================================
 * L6: Reactor network optimization
 * ========================================================================== */

double parallel_pfr_optimal_split(double tau1, double tau2, double k,
                                   double order_n, double *split_opt)
{
    /* Two parallel PFRs: what fraction φ of total feed goes to reactor 1
     * to maximize total conversion?
     *
     * For first-order: X_total = φ*(1-e^{-kτ1}) + (1-φ)*(1-e^{-kτ2})
     *   → Optimal depends on which PFR gives higher individual conversion.
     *   Since function is linear in φ, all feed goes to the more efficient PFR.
     *
     * For n>1: more complex — interior optimum possible.
     */
    if (!split_opt) return 0.0;

    /* Compute individual conversions */
    double X1, X2;
    if (fabs(order_n - 1.0) < 1e-10) {
        X1 = 1.0 - exp(-k * tau1);
        X2 = 1.0 - exp(-k * tau2);
    } else {
        /* Not implemented for general n in this simple form */
        X1 = 1.0 - exp(-k * tau1); /* Fallback to first-order */
        X2 = 1.0 - exp(-k * tau2);
    }

    /* For first-order: objective is linear in φ → all feed to higher X */
    if (X1 >= X2) {
        *split_opt = 1.0;
        return X1;
    } else {
        *split_opt = 0.0;
        return X2;
    }
}

double cstr_pfr_series_conversion(double k, double C_A0, double tau1,
                                   double tau2, double order_n, bool pfr_first)
{
    /* Two reactors in series.
     *
     * For first-order (n=1):
     *   PFR → CSTR: X1 = 1-exp(-k*τ1), X2 = X1 + k*τ2*(1-X1)/(1+k*τ2)
     *     = 1 - exp(-k*τ1)/(1+k*τ2)
     *   CSTR → PFR: X1 = k*τ1/(1+k*τ1), X2 = 1 - (1-X1)*exp(-k*τ2)
     *     = 1 - exp(-k*τ2)/(1+k*τ1)
     *
     * C_A0 is reserved for non-first-order extensions.
     */
    (void)C_A0;
    if (fabs(order_n - 1.0) > 1e-10) {
        /* For non-first-order, use simplified approach */
        return -1.0;
    }

    double X1, X2;
    if (pfr_first) {
        /* PFR first, then CSTR */
        X1 = 1.0 - exp(-k * tau1);
        X2 = 1.0 - exp(-k * tau1) / (1.0 + k * tau2);
    } else {
        /* CSTR first, then PFR */
        X1 = (k * tau1) / (1.0 + k * tau1);
        X2 = 1.0 - (1.0 - X1) * exp(-k * tau2);
    }
    return X2;
}

double recycle_pfr_conversion_first_order(double k, double tau, double R)
{
    /* PFR with recycle ratio R:
     *
     * Mixing: C_A1 = (C_A0 + R*C_A2)/(1+R)
     * PFR:    C_A2 = C_A1 * exp(-k*τ/(1+R))
     *
     * Solving: X = 1 - exp(-k*τ/(1+R)) / [1 + R - R*exp(-k*τ/(1+R))]
     *
     * As R→0: X = 1 - exp(-k*τ)  (PFR)
     * As R→∞: X = k*τ/(1+k*τ)    (CSTR)
     *
     * Reference: Levenspiel (1999), Ch. 6.3
     */
    if (k <= 0.0 || tau <= 0.0) return 0.0;
    if (R < 0.0) R = 0.0;

    double Da_per_pass = k * tau / (1.0 + R);
    double exp_pass = exp(-Da_per_pass);
    double denom = 1.0 + R - R * exp_pass;
    if (denom <= 0.0) return 1.0;
    return 1.0 - exp_pass / denom;
}

/* ==========================================================================
 * L6: Multiple reactions — Series and parallel strategies
 * ========================================================================== */

double series_reaction_optimal_tau(double k1, double k2, bool is_cstr)
{
    /* Time/space time that maximizes intermediate B for A→B→C.
     *
     * CSTR: τ_opt = 1/sqrt(k1*k2)
     * PFR:  τ_opt = ln(k2/k1)/(k2-k1)  (k1 ≠ k2)
     *        τ_opt = 1/k1               (k1 = k2)
     *
     * Note: t_max > 0 for any k1,k2 > 0 (see series_reaction_tmax).
     */
    if (k1 <= 0.0 || k2 <= 0.0) return INFINITY;

    if (is_cstr) {
        return 1.0 / sqrt(k1 * k2);
    } else {
        /* PFR — same formula as series_reaction_tmax */
        if (fabs(k1 - k2) < 1e-12) {
            return 1.0 / k1;
        }
        if (k2 <= 1e-15) return INFINITY;
        return log(k2 / k1) / (k2 - k1);
    }
}

double series_cstr_max_yield_B(double k1, double k2)
{
    /* Maximum yield of B in CSTR for first-order series A→B→C.
     *
     * C_B_max/C_A0 = k1*τ_opt / [(1+k1*τ_opt)(1+k2*τ_opt)]
     * where τ_opt = 1/sqrt(k1*k2)
     */
    if (k1 <= 0.0 || k2 <= 0.0) return 0.0;
    double tau_opt = 1.0 / sqrt(k1 * k2);
    double denom = (1.0 + k1 * tau_opt) * (1.0 + k2 * tau_opt);
    if (denom <= 0.0) return 0.0;
    return k1 * tau_opt / denom;
}

double series_pfr_max_yield_B(double k1, double k2)
{
    /* Maximum yield of B in PFR for first-order series A→B→C.
     *
     * C_B_max/C_A0 = (k1/k2)^{k2/(k2-k1)}   (k1 ≠ k2)
     *               = 1/e                     (k1 = k2)
     *
     * This formula is valid for all k1,k2 > 0 with k1 ≠ k2.
     * When k2 → 0: B_max → C_A0 (B stable).
     */
    if (k1 <= 0.0 || k2 <= 0.0) return 0.0;
    if (fabs(k1 - k2) < 1e-12) {
        return 1.0 / exp(1.0); /* 1/e ≈ 0.3679 */
    }
    if (k2 <= 1e-15) return 1.0; /* B is effectively stable product */
    return pow(k1 / k2, k2 / (k2 - k1));
}

double parallel_reaction_yield(double k1, double k2, double alpha1,
                                double alpha2, double C_A0, double tau,
                                double v0, bool is_pfr)
{
    /* v0 reserved for flow-rate-dependent yield calculations */
    (void)v0;
    /* Overall yield of B for parallel reactions A→B (k1, α1), A→C (k2, α2).
     *
     * For a PFR/batch: we integrate along the concentration trajectory.
     * For a CSTR: we evaluate at exit conditions.
     *
     * Simplification: for equal orders (α1=α2), yield = k1/(k1+k2).
     */
    if (k1 <= 0.0 && k2 <= 0.0) return 0.0;
    if (fabs(alpha1 - alpha2) < 1e-10) {
        /* Selectivity independent of concentration */
        return k1 / (k1 + k2);
    }

    /* For unequal orders, we need to integrate or solve.
     * Here we approximate by the CSTR exit point for CSTR,
     * or a simple average for PFR. */
    if (is_pfr) {
        /* PFR: integration using trapezoidal rule */
        int n_pts = 500;
        double dX = 1.0 / (double)(n_pts - 1);
        double yield_sum = 0.0;

        for (int i = 0; i < n_pts; i++) {
            double X = i * dX;
            double Ca = C_A0 * (1.0 - X);
            if (Ca <= 0.0) break;
            double inst_yield = instantaneous_selectivity(k1, k2, Ca,
                                                           alpha1, alpha2);
            /* Convert selectivity to yield: Y = S/(1+S) */
            if (isinf(inst_yield)) inst_yield = 1.0;
            else inst_yield = inst_yield / (1.0 + inst_yield);

            double weight = (i == 0 || i == n_pts - 1) ? 0.5 : 1.0;
            yield_sum += weight * inst_yield;
        }

        double avg_yield = yield_sum / (double)(n_pts - 1);
        return avg_yield;
    } else {
        /* CSTR: evaluate at exit conversion X1 */
        double X_cstr = cstr_conversion_first_order(k1 + k2, tau);
        double Ca_exit = C_A0 * (1.0 - X_cstr);
        double inst_yield = instantaneous_selectivity(k1, k2, Ca_exit,
                                                       alpha1, alpha2);
        if (isinf(inst_yield)) return 1.0;
        return inst_yield / (1.0 + inst_yield);
    }
}

/* ==========================================================================
 * L2: Reactor efficiency metrics
 * ========================================================================== */

double reactor_utilization_index(double X_actual, double X_ideal_pfr)
{
    /* η = X_actual / X_ideal_pfr
     * Compares actual reactor performance to ideal PFR. */
    if (X_ideal_pfr <= 0.0) return 0.0;
    double eta = X_actual / X_ideal_pfr;
    return (eta > 1.0) ? 1.0 : eta;
}

double reactor_productivity(double molar_feed_A, double conversion,
                             double volume)
{
    /* Productivity = F_A0 * X / V [mol/(m³·s)] */
    if (volume <= 0.0) return 0.0;
    return molar_feed_A * conversion / volume;
}

double reactor_cost_index(double volume, double reference_volume,
                           double reference_cost)
{
    /* Cost ~ V^0.6 (six-tenths rule in process engineering)
     * Cost = Cost_ref * (V / V_ref)^0.6 */
    if (reference_volume <= 0.0 || reference_cost <= 0.0) return 0.0;
    return reference_cost * pow(volume / reference_volume, 0.6);
}
