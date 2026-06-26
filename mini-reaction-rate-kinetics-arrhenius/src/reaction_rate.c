/**
 * @file reaction_rate.c
 * @brief Reaction Rate Law Evaluation and Order Determination
 *
 * Implements rate law evaluation for arbitrary reaction orders,
 * half-life and fractional-life calculations, and three classical
 * methods for determining reaction order from experimental data:
 * differential method, half-life method, and integral method.
 *
 * Also provides solutions for complex kinetic schemes:
 * reversible, parallel, and series (consecutive) reactions.
 *
 * Reference: Levenspiel, Chemical Reaction Engineering, 3rd Ed, Ch. 3
 *            Fogler, Elements of Chemical Reaction Engineering, 5th Ed, Ch. 3-8
 *            Laidler, Chemical Kinetics, 3rd Ed, Ch. 3-4
 */

#include "reaction_rate.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_LN2
#define M_LN2 0.69314718055994530942
#endif

#ifndef M_E
#define M_E 2.71828182845904523536
#endif

/* ============================================================================
 * L1 Helper: Small positive check for robust pow
 * ============================================================================
 */

/**
 * Robust pow for non-integer exponents on non-negative base.
 * Returns 0.0 for base <= 0 (domain of x^y with non-integer y).
 */
static double safe_pow(double base, double exponent)
{
    if (base <= 0.0) {
        if (base < 0.0) return 0.0;  /* Domain error: return 0 */
        if (exponent <= 0.0) return 0.0;  /* 0^y, y <= 0 undefined */
        return 0.0;
    }
    return pow(base, exponent);
}

/* ============================================================================
 * L2: Rate Law Evaluation
 * ============================================================================
 */

int reaction_rate_evaluate(const RateLaw *law,
                            const ConcentrationState *state,
                            double *rate)
{
    if (law == NULL || state == NULL || rate == NULL) return -1;
    if (law->n_species <= 0) return -1;
    if (state->n_spec < law->n_species) return -1;
    if (law->orders == NULL) return -1;
    if (law->k <= 0.0) {
        *rate = 0.0;
        return 0;
    }

    double r = law->k;
    for (int i = 0; i < law->n_species; i++) {
        double C_i = state->C[i];
        double order_i = law->orders[i];

        if (C_i <= 0.0) {
            /* Reactant depleted: rate drops to zero */
            if (order_i > 0.0) {
                *rate = 0.0;
                return 0;
            }
            /* For zero-order dependence, C^0 = 1; for negative order, C^neg... 
             * Negative order is unusual but possible. Handle cautiously. */
            if (order_i < 0.0) {
                return -1;  /* Negative order with zero concentration: singular */
            }
            continue;  /* order_i == 0: no contribution */
        }

        r *= safe_pow(C_i, order_i);
    }

    *rate = r;
    return 0;
}

double reaction_rate_elementary(double k, double C_A, double C_B,
                                 double order_A, double order_B)
{
    if (k <= 0.0) return 0.0;
    if (C_A <= 0.0 && order_A > 0.0) return 0.0;
    if (C_B <= 0.0 && order_B > 0.0) return 0.0;

    double r = k;
    if (order_A != 0.0) r *= pow(C_A, order_A);
    if (order_B != 0.0) r *= pow(C_B, order_B);
    return r;
}

double reaction_rate_nth_order(double k, double C_A, double n)
{
    if (k <= 0.0) return 0.0;
    if (C_A <= 0.0) {
        if (n > 0.0) return 0.0;  /* Depleted */
        if (n == 0.0) return k;    /* Zero-order: constant rate */
        return -1.0;               /* Negative order: singular at C_A=0 */
    }
    return k * safe_pow(C_A, n);
}

double reaction_rate_from_conversion(double k, double C_A0,
                                      double X, double n)
{
    if (k <= 0.0 || C_A0 <= 0.0) return 0.0;
    if (X < 0.0) X = 0.0;
    if (X >= 1.0) return 0.0;  /* Complete conversion */

    double C_A = C_A0 * (1.0 - X);
    return reaction_rate_nth_order(k, C_A, n);
}

/* ============================================================================
 * L3: Half-Life and Fractional Life
 * ============================================================================
 */

double reaction_half_life(double k, double C_A0, double n)
{
    if (k <= 0.0 || C_A0 <= 0.0 || n < 0.0) return -1.0;

    if (fabs(n - 1.0) < 1e-10) {
        /* First-order: t_1/2 = ln(2)/k, independent of C_A0 */
        return M_LN2 / k;
    }

    if (fabs(n) < 1e-10) {
        /* Zero-order: t_1/2 = C_A0/(2k) */
        return C_A0 / (2.0 * k);
    }

    /* General nth-order (n != 1):
     * t_1/2 = (2^(n-1) - 1) / (k * (n-1) * C_A0^(n-1)) */
    double num = pow(2.0, n - 1.0) - 1.0;
    double den = k * (n - 1.0) * pow(C_A0, n - 1.0);

    if (fabs(den) < 1e-30) return -1.0;
    return num / den;
}

double reaction_fractional_life(double k, double C_A0, double n, double f)
{
    if (k <= 0.0 || C_A0 <= 0.0 || n < 0.0) return -1.0;
    if (f <= 0.0 || f >= 1.0) return -1.0;

    if (fabs(n - 1.0) < 1e-10) {
        /* First-order: t_f = -ln(f)/k */
        return -log(f) / k;
    }

    if (fabs(n) < 1e-10) {
        /* Zero-order: amount removed = k*t, so f = 1 - k*t/C_A0
         * => t_f = C_A0*(1-f)/k */
        return C_A0 * (1.0 - f) / k;
    }

    /* General nth-order (n != 1):
     * t_f = [f^(1-n) - 1] / [k*(n-1)*C_A0^(n-1)] */
    double num = pow(f, 1.0 - n) - 1.0;
    double den = k * (n - 1.0) * pow(C_A0, n - 1.0);

    if (fabs(den) < 1e-30) return -1.0;
    return num / den;
}

double reaction_conversion_at_time(double k, double C_A0,
                                    double n, double t)
{
    if (k <= 0.0 || C_A0 <= 0.0 || t < 0.0 || n < 0.0) return -1.0;

    if (fabs(n - 1.0) < 1e-10) {
        /* First-order: X = 1 - exp(-k*t) */
        double arg = -k * t;
        if (arg < -700.0) return 1.0;  /* Essentially complete */
        return 1.0 - exp(arg);
    }

    if (fabs(n) < 1e-10) {
        /* Zero-order: X = k*t/C_A0, but must be <= 1 */
        double X = k * t / C_A0;
        return (X > 1.0) ? 1.0 : X;
    }

    /* General nth-order (n != 1):
     * C_A^(1-n) = C_A0^(1-n) + k*(n-1)*t
     * 1 - X = (C_A/C_A0) = [1 + k*(n-1)*C_A0^(n-1)*t]^(1/(1-n)) */

    double bracket = 1.0 + k * (n - 1.0) * pow(C_A0, n - 1.0) * t;

    if (bracket <= 0.0) return 1.0;  /* Complete conversion */

    double one_minus_X = pow(bracket, 1.0 / (1.0 - n));
    if (one_minus_X < 0.0) one_minus_X = 0.0;
    return 1.0 - one_minus_X;
}

/* ============================================================================
 * L5: Order Determination Methods
 * ============================================================================
 */

int reaction_order_differential(const double *C_A, const double *r,
                                 size_t n_pts, double *order_out,
                                 double *k_out, double *r2_out)
{
    if (C_A == NULL || r == NULL || order_out == NULL) return -1;
    if (n_pts < 2) return -1;

    /* ln(r) = ln(k) + n * ln(C_A)
     * Linear regression of ln(r) on ln(C_A) */

    double sum_x = 0.0, sum_y = 0.0;
    double sum_xx = 0.0, sum_xy = 0.0, sum_yy = 0.0;

    for (size_t i = 0; i < n_pts; i++) {
        if (C_A[i] <= 0.0 || r[i] <= 0.0) return -1;
        double x = log(C_A[i]);
        double y = log(r[i]);
        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
        sum_yy += y * y;
    }

    double n_pts_d = (double)n_pts;
    double det = n_pts_d * sum_xx - sum_x * sum_x;
    if (fabs(det) < 1e-30) return -1;

    double n_order = (n_pts_d * sum_xy - sum_x * sum_y) / det;
    double ln_k = (sum_y - n_order * sum_x) / n_pts_d;

    *order_out = n_order;
    if (k_out) *k_out = exp(ln_k);

    /* R-squared */
    if (r2_out) {
        double ss_res = 0.0, ss_tot = 0.0;
        double y_mean = sum_y / n_pts_d;
        for (size_t i = 0; i < n_pts; i++) {
            double y_pred = ln_k + n_order * log(C_A[i]);
            double y_obs = log(r[i]);
            double resid = y_obs - y_pred;
            ss_res += resid * resid;
            ss_tot += (y_obs - y_mean) * (y_obs - y_mean);
        }
        *r2_out = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 1.0;
    }

    return 0;
}

int reaction_order_half_life(const double *C_A0_array,
                              const double *t_half_array,
                              size_t n_runs, double *order_out,
                              double *r2_out)
{
    if (C_A0_array == NULL || t_half_array == NULL || order_out == NULL)
        return -1;
    if (n_runs < 2) return -1;

    /* ln(t_1/2) = ln((2^(n-1)-1)/(k*(n-1))) + (1-n)*ln(C_A0)
     * Plot ln(t_1/2) vs ln(C_A0): slope = 1-n, so n = 1 - slope */

    double sum_x = 0.0, sum_y = 0.0;
    double sum_xx = 0.0, sum_xy = 0.0, sum_yy = 0.0;

    for (size_t i = 0; i < n_runs; i++) {
        if (C_A0_array[i] <= 0.0 || t_half_array[i] <= 0.0) return -1;
        double x = log(C_A0_array[i]);
        double y = log(t_half_array[i]);
        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
        sum_yy += y * y;
    }

    double n_d = (double)n_runs;
    double det = n_d * sum_xx - sum_x * sum_x;
    if (fabs(det) < 1e-30) return -1;

    double slope = (n_d * sum_xy - sum_x * sum_y) / det;
    *order_out = 1.0 - slope;

    if (r2_out) {
        double y_mean = sum_y / n_d;
        double ss_res = 0.0, ss_tot = 0.0;
        double intercept = (sum_y - slope * sum_x) / n_d;
        for (size_t i = 0; i < n_runs; i++) {
            double x = log(C_A0_array[i]);
            double y_pred = intercept + slope * x;
            double y_obs = log(t_half_array[i]);
            double resid = y_obs - y_pred;
            ss_res += resid * resid;
            ss_tot += (y_obs - y_mean) * (y_obs - y_mean);
        }
        *r2_out = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 1.0;
    }

    return 0;
}

int reaction_order_integral(const OrderData *data,
                             double *best_order, double *best_r2,
                             double *best_k)
{
    if (data == NULL || best_order == NULL || best_r2 == NULL || best_k == NULL)
        return -1;
    if (data->n < 3 || data->C_A0 <= 0.0) return -1;

    double best_r2_val = -1.0;
    double best_order_val = 0.0;
    double best_k_val = 0.0;

    /* Try n=0, 1, 2 */
    for (int n = 0; n <= 2; n++) {
        double sum_x = 0.0, sum_y = 0.0;
        double sum_xx = 0.0, sum_xy = 0.0, sum_yy = 0.0;

        for (size_t i = 0; i < data->n; i++) {
            double t = data->time[i];
            double C = data->C_A[i];
            double x = t;

            if (C <= 0.0) continue;  /* Skip after depletion */

            double y;
            if (n == 0) {
                y = C;  /* C_A vs t linear */
            } else if (n == 1) {
                y = log(C);  /* ln(C_A) vs t linear */
            } else {
                y = 1.0 / C;  /* 1/C_A vs t linear */
            }

            sum_x += x;
            sum_y += y;
            sum_xx += x * x;
            sum_xy += x * y;
            sum_yy += y * y;
        }

        double n_d = (double)data->n;
        double det = n_d * sum_xx - sum_x * sum_x;
        if (fabs(det) < 1e-30) continue;

        /* R-squared for this order */
        double y_mean = sum_y / n_d;
        double ss_tot = sum_yy - n_d * y_mean * y_mean;

        if (ss_tot < 1e-30) {
            /* Perfect fit */
            if (1.0 > best_r2_val) {
                best_r2_val = 1.0;
                best_order_val = (double)n;
                best_k_val = 0.0;
            }
            continue;
        }

        double slope = (n_d * sum_xy - sum_x * sum_y) / det;
        double intercept = (sum_y - slope * sum_x) / n_d;

        double ss_res = 0.0;
        for (size_t i = 0; i < data->n; i++) {
            double t = data->time[i];
            double C = data->C_A[i];
            if (C <= 0.0) continue;
            double y_obs, y_pred;
            if (n == 0) {
                y_obs = C;
                y_pred = intercept + slope * t;
            } else if (n == 1) {
                y_obs = log(C);
                y_pred = intercept + slope * t;
            } else {
                y_obs = 1.0 / C;
                y_pred = intercept + slope * t;
            }
            double resid = y_obs - y_pred;
            ss_res += resid * resid;
        }

        double r2 = 1.0 - ss_res / ss_tot;
        double k_val = 0.0;

        /* Extract rate constant from slope */
        if (n == 0) {
            k_val = -slope;  /* dC_A/dt = -k */
        } else if (n == 1) {
            k_val = -slope;  /* d(ln C_A)/dt = -k */
        } else {
            k_val = slope;   /* d(1/C_A)/dt = k (for 2A->prod) or k/2 */
        }

        if (r2 > best_r2_val) {
            best_r2_val = r2;
            best_order_val = (double)n;
            best_k_val = k_val;
        }
    }

    if (best_r2_val < 0.0) return -1;

    *best_order = best_order_val;
    *best_r2 = best_r2_val;
    *best_k = best_k_val;
    return 0;
}

/* ============================================================================
 * L6: Complex Reaction Kinetics
 * ============================================================================
 */

int reaction_rate_reversible(double k_f, double k_r,
                              double C_A, double C_B,
                              double *net_rate, double *equilibrium_conv)
{
    if (net_rate == NULL) return -1;
    if (k_f < 0.0 || k_r < 0.0 || C_A < 0.0 || C_B < 0.0) return -1;

    /* Net rate (forward - reverse): -dC_A/dt = k_f*C_A - k_r*C_B */
    *net_rate = k_f * C_A - k_r * C_B;

    /* Equilibrium: k_f*C_A_eq = k_r*C_B_eq, with C_A0 = C_A + C_B
     * k_f*(C_A0 - C_B_eq) = k_r*C_B_eq
     * C_B_eq = k_f*C_A0/(k_f + k_r) */
    if (equilibrium_conv) {
        double C_total = C_A + C_B;
        if (C_total > 0.0 && (k_f + k_r) > 0.0) {
            double K_eq = (k_r > 0.0) ? k_f / k_r : INFINITY;
            *equilibrium_conv = K_eq / (1.0 + K_eq);
        } else {
            *equilibrium_conv = 0.0;
        }
    }

    return 0;
}

void reaction_rate_parallel(double k1, double k2, double C_A,
                             double *rate_A, double *rate_B,
                             double *rate_C, double *selectivity)
{
    double r_A, r_B, r_C, sel;

    if (k1 < 0.0) k1 = 0.0;
    if (k2 < 0.0) k2 = 0.0;
    if (C_A < 0.0) C_A = 0.0;

    r_B = k1 * C_A;
    r_C = k2 * C_A;
    r_A = r_B + r_C;  /* rate of consumption of A */

    if (r_C > 0.0) {
        sel = k1 / k2;
    } else if (k1 > 0.0) {
        sel = INFINITY;
    } else {
        sel = 0.0;
    }

    if (rate_A) *rate_A = r_A;
    if (rate_B) *rate_B = r_B;
    if (rate_C) *rate_C = r_C;
    if (selectivity) *selectivity = sel;
}

void reaction_rate_series(double k1, double k2,
                           double C_A, double C_B, double C_C,
                           double *rate_A, double *rate_B, double *rate_C,
                           double *t_max_B, double *max_C_B)
{
    double r_A, r_B, r_C;

    if (k1 < 0.0) k1 = 0.0;
    if (k2 < 0.0) k2 = 0.0;
    if (C_A < 0.0) C_A = 0.0;
    if (C_B < 0.0) C_B = 0.0;
    if (C_C < 0.0) C_C = 0.0;

    r_A = k1 * C_A;
    r_B = k1 * C_A - k2 * C_B;
    r_C = k2 * C_B;

    if (rate_A) *rate_A = r_A;
    if (rate_B) *rate_B = r_B;
    if (rate_C) *rate_C = r_C;

    /* Time when B reaches maximum (for C_A0 = 1, C_B0 = C_C0 = 0):
     * t_max = ln(k2/k1) / (k2 - k1) */
    if (t_max_B || max_C_B) {
        double t_max = INFINITY;
        double cb_max = 0.0;

        if (k1 > 0.0 && k2 > 0.0 && fabs(k2 - k1) > 1e-10) {
            t_max = log(k2 / k1) / (k2 - k1);
            /* C_B_max / C_A0 = (k1/k2)^(k2/(k2-k1)) */
            double ratio = k1 / k2;
            cb_max = pow(ratio, k2 / (k2 - k1));
        } else if (k1 > 0.0 && fabs(k2 - k1) < 1e-10) {
            /* k1 = k2: t_max = 1/k1, C_B_max/C_A0 = 1/e */
            t_max = 1.0 / k1;
            cb_max = 1.0 / M_E;
        } else if (k1 > 0.0 && k2 == 0.0) {
            /* No degradation of B: accumulates indefinitely */
            t_max = INFINITY;
            cb_max = 1.0;
        }

        if (t_max_B) *t_max_B = t_max;
        if (max_C_B) *max_C_B = cb_max;
    }
}
