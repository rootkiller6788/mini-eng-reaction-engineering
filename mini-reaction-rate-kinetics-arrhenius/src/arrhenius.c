/**
 * @file arrhenius.c
 * @brief Core Arrhenius Equation Implementation
 *
 * Implements the full suite of Arrhenius equation evaluations:
 *   - Rate constant computation (standard and modified forms)
 *   - Two-point parameter estimation
 *   - Temperature sensitivity analysis
 *   - Inverse temperature determination
 *   - Acceleration factor calculation
 *   - Collision theory validation
 *   - Catalysis enhancement
 *   - Shelf-life prediction and reactor sizing
 *
 * Each function implements an independent knowledge point from chemical
 * kinetics, following Levenspiel's Chemical Reaction Engineering.
 */

#include "arrhenius.h"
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
 * L1 Helper: Validate and initialize ArrheniusParams
 * ============================================================================
 */

/**
 * Sanity-check Arrhenius parameters for physical plausibility.
 *
 * @return 1 if valid, 0 if invalid
 */
static int arrhenius_params_valid(const ArrheniusParams *params)
{
    if (params == NULL) return 0;
    if (params->A <= 0.0) return 0;
    if (params->Ea < 0.0) return 0;
    if (!params->has_modified) {
        /* Standard form: A and Ea are the only required fields */
        return 1;
    }
    /* Modified form: m should be in reasonable range */
    if (params->m < -3.0 || params->m > 5.0) return 0;
    return 1;
}

/* ============================================================================
 * L2: Core Arrhenius Computations
 * ============================================================================
 */

int arrhenius_two_point(double T1, double k1, double T2, double k2,
                         ArrheniusParams *params)
{
    /* Input validation */
    if (params == NULL) return -1;
    if (T1 <= 0.0 || T2 <= 0.0) return -1;
    if (k1 <= 0.0 || k2 <= 0.0) return -1;

    /* Identical temperatures -> infinite slope, cannot determine Ea */
    if (fabs(T2 - T1) < 1e-10) return -1;

    double ln_ratio = log(k2 / k1);
    double inv_diff = (1.0 / T1) - (1.0 / T2);

    if (fabs(inv_diff) < 1e-15) return -1;

    /* Ea = R * ln(k2/k1) / (1/T1 - 1/T2) */
    params->Ea = ARRHENIUS_R_GAS * ln_ratio / inv_diff;

    /* A = k1 * exp(Ea/(R*T1)) */
    params->A = k1 * exp(params->Ea / (ARRHENIUS_R_GAS * T1));

    params->has_modified = 0;
    params->m = 0.0;
    params->T_ref = T1;

    return 0;
}

int arrhenius_rate_constant(const ArrheniusParams *params, double T,
                             RateConstant *result)
{
    if (params == NULL || result == NULL) return -1;
    if (!arrhenius_params_valid(params)) return -1;
    if (T <= 0.0) return -1;

    double exponent = params->Ea / (ARRHENIUS_R_GAS * T);

    /* Guard against overflow in exp() */
    if (exponent > 700.0) {
        result->k = 0.0;
        result->ln_k = -INFINITY;
    } else if (exponent < -700.0) {
        result->k = INFINITY;
        result->ln_k = INFINITY;
    } else {
        if (params->has_modified) {
            /* k = A * T^m * exp(-Ea/(R*T)) */
            result->k = params->A * pow(T, params->m) * exp(-exponent);
        } else {
            /* k = A * exp(-Ea/(R*T)) */
            result->k = params->A * exp(-exponent);
        }
        result->ln_k = log(result->k);
    }

    result->T = T;
    result->T_inv = 1.0 / T;

    return 0;
}

int arrhenius_sensitivity(const ArrheniusParams *params, double T,
                           double *dlnk_dT, double *doubling_dT)
{
    if (params == NULL || dlnk_dT == NULL || doubling_dT == NULL)
        return -1;
    if (!arrhenius_params_valid(params)) return -1;
    if (T <= 0.0) return -1;
    if (params->Ea <= 0.0) {
        /* Zero activation energy: temperature independent */
        *dlnk_dT = 0.0;
        *doubling_dT = INFINITY;
        return 0;
    }

    /* d(ln k)/dT = Ea/(R*T^2) */
    *dlnk_dT = params->Ea / (ARRHENIUS_R_GAS * T * T);

    /* Doubling temperature DT such that k(T+DT) = 2*k(T) */
    /* k(T+DT)/k(T) = exp((Ea/R)*(1/T - 1/(T+DT))) = 2 */
    /* => (Ea/R)*(DT/(T*(T+DT))) = ln(2) */
    /* => DT = T^2 * ln(2) / (Ea/R - T*ln(2)) */
    double denom = params->Ea / ARRHENIUS_R_GAS - T * M_LN2;
    if (denom <= 0.0) {
        *doubling_dT = INFINITY;
    } else {
        *doubling_dT = (T * T * M_LN2) / denom;
    }

    return 0;
}

int arrhenius_inverse_temperature(const ArrheniusParams *params,
                                   double k_target, double *T_out)
{
    if (params == NULL || T_out == NULL) return -1;
    if (!arrhenius_params_valid(params)) return -1;
    if (k_target <= 0.0) return -1;

    /* k_target = A * exp(-Ea/(R*T)) => T = Ea/(R * ln(A/k_target)) */
    double ln_ratio = log(params->A / k_target);

    if (ln_ratio <= 0.0) {
        /* k_target >= A: would need infinite temperature */
        return -1;
    }

    if (params->Ea <= 0.0) {
        /* Zero activation energy: any temperature gives same k */
        *T_out = 298.15;
        return 0;
    }

    *T_out = params->Ea / (ARRHENIUS_R_GAS * ln_ratio);

    return 0;
}

int arrhenius_acceleration_factor(const ArrheniusParams *params,
                                   double T_low, double T_high,
                                   double *af)
{
    if (params == NULL || af == NULL) return -1;
    if (T_low <= 0.0 || T_high <= 0.0) return -1;
    if (params->Ea < 0.0) return -1;

    if (T_high <= T_low) {
        *af = 1.0;
        return 0;
    }

    if (params->Ea == 0.0) {
        *af = 1.0;
        return 0;
    }

    /* AF = exp[(Ea/R) * (1/T_low - 1/T_high)] */
    double exponent = (params->Ea / ARRHENIUS_R_GAS)
                      * (1.0 / T_low - 1.0 / T_high);

    if (exponent > 700.0) {
        *af = INFINITY;
        return 0;
    }

    *af = exp(exponent);
    return 0;
}

int arrhenius_scale_rate(double k_ref, double T_ref, double T,
                          double Ea, double *k_out)
{
    if (k_out == NULL) return -1;
    if (T_ref <= 0.0 || T <= 0.0) return -1;
    if (k_ref <= 0.0) return -1;
    if (Ea < 0.0) return -1;

    if (Ea == 0.0 || fabs(T - T_ref) < 1e-10) {
        *k_out = k_ref;
        return 0;
    }

    /* k(T) = k(T_ref) * exp[(Ea/R)*(1/T_ref - 1/T)] */
    double exponent = (Ea / ARRHENIUS_R_GAS) * (1.0 / T_ref - 1.0 / T);

    if (exponent > 700.0) {
        *k_out = INFINITY;
    } else if (exponent < -700.0) {
        *k_out = 0.0;
    } else {
        *k_out = k_ref * exp(exponent);
    }

    return 0;
}

/* ============================================================================
 * L3: Engineering Quantities
 * ============================================================================
 */

double arrhenius_typical_Ea(int reaction_class)
{
    /* Values from Laidler (1987) and Levenspiel (1999), converted to J/mol */
    static const double Ea_table[10] = {
        5.0e3,     /* 0: Radical recombination (almost barrierless) */
        50.0e3,    /* 1: Bimolecular H-abstraction */
        250.0e3,   /* 2: Unimolecular bond dissociation (C-C ~350, C-H ~420) */
        50.0e3,    /* 3: Enzyme-catalyzed (20-80 kJ/mol) */
        15.0e3,    /* 4: Diffusion-limited in water (~4 kcal/mol) */
        160.0e3,   /* 5: Solid-state decomposition (carbonates, hydrates) */
        200.0e3,   /* 6: Polymer thermal degradation (PE: 190-270) */
        80.0e3,    /* 7: Heterogeneous catalysis (e.g., ammonia synthesis) */
        180.0e3,   /* 8: Combustion (HC + O2, gas phase) */
        100.0e3    /* 9: Thermal runaway onset (organic peroxides, etc.) */
    };

    if (reaction_class < 0 || reaction_class > 9) return -1.0;
    return Ea_table[reaction_class];
}

double arrhenius_typical_logA(int reaction_class, int order)
{
    if (order < 0 || order > 2) return -1.0;
    if (reaction_class < 0 || reaction_class > 9) return -1.0;

    /* log10(A) for first-order (s^-1) */
    static const double logA_table_order1[10] = {
        10.5,  /* 0: recombination */
        13.0,  /* 1: H-abstraction */
        14.0,  /* 2: dissociation */
        10.0,  /* 3: enzyme (k_cat) */
        11.0,  /* 4: diffusion (k_D) */
        12.0,  /* 5: solid decomp */
        13.5,  /* 6: polymer degradation */
        11.5,  /* 7: heterogeneous cat */
        13.0,  /* 8: combustion */
        12.0   /* 9: runaway */
    };

    double base = logA_table_order1[reaction_class];

    /* Adjust for reaction order:
     * Order 0: logA typically -3 to -5 lower (concentration/time units, mol/dm^3*s)
     * Order 2: logA typically +1 to +3 higher (dm^3/(mol*s)) */
    if (order == 0) {
        return base - 4.0;
    } else if (order == 2) {
        return base + 2.0;
    }
    return base;
}

int arrhenius_half_life_temperature(const ArrheniusParams *params,
                                     double half_life, double max_T,
                                     double *T_out)
{
    if (params == NULL || T_out == NULL) return -1;
    if (!arrhenius_params_valid(params)) return -1;
    if (half_life <= 0.0 || max_T <= 0.0) return -1;

    /* First-order: t_1/2 = ln(2)/k
     * k_needed = ln(2) / half_life
     * Then invert Arrhenius to find T */
    double k_needed = M_LN2 / half_life;

    if (k_needed >= params->A) {
        /* Even at infinite T, k_max = A, which is insufficient */
        return -1;
    }

    /* T = Ea/(R * ln(A/k_needed)) */
    double ln_ratio = log(params->A / k_needed);

    if (ln_ratio <= 0.0) return -1;

    double T_required;
    if (params->Ea <= 0.0) {
        T_required = 298.15;
    } else {
        T_required = params->Ea / (ARRHENIUS_R_GAS * ln_ratio);
    }

    if (T_required > max_T) return -1;

    *T_out = T_required;
    return 0;
}

/* ============================================================================
 * L4: Fundamental Laws -- Theoretical Foundations
 * ============================================================================
 */

int arrhenius_linear_form(const KineticPoint *points, size_t n,
                           double *slope, double *intercept, double *r2)
{
    if (points == NULL || n < 2) return -1;
    if (slope == NULL && intercept == NULL && r2 == NULL) return -1;

    double sum_x = 0.0, sum_y = 0.0;
    double sum_xy = 0.0, sum_xx = 0.0, sum_yy = 0.0;
    double sum_w = 0.0;

    for (size_t i = 0; i < n; i++) {
        double w = (points[i].weight > 0.0) ? points[i].weight : 1.0;
        double x = points[i].inv_T;
        double y = points[i].ln_k;

        sum_w  += w;
        sum_x  += w * x;
        sum_y  += w * y;
        sum_xx += w * x * x;
        sum_xy += w * x * y;
        sum_yy += w * y * y;
    }

    double det = sum_w * sum_xx - sum_x * sum_x;

    if (fabs(det) < 1e-30) return -1;

    /* b1 = slope = (n*sum_xy - sum_x*sum_y) / (n*sum_xx - sum_x^2) */
    double b1 = (sum_w * sum_xy - sum_x * sum_y) / det;
    /* b0 = intercept = (sum_y - b1*sum_x) / sum_w */
    double b0 = (sum_y - b1 * sum_x) / sum_w;

    if (slope) *slope = b1;
    if (intercept) *intercept = b0;

    /* R-squared */
    if (r2) {
        double ss_res = 0.0, ss_tot = 0.0;
        double y_mean = sum_y / sum_w;

        for (size_t i = 0; i < n; i++) {
            double w = (points[i].weight > 0.0) ? points[i].weight : 1.0;
            double x = points[i].inv_T;
            double y = points[i].ln_k;
            double y_pred = b0 + b1 * x;
            ss_res += w * (y - y_pred) * (y - y_pred);
            ss_tot += w * (y - y_mean) * (y - y_mean);
        }

        if (ss_tot > 1e-30) {
            *r2 = 1.0 - ss_res / ss_tot;
        } else {
            *r2 = 1.0;
        }
    }

    return 0;
}

int arrhenius_collision_theory_check(double A, double sigma_AB,
                                      double reduced_mass, double T,
                                      int *plausible, double *A_max)
{
    if (plausible == NULL || A_max == NULL) return -1;
    if (sigma_AB <= 0.0 || reduced_mass <= 0.0 || T <= 0.0) return -1;

    /* Collision frequency per unit concentration:
     * Z_AB = N_A * sigma_AB * sqrt(8*k_B*T / (pi*mu))
     *
     * This is the maximum possible bimolecular rate constant.
     * Units: m^3/(mol*s), convert to dm^3/(mol*s) by *1000 */
    double kb = ARRHENIUS_KB;
    double na = ARRHENIUS_NA;
    double pi = 3.14159265358979323846;
    double mean_speed_factor = sqrt(8.0 * kb * T / (pi * reduced_mass));

    /* A_max in dm^3/(mol*s) */
    double A_max_SI = na * sigma_AB * mean_speed_factor;  /* m^3/(mol*s) */
    *A_max = A_max_SI * 1000.0;  /* convert to dm^3/(mol*s) */

    *plausible = (A <= *A_max) ? 1 : 0;

    return 0;
}

int arrhenius_catalysis_enhancement(double Ea_uncat, double Ea_cat,
                                     double T, double *enhancement)
{
    if (enhancement == NULL) return -1;
    if (T <= 0.0) return -1;
    if (Ea_cat < 0.0) return -1;

    /* If uncatalyzed Ea is not given or catalyst doesn't reduce barrier */
    if (Ea_uncat <= Ea_cat) {
        *enhancement = 1.0;
        return 0;
    }

    /* enhancement = exp((Ea_uncat - Ea_cat)/(R*T)) */
    double delta_Ea = Ea_uncat - Ea_cat;
    double exponent = delta_Ea / (ARRHENIUS_R_GAS * T);

    if (exponent > 700.0) {
        *enhancement = INFINITY;
    } else {
        *enhancement = exp(exponent);
    }

    return 0;
}

double arrhenius_number(double Ea, double T)
{
    if (Ea <= 0.0 || T <= 0.0) return -1.0;
    return Ea / (ARRHENIUS_R_GAS * T);
}

/* ============================================================================
 * L5: Kinetic Dataset Management
 * ============================================================================
 */

int kinetic_dataset_init(KineticDataset *ds, size_t initial_capacity)
{
    if (ds == NULL) return -1;
    if (initial_capacity == 0) initial_capacity = 8;

    ds->points = (KineticPoint *)calloc(initial_capacity, sizeof(KineticPoint));
    if (ds->points == NULL) return -1;

    ds->n = 0;
    ds->capacity = initial_capacity;
    return 0;
}

int kinetic_dataset_add(KineticDataset *ds, double T, double k, double weight)
{
    if (ds == NULL) return -1;
    if (T <= 0.0 || k <= 0.0 || weight <= 0.0) return -1;

    /* Resize if needed */
    if (ds->n >= ds->capacity) {
        size_t new_cap = ds->capacity * 2;
        if (new_cap < ds->capacity) return -1;  /* overflow */
        KineticPoint *new_pts = (KineticPoint *)realloc(
            ds->points, new_cap * sizeof(KineticPoint));
        if (new_pts == NULL) return -1;
        ds->points = new_pts;
        ds->capacity = new_cap;
    }

    KineticPoint *pt = &ds->points[ds->n];
    pt->T = T;
    pt->k = k;
    pt->ln_k = log(k);
    pt->inv_T = 1.0 / T;
    pt->weight = weight;
    ds->n++;

    return 0;
}

void kinetic_dataset_free(KineticDataset *ds)
{
    if (ds == NULL) return;
    free(ds->points);
    ds->points = NULL;
    ds->n = 0;
    ds->capacity = 0;
}

/* ============================================================================
 * L5: Arrhenius Fitting -- Linear and Nonlinear
 * ============================================================================
 */

int arrhenius_fit_linear(const KineticDataset *ds, ArrheniusFit *fit)
{
    if (ds == NULL || fit == NULL) return -1;
    if (ds->n < 2) return -1;

    memset(fit, 0, sizeof(ArrheniusFit));

    double sum_w = 0.0, sum_wx = 0.0, sum_wy = 0.0;
    double sum_wxx = 0.0, sum_wxy = 0.0, sum_wyy = 0.0;

    for (size_t i = 0; i < ds->n; i++) {
        double w = ds->points[i].weight;
        double x = ds->points[i].inv_T;
        double y = ds->points[i].ln_k;

        sum_w   += w;
        sum_wx  += w * x;
        sum_wy  += w * y;
        sum_wxx += w * x * x;
        sum_wxy += w * x * y;
        sum_wyy += w * y * y;
    }

    /* Weighted linear regression: y = b0 + b1*x
     * b1 = S_wxy / S_wxx
     * b0 = y_bar - b1 * x_bar */
    double x_bar = sum_wx / sum_w;
    double y_bar = sum_wy / sum_w;

    double S_wxx = sum_wxx - sum_w * x_bar * x_bar;
    double S_wxy = sum_wxy - sum_w * x_bar * y_bar;
    double S_wyy = sum_wyy - sum_w * y_bar * y_bar;

    if (fabs(S_wxx) < 1e-30) return -1;

    double b1 = S_wxy / S_wxx;  /* slope = -Ea/R */
    double b0 = y_bar - b1 * x_bar;  /* intercept = ln(A) */

    /* Fill results */
    fit->ln_A = b0;
    fit->Ea_over_R = -b1;  /* positive value for Ea/R */
    fit->A = exp(b0);
    fit->Ea = -b1 * ARRHENIUS_R_GAS;
    fit->n_points = (int)ds->n;
    fit->m_param = 0.0;

    /* R-squared */
    double ss_res = 0.0, ss_tot = S_wyy;
    for (size_t i = 0; i < ds->n; i++) {
        double x = ds->points[i].inv_T;
        double y_pred = b0 + b1 * x;
        double w = ds->points[i].weight;
        double resid = ds->points[i].ln_k - y_pred;
        ss_res += w * resid * resid;
    }

    if (ss_tot > 1e-30) {
        fit->r_squared = 1.0 - ss_res / ss_tot;
    } else {
        fit->r_squared = 1.0;
    }

    /* RMSE */
    fit->rmse = sqrt(ss_res / sum_w);

    /* Standard errors */
    int n = (int)ds->n;
    double mse = ss_res / (double)(n - 2);
    if (n > 2 && mse > 0.0 && S_wxx > 0.0) {
        double se_b1 = sqrt(mse / S_wxx);
        double se_b0 = sqrt(mse * (1.0 / sum_w + x_bar*x_bar / S_wxx));
        fit->Ea_std_err = se_b1 * ARRHENIUS_R_GAS;
        fit->A_std_err = fit->A * se_b0;  /* delta method: SE(A) = A*SE(ln A) */
        fit->cov_lnA_EaR = -mse * x_bar / S_wxx;
    } else {
        fit->Ea_std_err = 0.0;
        fit->A_std_err = 0.0;
        fit->cov_lnA_EaR = 0.0;
    }

    return 0;
}

int arrhenius_fit_nonlinear(const KineticDataset *ds,
                             const ArrheniusParams *initial_guess,
                             int max_iter, double tol,
                             ArrheniusFit *fit)
{
    if (ds == NULL || initial_guess == NULL || fit == NULL) return -1;
    if (ds->n < 2) return -1;
    if (max_iter <= 0) max_iter = 50;
    if (tol <= 0.0) tol = 1e-8;

    memset(fit, 0, sizeof(ArrheniusFit));

    /* Parameter vector: [ln_A, Ea] */
    double ln_A = log(initial_guess->A);
    double Ea   = initial_guess->Ea;
    double R    = ARRHENIUS_R_GAS;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Compute residuals and Jacobian */
        double JtJ_00 = 0.0, JtJ_01 = 0.0, JtJ_11 = 0.0;
        double JtR_0  = 0.0, JtR_1  = 0.0;
        double ss_res  = 0.0;

        for (size_t i = 0; i < ds->n; i++) {
            double T   = ds->points[i].T;
            double k_obs = ds->points[i].k;
            double w   = ds->points[i].weight;

            double k_pred = exp(ln_A) * exp(-Ea / (R * T));
            double resid  = w * (k_obs - k_pred);

            /* Jacobian entries:
             * dk/d(ln_A) = k_pred
             * dk/d(Ea)   = -k_pred / (R*T) */
            double J0 = w * k_pred;
            double J1 = w * (-k_pred / (R * T));

            JtJ_00 += J0 * J0;
            JtJ_01 += J0 * J1;
            JtJ_11 += J1 * J1;
            JtR_0  += J0 * resid;
            JtR_1  += J1 * resid;
            ss_res += resid * resid;
        }

        /* Gauss-Newton step: (J^T J) * delta = J^T r */
        double det = JtJ_00 * JtJ_11 - JtJ_01 * JtJ_01;

        if (fabs(det) < 1e-30) {
            /* Singular matrix, add damping (Levenberg-Marquardt) */
            double lambda = 0.01;
            JtJ_00 += lambda;
            JtJ_11 += lambda;
            det = JtJ_00 * JtJ_11 - JtJ_01 * JtJ_01;
            if (fabs(det) < 1e-30) return -1;
        }

        double d_ln_A = (JtJ_11 * JtR_0 - JtJ_01 * JtR_1) / det;
        double d_Ea   = (JtJ_00 * JtR_1 - JtJ_01 * JtR_0) / det;

        /* Check convergence */
        if (fabs(d_ln_A) < tol && fabs(d_Ea) < tol) {
            fit->ln_A = ln_A;
            fit->Ea   = Ea;
            fit->A    = exp(ln_A);
            fit->Ea_over_R = Ea / R;
            fit->n_points = (int)ds->n;
            fit->rmse = sqrt(ss_res / (double)ds->n);
            fit->r_squared = 1.0;  /* approximate for nonlinear */
            fit->Ea_std_err = 0.0;
            fit->A_std_err  = 0.0;
            return 0;
        }

        ln_A += d_ln_A;
        Ea   += d_Ea;
    }

    /* If we exit the loop, return the last estimate */
    fit->ln_A = ln_A;
    fit->Ea   = Ea;
    fit->A    = exp(ln_A);
    fit->Ea_over_R = Ea / R;
    fit->n_points = (int)ds->n;
    fit->r_squared = 0.0;
    fit->rmse = 0.0;
    return 0;
}

int arrhenius_fit_modified(const KineticDataset *ds,
                            ArrheniusFit *fit, double *m_out)
{
    if (ds == NULL || fit == NULL || m_out == NULL) return -1;
    if (ds->n < 3) return -1;

    memset(fit, 0, sizeof(ArrheniusFit));

    /* Multiple linear regression:
     * ln(k) = ln(A) + m*ln(T) - (Ea/R)*(1/T)
     * y = b0 + b1*x1 + b2*x2
     * where x1 = ln(T), x2 = 1/T
     *       b0 = ln(A), b1 = m, b2 = -Ea/R */

    double sum_w = 0.0;
    double sum_x1 = 0.0, sum_x2 = 0.0, sum_y = 0.0;
    double sum_x1x1 = 0.0, sum_x1x2 = 0.0, sum_x2x2 = 0.0;
    double sum_x1y = 0.0, sum_x2y = 0.0;

    for (size_t i = 0; i < ds->n; i++) {
        double w = ds->points[i].weight;
        double T = ds->points[i].T;
        double x1 = log(T);
        double x2 = ds->points[i].inv_T;
        double y = ds->points[i].ln_k;

        sum_w += w;
        sum_x1 += w * x1;
        sum_x2 += w * x2;
        sum_y += w * y;
        sum_x1x1 += w * x1 * x1;
        sum_x1x2 += w * x1 * x2;
        sum_x2x2 += w * x2 * x2;
        sum_x1y += w * x1 * y;
        sum_x2y += w * x2 * y;
    }

    /* Set up 2x2 normal equations in deviation form */
    double x1_bar = sum_x1 / sum_w;
    double x2_bar = sum_x2 / sum_w;
    double y_bar  = sum_y / sum_w;

    double S11 = sum_x1x1 - sum_w * x1_bar * x1_bar;
    double S12 = sum_x1x2 - sum_w * x1_bar * x2_bar;
    double S22 = sum_x2x2 - sum_w * x2_bar * x2_bar;
    double S1y = sum_x1y  - sum_w * x1_bar * y_bar;
    double S2y = sum_x2y  - sum_w * x2_bar * y_bar;

    double det = S11 * S22 - S12 * S12;
    if (fabs(det) < 1e-30) return -1;

    double b1 = (S22 * S1y - S12 * S2y) / det;  /* m parameter */
    double b2 = (S11 * S2y - S12 * S1y) / det;  /* -Ea/R */
    double b0 = y_bar - b1 * x1_bar - b2 * x2_bar;  /* ln(A) */

    fit->ln_A = b0;
    fit->A = exp(b0);
    fit->Ea_over_R = -b2;
    fit->Ea = -b2 * ARRHENIUS_R_GAS;
    fit->m_param = b1;
    fit->n_points = (int)ds->n;
    *m_out = b1;

    /* R-squared */
    double ss_res = 0.0, ss_tot = 0.0;
    for (size_t i = 0; i < ds->n; i++) {
        double w = ds->points[i].weight;
        double y = ds->points[i].ln_k;
        double y_pred = b0 + b1 * log(ds->points[i].T)
                        + b2 * ds->points[i].inv_T;
        double resid = y - y_pred;
        ss_res += w * resid * resid;
        ss_tot += w * (y - y_bar) * (y - y_bar);
    }
    fit->r_squared = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 1.0;
    fit->rmse = sqrt(ss_res / sum_w);

    return 0;
}

int arrhenius_predict(const ArrheniusFit *fit, const double *T_array,
                       size_t n, double *k_pred)
{
    if (fit == NULL || T_array == NULL || k_pred == NULL) return -1;
    if (n == 0) return -1;

    double R = ARRHENIUS_R_GAS;
    double lnA = fit->ln_A;

    for (size_t i = 0; i < n; i++) {
        if (T_array[i] <= 0.0) {
            k_pred[i] = -1.0;
            continue;
        }
        if (fit->m_param == 0.0) {
            /* Standard Arrhenius */
            k_pred[i] = exp(lnA) * exp(-fit->Ea / (R * T_array[i]));
        } else {
            /* Modified Arrhenius */
            k_pred[i] = exp(lnA) * pow(T_array[i], fit->m_param)
                        * exp(-fit->Ea / (R * T_array[i]));
        }
    }

    return 0;
}

int arrhenius_confidence_interval(const ArrheniusFit *fit, double T,
                                   double alpha, double *k_lower,
                                   double *k_upper)
{
    if (fit == NULL || k_lower == NULL || k_upper == NULL) return -1;
    if (T <= 0.0) return -1;
    if (alpha <= 0.0 || alpha >= 1.0) return -1;

    /* Variance of ln(k) prediction:
     * Var[ln(k)] = Var[ln(A)] + (1/T)^2*Var[Ea/R]
     *             - 2*(1/T)*Cov[ln(A), Ea/R]
     *
     * Since we stored standard errors, we approximate Var from them.
     * SE(ln A) = A_std_err/A, so Var(ln A) = (A_std_err/A)^2
     * SE(Ea/R) = Ea_std_err/R, so Var(Ea/R) = (Ea_std_err/R)^2 */

    double R = ARRHENIUS_R_GAS;
    double inv_T = 1.0 / T;

    double var_lnA, var_EaR;
    if (fit->A > 0.0) {
        var_lnA = (fit->A_std_err / fit->A);
        var_lnA *= var_lnA;
    } else {
        var_lnA = 0.0;
    }

    if (fit->Ea_std_err > 0.0) {
        var_EaR = (fit->Ea_std_err / R);
        var_EaR *= var_EaR;
    } else {
        var_EaR = 0.0;
    }

    double var_pred = var_lnA + inv_T * inv_T * var_EaR
                      - 2.0 * inv_T * fit->cov_lnA_EaR;

    if (var_pred < 0.0) var_pred = 0.0;

    double se_pred = sqrt(var_pred);

    /* Approximate t-value for (n-2) degrees of freedom.
     * For large n or unknown, use 1.96 for 95% CI (alpha=0.05). */
    double z;
    if (alpha <= 0.10) {
        /* Use normal approximation for 90%, 95%, 99% CI */
        if (alpha < 0.01) z = 2.576;        /* 99% */
        else if (alpha < 0.05) z = 1.96;    /* 95% */
        else z = 1.645;                      /* 90% */
    } else {
        z = 1.0;  /* Conservative for larger alpha */
    }

    double ln_k = fit->ln_A - fit->Ea / (R * T);
    double ln_k_lo = ln_k - z * se_pred;
    double ln_k_hi = ln_k + z * se_pred;

    *k_lower = exp(ln_k_lo);
    *k_upper = exp(ln_k_hi);

    return 0;
}

/* ============================================================================
 * L6: Engineering Problems -- Shelf Life, Reactors, Selectivity
 * ============================================================================
 */

int arrhenius_shelf_life(const ArrheniusParams *params,
                          double T_stress, double T_storage,
                          double degradation_measured, double t_stress,
                          double *shelf_life_out)
{
    if (params == NULL || shelf_life_out == NULL) return -1;
    if (T_stress <= 0.0 || T_storage <= 0.0) return -1;
    if (t_stress <= 0.0) return -1;
    if (degradation_measured <= 0.0 || degradation_measured >= 1.0) return -1;

    /* First-order degradation: C/C0 = exp(-k*t)
     * k_stress = -ln(1-degradation_measured) / t_stress */

    double k_stress = -log(1.0 - degradation_measured) / t_stress;

    /* Compute acceleration factor */
    double af;
    ArrheniusParams params_copy = *params;
    if (arrhenius_acceleration_factor(&params_copy, T_storage, T_stress, &af)
        != 0) {
        /* Fall back: compute from known k_stress and Ea */
        if (params->Ea > 0.0) {
            double exponent = (params->Ea / ARRHENIUS_R_GAS)
                              * (1.0 / T_storage - 1.0 / T_stress);
            af = exp(exponent);
        } else {
            af = 1.0;
        }
    }

    /* k_storage = k_stress / AF */
    double k_storage = k_stress / af;

    /* t_90 = -ln(0.90) / k_storage = 0.10536 / k_storage */
    *shelf_life_out = -log(0.90) / k_storage;

    return 0;
}

int arrhenius_cstr_residence_time(const ArrheniusParams *params,
                                   double T_cstr, double X,
                                   double *tau_out)
{
    if (params == NULL || tau_out == NULL) return -1;
    if (T_cstr <= 0.0) return -1;
    if (X <= 0.0 || X >= 1.0) return -1;

    RateConstant rc;
    if (arrhenius_rate_constant(params, T_cstr, &rc) != 0) return -1;

    /* For 1st-order CSTR: X = k*tau/(1+k*tau) => tau = X/(k*(1-X)) */
    if (rc.k <= 0.0) return -1;
    *tau_out = X / (rc.k * (1.0 - X));

    return 0;
}

int arrhenius_pfr_temperature(const ArrheniusParams *params,
                               double X, double tau, double *T_out)
{
    if (params == NULL || T_out == NULL) return -1;
    if (X <= 0.0 || X >= 1.0) return -1;
    if (tau <= 0.0) return -1;

    /* 1st-order PFR: X = 1 - exp(-k*tau) => k = -ln(1-X)/tau */
    double k_needed = -log(1.0 - X) / tau;

    /* Invert Arrhenius: T = Ea/(R * ln(A/k_needed)) */
    return arrhenius_inverse_temperature(params, k_needed, T_out);
}

int arrhenius_selectivity(double A1, double Ea1, double A2, double Ea2,
                           double T, double *selectivity)
{
    if (selectivity == NULL) return -1;
    if (T <= 0.0) return -1;
    if (A1 <= 0.0 || A2 <= 0.0) return -1;
    if (Ea1 < 0.0 || Ea2 < 0.0) return -1;

    /* S = k1/k2 = (A1/A2) * exp(-(Ea1-Ea2)/(R*T)) */
    double delta_Ea = Ea1 - Ea2;
    double exponent = -delta_Ea / (ARRHENIUS_R_GAS * T);

    if (exponent > 700.0) {
        *selectivity = INFINITY;
    } else if (exponent < -700.0) {
        *selectivity = 0.0;
    } else {
        *selectivity = (A1 / A2) * exp(exponent);
    }

    return 0;
}

int arrhenius_optimal_selectivity_temperature(double A1, double Ea1,
                                               double A2, double Ea2,
                                               double S_target,
                                               double *T_opt)
{
    if (T_opt == NULL) return -1;
    if (A1 <= 0.0 || A2 <= 0.0) return -1;
    if (S_target <= 0.0) return -1;

    double Ea_diff = Ea2 - Ea1;
    if (fabs(Ea_diff) < 1e-10) {
        /* Ea1 = Ea2: selectivity is temperature-independent */
        double S_const = A1 / A2;
        if (fabs(S_const - S_target) < 1e-6) {
            *T_opt = 298.15;  /* any temperature works */
            return 0;
        }
        return -1;  /* Cannot achieve S_target at any T */
    }

    /* T = (Ea2 - Ea1) / (R * ln(S_target * A2/A1)) */
    double ln_arg = log(S_target * A2 / A1);

    if (fabs(ln_arg) < 1e-15) return -1;  /* Would require infinite T */

    *T_opt = Ea_diff / (ARRHENIUS_R_GAS * ln_arg);

    if (*T_opt <= 0.0) return -1;
    return 0;
}

int arrhenius_effectiveness_factor(double Ea, double T_surface,
                                    double delta_H_rxn, double k_eff,
                                    double C_bulk, double D_eff,
                                    double *eta_max)
{
    if (eta_max == NULL) return -1;
    if (T_surface <= 0.0 || k_eff <= 0.0 || C_bulk <= 0.0 || D_eff <= 0.0)
        return -1;
    if (Ea <= 0.0) {
        *eta_max = 1.0;
        return 0;
    }

    /* Prater number:
     * beta = (-delta_H_rxn) * D_eff * C_bulk / (k_eff * T_surface) */
    double beta = (-delta_H_rxn) * D_eff * C_bulk / (k_eff * T_surface);

    /* Arrhenius number */
    double Arr = Ea / (ARRHENIUS_R_GAS * T_surface);

    /* Maximum effectiveness factor (exothermic case, beta > 0):
     * eta_max ~ exp[Arr * beta / (1 + beta)]
     *
     * For endothermic (beta < 0), eta_max <= 1 always. */
    if (beta > 0.0) {
        double exponent = Arr * beta / (1.0 + beta);
        if (exponent > 50.0) {
            *eta_max = 1e20;  /* extremely large */
        } else {
            *eta_max = exp(exponent);
        }
    } else {
        *eta_max = 1.0;
    }

    return 0;
}
