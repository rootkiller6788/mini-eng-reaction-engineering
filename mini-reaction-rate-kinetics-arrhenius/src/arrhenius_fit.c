/**
 * @file arrhenius_fit.c
 * @brief Arrhenius Parameter Fitting with Full Statistics
 *
 * Implements advanced statistical methods for Arrhenius parameter
 * estimation, including:
 *   - Weighted linear least squares with complete error statistics
 *   - Outlier detection via studentized residuals and Cook's distance
 *   - Bootstrap confidence intervals (non-parametric)
 *   - Model comparison (AIC, AICc, BIC)
 *   - Isoconversional methods: Kissinger, Ozawa-Flynn-Wall,
 *     Friedman differential, and Vyazovkin advanced integral method
 *
 * These methods are essential for rigorous kinetic analysis in
 * thermal analysis (TGA, DSC, DTA) and for assessing the validity
 * of the Arrhenius assumption.
 *
 * Reference: Brown et al. (2000) Thermochimica Acta 355:125
 *            Vyazovkin et al. (2011) Thermochimica Acta 520:1 (ICTAC)
 *            Box, Hunter & Hunter, Statistics for Experimenters, 2nd Ed
 */

#include "arrhenius_fit.h"
#include "arrhenius.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L5: Weighted Linear Fit with Full Statistics
 * ============================================================================
 */

int arrhenius_weighted_linear_fit(const double *x, const double *y,
                                   const double *w, size_t n,
                                   LinearFitStats *stats)
{
    if (x == NULL || y == NULL || stats == NULL) return -1;
    if (n < 2) return -1;

    memset(stats, 0, sizeof(LinearFitStats));
    stats->n = (int)n;
    stats->df_resid = (int)n - 2;

    double sum_w = 0.0, sum_wx = 0.0, sum_wy = 0.0;
    double sum_wxx = 0.0, sum_wxy = 0.0, sum_wyy = 0.0;

    for (size_t i = 0; i < n; i++) {
        double wi = (w != NULL && w[i] > 0.0) ? w[i] : 1.0;
        double xi = x[i];
        double yi = y[i];

        sum_w  += wi;
        sum_wx += wi * xi;
        sum_wy += wi * yi;
        sum_wxx += wi * xi * xi;
        sum_wxy += wi * xi * yi;
        sum_wyy += wi * yi * yi;
    }

    /* Weighted means */
    double x_bar = sum_wx / sum_w;
    double y_bar = sum_wy / sum_w;

    /* Deviation sums of squares */
    double S_xx = sum_wxx - sum_w * x_bar * x_bar;
    double S_xy = sum_wxy - sum_w * x_bar * y_bar;
    double S_yy = sum_wyy - sum_w * y_bar * y_bar;

    if (fabs(S_xx) < 1e-30) {
        /* Sxx near zero: x values are all nearly identical */
        return -1;
    }

    /* Slope and intercept */
    double b1 = S_xy / S_xx;
    double b0 = y_bar - b1 * x_bar;
    stats->slope = b1;
    stats->intercept = b0;

    /* SSE and MSE */
    double sse = 0.0;
    for (size_t i = 0; i < n; i++) {
        double wi = (w != NULL && w[i] > 0.0) ? w[i] : 1.0;
        double y_pred = b0 + b1 * x[i];
        double resid = y[i] - y_pred;
        sse += wi * resid * resid;
    }

    double mse = (stats->df_resid > 0) ? sse / (double)stats->df_resid : 0.0;
    stats->resid_std = sqrt(mse);

    /* Standard errors */
    if (stats->df_resid > 0 && S_xx > 0.0) {
        stats->se_slope = sqrt(mse / S_xx);
        stats->se_intercept = sqrt(mse * (1.0 / sum_w + x_bar*x_bar / S_xx));
    }

    /* R-squared */
    if (S_yy > 1e-30) {
        stats->r2 = 1.0 - sse / S_yy;
    } else {
        stats->r2 = 1.0;
    }
    stats->r2_adj = 1.0 - (1.0 - stats->r2) * (double)(n - 1)
                    / (double)stats->df_resid;

    /* F-statistic */
    if (stats->df_resid > 0 && mse > 0.0 && S_xx > 0.0) {
        double msr = b1 * b1 * S_xx;  /* Regression mean square (1 df) */
        stats->f_stat = msr / mse;
        /* p-value approximation from F(1, n-2) = t^2 */
        double t_val = fabs(b1) / stats->se_slope;
        /* Approximate p-value using normal approximation */
        stats->p_value = 2.0 * (1.0 - 0.5 * (1.0 + erf(-t_val / sqrt(2.0))));
        /* Clamp p-value to valid range */
        if (stats->p_value < 0.0) stats->p_value = 0.0;
        if (stats->p_value > 1.0) stats->p_value = 1.0;
    }

    return 0;
}

/* ============================================================================
 * L5: Outlier Detection
 * ============================================================================
 */

int arrhenius_outlier_detect(const KineticDataset *ds,
                              const ArrheniusFit *fit,
                              OutlierInfo *outliers,
                              size_t *n_outliers, double alpha)
{
    if (ds == NULL || fit == NULL || outliers == NULL || n_outliers == NULL)
        return -1;
    if (ds->n < 4) {
        /* Need at least 4 points for meaningful outlier detection */
        *n_outliers = 0;
        return 0;
    }
    if (alpha <= 0.0 || alpha >= 1.0) return -1;

    size_t n = ds->n;
    double R = ARRHENIUS_R_GAS;

    /* Compute leverages h_ii for linear regression */
    double sum_x = 0.0, sum_w = 0.0;
    for (size_t i = 0; i < n; i++) {
        double w = ds->points[i].weight;
        sum_x += w * ds->points[i].inv_T;
        sum_w += w;
    }
    double x_bar = sum_x / sum_w;

    /* Compute S_xx */
    double S_xx = 0.0;
    for (size_t i = 0; i < n; i++) {
        double w = ds->points[i].weight;
        double x = ds->points[i].inv_T;
        S_xx += w * (x - x_bar) * (x - x_bar);
    }

    /* Compute residuals and leverages */
    double *residuals = (double *)malloc(n * sizeof(double));
    double *leverages = (double *)malloc(n * sizeof(double));
    if (residuals == NULL || leverages == NULL) {
        free(residuals);
        free(leverages);
        return -1;
    }

    for (size_t i = 0; i < n; i++) {
        double w = ds->points[i].weight;
        double x = ds->points[i].inv_T;
        double y_obs = ds->points[i].ln_k;
        double y_pred = fit->ln_A - fit->Ea / (R * ds->points[i].T);

        residuals[i] = y_obs - y_pred;

        /* Leverage: h_ii = w_i * (1/n + (x_i - x_bar)^2 / S_xx) */
        if (S_xx > 0.0) {
            leverages[i] = w * (1.0 / sum_w + (x - x_bar)*(x - x_bar) / S_xx);
        } else {
            leverages[i] = w / sum_w;
        }
    }

    /* Compute MSE from all residuals */
    double sse = 0.0;
    for (size_t i = 0; i < n; i++) {
        sse += ds->points[i].weight * residuals[i] * residuals[i];
    }
    double mse = sse / (double)(n - 2);

    /* Critical t-value approximation for studentized residuals */
    /* For large n, use normal: t_crit ~ 2.0 for alpha=0.05 */
    double t_crit;
    if (alpha <= 0.10) {
        if (alpha <= 0.01) t_crit = 3.0;
        else if (alpha <= 0.05) t_crit = 2.5;
        else t_crit = 1.8;
    } else {
        t_crit = 1.5;
    }

    size_t n_out = 0;
    for (size_t i = 0; i < n; i++) {
        /* Externally studentized residual:
         * t_i = e_i / sqrt(MSE_(i) * (1 - h_ii))
         * where MSE_(i) is MSE computed without point i */
        double h_ii = leverages[i];
        if (h_ii >= 1.0) {
            /* Point with leverage 1: essentially determines its own fit */
            OutlierInfo *oi = &outliers[n_out];
            oi->index = (int)i;
            oi->studentized_resid = INFINITY;
            oi->cooks_d = INFINITY;
            oi->dffits = INFINITY;
            oi->is_outlier = 1;
            n_out++;
            continue;
        }

        /* Approximate studentized residual using full MSE:
         * This is the internally studentized residual.
         * For externally studentized, we'd need to refit n times. */
        double se_resid = sqrt(mse * (1.0 - h_ii));
        double stud_resid = (se_resid > 0.0) ? fabs(residuals[i]) / se_resid : 0.0;

        /* Cook's distance:
         * D_i = (r_i^2 / p) * (h_ii / (1 - h_ii)^2)
         * where r_i is the standardized residual, p = 2 parameters */
        double r_i = residuals[i] / sqrt(mse * (1.0 - h_ii));
        double cooks_d = (r_i * r_i / 2.0) * (h_ii / ((1.0 - h_ii)*(1.0 - h_ii)));

        /* DFFITS:
         * DFFITS_i = t_i * sqrt(h_ii / (1 - h_ii))
         * where t_i is the studentized residual */
        double dffits = stud_resid * sqrt(h_ii / (1.0 - h_ii));

        OutlierInfo *oi = &outliers[n_out];
        oi->index = (int)i;
        oi->studentized_resid = stud_resid;
        oi->cooks_d = cooks_d;
        oi->dffits = dffits;
        oi->is_outlier = (stud_resid > t_crit || cooks_d > 4.0/(double)n) ? 1 : 0;
        n_out++;
    }

    *n_outliers = n_out;
    free(residuals);
    free(leverages);
    return 0;
}

/* ============================================================================
 * L5: Bootstrap Confidence Intervals
 * ============================================================================
 */

/**
 * Simple pseudo-random number generator (inline for bootstrap).
 * Uses xorshift32 for speed.
 */
static unsigned int xorshift_state = 2463534242;

static unsigned int xorshift32(void)
{
    unsigned int x = xorshift_state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    xorshift_state = x;
    return x;
}

static double xorshift_double(void)
{
    return (double)xorshift32() / 4294967296.0;
}

int arrhenius_bootstrap_ci(const KineticDataset *ds,
                            int B, double alpha,
                            double *A_lo, double *A_hi,
                            double *Ea_lo, double *Ea_hi)
{
    if (ds == NULL || A_lo == NULL || A_hi == NULL
        || Ea_lo == NULL || Ea_hi == NULL) return -1;
    if (ds->n < 3 || B < 100) return -1;
    if (alpha <= 0.0 || alpha >= 1.0) return -1;

    /* Allocate arrays for bootstrap replicates */
    double *A_boot = (double *)malloc(B * sizeof(double));
    double *Ea_boot = (double *)malloc(B * sizeof(double));
    if (A_boot == NULL || Ea_boot == NULL) {
        free(A_boot);
        free(Ea_boot);
        return -1;
    }

    size_t n = ds->n;

    /* Allocate resampled dataset */
    KineticDataset resampled;
    if (kinetic_dataset_init(&resampled, n) != 0) {
        free(A_boot);
        free(Ea_boot);
        return -1;
    }

    for (int b = 0; b < B; b++) {
        /* Reset resampled dataset */
        resampled.n = 0;

        /* Sample n points with replacement */
        for (size_t j = 0; j < n; j++) {
            size_t idx = (size_t)(xorshift_double() * (double)n);
            if (idx >= n) idx = n - 1;

            KineticPoint *pt = &ds->points[idx];
            if (kinetic_dataset_add(&resampled, pt->T, pt->k, pt->weight) != 0) {
                break;
            }
        }

        /* Fit Arrhenius */
        ArrheniusFit fit;
        if (arrhenius_fit_linear(&resampled, &fit) == 0) {
            A_boot[b] = fit.A;
            Ea_boot[b] = fit.Ea;
        } else {
            A_boot[b] = 1.0;
            Ea_boot[b] = 0.0;
        }
    }

    kinetic_dataset_free(&resampled);

    /* Sort bootstrap replicates */
    /* Simple insertion sort (B is typically <= 10000) */
    for (int i = 1; i < B; i++) {
        double key_A = A_boot[i], key_Ea = Ea_boot[i];
        int j = i - 1;
        while (j >= 0 && A_boot[j] > key_A) {
            A_boot[j+1] = A_boot[j];
            Ea_boot[j+1] = Ea_boot[j];
            j--;
        }
        A_boot[j+1] = key_A;
        Ea_boot[j+1] = key_Ea;
    }

    /* Separate sort for Ea (they might be differently ordered) */
    for (int i = 1; i < B; i++) {
        double key = Ea_boot[i];
        int j = i - 1;
        while (j >= 0 && Ea_boot[j] > key) {
            Ea_boot[j+1] = Ea_boot[j];
            j--;
        }
        Ea_boot[j+1] = key;
    }

    /* Percentile confidence intervals */
    int lo_idx = (int)(alpha / 2.0 * (double)B);
    int hi_idx = (int)((1.0 - alpha / 2.0) * (double)B);
    if (lo_idx < 0) lo_idx = 0;
    if (hi_idx >= B) hi_idx = B - 1;
    if (lo_idx >= B) lo_idx = B - 1;
    if (hi_idx < 0) hi_idx = 0;

    *A_lo = A_boot[lo_idx];
    *A_hi = A_boot[hi_idx];
    *Ea_lo = Ea_boot[lo_idx];
    *Ea_hi = Ea_boot[hi_idx];

    free(A_boot);
    free(Ea_boot);
    return 0;
}

/* ============================================================================
 * L5: Model Comparison Criteria
 * ============================================================================
 */

int arrhenius_model_criteria(double sse, size_t n, int p,
                              ModelCriteria *crit)
{
    if (crit == NULL) return -1;
    if (n < (size_t)(p + 1) || sse < 0.0) return -1;

    memset(crit, 0, sizeof(ModelCriteria));
    crit->n_params = p;

    double n_d = (double)n;

    /* AIC = n * ln(SSE/n) + 2*p */
    double sigma2 = sse / n_d;
    if (sigma2 <= 0.0) sigma2 = 1e-30;
    crit->aic = n_d * log(sigma2) + 2.0 * (double)p;

    /* AICc = AIC + 2*p*(p+1)/(n-p-1) (Hurvich & Tsai, 1989) */
    if (n > (size_t)(p + 1)) {
        crit->aicc = crit->aic + 2.0*(double)p*((double)p+1.0)
                     / (n_d - (double)p - 1.0);
    } else {
        crit->aicc = crit->aic;
    }

    /* BIC = n * ln(SSE/n) + p * ln(n) */
    crit->bic = n_d * log(sigma2) + (double)p * log(n_d);

    return 0;
}

/* ============================================================================
 * L7: Isoconversional Methods (Model-Free Kinetics)
 * ============================================================================
 */

int kissinger_method(const double *beta, const double *Tp,
                      size_t n_rates, double *Ea_out,
                      double *A_out, double *r2_out)
{
    if (beta == NULL || Tp == NULL || Ea_out == NULL) return -1;
    if (n_rates < 3) return -1;

    double R = ARRHENIUS_R_GAS;
    double sum_x = 0.0, sum_y = 0.0;
    double sum_xx = 0.0, sum_xy = 0.0, sum_yy = 0.0;

    for (size_t i = 0; i < n_rates; i++) {
        if (beta[i] <= 0.0 || Tp[i] <= 0.0) return -1;

        /* Kissinger plot: y = ln(beta/Tp^2), x = 1/Tp */
        double x = 1.0 / Tp[i];
        double y = log(beta[i] / (Tp[i] * Tp[i]));

        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
        sum_yy += y * y;
    }

    double n_d = (double)n_rates;
    double det = n_d * sum_xx - sum_x * sum_x;
    if (fabs(det) < 1e-30) return -1;

    double slope = (n_d * sum_xy - sum_x * sum_y) / det;
    double intercept = (sum_y - slope * sum_x) / n_d;

    /* Ea = -slope * R */
    *Ea_out = -slope * R;

    /* A = exp(intercept) * Ea/R */
    if (A_out) {
        *A_out = exp(intercept) * (*Ea_out) / R;
    }

    /* R-squared */
    if (r2_out) {
        double y_mean = sum_y / n_d;
        double ss_res = 0.0, ss_tot = 0.0;
        for (size_t i = 0; i < n_rates; i++) {
            double y_pred = intercept + slope / Tp[i];
            double y_obs  = log(beta[i] / (Tp[i] * Tp[i]));
            double resid = y_obs - y_pred;
            ss_res += resid * resid;
            ss_tot += (y_obs - y_mean) * (y_obs - y_mean);
        }
        *r2_out = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 1.0;
    }

    return 0;
}

int ozawa_flynn_wall_method(const double *beta, const double *T_alpha,
                              size_t n_rates, double *Ea_out,
                              double *r2_out)
{
    if (beta == NULL || T_alpha == NULL || Ea_out == NULL) return -1;
    if (n_rates < 3) return -1;

    double R = ARRHENIUS_R_GAS;
    double sum_x = 0.0, sum_y = 0.0;
    double sum_xx = 0.0, sum_xy = 0.0, sum_yy = 0.0;

    for (size_t i = 0; i < n_rates; i++) {
        if (beta[i] <= 0.0 || T_alpha[i] <= 0.0) return -1;

        /* OFW plot: y = ln(beta), x = 1/T_alpha */
        double x = 1.0 / T_alpha[i];
        double y = log(beta[i]);

        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
        sum_yy += y * y;
    }

    double n_d = (double)n_rates;
    double det = n_d * sum_xx - sum_x * sum_x;
    if (fabs(det) < 1e-30) return -1;

    double slope = (n_d * sum_xy - sum_x * sum_y) / det;

    /* OFW correction: slope = -1.052 * Ea/R
     * => Ea = -slope * R / 1.052 */
    *Ea_out = -slope * R / 1.052;

    if (r2_out) {
        double intercept = (sum_y - slope * sum_x) / n_d;
        double y_mean = sum_y / n_d;
        double ss_res = 0.0, ss_tot = 0.0;
        for (size_t i = 0; i < n_rates; i++) {
            double y_pred = intercept + slope / T_alpha[i];
            double y_obs  = log(beta[i]);
            double resid = y_obs - y_pred;
            ss_res += resid * resid;
            ss_tot += (y_obs - y_mean) * (y_obs - y_mean);
        }
        *r2_out = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 1.0;
    }

    return 0;
}

int friedman_method(const double *T_alpha, const double *dadt,
                     size_t n_rates, double *Ea_out, double *r2_out)
{
    if (T_alpha == NULL || dadt == NULL || Ea_out == NULL) return -1;
    if (n_rates < 3) return -1;

    double R = ARRHENIUS_R_GAS;
    double sum_x = 0.0, sum_y = 0.0;
    double sum_xx = 0.0, sum_xy = 0.0, sum_yy = 0.0;

    for (size_t i = 0; i < n_rates; i++) {
        if (T_alpha[i] <= 0.0 || dadt[i] <= 0.0) return -1;

        /* Friedman plot: y = ln(d(alpha)/dt), x = 1/T */
        double x = 1.0 / T_alpha[i];
        double y = log(dadt[i]);

        sum_x += x;
        sum_y += y;
        sum_xx += x * x;
        sum_xy += x * y;
        sum_yy += y * y;
    }

    double n_d = (double)n_rates;
    double det = n_d * sum_xx - sum_x * sum_x;
    if (fabs(det) < 1e-30) return -1;

    double slope = (n_d * sum_xy - sum_x * sum_y) / det;
    *Ea_out = -slope * R;

    if (r2_out) {
        double intercept = (sum_y - slope * sum_x) / n_d;
        double y_mean = sum_y / n_d;
        double ss_res = 0.0, ss_tot = 0.0;
        for (size_t i = 0; i < n_rates; i++) {
            double y_pred = intercept + slope / T_alpha[i];
            double y_obs  = log(dadt[i]);
            double resid = y_obs - y_pred;
            ss_res += resid * resid;
            ss_tot += (y_obs - y_mean) * (y_obs - y_mean);
        }
        *r2_out = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 1.0;
    }

    return 0;
}

/* ============================================================================
 * L8: Vyazovkin Advanced Isoconversional Method
 * ============================================================================
 */

/**
 * Temperature integral approximation using Senum-Yang (1977) 4th degree.
 *
 * p(x) = exp(-x)/x * (x^4 + 18x^3 + 86x^2 + 96x) /
 *                     (x^4 + 20x^3 + 120x^2 + 240x + 120)
 *
 * where x = Ea/(R*T). This is accurate to 10^-5 for x > 20.
 * For x < 20, we use the 3rd degree rational approximation.
 *
 * Reference: Senum & Yang (1977) J. Thermal Anal. 11:445.
 */
static double temperature_integral_approx(double x)
{
    if (x < 1e-10) return 1e30;

    double num, den;
    if (x > 20.0) {
        num = x*x*x*x + 18.0*x*x*x + 86.0*x*x + 96.0*x;
        den = x*x*x*x + 20.0*x*x*x + 120.0*x*x + 240.0*x + 120.0;
    } else {
        /* 3rd degree for smaller x */
        num = x*x*x + 14.0*x*x + 46.0*x + 24.0;
        den = x*x*x + 16.0*x*x + 72.0*x + 96.0;
    }
    return exp(-x) / x * (num / den);
}

int vyazovkin_method(const double *beta, const double *T_alpha,
                      size_t n_rates, double *Ea_out)
{
    if (beta == NULL || T_alpha == NULL || Ea_out == NULL) return -1;
    if (n_rates < 3) return -1;

    double R = ARRHENIUS_R_GAS;

    /* Vyazovkin method minimizes:
     * Phi(Ea) = Sum_i Sum_{j > i} [ I(Ea, T_i) * beta_j ] /
     *                               [ I(Ea, T_j) * beta_i ]
     *
     * where I(Ea, T) = integral of exp(-Ea/(R*T)) dT.
     * Using temperature integral approximation:
     * I(Ea, T) ~ (Ea/R) * p(Ea/(R*T))
     */

    /* Grid search for Ea that minimizes Phi */
    double Ea_best = 100000.0;  /* Start guess: 100 kJ/mol */
    double Phi_best = 1e100;

    /* Search range: 20 kJ/mol to 500 kJ/mol */
    for (int step = 0; step < 500; step++) {
        double Ea = 20000.0 + (double)step * 1000.0;  /* 1 kJ/mol steps */

        double Phi = 0.0;
        int count = 0;

        for (size_t i = 0; i < n_rates; i++) {
            double x_i = Ea / (R * T_alpha[i]);
            double I_i = (Ea / R) * temperature_integral_approx(x_i);

            for (size_t j = i + 1; j < n_rates; j++) {
                double x_j = Ea / (R * T_alpha[j]);
                double I_j = (Ea / R) * temperature_integral_approx(x_j);

                if (I_i > 0.0 && I_j > 0.0) {
                    double ratio = (I_i * beta[j]) / (I_j * beta[i]);
                    Phi += ratio;
                    count++;
                }
            }
        }

        /* Phi should ideally equal 1 for each pair, so total = n_pairs */
        if (count > 0) {
            Phi = fabs(Phi / (double)count - 1.0);  /* Deviation from ideal */
        }

        if (Phi < Phi_best) {
            Phi_best = Phi;
            Ea_best = Ea;
        }
    }

    *Ea_out = Ea_best;
    return 0;
}
