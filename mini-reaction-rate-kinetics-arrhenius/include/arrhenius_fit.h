/**
 * @file arrhenius_fit.h
 * @brief Arrhenius Parameter Fitting, Statistics, and Model Selection
 *
 * This module handles the full statistical treatment of Arrhenius
 * parameter estimation, including:
 *   - Weighted and unweighted linear regression
 *   - Nonlinear least squares (Levenberg-Marquardt)
 *   - Modified Arrhenius (Kooij) fitting
 *   - Outlier detection (studentized residuals)
 *   - Model comparison (AIC, BIC)
 *   - Bootstrap confidence intervals
 *   - Isoconversional methods (Kissinger, OFW)
 *
 * Reference: Box, Hunter & Hunter, Statistics for Experimenters, 2nd Ed
 *            Vyazovkin, Isoconversional Kinetics, 2nd Ed
 *            Brown et al., Thermochimica Acta 355:125 (2000)
 */

#ifndef ARRHENIUS_FIT_H
#define ARRHENIUS_FIT_H

#include "arrhenius.h"
#include <stddef.h>

/* ===================================================================
 * L1: Core Definitions
 * =================================================================== */

/**
 * Linear regression statistics for Arrhenius fitting.
 */
typedef struct {
    double slope;         /* -Ea/R */
    double intercept;     /* ln(A) */
    double se_slope;      /* Standard error of slope */
    double se_intercept;  /* Standard error of intercept */
    double r2;            /* R-squared */
    double r2_adj;        /* Adjusted R-squared */
    double f_stat;        /* F-statistic for overall significance */
    double p_value;       /* p-value for F-test */
    double resid_std;     /* Residual standard deviation */
    int    n;             /* Sample size */
    int    df_resid;      /* Residual degrees of freedom (n-2) */
} LinearFitStats;

/**
 * Outlier detection result for a single data point.
 */
typedef struct {
    int    index;             /* Point index in dataset */
    double studentized_resid; /* Externally studentized residual */
    double cooks_d;           /* Cook's distance */
    double dffits;            /* DFFITS influence measure */
    int    is_outlier;        /* 1 if |studentized_resid| > threshold */
} OutlierInfo;

/**
 * Model comparison criteria for selecting between Arrhenius forms.
 */
typedef struct {
    double aic;    /* Akaike Information Criterion */
    double bic;    /* Bayesian Information Criterion (Schwarz) */
    double aicc;   /* Corrected AIC for small samples */
    int    n_params; /* Number of model parameters */
} ModelCriteria;

/* ===================================================================
 * L5: Engineering Methods
 * =================================================================== */

/**
 * Weighted linear least-squares with full statistics.
 *
 * Fits y = b0 + b1*x with weights w_i.
 * Returns complete LinearFitStats including standard errors,
 * p-values, and residual diagnostics.
 *
 * Standard error formulas:
 *   SE(b1) = sqrt(MSE / S_xx)
 *   SE(b0) = sqrt(MSE * (1/n + x_bar^2/S_xx))
 * where MSE = SSE/(n-2) is the mean square error.
 *
 * @param x Independent variable array (1/T for Arrhenius)
 * @param y Dependent variable array (ln(k))
 * @param w Weights array (NULL for equal weights)
 * @param n Number of points
 * @param stats Output statistics
 * @return 0 on success, -1 if n < 2
 */
int arrhenius_weighted_linear_fit(const double *x, const double *y,
                                   const double *w, size_t n,
                                   LinearFitStats *stats);

/**
 * Detect outliers in Arrhenius data using studentized residuals.
 *
 * Computes externally studentized (jackknife) residuals for each point.
 * Points with |t_i| > t_critical(alpha/2, n-3) are flagged as outliers.
 *
 * Also computes Cook's distance D_i to assess influence:
 *   D_i = r_i^2 * h_ii / [p * (1-h_ii)]
 * where h_ii is the leverage and p is number of parameters.
 *
 * Common threshold: D_i > 4/n is influential.
 *
 * @param ds Kinetic dataset
 * @param fit Current Arrhenius fit
 * @param outliers Output array of OutlierInfo (pre-allocated to ds->n)
 * @param n_outliers Output: number of outliers detected
 * @param alpha Significance level (0.05 for 5%)
 * @return 0 on success
 */
int arrhenius_outlier_detect(const KineticDataset *ds,
                              const ArrheniusFit *fit,
                              OutlierInfo *outliers,
                              size_t *n_outliers, double alpha);

/**
 * Bootstrap confidence intervals for Arrhenius parameters.
 *
 * Non-parametric bootstrap: resample data with replacement,
 * refit Arrhenius parameters B times, and compute percentile
 * confidence intervals from the empirical distribution.
 *
 * This avoids the normality assumption of standard CIs and
 * handles the nonlinearity of the Arrhenius equation.
 *
 * @param ds Kinetic dataset
 * @param B Number of bootstrap replicates (recommend >= 1000)
 * @param alpha Significance level (0.05 for 95% CI)
 * @param A_lo, A_hi Output: CI for A
 * @param Ea_lo, Ea_hi Output: CI for Ea [J/mol]
 * @return 0 on success
 */
int arrhenius_bootstrap_ci(const KineticDataset *ds,
                            int B, double alpha,
                            double *A_lo, double *A_hi,
                            double *Ea_lo, double *Ea_hi);

/**
 * Compute model selection criteria (AIC, AICc, BIC).
 *
 * AIC = n*ln(SSE/n) + 2*p
 * AICc = AIC + 2*p*(p+1)/(n-p-1)  (Hurvich & Tsai correction)
 * BIC = n*ln(SSE/n) + p*ln(n)
 *
 * Lower values indicate better model (better fit with fewer parameters).
 * Used to compare standard (p=2) vs modified (p=3) Arrhenius.
 *
 * The difference delta = AIC_i - AIC_min:
 *   delta < 2: both models equally supported
 *   2 < delta < 7: considerably less support
 *   delta > 10: essentially no support
 *
 * @param sse Sum of squared errors
 * @param n Number of data points
 * @param p Number of model parameters
 * @param crit Output model criteria
 * @return 0 on success
 */
int arrhenius_model_criteria(double sse, size_t n, int p,
                              ModelCriteria *crit);

/* ===================================================================
 * L7: Applications -- Isoconversional Kinetics (ICTAC)
 * =================================================================== */

/**
 * Kissinger method for activation energy from DSC/DTA peak temperatures.
 *
 * For multiple heating rates beta_i [K/s], measure peak temperature T_p_i [K].
 * The Kissinger equation (Kissinger, Anal. Chem. 1957):
 *
 *   ln(beta/T_p^2) = -Ea/(R*T_p) + ln(A*R/Ea)
 *
 * Plot ln(beta/T_p^2) vs 1/T_p: slope = -Ea/R.
 *
 * This is the most widely cited method in thermal analysis.
 * Assumption: first-order reaction, peak maximum corresponds to
 * maximum reaction rate.
 *
 * Reference: Kissinger, H.E. (1957) Analytical Chemistry 29:1702-1706.
 *            ICTAC Kinetics Committee Recommendations (2011).
 *
 * @param beta Heating rates [K/s] (n_rates elements)
 * @param Tp Peak temperatures [K]
 * @param n_rates Number of heating rates (>= 3 recommended)
 * @param Ea_out Output: activation energy [J/mol]
 * @param A_out Output: pre-exponential factor
 * @param r2_out Output: R-squared of Kissinger plot
 * @return 0 on success
 */
int kissinger_method(const double *beta, const double *Tp,
                      size_t n_rates, double *Ea_out,
                      double *A_out, double *r2_out);

/**
 * Ozawa-Flynn-Wall (OFW) isoconversional method.
 *
 * For each conversion level alpha, at multiple heating rates beta_i:
 *
 *   ln(beta) = const - 1.052 * Ea(alpha)/(R*T_alpha_i)
 *
 * Plot ln(beta) vs 1/T_alpha: slope = -1.052*Ea(alpha)/R.
 *
 * This method does not assume a reaction model, making it
 * "model-free." The factor 1.052 comes from the Doyle
 * temperature integral approximation.
 *
 * Reference: Ozawa, T. (1965) Bull. Chem. Soc. Jpn. 38:1881.
 *            Flynn & Wall (1966) J. Polym. Sci. B 4:323.
 *
 * @param beta Heating rates [K/s]
 * @param T_alpha Temperatures at conversion alpha for each rate [K]
 * @param n_rates Number of heating rates
 * @param Ea_out Output: Ea at this conversion [J/mol]
 * @param r2_out Output: R-squared
 * @return 0 on success
 */
int ozawa_flynn_wall_method(const double *beta, const double *T_alpha,
                              size_t n_rates, double *Ea_out,
                              double *r2_out);

/**
 * Friedman differential isoconversional method.
 *
 * From the rate equation at fixed conversion alpha:
 *
 *   ln(d(alpha)/dt) = ln[A*f(alpha)] - Ea(alpha)/(R*T)
 *
 * Plot ln(d_alpha/dt) vs 1/T at constant alpha for different
 * heating rates: slope = -Ea(alpha)/R.
 *
 * This is the most general isoconversional method as it
 * does not use any temperature integral approximation.
 * However, it requires rate data (d_alpha/dt), which are
 * noisier than integral data.
 *
 * Reference: Friedman, H.L. (1964) J. Polym. Sci. C 6:183.
 *
 * @param T_alpha Temperatures at conversion alpha
 * @param dadt Conversion rates d(alpha)/dt at those points
 * @param n_rates Number of heating rates
 * @param Ea_out Output: Ea at this conversion [J/mol]
 * @param r2_out Output: R-squared
 * @return 0 on success
 */
int friedman_method(const double *T_alpha, const double *dadt,
                     size_t n_rates, double *Ea_out, double *r2_out);

/**
 * Advanced isoconversional method of Vyazovkin.
 *
 * Minimizes the function:
 *   Phi(Ea) = Sum_i Sum_{j!=i} J[Ea, T_i(t_alpha)] / J[Ea, T_j(t_alpha)]
 *
 * where J is the temperature integral. The Ea that minimizes
 * Phi is the isoconversional activation energy.
 *
 * This method eliminates the Doyle approximation error in
 * OFW and is recommended by the ICTAC Kinetics Committee (2011)
 * as the most accurate isoconversional method.
 *
 * @param beta Heating rates [K/s]
 * @param T_alpha Temperatures at conversion alpha
 * @param n_rates Number of heating rates
 * @param Ea_out Output: activation energy [J/mol]
 * @return 0 on success, -1 if convergence fails
 */
int vyazovkin_method(const double *beta, const double *T_alpha,
                      size_t n_rates, double *Ea_out);

#endif /* ARRHENIUS_FIT_H */
