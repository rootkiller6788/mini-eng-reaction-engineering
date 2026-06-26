/**
 * @file rtd.c
 * @brief Implementation of Residence Time Distribution (RTD) theory
 *
 * Knowledge coverage:
 *   L1 — E(t), F(t) for ideal CSTR, PFR, laminar flow
 *   L2 — Moments: mean, variance, skewness; moment about origin
 *   L5 — Tanks-in-series, axial dispersion models; model fitting
 *   L6 — Dead volume, bypass fraction, recirculation diagnostics
 *   L6 — Segregated flow conversion, maximum mixedness conversion
 *
 * Reference: Levenspiel (1999) Ch. 11-13, Danckwerts (1953)
 */

#include "rtd.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ==========================================================================
 * L1: Ideal RTD functions
 * ========================================================================== */

double rtd_cstr_e(double t, double tau)
{
    /* E(t) = (1/tau) * exp(-t/tau) */
    if (tau <= 0.0) return 0.0;
    if (t < 0.0) return 0.0;
    return (1.0 / tau) * exp(-t / tau);
}

double rtd_cstr_F(double t, double tau)
{
    /* F(t) = 1 - exp(-t/tau) */
    if (tau <= 0.0) return 0.0;
    if (t < 0.0) return 0.0;
    return 1.0 - exp(-t / tau);
}

double rtd_pfr_e(double t, double tau, double sigma_approx)
{
    /* E(t) ≈ (1/(σ*sqrt(2π))) * exp(-(t-τ)²/(2σ²))
     * Gaussian approximation to Dirac delta for numerical work.
     * As sigma_approx → 0, approaches delta function. */
    if (sigma_approx <= 0.0) sigma_approx = tau * 0.001;
    double diff = t - tau;
    double coeff = 1.0 / (sigma_approx * sqrt(2.0 * M_PI));
    return coeff * exp(-0.5 * diff * diff / (sigma_approx * sigma_approx));
}

double rtd_laminar_flow_e(double t, double tau)
{
    /* E(t) = 0               for t < tau/2
     *        tau²/(2*t³)     for t ≥ tau/2
     *
     * Derivation: parabolic velocity profile v(r) = 2*u_avg*(1-r²/R²)
     * leads to this RTD with long tail (minimum t = tau/2 for centerline). */
    if (tau <= 0.0 || t <= 0.0) return 0.0;
    if (t < tau / 2.0) return 0.0;
    return (tau * tau) / (2.0 * t * t * t);
}

double rtd_laminar_flow_F(double t, double tau)
{
    /* F(t) = 0                   for t < tau/2
     *        = 1 - tau²/(4*t²)   for t ≥ tau/2 */
    if (tau <= 0.0 || t <= 0.0) return 0.0;
    if (t < tau / 2.0) return 0.0;
    return 1.0 - (tau * tau) / (4.0 * t * t);
}

/* ==========================================================================
 * L2: RTD moments and statistics
 * ========================================================================== */

double rtd_compute_mean(const double *time, const double *e_val, int n)
{
    /* t_m = ∫_0^∞ t * E(t) dt
     * Trapezoidal integration of t * E(t) */
    if (!time || !e_val || n < 2) return 0.0;

    double sum = 0.0;
    for (int i = 1; i < n; i++) {
        double dt = time[i] - time[i-1];
        double f_prev = time[i-1] * e_val[i-1];
        double f_curr = time[i] * e_val[i];
        sum += 0.5 * (f_prev + f_curr) * dt;
    }
    return sum;
}

double rtd_compute_variance(const double *time, const double *e_val,
                             int n, double mean)
{
    /* σ² = ∫ (t - t_m)² E(t) dt
     * Trapezoidal integration. */
    if (!time || !e_val || n < 2) return 0.0;

    double sum = 0.0;
    for (int i = 1; i < n; i++) {
        double dt = time[i] - time[i-1];
        double diff_prev = time[i-1] - mean;
        double diff_curr = time[i] - mean;
        double f_prev = diff_prev * diff_prev * e_val[i-1];
        double f_curr = diff_curr * diff_curr * e_val[i];
        sum += 0.5 * (f_prev + f_curr) * dt;
    }
    return sum;
}

double rtd_compute_skewness(const double *time, const double *e_val,
                             int n, double mean, double variance)
{
    /* γ₁ = (1/σ³) * ∫ (t - t_m)³ E(t) dt */
    if (!time || !e_val || n < 2 || variance <= 0.0) return 0.0;

    double sigma = sqrt(variance);
    double sum = 0.0;
    for (int i = 1; i < n; i++) {
        double dt = time[i] - time[i-1];
        double diff_prev = time[i-1] - mean;
        double diff_curr = time[i] - mean;
        double f_prev = diff_prev * diff_prev * diff_prev * e_val[i-1];
        double f_curr = diff_curr * diff_curr * diff_curr * e_val[i];
        sum += 0.5 * (f_prev + f_curr) * dt;
    }
    return sum / (sigma * sigma * sigma);
}

double rtd_moment_about_origin(const double *time, const double *e_val,
                                int n_points, int order)
{
    /* μ_n = ∫ t^n * E(t) dt */
    if (!time || !e_val || n_points < 2 || order < 0) return 0.0;
    if (order == 0) {
        /* Normalization: ∫ E(t) dt = 1 */
        double sum = 0.0;
        for (int i = 1; i < n_points; i++) {
            double dt = time[i] - time[i-1];
            sum += 0.5 * (e_val[i-1] + e_val[i]) * dt;
        }
        return sum;
    }

    double sum = 0.0;
    for (int i = 1; i < n_points; i++) {
        double dt = time[i] - time[i-1];
        double f_prev = pow(time[i-1], (double)order) * e_val[i-1];
        double f_curr = pow(time[i], (double)order) * e_val[i];
        sum += 0.5 * (f_prev + f_curr) * dt;
    }
    return sum;
}

/* ==========================================================================
 * L5: RTD model generation and fitting
 * ========================================================================== */

void rtd_generate_cstr_curve(double tau, double t_max, int n_points,
                              double *time, double *e_val)
{
    if (!time || !e_val || n_points < 2) return;
    double dt = t_max / (double)(n_points - 1);
    for (int i = 0; i < n_points; i++) {
        time[i] = i * dt;
        e_val[i] = rtd_cstr_e(time[i], tau);
    }
}

double rtd_tanks_in_series_e(double t, double tau, int N)
{
    /* E(t) = t^{N-1} / ((N-1)! * (τ_N)^N) * exp(-N*t/τ)
     * where τ_N = τ / N is the mean residence time per tank.
     *
     * For numerical stability, use log-gamma or compute iteratively.
     */
    if (tau <= 0.0 || N < 1 || t < 0.0) return 0.0;

    double tau_N = tau / (double)N;
    double t_over_tauN = t / tau_N;

    /* E(t) = (1/tau_N) * t_over_tauN^{N-1} / (N-1)! * exp(-t_over_tauN) */
    /* Compute (N-1)! */
    double factorial = 1.0;
    for (int i = 2; i <= N - 1; i++) {
        factorial *= (double)i;
    }
    if (N == 1) factorial = 1.0;

    double numerator = pow(t_over_tauN, (double)(N - 1));
    double denominator = factorial * tau_N;
    double exp_term = exp(-t_over_tauN);

    return (numerator / denominator) * exp_term;
}

void rtd_generate_tanks_series_curve(double tau, int N, double t_max,
                                      int n_points, double *time, double *e_val)
{
    if (!time || !e_val || n_points < 2 || N < 1) return;
    double dt = t_max / (double)(n_points - 1);
    for (int i = 0; i < n_points; i++) {
        time[i] = i * dt;
        e_val[i] = rtd_tanks_in_series_e(time[i], tau, N);
    }
}

double rtd_dispersion_model_e(double t, double tau, double Pe)
{
    /* Axial dispersion model (open-open boundary conditions):
     * E(θ) = (1/(2*sqrt(π*θ/Pe))) * exp[-(1-θ)²*Pe/(4*θ)]
     * where θ = t/τ
     *
     * For Pe → ∞: approaches PFR (Dirac delta at θ=1)
     * For Pe → 0: approaches CSTR (E(θ) = exp(-θ))
     */
    if (tau <= 0.0 || t <= 0.0) return 0.0;

    double theta = t / tau;
    if (theta <= 0.0) return 0.0;

    if (Pe > 1000.0) {
        /* Near-PFR regime: use Gaussian approximation */
        double sigma_theta = sqrt(2.0 / Pe);
        double coeff = 1.0 / (sigma_theta * sqrt(2.0 * M_PI));
        double diff = theta - 1.0;
        return coeff * exp(-0.5 * diff * diff / (sigma_theta * sigma_theta)) / tau;
    }

    double sqrt_term = sqrt(M_PI * theta / Pe);
    double coeff = 1.0 / (2.0 * sqrt_term);
    double exp_term = exp(-(1.0 - theta) * (1.0 - theta) * Pe / (4.0 * theta));

    return coeff * exp_term / tau;
}

double rtd_fit_tanks_N(double mean, double variance)
{
    /* N = t_m² / σ²
     * N=1 → CSTR, N→∞ → PFR */
    if (variance <= 0.0 || mean <= 0.0) return INFINITY;
    return (mean * mean) / variance;
}

double rtd_fit_peclet(double variance, double tau)
{
    /* Closed-closed vessel: σ_θ² = 2/Pe - 2/Pe²*(1-exp(-Pe))
     * For Pe > 10: σ_θ² ≈ 2/Pe → Pe ≈ 2/σ_θ²
     * For small Pe, use open-open: σ_θ² = 2/Pe + 8/Pe² */
    if (tau <= 0.0) return 0.0;
    double sigma_theta_sq = variance / (tau * tau);

    if (sigma_theta_sq <= 0.0) return INFINITY;

    /* Initial estimate */
    double Pe = 2.0 / sigma_theta_sq;

    /* Newton refinement for closed-closed formula if needed */
    if (Pe < 10.0 && Pe > 0.1) {
        for (int iter = 0; iter < 20; iter++) {
            double exp_Pe = exp(-Pe);
            double f = 2.0/Pe - (2.0/(Pe*Pe)) * (1.0 - exp_Pe) - sigma_theta_sq;
            double fp = -2.0/(Pe*Pe) + (4.0/(Pe*Pe*Pe))*(1.0 - exp_Pe)
                        - (2.0/(Pe*Pe))*exp_Pe;
            if (fabs(fp) < 1e-15) break;
            double Pe_new = Pe - f / fp;
            if (Pe_new <= 0.0) { Pe = 1.0; break; }
            if (fabs(Pe_new - Pe) < 1e-6) { Pe = Pe_new; break; }
            Pe = Pe_new;
        }
    }

    return Pe;
}

/* ==========================================================================
 * L6: RTD diagnostics for engineering problems
 * ========================================================================== */

double rtd_dead_volume_fraction(double mean_residence_time, double nominal_tau)
{
    /* f_dead = 1 - t_m / τ */
    if (nominal_tau <= 0.0) return 0.0;
    double frac = 1.0 - mean_residence_time / nominal_tau;
    if (frac < 0.0) frac = 0.0; /* t_m > τ can happen with measurement error */
    return frac;
}

double rtd_bypass_fraction(const double *time, const double *e_val, int n,
                            double t_threshold)
{
    /* Estimate bypass fraction: integral of E(t) from 0 to t_threshold.
     * A sharp peak at early times indicates bypassing. */
    if (!time || !e_val || n < 2) return 0.0;

    double sum = 0.0;
    for (int i = 1; i < n; i++) {
        if (time[i-1] >= t_threshold) break;
        double t1 = time[i-1];
        double t2 = time[i];
        if (t2 > t_threshold) t2 = t_threshold;
        double dt = t2 - t1;
        if (dt <= 0.0) continue;
        /* Linear interpolation of E(t) at truncated interval */
        double e1 = e_val[i-1];
        double e2 = e_val[i];
        sum += 0.5 * (e1 + e2) * dt;
    }
    return (sum < 0.0) ? 0.0 : (sum > 1.0) ? 1.0 : sum;
}

double rtd_recirculation_index(const double *time, const double *e_val, int n)
{
    /* Detects secondary peaks (recirculation) by checking for
     * local maxima after the main peak. Returns a positive value
     * proportional to the strength of recirculation signal.
     *
     * Algorithm: find main peak, then count significant local maxima
     * after t > 2*t_peak weighted by peak height.
     */
    if (!time || !e_val || n < 5) return 0.0;

    /* Find main peak */
    int peak_idx = 0;
    double peak_val = e_val[0];
    for (int i = 1; i < n; i++) {
        if (e_val[i] > peak_val) {
            peak_val = e_val[i];
            peak_idx = i;
        }
    }

    /* Look for secondary peaks after 2*t_peak */
    double t_peak = time[peak_idx];
    double score = 0.0;
    int secondary_peaks = 0;

    for (int i = peak_idx + 3; i < n - 1; i++) {
        if (time[i] > 2.0 * t_peak) {
            /* Check local maximum */
            if (e_val[i] > e_val[i-1] && e_val[i] > e_val[i+1]) {
                /* Significant if > 5% of main peak */
                if (e_val[i] > 0.05 * peak_val) {
                    score += e_val[i] / peak_val;
                    secondary_peaks++;
                }
                i += 2; /* Skip ahead to avoid double-counting */
            }
        }
    }

    /* Return the recirculation index */
    return score;
}

double rtd_conversion_segregated_first_order(double k, const double *time,
                                              const double *e_val, int n)
{
    /* Complete segregation model for first-order reaction:
     * X_bar = ∫_0^∞ (1 - exp(-k*t)) * E(t) dt
     *
     * Each fluid element behaves as a batch reactor.
     */
    if (!time || !e_val || n < 2 || k <= 0.0) return 0.0;

    double sum = 0.0;
    for (int i = 1; i < n; i++) {
        double dt = time[i] - time[i-1];
        double X_prev = 1.0 - exp(-k * time[i-1]);
        double X_curr = 1.0 - exp(-k * time[i]);
        double f_prev = X_prev * e_val[i-1];
        double f_curr = X_curr * e_val[i];
        sum += 0.5 * (f_prev + f_curr) * dt;
    }
    return (sum < 0.0) ? 0.0 : (sum > 1.0) ? 1.0 : sum;
}

double rtd_conversion_max_mixed_first_order(double k, double tau, double N_tanks)
{
    /* Maximum mixedness model bounds:
     * For tanks-in-series with N tanks:
     * X_mm = 1 - 1/(1 + k*τ/N)^N
     *
     * N=1 (CSTR): X = kτ/(1+kτ)
     * N→∞ (PFR): X = 1 - exp(-kτ)
     */
    if (tau <= 0.0 || k <= 0.0) return 0.0;
    if (N_tanks < 1.0) N_tanks = 1.0;

    double Da_per_tank = k * tau / N_tanks;
    return 1.0 - 1.0 / pow(1.0 + Da_per_tank, N_tanks);
}
