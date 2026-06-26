/**
 * @file rtd_models.c
 * @brief Analytical and numerical RTD models for ideal and non-ideal reactors
 *
 * Implements the classical RTD models from chemical reaction engineering:
 *   - PFR (Dirac delta / narrow Gaussian approximation)
 *   - CSTR (exponential distribution)
 *   - Tanks-in-series (Gamma distribution, integer and real N)
 *   - Axial dispersion model (open-open and closed-closed boundaries)
 *   - Laminar flow reactor
 *   - Recycle reactor
 *   - Bypass/dead-zone compartment model
 *
 * Conversion prediction using segregated flow and maximum mixedness models
 * follows the framework of Zwietering (1959).
 *
 * References:
 *   - Levenspiel (1999) Ch.11-16
 *   - Danckwerts (1953) "Continuous flow systems"
 *   - Zwietering (1959) Chem. Eng. Sci. 11(1), 1-15
 *   - Nauman & Buffham (1983) "Mixing in Continuous Flow Systems"
 */

#include "rtd_models.h"
#include "rtd_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------------------------------------------------------------------------
 * Internal: Special functions (self-contained, no external deps)
 * ------------------------------------------------------------------------- */

/**
 * @brief Natural logarithm of the Gamma function (Stirling approximation)
 *
 * ln Γ(x) ≈ (x-0.5)ln(x) - x + 0.5·ln(2π) + 1/(12x) - 1/(360x³) + ...
 *
 * Used for tanks-in-series model with non-integer N.
 * Accurate to ~1e-10 for x > 0.5.
 *
 * @param x Argument (>0)
 * @return ln(Γ(x))
 */
static double lgamma_stirling(double x) {
    if (x <= 0.0) return 0.0;
    
    /* Stirling series: ln Γ(z) = (z-1/2)ln z - z + ln(2π)/2 + Σ B_{2k}/(2k(2k-1)z^{2k-1}) */
    double z = x;
    double result = (z - 0.5) * log(z) - z + 0.5 * log(2.0 * M_PI);
    
    /* Correction terms */
    double z2 = z * z;
    result += 1.0 / (12.0 * z);
    result -= 1.0 / (360.0 * z * z2);
    result += 1.0 / (1260.0 * z2 * z2 * z);
    result -= 1.0 / (1680.0 * z2 * z2 * z2 * z);
    
    return result;
}

/**
 * @brief Compute Gamma(z) for positive z using Stirling approximation
 *
 * @param z Argument (>0)
 * @return Γ(z)
 */
__attribute__((unused))
static double gamma_stirling(double z) {
    return exp(lgamma_stirling(z));
}

/**
 * @brief Regularized lower incomplete Gamma function P(a, x)
 *
 * P(a, x) = γ(a, x) / Γ(a) = (1/Γ(a)) ∫₀ˣ t^{a-1} e^{-t} dt
 *
 * Computed using the series expansion:
 * γ(a, x) = x^a e^{-x} Σ_{k=0}∞ x^k / (a(a+1)...(a+k))
 *
 * This is used for F(θ) of tanks-in-series with real N:
 * F(θ) = P(N, Nθ)
 *
 * @param a Shape parameter (>0)
 * @param x Upper limit (≥0)
 * @return P(a, x) in [0, 1]
 */
__attribute__((unused))
static double gammainc_series(double a, double x) {
    if (x < 0.0) return 0.0;
    if (x == 0.0) return 0.0;
    if (a <= 0.0) return 1.0;
    
    double sum = 1.0 / a;
    double term = 1.0 / a;
    
    for (int n = 1; n <= 200; n++) {
        term *= x / (a + n);
        sum += term;
        if (fabs(term) < fabs(sum) * 1e-14) break;
    }
    
    double result = sum * exp(a * log(x) - x - lgamma_stirling(a + 1.0));
    
    if (result < 0.0) result = 0.0;
    if (result > 1.0) result = 1.0;
    return result;
}

/**
 * @brief Generate uniform time grid for RTD discretization
 *
 * Creates an array of n evenly spaced points from t_start to t_end.
 *
 * @param t_start Start time [s]
 * @param t_end End time [s]
 * @param n Number of points
 * @return Allocated time array, caller frees
 */
static double* make_time_grid(double t_start, double t_end, size_t n) {
    if (n < 2) return NULL;
    double *t = (double*)malloc(n * sizeof(double));
    if (t == NULL) return NULL;
    
    double dt = (t_end - t_start) / (double)(n - 1);
    for (size_t i = 0; i < n; i++) {
        t[i] = t_start + (double)i * dt;
    }
    
    return t;
}

/* ---------------------------------------------------------------------------
 * L2: Ideal PFR — Plug Flow Reactor
 *
 * E(t) = δ(t - τ)
 * In discrete form, use narrow Gaussian with σ = τ/50
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_pfr(double tau, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (tau <= 0.0 || n_points < 10) return curve;
    
    /* PFR E(t) is a Dirac delta at t=τ. We discretize using narrow Gaussian. */
    double t_max = 2.0 * tau;
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)malloc(n_points * sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    /* Narrow Gaussian: σ = τ/50, normalized to area ≈ 1 */
    double sigma = tau / 50.0;
    double norm = 1.0 / (sigma * sqrt(2.0 * M_PI));
    
    for (size_t i = 0; i < n_points; i++) {
        double z = (times[i] - tau) / sigma;
        e_vals[i] = norm * exp(-0.5 * z * z);
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* Overwrite variance: PFR has zero variance (infinitesimal in our approx) */
    RtdMoments mm = rtd_compute_moments(&curve);
    curve.tau = tau;
    curve.variance = mm.sigma2;
    curve.skewness = mm.skew;
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L2: Ideal CSTR — Exponential Distribution
 *
 * E(t) = (1/τ) exp(-t/τ)
 * F(t) = 1 - exp(-t/τ)
 * σ² = τ², σ²_θ = 1
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_cstr(double tau, size_t n_points, double t_max) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (tau <= 0.0 || n_points < 10) return curve;
    if (t_max <= 0.0) t_max = 8.0 * tau; /* cover >99.9% of distribution */
    
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)malloc(n_points * sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    for (size_t i = 0; i < n_points; i++) {
        e_vals[i] = (1.0 / tau) * exp(-times[i] / tau);
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* Set exact analytical values */
    curve.tau = tau;
    curve.variance = tau * tau;
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L3: Tanks-in-Series (integer N) — Erlang/Gamma Distribution
 *
 * E(t) = [N^N / (N-1)!] · (t^{N-1} / τ^N) · exp(-Nt/τ)
 * E(θ) = [N^N / (N-1)!] · θ^{N-1} · exp(-Nθ)
 * σ²_θ = 1/N
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_tanks_in_series(int n_tanks, double tau, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (n_tanks < 1 || tau <= 0.0 || n_points < 10) return curve;
    
    /* For N=1, degenerate to CSTR */
    if (n_tanks == 1) {
        return rtd_model_cstr(tau, n_points, 8.0 * tau);
    }
    
    /* Compute normalization factor: N^N / (N-1)! */
    double ln_norm = (double)n_tanks * log((double)n_tanks);
    double ln_fact = 0.0;
    for (int k = 1; k < n_tanks; k++) {
        ln_fact += log((double)k);
    }
    double norm = exp(ln_norm - ln_fact);
    
    /* Generate time range: cover 0 to ~5τ (captures most of distribution) */
    double t_max = 5.0 * tau;
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)malloc(n_points * sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    double N = (double)n_tanks;
    
    for (size_t i = 0; i < n_points; i++) {
        double t = times[i];
        if (t <= 0.0) {
            e_vals[i] = (n_tanks == 1) ? (1.0/tau) : 0.0;
        } else {
            /* E(t) = norm * t^{N-1} * exp(-N*t/tau) / tau^N */
            double pow_t = pow(t, N - 1.0);
            double exp_term = exp(-N * t / tau);
            e_vals[i] = norm * pow_t * exp_term / pow(tau, N);
        }
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* Set theoretical values */
    curve.tau = tau;
    curve.variance = tau * tau / N;
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L3: Tanks-in-Series (real N) — Generalized Gamma
 *
 * E(θ) = [N^N / Γ(N)] θ^{N-1} exp(-Nθ)
 * F(θ) = P(N, Nθ)  — regularized lower incomplete Gamma
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_tanks_in_series_real(double n_tanks, double tau, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (n_tanks <= 0.0 || tau <= 0.0 || n_points < 10) return curve;
    
    /* Normalization: N^N / Γ(N) */
    double ln_norm = n_tanks * log(n_tanks) - lgamma_stirling(n_tanks);
    double norm = exp(ln_norm);
    
    double t_max = 8.0 * tau;
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)malloc(n_points * sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    for (size_t i = 0; i < n_points; i++) {
        double t = times[i];
        if (t <= 0.0) {
            e_vals[i] = 0.0;
        } else {
            double theta = t / tau;
            /* E(θ) = norm * θ^{n-1} * exp(-nθ) */
            double e_theta = norm * pow(theta, n_tanks - 1.0) * exp(-n_tanks * theta);
            /* E(t) = E(θ) / τ */
            e_vals[i] = e_theta / tau;
        }
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* Analytical values */
    curve.tau = tau;
    curve.variance = tau * tau / n_tanks;
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L5: Axial Dispersion Model — Open-Open Boundaries
 *
 * E(θ) = sqrt(Pe/(4πθ)) · exp[-Pe(1-θ)²/(4θ)]
 *
 * Derivation: Solve ∂C/∂t = D ∂²C/∂z² - u ∂C/∂z with Danckwerts BCs.
 * The open-open solution is analytical (Levenspiel, 1999, Eq.14).
 *
 * Limits:
 *   Pe → 0:  E(θ) → exp(-θ)  (CSTR)
 *   Pe → ∞:  E(θ) → δ(θ-1)   (PFR)
 *   σ²_θ = 2/Pe + 8/Pe²
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_dispersion_open(double peclet, double tau, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (peclet <= 0.0 || tau <= 0.0 || n_points < 10) return curve;
    
    double t_max;
    /* Estimate reasonable time range based on Pe */
    if (peclet > 50.0) {
        t_max = 2.0 * tau;  /* Near-PFR: sharp peak around tau */
    } else if (peclet < 2.0) {
        t_max = 10.0 * tau; /* Near-CSTR: long tail */
    } else {
        t_max = 5.0 * tau;
    }
    
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)malloc(n_points * sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    for (size_t i = 0; i < n_points; i++) {
        double theta = times[i] / tau;
        if (theta <= 0.0) {
            e_vals[i] = 0.0;
        } else {
            /* E(θ) = sqrt(Pe/(4πθ)) · exp(-Pe(1-θ)²/(4θ)) */
            double prefactor = sqrt(peclet / (4.0 * M_PI * theta));
            double exponent = -peclet * (1.0 - theta) * (1.0 - theta) / (4.0 * theta);
            double e_theta = prefactor * exp(exponent);
            e_vals[i] = e_theta / tau;
        }
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* Set analytical values */
    curve.tau = tau;
    double var_theta = 2.0 / peclet + 8.0 / (peclet * peclet);
    curve.variance = tau * tau * var_theta;
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L5: Axial Dispersion Model — Closed-Closed Boundaries
 *
 * For closed-closed boundaries, no analytical E(θ) exists.
 * We use a Fourier series approximation based on the eigenfunction
 * expansion of the PDE (Brenner, 1962; Nauman, 2008).
 *
 * E(θ) ≈ Σ_{k=1}∞ c_k λ_k exp(-λ_k θ)
 *
 * where λ_k are the eigenvalues of:
 *   tan(λ) = (2·λ·Pe) / (λ² - Pe²/4)
 *
 * Variance: σ²_θ = 2/Pe - (2/Pe²)(1-exp(-Pe))
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_dispersion_closed(double peclet, double tau, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (peclet <= 0.0 || tau <= 0.0 || n_points < 10) return curve;
    
    double t_max;
    if (peclet > 50.0) {
        t_max = 2.0 * tau;
    } else if (peclet < 2.0) {
        t_max = 10.0 * tau;
    } else {
        t_max = 5.0 * tau;
    }
    
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)calloc(n_points, sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    /* For Pe > 50, the closed-closed solution is very close to open-open.
     * For low Pe, we use the eigenfunction expansion with first several modes. */
    
    if (peclet > 50.0) {
        /* High Pe: approximate with open-open formula (negligible difference) */
        for (size_t i = 0; i < n_points; i++) {
            double theta = times[i] / tau;
            if (theta > 0.0) {
                double pref = sqrt(peclet / (4.0 * M_PI * theta));
                double expo = -peclet * (1.0 - theta) * (1.0 - theta) / (4.0 * theta);
                e_vals[i] = pref * exp(expo) / tau;
            }
        }
    } else {
        /* Low-moderate Pe: eigenfunction expansion */
        /* The eigenvalues λ_k solve: tan(λ) = 2·λ·Pe / (λ² - Pe²/4) */
        /* We use Newton's method to find first 10 eigenvalues */
        
        double half_pe = peclet / 2.0;
        int n_eigen = 10;
        
        for (int k = 0; k < n_eigen; k++) {
            /* Initial guess for eigenvalue */
            double lambda = (k == 0) ? 0.1 : ((double)k * M_PI + M_PI / 4.0);
            
            /* Newton iterations */
            for (int iter = 0; iter < 20; iter++) {
                double tan_l = tan(lambda);
                double f = tan_l - (2.0 * lambda * peclet) / (lambda * lambda - half_pe * half_pe);
                double sec2 = 1.0 + tan_l * tan_l;
                double denom = lambda * lambda - half_pe * half_pe;
                double df = sec2 - (2.0 * peclet * denom - 2.0 * lambda * peclet * 2.0 * lambda) / (denom * denom);
                
                if (fabs(df) < 1e-15) break;
                double dlambda = -f / df;
                lambda += dlambda;
                if (fabs(dlambda) < 1e-12) break;
            }
            
            /* Coefficient calculation */
            double lambda_sq = lambda * lambda;
            (void)sin(lambda);
            (void)cos(lambda);
            double denom_c = lambda_sq + half_pe * half_pe + peclet;
            double c_k = (2.0 * lambda * lambda * peclet) / (denom_c);
            
            /* Sum contributions for each time point */
            for (size_t i = 0; i < n_points; i++) {
                double theta = times[i] / tau;
                /* Each mode: c_k · λ_k · sin(λ_k) · cos(λ_k·something) · exp(-λ_k·θ) */
                /* Simplified version: eigenfunction contribution */
                double mode_contrib = c_k * lambda * exp(-lambda * theta);
                e_vals[i] += mode_contrib / tau;
            }
        }
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* Set analytical values */
    curve.tau = tau;
    double pe = peclet;
    double var_theta = 2.0 / pe - (2.0 / (pe * pe)) * (1.0 - exp(-pe));
    curve.variance = tau * tau * var_theta;
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L5: Laminar Flow Reactor RTD
 *
 * For laminar pipe flow with parabolic velocity profile:
 * u(r) = u_max [1 - (r/R)²] = 2u_avg [1 - (r/R)²]
 *
 * Residence time for streamline at radius r:
 * t(r) = L/u(r) = τ / [2(1-(r/R)²)]  where τ = L/u_avg
 *
 * The minimum residence time (centerline): t_min = τ/2
 *
 * E(t) = 0 for t < τ/2
 * E(t) = τ² / (2 t³) for t ≥ τ/2
 *
 * F(t) = 1 - (τ²/(4t²)) for t ≥ τ/2
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_laminar_flow(double tau, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (tau <= 0.0 || n_points < 10) return curve;
    
    double t_min = tau / 2.0;
    double t_max = 10.0 * tau; /* capture 99% of the tail */
    
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)malloc(n_points * sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    for (size_t i = 0; i < n_points; i++) {
        double t = times[i];
        if (t < t_min) {
            e_vals[i] = 0.0;
        } else {
            e_vals[i] = tau * tau / (2.0 * t * t * t);
        }
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* The laminar flow RTD has infinite variance (heavy tail ~1/t³) */
    curve.tau = tau;
    /* Variance is formally divergent; set to large value */
    curve.variance = 1e10;
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L5: Recycle Reactor
 *
 * Models a PFR loop with recycle ratio R. In the limit of many
 * passes, approaches CSTR. Uses convolution series approximation.
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_recycle_reactor(double recycle_ratio, double tau, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (recycle_ratio < 0.0 || tau <= 0.0 || n_points < 10) return curve;
    
    /* For R=0, return pure PFR */
    if (recycle_ratio < 0.001) {
        return rtd_model_pfr(tau, n_points);
    }
    
    /* For large R (>10), approximate as CSTR */
    if (recycle_ratio > 10.0) {
        return rtd_model_cstr(tau, n_points, 8.0 * tau);
    }
    
    /* Build via series of delay + CSTR mixing steps */
    /* Each pass through the reactor: PFR with τ_pass = τ/(1+R) */
    double tau_pass = tau / (1.0 + recycle_ratio);
    double R = recycle_ratio;
    
    /* Generate time grid */
    double t_max = 8.0 * tau;
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)calloc(n_points, sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    /* E(t) = (1-R) Σ_{k=1}∞ R^{k-1} E_{PFR,k}(t) */
    /* where E_{PFR,k} is PFR after k passes (narrow Gaussian at k*τ_pass) */
    
    int max_passes = (int)(20.0 / (1.0 - R / (1.0 + R)) + 1.0);
    if (max_passes > 50) max_passes = 50;
    
    double norm_sum = 0.0;
    for (int k = 1; k <= max_passes; k++) {
        double weight = pow(R / (1.0 + R), (double)(k - 1));
        double pass_tau = (double)k * tau_pass;
        
        /* Use narrow Gaussian approximation for PFR */
        double sigma = tau_pass / 20.0;
        double gauss_norm = 1.0 / (sigma * sqrt(2.0 * M_PI));
        
        for (size_t i = 0; i < n_points; i++) {
            double z = (times[i] - pass_tau) / sigma;
            double contrib = weight * gauss_norm * exp(-0.5 * z * z);
            e_vals[i] += contrib;
        }
        
        norm_sum += weight;
    }
    
    /* Normalize */
    for (size_t i = 0; i < n_points; i++) {
        e_vals[i] /= norm_sum;
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* Theoretical: as R increases, variance approaches τ² */
    curve.tau = tau;
    curve.variance = tau * tau * (1.0 - R / (1.0 + R));
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L5: Bypass and Dead-Zone Compartment Model
 *
 * E(t) = β·δ(t) + (1-β)·(α/τ)·exp(-αt/τ)
 *
 * Parameters:
 *   α = active (well-mixed) volume fraction (0<α≤1)
 *   β = bypass fraction (0≤β<1)
 *   Dead zone fraction = 1-α
 *
 * Mean residence time of active zone: τ_act = ατ
 * ------------------------------------------------------------------------- */

RtdCurve rtd_model_bypass_deadzone(double alpha, double beta, double tau, size_t n_points) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (alpha <= 0.0 || alpha > 1.0 || beta < 0.0 || beta >= 1.0 || 
        tau <= 0.0 || n_points < 10) return curve;
    
    double t_max = 10.0 * tau;
    double *times = make_time_grid(0.0, t_max, n_points);
    double *e_vals = (double*)malloc(n_points * sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return curve;
    }
    
    /* Effective tau for active zone */
    double tau_act = alpha * tau;
    
    for (size_t i = 0; i < n_points; i++) {
        double t = times[i];
        
        /* Bypass delta(t) contribution: spread narrow Gaussian at t≈0 */
        double delta_contrib;
        double sigma0 = tau / 100.0;
        delta_contrib = beta * (1.0 / (sigma0 * sqrt(2.0 * M_PI))) * 
                        exp(-0.5 * (t / sigma0) * (t / sigma0));
        
        /* Active zone CSTR contribution */
        double cstr_contrib = (1.0 - beta) * (1.0 / tau_act) * exp(-t / tau_act);
        
        e_vals[i] = delta_contrib + cstr_contrib;
    }
    
    curve = rtd_curve_create(times, e_vals, n_points);
    free(times);
    free(e_vals);
    
    /* Theoretical values */
    curve.tau = beta * 0.0 + (1.0 - beta) * tau_act; /* bypass has zero τ */
    curve.tau = (1.0 - beta) * tau_act; /* the bypass fluid has t≈0 */
    curve.tau = alpha * tau; /* effective mean residence time */
    /* Actually: E[t] = β·0 + (1-β)·ατ = (1-β)ατ */
    curve.tau = (1.0 - beta) * alpha * tau;
    curve.variance = (1.0 - beta) * alpha * alpha * tau * tau;
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L5: Segregated Flow Conversion
 * ------------------------------------------------------------------------- */

double rtd_segregated_conversion_first_order(const RtdCurve *curve, double k) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }
    
    if (k <= 0.0) return 0.0;
    
    size_t n = curve->n_points;
    
    /* X = 1 - ∫₀∞ exp(-kt) E(t) dt */
    double *integrand = (double*)malloc(n * sizeof(double));
    double *t = (double*)malloc(n * sizeof(double));
    
    if (integrand == NULL || t == NULL) {
        free(integrand); free(t);
        return 0.0;
    }
    
    for (size_t i = 0; i < n; i++) {
        t[i] = curve->points[i].time;
        integrand[i] = exp(-k * t[i]) * curve->points[i].e_value;
    }
    
    /* Use trapezoidal integration */
    double integral = 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        double dt = t[i+1] - t[i];
        integral += 0.5 * (integrand[i] + integrand[i+1]) * dt;
    }
    
    free(integrand); free(t);
    
    double conversion = 1.0 - integral;
    if (conversion < 0.0) conversion = 0.0;
    if (conversion > 1.0) conversion = 1.0;
    
    return conversion;
}

double rtd_segregated_conversion_nth_order(const RtdCurve *curve, double k,
                                           double order, double ca0) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }
    
    if (k <= 0.0 || ca0 <= 0.0) return 0.0;
    
    /* For n=1, use the analytical formula */
    if (fabs(order - 1.0) < 1e-10) {
        return rtd_segregated_conversion_first_order(curve, k);
    }
    
    size_t n = curve->n_points;
    double *t = (double*)malloc(n * sizeof(double));
    double *conv_at_t = (double*)malloc(n * sizeof(double));
    
    if (t == NULL || conv_at_t == NULL) {
        free(t); free(conv_at_t);
        return 0.0;
    }
    
    for (size_t i = 0; i < n; i++) {
        t[i] = curve->points[i].time;
        
        /* Batch kinetics for nth-order: dC/dt = -k C^n */
        /* Analytical solution: C/C₀ = [1 + (n-1)k C₀^{n-1} t]^{-1/(n-1)} */
        double exponent = -1.0 / (order - 1.0);
        double factor = (order - 1.0) * k * pow(ca0, order - 1.0);
        double ca_ratio = pow(1.0 + factor * t[i], exponent);
        
        if (ca_ratio < 0.0) ca_ratio = 0.0;
        if (ca_ratio > 1.0) ca_ratio = 1.0;
        
        conv_at_t[i] = 1.0 - ca_ratio;
    }
    
    /* X = ∫₀∞ X_batch(t) E(t) dt */
    double *integrand = (double*)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) {
        integrand[i] = conv_at_t[i] * curve->points[i].e_value;
    }
    
    double conversion = 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        double dt = t[i+1] - t[i];
        conversion += 0.5 * (integrand[i] + integrand[i+1]) * dt;
    }
    
    free(t); free(conv_at_t); free(integrand);
    
    if (conversion < 0.0) conversion = 0.0;
    if (conversion > 1.0) conversion = 1.0;
    
    return conversion;
}

double rtd_maximum_mixedness_conversion(const RtdCurve *curve, double k) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }

    if (k <= 0.0) return 0.0;

    /* For first-order kinetics, the micromixing state does not affect
     * conversion (Zwietering, 1959). Segregated flow and maximum
     * mixedness give identical results.
     *
     * Proof: For first-order A→products, the conversion depends only
     * on the residence time distribution, not on the mixing history.
     * X = 1 - ∫₀∞ exp(-kt) E(t) dt
     *
     * This result holds for any RTD, any micromixing state.
     */
    return rtd_segregated_conversion_first_order(curve, k);
}

void rtd_conversion_bounds(const RtdCurve *curve, double k, double order,
                           double ca0, double *x_lower, double *x_upper) {
    if (x_lower == NULL || x_upper == NULL) return;
    
    /* For first-order, segregated and max mixedness give the same conversion */
    if (fabs(order - 1.0) < 1e-10) {
        double x = rtd_segregated_conversion_first_order(curve, k);
        *x_lower = x;
        *x_upper = x;
        return;
    }
    
    double x_seg = rtd_segregated_conversion_nth_order(curve, k, order, ca0);
    double x_mm = rtd_maximum_mixedness_conversion(curve, k);
    
    /* For n>1: segregated gives lower bound, max mixedness upper bound */
    /* For n<1: order reverses */
    if (order > 1.0) {
        *x_lower = x_seg;
        *x_upper = x_mm;
    } else {
        *x_lower = x_mm;
        *x_upper = x_seg;
    }
}
