/**
 * @file rtd_core.c
 * @brief Core RTD implementation — data structures, normalization, moments,
 *        internal age distribution, intensity function
 *
 * Residence Time Distribution (RTD) theory was formalized by P.V. Danckwerts
 * in his seminal 1953 paper "Continuous flow systems: Distribution of
 * residence times" (Chemical Engineering Science, 2(1), 1-13).
 *
 * The RTD, denoted E(t), is defined such that E(t)dt is the fraction of
 * fluid elements exiting the reactor with residence time in [t, t+dt).
 *
 * Key constraints:
 *   E(t) ≥ 0 for all t ≥ 0
 *   ∫₀∞ E(t) dt = 1 (normalization)
 *   F(t) = ∫₀ᵗ E(t') dt' (cumulative)
 *   τ = ∫₀∞ t E(t) dt (mean residence time)
 *   σ² = ∫₀∞ (t-τ)² E(t) dt (variance)
 *
 * Relation to reactor theory (Levenspiel, 1999):
 *   - Ideal PFR: E(t) = δ(t-τ)
 *   - Ideal CSTR: E(t) = (1/τ)exp(-t/τ)
 *   - Real reactors: measured via tracer experiments
 */

#include "rtd_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ---------------------------------------------------------------------------
 * Internal helpers
 * ------------------------------------------------------------------------- */

/**
 * @brief Trapezoidal integration: ∫_{x[0]}^{x[n-1]} y(x) dx
 *
 * Uses the composite trapezoidal rule:
 * ∫ y dx ≈ Σ_{i=0}^{n-2} (y[i]+y[i+1]) * (x[i+1]-x[i]) / 2
 *
 * @param x Independent variable array (must be monotonically increasing)
 * @param y Integrand array
 * @param n Number of points (≥2)
 * @return Integral value
 *
 * Numerical error: O(h²) for smooth functions where h = max Δx
 */
static double trapz(const double *x, const double *y, size_t n) {
    if (n < 2) return 0.0;
    double integral = 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        double dx = x[i+1] - x[i];
        integral += 0.5 * (y[i] + y[i+1]) * dx;
    }
    return integral;
}

/**
 * @brief Cumulative trapezoidal integration
 *
 * Computes the running integral from x[0] to each x[i]:
 * cum[i] = ∫_{x[0]}^{x[i]} y(x') dx'
 *
 * @param x Input x array
 * @param y Input y array  
 * @param cum Output cumulative array (pre-allocated, length n)
 * @param n Number of points
 */
static void cumtrapz(const double *x, const double *y, double *cum, size_t n) {
    cum[0] = 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        double dx = x[i+1] - x[i];
        cum[i+1] = cum[i] + 0.5 * (y[i] + y[i+1]) * dx;
    }
}

/**
 * @brief Linear interpolation at point x0 from tabulated data
 *
 * Finds the interval [x[i], x[i+1]] containing x0 and linearly
 * interpolates y0. Extrapolates to boundary values if x0 is
 * outside the range.
 *
 * @param x Tabulated x values (monotonically increasing)
 * @param y Tabulated y values
 * @param n Number of points
 * @param x0 Evaluation point
 * @return Interpolated y0
 *
 * Complexity: O(n) linear scan (acceptable for moderate n)
 */
static double linear_interp(const double *x, const double *y, size_t n, double x0) {
    if (n == 0) return 0.0;
    if (n == 1) return y[0];
    if (x0 <= x[0]) return y[0];
    if (x0 >= x[n-1]) return y[n-1];

    for (size_t i = 0; i < n - 1; i++) {
        if (x0 >= x[i] && x0 <= x[i+1]) {
            double t = (x0 - x[i]) / (x[i+1] - x[i]);
            return y[i] + t * (y[i+1] - y[i]);
        }
    }
    return y[0];
}

/* Used within this TU for interpolation-based evaluation */

/**
 * @brief Find index where x[idx] >= target (binary search)
 *
 * O(log n) lookup in sorted array for interpolation.
 *
 * @param x Sorted array
 * @param n Array size
 * @param target Search value
 * @return Index i such that x[i] >= target, or n-1
 */
__attribute__((unused))
static size_t binary_search_ge(const double *x, size_t n, double target) {
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (x[mid] < target) lo = mid + 1;
        else hi = mid;
    }
    if (lo >= n) lo = n - 1;
    return lo;
}

/* ---------------------------------------------------------------------------
 * L1-L2: RTD Curve Construction and Management
 * ------------------------------------------------------------------------- */

RtdCurve rtd_curve_create(const double *times, const double *e_values, size_t n) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (n == 0 || times == NULL || e_values == NULL) {
        return curve;
    }
    
    /* Allocate and copy data points */
    curve.n_points = n;
    curve.points = (RtdPoint*)calloc(n, sizeof(RtdPoint));
    if (curve.points == NULL) return curve;
    
    for (size_t i = 0; i < n; i++) {
        curve.points[i].time = times[i];
        curve.points[i].e_value = e_values[i];
        curve.points[i].concentration = 0.0;
        curve.points[i].f_value = 0.0;
    }
    
    /* Compute cumulative F(t) */
    rtd_compute_f_cumulative(&curve);
    
    /* Normalize if not already */
    double norm_factor = rtd_normalize(&curve);
    if (norm_factor > 0.0) {
        /* Recompute F(t) after normalization */
        rtd_compute_f_cumulative(&curve);
    }
    
    /* Compute mean residence time (first moment) */
    curve.tau = rtd_mean_residence_time(times, e_values, n);
    
    /* Compute variance */
    curve.variance = rtd_variance(&curve);
    
    /* Compute space time (same as tau for constant density) */
    curve.space_time = curve.tau;
    
    /* Compute total mass from concentration integral */
    curve.total_mass = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (curve.points[i].concentration > 0.0) {
            curve.total_mass += curve.points[i].concentration;
        }
    }
    
    /* Compute skewness */
    if (curve.variance > 0.0) {
        RtdMoments moments = rtd_compute_moments(&curve);
        curve.skewness = moments.skew;
    }
    
    /* Mark as normalized */
    curve.is_normalized = 1;
    
    return curve;
}

void rtd_curve_free(RtdCurve *curve) {
    if (curve == NULL) return;
    if (curve->points != NULL) {
        free(curve->points);
        curve->points = NULL;
    }
    curve->n_points = 0;
}

double rtd_normalize(RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }
    
    /* Compute total area under E(t) */
    double *times = (double*)malloc(curve->n_points * sizeof(double));
    double *evals = (double*)malloc(curve->n_points * sizeof(double));
    if (times == NULL || evals == NULL) {
        free(times);
        free(evals);
        return 0.0;
    }
    
    for (size_t i = 0; i < curve->n_points; i++) {
        times[i] = curve->points[i].time;
        evals[i] = curve->points[i].e_value;
    }
    
    double area = trapz(times, evals, curve->n_points);
    free(times);
    free(evals);
    
    if (area <= 0.0 || !isfinite(area)) {
        return 0.0;
    }
    
    /* Scale all E(t) values to normalize */
    for (size_t i = 0; i < curve->n_points; i++) {
        curve->points[i].e_value /= area;
    }
    
    curve->is_normalized = 1;
    return area;
}

void rtd_compute_f_cumulative(RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return;
    }
    
    double *times = (double*)malloc(curve->n_points * sizeof(double));
    double *evals = (double*)malloc(curve->n_points * sizeof(double));
    double *cum = (double*)malloc(curve->n_points * sizeof(double));
    
    if (times == NULL || evals == NULL || cum == NULL) {
        free(times); free(evals); free(cum);
        return;
    }
    
    for (size_t i = 0; i < curve->n_points; i++) {
        times[i] = curve->points[i].time;
        evals[i] = curve->points[i].e_value;
    }
    
    /* Compute cumulative integral F(t) */
    cumtrapz(times, evals, cum, curve->n_points);
    
    for (size_t i = 0; i < curve->n_points; i++) {
        curve->points[i].f_value = cum[i];
    }
    
    free(times); free(evals); free(cum);
}

/* ---------------------------------------------------------------------------
 * L1-L2: Dimensionless RTD Transformation
 * ------------------------------------------------------------------------- */

RtdDimensionless rtd_to_dimensionless(const RtdCurve *curve) {
    RtdDimensionless rd;
    memset(&rd, 0, sizeof(RtdDimensionless));
    
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return rd;
    }
    
    double tau = curve->tau;
    if (tau <= 0.0) {
        tau = 0.0;
        /* Try to compute tau from the curve data */
        for (size_t i = 0; i < curve->n_points; i++) {
            tau += curve->points[i].time * curve->points[i].e_value;
        }
        if (tau <= 0.0) {
            return rd;
        }
    }
    
    rd.n_points = curve->n_points;
    rd.theta = (double*)malloc(rd.n_points * sizeof(double));
    rd.e_theta = (double*)malloc(rd.n_points * sizeof(double));
    rd.f_theta = (double*)malloc(rd.n_points * sizeof(double));
    
    if (rd.theta == NULL || rd.e_theta == NULL || rd.f_theta == NULL) {
        free(rd.theta); free(rd.e_theta); free(rd.f_theta);
        memset(&rd, 0, sizeof(RtdDimensionless));
        return rd;
    }
    
    for (size_t i = 0; i < curve->n_points; i++) {
        rd.theta[i] = curve->points[i].time / tau;
        rd.e_theta[i] = tau * curve->points[i].e_value;
        rd.f_theta[i] = curve->points[i].f_value;
    }
    
    /* Dimensionless variance: σ²_θ = σ²/τ² */
    if (curve->variance > 0.0) {
        rd.variance_theta = curve->variance / (tau * tau);
    }
    
    return rd;
}

void rtd_dimensionless_free(RtdDimensionless *rd) {
    if (rd == NULL) return;
    free(rd->theta);
    free(rd->e_theta);
    free(rd->f_theta);
    memset(rd, 0, sizeof(RtdDimensionless));
}

/* ---------------------------------------------------------------------------
 * L3: Statistical Moments
 * ------------------------------------------------------------------------- */

RtdMoments rtd_compute_moments(const RtdCurve *curve) {
    RtdMoments moments;
    memset(&moments, 0, sizeof(RtdMoments));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return moments;
    }
    
    size_t n = curve->n_points;
    
    /* Extract time and E(t) arrays */
    double *t = (double*)malloc(n * sizeof(double));
    double *e = (double*)malloc(n * sizeof(double));
    double *integrand = (double*)malloc(n * sizeof(double));
    
    if (t == NULL || e == NULL || integrand == NULL) {
        free(t); free(e); free(integrand);
        return moments;
    }
    
    for (size_t i = 0; i < n; i++) {
        t[i] = curve->points[i].time;
        e[i] = curve->points[i].e_value;
    }
    
    /* μ₀ = ∫ E(t) dt (should be 1.0 for normalized) */
    moments.mu0 = trapz(t, e, n);
    
    /* μ₁ = ∫ t·E(t) dt (mean residence time) */
    for (size_t i = 0; i < n; i++) integrand[i] = t[i] * e[i];
    moments.mu1 = trapz(t, integrand, n);
    double tau = moments.mu1;
    
    /* μ₂ = ∫ t²·E(t) dt */
    for (size_t i = 0; i < n; i++) integrand[i] = t[i] * t[i] * e[i];
    moments.mu2 = trapz(t, integrand, n);
    
    /* μ₃ = ∫ t³·E(t) dt */
    for (size_t i = 0; i < n; i++) integrand[i] = t[i] * t[i] * t[i] * e[i];
    moments.mu3 = trapz(t, integrand, n);
    
    /* μ₄ = ∫ t⁴·E(t) dt */
    for (size_t i = 0; i < n; i++) integrand[i] = t[i] * t[i] * t[i] * t[i] * e[i];
    moments.mu4 = trapz(t, integrand, n);
    
    /* Centered variance: σ² = μ₂ - μ₁² = ∫ (t-τ)² E(t) dt */
    moments.sigma2 = moments.mu2 - tau * tau;
    
    /* Normalize sigma2 if negative (numerical noise) */
    if (moments.sigma2 < 0.0 && moments.sigma2 > -1e-12) {
        moments.sigma2 = 0.0;
    }
    
    /* Skewness: γ₁ = (μ₃ - 3μ₁σ² - μ₁³) / σ³ */
    if (moments.sigma2 > 0.0) {
        double sigma = sqrt(moments.sigma2);
        double numerator = moments.mu3 - 3.0 * tau * moments.sigma2 - tau * tau * tau;
        moments.skew = numerator / (sigma * sigma * sigma);
        
        /* Excess kurtosis: γ₂ = (μ₄ - 4μ₁μ₃ + 6μ₁²μ₂ - 3μ₁⁴) / σ⁴ - 3 */
        double kurt_num = moments.mu4 - 4.0 * tau * moments.mu3
                        + 6.0 * tau * tau * moments.mu2
                        - 3.0 * tau * tau * tau * tau;
        moments.kurtosis = kurt_num / (moments.sigma2 * moments.sigma2) - 3.0;
    }
    
    free(t); free(e); free(integrand);
    return moments;
}

double rtd_mean_residence_time(const double *times, const double *e_values, size_t n) {
    if (n < 2 || times == NULL || e_values == NULL) return 0.0;
    
    double *integrand = (double*)malloc(n * sizeof(double));
    if (integrand == NULL) return 0.0;
    
    /* Numerator: ∫ t·E(t) dt */
    for (size_t i = 0; i < n; i++) {
        integrand[i] = times[i] * e_values[i];
    }
    double numerator = trapz(times, integrand, n);
    
    /* Denominator: ∫ E(t) dt */
    double denominator = trapz(times, e_values, n);
    
    free(integrand);
    
    if (denominator <= 0.0) return 0.0;
    return numerator / denominator;
}

double rtd_variance(const RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }
    
    double tau = curve->tau;
    if (tau <= 0.0) {
        tau = rtd_mean_residence_time(
            (const double*)&curve->points[0].time,
            (const double*)&curve->points[0].e_value,
            curve->n_points);
        
        /* Need to handle the non-contiguous arrays properly */
        double *times = (double*)malloc(curve->n_points * sizeof(double));
        double *evals = (double*)malloc(curve->n_points * sizeof(double));
        for (size_t i = 0; i < curve->n_points; i++) {
            times[i] = curve->points[i].time;
            evals[i] = curve->points[i].e_value;
        }
        tau = rtd_mean_residence_time(times, evals, curve->n_points);
        free(times); free(evals);
    }
    
    size_t n = curve->n_points;
    double *t = (double*)malloc(n * sizeof(double));
    double *integrand = (double*)malloc(n * sizeof(double));
    
    if (t == NULL || integrand == NULL) {
        free(t); free(integrand);
        return 0.0;
    }
    
    for (size_t i = 0; i < n; i++) {
        t[i] = curve->points[i].time;
        double diff = t[i] - tau;
        integrand[i] = diff * diff * curve->points[i].e_value;
    }
    
    double variance = trapz(t, integrand, n);
    free(t); free(integrand);
    
    /* Variance must be non-negative; clamp numerical noise */
    if (variance < 0.0 && variance > -1e-12) variance = 0.0;
    return variance;
}

/* ---------------------------------------------------------------------------
 * L2: Internal Age Distribution I(t) and Intensity Function λ(t)
 * ------------------------------------------------------------------------- */

RtdInternalAge rtd_internal_age_distribution(const RtdCurve *curve) {
    RtdInternalAge ia;
    memset(&ia, 0, sizeof(RtdInternalAge));
    
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return ia;
    }
    
    double tau = curve->tau;
    if (tau <= 0.0) return ia;
    
    ia.n_points = curve->n_points;
    ia.age = (double*)malloc(ia.n_points * sizeof(double));
    ia.i_value = (double*)malloc(ia.n_points * sizeof(double));
    ia.lambda_value = (double*)malloc(ia.n_points * sizeof(double));
    ia.cumulative_i = (double*)malloc(ia.n_points * sizeof(double));
    
    if (ia.age == NULL || ia.i_value == NULL || 
        ia.lambda_value == NULL || ia.cumulative_i == NULL) {
        free(ia.age); free(ia.i_value); free(ia.lambda_value); free(ia.cumulative_i);
        memset(&ia, 0, sizeof(RtdInternalAge));
        return ia;
    }
    
    /* I(t) = [1 - F(t)] / τ  (Danckwerts, 1953) */
    for (size_t i = 0; i < ia.n_points; i++) {
        ia.age[i] = curve->points[i].time;
        double f_val = curve->points[i].f_value;
        ia.i_value[i] = (1.0 - f_val) / tau;
        
        /* λ(t) = E(t) / [1 - F(t)]  (escape probability per unit time) */
        double survival = 1.0 - f_val;
        if (survival > 1e-10) {
            ia.lambda_value[i] = curve->points[i].e_value / survival;
        } else {
            ia.lambda_value[i] = curve->points[i].e_value / 1e-10;
            /* At large t, λ→1/τ for CSTR, ∞ for PFR */
        }
    }
    
    /* Cumulative I(t) = ∫₀ᵗ I(t') dt' */
    double running = 0.0;
    ia.cumulative_i[0] = 0.0;
    for (size_t i = 1; i < ia.n_points; i++) {
        double dt = ia.age[i] - ia.age[i-1];
        running += 0.5 * (ia.i_value[i-1] + ia.i_value[i]) * dt;
        ia.cumulative_i[i] = running;
    }
    
    return ia;
}

void rtd_internal_age_free(RtdInternalAge *ia) {
    if (ia == NULL) return;
    free(ia->age);
    free(ia->i_value);
    free(ia->lambda_value);
    free(ia->cumulative_i);
    memset(ia, 0, sizeof(RtdInternalAge));
}

double* rtd_intensity_function(const RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return NULL;
    }
    
    size_t n = curve->n_points;
    double *lambda = (double*)malloc(n * sizeof(double));
    if (lambda == NULL) return NULL;
    
    for (size_t i = 0; i < n; i++) {
        double f_val = curve->points[i].f_value;
        double survival = 1.0 - f_val;
        if (survival > 1e-12) {
            lambda[i] = curve->points[i].e_value / survival;
        } else {
            /* Survival near zero: λ approaches the limit */
            if (f_val >= 1.0) {
                lambda[i] = 1.0 / curve->tau; /* asymptotic */
            } else {
                lambda[i] = curve->points[i].e_value / 1e-12;
            }
        }
    }
    
    return lambda;
}

/* ---------------------------------------------------------------------------
 * L2: RTD Evaluation and Query Functions
 * ------------------------------------------------------------------------- */

double rtd_evaluate_E(const RtdCurve *curve, double t) {
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return 0.0;
    }

    if (t < curve->points[0].time) return 0.0;
    if (t >= curve->points[curve->n_points - 1].time) return 0.0;

    /* Extract arrays for interpolation */
    size_t n = curve->n_points;
    double *times = (double*)malloc(n * sizeof(double));
    double *evals = (double*)malloc(n * sizeof(double));
    if (times == NULL || evals == NULL) {
        free(times); free(evals);
        return 0.0;
    }
    for (size_t i = 0; i < n; i++) {
        times[i] = curve->points[i].time;
        evals[i] = curve->points[i].e_value;
    }
    double result = linear_interp(times, evals, n, t);
    free(times); free(evals);
    return result;
}

double rtd_evaluate_F(const RtdCurve *curve, double t) {
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return 0.0;
    }

    if (t <= curve->points[0].time) return 0.0;
    if (t >= curve->points[curve->n_points - 1].time) return 1.0;

    size_t n = curve->n_points;
    double *times = (double*)malloc(n * sizeof(double));
    double *fvals = (double*)malloc(n * sizeof(double));
    if (times == NULL || fvals == NULL) {
        free(times); free(fvals);
        return 0.0;
    }
    for (size_t i = 0; i < n; i++) {
        times[i] = curve->points[i].time;
        fvals[i] = curve->points[i].f_value;
    }
    double result = linear_interp(times, fvals, n, t);
    free(times); free(fvals);
    return result;
}

double rtd_fraction_in_interval(const RtdCurve *curve, double t1, double t2) {
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return 0.0;
    }
    
    double f1 = rtd_evaluate_F(curve, t1);
    double f2 = rtd_evaluate_F(curve, t2);
    
    double fraction = f2 - f1;
    if (fraction < 0.0) fraction = 0.0;
    if (fraction > 1.0) fraction = 1.0;
    return fraction;
}

double rtd_modal_time(const RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return 0.0;
    }
    
    double max_e = curve->points[0].e_value;
    double modal_t = curve->points[0].time;
    
    for (size_t i = 1; i < curve->n_points; i++) {
        if (curve->points[i].e_value > max_e) {
            max_e = curve->points[i].e_value;
            modal_t = curve->points[i].time;
        }
    }
    
    return modal_t;
}

double rtd_median_time(const RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return 0.0;
    }
    
    /* Find t where F(t) = 0.5 by linear interpolation */
    size_t n = curve->n_points;
    for (size_t i = 0; i < n - 1; i++) {
        double f_i = curve->points[i].f_value;
        double f_ip1 = curve->points[i+1].f_value;
        
        if (f_i <= 0.5 && f_ip1 >= 0.5) {
            double t_i = curve->points[i].time;
            double t_ip1 = curve->points[i+1].time;
            double alpha = (0.5 - f_i) / (f_ip1 - f_i);
            return t_i + alpha * (t_ip1 - t_i);
        }
    }
    
    /* Fallback: weighted average */
    return curve->tau;
}

double* rtd_washout_function(const RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points == 0) {
        return NULL;
    }
    
    size_t n = curve->n_points;
    double *washout = (double*)malloc(n * sizeof(double));
    if (washout == NULL) return NULL;
    
    for (size_t i = 0; i < n; i++) {
        washout[i] = 1.0 - curve->points[i].f_value;
        if (washout[i] < 0.0) washout[i] = 0.0;
    }
    
    return washout;
}

/* ---------------------------------------------------------------------------
 * Validation
 * ------------------------------------------------------------------------- */

int rtd_validate(const RtdCurve *curve) {
    if (curve == NULL) return 1;
    if (curve->points == NULL) return 1;
    if (curve->n_points < 2) return 5;
    
    /* Check non-negative times */
    if (curve->points[0].time < 0.0) return 2;
    
    /* Check non-negative E(t) values */
    for (size_t i = 0; i < curve->n_points; i++) {
        if (curve->points[i].e_value < -1e-15) return 3;
    }
    
    /* Check monotonically increasing times */
    for (size_t i = 1; i < curve->n_points; i++) {
        if (curve->points[i].time <= curve->points[i-1].time) return 4;
    }
    
    return 0;
}
