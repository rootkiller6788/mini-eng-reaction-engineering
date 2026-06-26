/**
 * @file rtd_analysis.c
 * @brief RTD moment analysis, deconvolution, model fitting, and comparison metrics
 *
 * Advanced RTD analysis methods:
 *   - Method of moments for parameter estimation
 *   - Least-squares model fitting (Golden-section optimization)
 *   - Fourier deconvolution with Wiener regularization
 *   - RTD comparison (KL divergence, JS distance, overlap)
 *   - Reactor network convolution and combination
 *
 * References:
 *   - Levenspiel (1999) Ch.13-14
 *   - Anderssen & White (1971) "Parameter estimation by method of moments"
 *   - Press et al. (2007) "Numerical Recipes", Ch.12 (FFT)
 *   - Kullback & Leibler (1951) "On information and sufficiency"
 */

#include "rtd_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------------------------------------------------------------------------
 * Internal helpers
 * ------------------------------------------------------------------------- */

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
 * @brief Golden ratio constant for optimization
 */
#define GOLDEN_RATIO 0.6180339887498949
#define GOLDEN_COMPL 0.3819660112501051

/**
 * @brief Linear interpolation at point x0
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

/**
 * @brief Compute squared error between exp RTD and tanks-in-series model
 */
static double tanks_sq_error(double n_tanks, const RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 1e100;
    }
    
    RtdCurve model = rtd_model_tanks_in_series_real(n_tanks, curve->tau, curve->n_points);
    if (model.points == NULL) return 1e100;
    
    double sse = 0.0;
    for (size_t i = 0; i < curve->n_points; i++) {
        double diff = curve->points[i].e_value - 
                      linear_interp(
                          (const double*)&model.points[0].time,
                          (const double*)&model.points[0].e_value,
                          model.n_points, curve->points[i].time);
        sse += diff * diff;
    }
    
    rtd_curve_free(&model);
    return sse;
}

/**
 * @brief Compute squared error between exp RTD and dispersion model
 */
static double dispersion_sq_error(double pe, const RtdCurve *curve, int boundary_type) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 1e100;
    }
    
    RtdCurve model;
    if (boundary_type == 0) {
        model = rtd_model_dispersion_open(pe, curve->tau, curve->n_points);
    } else {
        model = rtd_model_dispersion_closed(pe, curve->tau, curve->n_points);
    }
    
    if (model.points == NULL) return 1e100;
    
    double sse = 0.0;
    for (size_t i = 0; i < curve->n_points; i++) {
        double diff = curve->points[i].e_value - 
                      linear_interp(
                          (const double*)&model.points[0].time,
                          (const double*)&model.points[0].e_value,
                          model.n_points, curve->points[i].time);
        sse += diff * diff;
    }
    
    rtd_curve_free(&model);
    return sse;
}

/* ---------------------------------------------------------------------------
 * L5: Parameter Estimation — Method of Moments
 * ------------------------------------------------------------------------- */

double rtd_estimate_n_tanks_from_variance(const RtdCurve *curve) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 1.0;
    }
    
    double tau = curve->tau;
    double sigma2 = curve->variance;
    
    /* σ²_θ = σ²/τ² = 1/N */
    if (tau <= 0.0) return 1.0;
    double var_theta = sigma2 / (tau * tau);
    
    if (var_theta <= 0.0) return 100.0; /* near-PFR */
    double n_tanks = 1.0 / var_theta;
    
    if (n_tanks < 1.0) n_tanks = 1.0;
    
    return n_tanks;
}

double rtd_estimate_peclet_from_variance(const RtdCurve *curve, int boundary_type) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 100.0;
    }
    
    double tau = curve->tau;
    double sigma2 = curve->variance;
    if (tau <= 0.0) return 100.0;
    
    double var_theta = sigma2 / (tau * tau);
    if (var_theta <= 0.0) return 200.0; /* near-PFR limit */
    if (var_theta >= 0.99) return 0.1;  /* near-CSTR limit */
    
    double pe;
    
    if (boundary_type == 0) {
        /* Open-open: σ²_θ = 2/Pe + 8/Pe² */
        /* Solve: 8/Pe² + 2/Pe - σ²_θ = 0 */
        /* Let x = 1/Pe: 8x² + 2x - σ²_θ = 0 */
        /* x = [-2 ± sqrt(4 + 32σ²_θ)] / (16) */
        /* Take positive root */
        double disc = 4.0 + 32.0 * var_theta;
        double x = (-2.0 + sqrt(disc)) / 16.0;
        if (x <= 0.0) x = 1e-6;
        pe = 1.0 / x;
    } else {
        /* Closed-closed: σ²_θ = 2/Pe - (2/Pe²)(1-exp(-Pe)) */
        /* Solve iteratively using Newton-Raphson */
        /* f(Pe) = 2/Pe - (2/Pe²)(1-exp(-Pe)) - σ²_θ = 0 */
        
        /* Initial guess from open-open formula */
        double disc = 4.0 + 32.0 * var_theta;
        double x0 = (-2.0 + sqrt(disc)) / 16.0;
        pe = (x0 > 0.0) ? (1.0 / x0) : 10.0;
        
        for (int iter = 0; iter < 50; iter++) {
            double e_pe = exp(-pe);
            double pe2 = pe * pe;
            double pe3 = pe2 * pe;
            
            /* f(Pe) */
            double f = 2.0/pe - (2.0/pe2) * (1.0 - e_pe) - var_theta;
            
            /* f'(Pe) */
            double df = -2.0/pe2 + (4.0/pe3) * (1.0 - e_pe) - (2.0/pe2) * e_pe;
            
            if (fabs(df) < 1e-15) break;
            double delta = -f / df;
            pe += delta;
            if (pe < 0.01) { pe = 0.01; break; }
            if (fabs(delta) < 1e-8) break;
        }
    }
    
    if (pe < 0.01) pe = 0.01;
    return pe;
}

/* ---------------------------------------------------------------------------
 * L5: Least-Squares Model Fitting
 * ------------------------------------------------------------------------- */

double rtd_fit_tanks_in_series(const RtdCurve *curve, double n_search_start) {
    (void)n_search_start; /* reserved for future use */
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 1.0;
    }
    
    /* Golden-section search over N ∈ [0.5, 50] */
    double a = 0.5;
    double b = 50.0;
    
    /* Initial bracket */
    double c = b - GOLDEN_RATIO * (b - a);
    double d = a + GOLDEN_RATIO * (b - a);
    
    double fc = tanks_sq_error(c, curve);
    double fd = tanks_sq_error(d, curve);
    
    for (int iter = 0; iter < 50; iter++) {
        if (fc < fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - GOLDEN_RATIO * (b - a);
            fc = tanks_sq_error(c, curve);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + GOLDEN_RATIO * (b - a);
            fd = tanks_sq_error(d, curve);
        }
        
        if ((b - a) < 0.01) break;
    }
    
    return 0.5 * (a + b);
}

double rtd_fit_dispersion(const RtdCurve *curve, int boundary_type, double pe_init) {
    (void)pe_init; /* reserved for future use */
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 100.0;
    }
    
    /* Golden-section search over Pe ∈ [0.1, 200] */
    double a = 0.1;
    double b = 200.0;
    
    double c = b - GOLDEN_RATIO * (b - a);
    double d = a + GOLDEN_RATIO * (b - a);
    
    double fc = dispersion_sq_error(c, curve, boundary_type);
    double fd = dispersion_sq_error(d, curve, boundary_type);
    
    for (int iter = 0; iter < 50; iter++) {
        if (fc < fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - GOLDEN_RATIO * (b - a);
            fc = dispersion_sq_error(c, curve, boundary_type);
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + GOLDEN_RATIO * (b - a);
            fd = dispersion_sq_error(d, curve, boundary_type);
        }
        
        if ((b - a) < 0.05) break;
    }
    
    return 0.5 * (a + b);
}

/* ---------------------------------------------------------------------------
 * L5: Goodness-of-Fit
 * ------------------------------------------------------------------------- */

void rtd_goodness_of_fit(const RtdCurve *curve_exp, const RtdCurve *curve_model,
                          double *r_squared, double *rmse) {
    if (r_squared == NULL && rmse == NULL) return;
    
    if (r_squared) *r_squared = 0.0;
    if (rmse) *rmse = 0.0;
    
    if (curve_exp == NULL || curve_model == NULL ||
        curve_exp->points == NULL || curve_model->points == NULL ||
        curve_exp->n_points < 2 || curve_model->n_points < 2) {
        return;
    }
    
    size_t n = curve_exp->n_points;
    
    /* Compute mean of experimental E(t) */
    double e_mean = 0.0;
    for (size_t i = 0; i < n; i++) {
        e_mean += curve_exp->points[i].e_value;
    }
    e_mean /= (double)n;
    
    double ss_res = 0.0;  /* Sum of squared residuals */
    double ss_tot = 0.0;  /* Total sum of squares */
    double sum_sq_err = 0.0;
    
    for (size_t i = 0; i < n; i++) {
        double e_exp = curve_exp->points[i].e_value;
        double e_mod = linear_interp(
            (const double*)&curve_model->points[0].time,
            (const double*)&curve_model->points[0].e_value,
            curve_model->n_points,
            curve_exp->points[i].time);
        
        double diff = e_exp - e_mod;
        ss_res += diff * diff;
        ss_tot += (e_exp - e_mean) * (e_exp - e_mean);
        sum_sq_err += diff * diff;
    }
    
    if (r_squared) {
        if (ss_tot > 0.0) {
            *r_squared = 1.0 - ss_res / ss_tot;
        } else {
            *r_squared = 1.0;
        }
    }
    
    if (rmse) {
        *rmse = sqrt(sum_sq_err / (double)n);
    }
}

/* ---------------------------------------------------------------------------
 * L5: Fourier Deconvolution
 * ------------------------------------------------------------------------- */

/**
 * @brief Discrete Fourier Transform (DFT) for real-valued data
 *
 * Simple DFT implementation for deconvolution. For production use,
 * FFT (O(N log N)) would be preferred, but DFT (O(N²)) is sufficient
 * for typical RTD data (N < 10000).
 *
 * X[k] = Σ_{n=0}^{N-1} x[n] · exp(-2πi·k·n/N)
 */
static void dft(const double *real_in, size_t n,
                double *real_out, double *imag_out) {
    for (size_t k = 0; k < n; k++) {
        real_out[k] = 0.0;
        imag_out[k] = 0.0;
        for (size_t j = 0; j < n; j++) {
            double angle = -2.0 * M_PI * (double)(k * j) / (double)n;
            real_out[k] += real_in[j] * cos(angle);
            imag_out[k] += real_in[j] * sin(angle);
        }
    }
}

/**
 * @brief Inverse DFT
 */
static void idft(const double *real_in, const double *imag_in, size_t n,
                 double *real_out) {
    for (size_t j = 0; j < n; j++) {
        real_out[j] = 0.0;
        for (size_t k = 0; k < n; k++) {
            double angle = 2.0 * M_PI * (double)(k * j) / (double)n;
            real_out[j] += real_in[k] * cos(angle) - imag_in[k] * sin(angle);
        }
        real_out[j] /= (double)n;
    }
}

RtdCurve rtd_deconvolve_fourier(const double *tin, const double *cin, size_t n_in,
                                 const double *tout, const double *cout, size_t n_out,
                                 double regularization) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (tin == NULL || cin == NULL || tout == NULL || cout == NULL ||
        n_in < 4 || n_out < 4) {
        return curve;
    }
    
    /* Use the larger of n_in and n_out as DFT size */
    size_t n_dft = (n_in > n_out) ? n_in : n_out;
    
    /* Resample both signals to uniform grid of size n_dft */
    double dt = tin[n_in-1] / (double)(n_dft - 1);
    double *cin_uniform = (double*)calloc(n_dft, sizeof(double));
    double *cout_uniform = (double*)calloc(n_dft, sizeof(double));
    
    if (cin_uniform == NULL || cout_uniform == NULL) {
        free(cin_uniform); free(cout_uniform);
        return curve;
    }
    
    for (size_t i = 0; i < n_dft; i++) {
        double t = (double)i * dt;
        cin_uniform[i] = linear_interp(tin, cin, n_in, t);
        cout_uniform[i] = linear_interp(tout, cout, n_out, t);
    }
    
    /* Compute DFT of both signals */
    double *cin_real = (double*)malloc(n_dft * sizeof(double));
    double *cin_imag = (double*)malloc(n_dft * sizeof(double));
    double *cout_real = (double*)malloc(n_dft * sizeof(double));
    double *cout_imag = (double*)malloc(n_dft * sizeof(double));
    
    if (cin_real == NULL || cin_imag == NULL || cout_real == NULL || cout_imag == NULL) {
        free(cin_uniform); free(cout_uniform);
        free(cin_real); free(cin_imag); free(cout_real); free(cout_imag);
        return curve;
    }
    
    dft(cin_uniform, n_dft, cin_real, cin_imag);
    dft(cout_uniform, n_dft, cout_real, cout_imag);
    
    /* Frequency-domain deconvolution with Wiener filter regularization:
     * Ê(ω) = [Ĉ_out(ω) · Ĉ_in*(ω)] / [|Ĉ_in(ω)|² + ε]
     * where ε is the regularization parameter */
    
    double *e_real = (double*)malloc(n_dft * sizeof(double));
    double *e_imag = (double*)malloc(n_dft * sizeof(double));
    
    if (e_real == NULL || e_imag == NULL) {
        free(cin_uniform); free(cout_uniform);
        free(cin_real); free(cin_imag); free(cout_real); free(cout_imag);
        free(e_real); free(e_imag);
        return curve;
    }
    
    for (size_t k = 0; k < n_dft; k++) {
        /* Denominator: |Cin|² + ε */
        double psd_cin = cin_real[k] * cin_real[k] + cin_imag[k] * cin_imag[k];
        double denom = psd_cin + regularization * regularization;
        
        if (denom > 1e-15) {
            /* Wiener deconvolution: E = Cout · Cin* / (|Cin|² + ε) */
            /* Cin* = Cin_real - i·Cin_imag */
            e_real[k] = (cout_real[k] * cin_real[k] + cout_imag[k] * cin_imag[k]) / denom;
            e_imag[k] = (cout_imag[k] * cin_real[k] - cout_real[k] * cin_imag[k]) / denom;
        } else {
            e_real[k] = 0.0;
            e_imag[k] = 0.0;
        }
    }
    
    /* Inverse DFT to get E(t) */
    double *e_vals = (double*)malloc(n_dft * sizeof(double));
    if (e_vals == NULL) {
        free(cin_uniform); free(cout_uniform);
        free(cin_real); free(cin_imag); free(cout_real); free(cout_imag);
        free(e_real); free(e_imag);
        return curve;
    }
    
    idft(e_real, e_imag, n_dft, e_vals);
    
    /* Ensure non-negative E(t) (physical constraint) */
    for (size_t i = 0; i < n_dft; i++) {
        if (e_vals[i] < 0.0) e_vals[i] = 0.0;
    }
    
    /* Build time grid */
    double *times = (double*)malloc(n_dft * sizeof(double));
    if (times != NULL) {
        for (size_t i = 0; i < n_dft; i++) {
            times[i] = (double)i * dt;
        }
        curve = rtd_curve_create(times, e_vals, n_dft);
        free(times);
    }
    
    free(cin_uniform); free(cout_uniform);
    free(cin_real); free(cin_imag); free(cout_real); free(cout_imag);
    free(e_real); free(e_imag); free(e_vals);
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L5: Parametric Deconvolution
 * ------------------------------------------------------------------------- */

RtdCurve rtd_deconvolve_parametric(const double *tin, const double *cin, size_t n_in,
                                    const double *tout, const double *cout, size_t n_out,
                                    int model_type) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (tin == NULL || cin == NULL || tout == NULL || cout == NULL ||
        n_in < 2 || n_out < 2) {
        return curve;
    }
    
    /* Step 1: Extract initial RTD estimate via direct deconvolution */
    RtdCurve init_rtd = rtd_deconvolve_fourier(tin, cin, n_in, tout, cout, n_out, 0.01);
    
    if (init_rtd.points == NULL) return curve;
    
    /* Step 2: Fit the specified model to the deconvolved RTD */
    if (model_type == 0) {
        double n_tanks = rtd_fit_tanks_in_series(&init_rtd, 3.0);
        curve = rtd_model_tanks_in_series_real(n_tanks, init_rtd.tau, n_out);
    } else if (model_type == 1) {
        double pe = rtd_fit_dispersion(&init_rtd, 0, 20.0);
        curve = rtd_model_dispersion_open(pe, init_rtd.tau, n_out);
    } else if (model_type == 2) {
        double pe = rtd_fit_dispersion(&init_rtd, 1, 20.0);
        curve = rtd_model_dispersion_closed(pe, init_rtd.tau, n_out);
    }
    
    rtd_curve_free(&init_rtd);
    return curve;
}

/* ---------------------------------------------------------------------------
 * L5: RTD Comparison Metrics
 * ------------------------------------------------------------------------- */

double rtd_kl_divergence(const RtdCurve *curve1, const RtdCurve *curve2) {
    if (curve1 == NULL || curve2 == NULL ||
        curve1->points == NULL || curve2->points == NULL ||
        curve1->n_points < 2 || curve2->n_points < 2) {
        return 0.0;
    }
    
    size_t n = curve1->n_points;
    double kl = 0.0;
    
    for (size_t i = 0; i < n; i++) {
        double e1 = curve1->points[i].e_value;
        double e2 = linear_interp(
            (const double*)&curve2->points[0].time,
            (const double*)&curve2->points[0].e_value,
            curve2->n_points,
            curve1->points[i].time);
        
        /* Ensure positivity to avoid log issues */
        if (e1 < 1e-15) e1 = 1e-15;
        if (e2 < 1e-15) e2 = 1e-15;
        
        kl += e1 * log(e1 / e2);
    }
    
    /* Normalize by the time step */
    double dt = (curve1->points[n-1].time - curve1->points[0].time) / (double)(n - 1);
    kl *= dt;
    
    if (kl < 0.0) kl = 0.0;
    return kl;
}

double rtd_js_distance(const RtdCurve *curve1, const RtdCurve *curve2) {
    if (curve1 == NULL || curve2 == NULL ||
        curve1->points == NULL || curve2->points == NULL ||
        curve1->n_points < 2 || curve2->n_points < 2) {
        return 0.0;
    }
    
    size_t n = curve1->n_points;
    
    /* Build midpoint distribution M = (E1 + E2)/2 */
    RtdCurve midpoint;
    memset(&midpoint, 0, sizeof(RtdCurve));
    midpoint.n_points = n;
    midpoint.points = (RtdPoint*)calloc(n, sizeof(RtdPoint));
    if (midpoint.points == NULL) return 0.0;
    
    for (size_t i = 0; i < n; i++) {
        midpoint.points[i].time = curve1->points[i].time;
        double e1 = curve1->points[i].e_value;
        double e2 = linear_interp(
            (const double*)&curve2->points[0].time,
            (const double*)&curve2->points[0].e_value,
            curve2->n_points,
            curve1->points[i].time);
        midpoint.points[i].e_value = 0.5 * (e1 + e2);
    }
    midpoint.tau = curve1->tau;
    
    /* JSD = 0.5 * D_KL(E1 || M) + 0.5 * D_KL(E2 || M) */
    double kl1 = rtd_kl_divergence(curve1, &midpoint);
    double kl2 = rtd_kl_divergence(curve2, &midpoint);
    
    rtd_curve_free(&midpoint);
    
    double jsd = 0.5 * kl1 + 0.5 * kl2;
    return sqrt(jsd); /* Jensen-Shannon distance = sqrt(JSD) for [0,1] scaling */
}

double rtd_overlap_index(const RtdCurve *curve1, const RtdCurve *curve2) {
    if (curve1 == NULL || curve2 == NULL ||
        curve1->points == NULL || curve2->points == NULL ||
        curve1->n_points < 2 || curve2->n_points < 2) {
        return 0.0;
    }
    
    size_t n = curve1->n_points;
    double *min_vals = (double*)malloc(n * sizeof(double));
    if (min_vals == NULL) return 0.0;
    
    for (size_t i = 0; i < n; i++) {
        double e1 = curve1->points[i].e_value;
        double e2 = linear_interp(
            (const double*)&curve2->points[0].time,
            (const double*)&curve2->points[0].e_value,
            curve2->n_points,
            curve1->points[i].time);
        min_vals[i] = (e1 < e2) ? e1 : e2;
    }
    
    double *t = (double*)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) t[i] = curve1->points[i].time;
    
    double overlap = trapz(t, min_vals, n);
    
    free(min_vals); free(t);
    
    if (overlap > 1.0) overlap = 1.0;
    if (overlap < 0.0) overlap = 0.0;
    
    return overlap;
}

/* ---------------------------------------------------------------------------
 * L6: Reactor Performance — Conversion, Yield, Design
 * ------------------------------------------------------------------------- */

double rtd_conversion_from_batch_data(const RtdCurve *curve,
                                       const double *batch_conversion, size_t n_points) {
    if (curve == NULL || curve->points == NULL || batch_conversion == NULL ||
        curve->n_points < 2 || n_points < 2) {
        return 0.0;
    }
    
    size_t n = (curve->n_points < n_points) ? curve->n_points : n_points;
    
    double *integrand = (double*)malloc(n * sizeof(double));
    if (integrand == NULL) return 0.0;
    
    for (size_t i = 0; i < n; i++) {
        integrand[i] = batch_conversion[i] * curve->points[i].e_value;
    }
    
    double *t = (double*)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) t[i] = curve->points[i].time;
    
    double conversion = trapz(t, integrand, n);
    
    free(integrand); free(t);
    
    if (conversion < 0.0) conversion = 0.0;
    if (conversion > 1.0) conversion = 1.0;
    return conversion;
}

double rtd_design_for_conversion(double target_conversion, double k,
                                  double n_tanks) {
    if (target_conversion <= 0.0 || target_conversion >= 1.0 || k <= 0.0) {
        return 0.0;
    }
    
    /* For tanks-in-series model with first-order kinetics:
     * X = 1 - 1/(1 + kτ/N)^N
     * Solve for τ: τ = (N/k) * [(1/(1-X))^(1/N) - 1]
     */
    
    if (n_tanks < 1.0) n_tanks = 1.0;
    
    double base = 1.0 / (1.0 - target_conversion);
    double tau = (n_tanks / k) * (pow(base, 1.0 / n_tanks) - 1.0);
    
    return tau;
}

double rtd_yield_series_reaction(const RtdCurve *curve, double k1, double k2) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }
    
    if (k1 <= 0.0 || k2 <= 0.0) return 0.0;
    if (fabs(k1 - k2) < 1e-10) {
        /* Degenerate case: k1 = k2, Y_B(t) = kt·exp(-kt) */
        k2 = k1 * 1.0001; /* slight perturbation to avoid division by zero */
    }
    
    size_t n = curve->n_points;
    double *integrand = (double*)malloc(n * sizeof(double));
    double *t = (double*)malloc(n * sizeof(double));
    
    if (integrand == NULL || t == NULL) {
        free(integrand); free(t);
        return 0.0;
    }
    
    for (size_t i = 0; i < n; i++) {
        t[i] = curve->points[i].time;
        /* Y_B(t) = [k1/(k2-k1)] [exp(-k1·t) - exp(-k2·t)] */
        double yb = (k1 / (k2 - k1)) * (exp(-k1 * t[i]) - exp(-k2 * t[i]));
        integrand[i] = yb * curve->points[i].e_value;
    }
    
    double yield = 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        double dt = t[i+1] - t[i];
        yield += 0.5 * (integrand[i] + integrand[i+1]) * dt;
    }
    
    free(integrand); free(t);
    
    if (yield < 0.0) yield = 0.0;
    if (yield > 1.0) yield = 1.0;
    return yield;
}

/* ---------------------------------------------------------------------------
 * L6: Reactor Network RTD — Convolution for Series, Combination for Parallel
 * ------------------------------------------------------------------------- */

RtdCurve rtd_series_convolution(const RtdCurve *curve1, const RtdCurve *curve2,
                                 size_t n_out) {
    RtdCurve result;
    memset(&result, 0, sizeof(RtdCurve));
    
    if (curve1 == NULL || curve2 == NULL ||
        curve1->points == NULL || curve2->points == NULL ||
        curve1->n_points < 2 || curve2->n_points < 2 || n_out < 2) {
        return result;
    }
    
    /* E_series = E1 * E2 (convolution) */
    /* Discretized: E[i] = Σⱼ E1[j] · E2[i-j] · Δt */
    
    double tau_total = curve1->tau + curve2->tau;
    double t_max = curve1->points[curve1->n_points-1].time + 
                   curve2->points[curve2->n_points-1].time;
    double dt = t_max / (double)(n_out - 1);
    
    double *times = (double*)malloc(n_out * sizeof(double));
    double *e_vals = (double*)calloc(n_out, sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return result;
    }
    
    for (size_t i = 0; i < n_out; i++) {
        times[i] = (double)i * dt;
    }
    
    /* Convolution sum */
    size_t n1 = curve1->n_points;
    size_t n2 = curve2->n_points;
    
    for (size_t i = 0; i < n_out; i++) {
        double t = times[i];
        double sum = 0.0;
        
        /* Integrate over τ ∈ [0, t] */
        for (size_t j = 0; j < n1 && curve1->points[j].time <= t; j++) {
            double tau = curve1->points[j].time;
            double e1 = curve1->points[j].e_value;
            
            /* E2 evaluated at (t - τ) */
            double e2 = 0.0;
            double t_shifted = t - tau;
            if (t_shifted >= 0.0) {
                e2 = linear_interp(
                    (const double*)&curve2->points[0].time,
                    (const double*)&curve2->points[0].e_value,
                    n2, t_shifted);
            }
            
            sum += e1 * e2;
        }
        
        /* Scale by integration step size */
        double tau_step = (n1 > 1) ? (curve1->points[n1-1].time - curve1->points[0].time) / (double)(n1-1) : dt;
        e_vals[i] = sum * tau_step;
    }
    
    result = rtd_curve_create(times, e_vals, n_out);
    free(times);
    free(e_vals);
    
    /* Theoretical: mean and variance add for independent series reactors */
    result.tau = tau_total;
    result.variance = curve1->variance + curve2->variance;
    
    return result;
}

RtdCurve rtd_parallel_combination(const RtdCurve *curve1, const RtdCurve *curve2,
                                   double fraction) {
    RtdCurve result;
    memset(&result, 0, sizeof(RtdCurve));
    
    if (curve1 == NULL || curve2 == NULL ||
        curve1->points == NULL || curve2->points == NULL ||
        curve1->n_points < 2 || curve2->n_points < 2) {
        return result;
    }
    
    if (fraction < 0.0) fraction = 0.0;
    if (fraction > 1.0) fraction = 1.0;
    
    /* E_parallel(t) = f·E1(t) + (1-f)·E2(t) */
    /* Use the finer grid */
    size_t n_out = (curve1->n_points > curve2->n_points) ? 
                    curve1->n_points : curve2->n_points;
    double t_max = (curve1->points[curve1->n_points-1].time > 
                    curve2->points[curve2->n_points-1].time) ?
                    curve1->points[curve1->n_points-1].time :
                    curve2->points[curve2->n_points-1].time;
    
    double *times = (double*)malloc(n_out * sizeof(double));
    double *e_vals = (double*)malloc(n_out * sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return result;
    }
    
    double dt = t_max / (double)(n_out - 1);
    
    for (size_t i = 0; i < n_out; i++) {
        times[i] = (double)i * dt;
        double e1 = linear_interp(
            (const double*)&curve1->points[0].time,
            (const double*)&curve1->points[0].e_value,
            curve1->n_points, times[i]);
        double e2 = linear_interp(
            (const double*)&curve2->points[0].time,
            (const double*)&curve2->points[0].e_value,
            curve2->n_points, times[i]);
        e_vals[i] = fraction * e1 + (1.0 - fraction) * e2;
    }
    
    result = rtd_curve_create(times, e_vals, n_out);
    free(times);
    free(e_vals);
    
    return result;
}

RtdCurve rtd_recycle_convolution(const RtdCurve *curve, double recycle_ratio,
                                  int max_passes, size_t n_out) {
    RtdCurve result;
    memset(&result, 0, sizeof(RtdCurve));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 ||
        recycle_ratio < 0.0 || recycle_ratio >= 1.0 || max_passes < 1 || n_out < 2) {
        return result;
    }
    
    /* E_R(t) = (1-R) Σ_{k=1}^{max} R^{k-1} E^{*k}(t) */
    /* where E^{*k} is k-fold convolution */
    
    double t_max = curve->points[curve->n_points-1].time * (double)max_passes;
    double *times = (double*)malloc(n_out * sizeof(double));
    double *e_vals = (double*)calloc(n_out, sizeof(double));
    
    if (times == NULL || e_vals == NULL) {
        free(times); free(e_vals);
        return result;
    }
    
    double dt = t_max / (double)(n_out - 1);
    for (size_t i = 0; i < n_out; i++) times[i] = (double)i * dt;
    
    /* Build up k-fold convolutions iteratively */
    RtdCurve k_fold = *curve; /* E^{*1} */
    double weight_sum = 0.0;
    
    for (int k = 1; k <= max_passes; k++) {
        double weight = pow(recycle_ratio, (double)(k - 1));
        
        for (size_t i = 0; i < n_out; i++) {
            double ek = linear_interp(
                (const double*)&k_fold.points[0].time,
                (const double*)&k_fold.points[0].e_value,
                k_fold.n_points, times[i]);
            e_vals[i] += weight * ek;
        }
        
        weight_sum += weight;
        
        /* Convolve k_fold with curve to get (k+1)-fold (avoid memory leak) */
        if (k < max_passes) {
            RtdCurve next = rtd_series_convolution(&k_fold, curve, 
                (k_fold.n_points < curve->n_points) ? curve->n_points : k_fold.n_points);
            if (k > 1) rtd_curve_free(&k_fold);
            k_fold = next;
        }
    }
    
    if (max_passes > 1) rtd_curve_free(&k_fold);
    
    /* Normalize */
    if (weight_sum > 0.0) {
        for (size_t i = 0; i < n_out; i++) {
            e_vals[i] /= weight_sum;
        }
    }
    
    /* Apply (1-R) factor */
    double factor = 1.0 - recycle_ratio;
    for (size_t i = 0; i < n_out; i++) {
        e_vals[i] *= factor;
    }
    
    result = rtd_curve_create(times, e_vals, n_out);
    free(times); free(e_vals);
    
    return result;
}
