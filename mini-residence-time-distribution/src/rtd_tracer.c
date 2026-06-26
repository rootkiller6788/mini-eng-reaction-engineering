/**
 * @file rtd_tracer.c
 * @brief Tracer experiment methods — pulse, step, arbitrary input, deconvolution
 *
 * Tracer methods are the experimental foundation of RTD theory.
 * The fundamental principle (Danckwerts, 1953):
 *
 * For a linear, time-invariant system, the outlet concentration is the
 * convolution of the inlet concentration with the reactor's impulse response:
 *
 *   C_out(t) = ∫₀ᵗ C_in(t-τ) E(τ) dτ
 *
 * Special cases:
 *   - Ideal pulse (C_in = (M/Q)·δ(t)):  C_out(t) = (M/Q)·E(t)
 *   - Step up (C_in = C₀ for t≥0):      C_out(t) = C₀·F(t)
 *   - Step down (C_in drops to 0):       C_out(t) = C₀·(1-F(t))
 *
 * References:
 *   - Levenspiel (1999) Ch.11
 *   - Fogler (2016) Ch.16
 *   - Nauman & Buffham (1983)
 */

#include "rtd_tracer.h"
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

/**
 * @brief Trapezoidal integration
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
 * @brief Linear interpolation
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

/* ---------------------------------------------------------------------------
 * L5: Pulse Input Tracer Response
 * ------------------------------------------------------------------------- */

TracerResponse tracer_pulse_response(const RtdCurve *curve, double injection_mass,
                                     double flow_rate, size_t n_samples) {
    TracerResponse resp;
    memset(&resp, 0, sizeof(TracerResponse));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 ||
        injection_mass <= 0.0 || flow_rate <= 0.0 || n_samples < 2) {
        return resp;
    }
    
    /* C_out(t) = (M/Q) · E(t) */
    double scale = injection_mass / flow_rate;
    double t_max = curve->points[curve->n_points - 1].time;
    
    resp.n_samples = n_samples;
    resp.time = (double*)malloc(n_samples * sizeof(double));
    resp.concentration = (double*)malloc(n_samples * sizeof(double));
    
    if (resp.time == NULL || resp.concentration == NULL) {
        free(resp.time); free(resp.concentration);
        memset(&resp, 0, sizeof(TracerResponse));
        return resp;
    }
    
    double dt = t_max / (double)(n_samples - 1);
    for (size_t i = 0; i < n_samples; i++) {
        resp.time[i] = (double)i * dt;
        resp.concentration[i] = scale * rtd_evaluate_E(curve, resp.time[i]);
    }
    
    /* Mass balance check */
    tracer_mass_balance(resp.time, resp.concentration, n_samples,
                        flow_rate, injection_mass,
                        &resp.mass_recovered, &resp.mass_balance_error);
    
    resp.is_valid = (fabs(resp.mass_balance_error) < 5.0);
    
    /* Build the RTD from the response */
    resp.rtd = tracer_extract_rtd_pulse(resp.time, resp.concentration,
                                         n_samples, flow_rate, injection_mass);
    
    return resp;
}

/* ---------------------------------------------------------------------------
 * L5: Step Input Tracer Response (Step-Up)
 * ------------------------------------------------------------------------- */

TracerResponse tracer_step_up_response(const RtdCurve *curve,
                                       double step_concentration, size_t n_samples) {
    TracerResponse resp;
    memset(&resp, 0, sizeof(TracerResponse));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 ||
        step_concentration <= 0.0 || n_samples < 2) {
        return resp;
    }
    
    /* C_out(t) = C₀ · F(t) */
    double t_max = curve->points[curve->n_points - 1].time;
    
    resp.n_samples = n_samples;
    resp.time = (double*)malloc(n_samples * sizeof(double));
    resp.concentration = (double*)malloc(n_samples * sizeof(double));
    
    if (resp.time == NULL || resp.concentration == NULL) {
        free(resp.time); free(resp.concentration);
        memset(&resp, 0, sizeof(TracerResponse));
        return resp;
    }
    
    double dt = t_max / (double)(n_samples - 1);
    for (size_t i = 0; i < n_samples; i++) {
        resp.time[i] = (double)i * dt;
        resp.concentration[i] = step_concentration * rtd_evaluate_F(curve, resp.time[i]);
    }
    
    resp.is_valid = 1; /* Step-up has no mass recovery issue */
    
    return resp;
}

/* ---------------------------------------------------------------------------
 * L5: Step-Down (Washout) Tracer Response
 * ------------------------------------------------------------------------- */

TracerResponse tracer_step_down_response(const RtdCurve *curve,
                                         double initial_concentration, size_t n_samples) {
    TracerResponse resp;
    memset(&resp, 0, sizeof(TracerResponse));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 ||
        initial_concentration <= 0.0 || n_samples < 2) {
        return resp;
    }
    
    /* C_out(t) = C₀ · W(t) = C₀ · [1 - F(t)] */
    double t_max = curve->points[curve->n_points - 1].time;
    
    resp.n_samples = n_samples;
    resp.time = (double*)malloc(n_samples * sizeof(double));
    resp.concentration = (double*)malloc(n_samples * sizeof(double));
    
    if (resp.time == NULL || resp.concentration == NULL) {
        free(resp.time); free(resp.concentration);
        memset(&resp, 0, sizeof(TracerResponse));
        return resp;
    }
    
    double dt = t_max / (double)(n_samples - 1);
    for (size_t i = 0; i < n_samples; i++) {
        resp.time[i] = (double)i * dt;
        double f_val = rtd_evaluate_F(curve, resp.time[i]);
        resp.concentration[i] = initial_concentration * (1.0 - f_val);
    }
    
    resp.is_valid = 1;
    
    return resp;
}

/* ---------------------------------------------------------------------------
 * L5: Arbitrary Input — Numerical Convolution
 * ------------------------------------------------------------------------- */

TracerResponse tracer_arbitrary_response(const RtdCurve *curve,
                                          const double *input_times,
                                          const double *input_conc,
                                          size_t n_input,
                                          double dt, size_t n_output) {
    TracerResponse resp;
    memset(&resp, 0, sizeof(TracerResponse));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 ||
        input_times == NULL || input_conc == NULL || n_input < 2 ||
        dt <= 0.0 || n_output < 2) {
        return resp;
    }
    
    resp.n_samples = n_output;
    resp.time = (double*)malloc(n_output * sizeof(double));
    resp.concentration = (double*)calloc(n_output, sizeof(double));
    
    if (resp.time == NULL || resp.concentration == NULL) {
        free(resp.time); free(resp.concentration);
        memset(&resp, 0, sizeof(TracerResponse));
        return resp;
    }
    
    /* Generate output time grid */
    for (size_t i = 0; i < n_output; i++) {
        resp.time[i] = (double)i * dt;
    }
    
    /* Discrete convolution: C_out[i] = Σⱼ C_in[j] · E(i·dt - j·dt) · dt */
    /* E(t) is 0 for t < 0, so we only sum j where i·dt ≥ j·dt */
    
    for (size_t i = 0; i < n_output; i++) {
        double t_out = resp.time[i];
        double sum = 0.0;
        
        /* Integrate over all τ where E(τ) has support */
        double e_max_time = curve->points[curve->n_points - 1].time;
        
        for (size_t j = 0; j < n_output && (double)j * dt <= t_out && (double)j * dt <= e_max_time; j++) {
            double tau = (double)j * dt;
            double c_in_at_tau = 0.0;
            
            /* Interpolate C_in at time (t_out - tau) */
            double t_in = t_out - tau;
            if (t_in >= 0.0) {
                c_in_at_tau = linear_interp(input_times, input_conc, n_input, t_in);
            }
            
            double e_val = rtd_evaluate_E(curve, tau);
            sum += c_in_at_tau * e_val * dt;
        }
        
        resp.concentration[i] = sum;
    }
    
    resp.is_valid = 1;
    
    return resp;
}

/* ---------------------------------------------------------------------------
 * L5: Extract RTD from Tracer Data
 * ------------------------------------------------------------------------- */

RtdCurve tracer_extract_rtd_pulse(const double *time, const double *concentration,
                                  size_t n_samples, double flow_rate,
                                  double injection_mass) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (time == NULL || concentration == NULL || n_samples < 2 ||
        flow_rate <= 0.0 || injection_mass <= 0.0) {
        return curve;
    }
    
    /* E(t) = C_out(t) × Q / M (ideal pulse) */
    double scale = flow_rate / injection_mass;
    
    double *e_vals = (double*)malloc(n_samples * sizeof(double));
    if (e_vals == NULL) return curve;
    
    for (size_t i = 0; i < n_samples; i++) {
        e_vals[i] = concentration[i] * scale;
        if (e_vals[i] < 0.0) e_vals[i] = 0.0;
    }
    
    curve = rtd_curve_create(time, e_vals, n_samples);
    free(e_vals);
    
    return curve;
}

RtdCurve tracer_extract_rtd_step_up(const double *time, const double *concentration,
                                    size_t n_samples, double step_concentration) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (time == NULL || concentration == NULL || n_samples < 3 ||
        step_concentration <= 0.0) {
        return curve;
    }
    
    /* F(t) = C_out(t) / C₀ */
    /* E(t) = dF/dt (numerical differentiation) */
    
    double *e_vals = (double*)malloc(n_samples * sizeof(double));
    if (e_vals == NULL) return curve;
    
    /* First point: forward difference */
    double f0 = concentration[0] / step_concentration;
    double f1 = concentration[1] / step_concentration;
    e_vals[0] = (f1 - f0) / (time[1] - time[0]);
    if (e_vals[0] < 0.0) e_vals[0] = 0.0;
    
    /* Interior points: central difference */
    for (size_t i = 1; i < n_samples - 1; i++) {
        double f_left = concentration[i-1] / step_concentration;
        double f_right = concentration[i+1] / step_concentration;
        double dt1 = time[i] - time[i-1];
        double dt2 = time[i+1] - time[i];
        
        /* Weighted central difference */
        e_vals[i] = (f_right - f_left) / (dt1 + dt2);
        if (e_vals[i] < 0.0) e_vals[i] = 0.0;
    }
    
    /* Last point: backward difference */
    size_t last = n_samples - 1;
    double f_last = concentration[last] / step_concentration;
    double f_prev = concentration[last-1] / step_concentration;
    e_vals[last] = (f_last - f_prev) / (time[last] - time[last-1]);
    if (e_vals[last] < 0.0) e_vals[last] = 0.0;
    
    curve = rtd_curve_create(time, e_vals, n_samples);
    free(e_vals);
    
    return curve;
}

RtdCurve tracer_extract_rtd_step_down(const double *time, const double *concentration,
                                      size_t n_samples, double initial_concentration) {
    RtdCurve curve;
    memset(&curve, 0, sizeof(RtdCurve));
    
    if (time == NULL || concentration == NULL || n_samples < 3 ||
        initial_concentration <= 0.0) {
        return curve;
    }
    
    /* W(t) = C_out(t) / C₀ (washout function) */
    /* F(t) = 1 - W(t) */
    /* E(t) = dF/dt = -dW/dt */
    
    double *e_vals = (double*)malloc(n_samples * sizeof(double));
    if (e_vals == NULL) return curve;
    
    /* Compute W(t) = C/C₀ */
    double *w_vals = (double*)malloc(n_samples * sizeof(double));
    if (w_vals == NULL) {
        free(e_vals);
        return curve;
    }
    
    for (size_t i = 0; i < n_samples; i++) {
        w_vals[i] = concentration[i] / initial_concentration;
        if (w_vals[i] > 1.0) w_vals[i] = 1.0;
        if (w_vals[i] < 0.0) w_vals[i] = 0.0;
    }
    
    /* E(t) = -dW/dt (numerical differentiation) */
    e_vals[0] = -(w_vals[1] - w_vals[0]) / (time[1] - time[0]);
    if (e_vals[0] < 0.0) e_vals[0] = 0.0;
    
    for (size_t i = 1; i < n_samples - 1; i++) {
        double dt1 = time[i] - time[i-1];
        double dt2 = time[i+1] - time[i];
        e_vals[i] = -(w_vals[i+1] - w_vals[i-1]) / (dt1 + dt2);
        if (e_vals[i] < 0.0) e_vals[i] = 0.0;
    }
    
    size_t last = n_samples - 1;
    e_vals[last] = -(w_vals[last] - w_vals[last-1]) / (time[last] - time[last-1]);
    if (e_vals[last] < 0.0) e_vals[last] = 0.0;
    
    curve = rtd_curve_create(time, e_vals, n_samples);
    free(e_vals);
    free(w_vals);
    
    return curve;
}

/* ---------------------------------------------------------------------------
 * L4: Tracer Mass Balance Verification
 * ------------------------------------------------------------------------- */

int tracer_mass_balance(const double *time, const double *concentration,
                         size_t n_samples, double flow_rate, double mass_injected,
                         double *mass_recovered, double *error) {
    if (time == NULL || concentration == NULL || n_samples < 2 ||
        flow_rate <= 0.0) {
        if (mass_recovered) *mass_recovered = 0.0;
        if (error) *error = 100.0;
        return 0;
    }
    
    /* m_recovered = Q · ∫₀∞ C(t) dt */
    double area = trapz(time, concentration, n_samples);
    double recovered = flow_rate * area;
    
    if (mass_recovered) *mass_recovered = recovered;
    
    if (mass_injected > 0.0 && error != NULL) {
        *error = fabs(mass_injected - recovered) / mass_injected * 100.0;
    } else if (error != NULL) {
        *error = 0.0;
    }
    
    if (error != NULL && *error < 5.0) return 1;
    return 0;
}

/* ---------------------------------------------------------------------------
 * L5: Signal Processing — Smoothing and Baseline Correction
 * ------------------------------------------------------------------------- */

double* tracer_smooth_savgol(const double *time, const double *concentration,
                              size_t n, int window_half) {
    if (time == NULL || concentration == NULL || n == 0 || window_half < 1) {
        return NULL;
    }
    
    double *smoothed = (double*)malloc(n * sizeof(double));
    if (smoothed == NULL) return NULL;
    
    /* Savitzky-Golay filter with quadratic polynomial (2nd order) over moving window.
     * For a symmetric window of size 2m+1, the smoothed value at point i:
     * y_smooth[i] = Σ_{j=-m}^{m} c_j · y[i+j]
     *
     * The filter coefficients c_j for quadratic fit can be pre-computed.
     * Here we use the closed-form expression for quadratic S-G:
     * c_j = (3m² + 3m - 1 - 5j²) / [(2m+1)((2m+1)²-4)/3]
     *
     * Simplified: for window of size 2m+1, the weights for quadratic fit.
     */
    
    int m = window_half;
    int window_size = 2 * m + 1;
    
    /* Pre-compute normalization for quadratic Savitzky-Golay */
    /* For quadratic: denominator = (2m+1)(4m²+4m-3)/3 */
    double denom = (double)(window_size) * (4.0 * m * m + 4.0 * m - 3.0) / 3.0;
    
    /* Pre-compute coefficients */
    double *coeffs = (double*)malloc(window_size * sizeof(double));
    if (coeffs == NULL) {
        free(smoothed);
        return NULL;
    }
    
    for (int j = -m; j <= m; j++) {
        /* c_j = (3m² + 3m - 1 - 5j²) / denominator */
        coeffs[j + m] = (3.0 * m * m + 3.0 * m - 1.0 - 5.0 * j * j) / denom;
    }
    
    /* Apply filter */
    for (size_t i = 0; i < n; i++) {
        double sum = 0.0;
        double weight_sum = 0.0;
        
        for (int j = -m; j <= m; j++) {
            int idx = (int)i + j;
            if (idx >= 0 && idx < (int)n) {
                sum += coeffs[j + m] * concentration[idx];
                weight_sum += coeffs[j + m];
            }
        }
        
        /* Renormalize for boundary points */
        if (weight_sum > 1e-10) {
            smoothed[i] = sum / weight_sum;
        } else {
            smoothed[i] = concentration[i];
        }
    }
    
    free(coeffs);
    return smoothed;
}

void tracer_correct_baseline(double *concentration, size_t n,
                              double baseline_start, double baseline_end) {
    if (concentration == NULL || n < 2) return;
    
    /* Linear baseline: b(t) = b_start + (b_end - b_start) * t/t_final */
    double slope = (baseline_end - baseline_start) / (double)(n - 1);
    
    for (size_t i = 0; i < n; i++) {
        double baseline = baseline_start + slope * (double)i;
        concentration[i] -= baseline;
        if (concentration[i] < 0.0) concentration[i] = 0.0;
    }
}

void tracer_design_experiment(double expected_tau, size_t n_samples_desired,
                               double *sampling_interval, double *total_time) {
    if (expected_tau <= 0.0 || n_samples_desired < 10) {
        if (sampling_interval) *sampling_interval = 1.0;
        if (total_time) *total_time = 60.0;
        return;
    }
    
    /* Design guidelines (Levenspiel, 1999; Fogler, 2016):
     *   - Total sampling time: 5τ to capture ~99.3% of CSTR fluid
     *   - Sampling interval: τ/20 for good resolution
     *   - Minimum samples: 100
     */
    
    double recommended_total = 5.0 * expected_tau;
    double recommended_dt = expected_tau / 20.0;
    
    /* Adjust to meet minimum sample count */
    size_t actual_n = (size_t)(recommended_total / recommended_dt);
    if (actual_n < n_samples_desired) {
        recommended_dt = recommended_total / (double)n_samples_desired;
    }
    
    if (sampling_interval) *sampling_interval = recommended_dt;
    if (total_time) *total_time = recommended_total;
}

void tracer_response_free(TracerResponse *response) {
    if (response == NULL) return;
    free(response->time);
    free(response->concentration);
    rtd_curve_free(&response->rtd);
    memset(response, 0, sizeof(TracerResponse));
}
