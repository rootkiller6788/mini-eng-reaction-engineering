/**
 * @file rtd_applications.c
 * @brief Industrial RTD applications — pharma, wastewater, polymerization,
 *        food processing, reactor diagnostics, stochastic modeling
 *
 * RTD theory is applied across multiple industries for quality assurance,
 * process design, and troubleshooting. This module implements domain-specific
 * RTD metrics and analysis methods.
 *
 * References:
 *   - FDA PAT Guidance (2004) "Guidance for Industry: PAT"
 *   - EPA LT2ESWTR (2006) "Long Term 2 Enhanced Surface Water Treatment Rule"
 *   - Metcalf & Eddy (2014) "Wastewater Engineering", 5th ed.
 *   - Todd (2005) "Pharmaceutical Engineering"
 *   - Fogler (2016) Ch.16-17
 *   - Todd, D.B. (2004) "Residence Time Distribution in Continuous Processing",
 *     Pharmaceutical Engineering, 24(4)
 */

#include "rtd_applications.h"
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
 * @brief Find time at which F(t) reaches a given fraction
 */
static double find_quantile_time(const RtdCurve *curve, double quantile) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }
    
    for (size_t i = 0; i < curve->n_points - 1; i++) {
        if (curve->points[i].f_value <= quantile && 
            curve->points[i+1].f_value >= quantile) {
            double dt = curve->points[i+1].time - curve->points[i].time;
            double df = curve->points[i+1].f_value - curve->points[i].f_value;
            if (df <= 0.0) return curve->points[i].time;
            double alpha = (quantile - curve->points[i].f_value) / df;
            return curve->points[i].time + alpha * dt;
        }
    }
    
    return curve->points[curve->n_points - 1].time;
}

/* ---------------------------------------------------------------------------
 * L7: Pharmaceutical Continuous Manufacturing RTD
 * ------------------------------------------------------------------------- */

PharmaRtdMetrics rtd_pharma_quality_metrics(const RtdCurve *curve) {
    PharmaRtdMetrics metrics;
    memset(&metrics, 0, sizeof(PharmaRtdMetrics));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return metrics;
    }
    
    double tau = curve->tau;
    metrics.mean_residence_time = tau;
    
    /* t_min: time of first tracer appearance (1% breakthrough) */
    metrics.min_residence_time = find_quantile_time(curve, 0.01);
    
    /* t_99: time for 99% washout */
    metrics.max_residence_time = find_quantile_time(curve, 0.99);
    
    /* Spread ratio: uniformity indicator, FDA PAT recommends <6 */
    if (metrics.min_residence_time > 0.0) {
        metrics.spread_ratio = metrics.max_residence_time / metrics.min_residence_time;
    } else {
        metrics.spread_ratio = 1e10;
    }
    
    /* Dimensionless variance */
    if (tau > 0.0) {
        metrics.dimensionless_variance = curve->variance / (tau * tau);
    }
    
    /* Segregation index (macromixing metric) */
    metrics.segregation_index = metrics.dimensionless_variance;
    
    /* FDA PAT compliance: t_99/t_min < 6 */ 
    /* (There is no formal FDA limit; this is industry best practice.
     *  t_99/t_min < 6 indicates adequately narrow RTD for continuous processing.) */
    metrics.fda_compliant = (metrics.spread_ratio < 6.0) ? 1 : 0;
    
    return metrics;
}

double rtd_disturbance_arrival_time(const RtdCurve *curve, double threshold_fraction) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }
    
    if (threshold_fraction <= 0.0) return 0.0;
    if (threshold_fraction >= 1.0) threshold_fraction = 0.99;
    
    /* Find time when F(t) reaches threshold_fraction */
    return find_quantile_time(curve, threshold_fraction);
}

void rtd_traceability_window(const RtdCurve *curve, double inlet_time_start,
                              double inlet_time_end, double confidence_level,
                              double *outlet_start, double *outlet_end) {
    if (outlet_start) *outlet_start = 0.0;
    if (outlet_end) *outlet_end = 0.0;
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return;
    }
    
    if (inlet_time_start >= inlet_time_end) return;
    
    /* For a plug of material entering at [t_start, t_end],
     * the outlet distribution is the convolution of the inlet pulse
     * with E(t). The outlet window for confidence_level can be
     * estimated from the RTD spread. */
    
    double tau = curve->tau;
    double sigma = (curve->variance > 0.0) ? sqrt(curve->variance) : 0.0;
    
    /* z-score for confidence level (e.g., 0.95 → 1.96) */
    double z_score;
    if (confidence_level >= 0.999) z_score = 3.29;
    else if (confidence_level >= 0.99) z_score = 2.576;
    else if (confidence_level >= 0.95) z_score = 1.96;
    else if (confidence_level >= 0.90) z_score = 1.645;
    else if (confidence_level >= 0.80) z_score = 1.282;
    else z_score = 1.0;
    
    /* The outlet window starts at inlet_start + (τ - z·σ) and
     * ends at inlet_end + (τ + z·σ), assuming symmetric RTD.
     * For asymmetric RTD, this is approximate. */
    
    if (outlet_start) {
        *outlet_start = inlet_time_start + tau - z_score * sigma;
        if (*outlet_start < 0.0) *outlet_start = 0.0;
    }
    
    if (outlet_end) {
        *outlet_end = inlet_time_end + tau + z_score * sigma;
    }
}

/* ---------------------------------------------------------------------------
 * L7: Wastewater Treatment RTD Metrics
 * ------------------------------------------------------------------------- */

WastewaterRtdMetrics rtd_wastewater_metrics(const RtdCurve *curve, double nominal_tau) {
    WastewaterRtdMetrics metrics;
    memset(&metrics, 0, sizeof(WastewaterRtdMetrics));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return metrics;
    }
    
    metrics.t10 = find_quantile_time(curve, 0.10);
    metrics.t50 = find_quantile_time(curve, 0.50);
    metrics.t90 = find_quantile_time(curve, 0.90);
    
    /* Baffling factor: t10/τ, EPA standard metric for disinfection credits */
    if (nominal_tau > 0.0) {
        metrics.baffling_factor = metrics.t10 / nominal_tau;
    }
    
    /* Morrill dispersion index: t90/t10 */
    if (metrics.t10 > 0.0) {
        metrics.morrill_index = metrics.t90 / metrics.t10;
    } else {
        metrics.morrill_index = 1e10;
    }
    
    /* Effective volume ratio: τ_actual/τ_nominal */
    double actual_tau = curve->tau;
    if (nominal_tau > 0.0) {
        metrics.effective_volume_ratio = actual_tau / nominal_tau;
    }
    
    /* Dead zone fraction: 1 - V_eff/V_nominal */
    metrics.dead_zone_fraction = 1.0 - metrics.effective_volume_ratio;
    if (metrics.dead_zone_fraction < 0.0) metrics.dead_zone_fraction = 0.0;
    if (metrics.dead_zone_fraction > 1.0) metrics.dead_zone_fraction = 1.0;
    
    return metrics;
}

double rtd_effective_ct(const RtdCurve *curve, double disinfectant_concentration) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 ||
        disinfectant_concentration <= 0.0) {
        return 0.0;
    }
    
    /* Effective CT = C × t10 (EPA standard)
     * t10 ensures >90% of fluid gets at least this CT.
     */
    
    double t10 = find_quantile_time(curve, 0.10);
    
    /* Convert to mg·min/L if C is in mg/L and t in seconds */
    double ct = disinfectant_concentration * (t10 / 60.0);
    
    return ct;
}

double rtd_log_removal(const RtdCurve *curve, double k, double c) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 ||
        k <= 0.0 || c <= 0.0) {
        return 0.0;
    }
    
    /* Log removal = -log10(N/N0)
     * For segregated flow with first-order inactivation:
     * N/N0 = ∫₀∞ exp(-k C t) E(t) dt
     * log removal = -log10(∫ exp(-kCt) E(t) dt)
     */
    
    size_t n = curve->n_points;
    double *integrand = (double*)malloc(n * sizeof(double));
    double *t = (double*)malloc(n * sizeof(double));
    
    if (integrand == NULL || t == NULL) {
        free(integrand); free(t);
        return 0.0;
    }
    
    for (size_t i = 0; i < n; i++) {
        t[i] = curve->points[i].time;
        integrand[i] = exp(-k * c * t[i]) * curve->points[i].e_value;
    }
    
    double survival = trapz(t, integrand, n);
    
    free(integrand); free(t);
    
    if (survival <= 0.0) return 99.0; /* essentially complete inactivation */
    if (survival >= 1.0) return 0.0;
    
    double log_removal = -log10(survival);
    return log_removal;
}

/* ---------------------------------------------------------------------------
 * L7: Polymerization Reactor RTD
 * ------------------------------------------------------------------------- */

PolymerRtdMetrics rtd_polymerization_metrics(const RtdCurve *curve,
                                              double kinetic_mean_tau) {
    PolymerRtdMetrics metrics;
    memset(&metrics, 0, sizeof(PolymerRtdMetrics));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return metrics;
    }
    
    metrics.mean_residence_time = curve->tau;
    
    /* PDI contribution from RTD:
     * For living polymerization, if chain growth time ∝ residence time,
     * the RTD directly contributes to the molecular weight distribution.
     * PDI_RTD = 1 + (σ/τ)² (for exponential RTD, PDI_RTD = 2)
     */
    if (curve->tau > 0.0 && curve->variance >= 0.0) {
        double var_theta = curve->variance / (curve->tau * curve->tau);
        metrics.pdi_contribution = 1.0 + var_theta;
    } else {
        metrics.pdi_contribution = 1.0;
    }
    
    /* Conversion variance due to RTD */
    if (kinetic_mean_tau > 0.0) {
        /* Conservative estimate: σ_X² ≈ (dX/dτ)² σ²_τ */
        /* For first-order: X = 1-exp(-kpτ), dX/dτ = kp exp(-kpτ) */
        metrics.conversion_variance = curve->variance / (kinetic_mean_tau * kinetic_mean_tau);
    }
    
    /* Gel risk index: based on fraction of fluid with very long residence times */
    double t_99 = find_quantile_time(curve, 0.99);
    metrics.gel_risk_index = (t_99 - curve->tau) / curve->tau;
    if (metrics.gel_risk_index < 0.0) metrics.gel_risk_index = 0.0;
    
    /* Composition drift: RTD spread / mean, indicates how much
     * monomer composition varies due to RTD */
    if (curve->tau > 0.0 && curve->variance > 0.0) {
        metrics.composition_drift = sqrt(curve->variance) / curve->tau;
    }
    
    return metrics;
}

void rtd_polymer_conversion_distribution(const RtdCurve *curve, double kp,
                                          double *mean_conversion,
                                          double *conversion_std) {
    if (mean_conversion == NULL && conversion_std == NULL) return;
    
    if (mean_conversion) *mean_conversion = 0.0;
    if (conversion_std) *conversion_std = 0.0;
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 || kp <= 0.0) {
        return;
    }
    
    size_t n = curve->n_points;
    double *conv_vals = (double*)malloc(n * sizeof(double));
    double *t = (double*)malloc(n * sizeof(double));
    
    if (conv_vals == NULL || t == NULL) {
        free(conv_vals); free(t);
        return;
    }
    
    /* X(t) = 1 - exp(-kp t) (first-order polymerization) */
    for (size_t i = 0; i < n; i++) {
        t[i] = curve->points[i].time;
        conv_vals[i] = 1.0 - exp(-kp * t[i]);
    }
    
    /* Mean conversion = ∫ X(t) E(t) dt */
    double *integrand = (double*)malloc(n * sizeof(double));
    for (size_t i = 0; i < n; i++) {
        integrand[i] = conv_vals[i] * curve->points[i].e_value;
    }
    
    double mean_x = trapz(t, integrand, n);
    if (mean_conversion) *mean_conversion = mean_x;
    
    /* Variance: σ²_X = ∫ (X(t) - mean_X)² E(t) dt */
    if (conversion_std) {
        for (size_t i = 0; i < n; i++) {
            double diff = conv_vals[i] - mean_x;
            integrand[i] = diff * diff * curve->points[i].e_value;
        }
        double var_x = trapz(t, integrand, n);
        if (var_x >= 0.0) {
            *conversion_std = sqrt(var_x);
        }
    }
    
    free(conv_vals); free(t); free(integrand);
}

/* ---------------------------------------------------------------------------
 * L7: Food Processing — Thermal Lethality from RTD
 * ------------------------------------------------------------------------- */

FoodProcessingRtdMetrics rtd_food_thermal_lethality(const RtdCurve *curve,
                                                      double temperature,
                                                      double z_value,
                                                      double t_ref,
                                                      double d_value,
                                                      double target_log_red) {
    FoodProcessingRtdMetrics metrics;
    memset(&metrics, 0, sizeof(FoodProcessingRtdMetrics));
    
    if (curve == NULL || curve->points == NULL || curve->n_points < 2 || z_value <= 0.0) {
        return metrics;
    }
    
    /* Thermal death time model: 
     * D_T = D_ref × 10^((T_ref - T)/z)  (decimal reduction time at temperature T)
     * F(T) = D_ref × 10^((T_ref - T)/z) × log_reduction_target
     * 
     * For each residence time t, the lethality contributed:
     * lethality_rate = 10^((T - T_ref)/z)  [equivalent minutes at T_ref per minute at T]
     * 
     * F = ∫₀∞ lethality_rate(t) dt ≈ lethality_rate × t (when T is constant)
     *
     * For RTD: F_distribution = lethality_rate × residence_time_distribution
     */
    
    /* Lethality rate: equivalent minutes at T_ref per actual minute */
    double lethality_rate = pow(10.0, (temperature - t_ref) / z_value);
    
    /* Required F-value for target log reduction */
    double f_required = d_value * target_log_red;
    (void)f_required; /* used in meets_12d check */

    /* Minimum residence time to achieve target lethality */
    /* t_required = f_required / lethality_rate */
    
    metrics.f0_value = lethality_rate * curve->tau; /* mean F_0 */
    metrics.min_residence_time = find_quantile_time(curve, 0.01);
    metrics.slowest_particle = find_quantile_time(curve, 0.99);
    
    /* Spread of lethality in the distribution */
    if (curve->tau > 0.0) {
        metrics.lethality_distribution_spread = sqrt(curve->variance) / curve->tau;
    }
    
    /* Check if 12D reduction is achieved for the slowest particle (1st percentile) */
    double f_slowest = lethality_rate * metrics.min_residence_time;
    metrics.meets_12d = (f_slowest >= f_required) ? 1 : 0;
    
    return metrics;
}

/* ---------------------------------------------------------------------------
 * L7: Reactor Troubleshooting and Diagnostics
 * ------------------------------------------------------------------------- */

RtdDiagnosis rtd_reactor_diagnose(const RtdCurve *curve, double expected_tau) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return RTD_DIAG_NORMAL;
    }
    
    double tau = curve->tau;
    if (tau <= 0.0) return RTD_DIAG_NORMAL;
    
    /* Analyze E(t) shape features */
    
    /* Check for early peak (bypass): E(t) peak significantly before τ/2 */
    double modal_t = 0.0;
    double max_e = 0.0;
    for (size_t i = 0; i < curve->n_points; i++) {
        if (curve->points[i].e_value > max_e) {
            max_e = curve->points[i].e_value;
            modal_t = curve->points[i].time;
        }
    }
    
    int has_early_peak = (modal_t < 0.3 * tau && max_e > 0.0);
    
    /* Check for long tail (dead zone): E(t) still significant after 3τ */
    int has_long_tail = 0;
    double e_at_3tau = 0.0;
    for (size_t i = 0; i < curve->n_points; i++) {
        if (curve->points[i].time >= 3.0 * tau) {
            e_at_3tau = curve->points[i].e_value;
            break;
        }
    }
    if (e_at_3tau > 0.01 * max_e) has_long_tail = 1;
    
    /* Check for multiple peaks (recirculation) */
    int peak_count = 0;
    for (size_t i = 1; i < curve->n_points - 1; i++) {
        if (curve->points[i].e_value > curve->points[i-1].e_value &&
            curve->points[i].e_value > curve->points[i+1].e_value &&
            curve->points[i].e_value > 0.05 * max_e) {
            peak_count++;
        }
    }
    int has_multiple_peaks = (peak_count > 1);
    
    /* Check for channeling: very narrow peak + moderate tail */
    int has_channeling = 0;
    if (curve->variance > 0.0 && tau > 0.0) {
        double var_theta = curve->variance / (tau * tau);
        /* Channeling gives unusually low variance but some tail */
        double t_90 = find_quantile_time(curve, 0.90);
        double t_10 = find_quantile_time(curve, 0.10);
        if (var_theta < 0.2 && (t_90 - t_10) > 0.5 * tau) {
            has_channeling = 1;
        }
    }
    
    /* Diagnose */
    if (has_early_peak && has_long_tail) {
        return RTD_DIAG_BYPASS; /* dominant bypass + dead zone */
    } else if (has_multiple_peaks) {
        return RTD_DIAG_RECIRCULATION;
    } else if (has_early_peak) {
        return RTD_DIAG_BYPASS;
    } else if (has_long_tail) {
        return RTD_DIAG_DEAD_ZONE;
    } else if (has_channeling) {
        return RTD_DIAG_CHANNELING;
    }
    
    /* Check for significant dead volume */
    if (expected_tau > 0.0 && tau < 0.7 * expected_tau) {
        return RTD_DIAG_DEAD_ZONE;
    }
    
    return RTD_DIAG_NORMAL;
}

double rtd_estimate_dead_volume(const RtdCurve *curve, double nominal_volume,
                                 double flow_rate) {
    if (curve == NULL || curve->points == NULL || 
        nominal_volume <= 0.0 || flow_rate <= 0.0) {
        return 0.0;
    }
    
    double nominal_tau = nominal_volume / flow_rate;
    double actual_tau = curve->tau;
    
    if (actual_tau >= nominal_tau) return 0.0;
    
    double dead_volume = nominal_volume * (1.0 - actual_tau / nominal_tau);
    return dead_volume;
}

double rtd_estimate_bypass_fraction(const RtdCurve *curve, int ideal_model_type) {
    if (curve == NULL || curve->points == NULL || curve->n_points < 2) {
        return 0.0;
    }
    
    double tau = curve->tau;
    if (tau <= 0.0) return 0.0;
    
    /* Compare F(t) at early times with ideal model prediction */
    /* For CSTR: F(0.2τ) = 1 - exp(-0.2) ≈ 0.181 */
    /* For PFR: F(0.2τ) = 0 */
    
    double f_early = 0.0;
    double t_early = 0.2 * tau;
    
    for (size_t i = 0; i < curve->n_points; i++) {
        if (curve->points[i].time >= t_early) {
            f_early = curve->points[i].f_value;
            break;
        }
    }
    
    double expected_f;
    if (ideal_model_type == 0) {
        expected_f = 1.0 - exp(-0.2); /* CSTR: F(0.2τ) ≈ 0.181 */
    } else {
        expected_f = 0.0; /* PFR: F(0.2τ) = 0 */
    }
    
    double bypass = f_early - expected_f;
    if (bypass < 0.0) bypass = 0.0;
    if (bypass > 0.5) bypass = 0.5;
    
    return bypass;
}

/* ---------------------------------------------------------------------------
 * L8: Stochastic RTD Modeling (Monte Carlo Ensemble)
 * ------------------------------------------------------------------------- */

RtdCurve* rtd_monte_carlo_ensemble(const RtdCurve *base_model,
                                    double noise_amplitude, size_t n_perturbations) {
    if (base_model == NULL || base_model->points == NULL || 
        base_model->n_points < 2 || n_perturbations == 0) {
        return NULL;
    }
    
    RtdCurve *ensemble = (RtdCurve*)calloc(n_perturbations, sizeof(RtdCurve));
    if (ensemble == NULL) return NULL;
    
    size_t n = base_model->n_points;
    
    /* Simple linear congruential generator seed */
    unsigned long seed = 12345;
    
    for (size_t p = 0; p < n_perturbations; p++) {
        double *e_perturbed = (double*)malloc(n * sizeof(double));
        if (e_perturbed == NULL) {
            /* Clean up previous */
            for (size_t k = 0; k < p; k++) rtd_curve_free(&ensemble[k]);
            free(ensemble);
            return NULL;
        }
        
        for (size_t i = 0; i < n; i++) {
            /* Generate pseudo-random noise using LCG */
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF;
            double rand_val = (double)seed / (double)0x7FFFFFFF;
            /* Gaussian approximation via Box-Muller using two uniforms */
            seed = (1103515245 * seed + 12345) & 0x7FFFFFFF;
            double rand_val2 = (double)seed / (double)0x7FFFFFFF;
            double gauss = sqrt(-2.0 * log(rand_val + 1e-10)) * cos(2.0 * M_PI * rand_val2);
            
            double noise = noise_amplitude * gauss * base_model->points[i].e_value;
            e_perturbed[i] = base_model->points[i].e_value + noise;
            if (e_perturbed[i] < 0.0) e_perturbed[i] = 0.0;
        }
        
        /* Build RTD from perturbed data */
        double *times = (double*)malloc(n * sizeof(double));
        if (times != NULL) {
            for (size_t i = 0; i < n; i++) {
                times[i] = base_model->points[i].time;
            }
            ensemble[p] = rtd_curve_create(times, e_perturbed, n);
            free(times);
        }
        
        free(e_perturbed);
    }
    
    return ensemble;
}

/* ---------------------------------------------------------------------------
 * L8: Time-Varying RTD (Grade Transition, Startup/Shutdown)
 * ------------------------------------------------------------------------- */

RtdCurve* rtd_time_varying_rtd(const RtdCurve *base_curve,
                                const double *flow_profile,
                                size_t n_flow_points,
                                const double *output_times,
                                size_t n_output) {
    if (base_curve == NULL || base_curve->points == NULL ||
        flow_profile == NULL || output_times == NULL ||
        n_flow_points < 2 || n_output < 1) {
        return NULL;
    }
    
    RtdCurve *time_varying = (RtdCurve*)calloc(n_output, sizeof(RtdCurve));
    if (time_varying == NULL) return NULL;
    
    /* At each output time, compute the effective RTD by scaling
     * the base RTD with the instantaneous flow rate.
     * 
     * Principle: τ(t) = V/Q(t), so the RTD shape changes with flow.
     * For constant V, E(t|Q) scales as (Q/V) · E_base(t · Q/Q_base).
     */
    
    double base_tau = base_curve->tau;
    double base_Q = 1.0; /* reference flow (assumed for base RTD) */
    
    for (size_t o = 0; o < n_output; o++) {
        double t_out = output_times[o];
        double Q_t = linear_interp(
            (const double*)output_times,
            flow_profile, n_flow_points, t_out);
        
        if (Q_t <= 0.0) Q_t = base_Q; /* avoid division by zero */
        
        double scale = Q_t / base_Q;
        (void)(base_tau / scale); /* tau_t = base_tau / scale */
        
        /* Scale the RTD: E(t|Q) = scale · E_base(scale·t) */
        size_t n = base_curve->n_points;
        double *e_scaled = (double*)malloc(n * sizeof(double));
        double *t_scaled = (double*)malloc(n * sizeof(double));
        
        if (e_scaled == NULL || t_scaled == NULL) {
            free(e_scaled); free(t_scaled);
            for (size_t k = 0; k < o; k++) rtd_curve_free(&time_varying[k]);
            free(time_varying);
            return NULL;
        }
        
        for (size_t i = 0; i < n; i++) {
            t_scaled[i] = base_curve->points[i].time / scale;
            e_scaled[i] = scale * base_curve->points[i].e_value;
        }
        
        time_varying[o] = rtd_curve_create(t_scaled, e_scaled, n);
        free(e_scaled); free(t_scaled);
    }
    
    return time_varying;
}

void rtd_free_curve_array(RtdCurve *curves, size_t n) {
    if (curves == NULL) return;
    for (size_t i = 0; i < n; i++) {
        rtd_curve_free(&curves[i]);
    }
    free(curves);
}
