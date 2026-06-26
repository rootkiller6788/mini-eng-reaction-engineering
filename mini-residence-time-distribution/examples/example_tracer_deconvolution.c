/**
 * @file example_tracer_deconvolution.c
 * @brief Example: RTD Extraction from Non-Ideal Tracer Input
 *
 * Problem: A wastewater treatment plant injects a tracer that cannot be
 * introduced as an ideal pulse. The injection takes 30 seconds (not
 * instantaneous). Use deconvolution to extract the true RTD from the
 * measured inlet and outlet concentration profiles.
 *
 * This demonstrates:
 *   - Generating non-ideal tracer input and measuring outlet
 *   - Fourier deconvolution with Wiener regularization
 *   - Parametric deconvolution (fitting tanks-in-series model)
 *   - Comparison of deconvolution approaches
 *
 * Wastewater treatment context (Metcalf & Eddy, 2014):
 *   - Baffling factor (t10/τ) used for disinfection credits
 *   - RTD determines CT (concentration × time) for pathogen inactivation
 */

#include "rtd_core.h"
#include "rtd_models.h"
#include "rtd_analysis.h"
#include "rtd_tracer.h"
#include "rtd_applications.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("═══════════════════════════════════════════════════\n");
    printf("  RTD Deconvolution — Wastewater Treatment\n");
    printf("  Non-Ideal Tracer Injection Example\n");
    printf("═══════════════════════════════════════════════════\n\n");
    
    /* Treatment basin parameters */
    double V = 500.0;    /* m³ */
    double Q = 0.25;     /* m³/s */
    double tau_nominal = V / Q; /* 2000 s ≈ 33.3 min */
    
    printf("Basin Parameters\n");
    printf("  Volume V:      %.0f m³\n", V);
    printf("  Flow rate Q:   %.2f m³/s\n", Q);
    printf("  Nominal τ:     %.0f s (%.1f min)\n\n", tau_nominal, tau_nominal/60.0);
    
    /* The true RTD of the basin (unknown in practice).
     * Assume tanks-in-series with N=4 (moderate baffling). */
    double true_N = 4.0;
    RtdCurve true_rtd = rtd_model_tanks_in_series_real(true_N, tau_nominal, 500);
    
    printf("True RTD (unknown in practice)\n");
    printf("  Model:         Tanks-in-series, N=%.0f\n", true_N);
    printf("  τ (true):      %.1f s\n", true_rtd.tau);
    printf("  σ²_θ (true):   %.4f\n\n", true_rtd.variance / (true_rtd.tau * true_rtd.tau));
    
    /* --- Generate non-ideal tracer input --- */
    /* Tracer injected over 30 seconds with Gaussian profile */
    size_t n_in = 300;
    double *tin = (double*)malloc(n_in * sizeof(double));
    double *cin = (double*)malloc(n_in * sizeof(double));
    
    double t_injection_center = 15.0;  /* center of injection [s] */
    double t_injection_width = 5.0;    /* width of injection [s] */
    double total_mass = 10.0;          /* mol */
    
    for (size_t i = 0; i < n_in; i++) {
        tin[i] = (double)i * 0.2;
        /* Gaussian injection profile */
        double z = (tin[i] - t_injection_center) / t_injection_width;
        cin[i] = (total_mass / (Q * t_injection_width * sqrt(2.0 * M_PI))) * 
                 exp(-0.5 * z * z);
    }
    
    printf("Tracer Injection\n");
    printf("  Injection type: Gaussian pulse (30 s spread)\n");
    printf("  Peak time:      %.0f s\n", t_injection_center);
    printf("  Total mass:     %.1f mol\n\n", total_mass);
    
    /* --- Generate measured outlet via convolution with true RTD --- */
    size_t n_out = 600;
    TracerResponse measured = tracer_arbitrary_response(
        &true_rtd, tin, cin, n_in, 2.0, n_out);
    
    printf("Measured Outlet\n");
    printf("  Samples:        %zu\n", measured.n_samples);
    printf("  Duration:       %.0f s\n\n", measured.time[measured.n_samples - 1]);
    
    /* --- Method 1: Direct pulse extraction (naive) --- */
    /* This assumes ideal pulse — will be wrong! */
    RtdCurve rtd_naive = tracer_extract_rtd_pulse(
        measured.time, measured.concentration, measured.n_samples, Q, total_mass);
    
    double N_naive = rtd_estimate_n_tanks_from_variance(&rtd_naive);
    printf("Method 1: Naive Pulse Assumption (incorrect)\n");
    printf("  Estimated N:    %.2f (true: %.0f)\n", N_naive, true_N);
    printf("  Estimated τ:    %.1f s\n\n", rtd_naive.tau);
    
    /* --- Method 2: Fourier deconvolution --- */
    RtdCurve rtd_fourier = rtd_deconvolve_fourier(
        tin, cin, n_in, 
        measured.time, measured.concentration, measured.n_samples, 
        0.01);
    
    double N_fourier = rtd_estimate_n_tanks_from_variance(&rtd_fourier);
    printf("Method 2: Fourier Deconvolution (Wiener filter)\n");
    printf("  Estimated N:    %.2f\n", N_fourier);
    if (rtd_fourier.tau > 0.0) {
        printf("  Estimated τ:    %.1f s\n", rtd_fourier.tau);
        printf("  σ²_θ:           %.4f\n", rtd_fourier.variance / (rtd_fourier.tau * rtd_fourier.tau));
    }
    printf("\n");
    
    /* --- Method 3: Parametric deconvolution --- */
    RtdCurve rtd_parametric = rtd_deconvolve_parametric(
        tin, cin, n_in,
        measured.time, measured.concentration, measured.n_samples,
        0); /* tanks-in-series */
    
    double N_param = rtd_estimate_n_tanks_from_variance(&rtd_parametric);
    printf("Method 3: Parametric Deconvolution (Tanks-in-Series)\n");
    printf("  Estimated N:    %.2f\n", N_param);
    if (rtd_parametric.tau > 0.0) {
        printf("  Estimated τ:    %.1f s\n", rtd_parametric.tau);
    }
    printf("\n");
    
    /* --- Wastewater Treatment Analysis --- */
    printf("───────────────────────────────────────────────────\n");
    printf("  Wastewater Treatment Analysis\n");
    printf("───────────────────────────────────────────────────\n");
    
    WastewaterRtdMetrics ww = rtd_wastewater_metrics(&true_rtd, tau_nominal);
    printf("  t10:            %.0f s\n", ww.t10);
    printf("  t50:            %.0f s\n", ww.t50);
    printf("  t90:            %.0f s\n", ww.t90);
    printf("  Baffling factor: %.3f\n", ww.baffling_factor);
    printf("  Morrill index:   %.2f\n", ww.morrill_index);
    printf("  Dead zone:       %.1f%%\n", ww.dead_zone_fraction * 100.0);
    
    /* CT calculation for chlorine disinfection */
    double chlorine_C = 2.0; /* mg/L */
    double CT_effective = rtd_effective_ct(&true_rtd, chlorine_C);
    printf("\n  Chlorine CT (t10): %.1f mg·min/L\n", CT_effective);
    
    /* Log removal for Giardia (k = 0.5 L/(mg·min)) */
    double log_rem = rtd_log_removal(&true_rtd, 0.5, chlorine_C);
    printf("  Log removal (Giardia, k=0.5): %.1f log\n", log_rem);
    
    printf("\n───────────────────────────────────────────────────\n");
    printf("  Key Insight\n");
    printf("───────────────────────────────────────────────────\n");
    printf("  Non-ideal tracer injection broadens the outlet\n");
    printf("  signal. The naive pulse assumption underestimates\n");
    printf("  N (overestimates mixing).\n");
    printf("\n");
    printf("  Deconvolution recovers the true RTD. For noisy\n");
    printf("  industrial data, parametric deconvolution is\n");
    printf("  preferred (more robust than Fourier).\n");
    printf("═══════════════════════════════════════════════════\n");
    
    /* Cleanup */
    rtd_curve_free(&true_rtd);
    rtd_curve_free(&rtd_naive);
    rtd_curve_free(&rtd_fourier);
    rtd_curve_free(&rtd_parametric);
    tracer_response_free(&measured);
    free(tin); free(cin);
    
    return 0;
}
