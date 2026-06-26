/**
 * @file example_dispersion_model.c
 * @brief Example: Axial Dispersion Model — Parameter Estimation
 *
 * Problem: An industrial tubular reactor (L=2m, D=0.1m, Q=0.005 m³/s)
 * shows non-ideal flow. A pulse tracer experiment gives concentration
 * data. Fit the dispersion model (open-open) and estimate the axial
 * dispersion coefficient D_L.
 *
 * This demonstrates:
 *   - RTD extraction from synthetic tracer data
 *   - Moment-based Peclet number estimation
 *   - Least-squares fitting of dispersion model
 *   - Axial dispersion coefficient calculation
 *
 * Key quantities:
 *   Pe = uL/D_L (Peclet number)
 *   D_L = uL/Pe (axial dispersion coefficient)
 *   u = Q/A (superficial velocity)
 */

#include "rtd_core.h"
#include "rtd_models.h"
#include "rtd_analysis.h"
#include "rtd_tracer.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("═══════════════════════════════════════════════════\n");
    printf("  Axial Dispersion Model — Parameter Estimation\n");
    printf("  Industrial Tubular Reactor Example\n");
    printf("═══════════════════════════════════════════════════\n\n");
    
    /* Reactor parameters */
    double L = 2.0;      /* m */
    double D = 0.1;      /* m (diameter) */
    double A = M_PI * D * D / 4.0; /* m² */
    double Q = 0.005;    /* m³/s */
    double V = A * L;    /* m³ */
    double tau_nominal = V / Q; /* s */
    double u = Q / A;    /* m/s */
    
    printf("Reactor Specifications\n");
    printf("  Length L:           %.2f m\n", L);
    printf("  Diameter:           %.2f m\n", D);
    printf("  Cross-section A:    %.6f m²\n", A);
    printf("  Volume V:           %.6f m³\n", V);
    printf("  Flow rate Q:        %.4f m³/s\n", Q);
    printf("  Velocity u:         %.3f m/s\n", u);
    printf("  Nominal τ = V/Q:    %.2f s\n\n", tau_nominal);
    
    /* Generate synthetic tracer data using the dispersion model
     * with a known Pe to test the estimation procedure.
     * Let's say the true Pe = 15, D_L = uL/Pe = ... */
    double true_Pe = 15.0;
    double true_DL = u * L / true_Pe;
    
    printf("True Parameters (synthetic data)\n");
    printf("  True Pe:            %.1f\n", true_Pe);
    printf("  True D_L:           %.6f m²/s\n\n", true_DL);
    
    /* Generate RTD from dispersion model */
    RtdCurve true_rtd = rtd_model_dispersion_open(true_Pe, tau_nominal, 500);
    
    printf("Generated RTD Properties\n");
    printf("  τ from RTD:         %.2f s\n", true_rtd.tau);
    printf("  σ² from RTD:        %.4f s²\n", true_rtd.variance);
    double var_theta_true = true_rtd.variance / (tau_nominal * tau_nominal);
    printf("  σ²_θ (dimensionless): %.4f\n", var_theta_true);
    
    /* Theoretical σ²_θ = 2/Pe + 8/Pe² */
    double var_theta_theory = 2.0 / true_Pe + 8.0 / (true_Pe * true_Pe);
    printf("  σ²_θ (theoretical):   %.4f\n\n", var_theta_theory);
    
    /* --- Method 1: Estimate Pe from variance (method of moments) --- */
    double Pe_mom = rtd_estimate_peclet_from_variance(&true_rtd, 0);
    printf("Parameter Estimation\n");
    printf("───────────────────────────────────────────────────\n");
    printf("  Method 1: Moments\n");
    printf("    Pe (from σ²_θ):    %.2f\n", Pe_mom);
    printf("    D_L (from Pe):     %.6f m²/s\n", u * L / Pe_mom);
    
    /* --- Method 2: Least-squares fit --- */
    double Pe_fit = rtd_fit_dispersion(&true_rtd, 0, 20.0);
    printf("\n  Method 2: Least-Squares Fit\n");
    printf("    Pe (fit):          %.2f\n", Pe_fit);
    printf("    D_L (from fit):    %.6f m²/s\n", u * L / Pe_fit);
    
    /* Goodness of fit */
    RtdCurve fitted_rtd = rtd_model_dispersion_open(Pe_fit, tau_nominal, 500);
    double r_squared, rmse;
    rtd_goodness_of_fit(&true_rtd, &fitted_rtd, &r_squared, &rmse);
    printf("    R²:                %.4f\n", r_squared);
    printf("    RMSE:              %.6f 1/s\n", rmse);
    rtd_curve_free(&fitted_rtd);
    
    /* --- Comparison: Estimate N_tanks equivalent --- */
    double N_equiv = rtd_estimate_n_tanks_from_variance(&true_rtd);
    printf("\n  Tanks-in-Series Equivalent\n");
    printf("    N ≈ 1/σ²_θ:       %.2f\n", N_equiv);
    printf("    (For Pe=15, equivalent to ~%.0f CSTRs in series)\n", N_equiv);
    
    printf("\n───────────────────────────────────────────────────\n");
    printf("  Interpretation\n");
    printf("───────────────────────────────────────────────────\n");
    printf("  Pe = uL/D_L measures advection vs. dispersion.\n");
    printf("  Pe > 100: near plug flow (PFR-like)\n");
    printf("  Pe = 10-100: intermediate dispersion\n");
    printf("  Pe < 5: significant backmixing (CSTR-like)\n");
    printf("\n");
    printf("  This reactor with Pe=%.0f has moderate dispersion.\n", true_Pe);
    printf("  Equivalent to about %.0f CSTRs in series.\n", N_equiv);
    printf("═══════════════════════════════════════════════════\n");
    
    rtd_curve_free(&true_rtd);
    
    return 0;
}
