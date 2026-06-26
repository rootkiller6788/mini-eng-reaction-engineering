/**
 * @file example_rtd_analysis.c
 * @brief Example: RTD analysis — diagnosing non-ideal flow in a real reactor
 *
 * L6 Engineering Problem: Using RTD to detect dead zones, bypassing, and
 *   recirculation in a pharmaceutical CSTR (FDA process validation context).
 *
 * L7 Application: Real reactor troubleshooting with tracer data.
 *
 * Reference: Fogler (2016), Ch. 16 — Residence Time Distributions
 *            Levenspiel (1999), Ch. 11 — Basics of Non-Ideal Flow
 * Course: MIT 10.37, Stanford CHEMENG 170
 */

#include "ideal_reactor.h"
#include "rtd.h"
#include "design_equation.h"
#include "kinetics.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <assert.h>

int main(void)
{
    printf("╔══════════════════════════════════════════════════╗\n");
    printf("║  RTD Analysis — Pharmaceutical CSTR Diagnostics   ║\n");
    printf("╚══════════════════════════════════════════════════╝\n\n");

    /* Scenario: A 500 L pharmaceutical production CSTR shows unexpectedly
     * low conversion. We perform a pulse tracer test to diagnose the problem.
     *
     * Nominal parameters: V = 0.5 m³, v0 = 0.0001 m³/s (6 L/min)
     * Nominal τ = V/v0 = 5000 s ≈ 83 min
     * Reaction: first-order, k = 0.001 s⁻¹
     * Expected X (ideal CSTR) = kτ/(1+kτ) = 5/6 ≈ 0.833
     * Observed X = 0.71 (significantly lower!)
     */

    double V = 0.5;       /* m³ */
    double v0 = 0.0001;   /* m³/s */
    double tau_nom = V / v0;
    double k_rxn = 0.001; /* s⁻¹ */

    double X_ideal = cstr_conversion_first_order(k_rxn, tau_nom);
    double X_observed = 0.71;

    printf("Reactor: V = %.1f m³ (500 L), v0 = %.4e m³/s\n", V, v0);
    printf("Nominal τ = %.0f s ≈ %.1f min\n", tau_nom, tau_nom / 60.0);
    printf("Reaction: k = %.4f s⁻¹ (first-order)\n\n", k_rxn);
    printf("Expected X (ideal CSTR) = %.4f\n", X_ideal);
    printf("Observed X = %.4f ⚠️  (deficit: %.1f%%)\n\n",
           X_observed, (X_ideal - X_observed) * 100.0);

    /* ── Generate RTD data for three scenarios ── */
    int n_pts = 200;
    double t_max = tau_nom * 5.0; /* Go to 5*tau */
    double *t = malloc(n_pts * sizeof(double));
    double *e_ideal = malloc(n_pts * sizeof(double));
    double *e_dead = malloc(n_pts * sizeof(double));
    double *e_bypass = malloc(n_pts * sizeof(double));

    /* Scenario 1: Ideal CSTR */
    rtd_generate_cstr_curve(tau_nom, t_max, n_pts, t, e_ideal);

    /* Scenario 2: CSTR with 20% dead volume
     * Effective τ = 0.8 * τ_nom */
    double dead_frac = 0.20;
    double tau_eff = tau_nom * (1.0 - dead_frac);
    double *t2 = malloc(n_pts * sizeof(double));
    rtd_generate_cstr_curve(tau_eff, t_max, n_pts, t2, e_dead);

    /* Scenario 3: CSTR with 15% bypass
     * Simulated as: E(t) = (1-f)·E_CSTR(t, τ) + f·δ(t)
     * We approximate δ(t) as very narrow Gaussian at t≈0 */
    double bypass_frac = 0.15;
    double *t3 = malloc(n_pts * sizeof(double));
    for (int i = 0; i < n_pts; i++) {
        t3[i] = t[i];
        double e_cstr = rtd_cstr_e(t[i], tau_nom);
        /* Narrow peak at t≈0 */
        double e_peak = (i == 0) ? 10.0 / (t[1] - t[0]) : 0.0;
        e_bypass[i] = (1.0 - bypass_frac) * e_cstr + bypass_frac * e_peak;
    }

    /* ── Analyze each scenario ── */
    printf("══════════ RTD Diagnostic Results ══════════\n\n");

    struct {
        const char *name;
        double *e_data;
        double *t_data;
    } scenarios[] = {
        {"Ideal CSTR", e_ideal, t},
        {"20% Dead Zone", e_dead, t2},
        {"15% Bypass", e_bypass, t3}
    };

    for (int s = 0; s < 3; s++) {
        printf("─── %s ───\n", scenarios[s].name);

        double t_mean = rtd_compute_mean(scenarios[s].t_data,
                                          scenarios[s].e_data, n_pts);
        double variance = rtd_compute_variance(scenarios[s].t_data,
                                                scenarios[s].e_data,
                                                n_pts, t_mean);
        double skewness = rtd_compute_skewness(scenarios[s].t_data,
                                                scenarios[s].e_data,
                                                n_pts, t_mean, variance);
        double f_dead = rtd_dead_volume_fraction(t_mean, tau_nom);
        double f_bypass = rtd_bypass_fraction(scenarios[s].t_data,
                                               scenarios[s].e_data,
                                               n_pts, 300.0);
        double r_index = rtd_recirculation_index(scenarios[s].t_data,
                                                  scenarios[s].e_data,
                                                  n_pts);

        /* Conversion from segregated model */
        double X_seg = rtd_conversion_segregated_first_order(k_rxn,
                        scenarios[s].t_data, scenarios[s].e_data, n_pts);

        /* Tanks-in-series fit */
        double N_fit = rtd_fit_tanks_N(t_mean, variance);
        double Pe_fit = rtd_fit_peclet(variance, tau_nom);

        printf("  Mean residence time:  %.1f s (nominal: %.1f s)\n",
               t_mean, tau_nom);
        printf("  Variance:             %.1f s²\n", variance);
        printf("  Skewness:             %.3f\n", skewness);
        printf("  Dead volume fraction: %.3f\n", f_dead);
        printf("  Bypass fraction:      %.4f\n", f_bypass);
        printf("  Recirculation index:  %.4f\n", r_index);
        printf("  N (tanks-in-series):  %.2f (1=CSTR, ∞=PFR)\n", N_fit);
        printf("  Péclet number:        %.2f (0=CSTR, ∞=PFR)\n", Pe_fit);
        printf("  X (segregated model): %.4f\n", X_seg);
        printf("  X (CSTR expectancy):  %.4f\n",
               cstr_conversion_first_order(k_rxn, t_mean));
        printf("\n");
    }

    /* ── Diagnosis ── */
    printf("══════════ Diagnosis & Recommendations ══════════\n\n");

    printf("The observed X = %.2f is lower than ideal X = %.2f.\n",
           X_observed, X_ideal);

    /* Which scenario best matches the observed conversion? */
    double X_dead = rtd_conversion_segregated_first_order(k_rxn, t2, e_dead, n_pts);
    double X_bypass = rtd_conversion_segregated_first_order(k_rxn, t3, e_bypass, n_pts);

    printf("\n  Scenario comparison:\n");
    printf("    Ideal CSTR:        X = %.4f\n",
           rtd_conversion_segregated_first_order(k_rxn, t, e_ideal, n_pts));
    printf("    20%% Dead zone:     X = %.4f\n", X_dead);
    printf("    15%% Bypass:         X = %.4f\n", X_bypass);
    printf("    Observed:          X = %.4f\n\n", X_observed);

    /* Find which matches best */
    double diff_dead = fabs(X_dead - X_observed);
    double diff_bypass = fabs(X_bypass - X_observed);
    double diff_ideal = fabs(X_ideal - X_observed);

    if (diff_dead < diff_bypass && diff_dead < diff_ideal) {
        printf("  ✅ Most likely cause: DEAD ZONE (~%.0f%% stagnant volume)\n",
               dead_frac * 100.0);
        printf("     Recommendation: Improve agitation, check baffle design.\n");
    } else if (diff_bypass < diff_dead && diff_bypass < diff_ideal) {
        printf("  ✅ Most likely cause: BYPASSING (~%.0f%% short-circuiting)\n",
               bypass_frac * 100.0);
        printf("     Recommendation: Check inlet/outlet placement, add baffles.\n");
    } else {
        printf("  ✅ Most likely: OTHER non-ideality (check kinetics, T, mixing)\n");
    }

    /* ── Tanks-in-series visualization ── */
    printf("\n══════════ Tanks-in-Series Model Fit ══════════\n\n");

    /* Generate E(t) for N=1, 3, 5, 10 to show the transition CSTR→PFR */
    printf("N=1 (CSTR) → N→∞ (PFR):  E(t) peak shifts from t=0 to t=τ\n");
    printf("  ┌───────┬──────────┬──────────┬──────────┐\n");
    printf("  │   N   │  t_peak  │  E(tau)  │  σ²/τ²   │\n");
    printf("  ├───────┼──────────┼──────────┼──────────┤\n");

    int N_vals[] = {1, 2, 3, 5, 10, 50};
    for (int i = 0; i < 6; i++) {
        int Ni = N_vals[i];
        double e_tau = rtd_tanks_in_series_e(tau_nom, tau_nom, Ni);
        double var_ratio = 1.0 / (double)Ni;
        double t_peak = (Ni == 1) ? 0.0 : tau_nom * (double)(Ni - 1) / (double)Ni;
        printf("  │  %3d  │ %8.1f │ %8.5f │ %8.4f │\n",
               Ni, t_peak, e_tau, var_ratio);
    }
    printf("  └───────┴──────────┴──────────┴──────────┘\n\n");

    /* ── Conversion bounds ── */
    printf("══════════ Micromixing Bounds (Zwietering) ══════════\n\n");

    double N_effective = rtd_fit_tanks_N(
        rtd_compute_mean(t3, e_bypass, n_pts),
        rtd_compute_variance(t3, e_bypass, n_pts, tau_nom));
    if (N_effective < 1.0) N_effective = 1.0;

    double X_seg = rtd_conversion_segregated_first_order(k_rxn, t3, e_bypass, n_pts);
    double X_mm = rtd_conversion_max_mixed_first_order(k_rxn, tau_nom, N_effective);

    printf("For the 15%% bypass scenario:\n");
    printf("  Complete segregation X = %.4f\n", X_seg);
    printf("  Maximum mixedness  X = %.4f\n", X_mm);
    printf("  (Actual conversion is between these bounds)\n\n");

    /* Cleanup */
    free(t); free(e_ideal); free(e_dead); free(e_bypass);
    free(t2); free(t3);

    printf("═══════════════════════════════════════════\n");
    printf("  RTD analysis complete.\n");
    printf("  RTD is a powerful diagnostic for:\n");
    printf("  • Dead zones (t_mean < τ)\n");
    printf("  • Bypassing (early peak in E(t))\n");
    printf("  • Recirculation (secondary peaks)\n");
    printf("═══════════════════════════════════════════\n");

    return 0;
}
