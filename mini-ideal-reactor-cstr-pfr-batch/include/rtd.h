/**
 * @file rtd.h
 * @brief Residence Time Distribution (RTD) theory for ideal and non-ideal reactors
 *
 * Reference: Levenspiel (1999), Ch. 11-13 — Non-ideal flow
 *            Fogler (2016), Ch. 16 — Residence time distributions
 *            Danckwerts (1953), "Continuous flow systems", Chem. Eng. Sci.
 *
 * L1 Definitions: RTD function E(t), cumulative F(t), washout W(t), intensity
 * L2 Core Concepts: Macro-mixing, micro-mixing, segregation, earliness of mixing
 * L3 Engineering Quantities: Mean residence time, variance, skewness
 * L4 Conservation Laws: Tracer mass balance → E(t) measurement
 * L5 Engineering Methods: Pulse/step input experiments, RTD deconvolution
 * L6 Engineering Problems: Diagnosing dead zones, bypassing, recirculation from RTD
 *
 * Course mapping:
 *   MIT 10.37 — RTD and non-ideal reactors
 *   Stanford CHEMENG 170 — Residence time distribution
 *   Berkeley CHM ENG 150A — Non-ideal flow characterization
 *   ETH 151-0103 — Residence time analysis
 *   Cambridge 4M12 — Tracer methods
 */

#ifndef RTD_H
#define RTD_H

#include <stddef.h>

/* ==========================================================================
 * L1: RTD Core Definitions
 * ========================================================================== */

/**
 * @brief Residence Time Distribution (RTD) curve descriptor
 *
 * E(t) dt = fraction of fluid leaving the reactor with residence time
 *           between t and t + dt.
 *
 * Properties:
 *   ∫_0^∞ E(t) dt = 1           (normalization)
 *   ∫_0^∞ t * E(t) dt = t_m     (mean residence time)
 *   ∫_0^∞ (t-t_m)² E(t) dt = σ² (variance)
 */
typedef struct {
    double *time;           /**< t array [s], length n_points */
    double *e_value;        /**< E(t) array [1/s], length n_points */
    int n_points;           /**< Number of data points */
    double mean;            /**< t_m = mean residence time [s] */
    double variance;        /**< σ² [s²] */
    double skewness;        /**< γ₁ = μ₃/σ³, asymmetry measure */
    double tau_nominal;     /**< τ = V/v0 nominal space time [s] */
    double holdback;        /**< H = fraction of fluid staying < mean */
    double segregation;     /**< S = segregation intensity */
} RTDCurve;

/* ==========================================================================
 * L1: Ideal RTD Functions
 * ========================================================================== */

/**
 * @brief E(t) for an ideal CSTR
 *
 * E(t) = (1/τ) * exp(-t/τ)
 *
 * Mean residence time = τ, variance = τ²
 * Maximum at t=0 (highest probability of immediate exit — perfect mixing).
 */
double rtd_cstr_e(double t, double tau);

/**
 * @brief F(t) cumulative distribution for ideal CSTR
 *
 * F(t) = ∫_0^t E(t') dt' = 1 - exp(-t/τ)
 *
 * F(t) = fraction of effluent that has spent time ≤ t in the reactor.
 */
double rtd_cstr_F(double t, double tau);

/**
 * @brief E(t) for an ideal PFR
 *
 * E(t) = δ(t - τ)   (Dirac delta)
 *
 * All fluid elements spend exactly τ seconds in the reactor.
 * For numerical purposes, returns Gaussian approximation with very small σ.
 */
double rtd_pfr_e(double t, double tau, double sigma_approx);

/**
 * @brief E(t) for laminar flow in a circular tube
 *
 * E(t) = 0              for t < τ/2
 *        τ²/(2*t³)      for t ≥ τ/2
 *
 * Mean = τ (space time), but RTD is very broad due to parabolic velocity profile.
 */
double rtd_laminar_flow_e(double t, double tau);

/**
 * @brief F(t) for laminar flow
 */
double rtd_laminar_flow_F(double t, double tau);

/* ==========================================================================
 * L2: Core RTD Concepts — Moments and statistics
 * ========================================================================== */

/**
 * @brief Compute the mean residence time from discrete E(t) data
 *
 * t_m = ∫_0^∞ t * E(t) dt ≈ Σ t_i * E_i * Δt_i
 *
 * For evenly-spaced data, uses trapezoidal integration.
 *
 * @param time      Time array [s], length n
 * @param e_val     E(t) array [1/s], length n
 * @param n         Number of points
 * @return          t_m [s]
 *
 * Complexity: O(n)
 */
double rtd_compute_mean(const double *time, const double *e_val, int n);

/**
 * @brief Compute the variance of RTD
 *
 * σ² = ∫_0^∞ (t - t_m)² * E(t) dt
 */
double rtd_compute_variance(const double *time, const double *e_val,
                             int n, double mean);

/**
 * @brief Compute skewness of RTD
 *
 * γ₁ = (1/σ³) * ∫_0^∞ (t - t_m)³ * E(t) dt
 *
 * Positive skewness → long tail (stagnant zones).
 * Negative skewness → rare (bypassing).
 */
double rtd_compute_skewness(const double *time, const double *e_val,
                             int n, double mean, double variance);

/**
 * @brief Compute the n-th moment of RTD about the origin
 *
 * μ_n = ∫_0^∞ t^n * E(t) dt
 */
double rtd_moment_about_origin(const double *time, const double *e_val,
                                int n_points, int order);

/* ==========================================================================
 * L5: RTD Model Fitting
 * ========================================================================== */

/**
 * @brief Generate CSTR RTD curve into allocated arrays
 *
 * Fills time[] and e_val[] arrays with evenly-spaced RTD data.
 */
void rtd_generate_cstr_curve(double tau, double t_max, int n_points,
                              double *time, double *e_val);

/**
 * @brief Tanks-in-series model E(t) for N equal-sized CSTRs
 *
 * E(t) = t^{N-1} / ((N-1)! * (τ/N)^N) * exp(-N*t/τ)
 *
 * As N → ∞, approaches PFR behavior.
 * As N = 1, single CSTR behavior.
 *
 * @param t       Time [s]
 * @param tau     Total space time [s]
 * @param N       Number of tanks in series (≥ 1)
 * @return        E(t) [1/s]
 *
 * Theorem: Tanks-in-series model bridges CSTR (N=1) and PFR (N→∞) behavior.
 */
double rtd_tanks_in_series_e(double t, double tau, int N);

/**
 * @brief Generate tanks-in-series RTD curve
 */
void rtd_generate_tanks_series_curve(double tau, int N, double t_max,
                                      int n_points, double *time, double *e_val);

/**
 * @brief Axial dispersion model E(t) — open-open boundary conditions
 *
 * E(θ) = (1/(2*sqrt(π*θ/Pe))) * exp[-(1-θ)²*Pe/(4*θ)]
 *
 * where θ = t/τ, Pe = uL/D (Peclet number)
 *
 * @param t       Time [s]
 * @param tau     Space time [s]
 * @param Pe      Peclet number (Pe → ∞: PFR, Pe → 0: CSTR)
 * @return        E(t) [1/s]
 */
double rtd_dispersion_model_e(double t, double tau, double Pe);

/**
 * @brief Fit N in tanks-in-series model from variance
 *
 * N = t_m² / σ²
 */
double rtd_fit_tanks_N(double mean, double variance);

/**
 * @brief Fit Peclet number from variance
 *
 * σ_θ² = σ²/τ² = 2/Pe - 2/Pe²*(1-exp(-Pe))  (closed-closed)
 * Simplified for large Pe: Pe ≈ 2/σ_θ²
 */
double rtd_fit_peclet(double variance, double tau);

/* ==========================================================================
 * L6: Engineering Problems — RTD Diagnostics
 * ========================================================================== */

/**
 * @brief Dead volume fraction from RTD
 *
 * f_dead = 1 - t_m / τ
 *
 * If t_m < τ, a fraction of the reactor volume is stagnant (dead zone).
 */
double rtd_dead_volume_fraction(double mean_residence_time, double nominal_tau);

/**
 * @brief Bypass fraction detection
 *
 * Early peak in E(t) near t=0 suggests bypassing.
 * f_bypass = fraction of tracer exiting before t < t_threshold.
 *
 * @param time, e_val   RTD data
 * @param n             Number of points
 * @param t_threshold   Time threshold for bypass [s]
 * @return              Estimated bypass fraction
 */
double rtd_bypass_fraction(const double *time, const double *e_val, int n,
                            double t_threshold);

/**
 * @brief Detect recirculation from RTD tail oscillations
 *
 * Returns a metric > 0 if secondary peaks (recirculation) are detected.
 */
double rtd_recirculation_index(const double *time, const double *e_val, int n);

/**
 * @brief Conversion from RTD for first-order reaction (segregation model)
 *
 * X_bar = ∫_0^∞ X(t) * E(t) dt
 *
 * where X(t) = 1 - exp(-k*t) for first-order batch reaction.
 * This gives the conversion for a completely segregated flow.
 *
 * @param k          Rate constant [1/s]
 * @param time       Time array [s]
 * @param e_val      E(t) array [1/s]
 * @param n          Number of points
 * @return           Conversion X (0 to 1)
 *
 * Theorem: Maximum mixedness and complete segregation give bounds on
 *          conversion for any micromixing state (Zwietering, 1959).
 */
double rtd_conversion_segregated_first_order(double k, const double *time,
                                              const double *e_val, int n);

/**
 * @brief Maximum mixedness conversion for first-order reaction
 *
 * X_mm = 1 - 1/(1 + k*τ + (k*τ)²/N)   (for tanks-in-series N)
 *
 * For single CSTR (N=1): X = k*τ/(1+k*τ)
 */
double rtd_conversion_max_mixed_first_order(double k, double tau, double N_tanks);

#endif /* RTD_H */
