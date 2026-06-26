/**
 * @file rtd_analysis.h
 * @brief RTD moment analysis, model fitting, deconvolution, and comparison
 *
 * Advanced analysis methods for RTD data including:
 *   - Moment-based parameter estimation
 *   - Nonlinear model fitting (tanks-in-series, dispersion)
 *   - Deconvolution of outlet signals
 *   - RTD comparison metrics
 *   - Age distribution analysis
 *
 * Knowledge coverage: L5 Engineering Methods, L6 Engineering Problems
 */

#ifndef RTD_ANALYSIS_H
#define RTD_ANALYSIS_H

#include "rtd_core.h"
#include "rtd_models.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L5: Parameter Estimation from RTD Data
 * ------------------------------------------------------------------------- */

/**
 * @brief Estimate tanks-in-series N from RTD variance (method of moments)
 *
 * For the tanks-in-series model: σ²_θ = 1/N
 * Therefore: N = τ²/σ² = 1/σ²_θ
 *
 * @param curve Normalized RTD curve
 * @return Estimated number of tanks N
 *
 * Complexity: O(1) after variance computed
 */
double rtd_estimate_n_tanks_from_variance(const RtdCurve *curve);

/**
 * @brief Estimate Peclet number from RTD variance (method of moments)
 *
 * Open-open boundaries: σ²_θ = 2/Pe + 8/Pe²
 * Closed-closed boundaries: σ²_θ = 2/Pe - (2/Pe²)(1-exp(-Pe))
 *
 * Solved iteratively from computed σ²_θ.
 *
 * @param curve Normalized RTD curve
 * @param boundary_type 0=open-open, 1=closed-closed
 * @return Estimated Peclet number Pe
 *
 * Complexity: O(iterations) ~ O(20) Newton-Raphson steps
 */
double rtd_estimate_peclet_from_variance(const RtdCurve *curve, int boundary_type);

/**
 * @brief Fit tanks-in-series model to experimental RTD (least squares)
 *
 * Minimizes Σ (E_exp(t_i) - E_model(t_i|N))² over N.
 * Uses the Gamma-distribution model for real N.
 *
 * @param curve Experimental RTD curve (normalized)
 * @param n_search_start Initial guess for N
 * @return Best-fit number of tanks N
 *
 * Algorithm: Golden-section search over N ∈ [0.5, 50]
 * Complexity: O(n_points × log(1/ε))
 */
double rtd_fit_tanks_in_series(const RtdCurve *curve, double n_search_start);

/**
 * @brief Fit axial dispersion model to experimental RTD
 *
 * Minimizes squared error between experimental and model E(θ):
 * min_{Pe} Σ (E_exp(θ_i) - E_model(θ_i|Pe))²
 *
 * @param curve Experimental RTD curve (normalized)
 * @param boundary_type 0=open-open, 1=closed-closed
 * @param pe_init Initial guess for Peclet number
 * @return Best-fit Peclet number
 *
 * Algorithm: Golden-section search over Pe ∈ [0.1, 200]
 * Complexity: O(n_points × log(1/ε))
 */
double rtd_fit_dispersion(const RtdCurve *curve, int boundary_type, double pe_init);

/**
 * @brief Compute goodness-of-fit metrics between experimental and model RTD
 *
 * Returns R² (coefficient of determination):
 * R² = 1 - Σ(E_exp - E_model)² / Σ(E_exp - E_mean)²
 *
 * Also computes RMSE (root mean square error).
 *
 * @param curve_exp Experimental RTD
 * @param curve_model Model RTD
 * @param r_squared Output: R² value
 * @param rmse Output: RMSE value [1/s]
 *
 * Complexity: O(n) — requires matching time points
 */
void rtd_goodness_of_fit(const RtdCurve *curve_exp, const RtdCurve *curve_model,
                          double *r_squared, double *rmse);

/* ---------------------------------------------------------------------------
 * L5: Deconvolution Methods — Extracting E(t) from non-ideal inputs
 * ------------------------------------------------------------------------- */

/**
 * @brief Deconvolve outlet signal to get RTD (known inlet and outlet)
 *
 * Given C_in(t) and C_out(t), finds E(t) such that:
 * C_out(t) = ∫₀ᵗ C_in(t-τ) E(τ) dτ
 *
 * Uses Fourier domain deconvolution with Wiener filtering for
 * noise regularization.
 *
 * @param tin Input time points [s]
 * @param cin Input concentrations [mol/m³]
 * @param n_in Number of input points
 * @param tout Output time points [s]
 * @param cout Output concentrations [mol/m³]
 * @param n_out Number of output points
 * @param regularization Regularization parameter (>0, typical ~0.01)
 * @return Deconvolved RTD curve
 *
 * Theorem: In the Laplace domain, Ê(s) = Ĉ_out(s)/Ĉ_in(s)
 * In frequency domain, deconvolution amplifies noise → regularization needed.
 *
 * Complexity: O(N log N) via FFT
 */
RtdCurve rtd_deconvolve_fourier(const double *tin, const double *cin, size_t n_in,
                                 const double *tout, const double *cout, size_t n_out,
                                 double regularization);

/**
 * @brief Deconvolve using parametric method (assume model, fit parameters)
 *
 * Fits a known RTD model (tanks-in-series or dispersion) to deconvolve
 * without noise amplification issues.
 *
 * @param tin Input time points [s]
 * @param cin Input concentrations [mol/m³]
 * @param n_in Number of input points
 * @param tout Output time points [s]
 * @param cout Output concentrations [mol/m³]
 * @param n_out Number of output points
 * @param model_type 0=tanks-in-series, 1=dispersion-open, 2=dispersion-closed
 * @return Best-fit RTD curve from the chosen model
 *
 * Complexity: O(n_in × n_out × iterations)
 */
RtdCurve rtd_deconvolve_parametric(const double *tin, const double *cin, size_t n_in,
                                    const double *tout, const double *cout, size_t n_out,
                                    int model_type);

/* ---------------------------------------------------------------------------
 * L5: RTD Comparison Metrics
 * ------------------------------------------------------------------------- */

/**
 * @brief Compute Kullback-Leibler divergence between two RTDs
 *
 * D_KL(E1 || E2) = ∫₀∞ E1(t) log(E1(t)/E2(t)) dt
 *
 * Measures information lost when E2 approximates E1.
 *
 * @param curve1 Reference RTD (must be normalized)
 * @param curve2 Approximating RTD (must be normalized)
 * @return KL divergence [nats] (≥0, 0 only if E1=E2)
 *
 * Complexity: O(n)
 */
double rtd_kl_divergence(const RtdCurve *curve1, const RtdCurve *curve2);

/**
 * @brief Compute Jensen-Shannon distance (symmetrized KL divergence)
 *
 * JSD = 0.5 * D_KL(E1||M) + 0.5 * D_KL(E2||M)
 * where M = 0.5*(E1+E2)
 *
 * Bounded in [0, 1] for visualization.
 *
 * @param curve1 First RTD
 * @param curve2 Second RTD
 * @return J-S distance (0 to ~1)
 *
 * Complexity: O(n)
 */
double rtd_js_distance(const RtdCurve *curve1, const RtdCurve *curve2);

/**
 * @brief Compute the overlap index between two RTDs
 *
 * Overlap = ∫₀∞ min(E1(t), E2(t)) dt
 *
 * Overlap = 1 → identical; Overlap = 0 → completely separated
 *
 * @param curve1 First RTD
 * @param curve2 Second RTD
 * @return Overlap index [0, 1]
 *
 * Complexity: O(n)
 */
double rtd_overlap_index(const RtdCurve *curve1, const RtdCurve *curve2);

/* ---------------------------------------------------------------------------
 * L6: Engineering Problem — Reactor Performance from RTD
 * ------------------------------------------------------------------------- */

/**
 * @brief Predict conversion for complex kinetics using RTD + segregation model
 *
 * For arbitrary kinetics expressed as batch conversion function X_batch(t),
 * the segregated flow conversion is:
 *
 * X_seg = ∫₀∞ X_batch(t) E(t) dt
 *
 * @param curve Reactor RTD (normalized)
 * @param batch_conversion Array of batch conversion values at each RTD time
 * @param n_points Number of points (must match RTD)
 * @return Predicted conversion [-]
 *
 * Complexity: O(n)
 */
double rtd_conversion_from_batch_data(const RtdCurve *curve,
                                       const double *batch_conversion, size_t n_points);

/**
 * @brief Compute residence time needed for specified conversion
 *
 * Given a target conversion and RTD shape, find the required τ
 * for a first-order reaction by solving iteratively.
 *
 * @param target_conversion Desired conversion [-]
 * @param k First-order rate constant [1/s]
 * @param n_tanks Tanks-in-series parameter (1=cstr, large=PFR)
 * @return Required τ [s]
 *
 * Complexity: O(iterations × n_points)
 */
double rtd_design_for_conversion(double target_conversion, double k,
                                  double n_tanks);

/**
 * @brief Compute yield for series reactions A→B→C from RTD
 *
 * For A →ᵏ¹ B →ᵏ² C (both first-order), the yield of B is:
 * Y_B(t) = [k1/(k2-k1)] [exp(-k1·t) - exp(-k2·t)]
 *
 * Segregated flow yield: Y_B = ∫₀∞ Y_B(t) E(t) dt
 *
 * @param curve Reactor RTD (normalized)
 * @param k1 Rate constant A→B [1/s]
 * @param k2 Rate constant B→C [1/s]
 * @return Predicted yield of B [-]
 *
 * Complexity: O(n)
 */
double rtd_yield_series_reaction(const RtdCurve *curve, double k1, double k2);

/**
 * @brief Compute the RTD of two reactors in series via convolution
 *
 * E_series(t) = ∫₀ᵗ E1(τ) E2(t-τ) dτ = E1 * E2
 *
 * The RTD of series reactors is the convolution of individual RTDs.
 *
 * @param curve1 First reactor RTD
 * @param curve2 Second reactor RTD
 * @param n_out Number of output points
 * @return Combined RTD curve
 *
 * Theorem: RTD of series = convolution of individual RTDs
 * (MacMullin & Weber, 1935)
 *
 * Complexity: O(n1 × n2)
 */
RtdCurve rtd_series_convolution(const RtdCurve *curve1, const RtdCurve *curve2,
                                 size_t n_out);

/**
 * @brief Compute the RTD of two reactors in parallel
 *
 * For parallel reactors with flow split f:(1-f):
 * E_parallel(t) = f · E1(t) + (1-f) · E2(t)
 *
 * @param curve1 First reactor RTD
 * @param curve2 Second reactor RTD
 * @param fraction Flow fraction to reactor 1 [0,1]
 * @return Combined RTD (weighted average)
 *
 * Complexity: O(n)
 */
RtdCurve rtd_parallel_combination(const RtdCurve *curve1, const RtdCurve *curve2,
                                   double fraction);

/**
 * @brief Compute outlet age distribution for recycle loop
 *
 * For a reactor with recycle ratio R:
 * E_R(t) = (1-R) Σ_{k=1}∞ R^(k-1) E(t)^{*k}
 *
 * where E(t)^{*k} is the k-fold convolution.
 *
 * @param curve Single-pass RTD
 * @param recycle_ratio R = Q_r/Q [0, 1)
 * @param max_passes Maximum number of recycle passes to consider
 * @param n_out Number of output points
 * @return RTD with recycle
 *
 * Complexity: O(max_passes × n²)
 */
RtdCurve rtd_recycle_convolution(const RtdCurve *curve, double recycle_ratio,
                                  int max_passes, size_t n_out);

#ifdef __cplusplus
}
#endif

#endif /* RTD_ANALYSIS_H */
