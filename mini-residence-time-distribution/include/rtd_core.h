/**
 * @file rtd_core.h
 * @brief Core Residence Time Distribution (RTD) data structures and fundamental functions
 *
 * Residence Time Distribution theory (Danckwerts, 1953) describes the time
 * that fluid elements spend inside a chemical reactor. The RTD is a
 * probability density function E(t) that characterizes macromixing.
 *
 * Key references:
 *   - Danckwerts, P.V. (1953) "Continuous flow systems"
 *   - Levenspiel, O. (1999) "Chemical Reaction Engineering", 3rd ed., Ch.11-16
 *   - Nauman, E.B. (2008) "Residence Time Theory", IEC Research
 *
 * Knowledge coverage: L1 Definitions, L2 Core Concepts
 */

#ifndef RTD_CORE_H
#define RTD_CORE_H

#include <stddef.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L1: Core Data Structures — RTD fundamental types
 * ------------------------------------------------------------------------- */

/**
 * @brief Discrete RTD measurement point from tracer experiment
 *
 * Each point represents the tracer concentration at a specific sampling time.
 */
typedef struct {
    double time;            /**< Sampling time [s] */
    double e_value;         /**< E(t) = exit age distribution [1/s] */
    double f_value;         /**< F(t) = cumulative distribution [-] */
    double concentration;   /**< Tracer concentration [mol/m^3] */
} RtdPoint;

/**
 * @brief Complete RTD curve from experimental or model data
 *
 * Contains the full discretized E(t) and F(t) curves along with
 * computed moments and derived quantities.
 */
typedef struct {
    RtdPoint *points;       /**< Array of RTD data points */
    size_t n_points;        /**< Number of data points */
    double tau;             /**< Mean residence time = V/Q [s] */
    double variance;        /**< Variance of the distribution [s^2] */
    double skewness;        /**< Third moment (normalized) [-] */
    double space_time;      /**< Space time = V/Q_0 [s] */
    double total_mass;      /**< Total tracer recovered [mol] */
    int is_normalized;      /**< Flag: E(t) integrates to 1.0 */
} RtdCurve;

/**
 * @brief Dimensionless RTD using normalized time θ = t/τ
 *
 * Dimensionless form removes scale dependency and allows
 * comparison between reactors of different sizes.
 */
typedef struct {
    double *theta;          /**< Normalized time θ = t/τ [-] */
    double *e_theta;        /**< E(θ) = τ·E(t) [-] */
    double *f_theta;        /**< F(θ) = F(t) [-] */
    size_t n_points;        /**< Number of points */
    double variance_theta;  /**< Dimensionless variance σ²_θ [-] */
} RtdDimensionless;

/**
 * @brief Statistical moments of the RTD
 *
 * Moments characterize the shape of the RTD. The k-th moment about
 * the origin is μ_k = ∫₀∞ t^k E(t) dt.
 */
typedef struct {
    double mu0;             /**< Zeroth moment (should = 1 for normalized) */
    double mu1;             /**< First moment = mean residence time [s] */
    double mu2;             /**< Second moment [s^2] */
    double mu3;             /**< Third moment [s^3] */
    double mu4;             /**< Fourth moment [s^4] */
    double sigma2;          /**< Centered variance = μ2 - μ1² [s^2] */
    double skew;            /**< Skewness = (μ3 - 3μ1σ² - μ1³)/σ³ [-] */
    double kurtosis;        /**< Excess kurtosis [-] */
} RtdMoments;

/**
 * @brief Internal age distribution I(t) and derived concepts
 *
 * I(t)dt = fraction of fluid inside the reactor with age between t and t+dt.
 * Related to E(t) by: I(t) = (1/τ)[1 - F(t)]
 * The intensity function λ(t) = E(t)/[1-F(t)] gives the escape probability.
 */
typedef struct {
    double *age;            /**< Age values [s] */
    double *i_value;        /**< Internal age distribution I(t) [1/s] */
    double *lambda_value;   /**< Intensity function λ(t) [1/s] */
    double *cumulative_i;   /**< Cumulative I(t) [-] */
    size_t n_points;
} RtdInternalAge;

/* ---------------------------------------------------------------------------
 * L2: Core Functions — RTD construction, normalization, and operators
 * ------------------------------------------------------------------------- */

/**
 * @brief Create an RTD curve from time-value pairs
 *
 * @param times Array of time values [s], length n
 * @param e_values Array of E(t) values [1/s], length n
 * @param n Number of points
 * @return Fully populated RtdCurve with computed tau, variance, moments
 *
 * Algorithm: Trapezoidal integration for normalization and moments.
 * Complexity: O(n)
 */
RtdCurve rtd_curve_create(const double *times, const double *e_values, size_t n);

/**
 * @brief Free memory associated with an RTD curve
 * @param curve Pointer to curve to free
 *
 * Complexity: O(1)
 */
void rtd_curve_free(RtdCurve *curve);

/**
 * @brief Normalize an RTD curve so that ∫₀∞ E(t) dt = 1.0
 *
 * @param curve RTD curve to normalize (modified in place)
 * @return The normalization factor applied
 *
 * E_normalized(t) = E_raw(t) / ∫₀∞ E_raw(t) dt
 */
double rtd_normalize(RtdCurve *curve);

/**
 * @brief Compute the cumulative distribution F(t) from E(t)
 *
 * F(t) = ∫₀ᵗ E(t') dt'
 * Computed via cumulative trapezoidal rule.
 *
 * @param curve RTD curve with E(t) populated (F(t) filled in place)
 *
 * Complexity: O(n)
 */
void rtd_compute_f_cumulative(RtdCurve *curve);

/**
 * @brief Convert RTD to dimensionless form E(θ) where θ = t/τ
 *
 * E(θ) = τ · E(t)
 * This transformation reveals the shape independently of scale.
 *
 * @param curve Source RTD curve (must have tau computed)
 * @return Dimensionless RTD representation
 *
 * Complexity: O(n)
 */
RtdDimensionless rtd_to_dimensionless(const RtdCurve *curve);

/**
 * @brief Free memory for dimensionless RTD
 * @param rd Pointer to dimensionless RTD
 */
void rtd_dimensionless_free(RtdDimensionless *rd);

/**
 * @brief Compute all statistical moments from an E(t) curve
 *
 * μ_k = ∫₀∞ t^k E(t) dt  for k = 0,1,2,3,4
 * Uses trapezoidal integration.
 *
 * @param curve Source RTD curve (must be normalized)
 * @return RtdMoments structure with all computed moments
 *
 * Theorem: For normalized E(t), μ₀ = 1, μ₁ = τ
 *
 * Complexity: O(n)
 */
RtdMoments rtd_compute_moments(const RtdCurve *curve);

/**
 * @brief Compute mean residence time directly from data
 *
 * τ = ∫₀∞ t E(t) dt / ∫₀∞ E(t) dt
 *
 * @param times Time values [s]
 * @param e_values E(t) values [1/s]
 * @param n Number of points
 * @return Mean residence time [s]
 *
 * Complexity: O(n)
 */
double rtd_mean_residence_time(const double *times, const double *e_values, size_t n);

/**
 * @brief Compute RTD variance: σ² = ∫₀∞ (t-τ)² E(t) dt
 *
 * Dimensionless variance σ²_θ = σ²/τ² characterizes mixing:
 *   - σ²_θ = 0 → Perfect plug flow
 *   - σ²_θ = 1 → Perfect mixed flow (CSTR)
 *   - 0 < σ²_θ < 1 → Intermediate mixing
 *
 * @param curve Normalized RTD curve
 * @return Variance [s²]
 *
 * Complexity: O(n)
 */
double rtd_variance(const RtdCurve *curve);

/**
 * @brief Compute the internal age distribution I(t)
 *
 * I(t) = [1 - F(t)] / τ
 * This is the fraction of fluid of age t inside the reactor.
 *
 * @param curve RTD curve with F(t) computed
 * @return Internal age distribution
 *
 * Theorem (Danckwerts): E(t) = -τ · dI/dt
 *
 * Complexity: O(n)
 */
RtdInternalAge rtd_internal_age_distribution(const RtdCurve *curve);

/**
 * @brief Free internal age distribution memory
 * @param ia Pointer to internal age distribution
 */
void rtd_internal_age_free(RtdInternalAge *ia);

/**
 * @brief Compute intensity function (escape probability per unit time)
 *
 * λ(t) = E(t) / [1 - F(t)]
 * Hazard rate interpretation: probability of exit in [t, t+dt)
 * given the element has been in the reactor for time t.
 *
 * For ideal CSTR: λ(t) = 1/τ (constant)
 * For ideal PFR: λ(t) = 0 for t < τ, ∞ at t = τ
 *
 * @param curve RTD curve with both E(t) and F(t)
 * @return Array of λ(t) values, caller must free with free()
 *
 * Complexity: O(n)
 */
double* rtd_intensity_function(const RtdCurve *curve);

/**
 * @brief Evaluate E(t) at arbitrary time using linear interpolation
 *
 * @param curve RTD curve
 * @param t Time to evaluate at [s]
 * @return E(t) value, 0.0 if out of range
 *
 * Complexity: O(log n) with binary search, O(n) linear fallback
 */
double rtd_evaluate_E(const RtdCurve *curve, double t);

/**
 * @brief Evaluate F(t) at arbitrary time using linear interpolation
 *
 * @param curve RTD curve with F(t) populated
 * @param t Time to evaluate at [s]
 * @return F(t) value, extrapolated to [0,1] bounds
 *
 * Complexity: O(log n)
 */
double rtd_evaluate_F(const RtdCurve *curve, double t);

/**
 * @brief Compute the fraction of fluid with residence time in [t1, t2]
 *
 * fraction = F(t2) - F(t1) = ∫_{t1}^{t2} E(t) dt
 *
 * @param curve RTD curve
 * @param t1 Lower bound [s]
 * @param t2 Upper bound [s]
 * @return Fraction of fluid in interval [0, 1]
 */
double rtd_fraction_in_interval(const RtdCurve *curve, double t1, double t2);

/**
 * @brief Find the modal (most probable) residence time
 *
 * @param curve RTD curve
 * @return Time at which E(t) is maximum [s]
 *
 * Complexity: O(n)
 */
double rtd_modal_time(const RtdCurve *curve);

/**
 * @brief Compute median residence time (t at which F(t) = 0.5)
 *
 * @param curve RTD curve with F(t) computed
 * @return Median residence time [s]
 *
 * Complexity: O(n) linear, O(log n) with binary search
 */
double rtd_median_time(const RtdCurve *curve);

/**
 * @brief Compute the washout function W(t) = 1 - F(t)
 *
 * W(t) is the fraction of tracer remaining in the reactor at time t
 * after a step-down tracer experiment.
 *
 * @param curve RTD curve with F(t) computed
 * @return Array of W(t) values, caller must free
 *
 * Complexity: O(n)
 */
double* rtd_washout_function(const RtdCurve *curve);

/**
 * @brief Validate RTD data integrity
 *
 * Checks: non-negative times, non-negative E(t), monotonically
 * increasing time, sufficient points, reasonable tau.
 *
 * @param curve RTD curve to validate
 * @return 0 if valid, error code otherwise: 1=null, 2=negative_time,
 *         3=negative_E, 4=non_monotonic, 5=too_few_points
 */
int rtd_validate(const RtdCurve *curve);

#ifdef __cplusplus
}
#endif

#endif /* RTD_CORE_H */
