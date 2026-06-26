/**
 * @file rtd_applications.h
 * @brief Application-specific RTD analysis for industrial processes
 *
 * RTD is applied across industries for:
 *   - Pharmaceutical continuous manufacturing (FDA PAT initiative)
 *   - Wastewater treatment plant design
 *   - Polymerization reactor optimization
 *   - Food processing (aseptic processing, pasteurization)
 *   - Chemical reactor troubleshooting and debottlenecking
 *
 * Knowledge coverage: L7 Applications, L8 Advanced Methods
 *
 * References:
 *   - FDA Guidance for Industry: PAT (2004)
 *   - Metcalf & Eddy (2014) "Wastewater Engineering", 5th ed.
 *   - Todd (2005) "Pharmaceutical Engineering"
 */

#ifndef RTD_APPLICATIONS_H
#define RTD_APPLICATIONS_H

#include "rtd_core.h"
#include "rtd_models.h"
#include "rtd_analysis.h"
#include "rtd_networks.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L7: Application — Pharmaceutical Continuous Manufacturing
 * ------------------------------------------------------------------------- */

/**
 * @brief Pharmaceutical RTD quality metrics
 *
 * RTD is critical in continuous pharmaceutical manufacturing for:
 *   - Blend uniformity assurance
 *   - Residence time control (FDA requires < 6σ residence time)
 *   - Traceability of raw materials to products
 */
typedef struct {
    double mean_residence_time;     /**< τ [min] */
    double min_residence_time;      /**< t_min (first appearance) [min] */
    double max_residence_time;      /**< t_99 (99% washout) [min] */
    double spread_ratio;            /**< t_99/t_min — uniformity indicator */
    double dimensionless_variance;  /**< σ²_θ */
    double segregation_index;       /**< I_s = σ²_θ (macromixing metric) */
    int fda_compliant;              /**< Passes PAT residence time guidance */
} PharmaRtdMetrics;

/**
 * @brief Compute pharmaceutical RTD quality metrics
 *
 * FDA PAT guidance: t_99/t_min < 6 for adequate mixing in
 * continuous direct compression (CDC) lines.
 *
 * @param curve Normalized RTD curve
 * @return PharmaRtdMetrics with computed quality indicators
 *
 * Complexity: O(n)
 */
PharmaRtdMetrics rtd_pharma_quality_metrics(const RtdCurve *curve);

/**
 * @brief Compute the disturbance propagation time through a pharmaceutical line
 *
 * Given an RTD, compute how long a disturbance at the inlet takes
 * to propagate to the outlet at a given threshold fraction.
 *
 * @param curve RTD of the manufacturing line
 * @param threshold_fraction Fraction of disturbance detectable [0,1]
 * @return Arrival time of disturbance front [s]
 *
 * Complexity: O(n)
 */
double rtd_disturbance_arrival_time(const RtdCurve *curve, double threshold_fraction);

/**
 * @brief Compute the material traceability window
 *
 * The time window during which outlet material can be traced
 * back to a specific inlet time interval, given the RTD.
 *
 * @param curve RTD of the process
 * @param inlet_time_start Start of inlet interval [s]
 * @param inlet_time_end End of inlet interval [s]
 * @param confidence_level Confidence level (e.g., 0.95)
 * @param outlet_start Output: outlet window start [s]
 * @param outlet_end Output: outlet window end [s]
 *
 * Complexity: O(n)
 */
void rtd_traceability_window(const RtdCurve *curve, double inlet_time_start,
                              double inlet_time_end, double confidence_level,
                              double *outlet_start, double *outlet_end);

/* ---------------------------------------------------------------------------
 * L7: Application — Wastewater Treatment
 * ------------------------------------------------------------------------- */

/**
 * @brief Wastewater treatment basin RTD analysis
 *
 * Disinfection contactors (chlorine, UV, ozone) require minimum
 * contact time to achieve pathogen inactivation.
 *
 * CT concept: Concentration × Time determines disinfection efficacy.
 * RTD determines the effective contact time distribution.
 */
typedef struct {
    double t10;             /**< Time for 10% of fluid to exit (baffling factor) */
    double t50;             /**< Median residence time [s] */
    double t90;             /**< Time for 90% to exit [s] */
    double baffling_factor; /**< t10/τ — measures short-circuiting */
    double morrill_index;   /**< t90/t10 — dispersion index */
    double effective_volume_ratio; /**< τ_actual / τ_nominal */
    double dead_zone_fraction;     /**< Estimated dead volume fraction */
} WastewaterRtdMetrics;

/**
 * @brief Compute wastewater treatment basin RTD metrics
 *
 * The baffling factor (BF = t10/τ) is used in EPA regulations
 * for disinfection credits. Higher BF → better disinfection.
 *   - BF = 1.0: perfect plug flow
 *   - BF = 0.1: poor baffling, significant short-circuiting
 *
 * @param curve Normalized RTD curve
 * @param nominal_tau V/Q nominal residence time [s]
 * @return WastewaterRtdMetrics
 *
 * Complexity: O(n)
 */
WastewaterRtdMetrics rtd_wastewater_metrics(const RtdCurve *curve, double nominal_tau);

/**
 * @brief Compute effective CT value considering RTD
 *
 * EPA LT2ESWTR uses CT tables for pathogen inactivation.
 * Effective CT = C × t10 (using t10 from RTD tracer study).
 *
 * @param curve RTD curve of the contactor
 * @param disinfectant_concentration C [mg/L]
 * @return Effective CT [mg·min/L]
 *
 * Complexity: O(n)
 */
double rtd_effective_ct(const RtdCurve *curve, double disinfectant_concentration);

/**
 * @brief Estimate pathogen log removal from RTD and kinetics
 *
 * For first-order disinfection: N/N0 = exp(-k Ct)
 * With RTD: N/N0 = ∫₀∞ exp(-k C t) E(t) dt
 *
 * @param curve RTD curve
 * @param k Inactivation rate constant [L/(mg·min)]
 * @param c Disinfectant concentration [mg/L]
 * @return Log removal value (log10(N0/N))
 *
 * Complexity: O(n)
 */
double rtd_log_removal(const RtdCurve *curve, double k, double c);

/* ---------------------------------------------------------------------------
 * L7: Application — Polymerization Reactor RTD
 * ------------------------------------------------------------------------- */

/**
 * @brief Polymerization residence time distribution effects
 *
 * RTD in polymerization reactors affects:
 *   - Molecular weight distribution (MWD)
 *   - Polydispersity index (PDI)
 *   - Copolymer composition drift
 *   - Gel formation risk
 */
typedef struct {
    double mean_residence_time;     /**< τ [min] */
    double pdi_contribution;        /**< RTD contribution to PDI broadening */
    double conversion_variance;     /**< Conversion variability due to RTD */
    double gel_risk_index;          /**< Gel formation risk (high τ tail) */
    double composition_drift;       /**< Composition drift due to RTD spread */
} PolymerRtdMetrics;

/**
 * @brief Compute polymerization RTD quality metrics
 *
 * The PDI broadening from RTD: (PDI_RTD)² = 1 + σ²_θ
 * For living polymerization, RTD spread directly maps to MWD spread.
 *
 * @param curve RTD curve
 * @param kinetic_mean_tau Kinetic mean residence time for target MW [s]
 * @return PolymerRtdMetrics
 *
 * Complexity: O(n)
 */
PolymerRtdMetrics rtd_polymerization_metrics(const RtdCurve *curve,
                                              double kinetic_mean_tau);

/**
 * @brief Compute the monomer conversion distribution from RTD
 *
 * For first-order polymerization kinetics in segregated flow:
 * X(t) = 1 - exp(-k_p t)
 * The RTD creates a distribution of conversions rather than single value.
 *
 * @param curve RTD curve
 * @param kp Propagation rate constant [1/s]
 * @param mean_conversion Output: mean conversion
 * @param conversion_std Output: standard deviation of conversion
 *
 * Complexity: O(n)
 */
void rtd_polymer_conversion_distribution(const RtdCurve *curve, double kp,
                                          double *mean_conversion,
                                          double *conversion_std);

/* ---------------------------------------------------------------------------
 * L7: Application — Food Processing (Aseptic Processing)
 * ------------------------------------------------------------------------- */

/**
 * @brief Food processing RTD analysis for thermal sterilization
 *
 * FDA 21 CFR 113/114: Aseptic processing requires demonstration
 * of adequate thermal treatment.
 *
 * The F-value (sterilization time) depends on the RTD:
 *   F = ∫₀∞ 10^((T(t)-T_ref)/z) dt
 *
 * RTD determines the distribution of residence times at
 * sterilization temperature.
 */
typedef struct {
    double f0_value;            /**< Integrated lethality at 121.1°C [min] */
    double min_residence_time;  /**< Fastest particle (cold spot) [s] */
    double slowest_particle;    /**< Slowest particle (over-processed) [s] */
    double lethality_distribution_spread; /**< Variation in lethality */
    int meets_12d;              /**< Meets 12-log reduction for C. botulinum */
} FoodProcessingRtdMetrics;

/**
 * @brief Compute food processing thermal lethality from RTD
 *
 * Integrates the temperature-time profile with RTD to compute
 * the F-value distribution.
 *
 * @param curve RTD of the holding tube
 * @param temperature Processing temperature [°C]
 * @param z_value Thermal resistance constant [°C] (typically 10°C)
 * @param t_ref Reference temperature [°C] (121.1°C for sterilization)
 * @param d_value D-value at reference temperature [min]
 * @param target_log_red Target log reduction (typically 12 for C. botulinum)
 * @return FoodProcessingRtdMetrics
 *
 * Complexity: O(n)
 */
FoodProcessingRtdMetrics rtd_food_thermal_lethality(const RtdCurve *curve,
                                                      double temperature,
                                                      double z_value,
                                                      double t_ref,
                                                      double d_value,
                                                      double target_log_red);

/* ---------------------------------------------------------------------------
 * L7: Application — Chemical Reactor Troubleshooting
 * ------------------------------------------------------------------------- */

/**
 * @brief Reactor diagnostics from RTD measurement
 *
 * RTD can diagnose common reactor problems:
 *   - Dead zones (long tail in E(t))
 *   - Bypassing/short-circuiting (early peak)
 *   - Internal recirculation (multiple peaks)
 *   - Channeling in packed beds
 */
typedef enum {
    RTD_DIAG_NORMAL,
    RTD_DIAG_DEAD_ZONE,
    RTD_DIAG_BYPASS,
    RTD_DIAG_RECIRCULATION,
    RTD_DIAG_CHANNELING,
    RTD_DIAG_MULTIPLE_PEAKS,
    RTD_DIAG_STRATIFICATION
} RtdDiagnosis;

/**
 * @brief Diagnose reactor issues from RTD shape
 *
 * @param curve Measured RTD curve
 * @param expected_tau Expected mean residence time from V/Q [s]
 * @return Diagnostic code
 *
 * Algorithm: Analyzes E(t) shape features:
 *   - Early peak (<0.3τ): bypass
 *   - Long tail (>3τ with E>0.01E_max): dead zone
 *   - Multiple local maxima: recirculation
 *   - Early peak + long tail: bypass + dead zone
 *
 * Complexity: O(n)
 */
RtdDiagnosis rtd_reactor_diagnose(const RtdCurve *curve, double expected_tau);

/**
 * @brief Estimate dead volume fraction from RTD
 *
 * Dead volume V_d is estimated from the difference between
 * nominal τ (V/Q) and actual τ from RTD.
 *
 * V_d = V × (1 - τ_actual/τ_nominal)
 *
 * @param curve Measured RTD curve
 * @param nominal_volume Nominal reactor volume [m³]
 * @param flow_rate Volumetric flow rate [m³/s]
 * @return Estimated dead volume [m³]
 *
 * Complexity: O(1)
 */
double rtd_estimate_dead_volume(const RtdCurve *curve, double nominal_volume,
                                 double flow_rate);

/**
 * @brief Estimate bypass flow fraction from RTD
 *
 * Bypass fraction = early F(t) - expected F(t) for ideal model.
 *
 * @param curve Measured RTD curve
 * @param ideal_model_type 0=CSTR, 1=PFR
 * @return Estimated bypass fraction [0, 1]
 *
 * Complexity: O(n)
 */
double rtd_estimate_bypass_fraction(const RtdCurve *curve, int ideal_model_type);

/* ---------------------------------------------------------------------------
 * L8: Advanced — Stochastic RTD Modeling
 * ------------------------------------------------------------------------- */

/**
 * @brief Generate RTD with stochastic perturbation (Monte Carlo)
 *
 * Models RTD variability due to flow fluctuations using
 * a random walk in parameter space.
 *
 * @param base_model Base RTD model curve
 * @param noise_amplitude Relative noise amplitude [0, 1]
 * @param n_perturbations Number of perturbed realizations
 * @return Array of n_perturbations RtdCurve instances, caller frees
 *
 * Complexity: O(n_perturbations × n_points)
 */
RtdCurve* rtd_monte_carlo_ensemble(const RtdCurve *base_model,
                                    double noise_amplitude, size_t n_perturbations);

/**
 * @brief Compute time-varying RTD for processes with changing flow
 *
 * Models RTD as a function of process time, useful for
 * startup, shutdown, and grade transition analysis.
 *
 * @param base_curve Base RTD curve
 * @param flow_profile Time-varying flow rates [m³/s]
 * @param n_flow_points Number of flow profile points
 * @param output_times Times to evaluate RTD at [s]
 * @param n_output Number of output times
 * @return Array of RTD curves (one per output time), caller frees
 *
 * Complexity: O(n_output × n_flow_points × n_points)
 */
RtdCurve* rtd_time_varying_rtd(const RtdCurve *base_curve,
                                const double *flow_profile,
                                size_t n_flow_points,
                                const double *output_times,
                                size_t n_output);

/**
 * @brief Free an array of RTD curves
 * @param curves Array of curves
 * @param n Number of curves
 */
void rtd_free_curve_array(RtdCurve *curves, size_t n);

#ifdef __cplusplus
}
#endif

#endif /* RTD_APPLICATIONS_H */
