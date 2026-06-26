/**
 * @file rtd_tracer.h
 * @brief Tracer experiment design, simulation, and data processing
 *
 * Tracer experiments are the primary experimental method for measuring RTD.
 * This module covers pulse input, step input, arbitrary input methods,
 * and tracer mass balance verification.
 *
 * References:
 *   - Levenspiel (1999) Ch.11 — Basics of Non-Ideal Flow
 *   - Fogler (2016) "Elements of Chemical Reaction Engineering", 5th ed., Ch.16
 *
 * Knowledge coverage: L4 Conservation Laws, L5 Engineering Methods
 */

#ifndef RTD_TRACER_H
#define RTD_TRACER_H

#include "rtd_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L4: Tracer Mass Balance — Conservation Law
 * ------------------------------------------------------------------------- */

/**
 * @brief Tracer input signal specification
 */
typedef enum {
    TRACER_PULSE,           /**< Dirac delta-like impulse injection */
    TRACER_STEP_UP,         /**< Step increase in concentration */
    TRACER_STEP_DOWN,       /**< Step decrease (washout) */
    TRACER_ARBITRARY,       /**< Arbitrary known input function */
    TRACER_SINUSOIDAL       /**< Frequency response method */
} TracerInputType;

/**
 * @brief Tracer experiment configuration
 */
typedef struct {
    TracerInputType input_type;
    double injection_mass;      /**< Total mass of tracer injected [mol] */
    double injection_time;      /**< Injection time (0 for ideal pulse) [s] */
    double volumetric_flow;     /**< Volumetric flow rate Q [m³/s] */
    double reactor_volume;      /**< Reactor volume V [m³] */
    double sampling_interval;   /**< Time between samples [s] */
    double total_sampling_time; /**< Total experiment duration [s] */
    double *input_concentration; /**< C_in(t) for arbitrary input [mol/m³] */
    size_t n_input_points;      /**< Number of input concentration points */
} TracerExperiment;

/**
 * @brief Tracer response data from experiment
 */
typedef struct {
    double *time;               /**< Sampling times [s] */
    double *concentration;      /**< Measured outlet concentration [mol/m³] */
    size_t n_samples;           /**< Number of samples */
    double mass_recovered;      /**< Total tracer recovered [mol] */
    double mass_balance_error;  /**< (m_in - m_out)/m_in × 100% [%] */
    RtdCurve rtd;               /**< Extracted RTD curve */
    int is_valid;               /**< Mass balance passed? */
} TracerResponse;

/* ---------------------------------------------------------------------------
 * L5: Tracer Experiment Methods
 * ------------------------------------------------------------------------- */

/**
 * @brief Generate ideal pulse input tracer response for a given RTD
 *
 * Convolves the pulse input with the reactor RTD to produce
 * the outlet concentration response.
 *
 * C_out(t) = [M/Q] · E(t)  (ideal pulse, instantaneous injection)
 *
 * @param curve Reactor RTD (normalized)
 * @param injection_mass M, total tracer mass injected [mol]
 * @param flow_rate Q, volumetric flow [m³/s]
 * @param n_samples Number of output samples
 * @return TracerResponse with outlet concentrations
 *
 * Theorem: For ideal pulse, C_out(t) ∝ E(t) directly.
 *
 * Complexity: O(n_samples)
 */
TracerResponse tracer_pulse_response(const RtdCurve *curve, double injection_mass,
                                     double flow_rate, size_t n_samples);

/**
 * @brief Generate step input (step-up) tracer response
 *
 * For a step input from C=0 to C=C₀ at t=0:
 * C_out(t) = C₀ · F(t)  where F(t) is the cumulative RTD
 *
 * @param curve Reactor RTD (normalized)
 * @param step_concentration C₀, inlet concentration after step [mol/m³]
 * @param n_samples Number of output samples
 * @return TracerResponse with outlet concentrations
 *
 * Complexity: O(n_samples)
 */
TracerResponse tracer_step_up_response(const RtdCurve *curve,
                                       double step_concentration, size_t n_samples);

/**
 * @brief Generate step-down (washout) tracer response
 *
 * For a step down from C=C₀ to C=0 at t=0:
 * C_out(t) = C₀ · W(t) = C₀ · [1 - F(t)]
 *
 * @param curve Reactor RTD (normalized)
 * @param initial_concentration C₀, inlet concentration before step [mol/m³]
 * @param n_samples Number of output samples
 * @return TracerResponse with outlet concentrations
 *
 * Complexity: O(n_samples)
 */
TracerResponse tracer_step_down_response(const RtdCurve *curve,
                                         double initial_concentration, size_t n_samples);

/**
 * @brief Generate arbitrary input tracer response via convolution
 *
 * C_out(t) = ∫₀ᵗ C_in(t') · E(t - t') dt'
 *
 * Numerical convolution using the discrete form:
 * C_out[i] = Σⱼ C_in[j] · E[i-j] · Δt
 *
 * @param curve Reactor RTD (normalized)
 * @param input_times Times for input concentration [s]
 * @param input_conc Input concentrations [mol/m³]
 * @param n_input Number of input points
 * @param dt Output time step [s]
 * @param n_output Number of output points
 * @return TracerResponse with outlet concentrations
 *
 * Theorem (Convolution): The outlet is the convolution of inlet signal
 * with the reactor's impulse response (E curve).
 *
 * Complexity: O(n_input × n_output)
 */
TracerResponse tracer_arbitrary_response(const RtdCurve *curve,
                                          const double *input_times,
                                          const double *input_conc,
                                          size_t n_input,
                                          double dt, size_t n_output);

/**
 * @brief Extract RTD from pulse tracer experiment data (deconvolution)
 *
 * For ideal pulse: E(t) = C_out(t) × Q / M
 * Requires tracer mass balance verification.
 *
 * @param time Sampling times [s]
 * @param concentration Outlet concentrations [mol/m³]
 * @param n_samples Number of samples
 * @param flow_rate Volumetric flow rate Q [m³/s]
 * @param injection_mass Total tracer mass injected M [mol]
 * @return RtdCurve extracted from pulse data
 *
 * Algorithm: Normalize concentration data, verify mass balance ±5%.
 *
 * Complexity: O(n)
 */
RtdCurve tracer_extract_rtd_pulse(const double *time, const double *concentration,
                                  size_t n_samples, double flow_rate,
                                  double injection_mass);

/**
 * @brief Extract RTD from step-up tracer experiment data
 *
 * E(t) = dF/dt, where F(t) = C_out(t)/C₀
 * Numerical differentiation using central differences.
 *
 * @param time Sampling times [s]
 * @param concentration Outlet concentrations [mol/m³]
 * @param n_samples Number of samples
 * @param step_concentration Inlet step concentration C₀ [mol/m³]
 * @return RtdCurve extracted from step data
 *
 * Complexity: O(n)
 */
RtdCurve tracer_extract_rtd_step_up(const double *time, const double *concentration,
                                    size_t n_samples, double step_concentration);

/**
 * @brief Extract RTD from step-down (washout) data
 *
 * E(t) = -dW/dt, where W(t) = C_out(t)/C₀
 *
 * @param time Sampling times [s]
 * @param concentration Outlet concentrations [mol/m³]
 * @param n_samples Number of samples
 * @param initial_concentration Initial concentration C₀ [mol/m³]
 * @return RtdCurve extracted from washout data
 *
 * Complexity: O(n)
 */
RtdCurve tracer_extract_rtd_step_down(const double *time, const double *concentration,
                                      size_t n_samples, double initial_concentration);

/**
 * @brief Verify tracer mass balance
 *
 * m_recovered = Q ∫₀∞ C_out(t) dt
 * error = |m_in - m_recovered| / m_in × 100%
 *
 * Experiments with >5% error are typically rejected or corrected.
 *
 * @param time Sampling times [s]
 * @param concentration Outlet concentrations [mol/m³]
 * @param n_samples Number of samples
 * @param flow_rate Volumetric flow rate [m³/s]
 * @param mass_injected Known mass of tracer injected [mol]
 * @param mass_recovered Output: recovered mass [mol]
 * @param error Output: mass balance error [%]
 * @return 1 if |error| < 5%, 0 otherwise
 *
 * Complexity: O(n)
 */
int tracer_mass_balance(const double *time, const double *concentration,
                         size_t n_samples, double flow_rate, double mass_injected,
                         double *mass_recovered, double *error);

/**
 * @brief Free tracer response memory
 * @param response Pointer to tracer response
 */
void tracer_response_free(TracerResponse *response);

/**
 * @brief Smooth experimental concentration data using Savitzky-Golay filter
 *
 * Reduces noise in experimental tracer data before RTD extraction.
 * Uses a quadratic polynomial fit over a moving window.
 *
 * @param time Time values [s]
 * @param concentration Concentration values [mol/m³]
 * @param n Number of points
 * @param window_half Half-window size (typical: 2-5)
 * @return Smoothed concentration array, caller must free
 *
 * Complexity: O(n × window)
 */
double* tracer_smooth_savgol(const double *time, const double *concentration,
                              size_t n, int window_half);

/**
 * @brief Correct tracer data for baseline drift
 *
 * Subtracts a linear baseline from concentration data.
 *
 * @param concentration Concentration data (modified in place)
 * @param n Number of points
 * @param baseline_start Baseline at t=0 [mol/m³]
 * @param baseline_end Baseline at t=t_final [mol/m³]
 *
 * Complexity: O(n)
 */
void tracer_correct_baseline(double *concentration, size_t n,
                              double baseline_start, double baseline_end);

/**
 * @brief Estimate optimal sampling parameters for tracer experiment
 *
 * Based on expected mean residence time and desired resolution.
 *
 * @param expected_tau Expected mean residence time [s]
 * @param n_samples_desired Desired number of samples
 * @param sampling_interval Output: recommended Δt [s]
 * @param total_time Output: recommended total sampling time [s]
 *
 * Guidelines: Δt ≈ τ/20, total ≈ 5τ for CSTR, 3τ for PFR
 */
void tracer_design_experiment(double expected_tau, size_t n_samples_desired,
                               double *sampling_interval, double *total_time);

#ifdef __cplusplus
}
#endif

#endif /* RTD_TRACER_H */
