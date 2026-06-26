/**
 * @file rtd_models.h
 * @brief Ideal and non-ideal reactor RTD models
 *
 * Analytical RTD functions for ideal reactors (PFR, CSTR) and
 * common non-ideal models (dispersion, tanks-in-series, laminar flow,
 * recycle, bypass/dead-zone).
 *
 * Knowledge coverage: L2 Core Concepts, L3 Engineering Quantities, L5 Methods
 */

#ifndef RTD_MODELS_H
#define RTD_MODELS_H

#include "rtd_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L2: Ideal Reactor Models
 * ------------------------------------------------------------------------- */

/**
 * @brief Generate RTD for an ideal Plug Flow Reactor (PFR)
 *
 * E(t) = δ(t - τ)  (Dirac delta at t = τ)
 * F(t) = 0 for t < τ, 1 for t ≥ τ (Heaviside step)
 *
 * In discretized form, a narrow Gaussian approximation is used:
 * E(t) = (1/ε√2π) exp(-(t-τ)²/2ε²) where ε ≪ τ
 *
 * @param tau Mean residence time = V/Q [s]
 * @param n_points Number of discretization points
 * @return RtdCurve approximating PFR RTD
 *
 * Complexity: O(n)
 */
RtdCurve rtd_model_pfr(double tau, size_t n_points);

/**
 * @brief Generate RTD for an ideal Continuous Stirred Tank Reactor (CSTR)
 *
 * E(t) = (1/τ) exp(-t/τ)
 * F(t) = 1 - exp(-t/τ)
 *
 * This is the exponential distribution — the maximum mixedness limit.
 *
 * @param tau Mean residence time = V/Q [s]
 * @param n_points Number of discretization points
 * @param t_max Maximum time for discretization [s] (typically 5τ-8τ)
 * @return RtdCurve for ideal CSTR
 *
 * Dimensionless variance σ²_θ = 1 (complete mixing)
 *
 * Complexity: O(n)
 */
RtdCurve rtd_model_cstr(double tau, size_t n_points, double t_max);

/* ---------------------------------------------------------------------------
 * L3: Engineering Quantity Models
 * ------------------------------------------------------------------------- */

/**
 * @brief Tanks-in-Series model RTD (Gamma distribution)
 *
 * Models a reactor as N identical CSTRs in series.
 * E(t) = [N^N / ((N-1)! τ^N)] t^(N-1) exp(-Nt/τ)
 *
 * As N→∞, approaches PFR behavior.
 * As N→1, reduces to CSTR.
 *
 * @param n_tanks Number of tanks in series (>0, integer)
 * @param tau Total mean residence time [s]
 * @param n_points Number of discretization points
 * @return RtdCurve for N tanks in series
 *
 * σ²_θ = 1/N — variance decreases with more tanks
 *
 * Reference: Levenspiel (1999) Ch.13
 * Complexity: O(n_points)
 */
RtdCurve rtd_model_tanks_in_series(int n_tanks, double tau, size_t n_points);

/**
 * @brief Tanks-in-Series model for non-integer N (generalized Gamma)
 *
 * Extends the tanks-in-series model to non-integer N using
 * the Gamma function: E(θ) = [N^N / Γ(N)] θ^(N-1) exp(-Nθ)
 *
 * Useful for fitting experimental RTD data where N is not integer.
 *
 * @param n_tanks Non-integer number of tanks (>0)
 * @param tau Total mean residence time [s]
 * @param n_points Number of discretization points
 * @return RtdCurve for non-integer tanks in series
 *
 * Complexity: O(n_points)
 */
RtdCurve rtd_model_tanks_in_series_real(double n_tanks, double tau, size_t n_points);

/**
 * @brief Axial Dispersion Model RTD (open-open boundary conditions)
 *
 * Describes RTD in tubular reactors with axial dispersion.
 * Governed by dimensionless Peclet number Pe = uL/D where:
 *   u = velocity, L = length, D = axial dispersion coefficient
 *
 * Open-open boundary:
 * E(θ) = (Pe/(4πθ))^0.5 exp[-(Pe(1-θ)²)/(4θ)]
 *
 * @param peclet Peclet number Pe = uL/D (>0)
 * @param tau Mean residence time [s]
 * @param n_points Number of discretization points
 * @return RtdCurve for dispersion model
 *
 * Limits: Pe→0 = CSTR, Pe→∞ = PFR
 * σ²_θ = 2/Pe + 8/Pe² (open-open)
 *
 * Reference: Levenspiel (1999) Ch.14
 * Complexity: O(n_points)
 */
RtdCurve rtd_model_dispersion_open(double peclet, double tau, size_t n_points);

/**
 * @brief Axial Dispersion Model RTD (closed-closed boundary conditions)
 *
 * Closed-closed boundaries (Danckwerts boundary conditions).
 * No analytical E(θ) available; solved numerically from the
 * governing PDE using the method of moments.
 *
 * E(θ) approximated via the Fourier series solution.
 *
 * @param peclet Peclet number Pe = uL/D (>0)
 * @param tau Mean residence time [s]
 * @param n_points Number of discretization points
 * @return RtdCurve for closed-closed dispersion
 *
 * σ²_θ = (2/Pe) - (2/Pe²)(1 - exp(-Pe))
 *
 * Complexity: O(n_points × n_terms)
 */
RtdCurve rtd_model_dispersion_closed(double peclet, double tau, size_t n_points);

/**
 * @brief Laminar Flow Reactor RTD
 *
 * In laminar flow through a circular tube, the velocity profile is parabolic:
 * u(r) = 2u_avg[1 - (r/R)²]
 *
 * E(t) = 0 for t < τ/2
 * E(t) = τ²/(2 t³) for t ≥ τ/2
 *
 * where τ = V/Q = L/u_avg
 *
 * @param tau Mean residence time [s]
 * @param n_points Number of discretization points
 * @return RtdCurve for laminar flow reactor
 *
 * Reference: Nauman & Buffham (1983)
 * Complexity: O(n_points)
 */
RtdCurve rtd_model_laminar_flow(double tau, size_t n_points);

/* ---------------------------------------------------------------------------
 * L5: Engineering Method Models
 * ------------------------------------------------------------------------- */

/**
 * @brief Recycle reactor RTD model
 *
 * Models a PFR with recycle ratio R (recycle flow/feed flow).
 * The RTD approaches CSTR behavior as R increases.
 *
 * E(t) = (1+R) Σ_{k=1}∞ [(R/(1+R))^k δ(t - kτ/(1+R))]
 *
 * In practice, computed via the convolution series.
 *
 * @param recycle_ratio R = Q_r/Q_f (≥0)
 * @param tau Mean residence time of entire system [s]
 * @param n_points Number of discretization points
 * @return RtdCurve for recycle reactor
 *
 * As R→0: PFR;  As R→∞: CSTR
 * Complexity: O(n_points × n_recycle_passes)
 */
RtdCurve rtd_model_recycle_reactor(double recycle_ratio, double tau, size_t n_points);

/**
 * @brief Bypass and dead-zone model (compartment model)
 *
 * Models a reactor with:
 *   - Active volume fraction α (0<α≤1): well-mixed region
 *   - Dead zone fraction (1-α): stagnant, no exchange
 *   - Bypass fraction β (0≤β<1): fluid that short-circuits
 *
 * E(t) = β δ(t) + (1-β) (α/τ) exp(-αt/τ)
 *
 * @param alpha Active volume fraction [0,1]
 * @param beta Bypass fraction [0,1)
 * @param tau Nominal mean residence time [s]
 * @param n_points Number of discretization points
 * @return RtdCurve for bypass/dead-zone model
 *
 * Complexity: O(n_points)
 */
RtdCurve rtd_model_bypass_deadzone(double alpha, double beta, double tau, size_t n_points);

/**
 * @brief Segregated flow reactor conversion prediction
 *
 * For a first-order reaction A→products with rate constant k,
 * the conversion in a segregated flow reactor is:
 *
 * X_A = 1 - ∫₀∞ exp(-kt) E(t) dt
 *
 * This is exact for 1st-order reactions regardless of micromixing.
 *
 * @param curve Reactor RTD (normalized)
 * @param k First-order rate constant [1/s]
 * @return Predicted conversion [-] in [0,1]
 *
 * Reference: Zwietering (1959) "Degree of mixing"
 *
 * Complexity: O(n)
 */
double rtd_segregated_conversion_first_order(const RtdCurve *curve, double k);

/**
 * @brief Segregated flow conversion for nth-order reaction (numerical)
 *
 * For reaction order n ≠ 1, conversion from RTD requires solving:
 * dC_A/dt = -k C_A^n  with residence time distribution E(t)
 *
 * X_A = 1 - ∫₀∞ C_A(t)/C_A0 · E(t) dt
 *
 * where C_A(t) is solved by integrating the batch kinetics.
 *
 * @param curve Reactor RTD (normalized)
 * @param k Rate constant [(m³/mol)^(n-1)/s]
 * @param order Reaction order n
 * @param ca0 Initial concentration [mol/m³]
 * @return Predicted conversion [-] in [0,1]
 *
 * Complexity: O(n_points)
 */
double rtd_segregated_conversion_nth_order(const RtdCurve *curve, double k,
                                           double order, double ca0);

/**
 * @brief Maximum mixedness model (Zwietering, 1959)
 *
 * For the maximum mixedness limit, the conversion can be computed
 * by integrating backwards from infinite age. For first-order:
 *
 * X_A = 1 - 1/[1 + kτ ∫₀∞ W(θ) exp(-kτθ) dθ]
 *
 * where W(θ) = 1 - F(θ)
 *
 * @param curve Reactor RTD (normalized)
 * @param k First-order rate constant [1/s]
 * @return Predicted conversion [-] in [0,1]
 *
 * Complexity: O(n)
 */
double rtd_maximum_mixedness_conversion(const RtdCurve *curve, double k);

/**
 * @brief Bounds on conversion from micromixing extremes
 *
 * For any reaction order n>1:
 *   X_segregated < X_actual < X_maximum_mixedness
 * For n<1:
 *   X_maximum_mixedness < X_actual < X_segregated
 *
 * This function returns both bounds for the given RTD and kinetics.
 *
 * @param curve Reactor RTD (normalized)
 * @param k Rate constant
 * @param order Reaction order
 * @param ca0 Initial concentration [mol/m³]
 * @param x_lower Output: lower bound on conversion
 * @param x_upper Output: upper bound on conversion
 *
 * Complexity: O(n)
 */
void rtd_conversion_bounds(const RtdCurve *curve, double k, double order,
                           double ca0, double *x_lower, double *x_upper);

#ifdef __cplusplus
}
#endif

#endif /* RTD_MODELS_H */
