/**
 * @file design_equation.h
 * @brief Mole balance design equations for CSTR, PFR, and Batch reactors
 *
 * Reference: Levenspiel (1999), Ch. 5-6 — Design for single reactions
 *            Fogler (2016), Ch. 2 — Mole balances
 *
 * L4 Conservation Laws: Mole balance is the fundamental conservation law
 *   General mole balance: dN_j/dt = F_j0 - F_j + ∫_V r_j dV
 *
 * L5 Engineering Methods:
 *   CSTR: V = (F_A0 * X) / (-r_A)
 *   PFR:  V = F_A0 * ∫_0^X dX/(-r_A)   (integral form)
 *         dF_A/dV = r_A                  (differential form)
 *   Batch: t = N_A0 * ∫_0^X dX/((-r_A) * V)
 *
 * Course mapping:
 *   MIT 10.37 — Reactor design equations
 *   Stanford CHEMENG 170 — Conversion and reactor sizing
 *   Berkeley CHM ENG 150A — Mole balances
 *   Purdue CHE 597 — Chemical reactor analysis and design
 */

#ifndef DESIGN_EQUATION_H
#define DESIGN_EQUATION_H

#include "ideal_reactor.h"

/* ==========================================================================
 * L4: Conservation Laws — General mole balance
 * ========================================================================== */

/**
 * @brief General mole balance equation (transient)
 *
 * dN_j/dt = F_j0 - F_j + G_j
 * where G_j = ∫_V r_j dV is the net generation term.
 *
 * @param inlet_flow   F_j0 [mol/s] molar flow of species j into reactor
 * @param outlet_flow  F_j [mol/s] molar flow of species j out of reactor
 * @param generation   G_j [mol/s] net generation rate (integrated over volume)
 * @return             dN_j/dt [mol/s] rate of accumulation
 */
double mole_balance_accumulation(double inlet_flow, double outlet_flow,
                                  double generation);

/**
 * @brief Net generation for a single reaction
 *
 * G_j = nu_j * (-r_A) * V
 * where nu_j is the stoichiometric coefficient (positive for products,
 * negative for reactants).
 *
 * @param stoich_coeff   nu_j stoichiometric coefficient for species j
 * @param reaction_rate  -r_A [mol/(m³·s)] rate of disappearance of A
 * @param volume         V [m³] reactor volume
 * @return               G_j [mol/s] generation rate for species j
 */
double net_generation(double stoich_coeff, double reaction_rate, double volume);

/* ==========================================================================
 * L5: CSTR Design Equation (Levenspiel §5.2)
 * ========================================================================== */

/**
 * @brief CSTR design equation — calculate volume
 *
 * For steady-state CSTR:
 *   V = F_A0 * X / (-r_A)
 *
 * All properties evaluated at exit conditions (perfect mixing).
 *
 * @param molar_feed_A   F_A0 [mol/s] inlet molar flow of A
 * @param conversion     X conversion of A (0 to 1)
 * @param rate_at_exit   -r_A [mol/(m³·s)] reaction rate at exit conditions
 * @return               V [m³] required reactor volume
 *
 * Complexity: O(1)
 * Theorem: Derived from steady-state mole balance with perfect mixing.
 */
double cstr_volume(double molar_feed_A, double conversion, double rate_at_exit);

/**
 * @brief CSTR design equation — calculate conversion from volume
 *
 * X = (V * (-r_A)) / F_A0
 *
 * Requires iterative solution for non-zero-order reactions since
 * -r_A depends on X. This function uses fixed-point iteration.
 *
 * @param reactor       Pre-configured CSTR with kinetics
 * @param feed          Inlet feed conditions
 * @param max_iter      Maximum iterations for convergence
 * @param tol           Tolerance for convergence |X_{k+1} - X_k| < tol
 * @return              X conversion of A
 *
 * Complexity: O(max_iter), typically converges in < 20 iterations
 */
double cstr_conversion(const IdealReactor *reactor, const ReactorFeed *feed,
                        int max_iter, double tol);

/**
 * @brief CSTR design equation — explicit solution for first-order reaction
 *
 * For first-order irreversible: A -> products, -r_A = k * C_A = k * C_A0 * (1-X)
 * X = (k * tau) / (1 + k * tau) = Da / (1 + Da)
 *
 * @param rate_constant   k [1/s] first-order rate constant
 * @param space_time      tau = V/v0 [s]
 * @return                X conversion
 *
 * Theorem: CSTR first-order conversion depends only on Damköhler number Da = k*tau.
 */
double cstr_conversion_first_order(double rate_constant, double space_time);

/**
 * @brief CSTR — explicit conversion for second-order reaction
 *
 * For 2A -> products, -r_A = k * C_A^2 = k * C_A0^2 * (1-X)^2
 * X satisfies: k * C_A0 * tau = X / (1 - X)^2
 * Solved via quadratic formula:
 *   X = (1 + 2*Da - sqrt(1 + 4*Da)) / (2*Da)  where Da = k * C_A0 * tau
 *
 * @param rate_constant   k [m³/(mol·s)]
 * @param conc_A0         C_A0 [mol/m³]
 * @param space_time      tau [s]
 * @return                X conversion
 */
double cstr_conversion_second_order(double rate_constant, double conc_A0,
                                     double space_time);

/**
 * @brief CSTR — n-th order reaction conversion via iterative solution
 *
 * For -r_A = k * C_A^n = k * C_A0^n * (1-X)^n
 * Design equation: k * C_A0^{n-1} * tau = X / (1-X)^n
 *
 * Uses Newton's method to solve for X.
 */
double cstr_conversion_nth_order(double rate_constant, double conc_A0,
                                  double space_time, double order_n,
                                  int max_iter, double tol);

/* ==========================================================================
 * L5: PFR Design Equation (Levenspiel §5.3)
 * ========================================================================== */

/**
 * @brief PFR design equation — calculate volume by numeric integration
 *
 * V = F_A0 * ∫_0^X dX / (-r_A(X))
 *
 * Uses Simpson's rule for the Levenspiel plot integration.
 * This is the most fundamental PFR sizing method.
 *
 * @param molar_feed_A   F_A0 [mol/s]
 * @param conversion      X target conversion
 * @param rate_fn         Pointer to function returning -r_A(X) [mol/(m³·s)]
 * @param rate_params     Array of parameters to pass to rate_fn
 * @param n_params        Number of parameters
 * @return                V [m³] required PFR volume
 *
 * Complexity: O(n_intervals) where n_intervals = 1000
 * Theorem: The PFR volume equals the area under the Levenspiel curve.
 */
typedef double (*RateFunction)(double X, const double *params);
double pfr_volume_by_integration(double molar_feed_A, double conversion,
                                  RateFunction rate_fn, const double *params,
                                  int n_params);

/**
 * @brief PFR — conversion via differential equation integration (RK4)
 *
 * Solves dF_A/dV = r_A where F_A = F_A0 * (1 - X)
 * Equivalent to dX/dV = (-r_A) / F_A0
 *
 * Uses 4th-order Runge-Kutta method with fixed step size.
 */
double pfr_conversion_rk4(const IdealReactor *reactor, const ReactorFeed *feed,
                           int n_steps);

/**
 * @brief PFR — explicit conversion for first-order reaction
 *
 * X = 1 - exp(-k * tau)
 *
 * @param rate_constant   k [1/s]
 * @param space_time      tau [s]
 * @return                X conversion
 *
 * Theorem: PFR first-order conversion gives exponential decay along reactor length.
 * Compare with CSTR: X_PFR > X_CSTR for same k*tau (except at X=0,1).
 */
double pfr_conversion_first_order(double rate_constant, double space_time);

/**
 * @brief PFR — explicit conversion for second-order reaction (2A -> products)
 *
 * X = (k * C_A0 * tau) / (1 + k * C_A0 * tau)
 * Note: This equals Da/(1+Da) where Da = k*C_A0*tau
 *
 * @param rate_constant   k [m³/(mol·s)]
 * @param conc_A0         C_A0 [mol/m³]
 * @param space_time      tau [s]
 * @return                X conversion
 */
double pfr_conversion_second_order(double rate_constant, double conc_A0,
                                    double space_time);

/**
 * @brief PFR — differential form: compute dX/dV at a given conversion
 *
 * dX/dV = (-r_A) / F_A0
 *
 * This is the fundamental differential design equation useful for
 * constructing axial profiles.
 */
double pfr_differential(double conversion, double reaction_rate,
                         double molar_feed_A);

/**
 * @brief PFR axial concentration profile
 *
 * Fills array C_A[0..n_steps] with concentration values along the
 * reactor length for a first-order reaction.
 *
 * C_A(z) = C_A0 * exp(-k * z / u) where u = v0 / A_c
 *
 * @param reactor    PFR configuration
 * @param feed       Inlet conditions
 * @param profile    Output array (caller-allocated, n_steps+1 elements)
 * @param n_steps    Number of spatial discretization points
 * @return           Number of points filled (= n_steps+1)
 */
int pfr_axial_profile(const IdealReactor *reactor, const ReactorFeed *feed,
                       double *profile, int n_steps);

/* ==========================================================================
 * L5: Batch Reactor Design Equation (Levenspiel §5.1)
 * ========================================================================== */

/**
 * @brief Batch reactor — reaction time for given conversion
 *
 * Constant volume: t = C_A0 * ∫_0^X dX / (-r_A)
 * Variable volume: t = N_A0 * ∫_0^X dX / ((-r_A) * V(X))
 *
 * Uses Simpson's rule integration.
 *
 * @param kin           Rate law parameters
 * @param conc_A0       Initial concentration of A [mol/m³]
 * @param conversion    Target conversion X
 * @param is_const_vol  True for constant volume (liquid phase)
 * @param epsilon_A     Volume change factor (0 for const vol; e.g., 0.5 for gas)
 * @return              t [s] required batch reaction time
 */
double batch_reaction_time(const RateLaw *kin, double conc_A0,
                            double conversion, bool is_const_vol,
                            double epsilon_A);

/**
 * @brief Batch — explicit time for first-order reaction (constant volume)
 *
 * t = (1/k) * ln(1/(1-X)) = (1/k) * ln(C_A0/C_A)
 *
 * @param rate_constant   k [1/s]
 * @param conversion      X
 * @return                t [s]
 *
 * Theorem: First-order batch time is independent of initial concentration
 *          (at constant volume).
 */
double batch_time_first_order(double rate_constant, double conversion);

/**
 * @brief Batch — explicit time for second-order 2A->products (const volume)
 *
 * t = (1/k) * [1/C_A - 1/C_A0] = X / (k * C_A0 * (1-X))
 *
 * @param rate_constant   k [m³/(mol·s)]
 * @param conc_A0         C_A0 [mol/m³]
 * @param conversion      X
 * @return                t [s]
 */
double batch_time_second_order(double rate_constant, double conc_A0,
                                double conversion);

/**
 * @brief Batch — conversion as function of time (first order)
 *
 * X = 1 - exp(-k * t)
 * C_A = C_A0 * exp(-k * t)
 *
 * @param rate_constant   k [1/s]
 * @param time            t [s]
 * @return                X
 */
double batch_conversion_first_order(double rate_constant, double time);

/**
 * @brief Batch — conversion as function of time (second order, 2A)
 *
 * X = k * C_A0 * t / (1 + k * C_A0 * t)
 *
 * @param rate_constant   k [m³/(mol·s)]
 * @param conc_A0         C_A0 [mol/m³]
 * @param time            t [s]
 * @return                X
 */
double batch_conversion_second_order(double rate_constant, double conc_A0,
                                      double time);

/* ==========================================================================
 * L5: Variable Volume (Gas-Phase) Reactions
 * ========================================================================== */

/**
 * @brief Volume change factor epsilon for gas-phase reactions
 *
 * epsilon_A = (V_{X=1} - V_{X=0}) / V_{X=0}
 *
 * For A -> b B (constant T, P):
 *   epsilon_A = (b - 1) / 1 = b - 1
 *
 * @param stoich   Stoichiometry
 * @param y_A0     Mole fraction of A in feed (inerts present if < 1)
 * @return         epsilon_A volume change factor
 */
double epsilon_volume_change(const Stoichiometry *stoich, double y_A0);

/**
 * @brief Concentration for variable-volume gas-phase reactions
 *
 * C_A = C_A0 * (1 - X) / (1 + epsilon_A * X)
 *
 * Used in design equations when volume changes with conversion.
 */
double concentration_variable_volume(double conc_A0, double conversion,
                                      double epsilon_A);

/* ==========================================================================
 * L6: Reactor Comparison — Levenspiel Plot Analysis
 * ========================================================================== */

/**
 * @brief Compute 1/(-r_A) for a given conversion (Levenspiel plot ordinate)
 *
 * This is the y-axis of the Levenspiel plot (1/rate vs X).
 * The area under this curve from X=0 to X=X_f equals V/F_A0.
 */
double levenspiel_ordinate(const RateLaw *kin, double conc_A0,
                            double conversion, bool is_const_vol,
                            double epsilon_A);

/**
 * @brief Trapezoidal integration of Levenspiel plot
 *
 * V/F_A0 = ∫_0^X dX/(-r_A) used for both PFR sizing and reactor analysis.
 *
 * @param kin            Rate law
 * @param conc_A0        Initial concentration
 * @param conversion     Target conversion
 * @param is_const_vol   True for constant volume
 * @param epsilon_A      Volume change factor
 * @param n_intervals    Number of integration intervals
 * @return               V/F_A0 [m³·s/mol]
 *
 * Complexity: O(n_intervals)
 */
double levenspiel_integrate_trapezoidal(const RateLaw *kin, double conc_A0,
                                         double conversion, bool is_const_vol,
                                         double epsilon_A, int n_intervals);

#endif /* DESIGN_EQUATION_H */
