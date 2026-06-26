/**
 * @file reactor_comparison.h
 * @brief Systematic comparison of ideal reactor types for single and multiple reactions
 *
 * Reference: Levenspiel (1999), Ch. 6-7 — Reactor comparison, multiple reactions
 *            Fogler (2016), Ch. 4 — Isothermal reactor design
 *            Trambouze et al. (1988), "Chemical Reactors"
 *
 * L1 Definitions: Reactor efficiency, yield, selectivity
 * L2 Core Concepts: PFR always more efficient than CSTR for n>0 kinetics
 * L5 Engineering Methods: Levenspiel plot analysis, reactor network synthesis
 * L6 Engineering Problems: Optimal reactor selection, series/parallel configuration
 *
 * Course mapping:
 *   MIT 10.37 — Reactor selection and optimization
 *   Berkeley CHM ENG 150A — Multiple reactions
 *   Cambridge 4M12 — Reactor engineering
 *   TU Munich MW 0798 — Reaktionstechnik
 */

#ifndef REACTOR_COMPARISON_H
#define REACTOR_COMPARISON_H

#include "design_equation.h"
#include "kinetics.h"

/* ==========================================================================
 * L1: Yield and Selectivity Definitions
 * ========================================================================== */

/**
 * @brief Instantaneous yield of product C
 *
 * Y_C = dC_C / (-dC_A) = (r_C) / (-r_A)
 *
 * For A -> C (desired), A -> D (undesired):
 *   Y_C = k1 * C_A^{alpha1} / (k1 * C_A^{alpha1} + k2 * C_A^{alpha2})
 */
double instantaneous_yield(double rate_desired, double rate_undesired);

/**
 * @brief Overall yield (integral) of product C
 *
 * Φ_C = (C_C - C_C0) / (C_A0 - C_A)
 *
 * Ratio of moles of C produced to moles of A consumed.
 */
double overall_yield(double conc_C, double conc_C0,
                      double conc_A0, double conc_A);

/**
 * @brief Selectivity of C over D
 *
 * S_{C/D} = Y_C / Y_D = (C_C - C_C0) / (C_D - C_D0)
 *
 * Normalized selectivity (Levenspiel): how much more of C is made vs D.
 */
double selectivity(double conc_C, double conc_C0,
                    double conc_D, double conc_D0);

/* ==========================================================================
 * L2: CSTR vs PFR Comparison — Isothermal
 * ========================================================================== */

/**
 * @brief Volume ratio: V_CSTR / V_PFR for n-th order reaction
 *
 * For positive order (n > 0): V_CSTR > V_PFR for same conversion
 * For zero order (n = 0): V_CSTR = V_PFR
 * For negative order (n < 0, auto-catalytic): V_CSTR < V_PFR
 *
 * Closed form for first-order:
 *   V_CSTR/V_PFR = X / [(1-X) * ln(1/(1-X))]
 *
 * @param order_n     Reaction order
 * @param conversion  X
 * @param Da          Damköhler number (k * C_A0^{n-1} * τ for PFR)
 * @return            V_CSTR / V_PFR
 *
 * Complexity: O(1) for integer orders, O(n_iter) for non-integer via numerical
 * Theorem: For n>0, PFR always needs less volume than CSTR for same conversion.
 */
double cstr_pfr_volume_ratio_nth(double order_n, double conversion, double Da);

/**
 * @brief Calculate the CSTR volume for n-th order (general)
 *
 * Uses Newton's method on design equation:
 *   τ_CSTR = X / (k * C_A0^{n-1} * (1-X)^n)
 * Equivalent to the explicit formulas for integer orders.
 *
 * @param k          Rate constant
 * @param C_A0       Inlet concentration [mol/m³]
 * @param v0         Volumetric flow [m³/s]
 * @param X          Target conversion
 * @param order_n    Reaction order
 * @return           V_CSTR [m³]
 */
double cstr_volume_nth_order(double k, double C_A0, double v0,
                              double X, double order_n);

/**
 * @brief Calculate the PFR volume for n-th order (general)
 *
 * V_PFR = (F_A0 / (k * C_A0^n)) * integral
 *
 * For n=1: V = F_A0 / (k * C_A0) * ln(1/(1-X)) = v0/k * ln(1/(1-X))
 * For n=2: V = F_A0 / (k * C_A0²) * X/(1-X) = v0/(k*C_A0) * X/(1-X)
 * For general n≠1: V = F_A0/(k*C_A0^n) * [1-(1-X)^{1-n}]/(1-n)
 *
 * Uses Simpson's rule for non-integer orders.
 */
double pfr_volume_nth_order(double k, double C_A0, double v0,
                             double X, double order_n, int n_intervals);

/* ==========================================================================
 * L6: Reactor Network Optimization
 * ========================================================================== */

/**
 * @brief Optimal feed distribution for two parallel PFRs
 *
 * Given two PFRs of equal volume processing the same feed, what fraction
 * of feed should go to each to maximize total conversion?
 *
 * For first-order: equal split is optimal.
 * For n>1: more feed to reactor with higher residence time.
 *
 * @param tau1, tau2      Space times of reactors 1 and 2 [s]
 * @param k               Rate constant
 * @param order_n         Reaction order
 * @param split_opt       Output: optimal split fraction to reactor 1
 * @return                Maximum total conversion
 */
double parallel_pfr_optimal_split(double tau1, double tau2, double k,
                                   double order_n, double *split_opt);

/**
 * @brief CSTR + PFR in series — optimal ordering
 *
 * For n>0: PFR before CSTR gives higher overall conversion.
 * For n<0 (autocatalytic): CSTR before PFR gives higher conversion.
 *
 * @param k               Rate constant
 * @param C_A0            Inlet concentration [mol/m³]
 * @param tau1            Space time of first reactor [s]
 * @param tau2            Space time of second reactor [s]
 * @param order_n         Reaction order
 * @param pfr_first       True: PFR→CSTR, False: CSTR→PFR
 * @return                Overall conversion X
 */
double cstr_pfr_series_conversion(double k, double C_A0, double tau1,
                                   double tau2, double order_n, bool pfr_first);

/**
 * @brief PFR with recycle — conversion calculation
 *
 * The recycle reactor (PFR with product recycle) behaves between
 * PFR (R=0) and CSTR (R→∞).
 *
 * Conversion with recycle ratio R:
 *   X = (1 - exp(-Da*(1+R))) / (1 + R - R*exp(-Da*(1+R)))
 *   where Da = k * τ / (1+R) for first order
 *
 * @param k              Rate constant [1/s]
 * @param tau            Total space time (including recycle) [s]
 * @param R              Recycle ratio (recycled/new feed volumetric ratio)
 * @return               Conversion X
 */
double recycle_pfr_conversion_first_order(double k, double tau, double R);

/* ==========================================================================
 * L6: Multiple Reactions — Product Distribution
 * ========================================================================== */

/**
 * @brief Series reaction A→B→C: optimal space time for max B
 *
 * For CSTR: τ_opt = 1/sqrt(k1*k2)
 * For PFR:  τ_opt = ln(k2/k1) / (k2 - k1)  when k1 ≠ k2
 *
 * @param k1          Rate constant A→B [1/s]
 * @param k2          Rate constant B→C [1/s]
 * @param C_A0        Inlet A [mol/m³]
 * @param is_cstr     True for CSTR, false for PFR
 * @return            τ_opt [s] optimal space time for maximum B
 */
double series_reaction_optimal_tau(double k1, double k2, bool is_cstr);

/**
 * @brief Maximum yield of intermediate B for series reaction in CSTR
 *
 * C_B_max/C_A0 = k1/k2 * 1/[(sqrt(k2/k1) + 1)²] (CSTR approximation)
 */
double series_cstr_max_yield_B(double k1, double k2);

/**
 * @brief Maximum yield of intermediate B for series reaction in PFR
 */
double series_pfr_max_yield_B(double k1, double k2);

/**
 * @brief Parallel reactions — optimal reactor type
 *
 * A → B (desired, order alpha1) and A → C (undesired, order alpha2)
 *
 * If alpha1 > alpha2: use PFR or batch (keep C_A high)
 * If alpha1 < alpha2: use CSTR (keep C_A low)
 * If alpha1 = alpha2: reactor type doesn't matter (selectivity = k1/k2 constant)
 *
 * @param k1          Rate constant desired [appropriate units]
 * @param k2          Rate constant undesired
 * @param alpha1      Order for desired reaction
 * @param alpha2      Order for undesired reaction
 * @param C_A0        Inlet A [mol/m³]
 * @param tau         Space time [s]
 * @param v0          Volumetric flow [m³/s]
 * @param is_pfr      True for PFR, false for CSTR
 * @return            Overall yield of B
 */
double parallel_reaction_yield(double k1, double k2, double alpha1,
                                double alpha2, double C_A0, double tau,
                                double v0, bool is_pfr);

/* ==========================================================================
 * L2: Core Concepts — Reactor Efficiency Metrics
 * ========================================================================== */

/**
 * @brief Reactor utilization index
 *
 * η = X_actual / X_ideal
 *
 * where X_ideal is the conversion for an ideal PFR with the same τ.
 *
 * @param X_actual     Actual conversion achieved
 * @param X_ideal_pfr  PFR conversion for same conditions
 * @return             η (0 to 1, higher is better)
 */
double reactor_utilization_index(double X_actual, double X_ideal_pfr);

/**
 * @brief Reactor productivity [mol/(m³·s)]
 *
 * Productivity = F_A0 * X / V
 *
 * Measures the rate of product formation per unit reactor volume.
 */
double reactor_productivity(double molar_feed_A, double conversion,
                             double volume);

/**
 * @brief Capital cost proxy: volume-based cost index
 *
 * Cost ~ V^0.6 (typical process engineering scaling)
 */
double reactor_cost_index(double volume, double reference_volume,
                           double reference_cost);

#endif /* REACTOR_COMPARISON_H */
