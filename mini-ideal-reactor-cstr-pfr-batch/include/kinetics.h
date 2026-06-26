/**
 * @file kinetics.h
 * @brief Reaction kinetics: rate laws, Arrhenius equation, complex kinetics
 *
 * Reference: Levenspiel (1999), Ch. 3 — Interpretation of batch reactor data
 *            Fogler (2016), Ch. 3 — Rate laws and stoichiometry
 *            Laidler, "Chemical Kinetics", 3rd Ed. (1987)
 *
 * L1 Definitions: Rate law, rate constant, reaction order, activation energy
 * L2 Core Concepts: Elementary vs. non-elementary, molecularity, mechanism
 * L3 Engineering Quantities: Arrhenius parameters, pre-exponential factors
 * L4 Conservation Laws: Arrhenius as empirical rate law from transition state theory
 * L5 Engineering Methods: Rate law fitting, integral/differential analysis
 *
 * Course mapping:
 *   MIT 10.37 — Chemical kinetics
 *   Stanford CHEMENG 170 — Rate laws and stoichiometry
 *   Michigan AERO 533 — Combustion kinetics
 *   TU Munich MW 0798 — Reaction kinetics
 */

#ifndef KINETICS_H
#define KINETICS_H

#include "ideal_reactor.h"

/* ==========================================================================
 * L1: Rate Law Computation — Fundamental expressions
 * ========================================================================== */

/**
 * @brief Compute rate constant via Arrhenius equation
 *
 * k(T) = A * T^beta * exp(-Ea / (R * T))
 *
 * where:
 *   A   = pre-exponential factor (frequency factor)
 *   Ea  = activation energy [J/mol]
 *   R   = universal gas constant = 8.314462618 J/(mol·K)
 *   T   = absolute temperature [K]
 *   beta = temperature exponent (often 0)
 *
 * @param params   Arrhenius parameters
 * @param T        Temperature [K]
 * @return         k(T) [units depend on reaction order]
 *
 * Theorem: Arrhenius equation — reaction rates increase exponentially with T.
 * Complexity: O(1)
 */
double arrhenius_rate_constant(const ArrheniusParams *params, double T);

/**
 * @brief Modified Arrhenius form using reference temperature
 *
 * k(T) = k(T_ref) * exp[ (Ea/R) * (1/T_ref - 1/T) ]
 *
 * This re-parameterized form is numerically more stable.
 */
double arrhenius_rate_constant_reference(const ArrheniusParams *params,
                                          double T);

/**
 * @brief Generic n-th order rate law
 *
 * -r_A = k * C_A^alpha * C_B^beta
 *
 * @param law      Rate law descriptor
 * @param C_A      Concentration of A [mol/m³]
 * @param C_B      Concentration of B [mol/m³] (use 0 if not relevant)
 * @return         -r_A [mol/(m³·s)] rate of disappearance of A
 *
 * Complexity: O(1)
 */
double rate_law_evaluate(const RateLaw *law, double C_A, double C_B);

/**
 * @brief First-order rate: -r_A = k * C_A
 */
double rate_first_order(double k, double C_A);

/**
 * @brief Second-order rate, type I: -r_A = k * C_A^2
 */
double rate_second_order_type1(double k, double C_A);

/**
 * @brief Second-order rate, type II: -r_A = k * C_A * C_B
 */
double rate_second_order_type2(double k, double C_A, double C_B);

/**
 * @brief Zero-order rate: -r_A = k (independent of concentration)
 */
double rate_zero_order(double k);

/**
 * @brief n-th order rate: -r_A = k * C_A^n
 */
double rate_nth_order(double k, double C_A, double order_n);

/**
 * @brief Rate at given conversion for constant-volume system
 *
 * C_A = C_A0 * (1 - X)
 * C_B = C_B0 - (b/a) * C_A0 * X  (for aA + bB -> products)
 *
 * -r_A(X) = k * [C_A0*(1-X)]^alpha * [C_B0 - (b/a)*C_A0*X]^beta
 */
double rate_at_conversion_const_vol(const RateLaw *law, double C_A0,
                                     double C_B0, double stoich_ratio_ba,
                                     double conversion);

/**
 * @brief Rate at given conversion for variable-volume system
 *
 * C_A = C_A0 * (1-X) / (1 + epsilon_A * X)
 * C_B = (C_B0 - (b/a)*C_A0*X) / (1 + epsilon_A * X)
 */
double rate_at_conversion_var_vol(const RateLaw *law, double C_A0, double C_B0,
                                   double stoich_ratio_ba, double conversion,
                                   double epsilon_A);

/* ==========================================================================
 * L2: Core Concepts — Elementary reactions and molecularity
 * ========================================================================== */

/**
 * @brief Determine if a reaction is elementary from its order
 *
 * An elementary reaction has molecularity equal to its order:
 *   Unimolecular:  A -> products          (order = 1)
 *   Bimolecular:   2A -> products or A+B  (order = 2)
 *   Termolecular:  2A+B, A+B+C, 3A       (order = 3, rare)
 *
 * @param overall_order  n = alpha + beta
 * @return               True if the order suggests elementary reaction
 */
bool is_elementary_order(double overall_order);

/**
 * @brief Transition state theory estimate of pre-exponential factor
 *
 * A ≈ (k_B * T / h) * exp(ΔS‡ / R)
 *
 * where k_B = Boltzmann constant, h = Planck constant,
 * ΔS‡ = entropy of activation.
 *
 * For unimolecular: A ~ 10^13 1/s
 * For bimolecular:  A ~ 10^10 - 10^11 m³/(mol·s)
 *
 * @param T              Temperature [K]
 * @param entropy_act    ΔS‡ [J/(mol·K)]
 * @param molecularity   1, 2, or 3
 * @return               Estimated A [appropriate units]
 *
 * Theorem: Eyring equation from TST.
 */
double transition_state_pre_exponential(double T, double entropy_act,
                                         int molecularity);

/* ==========================================================================
 * L5: Engineering Methods — Arrhenius parameter fitting
 * ========================================================================== */

/**
 * @brief Linear regression for Arrhenius parameters
 *
 * ln(k) = ln(A) - (Ea/R) * (1/T)
 *
 * Given arrays of (T_i, k_i), computes ln(A) and Ea via linear least squares.
 *
 * @param T            Array of temperatures [K] (length n)
 * @param k_obs        Array of observed rate constants (length n)
 * @param n            Number of data points
 * @param ln_A_out     Output: ln(pre-exponential factor)
 * @param Ea_out       Output: activation energy [J/mol]
 * @return             R² goodness of fit (0 to 1)
 *
 * Complexity: O(n)
 */
double arrhenius_fit_linear(const double *T, const double *k_obs, int n,
                             double *ln_A_out, double *Ea_out);

/**
 * @brief Estimate rate constant at a new temperature from fitted parameters
 */
double arrhenius_predict(const ArrheniusParams *params, double T);

/* ==========================================================================
 * L3: Engineering Quantities — Typical kinetic parameters
 * ========================================================================== */

/**
 * @brief Collision theory estimate of bimolecular rate constant
 *
 * k = Z * exp(-Ea/(R*T))
 * where Z = N_A * sigma_AB * sqrt(8*k_B*T/(pi*mu_AB))
 *
 * sigma_AB = collision cross-section, mu_AB = reduced mass
 *
 * @param T               Temperature [K]
 * @param sigma_AB        Collision cross-section [m²]
 * @param mu_AB           Reduced mass [kg/mol]
 * @param Ea              Activation energy [J/mol]
 * @return                Estimated k [m³/(mol·s)]
 */
double collision_theory_rate(double T, double sigma_AB, double mu_AB,
                              double Ea);

/**
 * @brief Half-life calculation for n-th order reaction
 *
 * t_1/2 = (2^{n-1} - 1) / (k * (n-1) * C_A0^{n-1})   for n != 1
 * t_1/2 = ln(2) / k                                      for n = 1
 *
 * @param k         Rate constant
 * @param C_A0      Initial concentration [mol/m³]
 * @param order_n   Reaction order
 * @return          t_1/2 [s]
 */
double half_life_nth_order(double k, double C_A0, double order_n);

/**
 * @brief Time to reach specified conversion for any order (integral method)
 *
 * Uses numerical integration of dt = dX * C_A0 / (-r_A(X)).
 * This is the most general batch reactor time calculation.
 */
double time_to_conversion_general(const RateLaw *kin, double C_A0,
                                   double conversion, int n_intervals);

/* ==========================================================================
 * L8: Advanced Methods — Complex kinetics
 * ========================================================================== */

/**
 * @brief Series reaction kinetics: A -> B -> C (both first-order)
 *
 * Analytical solution:
 *   C_A(t) = C_A0 * exp(-k1 * t)
 *   C_B(t) = C_A0 * k1/(k2-k1) * [exp(-k1*t) - exp(-k2*t)]
 *   C_C(t) = C_A0 * [1 - k2/(k2-k1)*exp(-k1*t) + k1/(k2-k1)*exp(-k2*t)]
 *
 * @param k1          Rate constant for A->B [1/s]
 * @param k2          Rate constant for B->C [1/s]
 * @param C_A0        Initial concentration of A [mol/m³]
 * @param time        Reaction time [s]
 * @param C_A_out     Output: concentration of A
 * @param C_B_out     Output: concentration of B
 * @param C_C_out     Output: concentration of C
 *
 * Theorem: For series reactions, intermediate B goes through a maximum.
 *   t_max = ln(k2/k1) / (k2 - k1)
 */
void series_reaction_first_order(double k1, double k2, double C_A0,
                                  double time, double *C_A_out,
                                  double *C_B_out, double *C_C_out);

/**
 * @brief Time of maximum intermediate concentration for A->B->C
 */
double series_reaction_tmax(double k1, double k2);

/**
 * @brief Maximum intermediate concentration for A->B->C
 */
double series_reaction_Bmax(double k1, double k2, double C_A0);

/**
 * @brief Parallel reaction kinetics: A -> B (k1), A -> C (k2)
 *
 * First-order parallel reactions:
 *   C_A(t) = C_A0 * exp(-(k1+k2)*t)
 *   Yield_B = k1/(k1+k2), Yield_C = k2/(k1+k2)
 *
 * @param k1          Rate constant for pathway to B [1/s]
 * @param k2          Rate constant for pathway to C [1/s]
 * @param C_A0        Initial A [mol/m³]
 * @param time        Time [s]
 * @param C_A_out, C_B_out, C_C_out  Output concentrations
 */
void parallel_reaction_first_order(double k1, double k2, double C_A0,
                                    double time, double *C_A_out,
                                    double *C_B_out, double *C_C_out);

/**
 * @brief Instantaneous selectivity for parallel reactions
 *
 * S_{B/C} = (dC_B/dt) / (dC_C/dt) = k1 / k2  (first-order)
 * S_{B/C} = (k1/k2) * C_A^{alpha1 - alpha2} (general order)
 */
double instantaneous_selectivity(double k1, double k2, double C_A,
                                  double alpha1, double alpha2);

#endif /* KINETICS_H */
