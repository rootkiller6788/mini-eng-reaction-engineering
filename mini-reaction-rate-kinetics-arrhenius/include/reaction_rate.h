/**
 * @file reaction_rate.h
 * @brief Reaction Rate Definitions, Rate Laws, and Order Analysis
 *
 * The reaction rate r is defined as the rate of change of concentration:
 *
 * For reaction aA + bB -> products:
 *   r = -(1/a)*d[A]/dt = -(1/b)*d[B]/dt = k * [A]^alpha * [B]^beta
 *
 * where alpha, beta are the partial orders with respect to A and B,
 * and n = alpha + beta is the overall reaction order.
 *
 * Elementary reactions have alpha = a, beta = b (molecularity = order).
 * Non-elementary reactions may have fractional orders or complex kinetics.
 *
 * This module implements:
 *   - Rate law evaluation for orders 0, 1, 2, n
 *   - Reaction order determination methods
 *   - Half-life formulas for each order
 *   - Conversion-based rate expressions
 *
 * Reference: Levenspiel, Chemical Reaction Engineering, 3rd Ed, Ch. 3
 *            Fogler, Elements of Chemical Reaction Engineering, 5th Ed, Ch. 3
 */

#ifndef REACTION_RATE_H
#define REACTION_RATE_H

#include <stddef.h>

/* ===================================================================
 * L1: Core Definitions
 * =================================================================== */

/**
 * Rate law specification for a single reaction.
 *
 * Supports both power-law and elementary rate forms:
 *   Power-law:    r = k * [A]^alpha * [B]^beta * ... * [Z]^omega
 *   Elementary:   r = k * [A]^a * [B]^b  (stoichiometric coefficients)
 *
 * The overall order n is the sum of all partial orders.
 */
typedef struct {
    double k;              /* Rate constant */
    int    n_species;      /* Number of reactant species */
    double *orders;        /* Partial orders [n_species] */
    double *stoich_coeffs; /* Stoichiometric coefficients [n_species] */
    int    is_elementary;  /* 1 if elementary, 0 if empirical */
    double overall_order;  /* Sum of partial orders */
} RateLaw;

/**
 * Concentration state for a reacting system.
 */
typedef struct {
    double *C;       /* Concentrations [mol/m^3 or mol/dm^3] */
    int     n_spec;  /* Number of chemical species */
    double  T;       /* Temperature [K] */
} ConcentrationState;

/**
 * Reaction progress variables.
 */
typedef struct {
    double conversion;     /* X = (N_A0 - N_A)/N_A0, dimensionless */
    double extent;         /* xi = (N_i - N_i0)/nu_i [mol] */
    double yield;          /* N_P/(N_A0 - N_A), selectivity to product P */
    double selectivity;    /* Instantaneous dC_P/(-dC_A) */
} ReactionProgress;

/**
 * Order determination data: integrated concentration-time data.
 */
typedef struct {
    double *time;     /* Time array [s] */
    double *C_A;      /* Concentration of limiting reactant */
    size_t  n;        /* Number of data points */
    double  C_A0;     /* Initial concentration */
} OrderData;

/* ===================================================================
 * L2: Core Concepts -- Rate Law Evaluation
 * =================================================================== */

/**
 * Evaluate reaction rate from rate law and concentrations.
 *
 * r = k * prod([C_i]^order_i)
 *
 * This is the central calculation in reaction engineering --
 * given a rate law and the current state, compute the
 * instantaneous reaction rate.
 *
 * @param law Rate law specification
 * @param state Current concentrations
 * @param rate Output rate [concentration/time units]
 * @return 0 on success, -1 if species index mismatch
 */
int reaction_rate_evaluate(const RateLaw *law,
                            const ConcentrationState *state,
                            double *rate);

/**
 * Evaluate rate for elementary reaction from stoichiometry.
 *
 * For aA + bB -> ...: r = k * [A]^a * [B]^b
 * Where a, b are the stoichiometric coefficients directly.
 * This is valid only for elementary (single-step) reactions.
 *
 * @param k Rate constant
 * @param C_A Concentration of species A
 * @param C_B Concentration of species B
 * @param order_A Stoichiometric coefficient of A
 * @param order_B Stoichiometric coefficient of B
 * @return Reaction rate (positive quantity)
 */
double reaction_rate_elementary(double k, double C_A, double C_B,
                                 double order_A, double order_B);

/**
 * Evaluate for nth-order single-reactant: r = k * [A]^n.
 *
 * This covers the most common empirical rate laws:
 *   n = 0: zero-order (saturated catalyst, photochemical)
 *   n = 1: first-order (unimolecular decay, radioactivity)
 *   n = 2: second-order (bimolecular, dimerization)
 *   n = fractional: complex mechanisms (e.g., 0.5 for H2+Br2)
 *
 * @param k Rate constant
 * @param C_A Concentration of reactant
 * @param n Reaction order
 * @return Rate, or -1.0 if C_A <= 0 and n is non-integer (domain error)
 */
double reaction_rate_nth_order(double k, double C_A, double n);

/**
 * Evaluate rate in terms of conversion X.
 *
 * For constant-volume batch reactor, A -> products:
 *   C_A = C_A0 * (1 - X)
 *   r_A = k * f(C_A0, X)  depending on order
 *
 * @param k Rate constant
 * @param C_A0 Initial concentration
 * @param X Conversion (0 to 1)
 * @param n Reaction order
 * @return Rate at conversion X
 */
double reaction_rate_from_conversion(double k, double C_A0,
                                      double X, double n);

/* ===================================================================
 * L3: Engineering Quantities -- Half-lives
 * =================================================================== */

/**
 * Compute half-life for nth-order reaction (n != 1).
 *
 * t_{1/2} = (2^(n-1) - 1) / (k * (n-1) * C_A0^(n-1))
 *
 * Special cases:
 *   n=0: t_{1/2} = C_A0/(2k)
 *   n=1: t_{1/2} = ln(2)/k          (independent of C_A0)
 *   n=2: t_{1/2} = 1/(k*C_A0)
 *
 * The dependence (or independence) of half-life on initial
 * concentration is a classic diagnostic for reaction order.
 *
 * @param k Rate constant
 * @param C_A0 Initial concentration
 * @param n Reaction order
 * @return Half-life [s], -1.0 if invalid parameters
 */
double reaction_half_life(double k, double C_A0, double n);

/**
 * Compute fractional life: time to reach fraction f remaining.
 *
 * t_f = [f^(1-n) - 1] / [k*(n-1)*C_A0^(n-1)]  for n != 1
 * t_f = -ln(f)/k                                for n == 1
 *
 * Useful for shelf-life: t_90 = time for 10% degradation (f=0.9).
 * For first-order: t_90 = 0.10536/k
 *
 * @param k Rate constant
 * @param C_A0 Initial concentration
 * @param n Reaction order
 * @param f Fraction remaining (f=0.9 for 10% loss)
 * @return Time [s], -1.0 if invalid
 */
double reaction_fractional_life(double k, double C_A0, double n, double f);

/**
 * Conversion as a function of time for nth-order batch.
 *
 * For n != 1:
 *   C_A^(1-n) = C_A0^(1-n) - k*(1-n)*t
 *   1 - X = [1 - k*(n-1)*C_A0^(n-1)*t]^(1/(1-n))
 *
 * For n == 1:
 *   1 - X = exp(-k*t)
 *
 * @param k Rate constant
 * @param C_A0 Initial concentration
 * @param n Reaction order
 * @param t Time [s]
 * @return Conversion X (0 to 1), -1.0 if invalid
 */
double reaction_conversion_at_time(double k, double C_A0,
                                    double n, double t);

/* ===================================================================
 * L5: Engineering Methods -- Order Determination
 * =================================================================== */

/**
 * Determine reaction order using the differential method.
 *
 * From r = k*C_A^n, take logs: ln(r) = ln(k) + n*ln(C_A).
 * Plot ln(r) vs ln(C_A): slope = n.
 *
 * Requires rate data at different concentrations.
 * Rate can be estimated from concentration-time data by
 * numerical differentiation.
 *
 * @param C_A Array of concentrations
 * @param r Array of reaction rates at those concentrations
 * @param n_pts Number of data points
 * @param order_out Fitted reaction order
 * @param k_out Fitted rate constant
 * @param r2_out R-squared of linear fit
 * @return 0 on success, -1 if n_pts < 2
 */
int reaction_order_differential(const double *C_A, const double *r,
                                 size_t n_pts, double *order_out,
                                 double *k_out, double *r2_out);

/**
 * Determine reaction order using the half-life method.
 *
 * For nth-order: t_{1/2} is proportional to C_A0^(1-n).
 * Plot ln(t_{1/2}) vs ln(C_A0): slope = 1-n.
 *
 * Requires multiple experiments at different initial concentrations,
 * measuring the half-life for each.
 *
 * @param C_A0_array Initial concentrations from multiple runs
 * @param t_half_array Measured half-lives
 * @param n_runs Number of experimental runs
 * @param order_out Fitted reaction order n
 * @param r2_out R-squared of linear fit
 * @return 0 on success
 */
int reaction_order_half_life(const double *C_A0_array,
                              const double *t_half_array,
                              size_t n_runs, double *order_out,
                              double *r2_out);

/**
 * Determine order using the integral method with linearity test.
 *
 * Test which integrated form gives the best straight line:
 *   n=0: C_A vs t        (linear)
 *   n=1: ln(C_A) vs t    (linear)
 *   n=2: 1/C_A vs t      (linear)
 *
 * Returns the order that gives the highest R-squared.
 *
 * @param data Concentration-time data
 * @param best_order Output: order (0, 1, or 2) with best fit
 * @param best_r2 Output: R-squared of best fit
 * @param best_k Output: rate constant from best fit
 * @return 0 on success
 */
int reaction_order_integral(const OrderData *data,
                             double *best_order, double *best_r2,
                             double *best_k);

/* ===================================================================
 * L6: Engineering Problems -- Complex Kinetics
 * =================================================================== */

/**
 * Evaluate reversible first-order reaction A <-> B.
 *
 * Forward: A -> B, rate = k_f * C_A
 * Reverse: B -> A, rate = k_r * C_B
 * Net:     -dC_A/dt = k_f*C_A - k_r*C_B
 *
 * At equilibrium: K_eq = k_f/k_r = C_B_eq/C_A_eq
 *
 * @param k_f Forward rate constant
 * @param k_r Reverse rate constant
 * @param C_A Current concentration of A
 * @param C_B Current concentration of B
 * @param net_rate Output: -dC_A/dt
 * @param equilibrium_conv Output: equilibrium conversion
 * @return 0 on success
 */
int reaction_rate_reversible(double k_f, double k_r,
                              double C_A, double C_B,
                              double *net_rate, double *equilibrium_conv);

/**
 * Rates for parallel reactions: A -> B (k1), A -> C (k2).
 *
 * Both first-order in A.
 *   dC_A/dt = -(k1+k2)*C_A
 *   dC_B/dt = k1*C_A
 *   dC_C/dt = k2*C_A
 *
 * Instantaneous selectivity: S_B/C = k1/k2 = (dC_B/dt)/(dC_C/dt)
 * This is constant (temperature-dependent via Arrhenius).
 *
 * @param k1 Rate constant for A->B
 * @param k2 Rate constant for A->C
 * @param C_A Current concentration of A
 * @param rate_A Output: -dC_A/dt
 * @param rate_B Output: dC_B/dt
 * @param rate_C Output: dC_C/dt
 * @param selectivity Output: k1/k2
 */
void reaction_rate_parallel(double k1, double k2, double C_A,
                             double *rate_A, double *rate_B,
                             double *rate_C, double *selectivity);

/**
 * Rates for series/consecutive reactions: A -> B -> C.
 *
 *   dC_A/dt = -k1*C_A
 *   dC_B/dt = k1*C_A - k2*C_B
 *   dC_C/dt = k2*C_B
 *
 * The intermediate B goes through a maximum at:
 *   t_max = ln(k2/k1)/(k2-k1)
 *
 * This is the classic problem of maximizing intermediate yield.
 *
 * @param k1 Rate constant A->B
 * @param k2 Rate constant B->C
 * @param C_A, C_B, C_C Current concentrations
 * @param rate_A, rate_B, rate_C Output rates
 * @param t_max_B Output: time when B reaches maximum
 * @param max_C_B Output: maximum concentration of B (C_A0=1 basis)
 */
void reaction_rate_series(double k1, double k2,
                           double C_A, double C_B, double C_C,
                           double *rate_A, double *rate_B, double *rate_C,
                           double *t_max_B, double *max_C_B);

#endif /* REACTION_RATE_H */
