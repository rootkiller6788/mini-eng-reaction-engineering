/**
 * @file rate_integration.h
 * @brief Integrated Rate Laws for Batch Reactor Design
 *
 * Integrating the rate law dC_A/dt = -r_A gives the concentration-time
 * relationship. For power-law kinetics r_A = k*C_A^n, the integrated
 * forms are the foundation of batch reactor design.
 *
 * This module provides:
 *   - Analytical integrated forms (orders 0, 1, 2, n)
 *   - Time-to-conversion calculations
 *   - Batch reactor sizing (volume, residence time)
 *   - Temperature-programmed reaction analysis
 *   - Non-isothermal batch reactor with Arrhenius-coupled energy balance
 *
 * Reference: Levenspiel, Chemical Reaction Engineering, 3rd Ed, Ch. 3-5
 *            Smith, Chemical Engineering Kinetics, 3rd Ed, Ch. 2
 */

#ifndef RATE_INTEGRATION_H
#define RATE_INTEGRATION_H

#include "arrhenius.h"
#include "reaction_rate.h"
#include <stddef.h>

/* ===================================================================
 * L1: Core Definitions for Integrated Kinetics
 * =================================================================== */

/**
 * Analytical solution for concentration vs time in a batch reactor.
 */
typedef struct {
    double C_A;         /* Concentration at time t */
    double X;           /* Conversion at time t */
    double t;           /* Time [s] */
    double k;           /* Rate constant used */
    double C_A0;        /* Initial concentration */
    double order;       /* Reaction order */
    int    analytic;    /* 1 = closed-form solution; 0 = numerical only */
} BatchSolution;

/**
 * Parameters for a non-isothermal batch reactor.
 *
 * Couples the Arrhenius temperature dependence with the energy balance:
 *   dT/dt = (-delta_H_rxn) * r_A * V / (rho * Cp * V) - UA*(T-T_j)/(rho*Cp*V)
 *
 * This coupling creates the possibility of thermal runaway when
 * heat generation exceeds heat removal.
 */
typedef struct {
    ArrheniusParams arrhenius;  /* Reaction kinetics */
    double delta_H_rxn;        /* Enthalpy of reaction [J/mol] (negative=exo) */
    double rho;                /* Density [kg/m^3] */
    double Cp;                 /* Specific heat capacity [J/(kg*K)] */
    double V;                  /* Reactor volume [m^3] */
    double UA;                 /* Overall heat transfer coeff * area [W/K] */
    double T_jacket;           /* Jacket/coolant temperature [K] */
    double C_A0;               /* Initial concentration [mol/m^3] */
    double order;              /* Reaction order */
    double T0;                 /* Initial temperature [K] */
} NonIsothermalBatch;

/**
 * Result of non-isothermal batch simulation at a time point.
 */
typedef struct {
    double t;       /* Time [s] */
    double C_A;     /* Concentration [mol/m^3] */
    double T;       /* Temperature [K] */
    double X;       /* Conversion */
    double k;       /* Rate constant at current T */
    double Q_gen;   /* Heat generation rate [W] */
    double Q_rem;   /* Heat removal rate [W] */
} NonIsothermalPoint;

/* ===================================================================
 * L2: Core Concepts -- Integrated Rate Laws
 * =================================================================== */

/**
 * Zero-order integrated rate law: C_A = C_A0 - k*t.
 *
 * Zero-order kinetics occur when:
 *   - Catalyst surface is saturated
 *   - Photochemical reactions with constant light intensity
 *   - Enzyme reactions at high substrate concentration
 *
 * The reaction proceeds at constant rate until reactant is depleted.
 * Completion time: t_complete = C_A0/k.
 *
 * @param C_A0 Initial concentration
 * @param k Zero-order rate constant [conc/time]
 * @param t Time [s]
 * @param sol Output batch solution
 * @return 0 on success, -1 if t > C_A0/k (negative concentration)
 */
int batch_integrate_zero_order(double C_A0, double k, double t,
                                BatchSolution *sol);

/**
 * First-order integrated rate law: C_A = C_A0 * exp(-k*t).
 *
 * Most common integrated form. Characteristic of:
 *   - Radioactive decay
 *   - Unimolecular decomposition
 *   - Many drug metabolism processes
 *
 * Mathematically the simplest: ln(C_A/C_A0) = -k*t.
 * Half-life is independent of initial concentration: t_1/2 = ln(2)/k.
 *
 * @param C_A0 Initial concentration
 * @param k First-order rate constant [1/time]
 * @param t Time [s]
 * @param sol Output batch solution
 * @return 0 on success
 */
int batch_integrate_first_order(double C_A0, double k, double t,
                                 BatchSolution *sol);

/**
 * Second-order integrated rate law (Type II: 2A->products or A+B->products).
 *
 * For 2A -> products: 1/C_A - 1/C_A0 = 2k*t
 * For A+B -> products (equal initial): 1/C_A - 1/C_A0 = k*t
 *
 * The reciprocal concentration is linear in time, providing a
 * diagnostic for second-order kinetics.
 *
 * @param C_A0 Initial concentration
 * @param k Second-order rate constant [conc^-1*time^-1]
 * @param t Time [s]
 * @param stoichiometric_factor 2 for 2A->prod, 1 for A+B->prod (C_A0=C_B0)
 * @param sol Output batch solution
 * @return 0 on success
 */
int batch_integrate_second_order(double C_A0, double k, double t,
                                  int stoichiometric_factor,
                                  BatchSolution *sol);

/**
 * General nth-order integrated rate law (n != 1).
 *
 * C_A^(1-n) - C_A0^(1-n) = (n-1)*k*t
 *
 * Or in conversion form:
 * (1-X)^(1-n) - 1 = (n-1)*k*C_A0^(n-1)*t
 *
 * This unified formula covers all non-unity orders, though
 * for non-integer n, care must be taken when C_A approaches zero.
 *
 * @param C_A0 Initial concentration
 * @param k nth-order rate constant
 * @param n Reaction order (n != 1, n > 0)
 * @param t Time [s]
 * @param sol Output batch solution
 * @return 0 on success, -1 if n == 1 (use first-order instead)
 */
int batch_integrate_nth_order(double C_A0, double k, double n, double t,
                               BatchSolution *sol);

/* ===================================================================
 * L3: Engineering Quantities -- Time-to-Conversion
 * =================================================================== */

/**
 * Time required to reach conversion X in a constant-volume batch.
 *
 * Zero-order:  t = C_A0*X/k
 * First-order: t = -ln(1-X)/k
 * Second-order: t = X/(k*C_A0*(1-X))  (for 2A->prod or A+B->prod)
 * nth-order:   t = [(1-X)^(1-n) - 1] / [k*(n-1)*C_A0^(n-1)]
 *
 * This is the fundamental batch reactor design equation.
 *
 * @param C_A0 Initial concentration
 * @param k Rate constant
 * @param n Reaction order
 * @param X Desired conversion (0 < X < 1)
 * @param t_out Output: required time [s]
 * @return 0 on success
 */
int batch_time_to_conversion(double C_A0, double k, double n,
                              double X, double *t_out);

/**
 * Batch reactor volume required to produce given annual throughput.
 *
 * V = (annual_production * t_batch) / (C_A0 * X * batches_per_year)
 *
 * where t_batch includes reaction time + downtime (cleaning, filling).
 * This is the key sizing equation for batch chemical processes.
 *
 * @param annual_production Required annual production [mol/yr]
 * @param C_A0 Initial concentration [mol/m^3]
 * @param X Conversion per batch
 * @param t_reaction Reaction time per batch [s]
 * @param t_downtime Non-productive time per batch [s]
 * @param operating_hours_per_year Plant availability [hr/yr]
 * @param volume_out Output: required reactor volume [m^3]
 * @return 0 on success
 */
int batch_reactor_volume(double annual_production, double C_A0,
                          double X, double t_reaction, double t_downtime,
                          double operating_hours_per_year,
                          double *volume_out);

/* ===================================================================
 * L5: Engineering Methods -- Non-isothermal Batch
 * =================================================================== */

/**
 * Single integration step for non-isothermal batch reactor (Euler method).
 *
 * Computes one time step dt, updating C_A and T simultaneously:
 *   dC_A/dt = -k(T)*C_A^n
 *   dT/dt   = [(-delta_H_rxn)*r_A*V - UA*(T-T_j)] / (rho*Cp*V)
 *
 * The coupling between concentration and temperature through the
 * Arrhenius equation makes this system potentially stiff when
 * Ea is large (rapid temperature rise).
 *
 * @param params Reactor parameters
 * @param current Current state (C_A, T)
 * @param dt Time step [s]
 * @param next Output: state after dt
 * @return 0 on success, -1 if T exceeds safe limit (thermal runaway)
 */
int nonisothermal_batch_step(const NonIsothermalBatch *params,
                              const NonIsothermalPoint *current,
                              double dt, NonIsothermalPoint *next);

/**
 * Simulate non-isothermal batch reactor over time.
 *
 * Integrates the coupled ODEs until either:
 *   - Conversion reaches X_target
 *   - Maximum time t_max is reached
 *   - Temperature exceeds T_critical (thermal runaway)
 *
 * Stores intermediate states in the provided array.
 *
 * @param params Reactor parameters
 * @param t_max Maximum simulation time [s]
 * @param dt Time step [s]
 * @param X_target Target conversion (stop criterion)
 * @param T_critical Critical temperature for safety [K]
 * @param states Output array (pre-allocated, size >= t_max/dt + 1)
 * @param max_states Max entries in states array
 * @param n_steps Output: actual number of steps taken
 * @return 0 if X_target reached, 1 if t_max reached, -1 if T_critical exceeded
 */
int nonisothermal_batch_simulate(const NonIsothermalBatch *params,
                                  double t_max, double dt,
                                  double X_target, double T_critical,
                                  NonIsothermalPoint *states,
                                  size_t max_states, size_t *n_steps);

/**
 * Critical ignition temperature from Semenov theory.
 *
 * The Semenov criterion for thermal ignition:
 *   dQ_gen/dT = dQ_rem/dT  at T = T_crit
 *
 * For zero-order Arrhenius heat generation:
 *   Q_gen = V*delta_H_rxn*A*C_A0*exp(-Ea/(R*T))
 *   Q_rem = UA*(T - T_a)
 *
 * The critical condition is:
 *   (Ea/(R*T_crit^2)) * Q_gen(T_crit) = UA
 *
 * This equation is transcendental and must be solved iteratively.
 *
 * @param params Reactor parameters
 * @param T_ambient Ambient/coolant temperature [K]
 * @param T_crit_out Output: critical ignition temperature [K]
 * @param n_iter Number of Newton iterations performed
 * @return 0 if converged, -1 if no solution found
 */
int semonov_critical_temperature(const NonIsothermalBatch *params,
                                  double T_ambient,
                                  double *T_crit_out, int *n_iter);

/**
 * Assess thermal runaway risk using the Semenov number.
 *
 * Semenov number: psi = (Ea/(R*T_a^2)) * (V*delta_H_rxn*A*C_A0/UA)
 *                       * exp(-Ea/(R*T_a))
 *
 * psi > 1/e: ignition possible (multiple steady states may exist)
 * psi < 1/e: safe operation (only one steady state)
 *
 * This dimensionless criterion is fundamental to chemical
 * reactor safety analysis (Barton & Rogers, 1997).
 *
 * @param params Reactor parameters
 * @param T_ambient Ambient temperature [K]
 * @param psi Output: Semenov number
 * @param is_safe Output: 1 if safe, 0 if ignition possible
 * @return 0 on success
 */
int semonov_stability_criterion(const NonIsothermalBatch *params,
                                 double T_ambient,
                                 double *psi, int *is_safe);

/* ===================================================================
 * L6: Engineering Problems -- Temperature-Programmed Kinetics
 * =================================================================== */

/**
 * Simulate temperature-programmed reaction (TPR).
 *
 * Linear temperature ramp: T(t) = T0 + beta*t
 * where beta is the heating rate [K/s].
 *
 * Couples temperature-programmed Arrhenius kinetics with
 * the integrated rate law. The rate constant changes with
 * time through the temperature.
 *
 * This is the basis of thermogravimetric analysis (TGA)
 * and temperature-programmed desorption (TPD).
 *
 * @param C_A0 Initial concentration
 * @param arrhenius Arrhenius parameters
 * @param n Reaction order
 * @param T0 Initial temperature [K]
 * @param beta Heating rate [K/s]
 * @param t_max Maximum time [s]
 * @param n_steps Number of integration steps
 * @param t_out Output time array
 * @param C_out Output concentration array
 * @param T_out Output temperature array
 * @return 0 on success
 */
int batch_temperature_programmed(double C_A0,
                                  const ArrheniusParams *arrhenius,
                                  double n, double T0, double beta,
                                  double t_max, size_t n_steps,
                                  double *t_out, double *C_out,
                                  double *T_out);

#endif /* RATE_INTEGRATION_H */
