/**
 * @file energy_balance.h
 * @brief Energy balance for chemical reactors — adiabatic, non-isothermal, stability
 *
 * Reference: Levenspiel (1999), Ch. 8 — Temperature and pressure effects
 *            Fogler (2016), Ch. 11-13 — Non-isothermal reactor design
 *            van Heerden (1953), "Autothermic processes", Ind. Eng. Chem.
 *
 * L1 Definitions: Adiabatic temperature rise, heat generation/removal, ignition point
 * L2 Core Concepts: Thermal runaway, multiple steady states, parametric sensitivity
 * L3 Engineering Quantities: Heat transfer coefficient U [W/(m²·K)], ΔH_rxn
 * L4 Conservation Laws: Energy balance → dT/dt or axial T profile
 * L5 Engineering Methods: Steady-state multiplicity analysis, stability criterion
 * L6 Engineering Problems: CSTR ignition/extinction, PFR hot spot prediction
 *
 * Course mapping:
 *   MIT 10.37 — Non-isothermal reactor design
 *   Stanford CHEMENG 170 — Energy balances
 *   Purdue CHE 597 — Reactor stability and dynamics
 *   TU Munich MW 0854 — Thermal reactor safety
 *   ETH 151-0111 — Heat transfer in reacting systems
 */

#ifndef ENERGY_BALANCE_H
#define ENERGY_BALANCE_H

#include "ideal_reactor.h"

/* ==========================================================================
 * L1: Key Definitions and Basic Quantities
 * ========================================================================== */

/** Physical constants */
#define GAS_CONSTANT_R    8.314462618   /**< R [J/(mol·K)] universal gas constant */
#define BOLTZMANN_CONST   1.380649e-23  /**< k_B [J/K] */
#define PLANCK_CONST      6.62607015e-34/**< h [J·s] */

/**
 * @brief Adiabatic temperature rise for complete conversion
 *
 * ΔT_ad = (-ΔH_rxn) * C_A0 / (ρ * Cp)
 *
 * @param heat_of_reaction   -ΔH_rxn [J/mol] positive for exothermic
 * @param conc_A0            C_A0 [mol/m³]
 * @param density            ρ [kg/m³]
 * @param heat_capacity      Cp [J/(kg·K)]
 * @return                   ΔT_ad [K]
 *
 * Theorem: For adiabatic operation, X = (T - T0) / ΔT_ad (linear relationship).
 */
double adiabatic_temperature_rise(double heat_of_reaction, double conc_A0,
                                   double density, double heat_capacity);

/**
 * @brief Conversion from temperature for adiabatic operation
 *
 * X = (T - T0) / ΔT_ad
 *
 * Only valid for adiabatic reactor with constant Cp and ΔH_rxn.
 */
double adiabatic_conversion_from_temperature(double T, double T0,
                                              double delta_T_ad);

/**
 * @brief Temperature from conversion for adiabatic operation
 */
double adiabatic_temperature_from_conversion(double X, double T0,
                                              double delta_T_ad);

/* ==========================================================================
 * L2: Heat Generation and Removal Curves (CSTR)
 * ========================================================================== */

/**
 * @brief Heat generation rate in a CSTR
 *
 * Q_gen = (-ΔH_rxn) * (-r_A) * V = (-ΔH_rxn) * F_A0 * X
 *
 * For first-order: Q_gen(T) = (-ΔH_rxn) * F_A0 * [k(T)*tau / (1 + k(T)*tau)]
 *
 * @param reactor        CSTR with kinetics
 * @param feed           Inlet conditions
 * @return               Q_gen [W]
 */
double cstr_heat_generation(const IdealReactor *reactor, const ReactorFeed *feed);

/**
 * @brief Heat removal rate in a CSTR
 *
 * Q_rem = v0 * ρ * Cp * (T - T0) + U * A * (T - T_c)
 *
 * First term: sensible heat of flowing stream
 * Second term: heat transfer to coolant
 *
 * @param reactor        Reactor with heat transfer parameters
 * @param feed           Inlet conditions
 * @param T              Reactor temperature [K]
 * @return               Q_rem [W]
 */
double cstr_heat_removal(const IdealReactor *reactor, const ReactorFeed *feed,
                          double T);

/**
 * @brief Heat capacity of reaction mixture (simple mixing rule)
 *
 * Cp_mix = Σ y_i * Cp_i
 *
 * @param cp_array       Array of component Cp values [J/(mol·K)]
 * @param mole_frac       Array of mole fractions (length n_comp)
 * @param n_comp         Number of components
 * @return               Cp_mix [J/(mol·K)]
 */
double mixture_heat_capacity(const double *cp_array, const double *mole_frac,
                              int n_comp);

/* ==========================================================================
 * L5: Steady-State Multiplicity in CSTR
 * ========================================================================== */

/**
 * @brief Find steady-state temperatures for a non-isothermal CSTR
 *
 * Solves Q_gen(T) = Q_rem(T) by scanning plus root refinement.
 *
 * A CSTR with exothermic reaction can have 1 or 3 steady states:
 *   Low T:  reaction-limited (low conversion)
 *   Mid T:  unstable (ignition/extinction point)
 *   High T: heat-transfer-limited (high conversion)
 *
 * @param reactor     CSTR with energy parameters
 * @param feed        Inlet conditions
 * @param T_min       Minimum temperature to scan [K]
 * @param T_max       Maximum temperature to scan [K]
 * @param T_soln      Output array for steady-state temperatures (max 3)
 * @param n_soln      Output: number of steady states found (1 or 3)
 * @param n_scan      Number of scanning intervals
 *
 * Complexity: O(n_scan)
 * Theorem: van Heerden (1953) — ignition/extinction hysteresis.
 */
void cstr_steady_state_temperatures(const IdealReactor *reactor,
                                     const ReactorFeed *feed,
                                     double T_min, double T_max,
                                     double *T_soln, int *n_soln,
                                     int n_scan);

/**
 * @brief Slope criterion for CSTR stability
 *
 * Stable steady state requires: dQ_rem/dT > dQ_gen/dT
 *
 * @param reactor     CSTR
 * @param feed        Inlet conditions
 * @param T           Steady-state temperature [K]
 * @return            True if the steady state is stable
 */
bool cstr_stability_check(const IdealReactor *reactor, const ReactorFeed *feed,
                           double T);

/**
 * @brief CSTR ignition temperature
 *
 * The lowest inlet temperature at which the reactor jumps to the
 * high-conversion (ignited) steady state.
 */
double cstr_ignition_temperature(const IdealReactor *reactor,
                                  const ReactorFeed *feed,
                                  double T_range_min, double T_range_max,
                                  int n_scan);

/**
 * @brief CSTR extinction temperature
 *
 * The highest inlet temperature at which the reactor can sustain
 * the high-conversion steady state before dropping to low conversion.
 */
double cstr_extinction_temperature(const IdealReactor *reactor,
                                    const ReactorFeed *feed,
                                    double T_range_min, double T_range_max,
                                    int n_scan);

/* ==========================================================================
 * L6: PFR Energy Balance — Axial Temperature Profile
 * ========================================================================== */

/**
 * @brief Compute adiabatic PFR temperature profile
 *
 * Since X and T are linearly related in adiabatic operation:
 *   T(z) = T0 + ΔT_ad * X(z)
 *
 * For first-order reaction in adiabatic PFR:
 *   dX/dz = (A_c/F_A0) * k(T) * C_A0 * (1-X)
 *   T = T0 + ΔT_ad * X
 *
 * Uses RK4 integration along the reactor length.
 *
 * @param reactor    PFR with kinetics
 * @param feed       Inlet conditions
 * @param density    ρ [kg/m³]
 * @param Cp         Heat capacity [J/(kg·K)]
 * @param T_profile  Output temperature array [K] (length n_steps+1)
 * @param X_profile  Output conversion array (length n_steps+1)
 * @param n_steps    Number of axial steps
 * @return           Final conversion at reactor outlet
 */
double pfr_adiabatic_profile(const IdealReactor *reactor,
                              const ReactorFeed *feed,
                              double density, double Cp,
                              double *T_profile, double *X_profile,
                              int n_steps);

/**
 * @brief PFR with heat exchange — temperature profile with cooling/heating
 *
 * dT/dV = [(-ΔH_rxn)*(-r_A) - U*a*(T-T_c)] / (F_A0 * Σ θ_i * Cp_i)
 *
 * where a = heat transfer area per unit volume = 4/D for cylindrical tube.
 *
 * @param reactor    PFR with heat transfer params
 * @param feed       Inlet conditions
 * @param T_profile  Output temperature array (length n_steps+1)
 * @param X_profile  Output conversion array (length n_steps+1)
 * @param n_steps    Number of steps
 * @return           Final conversion
 */
double pfr_non_adiabatic_profile(const IdealReactor *reactor,
                                  const ReactorFeed *feed,
                                  double *T_profile, double *X_profile,
                                  int n_steps);

/**
 * @brief Parametric sensitivity — detect hot spot
 *
 * Returns the maximum temperature along the PFR (hot spot).
 * Critical for reactor safety analysis.
 *
 * @param reactor    PFR
 * @param feed       Inlet conditions
 * @param n_steps    Axial resolution
 * @return           T_max [K]
 */
double pfr_hot_spot_temperature(const IdealReactor *reactor,
                                 const ReactorFeed *feed, int n_steps);

/* ==========================================================================
 * L3: Engineering Quantities — Heat transfer in reactors
 * ========================================================================== */

/**
 * @brief Overall heat transfer coefficient estimate for jacketed CSTR
 *
 * U = 1 / (1/h_i + d_wall/k_wall + 1/h_o)
 *
 * @param h_inside   Inside film coefficient [W/(m²·K)]
 * @param h_outside  Outside (jacket) film coefficient [W/(m²·K)]
 * @param wall_thick Wall thickness [m]
 * @param k_wall     Wall thermal conductivity [W/(m·K)]
 * @return           U [W/(m²·K)]
 */
double overall_heat_transfer_coeff(double h_inside, double h_outside,
                                    double wall_thick, double k_wall);

/**
 * @brief Inside heat transfer coefficient for agitated vessel
 *
 * Nu = h_i * D_t / k = 0.36 * Re^{2/3} * Pr^{1/3} * (μ/μ_w)^{0.14}
 *
 * (Chilton-Colburn analogy for jacketed stirred tanks)
 *
 * @param impeller_diam  D_i [m]
 * @param rpm            Revolutions per minute
 * @param density        ρ [kg/m³]
 * @param viscosity      μ [Pa·s]
 * @param conductivity   k [W/(m·K)]
 * @param heat_capacity  Cp [J/(kg·K)]
 * @param tank_diam      D_t [m]
 * @return               h_i [W/(m²·K)]
 */
double stirred_tank_heat_transfer_coeff(double impeller_diam, double rpm,
                                          double density, double viscosity,
                                          double conductivity,
                                          double heat_capacity, double tank_diam);

/**
 * @brief Heat transfer area for jacketed cylindrical reactor
 */
double jacket_heat_transfer_area(double tank_diam, double liquid_height);

/* ==========================================================================
 * L8: Advanced Methods — Thermal runaway criteria
 * ========================================================================== */

/**
 * @brief Semenov criterion for thermal runaway in batch reactors
 *
 * ψ = (Ea/(R*T0²)) * (Q_gen * V) / (U * A)  < 1/e ≈ 0.368 for stability
 *
 * Based on Semenov's thermal explosion theory.
 *
 * @param Ea               Activation energy [J/mol]
 * @param T0               Coolant temperature [K]
 * @param heat_gen_rate    Volumetric heat generation rate [W/m³]
 * @param volume           Reactor volume [m³]
 * @param U                Overall HTC [W/(m²·K)]
 * @param area             Heat transfer area [m²]
 * @return                 Semenov number ψ
 *
 * Theorem: ψ > 1/e → thermal runaway inevitable in adiabatic/semi-adiabatic systems.
 */
double semenov_criterion(double Ea, double T0, double heat_gen_rate,
                          double volume, double U, double area);

/**
 * @brief Time to maximum rate (TMR_ad) for adiabatic runaway
 *
 * TMR_ad = (R * T0²) / (q0 * Ea)
 *
 * where q0 = (dT/dt)_t=0 [K/s] initial self-heating rate.
 * Used in process safety (e.g., according to Stoessel, 2008).
 *
 * @param T0               Initial temperature [K]
 * @param Ea               Activation energy [J/mol]
 * @param initial_dTdt     Initial self-heating rate [K/s]
 * @return                 TMR_ad [s]
 */
double time_to_maximum_rate(double T0, double Ea, double initial_dTdt);

#endif /* ENERGY_BALANCE_H */
