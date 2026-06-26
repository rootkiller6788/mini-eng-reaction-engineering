/**
 * @file flame_structure.h
 * @brief Flame zone structure, temperature/species profiles
 *
 * L2 Core Concepts:
 *   - Premixed flame zone structure: preheat, reaction, post-flame
 *   - Diffusion flame structure: Burke-Schumann solution
 *
 * L3 Engineering Quantities:
 *   - Temperature profiles across flames
 *   - Species concentration profiles
 *
 * L5 Engineering Methods:
 *   - 1D flame profile computation
 *   - Reaction progress variable
 */

#ifndef FLAME_STRUCTURE_H
#define FLAME_STRUCTURE_H

#include "flame_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Premixed flame temperature profile (exponential preheat zone)
 *
 * T(eta) = Tu + (Tb - Tu) * exp(eta)      for eta <= 0 (preheat)
 * T(eta) = Tb - (Tb - Tu) * exp(-Ze*eta)  for eta > 0 (reaction/post)
 *
 * where eta = x / deltaL is the normalized spatial coordinate.
 * Ze is the Zeldovich number controlling reaction zone steepness.
 *
 * @param eta       Normalized coordinate [-]
 * @param tu        Unburned temperature [K]
 * @param tb        Burned temperature [K]
 * @param ze        Zeldovich number [-]
 * @return Temperature at position eta [K]
 */
double flame_temperature_premixed_1d(double eta, double tu, double tb,
                                       double ze);

/**
 * @brief Premixed flame heat release rate profile (Gaussian reaction zone)
 *
 * q_dot(eta) = q_dot_max * exp(-(eta/eta_r)^2)
 *
 * where eta_r = 1/Ze is the normalized reaction zone width.
 *
 * @param eta        Normalized coordinate [-]
 * @param q_dot_max  Peak heat release rate [W/m3]
 * @param ze         Zeldovich number [-]
 * @return Heat release rate at position eta [W/m3]
 */
double flame_heat_release_profile(double eta, double q_dot_max, double ze);

/**
 * @brief Reaction progress variable profile
 *
 * c(eta) = (T(eta) - Tu) / (Tb - Tu)
 *
 * c = 0 in unburned gas, c = 1 in burned gas.
 *
 * @param eta   Normalized coordinate [-]
 * @param tu    Unburned temperature [K]
 * @param tb    Burned temperature [K]
 * @param ze    Zeldovich number [-]
 * @return Progress variable c at position eta [-]
 */
double flame_progress_variable(double eta, double tu, double tb, double ze);

/**
 * @brief Compute full temperature profile through a 1D premixed flame
 *
 * Allocates and populates a FlameTemperatureProfile with n_points
 * uniformly distributed over [eta_min, eta_max].
 *
 * @param n_points   Number of profile points
 * @param eta_min    Minimum normalized coordinate [-]
 * @param eta_max    Maximum normalized coordinate [-]
 * @param state      Laminar flame state (provides Tu, Tb, Ze, q_dot_max)
 * @param profile    [out] Allocated and populated profile
 * @return 0 on success, -1 on allocation failure
 */
int flame_compute_temperature_profile(int n_points, double eta_min,
                                       double eta_max,
                                       const LaminarFlameState *state,
                                       FlameTemperatureProfile *profile);

/**
 * @brief Species mass fraction profile in premixed flame
 *
 * Y_F(eta) = Y_F,u * (1 - c(eta))
 * Y_O2(eta) = Y_O2,u * (1 - c(eta))  for lean
 *
 * @param eta           Normalized coordinate [-]
 * @param y_fuel_u      Fuel mass fraction in unburned gas [-]
 * @param y_o2_u        O2 mass fraction in unburned gas [-]
 * @param tu            Unburned temperature [K]
 * @param tb            Burned temperature [K]
 * @param ze            Zeldovich number [-]
 * @param y_fuel        [out] Fuel mass fraction at eta
 * @param y_o2          [out] O2 mass fraction at eta
 */
void flame_species_profile_premixed(double eta, double y_fuel_u,
                                      double y_o2_u, double tu,
                                      double tb, double ze,
                                      double *y_fuel, double *y_o2);

/**
 * @brief Compute product species mole fractions from atom balances
 *
 * For complete combustion of CxHyOz with equivalence ratio phi:
 *
 * Lean (phi <= 1):
 *    n_CO2 = x,  n_H2O = y/2,  n_O2 = a_st*(1/phi - 1),
 *    n_N2 = 3.76*a_st/phi
 *    Sum = x + y/2 + a_st*(1/phi - 1) + 3.76*a_st/phi
 *
 * Rich (phi > 1): Water-gas shift equilibrium,
 *    CO2 + H2 <-> CO + H2O,  Kp(T)
 *    Solve for CO/CO2 and H2/H2O split.
 *
 * @param fuel       Fuel type
 * @param phi        Equivalence ratio [-]
 * @param t          Temperature [K] (for equilibrium constant)
 * @param species    [out] Mole fractions
 * @return 0 on success
 */
int flame_product_species(FuelType fuel, double phi, double t,
                            SpeciesMoleFractions *species);

/**
 * @brief Solve Burke-Schumann diffusion flame
 *
 * Computes flame height and shape for a laminar co-flow jet
 * diffusion flame using the classical Burke-Schumann solution.
 *
 * Solution form:
 *    Z(r,x) = (R_i^2 / R_o^2) * (v_f/v_ox)
 *             + sum_{n=1}^{inf} A_n * J_0(lambda_n * r/R_o)
 *             * exp(-lambda_n^2 * D * x / (v * R_o^2))
 *
 * Flame height: x where Z(0,x) = Z_st
 *
 * @param flame   [in/out] Burke-Schumann flame parameters;
 *                flame_height and flame_width are computed
 * @return 0 on success
 */
int flame_burke_schumann_solve(BurkeSchumannFlame *flame);

/**
 * @brief Mixture fraction at radial position in Burke-Schumann flame
 *
 * @param r       Radial coordinate [m]
 * @param x       Axial coordinate [m]
 * @param flame   Burke-Schumann parameters (must be pre-solved)
 * @return Mixture fraction Z(r,x) [-]
 */
double flame_burke_schumann_Z(double r, double x,
                                const BurkeSchumannFlame *flame);

/**
 * @brief Flame temperature from mixture fraction (fast chemistry)
 *
 * T(Z) = Tu + (T_st - Tu) * (Z/Z_st)                     for Z < Z_st
 * T(Z) = T_st + (T_f - T_st) * ((1-Z)/(1-Z_st))           for Z > Z_st
 *
 * @param z       Local mixture fraction [-]
 * @param z_st    Stoichiometric mixture fraction [-]
 * @param tu      Oxidizer stream temperature [K]
 * @param t_st    Stoichiometric flame temperature [K]
 * @param t_f     Fuel stream temperature [K]
 * @return Temperature at mixture fraction z [K]
 */
double flame_temperature_from_mixture_fraction(double z, double z_st,
                                                 double tu, double t_st,
                                                 double t_f);

/**
 * @brief Determine flame zone at a given spatial position
 *
 * @param eta   Normalized coordinate [-]
 * @param ze    Zeldovich number [-]
 * @return FlameZone enum value
 */
FlameZone flame_determine_zone(double eta, double ze);

/**
 * @brief Equilibrium CO2 dissociation at high temperature
 *
 * CO2 <-> CO + 1/2 O2
 *
 * Computes the fraction of CO2 dissociated at temperature T.
 *
 * @param t         Temperature [K]
 * @param p         Pressure [Pa]
 * @param phi       Equivalence ratio [-]
 * @return Mole fraction of CO in products due to dissociation [-]
 */
double flame_co2_dissociation(double t, double p, double phi);

/**
 * @brief Compute adiabatic flame temperature by energy balance iteration
 *
 * Solves: H_reactants(Tu) = H_products(T_ad)
 * using Newton-Raphson iteration with NASA polynomial enthalpies.
 *
 * @param fuel       Fuel properties
 * @param phi        Equivalence ratio [-]
 * @param tu         Initial temperature [K]
 * @param p          Pressure [Pa]
 * @param tol        Convergence tolerance [K]
 * @param max_iter   Maximum iterations
 * @return Adiabatic flame temperature [K], or -1 on non-convergence
 */
double flame_tad_iterative(const FuelProperties *fuel, double phi,
                             double tu, double p, double tol, int max_iter);

#ifdef __cplusplus
}
#endif

#endif /* FLAME_STRUCTURE_H */
