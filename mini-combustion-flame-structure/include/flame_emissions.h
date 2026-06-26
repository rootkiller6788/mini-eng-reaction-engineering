/**
 * @file flame_emissions.h
 * @brief Combustion emissions: NOx, CO, soot, UHC
 *
 * L2 Core Concepts:
 *   - Thermal NOx: Extended Zeldovich mechanism
 *   - Prompt NOx: Fenimore mechanism
 *   - CO oxidation kinetics
 *   - Soot formation pathways
 *
 * L3 Engineering Quantities:
 *   - Emission indices [g/kg_fuel]
 *   - NOx formation rates [ppm/s]
 */

#ifndef FLAME_EMISSIONS_H
#define FLAME_EMISSIONS_H

#include "flame_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Thermal NOx formation rate (Extended Zeldovich mechanism)
 *
 * N2 + O <-> NO + N          (k1f, k1b)
 * N + O2 <-> NO + O          (k2f, k2b)
 * N + OH <-> NO + H          (k3f, k3b)
 *
 * Steady-state N atom: d[NO]/dt = 2 * k1f * [O] * [N2]
 *
 * Rate constants from Hanson & Salimian (1984).
 *
 * @param temperature   Temperature [K]
 * @param o_conc        O radical concentration [mol/m3]
 * @param n2_conc       N2 concentration [mol/m3]
 * @return NO formation rate [mol/(m3*s)]
 */
double flame_nox_thermal_rate(double temperature, double o_conc,
                                double n2_conc);

/**
 * @brief O atom equilibrium concentration
 *
 * [O]_eq = K_O * [O2]^(1/2)
 * K_O = 3.97e5 * T^(-1/2) * exp(-31090/T) [mol^(1/2)/m^(3/2)]
 *
 * @param temperature   Temperature [K]
 * @param o2_conc       O2 concentration [mol/m3]
 * @return Equilibrium O atom concentration [mol/m3]
 */
double flame_o_atom_equilibrium(double temperature, double o2_conc);

/**
 * @brief OH radical equilibrium concentration
 *
 * [OH]_eq = K_OH * [O2]^(1/2) * [H2O]^(1/2)
 *
 * @param temperature   Temperature [K]
 * @param o2_conc       O2 concentration [mol/m3]
 * @param h2o_conc      H2O concentration [mol/m3]
 * @return Equilibrium OH concentration [mol/m3]
 */
double flame_oh_equilibrium(double temperature, double o2_conc,
                              double h2o_conc);

/**
 * @brief Prompt NOx formation rate (Fenimore mechanism)
 *
 * d[NO]/dt = f * k_prompt * [O2]^a * [N2] * [Fuel] * exp(-Ea/RT)
 *
 * Reference: Fenimore (1971), 13th Symp. on Combustion
 *
 * @param temperature   Temperature [K]
 * @param fuel_conc     Fuel concentration [mol/m3]
 * @param o2_conc       O2 concentration [mol/m3]
 * @param n2_conc       N2 concentration [mol/m3]
 * @return Prompt NO formation rate [mol/(m3*s)]
 */
double flame_nox_prompt_rate(double temperature, double fuel_conc,
                               double o2_conc, double n2_conc);

/**
 * @brief Fuel NOx formation rate
 *
 * Fuel-bound nitrogen converts to NO with conversion efficiency eta.
 *
 * @param fuel_n_mass_fraction  Nitrogen mass fraction in fuel [-]
 * @param fuel_mass_flow        Fuel mass flow rate [kg/s]
 * @param conversion_efficiency Nitrogen-to-NO conversion efficiency [-]
 * @return Fuel NOx formation rate [kg/s as NO2 equivalent]
 */
double flame_nox_fuel_rate(double fuel_n_mass_fraction,
                             double fuel_mass_flow,
                             double conversion_efficiency);

/**
 * @brief CO oxidation rate (two-step mechanism)
 *
 * CO + OH <-> CO2 + H   (dominant at high T)
 * CO + O2 -> CO2 + O    (slower)
 *
 * Rate: d[CO]/dt = -k * [CO] * [OH]
 *
 * @param temperature   Temperature [K]
 * @param co_conc       CO concentration [mol/m3]
 * @param oh_conc       OH concentration [mol/m3]
 * @return CO consumption rate [mol/(m3*s)]
 */
double flame_co_oxidation_rate(double temperature, double co_conc,
                                 double oh_conc);

/**
 * @brief Equilibrium CO concentration (water-gas shift)
 *
 * [CO]_eq = [CO2] * [H2] / (Kp * [H2O])
 *
 * Used to determine if CO has reached equilibrium.
 *
 * @param co2_conc   CO2 concentration [mol/m3]
 * @param h2_conc    H2 concentration [mol/m3]
 * @param h2o_conc   H2O concentration [mol/m3]
 * @param kp         Water-gas shift equilibrium constant [-]
 * @return Equilibrium CO concentration [mol/m3]
 */
double flame_co_equilibrium(double co2_conc, double h2_conc,
                              double h2o_conc, double kp);

/**
 * @brief Soot formation tendency (threshold equivalence ratio)
 *
 * Empirical criterion: phi > phi_crit indicates sooting.
 * phi_crit(Hydrocarbon) ~ 1.8 / sqrt(n_carbon)
 *
 * @param fuel   Fuel type
 * @param phi    Equivalence ratio [-]
 * @return 1 if sooting expected, 0 otherwise
 */
int flame_sooting_tendency(FuelType fuel, double phi);

/**
 * @brief Soot yield correlation
 *
 * Y_soot = A * phi^m * P^n * exp(-Ea/RT)
 *
 * Empirical correlation for soot mass yield.
 *
 * @param fuel           Fuel type
 * @param phi            Equivalence ratio [-]
 * @param temperature    Temperature [K]
 * @param pressure       Pressure [Pa]
 * @return Soot yield [g_soot/kg_fuel]
 */
double flame_soot_yield(FuelType fuel, double phi,
                          double temperature, double pressure);

/**
 * @brief Compute emission indices from combustor parameters
 *
 * Uses semi-empirical correlations based on combustor type,
 * equivalence ratio, inlet conditions, and residence time.
 *
 * @param params   Combustor operating parameters
 * @param ei       [out] Emission indices
 * @return 0 on success
 */
int flame_compute_emissions(const CombustorParameters *params,
                              EmissionIndices *ei);

/**
 * @brief Correction for residence time effect on NOx
 *
 * EI_NOx(tau) = EI_NOx(tau_ref) * (tau / tau_ref)^n
 *
 * @param ei_nox_ref   Reference NOx emission index
 * @param tau          Actual residence time [s]
 * @param tau_ref      Reference residence time [s]
 * @param n_exp        Residence time exponent [-]
 * @return Corrected NOx emission index
 */
double flame_nox_residence_time_correction(double ei_nox_ref,
                                             double tau, double tau_ref,
                                             double n_exp);

#ifdef __cplusplus
}
#endif

#endif /* FLAME_EMISSIONS_H */
