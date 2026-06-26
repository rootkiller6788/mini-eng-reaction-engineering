/**
 * @file flame_speed.h
 * @brief Laminar flame speed models and flame thickness
 *
 * L2 Core Concepts:
 *   - Thermal theory: Mallard-Le Chatelier (1883)
 *   - Zeldovich-Frank-Kamenetskii asymptotic theory (1938)
 *   - Power-law correlations (Metghalchi & Keck 1982, Gulder 1984)
 *
 * L5 Engineering Methods:
 *   - Flame speed measurement: spherical bomb, counterflow, Bunsen cone
 *   - Flame thickness from SL and thermal diffusivity
 *   - Pressure and temperature dependence of SL
 */

#ifndef FLAME_SPEED_H
#define FLAME_SPEED_H

#include "flame_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Mallard-Le Chatelier thermal theory for laminar flame speed
 *
 * SL = sqrt( (k * (Tb - Ti) * w_dot) / (rho_u * cp * (Ti - Tu)) )
 *
 * Simplest model; assumes reaction occurs at ignition temperature Ti.
 * Accuracy: ~30% for hydrocarbon-air flames.
 *
 * Reference: Mallard & Le Chatelier, Ann. Mines 4 (1883) 379
 *
 * @param k        Thermal conductivity [W/(m*K)] in reaction zone
 * @param rho_u    Unburned gas density [kg/m3]
 * @param cp       Specific heat [J/(kg*K)]
 * @param tu       Unburned temperature [K]
 * @param ti       Ignition temperature [K]
 * @param tb       Burned temperature [K]
 * @param w_dot    Reaction rate in reaction zone [kg/(m3*s)]
 * @return Laminar burning velocity SL [m/s]
 */
double flame_speed_mallard_le_chatelier(double k, double rho_u, double cp,
                                         double tu, double ti, double tb,
                                         double w_dot);

/**
 * @brief Zeldovich-Frank-Kamenetskii (ZFK) asymptotic flame speed
 *
 * SL = sqrt( 2 * alpha * B * (R*Tu^2/Ea)^2 * (Tb-Tu)^(-2)
 *            * exp(-Ea/(R*Tb)) * (Tb/Tu)^(n) )
 *
 * Uses large activation energy asymptotic analysis.
 * Accuracy: ~10-15% for hydrocarbon-air flames near phi=1.
 *
 * Reference: Zeldovich & Frank-Kamenetskii, Zh. Fiz. Khim. 12 (1938) 100
 *
 * @param alpha    Thermal diffusivity in unburned gas [m2/s]
 * @param B        Pre-exponential factor for reaction rate [1/s]
 * @param ea       Activation energy [J/mol]
 * @param tu       Unburned temperature [K]
 * @param tb       Burned temperature [K]
 * @param n        Temperature exponent in pre-exponential [-]
 * @return Laminar burning velocity SL [m/s]
 */
double flame_speed_zeldovich_fk(double alpha, double B, double ea,
                                  double tu, double tb, double n);

/**
 * @brief Metghalchi & Keck (1982) power-law correlation
 *
 * SL(phi, T, P) = SL_ref * (Tu/Tu_ref)^alpha * (P/P_ref)^beta
 *                  * (1 - 2.1 * f_diluent)
 *
 * Widely used empirical correlation based on spherical bomb experiments.
 * Reference: Metghalchi & Keck, Combust. Flame 48 (1982) 191
 *
 * @param fuel       Fuel type
 * @param phi        Equivalence ratio [-]
 * @param tu         Unburned temperature [K]
 * @param p          Pressure [atm]
 * @return Laminar burning velocity SL [cm/s]
 */
double flame_speed_metghalchi_keck(FuelType fuel, double phi,
                                     double tu, double p);

/**
 * @brief Gulder (1984) correlation for laminar flame speed
 *
 * SL = omega * phi^eta * exp(-xi*(phi - 1.075)^2)
 *
 * Simpler form, widely referenced.
 * Reference: Gulder, Combust. Flame 43 (1984)
 *
 * @param fuel   Fuel type
 * @param phi    Equivalence ratio [-]
 * @return Laminar burning velocity SL [cm/s] at 298 K, 1 atm
 */
double flame_speed_gulder(FuelType fuel, double phi);

/**
 * @brief Laminar flame thickness (thermal definition)
 *
 * deltaL = (Tb - Tu) / max(|dT/dx|)
 *
 * Approximated as: deltaL ~ alpha_u / SL (thermal)
 * Reaction zone: delta_r ~ deltaL / Ze (Zeldovich scaling)
 *
 * @param alpha_u  Thermal diffusivity in unburned gas [m2/s]
 * @param sl       Laminar burning velocity [m/s]
 * @return Laminar flame thickness [m]
 */
double flame_thickness_thermal(double alpha_u, double sl);

/**
 * @brief Reaction zone thickness from Zeldovich scaling
 *
 * delta_r = deltaL / Ze
 *
 * @param delta_l  Laminar flame thickness [m]
 * @param ze       Zeldovich number [-]
 * @return Reaction zone thickness [m]
 */
double flame_thickness_reaction_zone(double delta_l, double ze);

/**
 * @brief Laminar flame speed via mass burning flux
 *
 * SL = m_dot_double_prime / rho_u
 * where m_dot_double_prime = rho_u * SL [kg/(m2*s)]
 *
 * This is the fundamental definition linking mass flux to burning velocity.
 *
 * @param mass_flux  Mass burning flux [kg/(m2*s)]
 * @param rho_u      Unburned density [kg/m3]
 * @return Laminar burning velocity [m/s]
 */
double flame_speed_from_mass_flux(double mass_flux, double rho_u);

/**
 * @brief Temperature dependence of laminar flame speed
 *
 * SL(T) = SL(T_ref) * (T / T_ref)^alpha
 *
 * For hydrocarbon-air: alpha typically 1.5-2.0
 *
 * @param sl_ref    SL at reference temperature [m/s]
 * @param t         Current temperature [K]
 * @param t_ref     Reference temperature [K]
 * @param alpha     Temperature exponent [-]
 * @return SL [m/s] at temperature T
 */
double flame_speed_temperature_correction(double sl_ref, double t,
                                            double t_ref, double alpha);

/**
 * @brief Pressure dependence of laminar flame speed
 *
 * SL(P) = SL(P_ref) * (P / P_ref)^beta
 *
 * For hydrocarbon-air: beta is typically (-0.2) to (-0.5)
 *
 * @param sl_ref    SL at reference pressure [m/s]
 * @param p         Current pressure [Pa]
 * @param p_ref     Reference pressure [Pa]
 * @param beta      Pressure exponent [-]
 * @return SL [m/s] at pressure P
 */
double flame_speed_pressure_correction(double sl_ref, double p,
                                         double p_ref, double beta);

/**
 * @brief Diluent effect on laminar flame speed
 *
 * SL(diluted) = SL(undiluted) * (1 - c * f_diluent)
 *
 * @param sl_undiluted  Undiluted flame speed [m/s]
 * @param f_diluent     Diluent mole fraction [-]
 * @param c             Diluent sensitivity coefficient [-]
 * @return Diluted flame speed [m/s]
 */
double flame_speed_diluent_correction(double sl_undiluted,
                                        double f_diluent, double c);

/**
 * @brief Compute burning velocity from Bunsen cone angle
 *
 * SL = v_unburned * sin(alpha)
 * where alpha is the half-cone angle of the inner flame cone.
 *
 * @param v_unburned  Unburned gas velocity [m/s]
 * @param alpha_deg   Half-cone angle [degrees]
 * @return Laminar burning velocity [m/s]
 */
double flame_speed_bunsen_cone(double v_unburned, double alpha_deg);

/**
 * @brief Compute Markstein length from flame response
 *
 * L_b = Ma * deltaL
 *
 * The Markstein length characterizes the sensitivity of the
 * local burning velocity to flame stretch.
 *
 * @param ma       Markstein number [-]
 * @param delta_l  Laminar flame thickness [m]
 * @return Markstein length [m]
 */
double flame_markstein_length(double ma, double delta_l);

/**
 * @brief Compute flame stretch rate
 *
 * kappa = (1/A) * dA/dt
 *
 * For a spherical flame: kappa = (2/R) * dR/dt
 *
 * @param area          Flame surface area [m2]
 * @param d_area_dt     Rate of change of area [m2/s]
 * @return Flame stretch rate [1/s]
 */
double flame_stretch_rate(double area, double d_area_dt);

/**
 * @brief Compute flame speed under stretch (linear model)
 *
 * SL(kappa) = SL_0 - L_b * kappa
 *
 * @param sl_0    Unstretched laminar burning velocity [m/s]
 * @param l_b     Markstein length [m]
 * @param kappa   Stretch rate [1/s]
 * @return Stretched laminar burning velocity [m/s]
 */
double flame_speed_stretched(double sl_0, double l_b, double kappa);

/**
 * @brief Nonlinear stretch correction (extrapolation to zero stretch)
 *
 * (SL/SL_0)^2 * ln(SL/SL_0)^2 = -2 * L_b * kappa / SL_0
 *
 * Solves iteratively using Newton-Raphson method.
 *
 * @param sl_0    Unstretched laminar burning velocity [m/s]
 * @param l_b     Markstein length [m]
 * @param kappa   Stretch rate [1/s]
 * @param tol     Convergence tolerance [-]
 * @param max_iter Maximum iterations
 * @return Stretched laminar burning velocity [m/s], or -1 on divergence
 */
double flame_speed_stretched_nonlinear(double sl_0, double l_b,
                                         double kappa, double tol,
                                         int max_iter);

#ifdef __cplusplus
}
#endif

#endif /* FLAME_SPEED_H */
