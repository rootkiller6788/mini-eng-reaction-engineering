/**
 * @file flame_stability.h
 * @brief Flame stabilization, blow-off, flashback, extinction
 *
 * L2 Core Concepts:
 *   - Flame stabilization mechanisms: bluff-body, swirl, pilot
 *   - Critical velocity gradient for blow-off (Lewis & von Elbe)
 *   - Flashback criteria (boundary layer, core flow)
 *
 * L5 Engineering Methods:
 *   - Quenching distance computation
 *   - Extinction strain rate for counterflow flames
 *
 * L6 Engineering Problems:
 *   - Gas turbine combustor flame stabilization
 *   - Blow-off limits for aviation combustors
 */

#ifndef FLAME_STABILITY_H
#define FLAME_STABILITY_H

#include "flame_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Critical velocity gradient for blow-off (Lewis & von Elbe)
 *
 * g_crit = 4 * SL / d_quench
 *
 * When the velocity gradient at the burner wall exceeds g_crit,
 * the flame lifts off and eventually blows out.
 *
 * Reference: Lewis & von Elbe, "Combustion, Flames and
 *            Explosions of Gases" (1987)
 *
 * @param sl         Laminar burning velocity [m/s]
 * @param d_quench   Quenching distance [m]
 * @return Critical velocity gradient [1/s]
 */
double flame_blowoff_velocity_gradient(double sl, double d_quench);

/**
 * @brief Quenching distance (minimum gap for flame propagation)
 *
 * d_quench = 2 * deltaL * sqrt( Ze )
 *
 * Two parallel plates separated by less than d_quench
 * will quench the flame.
 *
 * @param delta_l   Laminar flame thickness [m]
 * @param ze        Zeldovich number [-]
 * @return Quenching distance [m]
 */
double flame_quenching_distance(double delta_l, double ze);

/**
 * @brief Flashback velocity in boundary layer
 *
 * V_flashback = SL * (delta_bl / d_quench)
 *
 * Flashback occurs when the burning velocity exceeds the
 * flow velocity in the boundary layer near the wall.
 *
 * @param sl         Laminar burning velocity [m/s]
 * @param delta_bl   Boundary layer thickness [m]
 * @param d_quench   Quenching distance [m]
 * @return Flashback velocity [m/s]
 */
double flame_flashback_velocity(double sl, double delta_bl,
                                  double d_quench);

/**
 * @brief Extinction strain rate for counterflow premixed flame
 *
 * kappa_ext = SL^2 / (2 * alpha_u)
 *
 * When the strain rate exceeds this value, the premixed
 * flame in a counterflow configuration extinguishes.
 *
 * @param sl       Laminar burning velocity [m/s]
 * @param alpha_u  Thermal diffusivity [m2/s]
 * @return Extinction strain rate [1/s]
 */
double flame_extinction_strain_rate(double sl, double alpha_u);

/**
 * @brief Extinction scalar dissipation rate for diffusion flame
 *
 * chi_ext = 2 * Z_st^2 * (1-Z_st)^2 * SL^2 / alpha
 *
 * Based on the S-shaped curve analysis of counterflow diffusion flames.
 *
 * @param sl       Laminar burning velocity [m/s]
 * @param z_st     Stoichiometric mixture fraction [-]
 * @param alpha    Thermal diffusivity [m2/s]
 * @return Extinction scalar dissipation rate [1/s]
 */
double flame_extinction_scalar_dissipation(double sl, double z_st,
                                             double alpha);

/**
 * @brief Blow-off velocity for bluff-body stabilized flame
 *
 * U_bo = SL * (1 + C * (D/d_quench))
 *
 * where D is the bluff-body diameter and C is an empirical constant
 * (typically 2-4 for two-dimensional bluff bodies).
 *
 * Reference: Zukoski & Marble (1956)
 *
 * @param sl         Laminar burning velocity [m/s]
 * @param d_bluff    Bluff body diameter [m]
 * @param d_quench   Quenching distance [m]
 * @param c_empirical Empirical constant [-]
 * @return Blow-off velocity [m/s]
 */
double flame_blowoff_bluff_body(double sl, double d_bluff,
                                  double d_quench, double c_empirical);

/**
 * @brief Residence time for flame stabilization
 *
 * tau_res = L_char / U_inlet
 *
 * For stable combustion: tau_res > tau_chem = deltaL / SL
 *
 * @param l_char    Characteristic length of recirculation zone [m]
 * @param u_inlet   Inlet velocity [m/s]
 * @return Residence time [s]
 */
double flame_residence_time(double l_char, double u_inlet);

/**
 * @brief Chemical time scale
 *
 * tau_chem = deltaL / SL
 *
 * @param delta_l   Laminar flame thickness [m]
 * @param sl        Laminar burning velocity [m/s]
 * @return Chemical time scale [s]
 */
double flame_chemical_time_scale(double delta_l, double sl);

/**
 * @brief Flame stabilization criterion
 *
 * Returns 1 if the combustor is expected to maintain stable
 * combustion, 0 if blow-off is imminent.
 *
 * Criterion: tau_res > tau_chem AND U_inlet < U_bo
 *
 * @param tau_res   Residence time [s]
 * @param tau_chem  Chemical time [s]
 * @param u_inlet   Inlet velocity [m/s]
 * @param u_bo      Blow-off velocity [m/s]
 * @return 1 if stable, 0 if unstable
 */
int flame_stabilization_criterion(double tau_res, double tau_chem,
                                    double u_inlet, double u_bo);

/**
 * @brief Critical Damkohler number for extinction
 *
 * Da_crit = (SL * L_char) / (u_prime * deltaL)
 *
 * For Da < Da_crit, extinction occurs in turbulent flames.
 *
 * @param sl         Laminar burning velocity [m/s]
 * @param l_char     Characteristic length [m]
 * @param u_prime    RMS velocity fluctuation [m/s]
 * @param delta_l    Laminar flame thickness [m]
 * @return Critical Damkohler number [-]
 */
double flame_critical_damkohler(double sl, double l_char,
                                  double u_prime, double delta_l);

/**
 * @brief Thermal quenching parameter
 *
 * Q = (T_wall - Tu) / (Tb - Tu)
 *
 * Q > Q_crit (~0.7) causes flame quenching at cold walls.
 *
 * @param t_wall    Wall temperature [K]
 * @param tu        Unburned temperature [K]
 * @param tb        Burned temperature [K]
 * @return Quenching parameter Q [-]
 */
double flame_quenching_parameter(double t_wall, double tu, double tb);

/**
 * @brief Lifted flame height for turbulent jet flame
 *
 * H_lift = C * d_jet * (U_jet / SL) * (rho_u / rho_f)^0.5
 *
 * Empirical correlation for the lift-off height of
 * turbulent jet diffusion flames.
 *
 * Reference: Kalghatgi (1984)
 *
 * @param d_jet     Jet diameter [m]
 * @param u_jet     Jet exit velocity [m/s]
 * @param sl        Laminar burning velocity [m/s]
 * @param rho_u     Unburned (co-flow) density [kg/m3]
 * @param rho_f     Fuel jet density [kg/m3]
 * @return Lift-off height [m]
 */
double flame_lifted_height(double d_jet, double u_jet, double sl,
                             double rho_u, double rho_f);

#ifdef __cplusplus
}
#endif

#endif /* FLAME_STABILITY_H */
