/**
 * @file flame_turbulent.h
 * @brief Turbulent combustion and flame regime analysis
 *
 * L2 Core Concepts:
 *   - Borghi-Peters regime diagram
 *   - Turbulent burning velocity ST
 *
 * L8 Advanced Methods:
 *   - Damkohler turbulent flame speed model
 *   - Peters G-equation based model
 *   - Flame surface density approaches
 */

#ifndef FLAME_TURBULENT_H
#define FLAME_TURBULENT_H

#include "flame_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Compute turbulent Reynolds number
 *
 * Re_t = u_prime * l_integral / nu
 *
 * @param u_prime     RMS velocity fluctuation [m/s]
 * @param l_integral  Integral length scale [m]
 * @param nu          Kinematic viscosity [m2/s]
 * @return Turbulent Reynolds number [-]
 */
double flame_turbulent_reynolds(double u_prime, double l_integral,
                                  double nu);

/**
 * @brief Compute Kolmogorov length scale
 *
 * eta_k = l_integral * Re_t^(-3/4)
 *
 * @param l_integral  Integral length scale [m]
 * @param re_t        Turbulent Reynolds number [-]
 * @return Kolmogorov length scale [m]
 */
double flame_kolmogorov_length(double l_integral, double re_t);

/**
 * @brief Compute Kolmogorov time scale
 *
 * tau_k = (nu / epsilon)^(1/2)
 *       = tau_integral * Re_t^(-1/2)
 *
 * @param l_integral  Integral length scale [m]
 * @param u_prime     RMS velocity fluctuation [m/s]
 * @param nu          Kinematic viscosity [m2/s]
 * @return Kolmogorov time scale [s]
 */
double flame_kolmogorov_time(double l_integral, double u_prime,
                               double nu);

/**
 * @brief Compute Taylor microscale
 *
 * lambda = l_integral * sqrt(15 / Re_t)
 *
 * @param l_integral  Integral length scale [m]
 * @param re_t        Turbulent Reynolds number [-]
 * @return Taylor microscale [m]
 */
double flame_taylor_microscale(double l_integral, double re_t);

/**
 * @brief Damkohler turbulent flame speed model (small-scale turbulence)
 *
 * ST/SL = 1 + (u_prime/SL)
 *
 * Valid for Da >> 1, small-scale turbulence (corrugated flamelet regime).
 *
 * @param sl       Laminar burning velocity [m/s]
 * @param u_prime  RMS velocity fluctuation [m/s]
 * @return Turbulent burning velocity ST [m/s]
 */
double flame_st_damkohler(double sl, double u_prime);

/**
 * @brief Peters turbulent flame speed model (G-equation)
 *
 * ST/SL = 1 + C * (u_prime/SL)^n
 *
 * where C and n depend on the combustion regime.
 * For corrugated flamelets: C = 2.0, n = 0.7
 *
 * Reference: Peters, "Turbulent Combustion" (2000)
 *
 * @param sl       Laminar burning velocity [m/s]
 * @param u_prime  RMS velocity fluctuation [m/s]
 * @param c_param  Model constant C [-]
 * @param n_exp    Exponent n [-]
 * @return Turbulent burning velocity ST [m/s]
 */
double flame_st_peters(double sl, double u_prime, double c_param,
                         double n_exp);

/**
 * @brief Zimont turbulent flame speed model
 *
 * ST = A * u_prime^(3/4) * SL^(1/2) * l_integral^(1/4) * alpha^(-1/4)
 *
 * Widely used in RANS combustion modeling (Fluent, etc.)
 *
 * Reference: Zimont, Combust. Sci. Tech. 158 (2000)
 *
 * @param sl          Laminar burning velocity [m/s]
 * @param u_prime     RMS velocity fluctuation [m/s]
 * @param l_integral  Integral length scale [m]
 * @param alpha       Thermal diffusivity [m2/s]
 * @param a_param     Model constant A [-]
 * @return Turbulent burning velocity ST [m/s]
 */
double flame_st_zimont(double sl, double u_prime, double l_integral,
                         double alpha, double a_param);

/**
 * @brief Classify turbulent combustion regime using Borghi diagram
 *
 * Inputs: u_prime/SL (velocity ratio) and l_integral/deltaL (length ratio)
 *
 * The Borghi diagram partitions (log(u'/SL), log(l/deltaL)) space
 * into distinct combustion regimes based on Da, Ka, Re_t.
 *
 * @param velocity_ratio   u_prime / SL [-]
 * @param length_ratio     l_integral / deltaL [-]
 * @return TurbulentRegime enum value
 */
TurbulentRegime flame_borghi_regime(double velocity_ratio,
                                      double length_ratio);

/**
 * @brief Compute full turbulent flame state
 *
 * Populates all turbulent quantities: u_prime, l_int, Re_t, eta_k,
 * tau_k, lambda_T, Da, Ka, ST, and Borghi regime.
 *
 * @param sl          Laminar burning velocity [m/s]
 * @param delta_l     Laminar flame thickness [m]
 * @param alpha       Thermal diffusivity [m2/s]
 * @param u_prime     RMS velocity fluctuation [m/s]
 * @param l_integral  Integral length scale [m]
 * @param nu          Kinematic viscosity [m2/s]
 * @param state        [out] Populated turbulent flame state
 * @return 0 on success
 */
int flame_compute_turbulent_state(double sl, double delta_l,
                                    double alpha, double u_prime,
                                    double l_integral, double nu,
                                    TurbulentFlameState *state);

/**
 * @brief Turbulent flame brush thickness
 *
 * delta_T = deltaL * (1 + C * (u_prime/SL)^n)
 *
 * The turbulent flame brush thickness grows with turbulence intensity.
 *
 * @param delta_l    Laminar flame thickness [m]
 * @param u_prime    RMS velocity fluctuation [m/s]
 * @param sl         Laminar burning velocity [m/s]
 * @param c_param    Model constant [-]
 * @return Turbulent flame brush thickness [m]
 */
double flame_turbulent_brush_thickness(double delta_l, double u_prime,
                                         double sl, double c_param);

/**
 * @brief Flame surface density (Bray-Moss-Libby model)
 *
 * Sigma = g * (c*(1-c)) / (sigma_y * L_y)
 *
 * where g is a model constant, sigma_y is orientation factor,
 * and L_y is the flamelet crossing length scale.
 *
 * @param progress_var    Reaction progress variable c [-]
 * @param l_y             Flamelet crossing length [m]
 * @param g_param         Model constant [-]
 * @return Flame surface density [1/m]
 */
double flame_surface_density(double progress_var, double l_y,
                               double g_param);

/**
 * @brief Wrinkling factor (ratio of turbulent to laminar flame area)
 *
 * Xi = AT / AL = ST / SL
 *
 * @param st    Turbulent burning velocity [m/s]
 * @param sl    Laminar burning velocity [m/s]
 * @return Wrinkling factor Xi [-]
 */
double flame_wrinkling_factor(double st, double sl);

/**
 * @brief Gibson scalar scale
 *
 * l_G = l_integral * (SL / u_prime)^3
 *
 * Below l_G, scalar fluctuations are smoothed by molecular diffusion.
 *
 * @param l_integral  Integral length scale [m]
 * @param sl          Laminar burning velocity [m/s]
 * @param u_prime     RMS velocity fluctuation [m/s]
 * @return Gibson scale [m]
 */
double flame_gibson_scale(double l_integral, double sl, double u_prime);

#ifdef __cplusplus
}
#endif

#endif /* FLAME_TURBULENT_H */
