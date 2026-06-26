/**
 * @file dimensionless_groups.h
 * @brief Dimensionless groups for reactor scale-up analysis
 *
 * Buckingham Pi theorem: For a system with n variables and k fundamental
 * dimensions, there are n - k independent dimensionless groups that
 * fully characterize the system behavior.
 *
 * For stirred tank reactors, the key dimensionless groups are:
 *   Re = rho*N*d^2/mu       (inertial / viscous forces)
 *   Fr = N^2*d/g            (inertial / gravitational forces)
 *   We = rho*N^2*d^3/sigma  (inertial / surface tension forces)
 *   Np = P/(rho*N^3*d^5)    (power / inertial forces)
 *   Da = t_mix / t_rxn      (mixing time / reaction time)
 *   Sc = nu / D_AB          (momentum diffusivity / mass diffusivity)
 *   Sh = k_L*d/D_AB         (convective / diffusive mass transfer)
 *   Nu = h*d/k              (convective / conductive heat transfer)
 *
 * References:
 *   - Buckingham, E. (1914) "On Physically Similar Systems", Phys. Rev.
 *   - Zlokarnik, M. (2006) "Scale-up in Chemical Engineering"
 *   - Bird, Stewart, Lightfoot (2007) "Transport Phenomena", Ch. 6
 *
 * Knowledge: L1 Definitions, L3 Engineering Quantities, L5 Engineering Methods
 */

#ifndef DIMENSIONLESS_GROUPS_H
#define DIMENSIONLESS_GROUPS_H

#include "scale_up_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L1: Dimensionless group data structures
 * ------------------------------------------------------------------------- */

/**
 * @brief Complete set of relevant dimensionless groups for stirred tank scale-up
 */
typedef struct {
    double reynolds_mixing;
    double froude;
    double weber;
    double power_number;
    double flow_number;
    double prandtl;
    double schmidt;
    double nusselt;
    double sherwood;
    double damkohler_i;
    double damkohler_ii;
    double damkohler_iii;
    double damkohler_iv;
    double peclet_heat;
    double peclet_mass;
    double biot_number;
    double fourier_number;
} DimensionlessGroupSet;

/**
 * @brief Dimensional analysis input (Buckingham Pi)
 *
 * Represents a physical variable with its dimensions expressed
 * as exponents of M (mass), L (length), T (time), Theta (temperature).
 */
typedef struct {
    const char *name;
    double symbol_value;
    int dim_mass;
    int dim_length;
    int dim_time;
    int dim_temperature;
} DimensionalVariable;

/**
 * @brief Buckingham Pi group output
 *
 * A dimensionless group formed from the dimensional variables.
 */
typedef struct {
    const char *group_name;
    double value;
    int exponents[16];     /**< Exponent on each input variable */
    int n_variables;       /**< Number of variables used */
} PiGroup;

/* ---------------------------------------------------------------------------
 * L3: Fundamental dimensionless group computations
 * ------------------------------------------------------------------------- */

/**
 * @brief Compute complete dimensionless group set for a reactor state
 *
 * Evaluates all 16 standard dimensionless groups from geometry,
 * operating conditions, and physical properties.
 *
 * @param geom Reactor geometry
 * @param cond Operating conditions
 * @param mix  Mixing characteristics (Power number must be populated)
 * @param diff_coeff Binary diffusion coefficient D_AB [m^2/s]
 * @param mass_transfer_coeff Mass transfer coefficient k_L [m/s]
 * @param heat_transfer_coeff Heat transfer coefficient h [W/(m^2*K)]
 * @param reaction_time Characteristic reaction time [s]
 * @return Fully populated DimensionlessGroupSet
 */
DimensionlessGroupSet compute_dimensionless_groups(
    const ReactorGeometry *geom,
    const OperatingConditions *cond,
    const MixingCharacteristics *mix,
    double diff_coeff,
    double mass_transfer_coeff,
    double heat_transfer_coeff,
    double reaction_time);

/**
 * @brief Compute Reynolds number for mixing
 *
 * Re = rho * N * d^2 / mu
 *
 * @param density [kg/m^3]
 * @param viscosity [Pa*s]
 * @param impeller_speed [1/s]
 * @param impeller_diameter [m]
 * @return Reynolds number [-]
 */
double dimless_reynolds_mixing(double density, double viscosity,
                                double impeller_speed,
                                double impeller_diameter);

/**
 * @brief Compute Froude number
 *
 * Fr = N^2 * d / g
 *
 * @param impeller_speed [1/s]
 * @param impeller_diameter [m]
 * @return Froude number [-]
 */
double dimless_froude(double impeller_speed, double impeller_diameter);

/**
 * @brief Compute Weber number
 *
 * We = rho * N^2 * d^3 / sigma
 *
 * @param density [kg/m^3]
 * @param surface_tension [N/m]
 * @param impeller_speed [1/s]
 * @param impeller_diameter [m]
 * @return Weber number [-]
 */
double dimless_weber(double density, double surface_tension,
                      double impeller_speed, double impeller_diameter);

/**
 * @brief Compute Power number
 *
 * Np = P / (rho * N^3 * d^5)
 * For standard Rushton turbine in fully turbulent regime: Np ≈ 5.0
 *
 * @param power_input [W]
 * @param density [kg/m^3]
 * @param impeller_speed [1/s]
 * @param impeller_diameter [m]
 * @return Power number [-]
 */
double dimless_power_number(double power_input, double density,
                              double impeller_speed, double impeller_diameter);

/**
 * @brief Compute Flow (pumping) number
 *
 * Nq = Q_pump / (N * d^3)
 * For Rushton turbine: Nq ≈ 0.72
 * For pitched blade turbine: Nq ≈ 0.79
 *
 * @param pumping_capacity [m^3/s]
 * @param impeller_speed [1/s]
 * @param impeller_diameter [m]
 * @return Flow number [-]
 */
double dimless_flow_number(double pumping_capacity,
                            double impeller_speed, double impeller_diameter);

/**
 * @brief Compute Prandtl number
 *
 * Pr = cp * mu / k = nu / alpha
 *
 * @param specific_heat [J/(kg*K)]
 * @param viscosity [Pa*s]
 * @param thermal_conductivity [W/(m*K)]
 * @return Prandtl number [-]
 */
double dimless_prandtl(double specific_heat, double viscosity,
                        double thermal_conductivity);

/**
 * @brief Compute Schmidt number
 *
 * Sc = mu / (rho * D_AB) = nu / D_AB
 *
 * @param viscosity [Pa*s]
 * @param density [kg/m^3]
 * @param diffusivity Binary diffusion coefficient [m^2/s]
 * @return Schmidt number [-]
 */
double dimless_schmidt(double viscosity, double density, double diffusivity);

/**
 * @brief Compute Nusselt number
 *
 * Nu = h * d / k
 *
 * @param heat_transfer_coeff [W/(m^2*K)]
 * @param characteristic_length [m]
 * @param thermal_conductivity [W/(m*K)]
 * @return Nusselt number [-]
 */
double dimless_nusselt(double heat_transfer_coeff,
                        double characteristic_length,
                        double thermal_conductivity);

/**
 * @brief Compute Sherwood number
 *
 * Sh = k_L * d / D_AB
 *
 * @param mass_transfer_coeff [m/s]
 * @param characteristic_length [m]
 * @param diffusivity [m^2/s]
 * @return Sherwood number [-]
 */
double dimless_sherwood(double mass_transfer_coeff,
                         double characteristic_length, double diffusivity);

/**
 * @brief Compute Damkoehler-I number
 *
 * Da_I = (reaction rate) / (convective transport rate)
 *      = r_A * V / (Q * C_A0)
 *      = space_time / reaction_time
 *
 * Da_I << 1: reaction limited (no scale-up issue)
 * Da_I >> 1: transport limited (scale-up critical)
 *
 * @param reaction_rate Reaction rate r_A [mol/(m^3*s)]
 * @param volume Reactor volume [m^3]
 * @param feed_flow_rate Volumetric flow rate [m^3/s]
 * @param feed_concentration Feed concentration [mol/m^3]
 * @return Damkoehler-I number [-]
 */
double dimless_damkohler_i(double reaction_rate, double volume,
                             double feed_flow_rate, double feed_concentration);

/**
 * @brief Compute Damkoehler-II number
 *
 * Da_II = (reaction rate) / (diffusive transport rate)
 *       = k * C_A0^(n-1) * d^2 / D_AB
 *
 * @param rate_constant Reaction rate constant [units vary]
 * @param feed_concentration [mol/m^3]
 * @param reaction_order [-]
 * @param characteristic_length [m]
 * @param diffusivity [m^2/s]
 * @return Damkoehler-II number [-]
 */
double dimless_damkohler_ii(double rate_constant, double feed_concentration,
                              double reaction_order, double characteristic_length,
                              double diffusivity);

/**
 * @brief Compute Damkoehler-III number (thermal)
 *
 * Da_III = (heat generation) / (convective heat removal)
 *        = (-Delta_H_r) * r_A * d / (rho * cp * u * Delta_T)
 *
 * For exothermic reactions, Da_III must be < critical value
 * to avoid thermal runaway at scale.
 *
 * @param heat_of_reaction [J/mol] (negative for exothermic)
 * @param reaction_rate [mol/(m^3*s)]
 * @param characteristic_length [m]
 * @param density [kg/m^3]
 * @param specific_heat [J/(kg*K)]
 * @param velocity Characteristic velocity [m/s]
 * @param delta_t Temperature difference [K]
 * @return Damkoehler-III number [-]
 */
double dimless_damkohler_iii(double heat_of_reaction, double reaction_rate,
                               double characteristic_length, double density,
                               double specific_heat, double velocity,
                               double delta_t);

/**
 * @brief Compute Damkoehler-IV number (thermal diffusive)
 *
 * Da_IV = (heat generation) / (conductive heat removal)
 *       = (-Delta_H_r) * r_A * d^2 / (k * Delta_T)
 *
 * @param heat_of_reaction [J/mol]
 * @param reaction_rate [mol/(m^3*s)]
 * @param characteristic_length [m]
 * @param thermal_conductivity [W/(m*K)]
 * @param delta_t Temperature difference [K]
 * @return Damkoehler-IV number [-]
 */
double dimless_damkohler_iv(double heat_of_reaction, double reaction_rate,
                              double characteristic_length,
                              double thermal_conductivity, double delta_t);

/**
 * @brief Compute Peclet number for heat transfer
 *
 * Pe_h = Re * Pr = (rho * u * d * cp) / k
 *
 * @param density [kg/m^3]
 * @param velocity [m/s]
 * @param characteristic_length [m]
 * @param specific_heat [J/(kg*K)]
 * @param thermal_conductivity [W/(m*K)]
 * @return Peclet number (heat) [-]
 */
double dimless_peclet_heat(double density, double velocity,
                             double characteristic_length,
                             double specific_heat, double thermal_conductivity);

/**
 * @brief Compute Peclet number for mass transfer
 *
 * Pe_m = Re * Sc = u * d / D_AB
 *
 * @param velocity [m/s]
 * @param characteristic_length [m]
 * @param diffusivity [m^2/s]
 * @return Peclet number (mass) [-]
 */
double dimless_peclet_mass(double velocity, double characteristic_length,
                             double diffusivity);

/**
 * @brief Compute Biot number for heat transfer
 *
 * Bi = h * L_c / k_solid
 * Ratio of convective heat transfer at surface to conductive
 * heat transfer within the solid body.
 *
 * @param heat_transfer_coeff [W/(m^2*K)]
 * @param characteristic_length [m]
 * @param solid_thermal_conductivity [W/(m*K)]
 * @return Biot number [-]
 */
double dimless_biot(double heat_transfer_coeff,
                      double characteristic_length,
                      double solid_thermal_conductivity);

/**
 * @brief Compute Fourier number (dimensionless time for heat conduction)
 *
 * Fo = alpha * t / L^2
 * where alpha = k / (rho * cp)
 *
 * @param thermal_conductivity [W/(m*K)]
 * @param density [kg/m^3]
 * @param specific_heat [J/(kg*K)]
 * @param time [s]
 * @param characteristic_length [m]
 * @return Fourier number [-]
 */
double dimless_fourier(double thermal_conductivity, double density,
                         double specific_heat, double time,
                         double characteristic_length);

/**
 * @brief Perform Buckingham Pi analysis for stirred tank
 *
 * Identifies the independent dimensionless groups for a given
 * set of physical variables using the dimensional matrix method.
 * For a typical stirred tank with 8 variables and 3 dimensions (MLT),
 * there are 5 independent Pi groups.
 *
 * @param variables Array of dimensional variables
 * @param n_vars Number of variables
 * @param pi_groups Output array of Pi groups (pre-allocated, size >= n_vars-3)
 * @return Number of Pi groups identified
 */
int buckingham_pi_analysis(const DimensionalVariable *variables,
                            int n_vars, PiGroup *pi_groups);

/**
 * @brief Print dimensionless group set to stream
 *
 * @param dgs Dimensionless group set
 * @param stream Output FILE pointer
 */
void dimless_print(const DimensionlessGroupSet *dgs, FILE *stream);

/**
 * @brief Get typical Power number for common impeller types
 *
 * @param impeller_type_code 0=Rushton, 1=PitchedBlade, 2=MarineProp, 3=Anchor, 4=HelicalRibbon
 * @param reynolds_mixing Mixing Reynolds number [-]
 * @return Estimated power number [-]
 */
double dimless_typical_power_number(int impeller_type_code,
                                      double reynolds_mixing);

#ifdef __cplusplus
}
#endif

#endif /* DIMENSIONLESS_GROUPS_H */