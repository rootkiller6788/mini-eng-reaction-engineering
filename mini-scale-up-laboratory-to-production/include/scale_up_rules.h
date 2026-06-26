/**
 * @file scale_up_rules.h
 * @brief Empirical scale-up rules and correlations for stirred tank reactors
 *
 * Scale-up rules express how operating parameters (N, P, t_mix, kLa)
 * change with reactor size, based on preserving a chosen physical quantity.
 *
 * Classic rules (from Levenspiel, Nauman, Zlokarnik):
 *
 *   Rule                  Preserved Quantity    N ~ D^exponent
 *   --------------------  --------------------  -------------
 *   Constant P/V          Power per volume      N ~ D^(-2/3)
 *   Constant tip speed    Impeller tip speed    N ~ D^(-1)
 *   Constant Re           Reynolds number       N ~ D^(-2)
 *   Constant mixing time  Blend time            N ~ D^(0)
 *   Constant kLa (turb)   Mass transfer coeff   N ~ D^(-0.67)
 *   Constant shear        Max shear rate        N ~ D^(-1)
 *
 * References:
 *   - Levenspiel, O. (1999) "Chemical Reaction Engineering", 3rd ed., Ch. 10
 *   - Oldshue, J.Y. (1983) "Fluid Mixing Technology"
 *   - Tatterson, G.B. (1991) "Fluid Mixing and Gas Dispersion in Agitated Tanks"
 *
 * Knowledge: L5 Engineering Methods, L3 Engineering Quantities
 */

#ifndef SCALE_UP_RULES_H
#define SCALE_UP_RULES_H

#include "scale_up_core.h"
#include "similarity_analysis.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L5: Scale-up rule parameterization
 * ------------------------------------------------------------------------- */

/**
 * @brief Parameters for a single scale-up rule
 *
 * Each rule has the form: N_prod = N_lab * (d_lab/d_prod)^exponent
 * where exponent e characterizes what physical quantity is preserved.
 */
typedef struct {
    ScaleUpStrategy strategy;
    double exponent_n;          /**< N ~ D^e_N */
    double exponent_power;      /**< P ~ D^e_P */
    double exponent_pv;         /**< P/V ~ D^e_PV */
    double exponent_tmix;       /**< t_mix ~ D^e_tmix */
    const char *preserved_quantity;
    const char *limitation;
    int    is_recommended_for_single_phase;
    int    is_recommended_for_gas_liquid;
    int    is_recommended_for_solid_suspension;
} ScaleUpRule;

/**
 * @brief Multi-rule comparison result
 *
 * Evaluates a reactor pair against multiple scale-up rules
 * and reports which rules are satisfied and which are violated.
 */
typedef struct {
    double scale_ratio_diameter;
    double n_lab;
    double n_prod_actual;
    double n_prod_predicted[SCALE_UP_NUM_SCHEMES];
    double n_deviation[SCALE_UP_NUM_SCHEMES];
    int    rule_satisfied[SCALE_UP_NUM_SCHEMES];
    int    best_rule_index;
    double best_rule_deviation;
} ScaleUpRuleComparison;

/* ---------------------------------------------------------------------------
 * L5: Scale-up rule functions
 * ------------------------------------------------------------------------- */

/**
 * @brief Get the standard scale-up rule for a given strategy
 *
 * Returns the theoretical exponent and related parameters for each
 * of the classic scale-up strategies.
 *
 * @param strategy Scale-up strategy enumeration
 * @return ScaleUpRule structure with standard exponents
 *
 * Theorem: For constant P/V, N_prod = N_lab * (d_lab/d_prod)^(2/3)
 *          because P ~ N^3 * d^5 and V ~ d^3, so P/V ~ N^3 * d^2.
 *          Setting P/V = const gives N^3 * d^2 = const, hence N ~ d^(-2/3).
 */
ScaleUpRule scale_up_rule_get(ScaleUpStrategy strategy);

/**
 * @brief Compute production impeller speed using a specific rule
 *
 * N_prod = N_lab * (d_lab / d_prod)^exponent
 *
 * @param n_lab Laboratory impeller speed [1/s]
 * @param d_lab Laboratory impeller diameter [m]
 * @param d_prod Production impeller diameter [m]
 * @param strategy Scale-up strategy
 * @return Production impeller speed [1/s]
 */
double scale_up_compute_n_prod(double n_lab, double d_lab, double d_prod,
                                ScaleUpStrategy strategy);

/**
 * @brief Compare actual production speed against all rule predictions
 *
 * @param n_lab Laboratory impeller speed [1/s]
 * @param n_prod_actual Actual production impeller speed [1/s]
 * @param d_lab Laboratory impeller diameter [m]
 * @param d_prod Production impeller diameter [m]
 * @return ScaleUpRuleComparison with all rule deviations
 */
ScaleUpRuleComparison scale_up_compare_rules(double n_lab, double n_prod_actual,
                                              double d_lab, double d_prod);

/**
 * @brief Compute power input using power number correlation
 *
 * P = Np * rho * N^3 * d^5
 *
 * For Rushton turbine in turbulent regime: Np ≈ 5.0
 * For pitched-blade turbine: Np ≈ 1.3
 *
 * @param power_number Power number Np [-]
 * @param density Fluid density [kg/m^3]
 * @param impeller_speed Rotational speed [1/s]
 * @param impeller_diameter Impeller diameter [m]
 * @return Mechanical power input [W]
 */
double compute_power_input(double power_number, double density,
                            double impeller_speed, double impeller_diameter);

/**
 * @brief Compute power per unit volume
 *
 * epsilon = P / V [W/m^3]
 * Typical engineering ranges: 0.01 kW/m^3 (mild) to 5 kW/m^3 (intense)
 *
 * @param power_input Mechanical power [W]
 * @param volume Reactor volume [m^3]
 * @return Specific power input [W/m^3]
 */
double compute_power_per_volume(double power_input, double volume);

/**
 * @brief Estimate mixing time using Grenville correlation
 *
 * For turbulent regime in stirred tanks:
 *   t_95 = 5.9 * D^(2/3) * (1/N) * (D/d)^(1/3) * (1/Np)^(1/3)
 *
 * Simplified form: t_95 * N * (d/D)^(2.3) ≈ constant
 * More commonly: t_95 ~ (V/P)^(1/3) in turbulent regime
 *
 * @param tank_diameter Vessel diameter [m]
 * @param impeller_diameter Impeller diameter [m]
 * @param impeller_speed Rotational speed [1/s]
 * @param power_number Power number [-]
 * @return 95% mixing time [s]
 */
double compute_mixing_time_turbulent(double tank_diameter,
                                      double impeller_diameter,
                                      double impeller_speed,
                                      double power_number);

/**
 * @brief Estimate mixing time for laminar regime
 *
 * t_95 ≈ constant / N  (independent of scale in creeping flow)
 * More precisely: t_95 * N ≈ const for laminar stirred tanks
 *
 * @param impeller_speed Rotational speed [1/s]
 * @return Estimated 95% mixing time [s]
 */
double compute_mixing_time_laminar(double impeller_speed);

/**
 * @brief Estimate kLa using van't Riet correlation
 *
 * For coalescing air-water in stirred tanks:
 *   kLa = 0.026 * (P/V)^0.4 * u_g^0.5
 * where u_g is superficial gas velocity [m/s]
 *
 * @param power_per_volume Specific power input [W/m^3]
 * @param superficial_gas_vel Superficial gas velocity [m/s]
 * @return kLa [1/s]
 */
double compute_kla_vant_riet(double power_per_volume,
                              double superficial_gas_vel);

/**
 * @brief Estimate maximum shear rate near impeller
 *
 * gamma_dot_max = K_s * N  where K_s ~ 10-100 for Rushton turbine
 * More precisely: gamma_dot_max ~ N * (d^2 * rho * N / mu)^(1/2) in turbulent
 *
 * @param impeller_speed Rotational speed [1/s]
 * @param shear_constant Impeller-dependent shear constant K_s [-]
 * @return Maximum shear rate [1/s]
 */
double compute_max_shear_rate(double impeller_speed, double shear_constant);

/**
 * @brief Compute Kolmogorov length scale (smallest turbulent eddy)
 *
 * eta_k = (nu^3 / epsilon)^(1/4)
 * where nu = mu/rho is kinematic viscosity, epsilon = P/(rho*V) is
 * the turbulent energy dissipation rate per unit mass.
 *
 * @param viscosity Dynamic viscosity [Pa*s]
 * @param density Fluid density [kg/m^3]
 * @param power_per_volume Specific power input [W/m^3]
 * @return Kolmogorov microscale [m]
 */
double compute_kolmogorov_length(double viscosity, double density,
                                  double power_per_volume);

/**
 * @brief Compute circulation time from pumping capacity
 *
 * t_c = V / Q_pump = V / (Nq * N * d^3)
 * where Nq is the pumping number (flow number)
 *
 * @param volume Reactor volume [m^3]
 * @param pumping_number Flow number Nq [-]
 * @param impeller_speed Rotational speed [1/s]
 * @param impeller_diameter Impeller diameter [m]
 * @return Circulation time [s]
 */
double compute_circulation_time(double volume, double pumping_number,
                                 double impeller_speed,
                                 double impeller_diameter);

/**
 * @brief Compute adiabatic temperature rise for exothermic reaction
 *
 * Delta_T_ad = (-Delta_H_r) * C_A0 / (rho * cp)
 *
 * @param heat_of_reaction Heat of reaction [J/mol] (negative for exothermic)
 * @param feed_concentration Feed concentration [mol/m^3]
 * @param density Fluid density (reaction mixture) [kg/m^3]
 * @param specific_heat Specific heat capacity [J/(kg*K)]
 * @return Adiabatic temperature rise [K]
 */
double compute_adiabatic_temp_rise(double heat_of_reaction,
                                    double feed_concentration,
                                    double density,
                                    double specific_heat);

/**
 * @brief Estimate heat transfer coefficient in jacketed stirred vessel
 *
 * Uses the Sieder-Tate type correlation for jacketed vessels:
 *   Nu = 0.74 * Re^(2/3) * Pr^(1/3) * (mu/mu_w)^(0.14)
 *   h = Nu * k / D
 *
 * @param density Fluid density [kg/m^3]
 * @param viscosity Dynamic viscosity [Pa*s]
 * @param specific_heat Specific heat [J/(kg*K)]
 * @param thermal_conductivity Thermal conductivity [W/(m*K)]
 * @param impeller_speed Rotational speed [1/s]
 * @param impeller_diameter Impeller diameter [m]
 * @param tank_diameter Vessel diameter [m]
 * @param viscosity_wall Viscosity at wall temperature [Pa*s]
 * @return Heat transfer coefficient [W/(m^2*K)]
 */
double compute_heat_transfer_coeff_jacket(double density, double viscosity,
                                           double specific_heat,
                                           double thermal_conductivity,
                                           double impeller_speed,
                                           double impeller_diameter,
                                           double tank_diameter,
                                           double viscosity_wall);

/**
 * @brief Scale-up cooling capacity check
 *
 * Verifies if cooling capacity at production scale is sufficient.
 * Heat generation ~ V_prod, heat removal ~ A_prod * U * Delta_T.
 * Returns the cooling margin ratio (= QA_gen / QA_rem).
 *
 * @param heat_generation_lab Heat generation at lab scale [W]
 * @param scale_ratio_volume Volume scale ratio [-]
 * @param u_prod Heat transfer coefficient at production [W/(m^2*K)]
 * @param area_prod Heat transfer area at production [m^2]
 * @param delta_t_cooling Available temperature driving force [K]
 * @return Cooling capacity margin (> 1 means adequate)
 */
double scale_up_cooling_margin(double heat_generation_lab,
                                double scale_ratio_volume,
                                double u_prod, double area_prod,
                                double delta_t_cooling);

/**
 * @brief Determine the limiting scale-up criterion
 *
 * Compares multiple scale-up rules and identifies which physical
 * constraint (mixing, heat transfer, mass transfer, shear) limits
 * the feasible scale-up ratio.
 *
 * @param constraints Scale-up constraints
 * @param lab_cond Laboratory operating conditions
 * @param lab_geom Laboratory geometry
 * @param prod_geom Production geometry (target)
 * @return The most restrictive ScaleUpStrategy, or -1 if all feasible
 */
int scale_up_limiting_criterion(const ScaleUpConstraints *constraints,
                                 const OperatingConditions *lab_cond,
                                 const ReactorGeometry *lab_geom,
                                 const ReactorGeometry *prod_geom);

/**
 * @brief Compute all mixing characteristics for a given reactor state
 *
 * Populates a MixingCharacteristics struct from geometry and
 * operating conditions using standard correlations.
 *
 * @param geom Reactor geometry
 * @param cond Operating conditions
 * @return Fully populated MixingCharacteristics
 */
MixingCharacteristics compute_mixing_characteristics(
    const ReactorGeometry *geom, const OperatingConditions *cond);

#ifdef __cplusplus
}
#endif

#endif /* SCALE_UP_RULES_H */