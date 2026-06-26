/**
 * @file scale_up_rules.c
 * @brief Scale-up rule implementations with correlations
 *
 * Implements the classical scale-up rules for stirred tank reactors.
 * Each rule has the form: N_prod = N_lab * (d_lab/d_prod)^exponent
 *
 * Knowledge: L5 Engineering Methods, L3 Engineering Quantities
 */

#include "scale_up_rules.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef GRAVITY
#define GRAVITY 9.80665
#endif

/* ---------------------------------------------------------------------------
 * L5: Standard scale-up rules from literature
 * ------------------------------------------------------------------------- */

ScaleUpRule scale_up_rule_get(ScaleUpStrategy strategy)
{
    ScaleUpRule rule;
    memset(&rule, 0, sizeof(rule));
    rule.strategy = strategy;

    switch (strategy) {
        case SCALE_UP_CONSTANT_POWER_PER_VOLUME:
            rule.exponent_n     = -2.0/3.0;
            rule.exponent_power = 3.0;
            rule.exponent_pv    = 0.0;
            rule.exponent_tmix  = 0.0;  /* t_mix approximately constant */
            rule.preserved_quantity = "P/V [W/m^3]";
            rule.limitation = "Motor power increases as D^3";
            rule.is_recommended_for_single_phase     = 1;
            rule.is_recommended_for_gas_liquid       = 1;
            rule.is_recommended_for_solid_suspension = 1;
            break;

        case SCALE_UP_CONSTANT_TIP_SPEED:
            rule.exponent_n     = -1.0;
            rule.exponent_power = 2.0;
            rule.exponent_pv    = -1.0;
            rule.exponent_tmix  = 1.0/3.0;  /* t_mix increases slowly */
            rule.preserved_quantity = "u_tip = pi*N*d [m/s]";
            rule.limitation = "P/V decreases at large scale";
            rule.is_recommended_for_single_phase     = 1;
            rule.is_recommended_for_gas_liquid       = 0;
            rule.is_recommended_for_solid_suspension = 1;
            break;

        case SCALE_UP_CONSTANT_REYNOLDS:
            rule.exponent_n     = -2.0;
            rule.exponent_power = -1.0;
            rule.exponent_pv    = -4.0;
            rule.exponent_tmix  = 2.0/3.0;
            rule.preserved_quantity = "Re = rho*N*d^2/mu [-]";
            rule.limitation = "Impractical at large scale (N too low)";
            rule.is_recommended_for_single_phase     = 0;
            rule.is_recommended_for_gas_liquid       = 0;
            rule.is_recommended_for_solid_suspension = 0;
            break;

        case SCALE_UP_CONSTANT_MIXING_TIME:
            rule.exponent_n     = 0.0;
            rule.exponent_power = 5.0;
            rule.exponent_pv    = 2.0;
            rule.exponent_tmix  = 0.0;
            rule.preserved_quantity = "t_95 [s]";
            rule.limitation = "P/V increases as D^2 (impractical > 100x)";
            rule.is_recommended_for_single_phase     = 0;
            rule.is_recommended_for_gas_liquid       = 0;
            rule.is_recommended_for_solid_suspension = 0;
            break;

        case SCALE_UP_CONSTANT_KLA:
            rule.exponent_n     = -2.0/3.0;
            rule.exponent_power = 3.0;
            rule.exponent_pv    = 0.0;
            rule.exponent_tmix  = 0.0;
            rule.preserved_quantity = "kLa [1/s]";
            rule.limitation = "Requires geometric similarity";
            rule.is_recommended_for_single_phase     = 0;
            rule.is_recommended_for_gas_liquid       = 1;
            rule.is_recommended_for_solid_suspension = 0;
            break;

        case SCALE_UP_CONSTANT_SHEAR:
            rule.exponent_n     = -1.0;
            rule.exponent_power = 2.0;
            rule.exponent_pv    = -1.0;
            rule.exponent_tmix  = 1.0/3.0;
            rule.preserved_quantity = "gamma_dot_max [1/s]";
            rule.limitation = "Shear-sensitive products only";
            rule.is_recommended_for_single_phase     = 0;
            rule.is_recommended_for_gas_liquid       = 0;
            rule.is_recommended_for_solid_suspension = 0;
            break;

        case SCALE_UP_CONSTANT_HEAT_TRANSFER:
            rule.exponent_n     = -2.0/3.0;
            rule.exponent_power = 3.0;
            rule.exponent_pv    = 0.0;
            rule.exponent_tmix  = 0.0;
            rule.preserved_quantity = "UA/V [W/(m^3*K)]";
            rule.limitation = "Same as constant P/V for turbulent";
            rule.is_recommended_for_single_phase     = 1;
            rule.is_recommended_for_gas_liquid       = 0;
            rule.is_recommended_for_solid_suspension = 0;
            break;

        case SCALE_UP_GEOMETRIC_SIMILARITY:
            rule.exponent_n     = -1.0;
            rule.exponent_power = 2.0;
            rule.exponent_pv    = -1.0;
            rule.exponent_tmix  = 1.0/3.0;
            rule.preserved_quantity = "All aspect ratios";
            rule.limitation = "Tip speed convervation is typical default";
            rule.is_recommended_for_single_phase     = 1;
            rule.is_recommended_for_gas_liquid       = 0;
            rule.is_recommended_for_solid_suspension = 1;
            break;

        default:
            rule.exponent_n     = -2.0/3.0;
            rule.exponent_power = 3.0;
            rule.exponent_pv    = 0.0;
            rule.exponent_tmix  = 0.0;
            rule.preserved_quantity = "P/V (default)";
            rule.limitation = "General purpose default";
            rule.is_recommended_for_single_phase     = 1;
            rule.is_recommended_for_gas_liquid       = 1;
            rule.is_recommended_for_solid_suspension = 1;
            break;
    }

    return rule;
}

double scale_up_compute_n_prod(double n_lab, double d_lab, double d_prod,
                                ScaleUpStrategy strategy)
{
    if (n_lab <= 0.0 || d_lab <= 0.0 || d_prod <= 0.0) return 0.0;

    ScaleUpRule rule = scale_up_rule_get(strategy);
    double exponent = rule.exponent_n;

    /* N_prod = N_lab * (d_lab/d_prod)^(-exponent) -- note sign convention */
    /* exponent_n is defined as the exponent in N ~ D^e_N */
    /* So N_prod = N_lab * (d_lab/d_prod)^e_N when e_N is negative */
    /* Actually: N_prod = N_lab * (d_prod/d_lab)^e_N = N_lab*(d_lab/d_prod)^(-e_N) */
    double ratio = d_lab / d_prod;
    return n_lab * pow(ratio, -exponent);
}

ScaleUpRuleComparison scale_up_compare_rules(double n_lab, double n_prod_actual,
                                              double d_lab, double d_prod)
{
    ScaleUpRuleComparison comp;
    memset(&comp, 0, sizeof(comp));

    comp.scale_ratio_diameter = (d_lab > 0.0) ? d_prod / d_lab : 1.0;
    comp.n_lab = n_lab;
    comp.n_prod_actual = n_prod_actual;
    comp.best_rule_deviation = 1.0e6;
    comp.best_rule_index = -1;

    for (int i = 0; i < SCALE_UP_NUM_SCHEMES; i++) {
        ScaleUpStrategy strat = (ScaleUpStrategy)i;
        double n_pred = scale_up_compute_n_prod(n_lab, d_lab, d_prod, strat);

        comp.n_prod_predicted[i] = n_pred;
        if (n_prod_actual > 0.0) {
            comp.n_deviation[i] = fabs(n_pred - n_prod_actual) / n_prod_actual;
        } else {
            comp.n_deviation[i] = 1.0e6;
        }

        comp.rule_satisfied[i] = (comp.n_deviation[i] < 0.10) ? 1 : 0;

        if (comp.n_deviation[i] < comp.best_rule_deviation) {
            comp.best_rule_deviation = comp.n_deviation[i];
            comp.best_rule_index = i;
        }
    }

    return comp;
}

/* ---------------------------------------------------------------------------
 * L3: Mixing and power computations
 * ------------------------------------------------------------------------- */

double compute_power_input(double power_number, double density,
                            double impeller_speed, double impeller_diameter)
{
    if (impeller_diameter <= 0.0) return 0.0;
    return power_number * density * pow(impeller_speed, 3.0) *
           pow(impeller_diameter, 5.0);
}

double compute_power_per_volume(double power_input, double volume)
{
    if (volume <= 0.0) return 0.0;
    return power_input / volume;
}

double compute_mixing_time_turbulent(double tank_diameter,
                                      double impeller_diameter,
                                      double impeller_speed,
                                      double power_number)
{
    if (tank_diameter <= 0.0 || impeller_diameter <= 0.0 ||
        impeller_speed <= 0.0 || power_number <= 0.0) {
        return 0.0;
    }

    /* Grenville correlation (1992) for turbulent stirred tanks:
       t_95 = 5.9 * T^(2/3) * (1/N) * (T/d)^(1/3) * (1/Np)^(1/3) */
    double t_ratio = tank_diameter / impeller_diameter;
    return 5.9 * pow(tank_diameter, 2.0/3.0) * (1.0 / impeller_speed) *
           pow(t_ratio, 1.0/3.0) * pow(1.0 / power_number, 1.0/3.0);
}

double compute_mixing_time_laminar(double impeller_speed)
{
    if (impeller_speed <= 0.0) return 0.0;
    /* Laminar: t_95 * N ~ 30-100 (depends on impeller type) */
    return 50.0 / impeller_speed;
}

double compute_kla_vant_riet(double power_per_volume,
                              double superficial_gas_vel)
{
    /* van't Riet (1979): kLa = 0.026 * (P/V)^0.4 * u_g^0.5
       Valid for: 500 < P/V < 10000 W/m^3 */
    if (power_per_volume <= 0.0 || superficial_gas_vel < 0.0) return 0.0;
    return 0.026 * pow(power_per_volume, 0.4) *
           pow(superficial_gas_vel, 0.5);
}

double compute_max_shear_rate(double impeller_speed, double shear_constant)
{
    /* gamma_dot_max = K_s * N */
    /* K_s ~ 10-15 for Rushton, ~5-8 for pitched blade, ~3-5 for marine prop */
    return shear_constant * impeller_speed;
}

double compute_kolmogorov_length(double viscosity, double density,
                                  double power_per_volume)
{
    if (density <= 0.0 || power_per_volume <= 0.0) return 0.0;
    double nu = viscosity / density;
    double epsilon = power_per_volume / density;  /* energy dissipation per unit mass */
    if (epsilon <= 0.0) return 0.0;
    return pow(nu * nu * nu / epsilon, 1.0/4.0);
}

double compute_circulation_time(double volume, double pumping_number,
                                 double impeller_speed,
                                 double impeller_diameter)
{
    if (pumping_number <= 0.0 || impeller_speed <= 0.0 ||
        impeller_diameter <= 0.0) return 0.0;
    double q_pump = pumping_number * impeller_speed *
                    pow(impeller_diameter, 3.0);
    if (q_pump <= 0.0) return 0.0;
    return volume / q_pump;
}

/* ---------------------------------------------------------------------------
 * L4: Heat transfer and thermal calculations
 * ------------------------------------------------------------------------- */

double compute_adiabatic_temp_rise(double heat_of_reaction,
                                    double feed_concentration,
                                    double density,
                                    double specific_heat)
{
    if (density <= 0.0 || specific_heat <= 0.0) return 0.0;
    /* Delta_T_ad = (-Delta_H_rxn) * C_A0 / (rho * cp) */
    return fabs(heat_of_reaction) * feed_concentration /
           (density * specific_heat);
}

double compute_heat_transfer_coeff_jacket(double density, double viscosity,
                                           double specific_heat,
                                           double thermal_conductivity,
                                           double impeller_speed,
                                           double impeller_diameter,
                                           double tank_diameter,
                                           double viscosity_wall)
{
    if (viscosity <= 0.0 || thermal_conductivity <= 0.0 ||
        impeller_diameter <= 0.0 || tank_diameter <= 0.0) {
        return 0.0;
    }

    double re = density * impeller_speed * impeller_diameter *
                impeller_diameter / viscosity;
    double pr = specific_heat * viscosity / thermal_conductivity;

    if (re <= 0.0 || pr <= 0.0) return 0.0;

    double visc_ratio = (viscosity_wall > 0.0) ?
                         viscosity / viscosity_wall : 1.0;

    /* Nu = 0.74 * Re^(2/3) * Pr^(1/3) * (mu/mu_w)^0.14 */
    double nu = 0.74 * pow(re, 2.0/3.0) * pow(pr, 1.0/3.0) *
                pow(visc_ratio, 0.14);

    /* h = Nu * k / D */
    return nu * thermal_conductivity / tank_diameter;
}

double scale_up_cooling_margin(double heat_generation_lab,
                                double scale_ratio_volume,
                                double u_prod, double area_prod,
                                double delta_t_cooling)
{
    /* Heat generation at production = heat_gen_lab * scale_ratio_volume */
    double q_gen = heat_generation_lab * scale_ratio_volume;
    /* Heat removal capacity at production */
    double q_rem = u_prod * area_prod * delta_t_cooling;

    if (q_gen <= 0.0) return 1.0e6; /* infinite margin (endothermic) */

    return q_rem / q_gen;
}

/* ---------------------------------------------------------------------------
 * L5: Limiting criterion determination
 * ------------------------------------------------------------------------- */

int scale_up_limiting_criterion(const ScaleUpConstraints *constraints,
                                 const OperatingConditions *lab_cond,
                                 const ReactorGeometry *lab_geom,
                                 const ReactorGeometry *prod_geom)
{
    if (constraints == NULL || lab_cond == NULL ||
        lab_geom == NULL || prod_geom == NULL) {
        return SCALE_UP_CONSTANT_POWER_PER_VOLUME;
    }

    double d_lab  = lab_geom->impeller_diameter;
    double d_prod = prod_geom->impeller_diameter;
    if (d_lab <= 0.0 || d_prod <= 0.0) return SCALE_UP_CONSTANT_POWER_PER_VOLUME;

    double lambda_d = d_prod / d_lab;

    /* Check each rule for constraint violation */
    /* Constant P/V: N_prod = N_lab * lambda^(-2/3) */
    /* Power_prod = Power_lab * lambda^3 */
    double pv_n_prod = lab_cond->impeller_speed * pow(lambda_d, -2.0/3.0);
    double pv_power  = compute_power_input(5.0, lab_cond->fluid_density,
                                            pv_n_prod, d_prod);

    if (pv_n_prod > constraints->max_impeller_speed) {
        return SCALE_UP_CONSTANT_POWER_PER_VOLUME;
    }
    if (pv_power > constraints->max_motor_power) {
        return SCALE_UP_CONSTANT_POWER_PER_VOLUME;
    }

    /* Constant tip speed: N_prod = N_lab * lambda^(-1) */
    double ts_n_prod = lab_cond->impeller_speed / lambda_d;
    if (ts_n_prod > constraints->max_impeller_speed) {
        return SCALE_UP_CONSTANT_TIP_SPEED;
    }

    /* Check shear rate */
    double shear_prod = compute_max_shear_rate(pv_n_prod, 10.0);
    if (shear_prod > constraints->max_shear_rate) {
        return SCALE_UP_CONSTANT_SHEAR;
    }

    /* If no constraint is violated, P/V is the standard recommendation */
    return -1; /* all feasible */
}

/* ---------------------------------------------------------------------------
 * L5: Complete mixing characteristics computation
 * ------------------------------------------------------------------------- */

MixingCharacteristics compute_mixing_characteristics(
    const ReactorGeometry *geom, const OperatingConditions *cond)
{
    MixingCharacteristics mc;
    memset(&mc, 0, sizeof(mc));

    if (geom == NULL || cond == NULL) return mc;

    double d = geom->impeller_diameter;
    double D = geom->tank_diameter;
    double N = cond->impeller_speed;
    double rho = cond->fluid_density;
    double mu  = cond->fluid_viscosity;
    double V   = reactor_volume(geom);

    /* Tip speed */
    mc.tip_speed = M_PI * N * d;

    /* Reynolds number */
    mc.reynolds_mixing = compute_reynolds_mixing(rho, mu, N, d);

    /* Power number */
    if (mc.reynolds_mixing >= 10000.0) {
        mc.power_number = 5.0;  /* Rushton turbine, turbulent */
    } else if (mc.reynolds_mixing >= 10.0) {
        mc.power_number = 5.0 + 70.0 / pow(mc.reynolds_mixing, 0.5);
    } else {
        mc.power_number = 70.0 / mc.reynolds_mixing;
    }
    /* Cap at reasonable values */
    if (mc.power_number > 100.0) mc.power_number = 100.0;

    /* Power input */
    mc.power_input = compute_power_input(mc.power_number, rho, N, d);

    /* Power per volume */
    mc.power_per_volume = compute_power_per_volume(mc.power_input, V);

    /* Pumping number */
    mc.pumping_number = 0.72; /* Rushton turbine */

    /* Pumping capacity */
    mc.pumping_capacity = mc.pumping_number * N * d * d * d;

    /* Mixing time */
    if (mc.reynolds_mixing >= 10000.0) {
        mc.mixing_time = compute_mixing_time_turbulent(D, d, N,
                           mc.power_number);
    } else {
        mc.mixing_time = compute_mixing_time_laminar(N);
    }

    /* Circulation time */
    mc.circulation_time = (mc.pumping_capacity > 0.0) ?
                           V / mc.pumping_capacity : 0.0;

    /* Shear rates */
    mc.shear_rate_max = compute_max_shear_rate(N, 11.5); /* Rushton */
    mc.shear_rate_avg = mc.shear_rate_max * 0.3;

    /* Kolmogorov length */
    mc.kolmogorov_length = compute_kolmogorov_length(mu, rho,
                            mc.power_per_volume);

    return mc;
}