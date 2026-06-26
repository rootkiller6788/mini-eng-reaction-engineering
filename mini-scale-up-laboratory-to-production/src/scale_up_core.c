/**
 * @file scale_up_core.c
 * @brief Core scale-up parameter computation implementations
 *
 * Implements the fundamental geometry scaling, volume computation,
 * and state initialization functions for reactor scale-up analysis.
 *
 * Knowledge: L1 Definitions, L2 Core Concepts, L4 Conservation Laws
 */

#include "scale_up_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------------------------------------------------------------------------
 * L1: Geometry computation functions
 * ------------------------------------------------------------------------- */

ReactorGeometry reactor_geometry_lab_default(double volume)
{
    ReactorGeometry geom;
    memset(&geom, 0, sizeof(ReactorGeometry));

    /* From volume, compute tank diameter assuming H = 1.2 * D */
    /* V = (pi/4) * D^2 * H_L, with H_L ~ 0.8 * H = 0.8 * 1.2 * D = 0.96 * D */
    /* V = (pi/4) * D^2 * 0.96 * D = 0.754 * D^3 */
    /* D = (V / 0.754)^(1/3) */
    if (volume <= 0.0) {
        volume = 0.01; /* default 10 L */
    }
    double d_tank = pow(volume / 0.754, 1.0/3.0);
    double h_tank = 1.2 * d_tank;

    geom.tank_diameter     = d_tank;
    geom.tank_height       = h_tank;
    geom.impeller_diameter = 0.33 * d_tank;   /* d/D = 0.33 */
    geom.impeller_clearance = 0.33 * d_tank;  /* C/D = 0.33 */
    geom.liquid_height     = 0.80 * h_tank;   /* H_L = 0.8 * H */
    geom.baffle_width      = 0.10 * d_tank;   /* B/D = 0.10 */
    geom.n_baffles         = 4;
    geom.n_impellers       = 1;
    geom.impeller_spacing  = 0.0;
    geom.nozzle_diameter   = 0.05 * d_tank;
    geom.wall_thickness    = 0.005 * d_tank;

    return geom;
}

ReactorGeometry reactor_geometry_scale(const ReactorGeometry *lab_geom,
                                        double scale_ratio_diameter)
{
    ReactorGeometry geom;
    memset(&geom, 0, sizeof(ReactorGeometry));

    if (lab_geom == NULL || scale_ratio_diameter <= 0.0) {
        return geom;
    }

    double lambda = scale_ratio_diameter;

    geom.tank_diameter      = lab_geom->tank_diameter * lambda;
    geom.tank_height        = lab_geom->tank_height * lambda;
    geom.impeller_diameter  = lab_geom->impeller_diameter * lambda;
    geom.impeller_clearance = lab_geom->impeller_clearance * lambda;
    geom.liquid_height      = lab_geom->liquid_height * lambda;
    geom.baffle_width       = lab_geom->baffle_width * lambda;
    geom.n_baffles          = lab_geom->n_baffles;
    geom.n_impellers        = lab_geom->n_impellers;
    geom.impeller_spacing   = lab_geom->impeller_spacing * lambda;
    geom.nozzle_diameter    = lab_geom->nozzle_diameter * lambda;
    geom.wall_thickness     = lab_geom->wall_thickness * lambda;

    return geom;
}

double reactor_volume(const ReactorGeometry *geom)
{
    if (geom == NULL) return 0.0;
    /* V = (pi/4) * D^2 * H_L */
    return (M_PI / 4.0) * geom->tank_diameter * geom->tank_diameter
           * geom->liquid_height;
}

double reactor_wetted_area(const ReactorGeometry *geom)
{
    if (geom == NULL) return 0.0;
    /* A_wet = pi * D * H_L + (pi/4) * D^2  (side wall + bottom) */
    double side = M_PI * geom->tank_diameter * geom->liquid_height;
    double bottom = (M_PI / 4.0) * geom->tank_diameter * geom->tank_diameter;
    return side + bottom;
}

double reactor_area_to_volume(const ReactorGeometry *geom)
{
    if (geom == NULL) return 0.0;
    double vol = reactor_volume(geom);
    if (vol <= 0.0) return 0.0;
    return reactor_wetted_area(geom) / vol;
}

/* ---------------------------------------------------------------------------
 * L2: Scale-up state initialization and validation
 * ------------------------------------------------------------------------- */

ScaleUpState scale_up_state_init(const ReactorGeometry *lab_geom,
                                  double target_volume,
                                  ScaleUpStrategy strategy,
                                  ReactorType reactor_type,
                                  ScaleTransitionType step)
{
    ScaleUpState state;
    memset(&state, 0, sizeof(ScaleUpState));

    if (lab_geom == NULL || target_volume <= 0.0) {
        return state;
    }

    state.lab = *lab_geom;
    double lab_vol = reactor_volume(lab_geom);
    if (lab_vol <= 0.0) {
        return state;
    }

    /* Compute scale ratio */
    double lambda = pow(target_volume / lab_vol, 1.0/3.0);
    state.scale_ratio_diameter = lambda;
    state.scale_ratio_volume   = target_volume / lab_vol;
    state.scale_ratio_area     = lambda * lambda;

    /* Scale geometry */
    state.production = reactor_geometry_scale(lab_geom, lambda);

    state.strategy     = strategy;
    state.step         = step;
    state.reactor_type = reactor_type;

    snprintf(state.description, sizeof(state.description),
             "Scale-up: %.1f L lab -> %.0f L production, lambda=%.1f, strategy=%s",
             lab_vol * 1000.0, target_volume * 1000.0, lambda,
             scale_up_strategy_name(strategy));

    return state;
}

OperatingConditions scale_up_operating_conditions(
    const OperatingConditions *lab_cond,
    const ReactorGeometry *lab_geom,
    const ScaleUpState *state)
{
    OperatingConditions prod;
    memset(&prod, 0, sizeof(OperatingConditions));

    if (lab_cond == NULL || lab_geom == NULL || state == NULL) {
        return prod;
    }

    /* Copy invariant properties */
    prod.temperature          = lab_cond->temperature;
    prod.pressure             = lab_cond->pressure;
    prod.fluid_density        = lab_cond->fluid_density;
    prod.fluid_viscosity      = lab_cond->fluid_viscosity;
    prod.surface_tension      = lab_cond->surface_tension;
    prod.specific_heat        = lab_cond->specific_heat;
    prod.thermal_conductivity = lab_cond->thermal_conductivity;

    /* Scale feed flow rate: Q_prod = Q_lab * (V_prod/V_lab) / (tau_prod/tau_lab)
       For same space time: Q_prod = Q_lab * (V_prod/V_lab) */
    prod.feed_flow_rate = lab_cond->feed_flow_rate * state->scale_ratio_volume;

    /* Apply scale-up rule to determine impeller speed */
    double d_lab  = lab_geom->impeller_diameter;
    double d_prod = state->production.impeller_diameter;

    switch (state->strategy) {
        case SCALE_UP_CONSTANT_POWER_PER_VOLUME:
            /* P/V ~ N^3*d^2 = const => N_prod = N_lab * (d_lab/d_prod)^(2/3) */
            prod.impeller_speed = lab_cond->impeller_speed
                                  * pow(d_lab / d_prod, 2.0/3.0);
            break;
        case SCALE_UP_CONSTANT_TIP_SPEED:
            /* u_tip = pi*N*d = const => N_prod = N_lab * (d_lab/d_prod) */
            prod.impeller_speed = lab_cond->impeller_speed
                                  * (d_lab / d_prod);
            break;
        case SCALE_UP_CONSTANT_REYNOLDS:
            /* Re = rho*N*d^2/mu = const => N_prod = N_lab * (d_lab/d_prod)^2 */
            prod.impeller_speed = lab_cond->impeller_speed
                                  * pow(d_lab / d_prod, 2.0);
            break;
        case SCALE_UP_CONSTANT_MIXING_TIME:
            /* t_mix ~ 1/N = const => N_prod = N_lab */
            prod.impeller_speed = lab_cond->impeller_speed;
            break;
        case SCALE_UP_CONSTANT_KLA:
            /* kLa ~ (P/V)^0.4 * u_g^0.5, with P/V ~ N^3*d^2
               For constant kLa with constant u_g: N_prod = N_lab * (d_lab/d_prod)^(2/3) */
            prod.impeller_speed = lab_cond->impeller_speed
                                  * pow(d_lab / d_prod, 2.0/3.0);
            break;
        case SCALE_UP_CONSTANT_SHEAR:
            /* gamma_dot ~ N => N_prod = N_lab */
            prod.impeller_speed = lab_cond->impeller_speed;
            break;
        case SCALE_UP_GEOMETRIC_SIMILARITY:
            /* Tip speed constant is common default for geometric similarity */
            prod.impeller_speed = lab_cond->impeller_speed
                                  * (d_lab / d_prod);
            break;
        default:
            prod.impeller_speed = lab_cond->impeller_speed
                                  * pow(d_lab / d_prod, 2.0/3.0);
            break;
    }

    return prod;
}

int scale_up_state_validate(const ScaleUpState *state)
{
    if (state == NULL) return 1;

    /* Check lab geometry */
    if (state->lab.tank_diameter <= 0.0 ||
        state->lab.tank_height <= 0.0 ||
        state->lab.impeller_diameter <= 0.0 ||
        state->lab.liquid_height <= 0.0) {
        return 2;
    }

    /* Check production geometry */
    if (state->production.tank_diameter <= 0.0 ||
        state->production.tank_height <= 0.0 ||
        state->production.impeller_diameter <= 0.0 ||
        state->production.liquid_height <= 0.0) {
        return 2;
    }

    /* Check scale ratios */
    if (state->scale_ratio_diameter <= 0.0 ||
        state->scale_ratio_volume <= 0.0) {
        return 3;
    }

    /* Check geometric consistency: V_prod / V_lab should equal lambda^3 */
    double v_lab  = reactor_volume(&state->lab);
    double v_prod = reactor_volume(&state->production);
    double ratio_actual = v_prod / v_lab;
    double ratio_expected = pow(state->scale_ratio_diameter, 3.0);
    double tolerance = 0.01; /* 1% tolerance */
    if (v_lab > 0.0 && fabs(ratio_actual - ratio_expected) / ratio_expected > tolerance) {
        return 4;
    }

    /* Check strategy range */
    if (state->strategy < 0 || state->strategy >= SCALE_UP_NUM_SCHEMES) {
        return 5;
    }

    return 0;
}

/* ---------------------------------------------------------------------------
 * L2: Similarity deviation and scale ratio computation
 * ------------------------------------------------------------------------- */

double geometric_similarity_deviation(const ReactorGeometry *a,
                                       const ReactorGeometry *b)
{
    if (a == NULL || b == NULL) return 1.0e6;

    /* Compute key aspect ratios */
    double hd_a = (a->tank_diameter > 0.0) ? a->tank_height / a->tank_diameter : 0.0;
    double hd_b = (b->tank_diameter > 0.0) ? b->tank_height / b->tank_diameter : 0.0;

    double dd_a = (a->tank_diameter > 0.0) ? a->impeller_diameter / a->tank_diameter : 0.0;
    double dd_b = (b->tank_diameter > 0.0) ? b->impeller_diameter / b->tank_diameter : 0.0;

    double cd_a = (a->tank_diameter > 0.0) ? a->impeller_clearance / a->tank_diameter : 0.0;
    double cd_b = (b->tank_diameter > 0.0) ? b->impeller_clearance / b->tank_diameter : 0.0;

    double bd_a = (a->tank_diameter > 0.0) ? a->baffle_width / a->tank_diameter : 0.0;
    double bd_b = (b->tank_diameter > 0.0) ? b->baffle_width / b->tank_diameter : 0.0;

    /* RMS deviation */
    double dev_hd = hd_a - hd_b;
    double dev_dd = dd_a - dd_b;
    double dev_cd = cd_a - cd_b;
    double dev_bd = bd_a - bd_b;

    double rms = sqrt((dev_hd*dev_hd + dev_dd*dev_dd +
                       dev_cd*dev_cd + dev_bd*dev_bd) / 4.0);
    return rms;
}

double scale_up_ratio_from_volume(double lab_volume, double target_volume)
{
    if (lab_volume <= 0.0 || target_volume <= 0.0) return 1.0;
    return pow(target_volume / lab_volume, 1.0/3.0);
}

int scale_up_steps_required(double lab_volume, double production_volume,
                             double max_volume_ratio)
{
    if (lab_volume <= 0.0 || production_volume <= lab_volume ||
        max_volume_ratio <= 1.0) {
        return 0;
    }

    double total_ratio = production_volume / lab_volume;
    if (total_ratio <= max_volume_ratio) return 1;

    /* N needed such that (max_volume_ratio)^N >= total_ratio */
    /* N = ceil(log(total_ratio) / log(max_volume_ratio)) */
    double n_steps = ceil(log(total_ratio) / log(max_volume_ratio));
    return (int)n_steps;
}

/* ---------------------------------------------------------------------------
 * L2: Utility functions
 * ------------------------------------------------------------------------- */

const char* scale_up_strategy_name(ScaleUpStrategy strategy)
{
    switch (strategy) {
        case SCALE_UP_CONSTANT_POWER_PER_VOLUME: return "Constant P/V";
        case SCALE_UP_CONSTANT_TIP_SPEED:        return "Constant tip speed";
        case SCALE_UP_CONSTANT_REYNOLDS:         return "Constant Re";
        case SCALE_UP_CONSTANT_MIXING_TIME:      return "Constant mixing time";
        case SCALE_UP_CONSTANT_KLA:              return "Constant kLa";
        case SCALE_UP_CONSTANT_SHEAR:            return "Constant shear";
        case SCALE_UP_CONSTANT_HEAT_TRANSFER:    return "Constant heat transfer";
        case SCALE_UP_GEOMETRIC_SIMILARITY:      return "Geometric similarity";
        case SCALE_UP_MULTI_CRITERION_OPTIMAL:   return "Multi-criterion optimal";
        case SCALE_UP_REVENUE_OPTIMAL:           return "Revenue optimal";
        default:                                  return "Unknown";
    }
}

const char* reactor_type_name(ReactorType type)
{
    switch (type) {
        case REACTOR_TYPE_BATCH:          return "Batch STR";
        case REACTOR_TYPE_CSTR:           return "CSTR";
        case REACTOR_TYPE_PFR:            return "Plug Flow";
        case REACTOR_TYPE_BUBBLE_COLUMN:  return "Bubble Column";
        case REACTOR_TYPE_AIRLIFT:        return "Airlift";
        case REACTOR_TYPE_FIXED_BED:      return "Fixed Bed";
        case REACTOR_TYPE_FLUIDIZED_BED:  return "Fluidized Bed";
        case REACTOR_TYPE_MICROREACTOR:   return "Microreactor";
        default:                           return "Unknown";
    }
}

void scale_up_state_print(const ScaleUpState *state, FILE *stream)
{
    if (state == NULL || stream == NULL) return;

    fprintf(stream, "============================================================\n");
    fprintf(stream, "  SCALE-UP STATE REPORT\n");
    fprintf(stream, "============================================================\n");
    fprintf(stream, "  Description:       %s\n", state->description);
    fprintf(stream, "  Reactor type:      %s\n", reactor_type_name(state->reactor_type));
    fprintf(stream, "  Scale-up strategy: %s\n", scale_up_strategy_name(state->strategy));
    fprintf(stream, "  Scale transition:  %d\n", (int)state->step);
    fprintf(stream, "\n");
    fprintf(stream, "  Laboratory scale:\n");
    fprintf(stream, "    Tank diameter:   %.3f m\n", state->lab.tank_diameter);
    fprintf(stream, "    Impeller diam:   %.3f m\n", state->lab.impeller_diameter);
    fprintf(stream, "    Liquid volume:   %.3f L\n", reactor_volume(&state->lab) * 1000.0);
    fprintf(stream, "    A/V ratio:       %.1f 1/m\n", reactor_area_to_volume(&state->lab));
    fprintf(stream, "\n");
    fprintf(stream, "  Production scale:\n");
    fprintf(stream, "    Tank diameter:   %.3f m\n", state->production.tank_diameter);
    fprintf(stream, "    Impeller diam:   %.3f m\n", state->production.impeller_diameter);
    fprintf(stream, "    Liquid volume:   %.0f L\n", reactor_volume(&state->production) * 1000.0);
    fprintf(stream, "    A/V ratio:       %.1f 1/m\n", reactor_area_to_volume(&state->production));
    fprintf(stream, "\n");
    fprintf(stream, "  Scale ratios:\n");
    fprintf(stream, "    Diameter:        %.1f x\n", state->scale_ratio_diameter);
    fprintf(stream, "    Volume:          %.0f x\n", state->scale_ratio_volume);
    fprintf(stream, "    Area:            %.0f x\n", state->scale_ratio_area);
    fprintf(stream, "============================================================\n");
}

void scale_up_state_free(ScaleUpState *state)
{
    if (state != NULL) {
        memset(state, 0, sizeof(ScaleUpState));
    }
}