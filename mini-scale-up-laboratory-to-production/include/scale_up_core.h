/**
 * @file scale_up_core.h
 * @brief Core data structures and definitions for reactor scale-up
 *
 * Scale-up from laboratory to production is the central engineering challenge
 * in chemical reaction engineering. This module provides the fundamental
 * data types for representing reactor scales, similarity transformations,
 * and scale-dependent parameters.
 *
 * Key references:
 *   - Levenspiel, O. (1999) "Chemical Reaction Engineering", 3rd ed., Ch. 10-11
 *   - Kramers, H. & Westerterp, K.R. (1963) "Elements of Chemical Reactor Design"
 *   - Nauman, E.B. (2002) "Chemical Reactor Design, Optimization, and Scaleup"
 *   - Euzen, J.P., Trambouze, P., Wauquier, J.P. (1993) "Scale-Up Methodology"
 *
 * Knowledge coverage: L1 Definitions, L2 Core Concepts, L3 Engineering Quantities
 */

#ifndef SCALE_UP_CORE_H
#define SCALE_UP_CORE_H

#include <stddef.h>
#include <math.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L1: Core Enumeration Types -- Fundamental scale-up descriptors
 * ------------------------------------------------------------------------- */

/**
 * @brief Scale-up strategy enumeration
 *
 * Represents the primary approach taken for reactor scale-up.
 * Each strategy preserves a different physical quantity during scaling.
 */
typedef enum {
    SCALE_UP_CONSTANT_POWER_PER_VOLUME = 0,
    SCALE_UP_CONSTANT_TIP_SPEED,
    SCALE_UP_CONSTANT_REYNOLDS,
    SCALE_UP_CONSTANT_MIXING_TIME,
    SCALE_UP_CONSTANT_KLA,
    SCALE_UP_CONSTANT_SHEAR,
    SCALE_UP_CONSTANT_HEAT_TRANSFER,
    SCALE_UP_GEOMETRIC_SIMILARITY,
    SCALE_UP_MULTI_CRITERION_OPTIMAL,
    SCALE_UP_REVENUE_OPTIMAL,
    SCALE_UP_NUM_SCHEMES
} ScaleUpStrategy;

/**
 * @brief Flow regime classification for stirred tank reactors
 *
 * Determined by mixing Reynolds number: Re_m = rho * N * D^2 / mu
 */
typedef enum {
    FLOW_REGIME_LAMINAR = 0,
    FLOW_REGIME_TRANSITIONAL,
    FLOW_REGIME_FULLY_TURBULENT,
    FLOW_REGIME_UNKNOWN
} MixingFlowRegime;

/**
 * @brief Scale transition type connecting laboratory to production
 */
typedef enum {
    SCALE_TRANSITION_LAB_TO_PILOT = 0,
    SCALE_TRANSITION_PILOT_TO_DEMO,
    SCALE_TRANSITION_DEMO_TO_PRODUCTION,
    SCALE_TRANSITION_LAB_TO_PRODUCTION,
    SCALE_TRANSITION_NUM
} ScaleTransitionType;

/**
 * @brief Reactor type enumeration for scale-up context
 */
typedef enum {
    REACTOR_TYPE_BATCH = 0,
    REACTOR_TYPE_CSTR,
    REACTOR_TYPE_PFR,
    REACTOR_TYPE_BUBBLE_COLUMN,
    REACTOR_TYPE_AIRLIFT,
    REACTOR_TYPE_FIXED_BED,
    REACTOR_TYPE_FLUIDIZED_BED,
    REACTOR_TYPE_MICROREACTOR,
    REACTOR_TYPE_NUM
} ReactorType;

/* ---------------------------------------------------------------------------
 * L1: Core Data Structures -- Fundamental scale-up parameterization
 * ------------------------------------------------------------------------- */

/**
 * @brief Reactor geometry parameters for stirred tank
 *
 * All linear dimensions in [m]. Standard aspect ratios are
 * H/D ~ 1.0-2.0, d/D ~ 0.25-0.50, C/D ~ 0.25-0.50, B/D ~ 0.08-0.12.
 */
typedef struct {
    double tank_diameter;
    double tank_height;
    double impeller_diameter;
    double impeller_clearance;
    double liquid_height;
    double baffle_width;
    int    n_baffles;
    int    n_impellers;
    double impeller_spacing;
    double nozzle_diameter;
    double wall_thickness;
} ReactorGeometry;

/**
 * @brief Scale-up state encapsulating lab-to-production transition
 */
typedef struct {
    ReactorGeometry lab;
    ReactorGeometry production;
    double scale_ratio_diameter;
    double scale_ratio_volume;
    double scale_ratio_area;
    ScaleUpStrategy strategy;
    ScaleTransitionType step;
    ReactorType reactor_type;
    char description[256];
} ScaleUpState;

/**
 * @brief Operating conditions at a given reactor scale
 */
typedef struct {
    double temperature;
    double pressure;
    double impeller_speed;
    double fluid_density;
    double fluid_viscosity;
    double surface_tension;
    double specific_heat;
    double thermal_conductivity;
    double feed_flow_rate;
} OperatingConditions;

/**
 * @brief Mixing characteristics quantifying agitation effectiveness
 */
typedef struct {
    double power_input;
    double power_per_volume;
    double mixing_time;
    double circulation_time;
    double tip_speed;
    double reynolds_mixing;
    double power_number;
    double pumping_number;
    double pumping_capacity;
    double shear_rate_max;
    double shear_rate_avg;
    double kolmogorov_length;
} MixingCharacteristics;

/**
 * @brief Gas-liquid mass transfer parameters
 */
typedef struct {
    double kla;
    double mass_transfer_coeff;
    double specific_area;
    double gas_holdup;
    double bubble_diameter;
    double superficial_gas_vel;
    double oxygen_transfer_rate;
} MassTransferScale;

/**
 * @brief Heat transfer limitations at production scale
 *
 * A/V ~ 1/D decreases at larger scale, making heat removal
 * the dominant scale-up constraint for exothermic reactions.
 */
typedef struct {
    double heat_transfer_coeff;
    double heat_transfer_area;
    double heat_transfer_capacity;
    double heat_generation_rate;
    double cooling_water_flow;
    double jacket_temperature;
    double adiabatic_temp_rise;
    double cooling_capacity_margin;
} HeatTransferScale;

/**
 * @brief Reaction kinetics context for scale-up decisions
 */
typedef struct {
    double rate_constant;
    double activation_energy;
    double reaction_order;
    double heat_of_reaction;
    double feed_concentration;
    double desired_conversion;
    double damkohler_number;
    double reaction_time;
} ReactionKinetics;

/**
 * @brief Physical and economic constraints bounding scale-up design
 */
typedef struct {
    double max_impeller_speed;
    double max_motor_power;
    double max_vessel_diameter;
    double max_vessel_pressure;
    double min_cooling_capacity;
    double max_shear_rate;
    double max_oxygen_demand;
    double max_residence_time;
    int    max_impellers_per_shaft;
} ScaleUpConstraints;

/* ---------------------------------------------------------------------------
 * L2: Core Function Declarations -- Scale-up parameter computation
 * ------------------------------------------------------------------------- */

/**
 * @brief Initialize laboratory-scale geometry from volume
 *
 * Standard stirred tank proportions: H/D = 1.2, d/D = 0.33,
 * C/D = 0.33, B/D = 0.10, H_L = H * 0.8.
 *
 * @param volume Vessel volume [m^3] (typical: 0.001 to 0.100)
 * @return ReactorGeometry with standard aspect ratios
 */
ReactorGeometry reactor_geometry_lab_default(double volume);

/**
 * @brief Scale reactor geometry by linear factor lambda
 *
 * All linear dimensions multiplied by scale_ratio_diameter.
 * Volume scales as lambda^3, area as lambda^2.
 *
 * @param lab_geom Pointer to laboratory geometry
 * @param scale_ratio_diameter Linear scale ratio lambda_D [-]
 * @return Scaled geometry
 *
 * Theorem: V_prod = lambda^3 * V_lab for geometric similarity
 */
ReactorGeometry reactor_geometry_scale(const ReactorGeometry *lab_geom,
                                        double scale_ratio_diameter);

/**
 * @brief Compute liquid volume in reactor
 *
 * V = (pi/4) * D^2 * H_L
 *
 * @param geom Pointer to reactor geometry
 * @return Liquid volume [m^3]
 */
double reactor_volume(const ReactorGeometry *geom);

/**
 * @brief Compute wetted surface area
 *
 * A_wet = pi * D * H_L + (pi/4) * D^2
 *
 * @param geom Pointer to reactor geometry
 * @return Wetted area [m^2]
 */
double reactor_wetted_area(const ReactorGeometry *geom);

/**
 * @brief Compute surface-to-volume ratio (critical for heat transfer)
 *
 * A/V = (4*H_L/D + 1) / H_L  for cylindrical vessel with bottom
 * At large scale, A/V decreases -- heat removal becomes limiting.
 *
 * @param geom Pointer to reactor geometry
 * @return A/V ratio [1/m]
 */
double reactor_area_to_volume(const ReactorGeometry *geom);

/**
 * @brief Initialize ScaleUpState from lab geometry and target volume
 *
 * @param lab_geom Pointer to laboratory geometry
 * @param target_volume Production target volume [m^3]
 * @param strategy Scale-up strategy to apply
 * @param reactor_type Reactor configuration type
 * @param step Scale transition classification
 * @return Initialized ScaleUpState
 */
ScaleUpState scale_up_state_init(const ReactorGeometry *lab_geom,
                                  double target_volume,
                                  ScaleUpStrategy strategy,
                                  ReactorType reactor_type,
                                  ScaleTransitionType step);

/**
 * @brief Compute production operating conditions from scale-up rule
 *
 * @param lab_cond Laboratory operating conditions
 * @param lab_geom Laboratory geometry
 * @param state ScaleUpState with production geometry populated
 * @return Production-scale operating conditions
 */
OperatingConditions scale_up_operating_conditions(
    const OperatingConditions *lab_cond,
    const ReactorGeometry *lab_geom,
    const ScaleUpState *state);

/**
 * @brief Validate ScaleUpState for physical consistency
 *
 * @param state ScaleUpState to validate
 * @return 0 if valid; 1=null_ptr, 2=neg_dim, 3=inv_ratio,
 *         4=geom_inconsistent, 5=temp_range, 6=zero_density
 */
int scale_up_state_validate(const ScaleUpState *state);

/**
 * @brief Compute geometric similarity deviation between two geometries
 *
 * RMS deviation of key ratios: H/D, d/D, C/D, B/D.
 * Zero indicates perfect geometric similarity.
 *
 * @param a First geometry
 * @param b Second geometry
 * @return RMS aspect ratio deviation [-]
 */
double geometric_similarity_deviation(const ReactorGeometry *a,
                                       const ReactorGeometry *b);

/**
 * @brief Compute linear scale ratio to achieve target volume
 *
 * lambda = (V_target / V_lab)^(1/3)
 *
 * @param lab_volume Laboratory volume [m^3]
 * @param target_volume Target volume [m^3]
 * @return Linear scale ratio lambda [-]
 */
double scale_up_ratio_from_volume(double lab_volume, double target_volume);

/**
 * @brief Estimate number of intermediate scale-up steps needed
 *
 * Conservative practice: lambda <= 10 per step (volume ratio <= 1000).
 *
 * @param lab_volume Laboratory volume [m^3]
 * @param production_volume Final production volume [m^3]
 * @param max_volume_ratio Maximum volume ratio per step
 * @return Number of required steps (rounded up)
 */
int scale_up_steps_required(double lab_volume, double production_volume,
                             double max_volume_ratio);

/**
 * @brief Print human-readable ScaleUpState summary
 *
 * @param state Pointer to ScaleUpState
 * @param stream Output FILE pointer (stdout, stderr, etc.)
 */
void scale_up_state_print(const ScaleUpState *state, FILE *stream);

/**
 * @brief Get strategy name string for display
 *
 * @param strategy ScaleUpStrategy value
 * @return Constant string describing the strategy
 */
const char* scale_up_strategy_name(ScaleUpStrategy strategy);

/**
 * @brief Get reactor type name string
 *
 * @param type ReactorType value
 * @return Constant string describing the reactor type
 */
const char* reactor_type_name(ReactorType type);

#ifdef __cplusplus
}
#endif

#endif /* SCALE_UP_CORE_H */