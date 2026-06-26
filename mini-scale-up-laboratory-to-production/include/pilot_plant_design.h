/**
 * @file pilot_plant_design.h
 * @brief Pilot plant design methodology for scale-up validation
 *
 * Pilot plants bridge laboratory discovery and commercial production.
 * They provide the data needed to validate scale-up rules, identify
 * unexpected scale-dependent phenomena, and produce representative
 * product samples for market testing.
 *
 * Scale-down philosophy: Design the pilot plant so that the key
 * dimensionless groups match the production target, then vary
 * operating conditions to probe the design space.
 *
 * References:
 *   - Palluzi, R.P. (2008) "Pilot Plant and Laboratory Safety"
 *   - McConville, F.X. (2002) "The Pilot Plant Real Book"
 *   - Donati, G. & Paludetto, R. (1997) "Scale-up of Chemical Processes"
 *
 * Knowledge: L6 Engineering Problems, L7 Applications
 */

#ifndef PILOT_PLANT_DESIGN_H
#define PILOT_PLANT_DESIGN_H

#include "scale_up_core.h"
#include "similarity_analysis.h"
#include "scale_up_rules.h"
#include "dimensionless_groups.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L6: Pilot plant data structures
 * ------------------------------------------------------------------------- */

/**
 * @brief Pilot plant measurement data point
 *
 * Represents a single operating condition tested in the pilot plant.
 */
typedef struct {
    double time;                    /**< Measurement time [s] */
    double conversion;              /**< Conversion X [-] */
    double selectivity;             /**< Selectivity to desired product [-] */
    double yield;                   /**< Yield of desired product [-] */
    double temperature;             /**< Reactor temperature [K] */
    double pressure;                /**< Reactor pressure [Pa] */
    double impeller_speed;          /**< Impeller speed [1/s] */
    double power_input;             /**< Mechanical power [W] */
    double product_concentration;   /**< Product outlet conc [mol/m^3] */
    double byproduct_concentration; /**< Byproduct outlet conc [mol/m^3] */
} PilotPlantDataPoint;

/**
 * @brief Pilot plant experimental campaign
 *
 * A series of measurements at different operating conditions
 * designed to validate scale-up predictions.
 */
typedef struct {
    PilotPlantDataPoint *points;
    size_t n_points;
    double lab_volume;              /**< Laboratory reactor volume [m^3] */
    double pilot_volume;            /**< Pilot reactor volume [m^3] */
    double production_volume;       /**< Target production volume [m^3] */
    ScaleUpStrategy strategies_tested[8];
    int n_strategies_tested;
    char campaign_name[128];
    char product_name[128];
    int is_completed;
} PilotPlantCampaign;

/**
 * @brief Scale-up validation result comparing pilot to lab
 */
typedef struct {
    double conversion_lab;
    double conversion_pilot;
    double conversion_deviation;
    double selectivity_lab;
    double selectivity_pilot;
    double selectivity_deviation;
    double yield_lab;
    double yield_pilot;
    double yield_deviation;
    double mixing_time_lab;
    double mixing_time_pilot;
    double mixing_time_ratio;
    double heat_transfer_limit_lab;
    double heat_transfer_limit_pilot;
    int    is_validated;
    double confidence_score;
    char   failure_reason[256];
} ScaleUpValidation;

/**
 * @brief Pilot plant design specification
 */
typedef struct {
    double volume;                  /**< Pilot reactor volume [m^3] */
    double volume_ratio_to_lab;     /**< Pilot/Lab volume ratio [-] */
    double volume_ratio_to_prod;    /**< Production/Pilot volume ratio [-] */
    ReactorGeometry geometry;       /**< Pilot reactor geometry */
    OperatingConditions design_conditions; /**< Nominal operating point */
    double design_turnover_rate;    /**< Number of pilot batches per day */
    double design_campaign_duration;/**< Campaign duration [days] */
    double budget_estimate;         /**< Estimated cost [USD] */
    char safety_notes[512];         /**< Safety considerations */
} PilotPlantDesign;

/* ---------------------------------------------------------------------------
 * L6: Pilot plant design and analysis functions
 * ------------------------------------------------------------------------- */

/**
 * @brief Design a pilot plant at an intermediate scale
 *
 * Standard practice: pilot volume is geometric mean of lab and production.
 * V_pilot = sqrt(V_lab * V_prod) ensures manageable scale-up step.
 *
 * @param lab_geom Laboratory geometry
 * @param production_volume Target production volume [m^3]
 * @param max_step_ratio Maximum volume ratio per step (default: 10)
 * @return PilotPlantDesign with recommended geometry and conditions
 */
PilotPlantDesign pilot_plant_design_geometric_mean(
    const ReactorGeometry *lab_geom,
    double production_volume,
    double max_step_ratio);

/**
 * @brief Design pilot plant using scale-down methodology
 *
 * Start from the production design and scale down, ensuring
 * that the pilot preserves the production-limiting phenomenon.
 *
 * @param prod_geom Target production geometry
 * @param prod_cond Target production operating conditions
 * @param limiting_phenomenon Scale-up strategy that limits production
 * @param pilot_volume Desired pilot volume [m^3]
 * @return PilotPlantDesign
 */
PilotPlantDesign pilot_plant_design_scale_down(
    const ReactorGeometry *prod_geom,
    const OperatingConditions *prod_cond,
    ScaleUpStrategy limiting_phenomenon,
    double pilot_volume);

/**
 * @brief Compute the optimal pilot plant volume
 *
 * Balances information value (smaller step ratio gives more data)
 * against cost (more intermediate scales cost more).
 * Uses the geometric progression method: V_k = V_lab * r^k
 * where r = (V_prod / V_lab)^(1/N) for N intermediate steps.
 *
 * @param lab_volume Laboratory volume [m^3]
 * @param production_volume Production volume [m^3]
 * @param n_intermediate_scales Number of intermediate scales
 * @return Array of intermediate volumes (caller frees), length = n_intermediate_scales
 */
double* pilot_plant_optimal_intermediate_volumes(
    double lab_volume, double production_volume,
    int n_intermediate_scales);

/**
 * @brief Validate scale-up by comparing lab and pilot data
 *
 * Performs statistical comparison of conversion, selectivity,
 * and yield between lab scale and pilot scale.
 *
 * @param lab_data Array of lab data points
 * @param n_lab Number of lab data points
 * @param pilot_data Array of pilot data points
 * @param n_pilot Number of pilot data points
 * @param tolerance Relative tolerance for validation (e.g., 0.05 = 5%)
 * @return ScaleUpValidation result
 */
ScaleUpValidation validate_scale_up(const PilotPlantDataPoint *lab_data,
                                      size_t n_lab,
                                      const PilotPlantDataPoint *pilot_data,
                                      size_t n_pilot,
                                      double tolerance);

/**
 * @brief Estimate the probability of successful scale-up
 *
 * Based on historical data and similarity analysis.
 * Factors: geometric similarity quality, dynamic similarity match,
 * number of intermediate scales tested, experience with similar systems.
 *
 * @param geo_sim Geometric similarity report
 * @param kin_sim Kinematic similarity report
 * @param n_intermediate_scales Number of intermediate scales tested
 * @param has_similar_precedent Whether similar scale-up was done before (0/1)
 * @return Success probability [0, 1]
 */
double scale_up_success_probability(const GeometricSimilarityReport *geo_sim,
                                      const KinematicSimilarityReport *kin_sim,
                                      int n_intermediate_scales,
                                      int has_similar_precedent);

/**
 * @brief Run a virtual pilot plant campaign
 *
 * Evaluates performance at a set of operating conditions defined
 * by the scale-up strategy parameter sweep.
 *
 * @param design Pilot plant design
 * @param strategies Array of scale-up strategies to test
 * @param n_strategies Number of strategies
 * @param n_points_per_strategy Measurements per strategy
 * @return Populated PilotPlantCampaign
 */
PilotPlantCampaign pilot_plant_run_campaign(
    const PilotPlantDesign *design,
    const ScaleUpStrategy *strategies,
    int n_strategies,
    int n_points_per_strategy);

/**
 * @brief Free memory associated with a pilot plant campaign
 *
 * @param campaign Pointer to campaign to free
 */
void pilot_plant_campaign_free(PilotPlantCampaign *campaign);

/**
 * @brief Compute economic optimal plant capacity
 *
 * Uses the classic six-tenths rule: Cost_2 = Cost_1 * (Capacity_2/Capacity_1)^0.6
 * along with market demand and economy-of-scale analysis.
 *
 * @param lab_capacity Laboratory production capacity [kg/year]
 * @param unit_cost_lab Production cost at lab scale [USD/kg]
 * @param annual_demand Projected annual demand [kg/year]
 * @param exponent Cost-capacity exponent (typically 0.6 for chemical plants)
 * @return Optimal production capacity [kg/year]
 */
double optimal_production_capacity(double lab_capacity,
                                     double unit_cost_lab,
                                     double annual_demand,
                                     double exponent);

/**
 * @brief Estimate cost of a scaled-up reactor
 *
 * Cost = C_ref * (V / V_ref)^exponent
 * Six-tenths rule: exponent ≈ 0.6 for most chemical process equipment
 *
 * @param reference_volume Reference volume [m^3]
 * @param reference_cost Reference cost [USD]
 * @param target_volume Target volume [m^3]
 * @param exponent Cost-capacity exponent [-]
 * @return Estimated cost [USD]
 */
double estimate_reactor_cost(double reference_volume, double reference_cost,
                               double target_volume, double exponent);

/**
 * @brief Scale-up heat transfer area requirement check
 *
 * For exothermic batch/semi-batch reactors, verify that the
 * heat transfer area at scale is sufficient to remove reaction
 * heat at a safe rate (prevent thermal runaway).
 *
 * Based on the Semenov criterion for thermal stability.
 *
 * @param heat_generation_rate Heat generation rate [W]
 * @param u_overall Overall heat transfer coefficient [W/(m^2*K)]
 * @param delta_t_cooling Cooling temperature driving force [K]
 * @param phi_semenov Semenov number criterion (typically < 0.5 for safety)
 * @return Required heat transfer area [m^2]
 */
double required_heat_transfer_area(double heat_generation_rate,
                                     double u_overall,
                                     double delta_t_cooling,
                                     double phi_semenov);

/**
 * @brief Print pilot plant design specification
 *
 * @param design Pilot plant design
 * @param stream Output FILE pointer
 */
void pilot_plant_design_print(const PilotPlantDesign *design, FILE *stream);

#ifdef __cplusplus
}
#endif

#endif /* PILOT_PLANT_DESIGN_H */