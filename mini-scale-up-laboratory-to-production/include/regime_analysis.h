/**
 * @file regime_analysis.h
 * @brief Regime analysis for reactor scale-up characterization
 *
 * Regime analysis identifies the rate-limiting phenomenon at each
 * scale, enabling rational scale-up strategy selection.
 *
 * The key regimes are:
 *   1. Kinetics-controlled  -- intrinsic reaction rate limits
 *   2. Mixing-controlled     -- macromixing/micromixing limits
 *   3. Mass-transfer-limited -- interfacial transport limits (gas-liquid)
 *   4. Heat-transfer-limited -- heat removal capacity limits
 *
 * At lab scale, kinetics often dominates. At production scale,
 * transport phenomena (mixing, mass transfer, heat transfer)
 * become limiting due to the A/V ~ 1/D scaling.
 *
 * References:
 *   - Kramers, H. & Westerterp, K.R. (1963) "Elements of Chemical Reactor Design"
 *   - Bourne, J.R. (2003) "Mixing and the Selectivity of Chemical Reactions"
 *   - Baldyga, J. & Bourne, J.R. (1999) "Turbulent Mixing and Chemical Reactions"
 *
 * Knowledge: L2 Core Concepts, L8 Advanced Methods
 */

#ifndef REGIME_ANALYSIS_H
#define REGIME_ANALYSIS_H

#include "scale_up_core.h"
#include "similarity_analysis.h"
#include "dimensionless_groups.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L2: Regime classification types
 * ------------------------------------------------------------------------- */

/**
 * @brief Dominant rate-limiting regime
 */
typedef enum {
    REGIME_KINETICS_CONTROLLED = 0,
    REGIME_MACROMIXING_CONTROLLED,
    REGIME_MICROMIXING_CONTROLLED,
    REGIME_MASS_TRANSFER_CONTROLLED,
    REGIME_HEAT_TRANSFER_CONTROLLED,
    REGIME_MIXED_KINETICS_MASS_TRANSFER,
    REGIME_MIXED_KINETICS_HEAT_TRANSFER,
    REGIME_UNDETERMINED
} RateLimitingRegime;

/**
 * @brief Regime map for stirred tank reactors
 *
 * Provides a comprehensive evaluation of which physical
 * process controls the observed reaction behavior.
 */
typedef struct {
    RateLimitingRegime dominant_regime;
    double reaction_time_scale;
    double mixing_time_scale;
    double mass_transfer_time_scale;
    double heat_transfer_time_scale;
    double circulation_time_scale;
    double mixing_damkohler;
    double mass_transfer_damkohler;
    double heat_transfer_damkohler;
    double regime_boundary_proximity;
    int    is_regime_shift_expected_on_scaleup;
    char   regime_description[256];
} RegimeMap;

/**
 * @brief Regime transition prediction
 *
 * Predicts if and how the rate-limiting regime will change
 * during scale-up from lab to production.
 */
typedef struct {
    RateLimitingRegime regime_at_lab;
    RateLimitingRegime regime_at_production;
    int    will_regime_shift;
    double critical_scale_ratio_for_shift;
    const char *triggering_phenomenon;
    double severity;
    char   recommendation[256];
} RegimeTransition;

/**
 * @brief Micromixing analysis (Bourne reactions)
 *
 * Micromixing affects selectivity for fast competitive-consecutive
 * reactions. The Bourne reaction system (1-naphthol + diazotized
 * sulfanilic acid) is the classical diagnostic.
 */
typedef struct {
    double segregation_index;
    double micromixing_time;
    double engulfment_rate;
    double local_energy_dissipation;
    int    is_micromixing_limiting;
} MicromixingAnalysis;

/* ---------------------------------------------------------------------------
 * L2: Characteristic time scale computation
 * ------------------------------------------------------------------------- */

/**
 * @brief Compute characteristic reaction time
 *
 * For n-th order reaction: t_rxn = 1 / (k * C_A0^(n-1))
 * For first order: t_rxn = 1/k
 *
 * @param rate_constant Reaction rate constant [(m^3/mol)^(n-1)/s]
 * @param feed_concentration Feed concentration [mol/m^3]
 * @param reaction_order Reaction order n [-]
 * @return Characteristic reaction time [s]
 */
double characteristic_reaction_time(double rate_constant,
                                      double feed_concentration,
                                      double reaction_order);

/**
 * @brief Compute characteristic mixing time scale
 *
 * t_mix = circulation_time * ln(molecular_diffusion_threshold)
 * For turbulent flow: t_mix ≈ V / (Nq * N * d^3)
 *
 * @param volume Reactor volume [m^3]
 * @param pumping_capacity Pumping capacity [m^3/s]
 * @return Mixing time scale [s]
 */
double characteristic_mixing_time(double volume, double pumping_capacity);

/**
 * @brief Compute characteristic mass transfer time
 *
 * t_mt = 1 / kLa  (time for concentration to reach ~63% of equilibrium)
 *
 * @param kla Volumetric mass transfer coefficient [1/s]
 * @return Mass transfer time scale [s]
 */
double characteristic_mass_transfer_time(double kla);

/**
 * @brief Compute characteristic heat transfer time
 *
 * t_ht = rho * cp * V / (U * A)
 * Represents the time constant for thermal equilibration.
 *
 * @param density [kg/m^3]
 * @param specific_heat [J/(kg*K)]
 * @param volume Reactor volume [m^3]
 * @param u_overall Overall heat transfer coefficient [W/(m^2*K)]
 * @param area Heat transfer area [m^2]
 * @return Heat transfer time constant [s]
 */
double characteristic_heat_transfer_time(double density, double specific_heat,
                                           double volume, double u_overall,
                                           double area);

/**
 * @brief Compute characteristic circulation time
 *
 * t_circ = V / Q_pump
 * Single-pass circulation loop time for stirred tank.
 *
 * @param volume Reactor volume [m^3]
 * @param pumping_capacity Pumping capacity [m^3/s]
 * @return Circulation time [s]
 */
double characteristic_circulation_time(double volume,
                                         double pumping_capacity);

/* ---------------------------------------------------------------------------
 * L8: Regime analysis and transition prediction
 * ------------------------------------------------------------------------- */

/**
 * @brief Perform complete regime analysis
 *
 * Computes all characteristic time scales and identifies
 * the dominant rate-limiting regime at the current scale.
 *
 * @param rxn Reaction kinetics parameters
 * @param mix Mixing characteristics
 * @param mt  Mass transfer parameters
 * @param ht  Heat transfer parameters
 * @param geom Reactor geometry (for volume)
 * @return RegimeMap with full analysis
 */
RegimeMap analyze_regime(const ReactionKinetics *rxn,
                          const MixingCharacteristics *mix,
                          const MassTransferScale *mt,
                          const HeatTransferScale *ht,
                          const ReactorGeometry *geom);

/**
 * @brief Predict regime transition during scale-up
 *
 * Compares regime maps at lab and production scales to detect
 * if the rate-limiting step shifts during scale-up.
 *
 * @param lab_regime Regime map at laboratory scale
 * @param prod_regime Regime map at production scale
 * @param lab_geom Lab geometry
 * @param prod_geom Production geometry
 * @return RegimeTransition prediction
 */
RegimeTransition predict_regime_transition(const RegimeMap *lab_regime,
                                             const RegimeMap *prod_regime,
                                             const ReactorGeometry *lab_geom,
                                             const ReactorGeometry *prod_geom);

/**
 * @brief Analyze micromixing effects on selectivity
 *
 * Uses the engulfment model (Baldyga & Bourne):
 *   E = 0.058 * (epsilon/nu)^(1/2)
 * where E is the engulfment rate [1/s].
 *
 * The segregation index X_s indicates micromixing quality:
 *   X_s → 0: perfect micromixing
 *   X_s → 1: complete segregation
 *
 * @param power_per_volume Specific power input [W/m^3]
 * @param kinematic_viscosity Kinematic viscosity nu [m^2/s]
 * @return MicromixingAnalysis
 */
MicromixingAnalysis analyze_micromixing(double power_per_volume,
                                          double kinematic_viscosity);

/**
 * @brief Compute scale-up regime severity index
 *
 * Quantifies how severely the scale-up is affected by regime transitions.
 * Based on the ratio of mixing/reaction time scales and the
 * A/V deficit at production scale.
 *
 * 0.0 = benign (kinetics controlled at all scales)
 * 0.5 = moderate attention needed
 * 1.0 = critical (regime shift expected, pilot plant essential)
 *
 * @param lab_regime Laboratory RegimeMap
 * @param prod_regime Production RegimeMap
 * @param scale_ratio Linear scale ratio [-]
 * @return Severity index [0, 1]
 */
double regime_shift_severity(const RegimeMap *lab_regime,
                               const RegimeMap *prod_regime,
                               double scale_ratio);

/**
 * @brief Recommend scale-up strategy based on regime analysis
 *
 * Automates the selection of the most appropriate scale-up rule
 * based on which phenomenon is rate-limiting.
 *
 * @param regime Regime map at lab scale
 * @param regime_pred Regime transition prediction
 * @return Recommended ScaleUpStrategy
 */
ScaleUpStrategy regime_recommend_strategy(const RegimeMap *regime,
                                            const RegimeTransition *regime_pred);

/**
 * @brief Check for potential thermal runaway at production scale
 *
 * Uses Semenov criterion: thermal runaway possible when
 * Semenov number Se = (Q_gen * E_a) / (U * A * R * T^2) > critical
 *
 * @param heat_generation_rate [W]
 * @param activation_energy [J/mol]
 * @param u_overall Overall heat transfer coefficient [W/(m^2*K)]
 * @param area Heat transfer area [m^2]
 * @param temperature Operating temperature [K]
 * @return 0 if safe, 1 if marginal, 2 if imminent runaway risk
 */
int check_thermal_runaway_risk(double heat_generation_rate,
                                 double activation_energy,
                                 double u_overall, double area,
                                 double temperature);

/**
 * @brief Print regime map to stream
 *
 * @param map Regime map
 * @param stream Output FILE pointer
 */
void regime_map_print(const RegimeMap *map, FILE *stream);

/**
 * @brief Print regime transition prediction to stream
 *
 * @param trans Regime transition prediction
 * @param stream Output FILE pointer
 */
void regime_transition_print(const RegimeTransition *trans, FILE *stream);

#ifdef __cplusplus
}
#endif

#endif /* REGIME_ANALYSIS_H */