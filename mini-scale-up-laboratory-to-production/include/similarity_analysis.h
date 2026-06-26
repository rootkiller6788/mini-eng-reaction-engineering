/**
 * @file similarity_analysis.h
 * @brief Similarity criteria analysis for reactor scale-up
 *
 * Five levels of similarity govern successful scale-up:
 *  1. Geometric similarity  -- shapes are proportional
 *  2. Kinematic similarity  -- velocity fields are proportional
 *  3. Dynamic similarity    -- force ratios are preserved
 *  4. Thermal similarity    -- temperature fields are proportional
 *  5. Chemical similarity   -- reaction rates relative to transport
 *
 * References:
 *   - Johnstone, R.E. & Thring, M.W. (1957) "Pilot Plants, Models,
 *     and Scale-up Methods in Chemical Engineering"
 *   - Zlokarnik, M. (2006) "Scale-up in Chemical Engineering", 2nd ed.
 *   - Buckingham, E. (1914) "On Physically Similar Systems"
 *
 * Knowledge: L1 Definitions, L2 Core Concepts, L4 Conservation Laws
 */

#ifndef SIMILARITY_ANALYSIS_H
#define SIMILARITY_ANALYSIS_H

#include "scale_up_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---------------------------------------------------------------------------
 * L1: Similarity enumeration types
 * ------------------------------------------------------------------------- */

/**
 * @brief Geometric similarity level
 */
typedef enum {
    GEOM_SIMILARITY_PERFECT = 0,
    GEOM_SIMILARITY_GOOD,
    GEOM_SIMILARITY_ACCEPTABLE,
    GEOM_SIMILARITY_POOR,
    GEOM_SIMILARITY_NONE
} GeomSimilarityLevel;

/**
 * @brief Dynamic similarity criterion satisfied?
 */
typedef enum {
    DYN_SIMILARITY_SATISFIED = 0,
    DYN_SIMILARITY_PARTIAL,
    DYN_SIMILARITY_FAILED
} DynSimilarityResult;

/* ---------------------------------------------------------------------------
 * L1: Similarity data structures
 * ------------------------------------------------------------------------- */

/**
 * @brief Geometric similarity analysis results
 *
 * Compares aspect ratios between two reactor geometries.
 * Perfect similarity: all ratios identical.
 */
typedef struct {
    double ratio_hd_deviation;
    double ratio_dd_deviation;
    double ratio_cd_deviation;
    double ratio_bd_deviation;
    double rms_total_deviation;
    GeomSimilarityLevel level;
} GeometricSimilarityReport;

/**
 * @brief Kinematic similarity analysis
 *
 * Compares velocity ratios and flow patterns between scales.
 * Key criterion: equal Reynolds numbers imply kinematic similarity.
 */
typedef struct {
    double re_lab;
    double re_prod;
    double re_ratio;
    int    flow_regime_match;
    double tip_speed_ratio;
    double circulation_ratio;
    DynSimilarityResult result;
} KinematicSimilarityReport;

/**
 * @brief Dynamic similarity analysis
 *
 * Compares force ratios: inertial/viscous (Re), inertial/gravitational (Fr),
 * inertial/surface tension (We). Complete dynamic similarity requires
 * matching all relevant dimensionless groups.
 */
typedef struct {
    double reynolds_lab;
    double reynolds_prod;
    double froude_lab;
    double froude_prod;
    double weber_lab;
    double weber_prod;
    double power_number_lab;
    double power_number_prod;
    DynSimilarityResult re_match;
    DynSimilarityResult fr_match;
    DynSimilarityResult we_match;
    DynSimilarityResult overall_result;
} DynamicSimilarityReport;

/**
 * @brief Thermal similarity analysis
 *
 * Compares heat transfer regimes. Key groups: Nusselt, Prandtl,
 * and the ratio of heat generation to heat removal capacity.
 */
typedef struct {
    double nu_lab;
    double nu_prod;
    double pr_lab;
    double pr_prod;
    double heat_removal_per_volume_lab;
    double heat_removal_per_volume_prod;
    double thermal_time_constant_lab;
    double thermal_time_constant_prod;
    int    is_heat_transfer_limited;
    double temperature_hotspot_risk;
} ThermalSimilarityReport;

/**
 * @brief Chemical similarity analysis
 *
 * Compares reaction-transport interactions. Key criterion:
 * equal Damkoehler numbers imply chemical similarity.
 * Da = (reaction rate) / (mixing/mass-transfer rate)
 */
typedef struct {
    double da_i_lab;
    double da_i_prod;
    double da_ii_lab;
    double da_ii_prod;
    double da_iii_lab;
    double da_iii_prod;
    double da_iv_lab;
    double da_iv_prod;
    int    is_mixing_limited;
    int    is_mass_transfer_limited;
    double selectivity_risk_factor;
} ChemicalSimilarityReport;

/* ---------------------------------------------------------------------------
 * L2: Similarity analysis functions
 * ------------------------------------------------------------------------- */

/**
 * @brief Analyze geometric similarity between two reactor geometries
 *
 * Computes deviation of key aspect ratios (H/D, d/D, C/D, B/D)
 * and classifies the similarity level.
 *
 * @param lab Laboratory geometry
 * @param prod Production geometry
 * @return GeometricSimilarityReport with full analysis
 */
GeometricSimilarityReport analyze_geometric_similarity(
    const ReactorGeometry *lab, const ReactorGeometry *prod);

/**
 * @brief Analyze kinematic similarity via Reynolds number comparison
 *
 * Computes mixing Reynolds numbers at both scales and compares
 * flow regimes. Re_mix = rho * N * d^2 / mu.
 *
 * @param lab_cond Lab operating conditions
 * @param lab_geom Lab geometry
 * @param prod_cond Production operating conditions
 * @param prod_geom Production geometry
 * @return KinematicSimilarityReport
 */
KinematicSimilarityReport analyze_kinematic_similarity(
    const OperatingConditions *lab_cond, const ReactorGeometry *lab_geom,
    const OperatingConditions *prod_cond, const ReactorGeometry *prod_geom);

/**
 * @brief Analyze dynamic similarity via force ratio comparison
 *
 * Compares Re, Fr, We, and Np between scales.
 * For stirred tanks, Re matching is usually most critical.
 *
 * Fr = N^2 * d / g, We = rho * N^2 * d^3 / sigma, Np = P / (rho * N^3 * d^5)
 *
 * @param lab_cond Lab operating conditions
 * @param lab_geom Lab geometry
 * @param lab_mix Lab mixing characteristics
 * @param prod_cond Production operating conditions
 * @param prod_geom Production geometry
 * @param prod_mix Production mixing characteristics
 * @return DynamicSimilarityReport
 */
DynamicSimilarityReport analyze_dynamic_similarity(
    const OperatingConditions *lab_cond, const ReactorGeometry *lab_geom,
    const MixingCharacteristics *lab_mix,
    const OperatingConditions *prod_cond, const ReactorGeometry *prod_geom,
    const MixingCharacteristics *prod_mix);

/**
 * @brief Analyze thermal similarity between reactor scales
 *
 * Key insight: heat generation scales with V ~ D^3 while
 * heat removal scales with A ~ D^2. Therefore A/V ~ 1/D.
 * Large reactors are inherently harder to cool.
 *
 * @param lab_heat Lab heat transfer parameters
 * @param lab_geom Lab geometry (for A/V calculation)
 * @param lab_rxn Lab reaction kinetics
 * @param prod_heat Production heat transfer parameters
 * @param prod_geom Production geometry
 * @param prod_rxn Production reaction kinetics
 * @return ThermalSimilarityReport
 */
ThermalSimilarityReport analyze_thermal_similarity(
    const HeatTransferScale *lab_heat, const ReactorGeometry *lab_geom,
    const ReactionKinetics *lab_rxn,
    const HeatTransferScale *prod_heat, const ReactorGeometry *prod_geom,
    const ReactionKinetics *prod_rxn);

/**
 * @brief Analyze chemical similarity via Damkoehler number comparison
 *
 * Da_I  = reaction rate / convective transport
 * Da_II = reaction rate / diffusive transport
 * Da_III = heat generation / convective heat removal
 * Da_IV  = heat generation / conductive heat removal
 *
 * @param lab_rxn Lab reaction kinetics
 * @param lab_mix Lab mixing characteristics
 * @param lab_mt  Lab mass transfer parameters
 * @param prod_rxn Production reaction kinetics
 * @param prod_mix Production mixing characteristics
 * @param prod_mt  Production mass transfer parameters
 * @return ChemicalSimilarityReport
 */
ChemicalSimilarityReport analyze_chemical_similarity(
    const ReactionKinetics *lab_rxn,
    const MixingCharacteristics *lab_mix,
    const MassTransferScale *lab_mt,
    const ReactionKinetics *prod_rxn,
    const MixingCharacteristics *prod_mix,
    const MassTransferScale *prod_mt);

/**
 * @brief Compute the mixing Reynolds number
 *
 * Re_m = rho * N * d^2 / mu
 *
 * @param density Fluid density [kg/m^3]
 * @param viscosity Dynamic viscosity [Pa*s]
 * @param impeller_speed Rotational speed [1/s]
 * @param impeller_diameter Impeller diameter [m]
 * @return Mixing Reynolds number [-]
 */
double compute_reynolds_mixing(double density, double viscosity,
                                double impeller_speed, double impeller_diameter);

/**
 * @brief Compute the Froude number for mixing
 *
 * Fr = N^2 * d / g
 * Relevant when free surface vortexing affects mixing.
 *
 * @param impeller_speed Rotational speed [1/s]
 * @param impeller_diameter Impeller diameter [m]
 * @return Froude number [-]
 */
double compute_froude_mixing(double impeller_speed, double impeller_diameter);

/**
 * @brief Compute the Weber number for mixing
 *
 * We = rho * N^2 * d^3 / sigma
 * Relevant for gas-liquid dispersion and bubble breakup.
 *
 * @param density Fluid density [kg/m^3]
 * @param surface_tension Surface tension [N/m]
 * @param impeller_speed Rotational speed [1/s]
 * @param impeller_diameter Impeller diameter [m]
 * @return Weber number [-]
 */
double compute_weber_mixing(double density, double surface_tension,
                             double impeller_speed, double impeller_diameter);

/**
 * @brief Classify mixing flow regime from Reynolds number
 *
 * Laminar: Re < 10
 * Transitional: 10 <= Re < 10000
 * Fully turbulent: Re >= 10000
 *
 * @param re Mixing Reynolds number [-]
 * @return Flow regime classification
 */
MixingFlowRegime classify_mixing_regime(double re);

/**
 * @brief Compute Prandtl number
 *
 * Pr = cp * mu / k
 *
 * @param cp Specific heat [J/(kg*K)]
 * @param mu Dynamic viscosity [Pa*s]
 * @param k Thermal conductivity [W/(m*K)]
 * @return Prandtl number [-]
 */
double compute_prandtl(double cp, double mu, double k);

/**
 * @brief Compute Nusselt number for stirred tank (jacket side)
 *
 * Nu = 0.74 * Re^(2/3) * Pr^(1/3) * (mu/mu_w)^(0.14)
 * Classical correlation for jacketed stirred vessels.
 *
 * @param re Mixing Reynolds number [-]
 * @param pr Prandtl number [-]
 * @param viscosity_bulk Bulk viscosity [Pa*s]
 * @param viscosity_wall Viscosity at wall temperature [Pa*s]
 * @return Nusselt number [-]
 */
double compute_nusselt_jacketed_vessel(double re, double pr,
                                        double viscosity_bulk,
                                        double viscosity_wall);

/**
 * @brief Print similarity report to stream
 *
 * @param geo Geometric similarity report
 * @param kin Kinematic similarity report (can be NULL)
 * @param dyn Dynamic similarity report (can be NULL)
 * @param th  Thermal similarity report (can be NULL)
 * @param ch  Chemical similarity report (can be NULL)
 * @param stream Output FILE pointer
 */
void similarity_report_print(const GeometricSimilarityReport *geo,
                              const KinematicSimilarityReport *kin,
                              const DynamicSimilarityReport *dyn,
                              const ThermalSimilarityReport *th,
                              const ChemicalSimilarityReport *ch,
                              FILE *stream);

#ifdef __cplusplus
}
#endif

#endif /* SIMILARITY_ANALYSIS_H */