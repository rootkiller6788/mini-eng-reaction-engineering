/**
 * @file similarity_analysis.c
 * @brief Similarity criteria analysis implementations
 *
 * Implements the five-level similarity analysis (geometric, kinematic,
 * dynamic, thermal, chemical) for stirred tank reactor scale-up.
 *
 * Knowledge: L2 Core Concepts, L4 Conservation Laws
 */

#include "similarity_analysis.h"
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
 * L2: Geometric similarity analysis
 * ------------------------------------------------------------------------- */

GeometricSimilarityReport analyze_geometric_similarity(
    const ReactorGeometry *lab, const ReactorGeometry *prod)
{
    GeometricSimilarityReport report;
    memset(&report, 0, sizeof(report));

    if (lab == NULL || prod == NULL) {
        report.level = GEOM_SIMILARITY_NONE;
        return report;
    }

    /* Compute aspect ratio deviations */
    double hd_lab = (lab->tank_diameter > 0.0) ? lab->tank_height / lab->tank_diameter : 0.0;
    double hd_prod = (prod->tank_diameter > 0.0) ? prod->tank_height / prod->tank_diameter : 0.0;
    report.ratio_hd_deviation = (hd_lab > 0.0) ? fabs(hd_prod - hd_lab) / hd_lab : 0.0;

    double dd_lab = (lab->tank_diameter > 0.0) ? lab->impeller_diameter / lab->tank_diameter : 0.0;
    double dd_prod = (prod->tank_diameter > 0.0) ? prod->impeller_diameter / prod->tank_diameter : 0.0;
    report.ratio_dd_deviation = (dd_lab > 0.0) ? fabs(dd_prod - dd_lab) / dd_lab : 0.0;

    double cd_lab = (lab->tank_diameter > 0.0) ? lab->impeller_clearance / lab->tank_diameter : 0.0;
    double cd_prod = (prod->tank_diameter > 0.0) ? prod->impeller_clearance / prod->tank_diameter : 0.0;
    report.ratio_cd_deviation = (cd_lab > 0.0) ? fabs(cd_prod - cd_lab) / cd_lab : 0.0;

    double bd_lab = (lab->tank_diameter > 0.0) ? lab->baffle_width / lab->tank_diameter : 0.0;
    double bd_prod = (prod->tank_diameter > 0.0) ? prod->baffle_width / prod->tank_diameter : 0.0;
    report.ratio_bd_deviation = (bd_lab > 0.0) ? fabs(bd_prod - bd_lab) / bd_lab : 0.0;

    double rms = sqrt((report.ratio_hd_deviation * report.ratio_hd_deviation +
                       report.ratio_dd_deviation * report.ratio_dd_deviation +
                       report.ratio_cd_deviation * report.ratio_cd_deviation +
                       report.ratio_bd_deviation * report.ratio_bd_deviation) / 4.0);
    report.rms_total_deviation = rms;

    if (rms < 0.01)        report.level = GEOM_SIMILARITY_PERFECT;
    else if (rms < 0.05)   report.level = GEOM_SIMILARITY_GOOD;
    else if (rms < 0.15)   report.level = GEOM_SIMILARITY_ACCEPTABLE;
    else if (rms < 0.50)   report.level = GEOM_SIMILARITY_POOR;
    else                   report.level = GEOM_SIMILARITY_NONE;

    return report;
}

/* ---------------------------------------------------------------------------
 * L2: Kinematic similarity analysis
 * ------------------------------------------------------------------------- */

KinematicSimilarityReport analyze_kinematic_similarity(
    const OperatingConditions *lab_cond, const ReactorGeometry *lab_geom,
    const OperatingConditions *prod_cond, const ReactorGeometry *prod_geom)
{
    KinematicSimilarityReport report;
    memset(&report, 0, sizeof(report));

    if (lab_cond == NULL || lab_geom == NULL ||
        prod_cond == NULL || prod_geom == NULL) {
        report.result = DYN_SIMILARITY_FAILED;
        return report;
    }

    /* Compute mixing Reynolds numbers */
    report.re_lab  = compute_reynolds_mixing(lab_cond->fluid_density,
                        lab_cond->fluid_viscosity,
                        lab_cond->impeller_speed,
                        lab_geom->impeller_diameter);

    report.re_prod = compute_reynolds_mixing(prod_cond->fluid_density,
                        prod_cond->fluid_viscosity,
                        prod_cond->impeller_speed,
                        prod_geom->impeller_diameter);

    report.re_ratio = (report.re_lab > 0.0) ?
                      report.re_prod / report.re_lab : 0.0;

    /* Check flow regime match */
    MixingFlowRegime reg_lab  = classify_mixing_regime(report.re_lab);
    MixingFlowRegime reg_prod = classify_mixing_regime(report.re_prod);
    report.flow_regime_match  = (reg_lab == reg_prod) ? 1 : 0;

    /* Tip speed ratio */
    double tip_lab  = M_PI * lab_cond->impeller_speed * lab_geom->impeller_diameter;
    double tip_prod = M_PI * prod_cond->impeller_speed * prod_geom->impeller_diameter;
    report.tip_speed_ratio = (tip_lab > 0.0) ? tip_prod / tip_lab : 0.0;

    /* Circulation ratio proxy (using pumping capacity ratio) */
    double v_lab  = reactor_volume(lab_geom);
    double v_prod = reactor_volume(prod_geom);
    double q_lab  = (lab_cond->impeller_speed > 0.0 && lab_geom->impeller_diameter > 0.0) ?
                    v_lab / (0.72 * lab_cond->impeller_speed *
                             pow(lab_geom->impeller_diameter, 3.0)) : 0.0;
    double q_prod = (prod_cond->impeller_speed > 0.0 && prod_geom->impeller_diameter > 0.0) ?
                    v_prod / (0.72 * prod_cond->impeller_speed *
                             pow(prod_geom->impeller_diameter, 3.0)) : 0.0;
    report.circulation_ratio = (q_lab > 0.0) ? q_prod / q_lab : 0.0;

    /* Determine overall result */
    if (fabs(report.re_ratio - 1.0) < 0.05 && report.flow_regime_match) {
        report.result = DYN_SIMILARITY_SATISFIED;
    } else if (report.flow_regime_match) {
        report.result = DYN_SIMILARITY_PARTIAL;
    } else {
        report.result = DYN_SIMILARITY_FAILED;
    }

    return report;
}

/* ---------------------------------------------------------------------------
 * L2: Dynamic similarity analysis
 * ------------------------------------------------------------------------- */

DynamicSimilarityReport analyze_dynamic_similarity(
    const OperatingConditions *lab_cond, const ReactorGeometry *lab_geom,
    const MixingCharacteristics *lab_mix,
    const OperatingConditions *prod_cond, const ReactorGeometry *prod_geom,
    const MixingCharacteristics *prod_mix)
{
    DynamicSimilarityReport report;
    memset(&report, 0, sizeof(report));

    if (lab_cond == NULL || lab_geom == NULL ||
        prod_cond == NULL || prod_geom == NULL) {
        report.overall_result = DYN_SIMILARITY_FAILED;
        return report;
    }

    /* Reynolds numbers */
    report.reynolds_lab  = compute_reynolds_mixing(lab_cond->fluid_density,
                              lab_cond->fluid_viscosity,
                              lab_cond->impeller_speed,
                              lab_geom->impeller_diameter);
    report.reynolds_prod = compute_reynolds_mixing(prod_cond->fluid_density,
                              prod_cond->fluid_viscosity,
                              prod_cond->impeller_speed,
                              prod_geom->impeller_diameter);

    /* Froude numbers */
    report.froude_lab  = compute_froude_mixing(lab_cond->impeller_speed,
                           lab_geom->impeller_diameter);
    report.froude_prod = compute_froude_mixing(prod_cond->impeller_speed,
                           prod_geom->impeller_diameter);

    /* Weber numbers */
    report.weber_lab  = compute_weber_mixing(lab_cond->fluid_density,
                          lab_cond->surface_tension,
                          lab_cond->impeller_speed,
                          lab_geom->impeller_diameter);
    report.weber_prod = compute_weber_mixing(prod_cond->fluid_density,
                          prod_cond->surface_tension,
                          prod_cond->impeller_speed,
                          prod_geom->impeller_diameter);

    /* Power numbers */
    if (lab_mix != NULL) {
        report.power_number_lab = lab_mix->power_number;
    }
    if (prod_mix != NULL) {
        report.power_number_prod = prod_mix->power_number;
    }

    /* Match assessment */
    report.re_match = (report.reynolds_lab > 0.0 &&
        fabs(report.reynolds_prod / report.reynolds_lab - 1.0) < 0.10)
        ? DYN_SIMILARITY_SATISFIED : DYN_SIMILARITY_FAILED;

    report.fr_match = (report.froude_lab > 0.0 &&
        fabs(report.froude_prod / report.froude_lab - 1.0) < 0.10)
        ? DYN_SIMILARITY_SATISFIED : DYN_SIMILARITY_FAILED;

    report.we_match = (report.weber_lab > 0.0 &&
        fabs(report.weber_prod / report.weber_lab - 1.0) < 0.10)
        ? DYN_SIMILARITY_SATISFIED : DYN_SIMILARITY_FAILED;

    /* Complete dynamic similarity is impossible at different scales.
       At minimum, Re must be turbulent at both scales. */
    if (report.re_match == DYN_SIMILARITY_SATISFIED) {
        report.overall_result = DYN_SIMILARITY_SATISFIED;
    } else if (classify_mixing_regime(report.reynolds_lab) ==
               classify_mixing_regime(report.reynolds_prod)) {
        report.overall_result = DYN_SIMILARITY_PARTIAL;
    } else {
        report.overall_result = DYN_SIMILARITY_FAILED;
    }

    return report;
}

/* ---------------------------------------------------------------------------
 * L2: Thermal similarity analysis
 * ------------------------------------------------------------------------- */

ThermalSimilarityReport analyze_thermal_similarity(
    const HeatTransferScale *lab_heat, const ReactorGeometry *lab_geom,
    const ReactionKinetics *lab_rxn,
    const HeatTransferScale *prod_heat, const ReactorGeometry *prod_geom,
    const ReactionKinetics *prod_rxn)
{
    ThermalSimilarityReport report;
    memset(&report, 0, sizeof(report));

    if (lab_heat == NULL || lab_geom == NULL || lab_rxn == NULL ||
        prod_heat == NULL || prod_geom == NULL || prod_rxn == NULL) {
        return report;
    }

    /* Nusselt numbers (computed from U*D/k) */
    double k_typical = 0.6; /* W/(m*K) for water-like fluids */
    report.nu_lab  = (k_typical > 0.0) ?
        lab_heat->heat_transfer_coeff * lab_geom->tank_diameter / k_typical : 0.0;
    report.nu_prod = (k_typical > 0.0) ?
        prod_heat->heat_transfer_coeff * prod_geom->tank_diameter / k_typical : 0.0;

    /* Prandtl numbers (assumed similar if same fluid) */
    report.pr_lab  = lab_heat->heat_transfer_coeff > 0.0 ? 7.0 : 0.0;
    report.pr_prod = prod_heat->heat_transfer_coeff > 0.0 ? 7.0 : 0.0;

    /* Heat removal per volume: UA * DeltaT / V */
    double delta_t = 20.0; /* typical jacket approach */
    double v_lab  = reactor_volume(lab_geom);
    double v_prod = reactor_volume(prod_geom);

    report.heat_removal_per_volume_lab = (v_lab > 0.0) ?
        lab_heat->heat_transfer_coeff * lab_heat->heat_transfer_area *
        delta_t / v_lab : 0.0;
    report.heat_removal_per_volume_prod = (v_prod > 0.0) ?
        prod_heat->heat_transfer_coeff * prod_heat->heat_transfer_area *
        delta_t / v_prod : 0.0;

    /* Thermal time constants */
    double rho_cp = 4.18e6; /* J/(m^3*K) for water */
    report.thermal_time_constant_lab = (lab_heat->heat_transfer_coeff > 0.0 &&
        lab_heat->heat_transfer_area > 0.0) ?
        rho_cp * v_lab / (lab_heat->heat_transfer_coeff *
                          lab_heat->heat_transfer_area) : 0.0;
    report.thermal_time_constant_prod = (prod_heat->heat_transfer_coeff > 0.0 &&
        prod_heat->heat_transfer_area > 0.0) ?
        rho_cp * v_prod / (prod_heat->heat_transfer_coeff *
                           prod_heat->heat_transfer_area) : 0.0;

    /* Heat transfer limited? */
    double a_v_lab  = reactor_area_to_volume(lab_geom);
    double a_v_prod = reactor_area_to_volume(prod_geom);
    report.is_heat_transfer_limited = (a_v_prod < a_v_lab * 0.5) ? 1 : 0;

    /* Hotspot risk: ratio of heat gen capacity to removal capacity at prod */
    double removal_cap = prod_heat->heat_transfer_coeff *
                         prod_heat->heat_transfer_area;
    double gen_cap = prod_rxn->heat_of_reaction > 0.0 ?
                     fabs(prod_rxn->heat_of_reaction) *
                     prod_rxn->rate_constant *
                     prod_rxn->feed_concentration * v_prod : 0.0;
    report.temperature_hotspot_risk = (removal_cap > 0.0) ?
                                       gen_cap / removal_cap : 1.0;

    return report;
}

/* ---------------------------------------------------------------------------
 * L2: Chemical similarity analysis
 * ------------------------------------------------------------------------- */

ChemicalSimilarityReport analyze_chemical_similarity(
    const ReactionKinetics *lab_rxn,
    const MixingCharacteristics *lab_mix,
    const MassTransferScale *lab_mt,
    const ReactionKinetics *prod_rxn,
    const MixingCharacteristics *prod_mix,
    const MassTransferScale *prod_mt)
{
    ChemicalSimilarityReport report;
    memset(&report, 0, sizeof(report));

    /* Damkoehler numbers at both scales */
    double t_rxn_lab = (lab_rxn != NULL && lab_rxn->rate_constant > 0.0) ?
        1.0 / lab_rxn->rate_constant : 1e9;
    double t_rxn_prod = (prod_rxn != NULL && prod_rxn->rate_constant > 0.0) ?
        1.0 / prod_rxn->rate_constant : 1e9;

    double t_mix_lab  = (lab_mix != NULL) ? lab_mix->mixing_time : 1.0;
    double t_mix_prod = (prod_mix != NULL) ? prod_mix->mixing_time : 1.0;

    double t_mt_lab  = (lab_mt != NULL && lab_mt->kla > 0.0) ? 1.0 / lab_mt->kla : 1e9;
    double t_mt_prod = (prod_mt != NULL && prod_mt->kla > 0.0) ? 1.0 / prod_mt->kla : 1e9;

    /* Da_I = mixing time / reaction time */
    report.da_i_lab  = (t_rxn_lab > 0.0) ? t_mix_lab / t_rxn_lab : 0.0;
    report.da_i_prod = (t_rxn_prod > 0.0) ? t_mix_prod / t_rxn_prod : 0.0;

    /* Da_II = mass transfer time / reaction time */
    report.da_ii_lab  = (t_rxn_lab > 0.0) ? t_mt_lab / t_rxn_lab : 0.0;
    report.da_ii_prod = (t_rxn_prod > 0.0) ? t_mt_prod / t_rxn_prod : 0.0;

    /* Da_III and Da_IV (thermal) -- approximate from regime */
    report.da_iii_lab  = report.da_i_lab;
    report.da_iii_prod = report.da_i_prod;
    report.da_iv_lab   = report.da_ii_lab;
    report.da_iv_prod  = report.da_ii_prod;

    /* Determine limitations */
    report.is_mixing_limited = (report.da_i_prod > 1.0) ? 1 : 0;
    report.is_mass_transfer_limited = (report.da_ii_prod > 1.0) ? 1 : 0;

    /* Selectivity risk: high Da implies mixing-sensitive selectivity */
    report.selectivity_risk_factor = (report.da_i_lab > 0.0) ?
        report.da_i_prod / report.da_i_lab : 1.0;

    return report;
}

/* ---------------------------------------------------------------------------
 * L3: Dimensionless group computation helpers
 * ------------------------------------------------------------------------- */

double compute_reynolds_mixing(double density, double viscosity,
                                double impeller_speed, double impeller_diameter)
{
    if (viscosity <= 0.0 || density <= 0.0) return 0.0;
    return density * impeller_speed * impeller_diameter * impeller_diameter
           / viscosity;
}

double compute_froude_mixing(double impeller_speed, double impeller_diameter)
{
    if (impeller_diameter <= 0.0) return 0.0;
    return impeller_speed * impeller_speed * impeller_diameter / GRAVITY;
}

double compute_weber_mixing(double density, double surface_tension,
                             double impeller_speed, double impeller_diameter)
{
    if (surface_tension <= 0.0 || impeller_diameter <= 0.0) return 0.0;
    return density * impeller_speed * impeller_speed *
           impeller_diameter * impeller_diameter * impeller_diameter
           / surface_tension;
}

MixingFlowRegime classify_mixing_regime(double re)
{
    if (re < 0.0)      return FLOW_REGIME_UNKNOWN;
    if (re < 10.0)     return FLOW_REGIME_LAMINAR;
    if (re < 10000.0)  return FLOW_REGIME_TRANSITIONAL;
    return FLOW_REGIME_FULLY_TURBULENT;
}

double compute_prandtl(double cp, double mu, double k)
{
    if (k <= 0.0) return 0.0;
    return cp * mu / k;
}

double compute_nusselt_jacketed_vessel(double re, double pr,
                                        double viscosity_bulk,
                                        double viscosity_wall)
{
    if (re <= 0.0 || pr <= 0.0) return 0.0;
    double visc_ratio = (viscosity_wall > 0.0) ?
                         viscosity_bulk / viscosity_wall : 1.0;
    return 0.74 * pow(re, 2.0/3.0) * pow(pr, 1.0/3.0) *
           pow(visc_ratio, 0.14);
}

/* ---------------------------------------------------------------------------
 * L2: Print function
 * ------------------------------------------------------------------------- */

void similarity_report_print(const GeometricSimilarityReport *geo,
                              const KinematicSimilarityReport *kin,
                              const DynamicSimilarityReport *dyn,
                              const ThermalSimilarityReport *th,
                              const ChemicalSimilarityReport *ch,
                              FILE *stream)
{
    if (stream == NULL) return;

    fprintf(stream, "========================================\n");
    fprintf(stream, "  SIMILARITY ANALYSIS REPORT\n");
    fprintf(stream, "========================================\n");

    if (geo != NULL) {
        fprintf(stream, "\n[Geometric Similarity]\n");
        fprintf(stream, "  H/D deviation:    %.3f\n", geo->ratio_hd_deviation);
        fprintf(stream, "  d/D deviation:    %.3f\n", geo->ratio_dd_deviation);
        fprintf(stream, "  C/D deviation:    %.3f\n", geo->ratio_cd_deviation);
        fprintf(stream, "  B/D deviation:    %.3f\n", geo->ratio_bd_deviation);
        fprintf(stream, "  RMS total:        %.4f\n", geo->rms_total_deviation);
        fprintf(stream, "  Level:            %d\n", (int)geo->level);
    }

    if (kin != NULL) {
        fprintf(stream, "\n[Kinematic Similarity]\n");
        fprintf(stream, "  Re lab:           %.1f\n", kin->re_lab);
        fprintf(stream, "  Re prod:          %.1f\n", kin->re_prod);
        fprintf(stream, "  Re ratio:         %.3f\n", kin->re_ratio);
        fprintf(stream, "  Regime match:     %s\n", kin->flow_regime_match ? "YES" : "NO");
        fprintf(stream, "  Tip speed ratio:  %.3f\n", kin->tip_speed_ratio);
        fprintf(stream, "  Result:           %d\n", (int)kin->result);
    }

    if (dyn != NULL) {
        fprintf(stream, "\n[Dynamic Similarity]\n");
        fprintf(stream, "  Re match:         %d\n", (int)dyn->re_match);
        fprintf(stream, "  Fr match:         %d\n", (int)dyn->fr_match);
        fprintf(stream, "  We match:         %d\n", (int)dyn->we_match);
        fprintf(stream, "  Overall:          %d\n", (int)dyn->overall_result);
    }

    if (th != NULL) {
        fprintf(stream, "\n[Thermal Similarity]\n");
        fprintf(stream, "  HT limited:       %s\n", th->is_heat_transfer_limited ? "YES" : "NO");
        fprintf(stream, "  Hotspot risk:     %.3f\n", th->temperature_hotspot_risk);
        fprintf(stream, "  Tau_th lab:       %.1f s\n", th->thermal_time_constant_lab);
        fprintf(stream, "  Tau_th prod:      %.1f s\n", th->thermal_time_constant_prod);
    }

    if (ch != NULL) {
        fprintf(stream, "\n[Chemical Similarity]\n");
        fprintf(stream, "  Da_I lab:         %.4f\n", ch->da_i_lab);
        fprintf(stream, "  Da_I prod:        %.4f\n", ch->da_i_prod);
        fprintf(stream, "  Mixing limited:   %s\n", ch->is_mixing_limited ? "YES" : "NO");
        fprintf(stream, "  MT limited:       %s\n", ch->is_mass_transfer_limited ? "YES" : "NO");
        fprintf(stream, "  Selectivity risk: %.3f\n", ch->selectivity_risk_factor);
    }

    fprintf(stream, "========================================\n");
}