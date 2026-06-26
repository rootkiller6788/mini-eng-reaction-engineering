/**
 * @file example_fermenter_scaleup.c
 * @brief End-to-end example: Aerobic fermenter scale-up
 *
 * Demonstrates scale-up of an aerobic bioreactor where oxygen
 * transfer (kLa) is the critical limiting factor. Uses the
 * van't Riet correlation for kLa prediction.
 *
 * Real-world context: Industrial fermenters range from 1 L
 * (lab shake flask) to 500,000 L (production). The key challenge
 * is maintaining adequate dissolved oxygen as scale increases.
 *
 * Knowledge: L7 Applications (bioprocess engineering)
 *
 * References:
 *   - Bailey, J.E. & Ollis, D.F. (1986) "Biochemical Engineering Fundamentals"
 *   - van't Riet, K. (1979) "Review of Measuring Methods ... in Bioreactors"
 *   - Stanbury, P.F. et al. (2017) "Principles of Fermentation Technology"
 */

#include "scale_up_core.h"
#include "scale_up_rules.h"
#include "similarity_analysis.h"
#include "dimensionless_groups.h"
#include "regime_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void)
{
    printf("╔══════════════════════════════════════════════════════════╗\n");
    printf("║  FERMENTER SCALE-UP: 5 L → 50,000 L                     ║\n");
    printf("║  E. coli aerobic fermentation (kLa-limited)              ║\n");
    printf("╚══════════════════════════════════════════════════════════╝\n\n");

    /* ================================================================
     * Lab fermenter (5 L working volume)
     * ================================================================ */
    ReactorGeometry lab_geom = reactor_geometry_lab_default(0.005);
    double v_lab = reactor_volume(&lab_geom);

    OperatingConditions lab_cond;
    memset(&lab_cond, 0, sizeof(lab_cond));
    lab_cond.temperature      = 310.15;   /* 37°C */
    lab_cond.impeller_speed   = 16.67;    /* 1000 rpm */
    lab_cond.fluid_density    = 1020.0;
    lab_cond.fluid_viscosity  = 0.0012;
    lab_cond.specific_heat    = 4000.0;
    lab_cond.thermal_conductivity = 0.58;
    lab_cond.surface_tension  = 0.055;
    lab_cond.feed_flow_rate   = 0.0;      /* batch */

    MixingCharacteristics lab_mix = compute_mixing_characteristics(
        &lab_geom, &lab_cond);

    printf("── Lab Fermenter (%.0f L) ──\n", v_lab * 1000.0);
    printf("  Impeller speed:     %.0f rpm\n", lab_cond.impeller_speed * 60.0);
    printf("  Re_mixing:          %.0f\n", lab_mix.reynolds_mixing);
    printf("  P/V:                %.0f W/m^3\n", lab_mix.power_per_volume);
    printf("  Tip speed:          %.2f m/s\n", lab_mix.tip_speed);

    /* kLa at lab scale */
    double u_g_lab = 0.005;  /* m/s, superficial gas velocity */
    double kla_lab = compute_kla_vant_riet(lab_mix.power_per_volume, u_g_lab);
    printf("  kLa (van't Riet):   %.4f 1/s\n", kla_lab);

    /* Oxygen demand: typical E. coli OUR ~ 20 mmol O2/L/h = 5.56e-3 mol/m3/s */
    double our = 5.56e-3;  /* mol O2 / (m3 * s) */
    double c_star_o2 = 0.21; /* mol/m3 (air saturation at 37C) */
    double c_crit = 0.008;   /* critical DO for E. coli */
    double otr_lab = kla_lab * (c_star_o2 - c_crit);
    printf("  OTR:                %.4f mol/(m3·s)\n", otr_lab);
    printf("  OUR:                %.4f mol/(m3·s)\n", our);
    printf("  OTR/OUR ratio:      %.2f\n", otr_lab / our);

    /* ================================================================
     * Production fermenter (50,000 L)
     * ================================================================ */
    printf("\n── Scale-up to %.0f L ──\n", 50.0);

    double target_v = 50.0;
    double lambda = scale_up_ratio_from_volume(v_lab, target_v);
    printf("  Scale ratio λ:      %.1f\n", lambda);
    printf("  Volume ratio:       %.0f x\n", target_v / v_lab);

    ReactorGeometry prod_geom = reactor_geometry_scale(&lab_geom, lambda);
    double a_v_lab  = reactor_area_to_volume(&lab_geom);
    double a_v_prod = reactor_area_to_volume(&prod_geom);
    printf("  A/V decrease:       %.1f x\n", a_v_lab / a_v_prod);

    /* Strategy A: Constant P/V */
    printf("\n── Strategy A: Constant P/V ──\n");
    ScaleUpState pv_state = scale_up_state_init(
        &lab_geom, target_v, SCALE_UP_CONSTANT_POWER_PER_VOLUME,
        REACTOR_TYPE_BUBBLE_COLUMN, SCALE_TRANSITION_PILOT_TO_DEMO);
    OperatingConditions pv_cond = scale_up_operating_conditions(
        &lab_cond, &lab_geom, &pv_state);
    MixingCharacteristics pv_mix = compute_mixing_characteristics(
        &prod_geom, &pv_cond);

    printf("  N_prod:             %.2f rps (%.0f rpm)\n",
           pv_cond.impeller_speed, pv_cond.impeller_speed * 60.0);
    printf("  P/V:                %.0f W/m^3\n", pv_mix.power_per_volume);
    printf("  Tip speed:          %.2f m/s\n", pv_mix.tip_speed);

    /* kLa at production with constant P/V */
    double u_g_prod = u_g_lab * 2.0; /* increase aeration */
    double kla_pv = compute_kla_vant_riet(pv_mix.power_per_volume, u_g_prod);
    double otr_pv = kla_pv * (c_star_o2 - c_crit);
    printf("  kLa (P/V):          %.4f 1/s\n", kla_pv);
    printf("  OTR (P/V):          %.4f mol/(m3·s)\n", otr_pv);
    printf("  OTR/OUR:            %.2f\n", otr_pv / our);

    /* Strategy B: Constant kLa */
    printf("\n── Strategy B: Constant kLa ──\n");
    ScaleUpState kla_state = scale_up_state_init(
        &lab_geom, target_v, SCALE_UP_CONSTANT_KLA,
        REACTOR_TYPE_BUBBLE_COLUMN, SCALE_TRANSITION_PILOT_TO_DEMO);
    OperatingConditions kla_cond = scale_up_operating_conditions(
        &lab_cond, &lab_geom, &kla_state);
    MixingCharacteristics kla_mix = compute_mixing_characteristics(
        &prod_geom, &kla_cond);

    printf("  N_prod:             %.2f rps (%.0f rpm)\n",
           kla_cond.impeller_speed, kla_cond.impeller_speed * 60.0);
    printf("  P/V:                %.0f W/m^3\n", kla_mix.power_per_volume);
    printf("  Tip speed:          %.2f m/s\n", kla_mix.tip_speed);
    double kla_kla = compute_kla_vant_riet(kla_mix.power_per_volume, u_g_prod);
    double otr_kla = kla_kla * (c_star_o2 - c_crit);
    printf("  kLa (kLa-const):    %.4f 1/s\n", kla_kla);
    printf("  OTR (kLa-const):    %.4f mol/(m3·s)\n", otr_kla);

    /* Strategy C: Constant tip speed (shear-sensitive organisms) */
    printf("\n── Strategy C: Constant Tip Speed (shear-sensitive) ──\n");
    ScaleUpState ts_state = scale_up_state_init(
        &lab_geom, target_v, SCALE_UP_CONSTANT_TIP_SPEED,
        REACTOR_TYPE_BUBBLE_COLUMN, SCALE_TRANSITION_PILOT_TO_DEMO);
    OperatingConditions ts_cond = scale_up_operating_conditions(
        &lab_cond, &lab_geom, &ts_state);
    MixingCharacteristics ts_mix = compute_mixing_characteristics(
        &prod_geom, &ts_cond);

    printf("  N_prod:             %.2f rps (%.0f rpm)\n",
           ts_cond.impeller_speed, ts_cond.impeller_speed * 60.0);
    printf("  P/V:                %.0f W/m^3\n", ts_mix.power_per_volume);
    printf("  Tip speed:          %.2f m/s\n", ts_mix.tip_speed);
    double kla_ts = compute_kla_vant_riet(ts_mix.power_per_volume, u_g_prod);
    double otr_ts = kla_ts * (c_star_o2 - c_crit);
    printf("  kLa (tip-speed):    %.4f 1/s\n", kla_ts);
    printf("  OTR (tip-speed):    %.4f mol/(m3·s)\n", otr_ts);

    /* ================================================================
     * Recommendation
     * ================================================================ */
    printf("\n── Recommendation ──\n");

    double otr_best = otr_pv;
    const char *best_strat = "Constant P/V";
    if (otr_kla > otr_best) { otr_best = otr_kla; best_strat = "Constant kLa"; }
    if (otr_ts > otr_best)  { otr_best = otr_ts;  best_strat = "Constant tip speed"; }

    printf("  Best strategy:      %s\n", best_strat);
    printf("  Best OTR:           %.4f mol/(m3·s)\n", otr_best);
    printf("  Best OTR/OUR:       %.2f\n", otr_best / our);

    if (otr_best / our < 1.0) {
        printf("  ⚠ WARNING: Oxygen limited at production scale!\n");
        printf("    Consider: increase back-pressure (higher C*),\n");
        printf("    pure oxygen sparging, or multi-impeller design.\n");
    } else {
        printf("  ✓ Oxygen supply adequate at production scale.\n");
    }

    printf("\n╔══════════════════════════════════════════════════════════╗\n");
    printf("║  FERMENTER SCALE-UP COMPLETE                             ║\n");
    printf("║  5 L → 50,000 L (λ = %.0f), Best: %-20s ║\n",
           lambda, best_strat);
    printf("╚══════════════════════════════════════════════════════════╝\n");

    return 0;
}