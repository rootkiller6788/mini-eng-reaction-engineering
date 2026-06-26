/**
 * @file regime_analysis.c
 * @brief Regime analysis for reactor scale-up characterization
 *
 * Implements characteristic time scale computation, regime map
 * generation, and regime transition prediction for stirred tank
 * reactor scale-up.
 *
 * The central insight: at lab scale, kinetics tends to dominate.
 * At production scale, transport phenomena (mixing, mass transfer,
 * heat transfer) become limiting due to A/V ~ 1/D scaling.
 *
 * Knowledge: L2 Core Concepts, L8 Advanced Methods
 */

#include "regime_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define GAS_CONSTANT 8.314462618

/* ---------------------------------------------------------------------------
 * L2: Characteristic time scale computations
 * ------------------------------------------------------------------------- */

double characteristic_reaction_time(double rate_constant,
                                      double feed_concentration,
                                      double reaction_order)
{
    if (rate_constant <= 0.0) return 1.0e9; /* very slow */

    if (fabs(reaction_order - 1.0) < 0.01) {
        return 1.0 / rate_constant;
    }

    if (feed_concentration <= 0.0) return 1.0e9;
    return 1.0 / (rate_constant * pow(feed_concentration, reaction_order - 1.0));
}

double characteristic_mixing_time(double volume, double pumping_capacity)
{
    if (pumping_capacity <= 0.0) return 1.0e9;
    /* t_mix ≈ V / Q_pump (single-pass circulation approximation) */
    return volume / pumping_capacity;
}

double characteristic_mass_transfer_time(double kla)
{
    if (kla <= 0.0) return 1.0e9;
    return 1.0 / kla;
}

double characteristic_heat_transfer_time(double density, double specific_heat,
                                           double volume, double u_overall,
                                           double area)
{
    double heat_capacity = density * specific_heat * volume;
    double heat_removal = u_overall * area;
    if (heat_removal <= 0.0) return 1.0e9;
    return heat_capacity / heat_removal;
}

double characteristic_circulation_time(double volume,
                                         double pumping_capacity)
{
    if (pumping_capacity <= 0.0) return 1.0e9;
    return volume / pumping_capacity;
}

/* ---------------------------------------------------------------------------
 * L2: Regime analysis
 * ------------------------------------------------------------------------- */

RegimeMap analyze_regime(const ReactionKinetics *rxn,
                          const MixingCharacteristics *mix,
                          const MassTransferScale *mt,
                          const HeatTransferScale *ht,
                          const ReactorGeometry *geom)
{
    RegimeMap map;
    memset(&map, 0, sizeof(map));

    if (rxn == NULL || mix == NULL || geom == NULL) {
        map.dominant_regime = REGIME_UNDETERMINED;
        return map;
    }

    /* Compute characteristic time scales */
    double C_A0 = rxn->feed_concentration;
    double n = rxn->reaction_order;
    double k = rxn->rate_constant;

    map.reaction_time_scale = characteristic_reaction_time(k, C_A0, n);
    map.mixing_time_scale   = mix->mixing_time;
    map.circulation_time_scale = mix->circulation_time;

    if (mt != NULL && mt->kla > 0.0) {
        map.mass_transfer_time_scale = characteristic_mass_transfer_time(mt->kla);
    } else {
        map.mass_transfer_time_scale = 1.0e9;
    }

    double V = reactor_volume(geom);
    if (ht != NULL && ht->heat_transfer_coeff > 0.0 && ht->heat_transfer_area > 0.0) {
        map.heat_transfer_time_scale = characteristic_heat_transfer_time(
            1000.0, 4180.0, V,
            ht->heat_transfer_coeff, ht->heat_transfer_area);
    } else {
        map.heat_transfer_time_scale = 1.0e9;
    }

    /* Compute Damkoehler numbers for regime ratio */
    map.mixing_damkohler = (map.reaction_time_scale > 0.0) ?
        map.mixing_time_scale / map.reaction_time_scale : 0.0;

    map.mass_transfer_damkohler = (map.reaction_time_scale > 0.0) ?
        map.mass_transfer_time_scale / map.reaction_time_scale : 0.0;

    map.heat_transfer_damkohler = (map.reaction_time_scale > 0.0) ?
        map.heat_transfer_time_scale / map.reaction_time_scale : 0.0;

    /* Determine dominant regime */
    /* The process with the longest characteristic time is rate-limiting */
    double t_max = map.reaction_time_scale;
    map.dominant_regime = REGIME_KINETICS_CONTROLLED;

    if (map.mixing_time_scale > t_max) {
        t_max = map.mixing_time_scale;
        map.dominant_regime = REGIME_MACROMIXING_CONTROLLED;
    }
    if (map.mass_transfer_time_scale > t_max) {
        t_max = map.mass_transfer_time_scale;
        map.dominant_regime = REGIME_MASS_TRANSFER_CONTROLLED;
    }
    if (map.heat_transfer_time_scale > t_max * 0.9 &&
        map.heat_transfer_time_scale > map.reaction_time_scale) {
        /* Special: heat transfer can be co-limiting */
        if (map.dominant_regime == REGIME_KINETICS_CONTROLLED) {
            map.dominant_regime = REGIME_MIXED_KINETICS_HEAT_TRANSFER;
        }
    }

    /* Check for mixed regimes */
    if (fabs(map.mixing_time_scale - map.reaction_time_scale) /
        fmax(map.mixing_time_scale, map.reaction_time_scale) < 0.2) {
        if (map.dominant_regime == REGIME_MACROMIXING_CONTROLLED ||
            map.dominant_regime == REGIME_KINETICS_CONTROLLED) {
            map.dominant_regime = REGIME_MIXED_KINETICS_MASS_TRANSFER;
        }
    }

    /* Determine regime boundary proximity */
    /* How close are we to a regime shift? */
    double next_longest = map.reaction_time_scale;
    if (map.dominant_regime == REGIME_KINETICS_CONTROLLED) {
        next_longest = fmax(map.mixing_time_scale,
                       fmax(map.mass_transfer_time_scale,
                            map.heat_transfer_time_scale));
        map.regime_boundary_proximity = (t_max > 0.0) ?
            fmin(1.0, next_longest / t_max) : 0.0;
    } else {
        double t_second = map.reaction_time_scale;
        if (fabs(map.mixing_time_scale - t_max) > 1e-6 &&
            map.mixing_time_scale > t_second && map.mixing_time_scale < t_max) {
            t_second = map.mixing_time_scale;
        }
        map.regime_boundary_proximity = (t_max > 0.0) ?
            fmin(1.0, t_second / t_max) : 0.0;
    }

    /* Build description */
    const char *regime_names[] = {
        "Kinetics-controlled",
        "Macromixing-controlled",
        "Micromixing-controlled",
        "Mass-transfer-limited",
        "Heat-transfer-limited",
        "Mixed kinetics/mass transfer",
        "Mixed kinetics/heat transfer",
        "Undetermined"
    };
    snprintf(map.regime_description, sizeof(map.regime_description),
             "%s | t_rxn=%.3fs, t_mix=%.3fs, t_mt=%.3fs, t_ht=%.1fs",
             regime_names[map.dominant_regime],
             map.reaction_time_scale, map.mixing_time_scale,
             map.mass_transfer_time_scale, map.heat_transfer_time_scale);

    return map;
}

/* ---------------------------------------------------------------------------
 * L8: Regime transition prediction
 * ------------------------------------------------------------------------- */

RegimeTransition predict_regime_transition(const RegimeMap *lab_regime,
                                             const RegimeMap *prod_regime,
                                             const ReactorGeometry *lab_geom,
                                             const ReactorGeometry *prod_geom)
{
    RegimeTransition trans;
    memset(&trans, 0, sizeof(trans));

    if (lab_regime == NULL || prod_regime == NULL) {
        trans.regime_at_lab = REGIME_UNDETERMINED;
        trans.regime_at_production = REGIME_UNDETERMINED;
        return trans;
    }

    trans.regime_at_lab = lab_regime->dominant_regime;
    trans.regime_at_production = prod_regime->dominant_regime;
    trans.will_regime_shift =
        (lab_regime->dominant_regime != prod_regime->dominant_regime) ? 1 : 0;

    /* Determine critical scale ratio for shift */
    if (trans.will_regime_shift) {
        if (lab_geom != NULL && prod_geom != NULL) {
            double d_lab  = lab_geom->tank_diameter;
            double d_prod = prod_geom->tank_diameter;
            if (d_lab > 0.0) {
                trans.critical_scale_ratio_for_shift = d_prod / d_lab;
            }
        }

        /* Identify triggering phenomenon */
        if (prod_regime->dominant_regime == REGIME_HEAT_TRANSFER_CONTROLLED ||
            prod_regime->dominant_regime == REGIME_MIXED_KINETICS_HEAT_TRANSFER) {
            trans.triggering_phenomenon = "Heat transfer limitation (A/V decrease)";
            trans.severity = 0.9;
        } else if (prod_regime->dominant_regime == REGIME_MACROMIXING_CONTROLLED) {
            trans.triggering_phenomenon = "Mixing limitation (mixing time increase)";
            trans.severity = 0.7;
        } else if (prod_regime->dominant_regime == REGIME_MASS_TRANSFER_CONTROLLED) {
            trans.triggering_phenomenon = "Mass transfer limitation (kLa decrease)";
            trans.severity = 0.8;
        } else {
            trans.triggering_phenomenon = "Unknown regime shift mechanism";
            trans.severity = 0.5;
        }
    } else {
        trans.triggering_phenomenon = "No shift expected";
        trans.severity = 0.0;
        trans.critical_scale_ratio_for_shift = 1.0e6;
    }

    /* Generate recommendation */
    if (trans.will_regime_shift && trans.severity > 0.7) {
        snprintf(trans.recommendation, sizeof(trans.recommendation),
                 "CRITICAL: Regime shift expected. Run pilot plant at "
                 "intermediate scale(s). Consider scale-down experiments "
                 "focused on %s.",
                 trans.triggering_phenomenon);
    } else if (trans.will_regime_shift) {
        snprintf(trans.recommendation, sizeof(trans.recommendation),
                 "MODERATE: Regime shift possible. Verify at pilot scale. "
                 "Design production with %.0f%% safety margin on %s.",
                 trans.severity * 100.0, trans.triggering_phenomenon);
    } else {
        snprintf(trans.recommendation, sizeof(trans.recommendation),
                 "BENIGN: No regime shift expected. Kinetics-dominated "
                 "scale-up is straightforward. Geometric similarity "
                 "with constant P/V is recommended.");
    }

    return trans;
}

/* ---------------------------------------------------------------------------
 * L8: Micromixing analysis (Bourne engulfment model)
 * ------------------------------------------------------------------------- */

MicromixingAnalysis analyze_micromixing(double power_per_volume,
                                          double kinematic_viscosity)
{
    MicromixingAnalysis ma;
    memset(&ma, 0, sizeof(ma));

    if (power_per_volume <= 0.0 || kinematic_viscosity <= 0.0) {
        return ma;
    }

    /* Energy dissipation rate per unit mass */
    double epsilon = power_per_volume / 1000.0; /* assume water-like density */

    /* Engulfment rate (Baldyga & Bourne, 1999):
       E = 0.058 * (epsilon/nu)^(1/2) */
    ma.engulfment_rate = 0.058 * sqrt(epsilon / kinematic_viscosity);

    /* Micromixing time: t_micro = 12 * (nu/epsilon)^(1/2) (Corrsin) */
    ma.micromixing_time = 12.0 * sqrt(kinematic_viscosity / epsilon);

    /* Local energy dissipation: epsilon_local ~ 10 * epsilon_avg near impeller */
    ma.local_energy_dissipation = 10.0 * epsilon;

    /* Segregation index (approximate)
       X_s ~ exp(-E * t_rxn) for fast reactions
       X_s < 0.001: perfect micromixing; X_s > 0.1: segregation significant */
    double t_rxn_typical = 1.0; /* assume 1 s reaction */
    ma.segregation_index = exp(-ma.engulfment_rate * t_rxn_typical);

    /* Micromixing limiting if engulfment rate < 10x reaction rate */
    ma.is_micromixing_limiting = (ma.engulfment_rate < 10.0) ? 1 : 0;

    return ma;
}

/* ---------------------------------------------------------------------------
 * L8: Regime shift severity and strategy recommendation
 * ------------------------------------------------------------------------- */

double regime_shift_severity(const RegimeMap *lab_regime,
                               const RegimeMap *prod_regime,
                               double scale_ratio)
{
    if (lab_regime == NULL || prod_regime == NULL) return 0.5;

    double severity = 0.0;

    /* Factor 1: Did regime shift? */
    if (lab_regime->dominant_regime != prod_regime->dominant_regime) {
        severity += 0.4;
    }

    /* Factor 2: How different are the Damkoehler numbers? */
    double da_shift_i = (lab_regime->mixing_damkohler > 0.0) ?
        prod_regime->mixing_damkohler / lab_regime->mixing_damkohler - 1.0 : 0.0;
    severity += 0.2 * fmin(fabs(da_shift_i), 1.0);

    /* Factor 3: How large is the scale ratio? */
    severity += 0.1 * fmin(log10(fmax(scale_ratio, 1.0)) / 3.0, 1.0);

    /* Factor 4: Is heat transfer an issue? */
    if (prod_regime->dominant_regime == REGIME_HEAT_TRANSFER_CONTROLLED ||
        prod_regime->dominant_regime == REGIME_MIXED_KINETICS_HEAT_TRANSFER) {
        severity += 0.3;
    }

    if (severity > 1.0) severity = 1.0;
    return severity;
}

ScaleUpStrategy regime_recommend_strategy(const RegimeMap *regime,
                                            const RegimeTransition *regime_pred)
{
    if (regime == NULL) return SCALE_UP_CONSTANT_POWER_PER_VOLUME;

    /* If regime shift predicted, use the limiting phenomenon */
    if (regime_pred != NULL && regime_pred->will_regime_shift) {
        switch (regime_pred->regime_at_production) {
            case REGIME_HEAT_TRANSFER_CONTROLLED:
            case REGIME_MIXED_KINETICS_HEAT_TRANSFER:
                return SCALE_UP_CONSTANT_HEAT_TRANSFER;
            case REGIME_MASS_TRANSFER_CONTROLLED:
                return SCALE_UP_CONSTANT_KLA;
            case REGIME_MACROMIXING_CONTROLLED:
                return SCALE_UP_CONSTANT_POWER_PER_VOLUME;
            case REGIME_MICROMIXING_CONTROLLED:
                return SCALE_UP_CONSTANT_SHEAR;
            default:
                return SCALE_UP_CONSTANT_POWER_PER_VOLUME;
        }
    }

    /* No shift: use current regime guidance */
    switch (regime->dominant_regime) {
        case REGIME_KINETICS_CONTROLLED:
            return SCALE_UP_GEOMETRIC_SIMILARITY;
        case REGIME_MACROMIXING_CONTROLLED:
            return SCALE_UP_CONSTANT_POWER_PER_VOLUME;
        case REGIME_MASS_TRANSFER_CONTROLLED:
            return SCALE_UP_CONSTANT_KLA;
        case REGIME_HEAT_TRANSFER_CONTROLLED:
            return SCALE_UP_CONSTANT_HEAT_TRANSFER;
        case REGIME_MICROMIXING_CONTROLLED:
            return SCALE_UP_CONSTANT_SHEAR;
        default:
            return SCALE_UP_CONSTANT_POWER_PER_VOLUME;
    }
}

/* ---------------------------------------------------------------------------
 * L8: Thermal runaway risk assessment (Semenov criterion)
 * ------------------------------------------------------------------------- */

int check_thermal_runaway_risk(double heat_generation_rate,
                                 double activation_energy,
                                 double u_overall, double area,
                                 double temperature)
{
    /* Semenov number: Se = (Q_gen * E_a) / (U * A * R * T^2) */
    if (u_overall <= 0.0 || area <= 0.0 || temperature <= 0.0) {
        return 2; /* cannot assess — assume worst */
    }

    double se = heat_generation_rate * activation_energy /
                (u_overall * area * GAS_CONSTANT * temperature * temperature);

    /* Critical Semenov number is 1/e ≈ 0.368 for zero-order */
    /* Safety factor: Se < 0.2 is safe, 0.2-0.35 is marginal, >0.35 is dangerous */

    if (se < 0.2) return 0;  /* safe */
    if (se < 0.35) return 1; /* marginal */
    return 2;                 /* imminent risk */
}

/* ---------------------------------------------------------------------------
 * Print functions
 * ------------------------------------------------------------------------- */

void regime_map_print(const RegimeMap *map, FILE *stream)
{
    if (map == NULL || stream == NULL) return;

    const char *names[] = {
        "Kinetics-controlled",
        "Macromixing-controlled",
        "Micromixing-controlled",
        "Mass-transfer-limited",
        "Heat-transfer-limited",
        "Mixed kinetics/mass transfer",
        "Mixed kinetics/heat transfer",
        "Undetermined"
    };

    fprintf(stream, "========================================\n");
    fprintf(stream, "  REGIME MAP\n");
    fprintf(stream, "========================================\n");
    fprintf(stream, "  Dominant regime:   %s\n", names[map->dominant_regime]);
    fprintf(stream, "  t_reaction:        %.4f s\n", map->reaction_time_scale);
    fprintf(stream, "  t_mixing:          %.4f s\n", map->mixing_time_scale);
    fprintf(stream, "  t_mass_transfer:   %.4f s\n", map->mass_transfer_time_scale);
    fprintf(stream, "  t_heat_transfer:   %.2f s\n", map->heat_transfer_time_scale);
    fprintf(stream, "  t_circulation:     %.4f s\n", map->circulation_time_scale);
    fprintf(stream, "  Da_mix:            %.4f\n", map->mixing_damkohler);
    fprintf(stream, "  Da_mt:             %.4f\n", map->mass_transfer_damkohler);
    fprintf(stream, "  Da_ht:             %.4f\n", map->heat_transfer_damkohler);
    fprintf(stream, "  Boundary proximity: %.3f\n", map->regime_boundary_proximity);
    fprintf(stream, "  %s\n", map->regime_description);
    fprintf(stream, "========================================\n");
}

void regime_transition_print(const RegimeTransition *trans, FILE *stream)
{
    if (trans == NULL || stream == NULL) return;

    fprintf(stream, "========================================\n");
    fprintf(stream, "  REGIME TRANSITION PREDICTION\n");
    fprintf(stream, "========================================\n");
    fprintf(stream, "  Regime at lab:     %d\n", (int)trans->regime_at_lab);
    fprintf(stream, "  Regime at prod:    %d\n", (int)trans->regime_at_production);
    fprintf(stream, "  Will shift?        %s\n", trans->will_regime_shift ? "YES" : "NO");
    fprintf(stream, "  Critical lambda:   %.1f\n", trans->critical_scale_ratio_for_shift);
    fprintf(stream, "  Trigger:           %s\n", trans->triggering_phenomenon);
    fprintf(stream, "  Severity:          %.2f\n", trans->severity);
    fprintf(stream, "  Recommendation:    %s\n", trans->recommendation);
    fprintf(stream, "========================================\n");
}