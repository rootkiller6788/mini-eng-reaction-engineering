/**
 * @file pilot_plant_design.c
 * @brief Pilot plant design and scale-up validation implementations
 *
 * Implements pilot plant sizing, scale-down design, validation
 * protocols, and economic analysis for reactor scale-up.
 *
 * Knowledge: L6 Engineering Problems, L7 Applications
 */

#include "pilot_plant_design.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------------------------------------------------------------------------
 * L6: Pilot plant design
 * ------------------------------------------------------------------------- */

PilotPlantDesign pilot_plant_design_geometric_mean(
    const ReactorGeometry *lab_geom,
    double production_volume,
    double max_step_ratio)
{
    PilotPlantDesign design;
    memset(&design, 0, sizeof(design));

    if (lab_geom == NULL || production_volume <= 0.0) return design;

    double lab_vol = reactor_volume(lab_geom);
    if (lab_vol <= 0.0 || max_step_ratio <= 1.0) return design;

    /* Volume ratio from lab to production */
    double vol_ratio_total = production_volume / lab_vol;

    /* Number of intermediate scales needed */
    int n_steps = scale_up_steps_required(lab_vol, production_volume,
                                           max_step_ratio);
    if (n_steps <= 0) n_steps = 1;

    /* Pilot volume = geometric progression */
    /* V_k = V_lab * r^k where r = (V_prod/V_lab)^(1/(n_steps)) */
    double r = pow(vol_ratio_total, 1.0 / n_steps);
    double pilot_vol = lab_vol * r;

    design.volume = pilot_vol;
    design.volume_ratio_to_lab = pilot_vol / lab_vol;
    design.volume_ratio_to_prod = production_volume / pilot_vol;

    /* Scale geometry */
    double lambda = pow(pilot_vol / lab_vol, 1.0/3.0);
    design.geometry = reactor_geometry_scale(lab_geom, lambda);

    /* Design conditions (default: constant P/V scale-up from lab) */
    design.design_conditions.temperature     = 298.15;
    design.design_conditions.pressure        = 101325.0;
    design.design_conditions.impeller_speed  = 5.0 / lambda; /* ~constant tip speed */
    design.design_conditions.fluid_density   = 1000.0;
    design.design_conditions.fluid_viscosity = 0.001;
    design.design_conditions.specific_heat   = 4180.0;
    design.design_conditions.thermal_conductivity = 0.6;

    design.design_turnover_rate = 4.0;    /* batches per day */
    design.design_campaign_duration = 30.0; /* 30 days */
    design.budget_estimate = 50000.0 * pow(pilot_vol / 0.01, 0.6);

    snprintf(design.safety_notes, sizeof(design.safety_notes),
             "Pilot volume %.1f L. Safety review required for pressure vessels "
             "above 2 bar. Hazard analysis per OSHA PSM if highly hazardous.",
             pilot_vol * 1000.0);

    return design;
}

PilotPlantDesign pilot_plant_design_scale_down(
    const ReactorGeometry *prod_geom,
    const OperatingConditions *prod_cond,
    ScaleUpStrategy limiting_phenomenon,
    double pilot_volume)
{
    PilotPlantDesign design;
    memset(&design, 0, sizeof(design));

    if (prod_geom == NULL || prod_cond == NULL || pilot_volume <= 0.0) {
        return design;
    }

    double prod_vol = reactor_volume(prod_geom);
    if (prod_vol <= 0.0) return design;

    design.volume = pilot_volume;
    design.volume_ratio_to_lab = 1.0;
    design.volume_ratio_to_prod = prod_vol / pilot_volume;

    /* Scale down: lambda = (V_pilot / V_prod)^(1/3) */
    double lambda = pow(pilot_volume / prod_vol, 1.0/3.0);
    design.geometry = reactor_geometry_scale(prod_geom, lambda);

    /* Scale-down operating conditions: preserve the limiting phenomenon */
    design.design_conditions = *prod_cond;

    /* Apply reverse scale-up rule to compute pilot impeller speed */
    double d_prod = prod_geom->impeller_diameter;
    double d_pilot = design.geometry.impeller_diameter;
    if (d_prod > 0.0 && d_pilot > 0.0) {
        ScaleUpRule rule = scale_up_rule_get(limiting_phenomenon);
        double exponent = rule.exponent_n;
        /* N_pilot = N_prod * (d_prod/d_pilot)^e_N */
        /* For constant P/V: e_N = -2/3, so N_pilot = N_prod * (d_prod/d_pilot)^(-2/3) */
        design.design_conditions.impeller_speed =
            prod_cond->impeller_speed * pow(d_prod / d_pilot, -exponent);
    }

    design.design_turnover_rate = 8.0; /* more batches at smaller scale */
    design.design_campaign_duration = 14.0;
    design.budget_estimate = 100000.0;

    snprintf(design.safety_notes, sizeof(design.safety_notes),
             "Scale-down design: preserve %s at pilot scale. "
             "Verify that A/V ratio at pilot captures the production limitation.",
             scale_up_strategy_name(limiting_phenomenon));

    return design;
}

double* pilot_plant_optimal_intermediate_volumes(
    double lab_volume, double production_volume,
    int n_intermediate_scales)
{
    if (lab_volume <= 0.0 || production_volume <= lab_volume ||
        n_intermediate_scales <= 0) {
        return NULL;
    }

    double *volumes = (double*)malloc(n_intermediate_scales * sizeof(double));
    if (volumes == NULL) return NULL;

    double vol_ratio = production_volume / lab_volume;
    double r = pow(vol_ratio, 1.0 / (n_intermediate_scales + 1));

    for (int i = 0; i < n_intermediate_scales; i++) {
        volumes[i] = lab_volume * pow(r, i + 1);
    }

    return volumes;
}

/* ---------------------------------------------------------------------------
 * L6: Scale-up validation
 * ------------------------------------------------------------------------- */

ScaleUpValidation validate_scale_up(const PilotPlantDataPoint *lab_data,
                                      size_t n_lab,
                                      const PilotPlantDataPoint *pilot_data,
                                      size_t n_pilot,
                                      double tolerance)
{
    ScaleUpValidation val;
    memset(&val, 0, sizeof(val));

    if (lab_data == NULL || pilot_data == NULL ||
        n_lab == 0 || n_pilot == 0) {
        val.is_validated = 0;
        snprintf(val.failure_reason, sizeof(val.failure_reason),
                 "Insufficient data: lab=%zu, pilot=%zu", n_lab, n_pilot);
        return val;
    }

    /* Compute mean values */
    double sum_conv_lab = 0.0, sum_sel_lab = 0.0, sum_yield_lab = 0.0;
    for (size_t i = 0; i < n_lab; i++) {
        sum_conv_lab  += lab_data[i].conversion;
        sum_sel_lab   += lab_data[i].selectivity;
        sum_yield_lab += lab_data[i].yield;
    }
    val.conversion_lab  = sum_conv_lab / n_lab;
    val.selectivity_lab = sum_sel_lab / n_lab;
    val.yield_lab       = sum_yield_lab / n_lab;

    double sum_conv_pilot = 0.0, sum_sel_pilot = 0.0, sum_yield_pilot = 0.0;
    for (size_t i = 0; i < n_pilot; i++) {
        sum_conv_pilot  += pilot_data[i].conversion;
        sum_sel_pilot   += pilot_data[i].selectivity;
        sum_yield_pilot += pilot_data[i].yield;
    }
    val.conversion_pilot  = sum_conv_pilot / n_pilot;
    val.selectivity_pilot = sum_sel_pilot / n_pilot;
    val.yield_pilot       = sum_yield_pilot / n_pilot;

    /* Compute deviations */
    if (val.conversion_lab > 0.0) {
        val.conversion_deviation = fabs(val.conversion_pilot -
            val.conversion_lab) / val.conversion_lab;
    }
    if (val.selectivity_lab > 0.0) {
        val.selectivity_deviation = fabs(val.selectivity_pilot -
            val.selectivity_lab) / val.selectivity_lab;
    }
    if (val.yield_lab > 0.0) {
        val.yield_deviation = fabs(val.yield_pilot -
            val.yield_lab) / val.yield_lab;
    }

    /* Determine validation status */
    int conv_ok = (val.conversion_deviation <= tolerance) ? 1 : 0;
    int sel_ok  = (val.selectivity_deviation <= tolerance) ? 1 : 0;
    int yield_ok = (val.yield_deviation <= tolerance) ? 1 : 0;

    val.is_validated = (conv_ok && sel_ok && yield_ok) ? 1 : 0;

    /* Confidence score */
    int criteria_met = conv_ok + sel_ok + yield_ok;
    double avg_dev = (val.conversion_deviation + val.selectivity_deviation
                      + val.yield_deviation) / 3.0;
    val.confidence_score = 0.5 * (criteria_met / 3.0) +
                           0.5 * (1.0 - fmin(avg_dev / tolerance, 1.0));

    if (!val.is_validated) {
        snprintf(val.failure_reason, sizeof(val.failure_reason),
                 "Deviation exceeds %.1f%% tolerance: conv=%.1f%%, "
                 "sel=%.1f%%, yield=%.1f%%",
                 tolerance * 100.0,
                 val.conversion_deviation * 100.0,
                 val.selectivity_deviation * 100.0,
                 val.yield_deviation * 100.0);
    }

    return val;
}

/* ---------------------------------------------------------------------------
 * L7: Scale-up success probability estimation
 * ------------------------------------------------------------------------- */

double scale_up_success_probability(const GeometricSimilarityReport *geo_sim,
                                      const KinematicSimilarityReport *kin_sim,
                                      int n_intermediate_scales,
                                      int has_similar_precedent)
{
    double prob = 0.5; /* baseline */

    /* Geometric similarity contribution */
    if (geo_sim != NULL) {
        if (geo_sim->level == GEOM_SIMILARITY_PERFECT) {
            prob += 0.15;
        } else if (geo_sim->level == GEOM_SIMILARITY_GOOD) {
            prob += 0.10;
        } else if (geo_sim->level == GEOM_SIMILARITY_ACCEPTABLE) {
            prob += 0.05;
        }
    }

    /* Kinematic similarity contribution */
    if (kin_sim != NULL) {
        if (kin_sim->result == DYN_SIMILARITY_SATISFIED) {
            prob += 0.15;
        } else if (kin_sim->result == DYN_SIMILARITY_PARTIAL) {
            prob += 0.05;
        }
    }

    /* Number of intermediate scales */
    if (n_intermediate_scales >= 3) {
        prob += 0.10;
    } else if (n_intermediate_scales >= 1) {
        prob += 0.05;
    }

    /* Similar precedent */
    if (has_similar_precedent) {
        prob += 0.10;
    }

    /* Clamp to [0, 1] */
    if (prob > 1.0) prob = 1.0;
    if (prob < 0.0) prob = 0.0;

    return prob;
}

/* ---------------------------------------------------------------------------
 * L6: Pilot plant campaign
 * ------------------------------------------------------------------------- */

PilotPlantCampaign pilot_plant_run_campaign(
    const PilotPlantDesign *design,
    const ScaleUpStrategy *strategies,
    int n_strategies,
    int n_points_per_strategy)
{
    PilotPlantCampaign campaign;
    memset(&campaign, 0, sizeof(campaign));

    if (design == NULL || strategies == NULL ||
        n_strategies <= 0 || n_points_per_strategy <= 0) {
        return campaign;
    }

    int total_points = n_strategies * n_points_per_strategy;
    campaign.points = (PilotPlantDataPoint*)malloc(
        total_points * sizeof(PilotPlantDataPoint));
    if (campaign.points == NULL) return campaign;

    campaign.n_points = total_points;
    campaign.lab_volume = 0.01;
    campaign.pilot_volume = design->volume;
    campaign.production_volume = design->volume * design->volume_ratio_to_prod;
    campaign.n_strategies_tested = n_strategies;
    memcpy(campaign.strategies_tested, strategies,
           n_strategies * sizeof(ScaleUpStrategy));
    snprintf(campaign.campaign_name, sizeof(campaign.campaign_name),
             "Scale-up validation campaign");
    snprintf(campaign.product_name, sizeof(campaign.product_name),
             "Generic API");

    /* Generate synthetic measurement data for each strategy */
    for (int s = 0; s < n_strategies; s++) {
        ScaleUpRule rule = scale_up_rule_get(strategies[s]);

        for (int p = 0; p < n_points_per_strategy; p++) {
            int idx = s * n_points_per_strategy + p;
            PilotPlantDataPoint *pt = &campaign.points[idx];

            /* Operating point: vary impeller speed around the predicted value */
            double d_lab = 0.1;
            double d_pilot = design->geometry.impeller_diameter;
            double n_lab = 5.0;
            double n_base = scale_up_compute_n_prod(
                n_lab, d_lab, d_pilot, strategies[s]);
            double speed_factor = 0.5 + (double)p / (n_points_per_strategy - 1);
            pt->impeller_speed = n_base * speed_factor;
            pt->temperature = design->design_conditions.temperature;
            pt->pressure    = design->design_conditions.pressure;

            /* Simulated performance: higher P/V tends to give better mixing,
               improving conversion but potentially reducing selectivity */
            double pv_relative = pow(speed_factor, 3.0); /* P ~ N^3 */
            pt->conversion = 0.85 + 0.10 * pv_relative
                             - 0.05 * fabs(rule.exponent_n);
            if (pt->conversion > 0.99) pt->conversion = 0.99;
            if (pt->conversion < 0.50) pt->conversion = 0.50;

            pt->selectivity = 0.90 - 0.05 * pv_relative;
            if (pt->selectivity < 0.75) pt->selectivity = 0.75;

            pt->yield = pt->conversion * pt->selectivity;

            pt->power_input = 100.0 * pv_relative;
            pt->product_concentration = 1.0 * pt->conversion * pt->selectivity;
            pt->byproduct_concentration = 1.0 * pt->conversion *
                                          (1.0 - pt->selectivity);
            pt->time = 3600.0 + p * 300.0;
        }
    }

    campaign.is_completed = 1;
    return campaign;
}

void pilot_plant_campaign_free(PilotPlantCampaign *campaign)
{
    if (campaign != NULL) {
        free(campaign->points);
        campaign->points = NULL;
        campaign->n_points = 0;
    }
}

/* ---------------------------------------------------------------------------
 * L7: Economic analysis
 * ------------------------------------------------------------------------- */

double optimal_production_capacity(double lab_capacity,
                                     double unit_cost_lab,
                                     double annual_demand,
                                     double exponent)
{
    if (lab_capacity <= 0.0 || unit_cost_lab <= 0.0 ||
        annual_demand <= 0.0 || exponent <= 0.0) {
        return annual_demand; /* default: meet demand exactly */
    }

    /* Economy of scale: unit_cost(capacity) = unit_cost_lab * (capacity/lab_capacity)^(exponent-1)
       Total annual cost = unit_cost * annual_demand
       But capital cost amortization matters.

       Simplified: optimal capacity balances capital cost amortization
       against operating cost savings. For many chemical products,
       optimal is near the market demand when demand is large. */

    /* Six-tenths rule for capital: CapEx_2 = CapEx_1 * (Cap_2/Cap_1)^exponent */
    /* Unit CapEx decreases with scale. Unit OpEx also decreases. */

    /* Optimal capacity: typically 80-120% of annual demand,
       allowing for growth and downtime */
    double optimal = annual_demand * 1.1; /* 10% overdesign */

    /* Check minimum economic scale */
    double min_economic = lab_capacity * 50.0;
    if (optimal < min_economic) optimal = min_economic;

    return optimal;
}

double estimate_reactor_cost(double reference_volume, double reference_cost,
                               double target_volume, double exponent)
{
    if (reference_volume <= 0.0 || reference_cost <= 0.0) return 0.0;
    return reference_cost * pow(target_volume / reference_volume, exponent);
}

double required_heat_transfer_area(double heat_generation_rate,
                                     double u_overall,
                                     double delta_t_cooling,
                                     double phi_semenov)
{
    /* Semenov criterion: for thermal stability,
       UA * (T - T_c) >= Q_gen / phi_critical
       where phi_critical ~ e (2.718) for zero-order Semenov criterion,
       but engineering practice uses phi_semenov ~ 0.5.

       A_required = Q_gen * phi_semenov / (U * DeltaT) */

    double denom = u_overall * delta_t_cooling;
    if (denom <= 0.0) return 0.0;

    return heat_generation_rate * phi_semenov / denom;
}

void pilot_plant_design_print(const PilotPlantDesign *design, FILE *stream)
{
    if (design == NULL || stream == NULL) return;

    fprintf(stream, "========================================\n");
    fprintf(stream, "  PILOT PLANT DESIGN\n");
    fprintf(stream, "========================================\n");
    fprintf(stream, "  Volume:              %.2f L\n", design->volume * 1000.0);
    fprintf(stream, "  Volume ratio (lab):  %.1f x\n", design->volume_ratio_to_lab);
    fprintf(stream, "  Volume ratio (prod): %.0f x\n", design->volume_ratio_to_prod);
    fprintf(stream, "  Tank diameter:       %.3f m\n", design->geometry.tank_diameter);
    fprintf(stream, "  Impeller diameter:   %.3f m\n", design->geometry.impeller_diameter);
    fprintf(stream, "  A/V ratio:           %.2f 1/m\n",
            reactor_area_to_volume(&design->geometry));
    fprintf(stream, "  Turnover rate:       %.1f batches/day\n",
            design->design_turnover_rate);
    fprintf(stream, "  Campaign duration:   %.1f days\n",
            design->design_campaign_duration);
    fprintf(stream, "  Budget estimate:     $%.0f\n", design->budget_estimate);
    fprintf(stream, "  Safety:              %s\n", design->safety_notes);
    fprintf(stream, "========================================\n");
}