/**
 * @file ideal_reactor.c
 * @brief Implementation of core ideal reactor definitions and utilities
 *
 * Knowledge coverage:
 *   L1 — Reactor types, space time, Damköhler number, Peclet number, Mears/Weisz-Prater
 *   L2 — Reactor state, mixing assumptions, validation
 *   L3 — Dimensionless group computation
 *   L5 — Reactor construction/initialization
 *   L6 — Reactor diagnostics, feed calculations
 *   L8 — CSTR cascade optimization, recycle reactors
 */

#include "ideal_reactor.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * L3: Dimensionless groups
 * ========================================================================== */

double damkohler_number(double rate_constant, double residence_time,
                        int order, double conc_A0)
{
    /* Da_I = (-r_A0 * tau) / C_A0 = k * C_A0^{n-1} * tau */
    if (order <= 0 || conc_A0 <= 0.0) return 0.0;
    double conc_factor = (order == 1) ? 1.0 : pow(conc_A0, order - 1.0);
    return rate_constant * conc_factor * residence_time;
}

double peclet_number(double velocity, double length, double axial_dispersion)
{
    if (axial_dispersion <= 0.0) return INFINITY;
    return velocity * length / axial_dispersion;
}

double space_time_from_volume(double volume, double volumetric_flow)
{
    if (volumetric_flow <= 0.0) return INFINITY;
    return volume / volumetric_flow;
}

double space_velocity(double volumetric_flow, double volume)
{
    if (volume <= 0.0) return INFINITY;
    return volumetric_flow / volume;
}

double mears_criterion(double obs_rate, double particle_radius,
                       int reaction_order, double mass_transfer_coeff,
                       double bulk_concentration)
{
    /* C_Mears = (-r_A_obs * r_p * n) / (k_c * C_Ab)
     * If < 0.15, external mass transfer limitation is negligible. */
    if (mass_transfer_coeff <= 0.0 || bulk_concentration <= 0.0) return INFINITY;
    return fabs(obs_rate) * particle_radius * (double)reaction_order
           / (mass_transfer_coeff * bulk_concentration);
}

double weisz_prater_criterion(double obs_rate, double particle_radius,
                              double effective_diffusivity,
                              double surface_concentration)
{
    /* C_WP = (-r_A_obs * r_p^2) / (D_eff * C_As)
     * If << 1, internal diffusion resistance is negligible. */
    if (effective_diffusivity <= 0.0 || surface_concentration <= 0.0) return INFINITY;
    return fabs(obs_rate) * particle_radius * particle_radius
           / (effective_diffusivity * surface_concentration);
}

/* ==========================================================================
 * L5: Construction functions — Reactor initialization
 * ========================================================================== */

ArrheniusParams arrhenius_create(double A, double Ea, double beta, double Tref)
{
    ArrheniusParams ap;
    ap.pre_exponential = A;
    ap.activation_energy = Ea;
    ap.temperature_exponent = beta;
    ap.reference_temp = (Tref > 0.0) ? Tref : 298.15;
    return ap;
}

RateLaw rate_law_create(double k, double alpha, double beta,
                         ArrheniusParams arr)
{
    RateLaw rl;
    rl.rate_constant = k;
    rl.order_A = alpha;
    rl.order_B = beta;
    rl.overall_order = alpha + beta;
    rl.arrhenius = arr;
    rl.activation_energy = arr.activation_energy;
    return rl;
}

Stoichiometry stoich_create(double a, double b, double c, double d)
{
    Stoichiometry s;
    /* Convention: reactants negative, products positive
     * But we store magnitudes and track sign in generation. */
    s.nu_A = -a;  /* Reactant */
    s.nu_B = -b;  /* Reactant */
    s.nu_C =  c;  /* Product */
    s.nu_D =  d;  /* Product */
    s.sum_nu = (c + d) - (a + b);
    return s;
}

ReactorFeed feed_create(double Ca0, double Cb0, double Cc0, double Cd0,
                         double v0, double T0, double P0)
{
    ReactorFeed f;
    f.concentration_A = Ca0;
    f.concentration_B = Cb0;
    f.concentration_C = Cc0;
    f.concentration_D = Cd0;
    f.volumetric_flow = v0;
    f.molar_flow_A = Ca0 * v0;
    f.molar_flow_B = Cb0 * v0;
    f.temperature = T0;
    f.pressure = P0;
    return f;
}

IdealReactor cstr_create(double volume, double volumetric_flow,
                          ReactorFeed feed, RateLaw kinetics,
                          Stoichiometry stoich)
{
    IdealReactor r;
    memset(&r, 0, sizeof(IdealReactor));
    r.mode = REACTOR_MODE_CSTR;
    r.phase = PHASE_HOMOGENEOUS_LIQUID;
    r.volume = volume;
    r.cross_section_area = 0.0;  /* Not applicable */
    r.length = 0.0;
    r.diameter = pow(4.0 * volume / M_PI, 1.0/3.0); /* Equivalent sphere diameter */
    r.temperature = feed.temperature;
    r.pressure = feed.pressure;
    r.space_time = (volumetric_flow > 0) ? volume / volumetric_flow : INFINITY;
    r.space_velocity = (volume > 0) ? volumetric_flow / volume : 0.0;
    r.mean_residence_time = r.space_time; /* CSTR: t_m = tau */
    r.rate_law = kinetics;
    r.stoich = stoich;
    r.heat_of_reaction = 0.0;
    r.conversion = 0.0;
    r.yield_C = 0.0;
    r.selectivity = 0.0;
    r.heat_duty = 0.0;
    r.coolant_temp = 298.15;
    r.heat_transfer_area = 0.0;
    r.overall_U = 0.0;

    /* Da for first-order approximation */
    double conc_A0 = feed.concentration_A;
    double tau = r.space_time;
    r.damkohler_number = damkohler_number(kinetics.rate_constant, tau,
                                           1, conc_A0);
    r.peclet_number = INFINITY; /* CSTR: infinite dispersion */
    r.effectiveness_factor = 1.0;

    return r;
}

IdealReactor pfr_create(double volume, double cross_section, double length,
                         double volumetric_flow, ReactorFeed feed,
                         RateLaw kinetics, Stoichiometry stoich)
{
    IdealReactor r;
    memset(&r, 0, sizeof(IdealReactor));
    r.mode = REACTOR_MODE_PFR;
    r.phase = PHASE_HOMOGENEOUS_LIQUID;
    r.volume = volume;
    r.cross_section_area = (cross_section > 0) ? cross_section
                            : (length > 0 ? volume / length : 1.0);
    r.length = (length > 0) ? length
               : (cross_section > 0 ? volume / cross_section : 1.0);
    r.diameter = sqrt(4.0 * r.cross_section_area / M_PI);
    r.temperature = feed.temperature;
    r.pressure = feed.pressure;
    r.space_time = (volumetric_flow > 0) ? volume / volumetric_flow : INFINITY;
    r.space_velocity = (volume > 0) ? volumetric_flow / volume : 0.0;
    r.mean_residence_time = r.space_time; /* PFR: all elements spend tau */
    r.rate_law = kinetics;
    r.stoich = stoich;
    r.heat_of_reaction = 0.0;
    r.conversion = 0.0;
    r.yield_C = 0.0;
    r.selectivity = 0.0;
    r.heat_duty = 0.0;
    r.coolant_temp = 298.15;
    r.heat_transfer_area = M_PI * r.diameter * r.length;
    r.overall_U = 0.0;

    double conc_A0 = feed.concentration_A;
    double tau = r.space_time;
    r.damkohler_number = damkohler_number(kinetics.rate_constant, tau,
                                           1, conc_A0);
    r.peclet_number = 1000.0; /* Near plug flow */
    r.effectiveness_factor = 1.0;

    return r;
}

IdealReactor batch_create(double volume, ReactorFeed initial_charge,
                           RateLaw kinetics, Stoichiometry stoich)
{
    IdealReactor r;
    memset(&r, 0, sizeof(IdealReactor));
    r.mode = REACTOR_MODE_BATCH;
    r.phase = PHASE_HOMOGENEOUS_LIQUID;
    r.volume = volume;
    r.cross_section_area = 0.0;
    r.length = 0.0;
    r.diameter = pow(4.0 * volume / M_PI, 1.0/3.0);
    r.temperature = initial_charge.temperature;
    r.pressure = initial_charge.pressure;
    r.space_time = 0.0;       /* No continuous flow */
    r.space_velocity = 0.0;
    r.mean_residence_time = 0.0;
    r.rate_law = kinetics;
    r.stoich = stoich;
    r.heat_of_reaction = 0.0;
    r.conversion = 0.0;
    r.yield_C = 0.0;
    r.selectivity = 0.0;
    r.heat_duty = 0.0;
    r.coolant_temp = 298.15;
    r.heat_transfer_area = M_PI * r.diameter * r.diameter; /* Jacket area approx */
    r.overall_U = 0.0;
    r.damkohler_number = 0.0; /* Batch: Da concept uses time */
    r.peclet_number = INFINITY;
    r.effectiveness_factor = 1.0;

    return r;
}

/* ==========================================================================
 * L6: Reactor diagnostics
 * ========================================================================== */

bool reactor_validate(const IdealReactor *reactor)
{
    if (!reactor) return false;
    if (reactor->volume <= 0.0) return false;
    if (reactor->temperature <= 0.0) return false;
    if (reactor->temperature > 5000.0) return false; /* Unphysical */
    if (reactor->pressure < 0.0) return false;
    if (reactor->space_time < 0.0 && reactor->mode != REACTOR_MODE_BATCH)
        return false;
    if (reactor->rate_law.rate_constant < 0.0) return false;
    if (reactor->rate_law.order_A < 0.0) return false;
    if (reactor->rate_law.order_B < 0.0) return false;
    return true;
}

void reactor_print(const IdealReactor *reactor)
{
    if (!reactor) {
        printf("Reactor: NULL\n");
        return;
    }
    printf("=== Reactor State ===\n");
    printf("Mode:            %s\n", reactor_mode_name(reactor->mode));
    printf("Phase:           %d\n", (int)reactor->phase);
    printf("Volume:          %.4f m³\n", reactor->volume);
    printf("Diameter:        %.4f m\n", reactor->diameter);
    printf("Length:          %.4f m\n", reactor->length);
    printf("Temperature:     %.2f K\n", reactor->temperature);
    printf("Pressure:        %.2f Pa\n", reactor->pressure);
    printf("Space time:      %.4f s\n", reactor->space_time);
    printf("Space velocity:  %.6f 1/s\n", reactor->space_velocity);
    printf("Conversion:      %.4f\n", reactor->conversion);
    printf("Damköhler (Da):  %.4f\n", reactor->damkohler_number);
    printf("Péclet (Pe):     %.2f\n", reactor->peclet_number);
    printf("Rate constant:   %.6e\n", reactor->rate_law.rate_constant);
    printf("Rate order:      α=%.1f β=%.1f (n=%.1f)\n",
           reactor->rate_law.order_A, reactor->rate_law.order_B,
           reactor->rate_law.overall_order);
    printf("Activation E:    %.1f J/mol\n", reactor->rate_law.activation_energy);
    printf("ΔH_rxn:          %.1f J/mol\n", reactor->heat_of_reaction);
    printf("Heat duty:       %.2f W\n", reactor->heat_duty);
    printf("Coolant T:       %.2f K\n", reactor->coolant_temp);
    printf("U·A:             %.2f W/K\n",
           reactor->overall_U * reactor->heat_transfer_area);
}

const char* reactor_mode_name(ReactorMode mode)
{
    switch (mode) {
        case REACTOR_MODE_BATCH:     return "Batch";
        case REACTOR_MODE_CSTR:      return "CSTR";
        case REACTOR_MODE_PFR:       return "PFR";
        case REACTOR_MODE_SEMIBATCH: return "Semi-batch";
        case REACTOR_MODE_PBR:       return "Packed Bed";
        default:                     return "Unknown";
    }
}

double total_inlet_molar_flow(const ReactorFeed *feed)
{
    if (!feed) return 0.0;
    return feed->molar_flow_A + feed->molar_flow_B;
}

double concentration_from_molar_flow(double molar_flow, double volumetric_flow)
{
    if (volumetric_flow <= 0.0) return 0.0;
    return molar_flow / volumetric_flow;
}

/* ==========================================================================
 * L8: Advanced Methods — Reactor networks
 * ========================================================================== */

double optimal_intermediate_conversion_cstr_cascade(double overall_conversion,
                                                      double rate_constant,
                                                      double space_time_total)
{
    /* For two equal-volume CSTRs in series with first-order reaction:
     * X_overall = 1 - 1/(1 + k*tau/2)^2
     * X1_opt = 1 - 1/sqrt(1 + k*tau)
     *
     * We solve for the intermediate conversion that minimizes total volume.
     *
     * For first-order in equal-volume CSTRs:
     *   tau1 = tau2 = tau/2 gives minimum total volume.
     *   X1 = 1 - 1/(1 + k*tau/2)
     */
    if (overall_conversion <= 0.0 || overall_conversion >= 1.0) return 0.0;
    double tau_half = space_time_total / 2.0;
    double X1 = (rate_constant * tau_half) / (1.0 + rate_constant * tau_half);
    return X1;
}

double cstr_pfr_volume_ratio(int reaction_order, double conversion,
                              double rate_constant, double flow_rate,
                              double inlet_conc)
{
    /* V_CSTR / V_PFR for n-th order reaction at same conversion.
     *
     * n=1: ratio = X / ((1-X) * ln(1/(1-X)))
     * n=2: ratio = 1/(1-X)  (for 2A->products)
     *
     * Note: rate_constant, flow_rate, inlet_conc are reserved for
     * future non-integer order numerical computation.
     */
    (void)rate_constant;
    (void)flow_rate;
    (void)inlet_conc;

    if (conversion <= 0.0 || conversion >= 1.0) return 1.0;

    if (reaction_order == 1) {
        if (conversion >= 1.0) return INFINITY;
        double ln_term = log(1.0 / (1.0 - conversion));
        if (ln_term <= 0.0) return 1.0;
        return conversion / ((1.0 - conversion) * ln_term);
    } else if (reaction_order == 2) {
        return 1.0 / (1.0 - conversion);
    } else if (reaction_order == 0) {
        return 1.0;
    } else {
        /* General formula: ratio = (1 - (1-X)^{1-n}) / ((1-n) * (1-X)^n * X) */
        double n = (double)reaction_order;
        double numerator = 1.0 - pow(1.0 - conversion, 1.0 - n);
        double denominator = (1.0 - n) * pow(1.0 - conversion, n) * conversion;
        if (fabs(denominator) < 1e-15) return 1.0;
        return numerator / denominator;
    }
}

double recycle_reactor_conversion(double rate_constant, double space_time,
                                   double recycle_ratio, int order,
                                   double inlet_conc)
{
    /* PFR with recycle ratio R (recycled volume / fresh feed volume).
     *
     * Mixing point: C_A1 = (C_A0 + R*C_A2) / (1+R)
     * PFR per pass:  C_A2 = C_A1 * exp(-k*τ/(1+R))
     *
     * Solving for overall conversion:
     *   X = 1 - C_A2/C_A0
     *     = 1 - exp(-k*τ/(1+R)) / [1 + R - R*exp(-k*τ/(1+R))]
     *
     * Limits:
     *   R → 0:   X = 1 - exp(-kτ)     (PFR)
     *   R → ∞:   X = kτ/(1+kτ)        (CSTR)
     *
     * Reference: Levenspiel (1999), Ch. 6.3 "Recycle Reactor"
     */
    (void)inlet_conc; /* Reserved for non-first-order extension */

    if (order != 1) return -1.0; /* Only first-order has analytical solution */
    if (space_time <= 0.0) return 0.0;
    if (recycle_ratio < 0.0) recycle_ratio = 0.0;

    double R = recycle_ratio;
    double Da_per_pass = rate_constant * space_time / (1.0 + R);
    double exp_per_pass = exp(-Da_per_pass);
    double X = 1.0 - exp_per_pass / (1.0 + R - R * exp_per_pass);

    return X;
}
