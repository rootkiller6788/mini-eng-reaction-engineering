/**
 * @file energy_balance.c
 * @brief Implementation of energy balance for chemical reactors
 *
 * Knowledge coverage:
 *   L1 — Adiabatic temperature rise, conversion-temperature relationship
 *   L2 — Heat generation and removal curves for CSTR
 *   L3 — Heat transfer coefficients (jacketed vessel, overall U)
 *   L5 — CSTR steady-state multiplicity (van Heerden analysis)
 *   L5 — CSTR ignition/extinction temperatures
 *   L6 — PFR adiabatic and non-adiabatic temperature profiles
 *   L6 — PFR hot spot detection
 *   L8 — Semenov criterion, Time to Maximum Rate (TMR_ad)
 *
 * Reference: Levenspiel (1999) Ch. 8, Fogler (2016) Ch. 11-13,
 *            van Heerden (1953), Stoessel (2008) Thermal Process Safety
 */

#include "energy_balance.h"
#include "kinetics.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ==========================================================================
 * L1: Basic definitions and adiabatic quantities
 * ========================================================================== */

double adiabatic_temperature_rise(double heat_of_reaction, double conc_A0,
                                   double density, double heat_capacity)
{
    /* ΔT_ad = (-ΔH_rxn) * C_A0 / (ρ * Cp)
     * heat_of_reaction here is -ΔH_rxn [J/mol], positive for exothermic. */
    if (density <= 0.0 || heat_capacity <= 0.0) return 0.0;
    return heat_of_reaction * conc_A0 / (density * heat_capacity);
}

double adiabatic_conversion_from_temperature(double T, double T0,
                                              double delta_T_ad)
{
    /* X = (T - T0) / ΔT_ad */
    if (delta_T_ad <= 0.0) return 0.0;
    double X = (T - T0) / delta_T_ad;
    if (X < 0.0) return 0.0;
    if (X > 1.0) return 1.0;
    return X;
}

double adiabatic_temperature_from_conversion(double X, double T0,
                                              double delta_T_ad)
{
    /* T = T0 + ΔT_ad * X */
    return T0 + delta_T_ad * X;
}

/* ==========================================================================
 * L2: CSTR heat generation and removal
 * ========================================================================== */

double cstr_heat_generation(const IdealReactor *reactor, const ReactorFeed *feed)
{
    /* Q_gen = (-ΔH_rxn) * (-r_A) * V = (-ΔH_rxn) * F_A0 * X
     *
     * We compute this from the current reactor state (conversion).
     * For a given temperature T, the rate is evaluated at T. */
    if (!reactor || !feed) return 0.0;

    double dH = reactor->heat_of_reaction; /* -ΔH_rxn */
    double X = reactor->conversion;
    double Fa0 = feed->molar_flow_A;

    return dH * Fa0 * X;
}

double cstr_heat_removal(const IdealReactor *reactor, const ReactorFeed *feed,
                          double T)
{
    /* Q_rem = v0 * ρ * Cp * (T - T0) + U * A * (T - T_c)
     *
     * First term: sensible heat carried by flowing stream
     * Second term: heat transfer to coolant
     *
     * Note: ρ*Cp is embedded in v0*ρ*Cp. For liquid, ρ*Cp ≈ 4.18e6 J/(m³·K).
     */
    if (!reactor || !feed) return 0.0;

    /* Sensible heat: estimate ρ*Cp = 4.18e6 J/(m³·K) for water-like liquids */
    double rho_cp = 4.18e6;
    double sensible = feed->volumetric_flow * rho_cp * (T - feed->temperature);

    /* Heat transfer */
    double UA = reactor->overall_U * reactor->heat_transfer_area;
    double transfer = UA * (T - reactor->coolant_temp);

    return sensible + transfer;
}

double mixture_heat_capacity(const double *cp_array, const double *mole_frac,
                              int n_comp)
{
    /* Cp_mix = Σ y_i * Cp_i [J/(mol·K)] */
    if (!cp_array || !mole_frac || n_comp <= 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n_comp; i++) {
        sum += mole_frac[i] * cp_array[i];
    }
    return sum;
}

/* ==========================================================================
 * L5: CSTR steady-state multiplicity (van Heerden analysis)
 * ========================================================================== */

/**
 * @brief Helper: compute Q_gen(T) for CSTR with first-order kinetics
 *
 * Q_gen(T) = (-ΔH_rxn) * F_A0 * [k(T)*τ / (1 + k(T)*τ)]
 */
static double q_gen_at_T(const IdealReactor *reactor, const ReactorFeed *feed,
                          double T)
{
    double k = arrhenius_rate_constant(&reactor->rate_law.arrhenius, T);
    double tau = reactor->space_time;
    double X = (k * tau) / (1.0 + k * tau);
    return reactor->heat_of_reaction * feed->molar_flow_A * X;
}

void cstr_steady_state_temperatures(const IdealReactor *reactor,
                                     const ReactorFeed *feed,
                                     double T_min, double T_max,
                                     double *T_soln, int *n_soln,
                                     int n_scan)
{
    /* Find roots of Q_gen(T) - Q_rem(T) = 0 by scanning.
     * Sign changes indicate a root → refine with bisection. */
    if (!reactor || !feed || !T_soln || !n_soln || n_scan < 10) return;

    *n_soln = 0;
    double dT = (T_max - T_min) / (double)n_scan;
    double T_prev = T_min;
    double Q_net_prev = q_gen_at_T(reactor, feed, T_prev)
                        - cstr_heat_removal(reactor, feed, T_prev);

    for (int i = 1; i <= n_scan && *n_soln < 3; i++) {
        double T_curr = T_min + i * dT;
        double Q_net_curr = q_gen_at_T(reactor, feed, T_curr)
                            - cstr_heat_removal(reactor, feed, T_curr);

        /* Sign change detected */
        if (Q_net_prev * Q_net_curr < 0.0) {
            /* Bisection refinement */
            double Ta = T_prev, Tb = T_curr;
            double Qa = Q_net_prev, Qb = Q_net_curr;
            (void)Qb; /* Qb updated in bisection branch */
            for (int j = 0; j < 50; j++) {
                double Tm = 0.5 * (Ta + Tb);
                if (Tb - Ta < 1e-6) {
                    T_soln[*n_soln] = Tm;
                    (*n_soln)++;
                    break;
                }
                double Qm = q_gen_at_T(reactor, feed, Tm)
                            - cstr_heat_removal(reactor, feed, Tm);
                if (Qa * Qm < 0.0) {
                    Tb = Tm; Qb = Qm;
                } else {
                    Ta = Tm; Qa = Qm;
                }
            }
        } else if (fabs(Q_net_curr) < 1e-6 && *n_soln < 3) {
            /* Exact zero (unlikely but handle) */
            T_soln[*n_soln] = T_curr;
            (*n_soln)++;
        }

        T_prev = T_curr;
        Q_net_prev = Q_net_curr;
    }
}

bool cstr_stability_check(const IdealReactor *reactor, const ReactorFeed *feed,
                           double T)
{
    /* Slope criterion: dQ_rem/dT > dQ_gen/dT at steady state
     * Use finite differences. */
    if (!reactor || !feed) return false;

    double eps = 0.1;
    double Qg_plus = q_gen_at_T(reactor, feed, T + eps);
    double Qg_minus = q_gen_at_T(reactor, feed, T - eps);
    double dQg_dT = (Qg_plus - Qg_minus) / (2.0 * eps);

    double Qr_plus = cstr_heat_removal(reactor, feed, T + eps);
    double Qr_minus = cstr_heat_removal(reactor, feed, T - eps);
    double dQr_dT = (Qr_plus - Qr_minus) / (2.0 * eps);

    return dQr_dT > dQg_dT;
}

double cstr_ignition_temperature(const IdealReactor *reactor,
                                  const ReactorFeed *feed,
                                  double T_range_min, double T_range_max,
                                  int n_scan)
{
    /* Ignition: the inlet T0 above which the reactor jumps to high-T steady state.
     * n_scan reserved for future adaptive scanning resolution. */
    (void)n_scan;
    if (!reactor || !feed) return T_range_min;

    /* Create a mutable copy of the feed for T0 variation */
    ReactorFeed test_feed = *feed;

    double T0_low = T_range_min;
    double T0_high = T_range_max;
    double T_ign = T_range_min;

    for (int iter = 0; iter < 30; iter++) {
        double T0_mid = 0.5 * (T0_low + T0_high);
        test_feed.temperature = T0_mid;

        double T_ss[3];
        int n_ss = 0;
        cstr_steady_state_temperatures(reactor, &test_feed,
                                        T0_mid - 10.0, T0_mid + 200.0,
                                        T_ss, &n_ss, 200);

        if (n_ss >= 3) {
            /* Still has 3 steady states (not ignited yet) */
            T0_low = T0_mid;
        } else if (n_ss == 1) {
            /* Ignited: only high-T steady state remains */
            T_ign = T0_mid;
            T0_high = T0_mid;
        } else {
            T0_high = T0_mid;
        }

        if (T0_high - T0_low < 0.5) break;
    }

    return T_ign;
}

double cstr_extinction_temperature(const IdealReactor *reactor,
                                    const ReactorFeed *feed,
                                    double T_range_min, double T_range_max,
                                    int n_scan)
{
    /* Extinction: decreasing T0 from ignited state.
     * n_scan reserved for future adaptive scanning. */
    (void)n_scan;
    if (!reactor || !feed) return T_range_max;

    ReactorFeed test_feed = *feed;

    double T0_low = T_range_min;
    double T0_high = T_range_max;
    double T_ext = T_range_max;

    for (int iter = 0; iter < 30; iter++) {
        double T0_mid = 0.5 * (T0_low + T0_high);
        test_feed.temperature = T0_mid;

        double T_ss[3];
        int n_ss = 0;
        cstr_steady_state_temperatures(reactor, &test_feed,
                                        T0_mid - 10.0, T0_mid + 200.0,
                                        T_ss, &n_ss, 200);

        if (n_ss == 1 && T_ss[0] > T0_mid + 150.0) {
            /* Still ignited (only high-T SS) */
            T0_high = T0_mid;
        } else if (n_ss >= 3) {
            /* Extinguished: multiple SS restored */
            T_ext = T0_mid;
            T0_low = T0_mid;
        } else {
            T0_low = T0_mid;
        }

        if (T0_high - T0_low < 0.5) break;
    }

    return T_ext;
}

/* ==========================================================================
 * L6: PFR energy balance — temperature profiles
 * ========================================================================== */

double pfr_adiabatic_profile(const IdealReactor *reactor,
                              const ReactorFeed *feed,
                              double density, double Cp,
                              double *T_profile, double *X_profile,
                              int n_steps)
{
    /* Adiabatic PFR: dX/dV = k(T)*C_A0*(1-X)/F_A0, T = T0 + ΔT_ad * X
     * Uses RK4 integration along the reactor.
     * For first-order kinetics. */
    if (!reactor || !feed || reactor->mode != REACTOR_MODE_PFR) return 0.0;
    if (n_steps < 1) n_steps = 100;

    double Ca0 = feed->concentration_A;
    double Fa0 = feed->molar_flow_A;
    double T0 = feed->temperature;
    double dH = reactor->heat_of_reaction; /* -ΔH_rxn */
    double delta_T_ad = (density > 0 && Cp > 0)
                        ? adiabatic_temperature_rise(dH, Ca0, density, Cp)
                        : 0.0;

    double V_total = reactor->volume;
    double dV = V_total / (double)n_steps;

    double X = 0.0;
    double T = T0;

    if (T_profile) T_profile[0] = T;
    if (X_profile) X_profile[0] = X;

    ArrheniusParams arr = reactor->rate_law.arrhenius;
    double n = reactor->rate_law.overall_order;

    for (int i = 0; i < n_steps; i++) {
        double k = arrhenius_rate_constant(&arr, T);
        /* dX/dV = k * (Ca0*(1-X))^n / Fa0 */
        double Ca = Ca0 * (1.0 - X);
        if (Ca <= 0.0) { X = 1.0; break; }

        double dXdV1 = k * pow(Ca, n) / Fa0;

        /* RK4 step */
        double X_mid = X + 0.5 * dV * dXdV1;
        double T_mid = T0 + delta_T_ad * X_mid;
        double k_mid = arrhenius_rate_constant(&arr, T_mid);
        double Ca_mid = Ca0 * (1.0 - X_mid);
        if (Ca_mid < 0.0) Ca_mid = 0.0;
        double dXdV2 = k_mid * pow(Ca_mid, n) / Fa0;

        X_mid = X + 0.5 * dV * dXdV2;
        T_mid = T0 + delta_T_ad * X_mid;
        k_mid = arrhenius_rate_constant(&arr, T_mid);
        Ca_mid = Ca0 * (1.0 - X_mid);
        if (Ca_mid < 0.0) Ca_mid = 0.0;
        double dXdV3 = k_mid * pow(Ca_mid, n) / Fa0;

        double X_end = X + dV * dXdV3;
        T_mid = T0 + delta_T_ad * X_end;
        k_mid = arrhenius_rate_constant(&arr, T_mid);
        double Ca_end = Ca0 * (1.0 - X_end);
        if (Ca_end < 0.0) Ca_end = 0.0;
        double dXdV4 = k_mid * pow(Ca_end, n) / Fa0;

        X += (dV / 6.0) * (dXdV1 + 2.0*dXdV2 + 2.0*dXdV3 + dXdV4);
        if (X > 1.0) X = 1.0;
        T = T0 + delta_T_ad * X;

        if (T_profile && i + 1 <= n_steps) T_profile[i + 1] = T;
        if (X_profile && i + 1 <= n_steps) X_profile[i + 1] = X;

        if (X >= 1.0) break;
    }

    return X;
}

/**
 * @brief Helper: compute derivatives dX/dV and dT/dV for non-adiabatic PFR
 */
typedef struct {
    double Ca0;
    double Fa0;
    double Tc;
    double dH;
    double sum_FCp;
    double Ua;
    double n_ord;
    ArrheniusParams arr;
} PFRDerivContext;

static void pfr_derivs_non_adiabatic(double X, double T, double *dX, double *dT,
                                      const PFRDerivContext *ctx)
{
    double k = arrhenius_rate_constant(&ctx->arr, T);
    double Ca = ctx->Ca0 * (1.0 - X);
    if (Ca < 0.0) Ca = 0.0;
    double rate = k * pow(Ca, ctx->n_ord);
    *dX = rate / ctx->Fa0;
    *dT = (ctx->dH * rate - ctx->Ua * (T - ctx->Tc)) / ctx->sum_FCp;
}

double pfr_non_adiabatic_profile(const IdealReactor *reactor,
                                  const ReactorFeed *feed,
                                  double *T_profile, double *X_profile,
                                  int n_steps)
{
    /* PFR with heat exchange:
     * dX/dV = k(T)*CA0*(1-X)/FA0
     * dT/dV = [(-ΔH_rxn)*(-r_A) - U*a*(T-Tc)] / (Σ Fi * Cpi)
     */
    if (!reactor || !feed || reactor->mode != REACTOR_MODE_PFR) return 0.0;
    if (n_steps < 1) n_steps = 100;

    double Ca0 = feed->concentration_A;
    double Fa0 = feed->molar_flow_A;
    double T0 = feed->temperature;
    double Tc = reactor->coolant_temp;
    double dH = reactor->heat_of_reaction; /* -ΔH_rxn */
    double V_total = reactor->volume;
    double dV = V_total / (double)n_steps;

    double rho_cp = 4.18e6; /* J/(m³·K) for liquid */
    double sum_FCp = feed->volumetric_flow * rho_cp;

    double U = reactor->overall_U;
    double a_val = (reactor->diameter > 0.0) ? 4.0 / reactor->diameter : 0.0;
    double Ua = U * a_val;

    PFRDerivContext ctx;
    ctx.Ca0 = Ca0;
    ctx.Fa0 = Fa0;
    ctx.Tc = Tc;
    ctx.dH = dH;
    ctx.sum_FCp = sum_FCp;
    ctx.Ua = Ua;
    ctx.n_ord = reactor->rate_law.overall_order;
    ctx.arr = reactor->rate_law.arrhenius;

    double X = 0.0;
    double T = T0;

    if (T_profile) T_profile[0] = T;
    if (X_profile) X_profile[0] = X;

    for (int i = 0; i < n_steps; i++) {
        double k1_X, k1_T, k2_X, k2_T, k3_X, k3_T, k4_X, k4_T;

        pfr_derivs_non_adiabatic(X, T, &k1_X, &k1_T, &ctx);
        pfr_derivs_non_adiabatic(X + 0.5*dV*k1_X, T + 0.5*dV*k1_T,
                                  &k2_X, &k2_T, &ctx);
        pfr_derivs_non_adiabatic(X + 0.5*dV*k2_X, T + 0.5*dV*k2_T,
                                  &k3_X, &k3_T, &ctx);
        pfr_derivs_non_adiabatic(X + dV*k3_X, T + dV*k3_T,
                                  &k4_X, &k4_T, &ctx);

        X += (dV/6.0) * (k1_X + 2.0*k2_X + 2.0*k3_X + k4_X);
        T += (dV/6.0) * (k1_T + 2.0*k2_T + 2.0*k3_T + k4_T);

        if (X > 1.0) X = 1.0;
        if (T > 5000.0) T = 5000.0;

        if (T_profile && i + 1 <= n_steps) T_profile[i + 1] = T;
        if (X_profile && i + 1 <= n_steps) X_profile[i + 1] = X;

        if (X >= 1.0) break;
    }

    return X;
}

double pfr_hot_spot_temperature(const IdealReactor *reactor,
                                 const ReactorFeed *feed, int n_steps)
{
    /* Compute the maximum temperature along a PFR.
     * Allocates temporary arrays for T and X profiles. */
    if (!reactor || !feed || n_steps < 2) return 0.0;

    double *T_profile = (double*)malloc((size_t)(n_steps + 1) * sizeof(double));
    double *X_profile = (double*)malloc((size_t)(n_steps + 1) * sizeof(double));
    if (!T_profile || !X_profile) {
        free(T_profile);
        free(X_profile);
        return 0.0;
    }

    pfr_non_adiabatic_profile(reactor, feed, T_profile, X_profile, n_steps);

    double T_max = T_profile[0];
    for (int i = 1; i <= n_steps; i++) {
        if (T_profile[i] > T_max) T_max = T_profile[i];
    }

    free(T_profile);
    free(X_profile);
    return T_max;
}

/* ==========================================================================
 * L3: Heat transfer coefficient calculations
 * ========================================================================== */

double overall_heat_transfer_coeff(double h_inside, double h_outside,
                                    double wall_thick, double k_wall)
{
    /* U = 1 / (1/h_i + d_wall/k_wall + 1/h_o) */
    if (h_inside <= 0.0 || h_outside <= 0.0) return 0.0;

    double resistance = 1.0 / h_inside;
    if (k_wall > 0.0 && wall_thick > 0.0) {
        resistance += wall_thick / k_wall;
    }
    resistance += 1.0 / h_outside;

    if (resistance <= 0.0) return 0.0;
    return 1.0 / resistance;
}

double stirred_tank_heat_transfer_coeff(double impeller_diam, double rpm,
                                          double density, double viscosity,
                                          double conductivity,
                                          double heat_capacity, double tank_diam)
{
    /* Nu = h_i * D_t / k = 0.36 * Re^{2/3} * Pr^{1/3} * (μ/μ_w)^{0.14}
     *
     * Re = ρ * N * D_i² / μ   where N = rpm/60 [rev/s]
     * Pr = Cp * μ / k
     *
     * Reference: Chilton-Colburn analogy for jacketed stirred tanks
     * (Fogler, 2016, Ch. 12.4)
     */
    if (impeller_diam <= 0.0 || density <= 0.0 || viscosity <= 0.0
        || conductivity <= 0.0 || heat_capacity <= 0.0) return 0.0;

    double N_rps = rpm / 60.0; /* Convert rpm to rev/s */
    double Re = density * N_rps * impeller_diam * impeller_diam / viscosity;
    double Pr = heat_capacity * viscosity / conductivity;

    if (Re <= 0.0 || Pr <= 0.0) return 0.0;

    double Nu = 0.36 * pow(Re, 2.0/3.0) * pow(Pr, 1.0/3.0);
    /* Viscosity correction (μ/μ_w)^{0.14} ≈ 1 for isothermal jacket wall */

    if (tank_diam <= 0.0) tank_diam = impeller_diam * 3.0; /* Typical D_t/D_i = 3 */
    return Nu * conductivity / tank_diam;
}

double jacket_heat_transfer_area(double tank_diam, double liquid_height)
{
    /* A = π * D * H (cylindrical jacket area) */
    return M_PI * tank_diam * liquid_height;
}

/* ==========================================================================
 * L8: Advanced methods — Thermal runaway criteria
 * ========================================================================== */

double semenov_criterion(double Ea, double T0, double heat_gen_rate,
                          double volume, double U, double area)
{
    /* Semenov number: ψ = (Q_gen * V * Ea) / (U * A * R * T0²)
     *
     * Thermal runaway if ψ > 1/e ≈ 0.368 (critical value).
     *
     * Q_gen here is volumetric heat generation rate [W/m³] at T0.
     */
    if (T0 <= 0.0 || U <= 0.0 || area <= 0.0) return INFINITY;

    double R = GAS_CONSTANT_R;
    double numerator = heat_gen_rate * volume * Ea;
    double denominator = U * area * R * T0 * T0;

    if (denominator <= 0.0) return INFINITY;
    return numerator / denominator;
}

double time_to_maximum_rate(double T0, double Ea, double initial_dTdt)
{
    /* TMR_ad = (R * T0²) / (q0 * Ea)
     *
     * where q0 = (dT/dt)_{t=0} is the initial self-heating rate [K/s].
     * This is the adiabatic time to maximum rate — a critical safety
     * parameter in process risk assessment.
     *
     * Reference: Stoessel, "Thermal Safety of Chemical Processes" (2008)
     */
    if (T0 <= 0.0 || Ea <= 0.0 || initial_dTdt <= 0.0) return INFINITY;

    double R = GAS_CONSTANT_R;
    return (R * T0 * T0) / (initial_dTdt * Ea);
}
