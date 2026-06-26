/**
 * @file thermal_safety.c
 * @brief Thermal Runaway Analysis -- Semenov and Frank-Kamenetskii Theory
 *
 * Implements comprehensive thermal safety analysis for exothermic
 * chemical processes, including:
 *   - Semenov thermal explosion theory (uniform temperature)
 *   - Frank-Kamenetskii theory (internal gradients)
 *   - Adiabatic time-to-maximum-rate (TMR_ad)
 *   - Stoessel criticality classification
 *   - Zurich hazard assessment methodology
 *
 * The central challenge: the Arrhenius temperature dependence couples
 * concentration and energy balances, creating potential for positive
 * feedback (thermal runaway) when heat generation exceeds removal.
 *
 * Reference: Semenov, N.N. (1928) Z. Phys. Chem. 48:571
 *            Frank-Kamenetskii, D.A. (1969) Diffusion and Heat Transfer
 *              in Chemical Kinetics, 2nd Ed
 *            Stoessel, F. (2008) Thermal Safety of Chemical Processes
 *            Barton & Rogers (1997) Chemical Reaction Hazards, 2nd Ed
 */

#include "thermal_safety.h"
#include "rate_integration.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_E
#define M_E 2.71828182845904523536
#endif

/* ============================================================================
 * L2: Semenov Heat Generation and Removal
 * ============================================================================
 */

int semonov_heat_generation(const SemenovParams *params,
                             double T, double *Q_gen_out)
{
    if (params == NULL || Q_gen_out == NULL) return -1;
    if (T <= 0.0) return -1;

    double R = ARRHENIUS_R_GAS;
    double A = params->arrhenius.A;
    double Ea = params->arrhenius.Ea;
    double dH = -params->delta_H_rxn;  /* Magnitude (positive for exothermic) */

    if (dH <= 0.0) {
        *Q_gen_out = 0.0;
        return 0;
    }

    /* Q_gen = V * (-delta_H_rxn) * A * C_A0^n * exp(-Ea/(R*T)) */
    double exp_term;
    double exponent = Ea / (R * T);
    if (exponent > 700.0) {
        exp_term = 0.0;
    } else {
        exp_term = exp(-exponent);
    }

    double C_A0_n;
    if (fabs(params->order) < 1e-10) {
        C_A0_n = 1.0;
    } else {
        C_A0_n = pow(params->C_A0, params->order);
    }

    *Q_gen_out = params->V * dH * A * C_A0_n * exp_term;
    return 0;
}

int semonov_heat_removal(const SemenovParams *params,
                          double T, double *Q_rem_out)
{
    if (params == NULL || Q_rem_out == NULL) return -1;

    /* Q_rem = UA * (T - T_ambient) */
    *Q_rem_out = params->UA * (T - params->T_ambient);
    return 0;
}

/* ============================================================================
 * L2: Semenov Stability Analysis
 * ============================================================================
 */

int semonov_stability_analysis(const SemenovParams *params,
                                ThermalSafetyResult *result)
{
    if (params == NULL || result == NULL) return -1;

    memset(result, 0, sizeof(ThermalSafetyResult));

    double UA = params->UA;
    double T_a = params->T_ambient;

    if (UA <= 0.0 || T_a <= 0.0) return -1;

    /* Find intersections of Q_gen(T) and Q_rem(T).
     * Q_rem(T) = UA*(T-T_a) is linear.
     * Q_gen(T) is S-shaped due to Arrhenius.
     *
     * Solve f(T) = Q_gen(T) - Q_rem(T) = 0.
     *
     * Strategy: scan T from T_a to T_a + 500 K, bracketing sign changes.
     * Use bisection to refine each root. */

    double roots[3];
    int n_roots = 0;
    double f_prev = 0.0;
    int first = 1;

    for (int i = 0; i <= 500; i++) {
        double T = T_a + (double)i;  /* 1 K steps from ambient */
        double Q_gen, Q_rem;

        if (semonov_heat_generation(params, T, &Q_gen) != 0) continue;
        if (semonov_heat_removal(params, T, &Q_rem) != 0) continue;

        double f = Q_gen - Q_rem;

        if (first) {
            f_prev = f;
            first = 0;
            continue;
        }

        if (f_prev * f < 0.0 && n_roots < 3) {
            /* Sign change: bracket contains a root. Bisect. */
            double lo = T - 1.0;
            double hi = T;
            double f_lo = f_prev;

            /* Bisection refinement */
            for (int b = 0; b < 30; b++) {
                double mid = 0.5 * (lo + hi);
                double Qg_mid, Qr_mid;
                semonov_heat_generation(params, mid, &Qg_mid);
                semonov_heat_removal(params, mid, &Qr_mid);
                double f_mid = Qg_mid - Qr_mid;

                if (fabs(f_mid) < 1e-6 || (hi - lo) < 1e-6) {
                    roots[n_roots++] = mid;
                    break;
                }

                if (f_lo * f_mid < 0.0) {
                    hi = mid;
                } else {
                    lo = mid;
                    f_lo = f_mid;
                }
            }
        }

        f_prev = f;
    }

    /* Classify steady states */
    result->n_steady_states = n_roots;

    if (n_roots == 0) {
        /* No intersection: either Q_gen always < Q_rem (safe, T -> T_a)
         * or Q_gen always > Q_rem (runaway inevitable) */
        double Qg_at_Ta, Qr_at_Ta;
        semonov_heat_generation(params, T_a, &Qg_at_Ta);
        semonov_heat_removal(params, T_a, &Qr_at_Ta);

        if (Qg_at_Ta < Qr_at_Ta) {
            result->is_safe = 1;
            result->T_critical = INFINITY;
            result->margin_of_safety = 500.0;
        } else {
            result->is_safe = 0;
            result->T_critical = T_a;
            result->margin_of_safety = 0.0;
        }
        return 0;
    }

    if (n_roots == 1) {
        /* One intersection: marginal stability */
        result->T_steady_low = roots[0];
        result->T_critical = roots[0];

        /* Check stability: d(Q_gen - Q_rem)/dT at the root */
        double T = roots[0];
        double Qg, Qr;
        semonov_heat_generation(params, T, &Qg);
        semonov_heat_removal(params, T, &Qr);

        /* Approximate derivative */
        double Qg_plus, Qr_plus;
        semonov_heat_generation(params, T + 1.0, &Qg_plus);
        semonov_heat_removal(params, T + 1.0, &Qr_plus);
        double dQ_gen = Qg_plus - Qg;
        double dQ_rem = Qr_plus - Qr;

        if (dQ_gen > dQ_rem) {
            result->is_safe = 0;
        } else {
            result->is_safe = 1;
        }
        result->margin_of_safety = T - T_a;
        return 0;
    }

    if (n_roots == 2) {
        /* Tangent: critical condition exactly */
        result->T_steady_low = roots[0];
        result->T_critical = roots[1];
        result->is_safe = (roots[0] <= T_a) ? 0 : 1;
        result->margin_of_safety = result->T_critical - T_a;
        result->is_parametric_sensitive = 1;
        return 0;
    }

    /* Three steady states: low (stable), middle (unstable), high (stable) */
    result->T_steady_low = roots[0];
    result->T_critical = roots[1];
    result->T_steady_high = roots[2];
    result->is_safe = (T_a < result->T_critical) ? 1 : 0;
    result->margin_of_safety = result->T_critical - T_a;
    result->is_parametric_sensitive = (result->margin_of_safety < 20.0) ? 1 : 0;

    /* Compute Semenov number at T_a */
    double psi;
    int safe;
    NonIsothermalBatch nb_params;
    nb_params.arrhenius = params->arrhenius;
    nb_params.delta_H_rxn = params->delta_H_rxn;
    nb_params.C_A0 = params->C_A0;
    nb_params.V = params->V;
    nb_params.UA = params->UA;
    nb_params.order = params->order;
    nb_params.rho = params->rho;
    nb_params.Cp = params->Cp;

    if (semonov_stability_criterion(&nb_params, T_a, &psi, &safe) == 0) {
        result->psi = psi;
    }

    return 0;
}

/* ============================================================================
 * L2: Semenov Critical Condition (Tangent)
 * ============================================================================
 */

int semonov_critical_condition(const SemenovParams *params,
                                ThermalSafetyResult *result)
{
    if (params == NULL || result == NULL) return -1;

    memset(result, 0, sizeof(ThermalSafetyResult));

    double R = ARRHENIUS_R_GAS;
    double Ea = params->arrhenius.Ea;
    double A  = params->arrhenius.A;
    double V  = params->V;
    double UA = params->UA;
    double dH = -params->delta_H_rxn;
    double C_A0 = params->C_A0;
    double n  = params->order;

    if (Ea <= 0.0 || dH <= 0.0 || UA <= 0.0) {
        result->is_safe = 1;
        result->T_critical = INFINITY;
        return 0;
    }

    /* Critical condition:
     * Q_gen(T_crit) = Q_rem(T_crit)  and  dQ_gen/dT = dQ_rem/dT
     *
     * From tangency: (Ea/(R*T_crit^2)) * Q_gen(T_crit) = UA
     * And: Q_gen(T_crit) = UA*(T_crit - T_a)
     *
     * Substitute: (Ea/(R*T_crit^2)) * UA*(T_crit - T_a) = UA
     * => Ea*(T_crit - T_a) = R*T_crit^2
     * => R*T_crit^2 - Ea*T_crit + Ea*T_a = 0
     *
     * Solve quadratic: R*T^2 - Ea*T + Ea*T_a = 0 */

    double a = R;
    double b = -Ea;
    double c = Ea * params->T_ambient;
    double disc = b * b - 4.0 * a * c;

    if (disc < 0.0) {
        /* No real solution: runaway always or never */
        result->T_critical = INFINITY;
        result->is_safe = 1;
        return 0;
    }

    double sqrt_disc = sqrt(disc);
    double T1 = (-b + sqrt_disc) / (2.0 * a);
    double T2 = (-b - sqrt_disc) / (2.0 * a);

    /* Choose the physically meaningful root (higher than T_a) */
    double T_crit;
    if (T1 > params->T_ambient && T2 > params->T_ambient) {
        T_crit = (T1 < T2) ? T1 : T2;  /* Lower one is the ignition point */
    } else if (T1 > params->T_ambient) {
        T_crit = T1;
    } else {
        T_crit = T2;
    }

    if (T_crit <= params->T_ambient) {
        result->T_critical = INFINITY;
        result->is_safe = 0;  /* Ambient already above critical */
        return 0;
    }

    result->T_critical = T_crit;
    result->margin_of_safety = T_crit - params->T_ambient;
    result->is_safe = (result->margin_of_safety > 0.0) ? 1 : 0;
    result->n_steady_states = 1;

    /* Semenov number */
    double Ta = params->T_ambient;
    double exp_term = exp(-Ea / (R * Ta));
    double C_pow = (fabs(n) < 1e-10) ? 1.0 : pow(C_A0, n);
    result->psi = (Ea / (R * Ta * Ta)) * (V * dH * A * C_pow / UA) * exp_term;

    return 0;
}

/* ============================================================================
 * L5: Adiabatic Time-to-Maximum-Rate
 * ============================================================================
 */

int adiabatic_tmr_zero_order(const SemenovParams *params,
                              double T0, AdiabaticTMR *tmr)
{
    if (params == NULL || tmr == NULL) return -1;
    if (T0 <= 0.0) return -1;

    memset(tmr, 0, sizeof(AdiabaticTMR));

    double R = ARRHENIUS_R_GAS;
    double dH_mag = -params->delta_H_rxn;
    double rhoCp = params->rho * params->Cp;

    if (dH_mag <= 0.0 || rhoCp <= 0.0) {
        tmr->tmr_ad = INFINITY;
        tmr->TMR_class = 1.0;
        return 0;
    }

    /* Adiabatic temperature rise */
    tmr->delta_T_ad = dH_mag * params->C_A0 / rhoCp;
    tmr->T_final = T0 + tmr->delta_T_ad;

    /* Zero-order TMR_ad:
     * TMR_ad = (rho*Cp*R*T0^2) / (|delta_H| * Ea * k(T0) * C_A0^n) */
    double Ea = params->arrhenius.Ea;
    if (Ea <= 0.0) {
        tmr->tmr_ad = INFINITY;
        tmr->TMR_class = 1.0;
        return 0;
    }

    /* Rate constant at T0 */
    ArrheniusParams ap = params->arrhenius;
    RateConstant rc;
    if (arrhenius_rate_constant(&ap, T0, &rc) != 0) return -1;
    double k0 = rc.k;

    double C_pow;
    if (fabs(params->order) < 1e-10) {
        C_pow = 1.0;
    } else {
        C_pow = pow(params->C_A0, params->order);
    }

    double denominator = dH_mag * Ea * k0 * C_pow;

    if (denominator <= 0.0) {
        tmr->tmr_ad = INFINITY;
        tmr->TMR_class = 1.0;
    } else {
        tmr->tmr_ad = rhoCp * R * T0 * T0 / denominator;

        /* Criticality class */
        tmr->TMR_class = (double)stoessel_criticality_class(tmr->tmr_ad);
        if (tmr->TMR_class < 1.0) tmr->TMR_class = 1.0;
    }

    return 0;
}

int adiabatic_tmr_numerical(const SemenovParams *params,
                             double T0, double dt_max,
                             AdiabaticTMR *tmr)
{
    if (params == NULL || tmr == NULL) return -1;
    if (T0 <= 0.0 || dt_max <= 0.0) return -1;

    memset(tmr, 0, sizeof(AdiabaticTMR));

    double dH = -params->delta_H_rxn;
    double rhoCp = params->rho * params->Cp;
    double C_A0 = params->C_A0;
    double n = params->order;
    double Ea = params->arrhenius.Ea;

    if (dH <= 0.0 || rhoCp <= 0.0 || Ea <= 0.0) {
        tmr->tmr_ad = INFINITY;
        tmr->TMR_class = 1.0;
        return 0;
    }

    tmr->delta_T_ad = dH * C_A0 / rhoCp;
    tmr->T_final = T0 + tmr->delta_T_ad;

    /* Numerical integration of:
     * dX/dt = k(T)*(1-X)^n * C_A0^(n-1)
     * dT/dt = delta_T_ad * dX/dt
     * => dT/dX = delta_T_ad (linear coupling in adiabatic case) */

    double T = T0;
    double X = 0.0;
    double rate_max = 0.0;
    double t_at_rate_max = 0.0;
    double t = 0.0;

    /* Integrate until X ~ 0.999 or T reaches unreasonable value */
    int max_steps = 100000;
    for (int step = 0; step < max_steps; step++) {
        /* Rate constant at current T */
        ArrheniusParams ap = params->arrhenius;
        RateConstant rc;
        if (arrhenius_rate_constant(&ap, T, &rc) != 0) break;
        double k = rc.k;

        /* Rate: dX/dt = k * (1-X)^n * C_A0^(n-1) */
        double one_minus_X = 1.0 - X;
        if (one_minus_X <= 0.0) break;

        double rate;
        if (fabs(n) < 1e-10) {
            rate = k;
        } else {
            rate = k * pow(one_minus_X, n) * pow(C_A0, n - 1.0);
        }

        /* Track maximum rate */
        if (rate > rate_max) {
            rate_max = rate;
            t_at_rate_max = t;
        }

        /* Adaptive time step */
        double dt = (rate > 0.0) ? 0.01 / rate : dt_max;
        if (dt > dt_max) dt = dt_max;
        if (dt < 1e-10) dt = 1e-10;

        double dX = rate * dt;
        X += dX;
        T = T0 + tmr->delta_T_ad * X;  /* Adiabatic: T linear in X */
        t += dt;

        if (X >= 0.999) break;
        if (T > 2000.0) break;
    }

    tmr->tmr_ad = t_at_rate_max;
    tmr->TMR_class = (double)stoessel_criticality_class(tmr->tmr_ad);
    if (tmr->TMR_class < 1.0) tmr->TMR_class = 1.0;

    return 0;
}

/* ============================================================================
 * L5: Stoessel Criticality Classification
 * ============================================================================
 */

int stoessel_criticality_class(double tmr_ad)
{
    if (tmr_ad < 0.0) return -1;

    if (tmr_ad > 86400.0) return 1;       /* > 24 hours */
    if (tmr_ad > 28800.0) return 2;       /* 8-24 hours */
    if (tmr_ad > 3600.0) return 3;        /* 1-8 hours */
    if (tmr_ad > 60.0) return 4;          /* 1-60 minutes */
    return 5;                              /* < 1 minute */
}

int thermal_safety_T_D24(const SemenovParams *params,
                          double *T_D24_out)
{
    if (params == NULL || T_D24_out == NULL) return -1;

    double R = ARRHENIUS_R_GAS;
    double Ea = params->arrhenius.Ea;
    double A  = params->arrhenius.A;
    double dH = -params->delta_H_rxn;
    double rhoCp = params->rho * params->Cp;
    double C_A0 = params->C_A0;
    double n  = params->order;

    if (Ea <= 0.0 || dH <= 0.0 || rhoCp <= 0.0) {
        *T_D24_out = INFINITY;
        return 0;
    }

    /* T_D24 is the temperature at which TMR_ad = 24 hours = 86400 s.
     *
     * From zero-order TMR:
     * 86400 = rhoCp * R * T^2 / (dH * Ea * A * C_A0^n * exp(-Ea/(R*T)))
     *
     * Rearranging:
     * exp(-Ea/(R*T)) = rhoCp * R * T^2 / (86400 * dH * Ea * A * C_A0^n)
     *
     * Taking ln:
     * -Ea/(R*T) = ln(rhoCp*R*T^2) - ln(86400*dH*Ea*A*C_A0^n)
     *
     * This is transcendental. Solve by Newton iteration. */

    double C_pow;
    if (fabs(n) < 1e-10) C_pow = 1.0;
    else C_pow = pow(C_A0, n);

    double denom_const = 86400.0 * dH * Ea * A * C_pow;

    /* Initial guess: T ~ Ea / (R * 25) ~ 400-800 K */
    double T = Ea / (R * 25.0);
    if (T < 300.0) T = 300.0;

    for (int iter = 0; iter < 50; iter++) {
        double RT = R * T;
        double exp_term = exp(-Ea / RT);
        double f = rhoCp * R * T * T / denom_const - exp_term;

        /* Derivative */
        double dfdT = 2.0 * rhoCp * R * T / denom_const
                      - exp_term * Ea / (R * T * T);

        if (fabs(f) < 1e-10) break;
        if (fabs(dfdT) < 1e-30) break;

        double dT = -f / dfdT;
        T += dT;
        if (T <= 0.0) T = 300.0;
        if (fabs(dT) < 1e-6) break;
    }

    *T_D24_out = T;
    return 0;
}

/* ============================================================================
 * L6: Frank-Kamenetskii Theory
 * ============================================================================
 */

int fk_delta_parameter(const FK_Params *params, double *delta_out)
{
    if (params == NULL || delta_out == NULL) return -1;
    if (params->k_thermal <= 0.0 || params->half_thickness <= 0.0
        || params->T_surface <= 0.0) return -1;

    double R = ARRHENIUS_R_GAS;
    double Ea = params->arrhenius.Ea;
    double A  = params->arrhenius.A;
    double dH = -params->delta_H_rxn;
    double C_A0 = params->C_A0;
    double k_th = params->k_thermal;
    double r = params->half_thickness;
    double n = params->order;

    if (Ea <= 0.0 || dH <= 0.0) {
        *delta_out = 0.0;
        return 0;
    }

    double Ts = params->T_surface;
    double RTs = R * Ts;
    double exp_term;
    double exponent = Ea / RTs;
    if (exponent > 700.0) {
        exp_term = 0.0;
    } else {
        exp_term = exp(-exponent);
    }

    double C_pow;
    if (fabs(n) < 1e-10) C_pow = 1.0;
    else C_pow = pow(C_A0, n);

    /* delta = (dH * r^2 * A * C_A0^n * Ea) /
     *         (k_thermal * R * T_s^2) * exp(-Ea/(R*T_s)) */
    double num = dH * r * r * A * C_pow * Ea;
    double den = k_th * R * Ts * Ts;

    if (den <= 0.0) return -1;
    *delta_out = num / den * exp_term;

    return 0;
}

int fk_critical_dimension(const FK_Params *params, double *r_crit_out)
{
    if (params == NULL || r_crit_out == NULL) return -1;

    /* Critical delta values */
    static const double delta_crit[] = { 0.878, 2.000, 3.322 };
    /* Corresponding to: slab, cylinder, sphere */

    int g = params->geometry;
    if (g < 0 || g > 2) return -1;
    double d_crit = delta_crit[g];

    double R = ARRHENIUS_R_GAS;
    double Ea = params->arrhenius.Ea;
    double A  = params->arrhenius.A;
    double dH = -params->delta_H_rxn;
    double C_A0 = params->C_A0;
    double T_s = params->T_surface;
    double k_th = params->k_thermal;
    double n = params->order;

    if (Ea <= 0.0 || dH <= 0.0 || k_th <= 0.0 || T_s <= 0.0) {
        *r_crit_out = INFINITY;
        return 0;
    }

    double C_pow;
    if (fabs(n) < 1e-10) C_pow = 1.0;
    else C_pow = pow(C_A0, n);

    double RTs = R * T_s;
    double exp_term;
    double exponent = Ea / RTs;
    if (exponent > 700.0) {
        exp_term = 0.0;
    } else {
        exp_term = exp(-exponent);
    }

    double denominator = dH * A * C_pow * Ea * exp_term;
    if (denominator <= 0.0) {
        *r_crit_out = INFINITY;
        return 0;
    }

    /* r_crit = sqrt(delta_crit * k_th * R * T_s^2 / denominator) */
    *r_crit_out = sqrt(d_crit * k_th * R * T_s * T_s / denominator);

    return 0;
}

int fk_critical_temperature(const FK_Params *params,
                             double *T_crit_out)
{
    if (params == NULL || T_crit_out == NULL) return -1;

    static const double delta_crit[] = { 0.878, 2.000, 3.322 };
    int g = params->geometry;
    if (g < 0 || g > 2) return -1;
    double d_crit = delta_crit[g];

    double R = ARRHENIUS_R_GAS;
    double Ea = params->arrhenius.Ea;
    double A  = params->arrhenius.A;
    double dH = -params->delta_H_rxn;
    double C_A0 = params->C_A0;
    double k_th = params->k_thermal;
    double r   = params->half_thickness;
    double n   = params->order;

    if (Ea <= 0.0 || dH <= 0.0 || k_th <= 0.0 || r <= 0.0) {
        *T_crit_out = INFINITY;
        return 0;
    }

    double C_pow;
    if (fabs(n) < 1e-10) C_pow = 1.0;
    else C_pow = pow(C_A0, n);

    double pre = dH * r * r * A * C_pow * Ea / (k_th * R);

    /* Solve: pre * (1/T^2) * exp(-Ea/(R*T)) = delta_crit
     * => f(T) = pre * exp(-Ea/(R*T)) - delta_crit * T^2 = 0 */

    double T = 400.0;  /* Initial guess */
    for (int iter = 0; iter < 100; iter++) {
        double RT = R * T;
        double exp_term;
        double exponent = Ea / RT;
        if (exponent > 700.0) {
            exp_term = 0.0;
        } else {
            exp_term = exp(-exponent);
        }

        double f = pre * exp_term - d_crit * T * T;

        /* Derivative:
         * pre * exp(-Ea/(R*T)) * Ea/(R*T^2) - 2 * delta_crit * T */
        double dfdT = pre * exp_term * Ea / (R * T * T) - 2.0 * d_crit * T;

        if (fabs(f) < 1e-8) break;
        if (fabs(dfdT) < 1e-30) break;

        double dT = -f / dfdT;
        T += dT;
        if (T <= 0.0) T = 300.0;
        if (fabs(dT) < 1e-6) break;
    }

    if (T <= 0.0) {
        *T_crit_out = INFINITY;
        return 0;
    }

    *T_crit_out = T;
    return 0;
}

/* ============================================================================
 * L7: Zurich Hazard Assessment
 * ============================================================================
 */

int thermal_safety_risk_assessment(const SemenovParams *params,
                                    double T_process,
                                    int *risk_level,
                                    double *delta_T_ad,
                                    double *TMR_at_process)
{
    if (params == NULL || risk_level == NULL) return -1;

    /* Compute adiabatic temperature rise (severity) */
    double dH = -params->delta_H_rxn;
    double rhoCp = params->rho * params->Cp;
    double dT_ad = (rhoCp > 0.0) ? dH * params->C_A0 / rhoCp : 0.0;
    if (delta_T_ad) *delta_T_ad = dT_ad;

    /* Compute TMR at process temperature */
    AdiabaticTMR tmr;
    if (adiabatic_tmr_zero_order(params, T_process, &tmr) != 0) {
        if (TMR_at_process) *TMR_at_process = INFINITY;
        *risk_level = 0;
        return 0;
    }

    if (TMR_at_process) *TMR_at_process = tmr.tmr_ad;

    /* Risk matrix: Severity (dT_ad) vs Probability (TMR class) */
    int severity;
    if (dT_ad < 50.0)        severity = 0;  /* Low */
    else if (dT_ad < 200.0)  severity = 1;  /* Medium */
    else                     severity = 2;  /* High */

    int probability;
    int tmr_class = stoessel_criticality_class(tmr.tmr_ad);
    if (tmr_class <= 1)      probability = 0;  /* Low */
    else if (tmr_class <= 2) probability = 1;  /* Medium */
    else if (tmr_class <= 3) probability = 2;  /* High */
    else                     probability = 3;  /* Extreme */

    /* Risk = max(severity, probability) simplified */
    int risk = (severity > probability) ? severity : probability;

    /* Adjust for operating margin from T_D24 */
    double T_D24;
    if (thermal_safety_T_D24(params, &T_D24) == 0 &&
        T_process > T_D24) {
        risk++;  /* Operating above T_D24 increases risk */
    }

    if (risk > 3) risk = 3;
    *risk_level = risk;

    return 0;
}
