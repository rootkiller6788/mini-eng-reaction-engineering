/**
 * @file rate_integration.c
 * @brief Integrated Rate Laws and Batch Reactor Design
 *
 * Implements analytical integration of rate laws for orders 0, 1, 2, n,
 * time-to-conversion calculations for batch reactor sizing, and
 * non-isothermal batch reactor simulation with Arrhenius-coupled
 * energy balance (the foundation of thermal safety analysis).
 *
 * The coupling between concentration and temperature through the
 * Arrhenius equation introduces nonlinearity that can lead to
 * thermal runaway when the Semenov criterion is exceeded.
 *
 * Reference: Levenspiel, Chemical Reaction Engineering, 3rd Ed, Ch. 3-5
 *            Smith, Chemical Engineering Kinetics, 3rd Ed, Ch. 2
 *            Semenov, N.N. (1928) Z. Phys. Chem. 48:571
 */

#include "rate_integration.h"
#include "arrhenius.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_LN2
#define M_LN2 0.69314718055994530942
#endif

#ifndef M_E
#define M_E 2.71828182845904523536
#endif

/* ============================================================================
 * L2: Integrated Rate Laws
 * ============================================================================
 */

int batch_integrate_zero_order(double C_A0, double k, double t,
                                BatchSolution *sol)
{
    if (sol == NULL) return -1;
    if (C_A0 <= 0.0 || k < 0.0 || t < 0.0) return -1;

    memset(sol, 0, sizeof(BatchSolution));
    sol->t = t;
    sol->k = k;
    sol->C_A0 = C_A0;
    sol->order = 0.0;
    sol->analytic = 1;

    /* C_A = C_A0 - k*t, must be >= 0 */
    double C_A = C_A0 - k * t;
    if (C_A < 0.0) {
        sol->C_A = 0.0;
        sol->X = 1.0;
    } else {
        sol->C_A = C_A;
        sol->X = (C_A0 > 0.0) ? (C_A0 - C_A) / C_A0 : 0.0;
    }

    return 0;
}

int batch_integrate_first_order(double C_A0, double k, double t,
                                 BatchSolution *sol)
{
    if (sol == NULL) return -1;
    if (C_A0 <= 0.0 || k <= 0.0 || t < 0.0) return -1;

    memset(sol, 0, sizeof(BatchSolution));
    sol->t = t;
    sol->k = k;
    sol->C_A0 = C_A0;
    sol->order = 1.0;
    sol->analytic = 1;

    /* C_A = C_A0 * exp(-k*t) */
    double arg = -k * t;
    if (arg < -700.0) {
        sol->C_A = 0.0;
        sol->X = 1.0;
    } else {
        sol->C_A = C_A0 * exp(arg);
        sol->X = 1.0 - exp(arg);
    }

    return 0;
}

int batch_integrate_second_order(double C_A0, double k, double t,
                                  int stoichiometric_factor,
                                  BatchSolution *sol)
{
    if (sol == NULL) return -1;
    if (C_A0 <= 0.0 || k <= 0.0 || t < 0.0) return -1;
    if (stoichiometric_factor != 1 && stoichiometric_factor != 2) return -1;

    memset(sol, 0, sizeof(BatchSolution));
    sol->t = t;
    sol->k = k;
    sol->C_A0 = C_A0;
    sol->order = 2.0;
    sol->analytic = 1;

    /* 1/C_A - 1/C_A0 = 2k*t (for 2A) or k*t (for A+B eq init)
     * So: 1/C_A = 1/C_A0 + eff_k * t
     * where eff_k = 2k for 2A or k for A+B */
    double eff_k = (stoichiometric_factor == 2) ? 2.0 * k : k;
    double inv_C_A = 1.0 / C_A0 + eff_k * t;
    sol->C_A = 1.0 / inv_C_A;
    sol->X = 1.0 - sol->C_A / C_A0;

    return 0;
}

int batch_integrate_nth_order(double C_A0, double k, double n, double t,
                               BatchSolution *sol)
{
    if (sol == NULL) return -1;
    if (C_A0 <= 0.0 || k <= 0.0 || t < 0.0) return -1;
    if (n < 0.0) return -1;

    /* Use special cases for common integer orders */
    if (fabs(n - 0.0) < 1e-10)
        return batch_integrate_zero_order(C_A0, k, t, sol);
    if (fabs(n - 1.0) < 1e-10)
        return batch_integrate_first_order(C_A0, k, t, sol);
    if (fabs(n - 2.0) < 1e-10)
        return batch_integrate_second_order(C_A0, k, t, 1, sol);

    memset(sol, 0, sizeof(BatchSolution));
    sol->t = t;
    sol->k = k;
    sol->C_A0 = C_A0;
    sol->order = n;
    sol->analytic = 1;

    /* C_A^(1-n) = C_A0^(1-n) - k*(1-n)*t for k = k (our convention)
     * Actually: C_A^(1-n) - C_A0^(1-n) = (n-1)*k*t
     *    => C_A^(1-n) = C_A0^(1-n) - (1-n)*k*t  
     *
     * Wait, let me be careful. The rate is dC_A/dt = -k*C_A^n
     *   dC_A / C_A^n = -k dt
     *   Integrate: [C_A^(1-n) / (1-n)] from C_A0 to C_A = -k*t
     *   => C_A^(1-n)/(1-n) - C_A0^(1-n)/(1-n) = -k*t
     *   => C_A0^(1-n) - C_A^(1-n) = (1-n)*(-k*t) ... let me redo
     *   
     * dC_A/C_A^n = -k dt
     * Integral C_A0 to C_A of C_A^(-n) dC_A = -k*t
     * [C_A^(1-n)/(1-n)]_{C_A0}^{C_A} = -k*t
     * C_A^(1-n)/(1-n) - C_A0^(1-n)/(1-n) = -k*t
     * C_A^(1-n) - C_A0^(1-n) = -k*t*(1-n)
     * C_A^(1-n) = C_A0^(1-n) - k*t*(1-n)
     *           = C_A0^(1-n) - k*(1-n)*t
     *
     * So: C_A = [C_A0^(1-n) - k*(1-n)*t]^(1/(1-n)) */

    double C_A0_pow = pow(C_A0, 1.0 - n);
    double rhs = C_A0_pow - k * (1.0 - n) * t;

    if (rhs <= 0.0) {
        sol->C_A = 0.0;
        sol->X = 1.0;
    } else {
        sol->C_A = pow(rhs, 1.0 / (1.0 - n));
        sol->X = 1.0 - sol->C_A / C_A0;
    }

    return 0;
}

/* ============================================================================
 * L3: Time-to-Conversion and Reactor Sizing
 * ============================================================================
 */

int batch_time_to_conversion(double C_A0, double k, double n,
                              double X, double *t_out)
{
    if (t_out == NULL) return -1;
    if (C_A0 <= 0.0 || k <= 0.0) return -1;
    if (X <= 0.0 || X >= 1.0) return -1;

    if (fabs(n - 1.0) < 1e-10) {
        /* First-order: t = -ln(1-X)/k */
        *t_out = -log(1.0 - X) / k;
        return 0;
    }

    if (fabs(n) < 1e-10) {
        /* Zero-order: t = C_A0*X/k */
        *t_out = C_A0 * X / k;
        return 0;
    }

    if (fabs(n - 2.0) < 1e-10) {
        /* Second-order (A+B with equal initial): t = X/(k*C_A0*(1-X)) */
        *t_out = X / (k * C_A0 * (1.0 - X));
        return 0;
    }

    /* General nth-order (n != 1):
     * t = [(1-X)^(1-n) - 1] / [k*(n-1)*C_A0^(n-1)] */
    double num = pow(1.0 - X, 1.0 - n) - 1.0;
    double den = k * (n - 1.0) * pow(C_A0, n - 1.0);

    if (fabs(den) < 1e-30) return -1;
    *t_out = num / den;
    return 0;
}

int batch_reactor_volume(double annual_production, double C_A0,
                          double X, double t_reaction, double t_downtime,
                          double operating_hours_per_year,
                          double *volume_out)
{
    if (volume_out == NULL) return -1;
    if (annual_production <= 0.0 || C_A0 <= 0.0) return -1;
    if (X <= 0.0 || X > 1.0) return -1;
    if (t_reaction < 0.0 || t_downtime < 0.0) return -1;
    if (operating_hours_per_year <= 0.0) return -1;

    /* Total batch time */
    double t_batch = t_reaction + t_downtime;

    /* Number of batches per year */
    double operating_seconds = operating_hours_per_year * 3600.0;
    double batches_per_year = operating_seconds / t_batch;

    /* Production per batch [mol] */
    double mol_per_batch = annual_production / batches_per_year;

    /* Volume: V = (mol_per_batch) / (C_A0 * X) */
    *volume_out = mol_per_batch / (C_A0 * X);
    return 0;
}

/* ============================================================================
 * L5: Non-isothermal Batch Reactor (Semenov Coupling)
 * ============================================================================
 */

int nonisothermal_batch_step(const NonIsothermalBatch *params,
                              const NonIsothermalPoint *current,
                              double dt, NonIsothermalPoint *next)
{
    if (params == NULL || current == NULL || next == NULL) return -1;
    if (dt <= 0.0) return -1;

    double C_A = current->C_A;
    double T   = current->T;

    /* Rate constant at current T: k = A * exp(-Ea/(R*T)) */
    double k_T;
    {
        ArrheniusParams ap;
        ap.A = params->arrhenius.A;
        ap.Ea = params->arrhenius.Ea;
        ap.has_modified = params->arrhenius.has_modified;
        ap.m = params->arrhenius.m;
        RateConstant rc;
        if (arrhenius_rate_constant(&ap, T, &rc) != 0) return -1;
        k_T = rc.k;
    }

    /* Reaction rate: r_A = k(T) * C_A^n */
    double n = params->order;
    double r_A;
    if (C_A <= 0.0) {
        r_A = 0.0;
    } else if (fabs(n) < 1e-10) {
        r_A = k_T;
    } else {
        r_A = k_T * pow(C_A, n);
    }

    /* Concentration update: dC_A/dt = -r_A */
    double dC_A = -r_A * dt;
    double C_A_next = C_A + dC_A;
    if (C_A_next < 0.0) C_A_next = 0.0;

    /* Heat generation: Q_gen = (-delta_H_rxn) * r_A * V */
    double Q_gen = (-params->delta_H_rxn) * r_A * params->V;

    /* Heat removal: Q_rem = UA * (T - T_j) */
    double Q_rem = params->UA * (T - params->T_jacket);

    /* Energy balance: rho*Cp*V * dT/dt = Q_gen - Q_rem */
    double heat_capacity = params->rho * params->Cp * params->V;
    double dT = (Q_gen - Q_rem) / heat_capacity * dt;
    double T_next = T + dT;

    /* Fill output */
    next->t = current->t + dt;
    next->C_A = C_A_next;
    next->T = T_next;
    next->X = (params->C_A0 > 0.0) ? 1.0 - C_A_next / params->C_A0 : 0.0;
    next->k = k_T;
    next->Q_gen = Q_gen;
    next->Q_rem = Q_rem;

    /* Check for thermal runaway (temperature exceeding safe limits) */
    if (T_next > 1000.0) return -1;

    return 0;
}

int nonisothermal_batch_simulate(const NonIsothermalBatch *params,
                                  double t_max, double dt,
                                  double X_target, double T_critical,
                                  NonIsothermalPoint *states,
                                  size_t max_states, size_t *n_steps)
{
    if (params == NULL || states == NULL || n_steps == NULL) return -1;
    if (t_max <= 0.0 || dt <= 0.0 || max_states == 0) return -1;

    /* Initial state */
    NonIsothermalPoint current;
    current.t = 0.0;
    current.C_A = params->C_A0;
    current.T = params->T0;
    current.X = 0.0;
    current.k = 0.0;
    current.Q_gen = 0.0;
    current.Q_rem = 0.0;

    /* Compute initial rate constant */
    {
        ArrheniusParams ap;
        ap.A = params->arrhenius.A;
        ap.Ea = params->arrhenius.Ea;
        ap.has_modified = params->arrhenius.has_modified;
        ap.m = params->arrhenius.m;
        RateConstant rc;
        if (arrhenius_rate_constant(&ap, params->T0, &rc) == 0) {
            current.k = rc.k;
        }
    }

    states[0] = current;
    size_t step = 0;

    while (step < max_states - 1 && current.t < t_max) {
        NonIsothermalPoint next;
        if (nonisothermal_batch_step(params, &current, dt, &next) != 0) {
            /* Thermal runaway or error */
            *n_steps = step + 1;
            return -1;
        }

        step++;
        states[step] = next;
        current = next;

        /* Check conversion target */
        if (current.X >= X_target) {
            *n_steps = step + 1;
            return 0;
        }

        /* Check temperature safety */
        if (current.T >= T_critical) {
            *n_steps = step + 1;
            return -1;
        }
    }

    *n_steps = step + 1;
    return (current.X >= X_target) ? 0 : 1;
}

/* ============================================================================
 * L5: Semenov Critical Temperature (Transcendental Solution)
 * ============================================================================
 */

int semonov_critical_temperature(const NonIsothermalBatch *params,
                                  double T_ambient,
                                  double *T_crit_out, int *n_iter)
{
    if (params == NULL || T_crit_out == NULL) return -1;

    double R = ARRHENIUS_R_GAS;
    double A = params->arrhenius.A;
    double Ea = params->arrhenius.Ea;
    double C_A0 = params->C_A0;
    double V = params->V;
    double UA = params->UA;
    double dH = -params->delta_H_rxn;  /* magnitude of exotherm */

    if (dH <= 0.0 || Ea <= 0.0 || UA <= 0.0 || A <= 0.0) {
        /* No exotherm: no runaway possible */
        *T_crit_out = INFINITY;
        if (n_iter) *n_iter = 0;
        return 0;
    }

    /* Solve: Ea/(R*T^2) * V*dH*A*C_A0^n*exp(-Ea/(R*T)) = UA
     *
     * Rearrange to: f(T) = (V*dH*A*C_A0^n/UA) * (Ea/(R*T^2)) * exp(-Ea/(R*T)) - 1 = 0
     *
     * Newton iteration starting near T_ambient */

    double T = T_ambient * 1.1;  /* Start slightly above ambient */
    if (T < 300.0) T = 300.0;

    double pre = V * dH * A * pow(C_A0, params->order) / UA;

    int iter = 0;
    int max_iter = 100;

    for (iter = 0; iter < max_iter; iter++) {
        double RT = R * T;
        double exp_term = exp(-Ea / RT);
        double f = pre * (Ea / (R * T * T)) * exp_term - 1.0;

        /* Derivative: df/dT = pre * Ea/(R*T^2) * exp(-Ea/(R*T)) * 
         *   [ -2/T + Ea/(R*T^2) ] */
        double dfdT = pre * Ea / (R * T * T) * exp_term
                      * (-2.0 / T + Ea / (R * T * T));

        if (fabs(f) < 1e-8) break;

        if (fabs(dfdT) < 1e-30) {
            /* No well-defined critical T */
            break;
        }

        double dT = -f / dfdT;
        T += dT;
        if (T <= 0.0) T = T_ambient * 0.5;
        if (fabs(dT) < 1e-8) break;
    }

    *T_crit_out = T;
    if (n_iter) *n_iter = iter;
    return (iter < max_iter) ? 0 : -1;
}

int semonov_stability_criterion(const NonIsothermalBatch *params,
                                 double T_ambient,
                                 double *psi, int *is_safe)
{
    if (params == NULL || psi == NULL || is_safe == NULL) return -1;

    double R = ARRHENIUS_R_GAS;
    double A = params->arrhenius.A;
    double Ea = params->arrhenius.Ea;
    double C_A0 = params->C_A0;
    double V = params->V;
    double UA = params->UA;
    double dH = -params->delta_H_rxn;

    if (Ea <= 0.0 || dH <= 0.0 || UA <= 0.0) {
        *psi = 0.0;
        *is_safe = 1;
        return 0;
    }

    /* Semenov number:
     * psi = (Ea/(R*T_a^2)) * (V*dH*A*C_A0^n/UA) * exp(-Ea/(R*T_a)) */
    double Ta_sq = T_ambient * T_ambient;
    double exp_term = exp(-Ea / (R * T_ambient));
    *psi = (Ea / (R * Ta_sq)) * (V * dH * A * pow(C_A0, params->order) / UA)
           * exp_term;

    /* Critical Semenov number: psi_crit = 1/e */
    double psi_crit = 1.0 / M_E;
    *is_safe = (*psi < psi_crit) ? 1 : 0;

    return 0;
}

/* ============================================================================
 * L6: Temperature-Programmed Reaction
 * ============================================================================ */

int batch_temperature_programmed(double C_A0,
                                  const ArrheniusParams *arrhenius,
                                  double n, double T0, double beta,
                                  double t_max, size_t n_steps,
                                  double *t_out, double *C_out,
                                  double *T_out)
{
    if (arrhenius == NULL) return -1;
    if (C_A0 <= 0.0 || T0 <= 0.0 || t_max <= 0.0 || n_steps == 0) return -1;

    double dt = t_max / (double)n_steps;
    double C_A = C_A0;
    double T = T0;

    for (size_t i = 0; i < n_steps; i++) {
        double t_i = (double)i * dt;

        /* Rate constant at current T */
        RateConstant rc;
        if (arrhenius_rate_constant(arrhenius, T, &rc) != 0) {
            if (t_out) t_out[i] = t_i;
            if (C_out) C_out[i] = C_A;
            if (T_out) T_out[i] = T;
            return -1;
        }

        /* Rate law: r = k * C_A^n */
        double r_A;
        if (fabs(n) < 1e-10) {
            r_A = rc.k;
        } else if (C_A <= 0.0) {
            r_A = 0.0;
        } else {
            r_A = rc.k * pow(C_A, n);
        }

        /* Euler step for concentration */
        C_A -= r_A * dt;
        if (C_A < 0.0) C_A = 0.0;

        /* Temperature ramp */
        T = T0 + beta * (t_i + dt);

        if (t_out) t_out[i] = t_i;
        if (C_out) C_out[i] = C_A;
        if (T_out) T_out[i] = T;
    }

    return 0;
}
