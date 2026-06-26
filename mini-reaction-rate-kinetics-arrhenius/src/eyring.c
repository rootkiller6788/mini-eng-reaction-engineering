/**
 * @file eyring.c
 * @brief Transition State Theory (Eyring Equation) Implementation
 *
 * Implements the Eyring equation and its relationship to the
 * Arrhenius equation, providing molecular-level interpretation
 * of kinetic parameters:
 *   - Rate constant from activation parameters
 *   - Gibbs, enthalpy, and entropy of activation
 *   - Conversion between Eyring and Arrhenius parameters
 *   - Tunneling corrections (Wigner)
 *   - Kinetic isotope effects from zero-point energy
 *   - Temperature-dependent activation parameters (DeltaCp)
 *   - Kramers theory in the high-friction limit
 *
 * Reference: Eyring, H. (1935) J. Chem. Phys. 3:107
 *            Laidler & King (1983) J. Phys. Chem. 87:2657
 *            Truhlar et al. (1996) J. Phys. Chem. 100:12771
 */

#include "eyring.h"
#include "arrhenius.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

#ifndef M_E
#define M_E 2.71828182845904523536
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L1 Helper: Physical Constants
 * ============================================================================
 */

/* Planck constant [J*s] */
#define EYRING_H_VAL ARRHENIUS_H_PLANCK
/* Boltzmann constant [J/K] */
#define EYRING_KB ARRHENIUS_KB
/* Gas constant [J/(mol*K)] */
#define EYRING_R ARRHENIUS_R_GAS

/* ============================================================================
 * L2: Eyring Rate Constant
 * ============================================================================
 */

int eyring_rate_constant(const EyringParams *params, double T,
                          RateConstant *result)
{
    if (params == NULL || result == NULL) return -1;
    if (T <= 0.0) return -1;
    if (params->delta_H_ddag < 0.0) {
        /* Enthalpy of activation should generally be positive,
         * but some barrierless reactions may have near-zero values. */
    }

    /* k = kappa * (k_B*T/h) * exp(DeltaS_ddag/R) * exp(-DeltaH_ddag/(R*T))
     *
     * For solution-phase bimolecular reactions, multiply by
     * (RT/p0)^(1-molec) or 1/c0 for solution standard state correction */

    double k_B_T_over_h = EYRING_KB * T / EYRING_H_VAL;

    /* Entropy contribution */
    double delta_S_R = params->delta_S_ddag / EYRING_R;
    double exp_dS;
    if (delta_S_R > 700.0) {
        exp_dS = INFINITY;
    } else if (delta_S_R < -700.0) {
        exp_dS = 0.0;
    } else {
        exp_dS = exp(delta_S_R);
    }

    /* Enthalpy contribution */
    double delta_H_RT = params->delta_H_ddag / (EYRING_R * T);
    double exp_dH;
    if (delta_H_RT > 700.0) {
        exp_dH = 0.0;
    } else {
        exp_dH = exp(-delta_H_RT);
    }

    /* Standard-state correction factor */
    double std_correction = 1.0;
    if (params->molecularity == 2) {
        /* Bimolecular: add (RT/p0) for gas phase, or (1/c0) for solution
         * We assume solution phase for typical chemical kinetics;
         * for gas phase, the user should adjust.
         * Solution standard state: divide by c0 = 1 mol/dm^3 = 1000 mol/m^3
         * Actually, the correction factor for bimolecular in solution is:
         * k_bimolecular = (k_B*T/h) * K_ddag * (1/c0)
         * where c0 = 1 mol/dm^3.
         * In the current formulation, we embed this in the rate equation.
         * For gas phase, factor = RT/p0. */
        /* Default: solution phase correction */
        std_correction = 1.0 / EYRING_C0;
    }

    double kappa = (params->kappa > 0.0) ? params->kappa : 1.0;

    result->k = kappa * k_B_T_over_h * exp_dS * exp_dH * std_correction;
    result->ln_k = log(result->k);
    result->T = T;
    result->T_inv = 1.0 / T;

    return 0;
}

/* ============================================================================
 * L2: Gibbs Energy of Activation
 * ============================================================================
 */

double eyring_delta_G(const EyringParams *params, double T)
{
    if (params == NULL || T <= 0.0) return -1.0;
    return params->delta_H_ddag - T * params->delta_S_ddag;
}

/* ============================================================================
 * L2: Eyring-Arrhenius Conversion
 * ============================================================================
 */

int eyring_to_arrhenius(const EyringParams *params, double T,
                         int phase, EyringToArrhenius *result)
{
    if (params == NULL || result == NULL) return -1;
    if (T <= 0.0) return -1;

    double R = EYRING_R;
    double k_B = EYRING_KB;
    double h = EYRING_H_VAL;
    int molec = params->molecularity;

    /* Transition state theory gives:
     *
     * Unimolecular (gas):
     *   k = kappa * (k_B*T/h) * exp(DeltaS_ddag/R) * exp(-DeltaH_ddag/(R*T))
     * Arrhenius: k = A * exp(-Ea/(R*T))
     *
     * Taking d(ln k)/d(1/T):
     *   Ea = DeltaH_ddag + RT (unimolecular gas)
     *   Ea = DeltaH_ddag + 2RT (bimolecular gas)
     *   Ea = DeltaH_ddag + RT (bimolecular solution)
     *
     * And:
     *   A = kappa * e^m * (k_B*T/h) * exp(DeltaS_ddag/R) * std_factor
     *
     * where m = 1 for unimolecular, 2 for bimolecular gas, 1 for bimol soln. */

    double Ea_TST, extra_RT;
    if (molec == 1) {
        extra_RT = R * T;
    } else if (molec == 2) {
        if (phase == 0) {
            extra_RT = 2.0 * R * T;  /* gas phase */
        } else {
            extra_RT = R * T;        /* solution phase */
        }
    } else {
        extra_RT = R * T;
    }

    Ea_TST = params->delta_H_ddag + extra_RT;

    /* Pre-exponential: A = kappa * e^m * (k_B*T/h) * exp(DeltaS_ddag/R) * std_fac */
    double exp_m = (molec == 2 && phase == 0) ? 2.71828 * 2.71828 : 2.71828;
    /* Actually: e^1 for unimolecular, e^2 for bimolecular gas, e^1 for bimol soln */
    if (molec == 1) {
        exp_m = M_E;
    } else if (molec == 2) {
        exp_m = (phase == 0) ? M_E * M_E : M_E;
    } else {
        exp_m = M_E;
    }

    double k_B_T_over_h = k_B * T / h;
    double std_factor = 1.0;
    if (molec == 2 && phase == 0) {
        /* Gas-phase bimolecular: RT/p0 */
        std_factor = R * T / EYRING_P0;
    } else if (molec == 2 && phase == 1) {
        /* Solution-phase bimolecular: 1/c0 */
        std_factor = 1.0 / EYRING_C0;
    }

    double delta_S_R = params->delta_S_ddag / R;
    double A_TST;
    if (delta_S_R > 700.0) {
        A_TST = INFINITY;
    } else if (delta_S_R < -700.0) {
        A_TST = 0.0;
    } else {
        A_TST = params->kappa * exp_m * k_B_T_over_h
                * exp(delta_S_R) * std_factor;
    }

    result->A_TST = A_TST;
    result->Ea_TST = Ea_TST;

    /* Compare with experimental Arrhenius A:
     * The user should supply this for comparison. */
    result->A_ratio = 0.0;  /* Not computed without experimental A */

    return 0;
}

int arrhenius_to_eyring(const ArrheniusParams *arrhenius, double T,
                         int molecularity, int phase,
                         EyringParams *params)
{
    if (arrhenius == NULL || params == NULL) return -1;
    if (T <= 0.0) return -1;
    if (molecularity < 1 || molecularity > 3) return -1;

    double R = EYRING_R;
    double k_B = EYRING_KB;
    double h = EYRING_H_VAL;
    double A = arrhenius->A;
    double Ea = arrhenius->Ea;

    /* Reverse conversion from Arrhenius to Eyring:
     * Ea = DeltaH_ddag + extra_RT
     * => DeltaH_ddag = Ea - extra_RT
     *
     * A = kappa * e^m * (k_B*T/h) * exp(DeltaS_ddag/R) * std_factor
     * => DeltaS_ddag = R * ln[A / (kappa * e^m * k_B*T/h * std_factor)] */

    double extra_RT;
    double exp_m;

    if (molecularity == 1) {
        extra_RT = R * T;
        exp_m = M_E;
    } else if (molecularity == 2) {
        if (phase == 0) {
            extra_RT = 2.0 * R * T;
            exp_m = M_E * M_E;
        } else {
            extra_RT = R * T;
            exp_m = M_E;
        }
    } else {
        extra_RT = R * T;
        exp_m = M_E;
    }

    double delta_H_ddag = Ea - extra_RT;

    /* Standard state factor */
    double std_factor = 1.0;
    if (molecularity == 2 && phase == 0) {
        std_factor = R * T / EYRING_P0;
    } else if (molecularity == 2 && phase == 1) {
        std_factor = 1.0 / EYRING_C0;
    }

    double k_B_T_over_h = k_B * T / h;
    double denominator = exp_m * k_B_T_over_h * std_factor;
    double delta_S_ddag;

    if (denominator <= 0.0) {
        delta_S_ddag = 0.0;
    } else {
        delta_S_ddag = R * log(A / denominator);
    }

    params->delta_H_ddag = delta_H_ddag;
    params->delta_S_ddag = delta_S_ddag;
    params->delta_G_ddag = delta_H_ddag - T * delta_S_ddag;
    params->kappa = 1.0;
    params->molecularity = molecularity;
    params->T_ref = T;

    return 0;
}

/* ============================================================================
 * L4: Equilibrium Constant for Transition State Formation
 * ============================================================================
 */

int eyring_equilibrium_constant(double k, double T, int molecularity,
                                 int phase, double *K_ddag_out)
{
    if (K_ddag_out == NULL) return -1;
    if (k <= 0.0 || T <= 0.0) return -1;

    double k_B_T_over_h = EYRING_KB * T / EYRING_H_VAL;
    if (k_B_T_over_h <= 0.0) return -1;

    /* K_ddag = k / (k_B*T/h) for unimolecular
     * K_ddag = k / (k_B*T/h * std_factor) for bimolecular */
    double denominator = k_B_T_over_h;

    if (molecularity == 2) {
        if (phase == 0) {
            denominator *= EYRING_R * T / EYRING_P0;
        } else {
            denominator *= 1.0 / EYRING_C0;
        }
    }

    *K_ddag_out = k / denominator;
    return 0;
}

/* ============================================================================
 * L4: Wigner Tunneling Correction
 * ============================================================================
 */

int eyring_wigner_tunneling(double nu_ddag_dash, double T, double *gamma)
{
    if (gamma == NULL) return -1;
    if (nu_ddag_dash < 0.0 || T <= 0.0) return -1;

    if (nu_ddag_dash == 0.0) {
        *gamma = 1.0;
        return 0;
    }

    /* Convert imaginary frequency from cm^-1 to s^-1:
     * nu (s^-1) = nu (cm^-1) * c * 100
     * where c = 2.99792458e10 cm/s */
    double c_cm_s = 2.99792458e10;
    double omega = nu_ddag_dash * c_cm_s * 2.0 * M_PI;
    /* Actually, the imaginary frequency is usually given as |nu_ddag| in cm^-1.
     * The barrier curvature: omega_b = 2*pi*c*|nu_ddag| */

    /* Wigner correction:
     * Gamma(T) = 1 + (1/24) * (h*|omega_b|/(k_B*T))^2 */
    double u = EYRING_H_VAL * omega / (EYRING_KB * T);
    *gamma = 1.0 + (1.0 / 24.0) * u * u;

    return 0;
}

/* ============================================================================
 * L4: Kinetic Isotope Effect from ZPE
 * ============================================================================
 */

int eyring_kie_zero_point(double nu_light, double nu_heavy,
                           double T, double *kie)
{
    if (kie == NULL) return -1;
    if (nu_light < 0.0 || nu_heavy < 0.0 || T <= 0.0) return -1;

    /* Zero-point energy difference:
     * Delta_ZPE = (1/2)*h*c*(nu_light - nu_heavy)
     *
     * KIE = exp(Delta_ZPE/(k_B*T))
     *
     * Where nu are in cm^-1, c is speed of light in cm/s,
     * h is Planck constant in J*s, k_B is Boltzmann constant in J/K */

    double h = EYRING_H_VAL;
    double k_B = EYRING_KB;
    double c = 2.99792458e10;  /* cm/s */

    /* ZPE = (1/2) * h * nu * c
     * nu in cm^-1 converted to Hz: nu_Hz = nu * c */
    double zpe_light = 0.5 * h * nu_light * c;
    double zpe_heavy = 0.5 * h * nu_heavy * c;
    double delta_zpe = zpe_light - zpe_heavy;

    /* KIE for bond breaking: the lighter isotope has higher ZPE,
     * so the barrier is effectively lower.
     * k_light/k_heavy = exp(delta_zpe/(k_B*T)) */
    double exponent = delta_zpe / (k_B * T);

    if (exponent > 700.0) {
        *kie = INFINITY;
    } else if (exponent < -700.0) {
        *kie = 0.0;
    } else {
        *kie = exp(exponent);
    }

    return 0;
}

/* ============================================================================
 * L8: Temperature-Dependent Activation Parameters (DeltaCp)
 * ============================================================================
 */

int eyring_with_delta_Cp(const EyringParams *params,
                          double DeltaCp_ddag, double T0,
                          double T, RateConstant *result)
{
    if (params == NULL || result == NULL) return -1;
    if (T0 <= 0.0 || T <= 0.0) return -1;

    /* DeltaH_ddag(T) = DeltaH_ddag(T0) + DeltaCp_ddag * (T - T0)
     * DeltaS_ddag(T) = DeltaS_ddag(T0) + DeltaCp_ddag * ln(T/T0)
     *
     * Then plug into Eyring equation:
     * k(T) = kappa * (k_B*T/h) * exp(DeltaS(T)/R) * exp(-DeltaH(T)/(R*T)) */

    double dH_T0 = params->delta_H_ddag;
    double dS_T0 = params->delta_S_ddag;

    double dH_T = dH_T0 + DeltaCp_ddag * (T - T0);
    double dS_T = dS_T0 + DeltaCp_ddag * log(T / T0);

    /* Reconstruct EyringParams at T */
    EyringParams ep_T = *params;
    ep_T.delta_H_ddag = dH_T;
    ep_T.delta_S_ddag = dS_T;

    return eyring_rate_constant(&ep_T, T, result);
}

/* ============================================================================
 * L8: Kramers Theory (High-Friction Limit)
 * ============================================================================
 */

int eyring_kramers_rate(const EyringParams *params, double T,
                         double omega_R, double omega_b,
                         double gamma, double *k_kramers)
{
    if (params == NULL || k_kramers == NULL) return -1;
    if (T <= 0.0 || omega_R <= 0.0 || omega_b <= 0.0 || gamma <= 0.0) return -1;

    /* Kramers rate in the high-friction (Smoluchowski) limit:
     * k = (omega_R * omega_b / (2*pi*gamma)) * exp(-DeltaG_ddag/(k_B*T))
     *
     * Note: uses molecular (not molar) quantities.
     * The barrier height DeltaG_ddag must be in J/molecule.
     *
     * For consistency with Eyring (molar), we convert:
     * k_Kramers = (omega_R*omega_b/(2*pi*gamma)) * exp(-DeltaG_ddag/(R*T))
     * Since DeltaG_ddag (molar) = N_A * DeltaG_ddag (molecular)
     * and R = N_A * k_B. */

    double delta_G_T = eyring_delta_G(params, T);
    if (delta_G_T < 0.0) delta_G_T = 0.0;

    double prefactor = omega_R * omega_b / (2.0 * M_PI * gamma);
    double exponent = delta_G_T / (EYRING_R * T);

    if (exponent > 700.0) {
        *k_kramers = 0.0;
    } else {
        *k_kramers = prefactor * exp(-exponent);
    }

    return 0;
}
