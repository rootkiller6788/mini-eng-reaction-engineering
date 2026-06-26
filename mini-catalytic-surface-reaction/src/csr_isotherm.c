/**
 * csr_isotherm.c — Adsorption Isotherm Implementations
 *
 * Implements: Langmuir, BET, Freundlich, Temkin, Sips isotherms,
 * linear fitting methods, isosteric heat, equilibrium constants.
 */

#include "csr_isotherm.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Langmuir Isotherm ─────────────────────────────────────────────── */

double csr_langmuir_coverage(double K_eq, double P)
{
    if (K_eq <= 0.0 || P < 0.0) return 0.0;
    double KP = K_eq * P;
    if (KP > 1e15) return 1.0;
    return KP / (1.0 + KP);
}

/* ── Dissociative Langmuir ─────────────────────────────────────────── */

double csr_langmuir_dissociative_coverage(double K_eq, double P)
{
    if (K_eq <= 0.0 || P < 0.0) return 0.0;
    double sqrt_KP = sqrt(K_eq * P);
    if (sqrt_KP > 1e15) return 1.0;
    return sqrt_KP / (1.0 + sqrt_KP);
}

/* ── Competitive Langmuir ──────────────────────────────────────────── */

double csr_langmuir_competitive(const csr_langmuir_competitive_params_t *params,
                                int i)
{
    if (!params || !params->K_eq_Pa1 || !params->P_Pa) return 0.0;
    if (i < 0 || i >= params->n_species) return 0.0;

    double sum_KP = 0.0;
    for (int j = 0; j < params->n_species; j++) {
        sum_KP += params->K_eq_Pa1[j] * params->P_Pa[j];
    }

    double denominator = 1.0 + sum_KP;
    if (denominator <= 0.0) return 0.0;

    double numerator = params->K_eq_Pa1[i] * params->P_Pa[i];
    double theta = numerator / denominator;

    if (theta < 0.0) theta = 0.0;
    if (theta > 1.0) theta = 1.0;
    return theta;
}

double csr_langmuir_competitive_vacant(const csr_langmuir_competitive_params_t *params)
{
    if (!params || !params->K_eq_Pa1 || !params->P_Pa) return 1.0;

    double sum_KP = 0.0;
    for (int j = 0; j < params->n_species; j++) {
        sum_KP += params->K_eq_Pa1[j] * params->P_Pa[j];
    }

    return 1.0 / (1.0 + sum_KP);
}

/* ── BET Isotherm ──────────────────────────────────────────────────── */

double csr_bet_volume(const csr_bet_params_t *params, double P_Pa)
{
    if (!params || params->P0_Pa <= 0.0 || params->V_mono_cm3_per_g <= 0.0) {
        return 0.0;
    }

    double P_rel = P_Pa / params->P0_Pa;

    /* BET is only valid for 0.05 < P_rel < 0.35; clamp */
    if (P_rel <= 0.0) return 0.0;
    if (P_rel >= 1.0) {
        /* Return a large finite value instead of infinity */
        return params->V_mono_cm3_per_g * 100.0;
    }

    double C = params->C;
    if (C <= 0.0) C = 1.0;

    double numerator = C * P_rel;
    double denominator = (1.0 - P_rel) * (1.0 - P_rel + C * P_rel);

    if (denominator <= 0.0) return 0.0;

    return params->V_mono_cm3_per_g * numerator / denominator;
}

/* ── BET Surface Area ──────────────────────────────────────────────── */

double csr_bet_surface_area(double V_mono_cm3_per_g, double cross_section_m2)
{
    /*
     * S_BET = (V_mono / V_molar) * NA * A_cross
     * V_molar = 22414 cm³/mol at STP
     */
    if (V_mono_cm3_per_g <= 0.0 || cross_section_m2 <= 0.0) return 0.0;

    const double V_molar_STP = 22414.0; /* cm³/mol at STP */
    double moles_per_g = V_mono_cm3_per_g / V_molar_STP;
    double molecules_per_g = moles_per_g * CSR_NA;

    return molecules_per_g * cross_section_m2;
}

/* ── Freundlich Isotherm ───────────────────────────────────────────── */

double csr_freundlich_loading(const csr_freundlich_params_t *params,
                              double P_Pa)
{
    if (!params || P_Pa <= 0.0) return 0.0;
    if (params->n <= 0.0) return 0.0;

    /* q = K_F * P^(1/n) */
    return params->K_F * pow(P_Pa, 1.0 / params->n);
}

/* ── Temkin Isotherm ───────────────────────────────────────────────── */

double csr_temkin_coverage(const csr_temkin_params_t *params,
                           double P_Pa,
                           double T_K)
{
    if (!params || P_Pa <= 0.0 || T_K <= 0.0) return 0.0;
    if (params->delta_Q_kJ_per_mol <= 0.0) return 0.0;

    /*
     * θ = (RT/ΔQ) * ln(K₀ * P)
     */
    double delta_Q_J_per_mol = params->delta_Q_kJ_per_mol * 1000.0;
    double RT = CSR_R * T_K;
    double K0P = params->K0_Pa1 * P_Pa;

    if (K0P <= 0.0) return 0.0;

    double theta = (RT / delta_Q_J_per_mol) * log(K0P);

    if (theta < 0.0) theta = 0.0;
    if (theta > 1.0) theta = 1.0;
    return theta;
}

/* ── Sips Isotherm ─────────────────────────────────────────────────── */

double csr_sips_loading(const csr_sips_params_t *params, double P_Pa)
{
    if (!params || P_Pa < 0.0) return 0.0;
    if (params->q_mono_mol_per_g <= 0.0) return 0.0;

    /*
     * q = q_mono * (K*P)^n / (1 + (K*P)^n)
     */
    double KP = params->K_Pa1 * P_Pa;
    if (KP <= 0.0) return 0.0;

    double KPn = pow(KP, params->n);
    double denominator = 1.0 + KPn;

    if (denominator <= 0.0) return params->q_mono_mol_per_g;

    return params->q_mono_mol_per_g * KPn / denominator;
}

/* ── Equilibrium Constant ──────────────────────────────────────────── */

double csr_equilibrium_constant(double K0_Pa1,
                                double delta_H_kJ_per_mol,
                                double T_K)
{
    /*
     * K(T) = K₀ * exp(-ΔH/(RT))
     * Uses van't Hoff relation with constant ΔH.
     */
    if (K0_Pa1 <= 0.0 || T_K <= 0.0) return 0.0;

    double delta_H_J_per_mol = delta_H_kJ_per_mol * 1000.0;
    double exponent = -delta_H_J_per_mol / (CSR_R * T_K);

    if (exponent > 700.0) return K0_Pa1 * exp(700.0);
    if (exponent < -700.0) return 0.0;

    return K0_Pa1 * exp(exponent);
}

/* ── Langmuir Linear Fit ───────────────────────────────────────────── */

void csr_langmuir_linear_fit(const double *P_Pa,
                             const double *V_cm3pg,
                             int n,
                             double *V_mono_out,
                             double *K_out,
                             double *R2_out)
{
    /*
     * Linearized Langmuir: P/V = 1/(K*V_mono) + P/V_mono
     * y = P/V, x = P
     * slope = 1/V_mono
     * intercept = 1/(K*V_mono)
     * V_mono = 1/slope, K = slope/intercept
     */

    if (!P_Pa || !V_cm3pg || n < 2 || !V_mono_out || !K_out || !R2_out) {
        if (V_mono_out) *V_mono_out = 0.0;
        if (K_out) *K_out = 0.0;
        if (R2_out) *R2_out = -1.0;
        return;
    }

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0, sum_y2 = 0.0;
    int count = 0;

    for (int i = 0; i < n; i++) {
        if (P_Pa[i] <= 0.0 || V_cm3pg[i] <= 0.0) continue;
        double x = P_Pa[i];
        double y = P_Pa[i] / V_cm3pg[i];
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_x2 += x * x;
        sum_y2 += y * y;
        count++;
    }

    if (count < 2) {
        *V_mono_out = 0.0;
        *K_out = 0.0;
        *R2_out = -1.0;
        return;
    }

    double denom = count * sum_x2 - sum_x * sum_x;
    if (fabs(denom) < 1e-30) {
        *V_mono_out = 0.0;
        *K_out = 0.0;
        *R2_out = -1.0;
        return;
    }

    double slope = (count * sum_xy - sum_x * sum_y) / denom;
    double intercept = (sum_y - slope * sum_x) / count;

    if (fabs(slope) < 1e-30) {
        *V_mono_out = 0.0;
        *K_out = 0.0;
        *R2_out = -1.0;
        return;
    }

    *V_mono_out = 1.0 / slope;
    *K_out = slope / intercept;

    /* Compute R² */
    double y_mean = sum_y / count;
    double ss_res = 0.0, ss_tot = 0.0;
    for (int i = 0; i < n; i++) {
        if (P_Pa[i] <= 0.0 || V_cm3pg[i] <= 0.0) continue;
        double x = P_Pa[i];
        double y = P_Pa[i] / V_cm3pg[i];
        double y_pred = slope * x + intercept;
        ss_res += (y - y_pred) * (y - y_pred);
        ss_tot += (y - y_mean) * (y - y_mean);
    }
    *R2_out = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 0.0;
}

/* ── BET Linear Fit ────────────────────────────────────────────────── */

void csr_bet_linear_fit(const double *P_rel,
                        const double *V_cm3pg,
                        int n,
                        double *V_mono_out,
                        double *C_out,
                        double *R2_out)
{
    /*
     * BET linear form: (P_rel) / (V*(1-P_rel)) = 1/(V_mono*C) + (C-1)/(V_mono*C) * P_rel
     * y = P_rel/(V*(1-P_rel))
     * x = P_rel
     * intercept = 1/(V_mono*C)
     * slope = (C-1)/(V_mono*C)
     *
     * Then: C = slope/intercept + 1
     *       V_mono = 1/(intercept * C)
     */

    if (!P_rel || !V_cm3pg || n < 2 || !V_mono_out || !C_out || !R2_out) {
        if (V_mono_out) *V_mono_out = 0.0;
        if (C_out) *C_out = 0.0;
        if (R2_out) *R2_out = -1.0;
        return;
    }

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0, sum_y2 = 0.0;
    int count = 0;

    for (int i = 0; i < n; i++) {
        /* Only use data in valid BET range: 0.05 < P_rel < 0.35 */
        if (P_rel[i] <= 0.05 || P_rel[i] >= 0.35) continue;
        if (V_cm3pg[i] <= 0.0) continue;
        if (P_rel[i] >= 1.0) continue;

        double x = P_rel[i];
        double y = P_rel[i] / (V_cm3pg[i] * (1.0 - P_rel[i]));

        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_x2 += x * x;
        sum_y2 += y * y;
        count++;
    }

    if (count < 2) {
        *V_mono_out = 0.0;
        *C_out = 0.0;
        *R2_out = -1.0;
        return;
    }

    double denom = count * sum_x2 - sum_x * sum_x;
    if (fabs(denom) < 1e-30) {
        *V_mono_out = 0.0;
        *C_out = 0.0;
        *R2_out = -1.0;
        return;
    }

    double slope = (count * sum_xy - sum_x * sum_y) / denom;
    double intercept = (sum_y - slope * sum_x) / count;

    if (fabs(intercept) < 1e-30 || fabs(slope + intercept) < 1e-30) {
        *V_mono_out = 0.0;
        *C_out = 0.0;
        *R2_out = -1.0;
        return;
    }

    double C = slope / intercept + 1.0;
    double V_mono = 1.0 / (intercept * C);

    *C_out = C;
    *V_mono_out = V_mono;

    /* R² */
    double y_mean = sum_y / count;
    double ss_res = 0.0, ss_tot = 0.0;
    for (int i = 0; i < n; i++) {
        if (P_rel[i] <= 0.05 || P_rel[i] >= 0.35) continue;
        if (V_cm3pg[i] <= 0.0) continue;
        if (P_rel[i] >= 1.0) continue;
        double x = P_rel[i];
        double y = P_rel[i] / (V_cm3pg[i] * (1.0 - P_rel[i]));
        double y_pred = slope * x + intercept;
        ss_res += (y - y_pred) * (y - y_pred);
        ss_tot += (y - y_mean) * (y - y_mean);
    }
    *R2_out = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 0.0;
}

/* ── Isosteric Heat ────────────────────────────────────────────────── */

double csr_isosteric_heat(double P1_Pa, double P2_Pa,
                          double T1_K, double T2_K)
{
    /*
     * q_st = R * (ln(P2) - ln(P1)) / (1/T1 - 1/T2)
     *
     * At constant coverage, the Clausius-Clapeyron relation
     * gives the isosteric heat of adsorption.
     */
    if (P1_Pa <= 0.0 || P2_Pa <= 0.0 || T1_K <= 0.0 || T2_K <= 0.0) return 0.0;
    if (fabs(T1_K - T2_K) < 1e-6) return 0.0;

    double inv_dT = 1.0 / T1_K - 1.0 / T2_K;
    if (fabs(inv_dT) < 1e-12) return 0.0;

    double q_st_J_per_mol = CSR_R * (log(P2_Pa) - log(P1_Pa)) / inv_dT;
    return q_st_J_per_mol / 1000.0; /* kJ/mol, positive for exothermic */
}

/* ── Langmuir Equilibrium Adsorption Kinetics ──────────────────────── */

/**
 * csr_langmuir_kinetic_approach — Time-dependent Langmuir adsorption
 *
 * L4: θ(t) = θ_eq * (1 - exp(-(k_ads*P + k_des)*t))
 *
 * For an initially clean surface (θ(0)=0) exposed to gas at pressure P.
 */
double csr_langmuir_kinetic_approach(double k_ads_Pa1s1,
                                     double k_des_s1,
                                     double pressure_Pa,
                                     double time_s)
{
    if (time_s < 0.0) time_s = 0.0;
    if (k_ads_Pa1s1 <= 0.0 || k_des_s1 <= 0.0) return 0.0;

    double K_eq = k_ads_Pa1s1 / k_des_s1;
    double theta_eq = csr_langmuir_coverage(K_eq, pressure_Pa);
    double rate_constant = k_ads_Pa1s1 * pressure_Pa + k_des_s1;

    double exponential = exp(-rate_constant * time_s);
    return theta_eq * (1.0 - exponential);
}

/* ── Henry's Law Limit ─────────────────────────────────────────────── */

/**
 * csr_henry_law_coverage — Henry's law (low-pressure) limit
 *
 * L2 Concept: At very low pressures, θ ≈ K*P (linear regime).
 * This is the Henry's law limit of the Langmuir isotherm.
 *
 * Valid for K*P << 1 (θ < 0.1).
 */
double csr_henry_law_coverage(double K_eq, double P)
{
    if (K_eq <= 0.0 || P < 0.0) return 0.0;
    double theta = K_eq * P;
    if (theta > 1.0) theta = 1.0;
    return theta;
}

/* ── Dubinin-Radushkevich Isotherm ─────────────────────────────────── */

/**
 * csr_dubinin_radushkevich — DR isotherm for microporous materials
 *
 * L5 Method: Used for microporous adsorbents (zeolites, activated carbon).
 * V = V₀ * exp(-B * (RT*ln(P₀/P))²)
 *
 * @param V0_cm3pg      micropore volume (cm³/g)
 * @param B_mol2pJ2     DR constant (mol²/J²), related to pore size
 * @param P_Pa          pressure (Pa)
 * @param P0_Pa         saturation pressure (Pa)
 * @param T_K           temperature (K)
 * @return              adsorbed volume (cm³/g)
 */
double csr_dubinin_radushkevich(double V0_cm3pg,
                                double B_mol2pJ2,
                                double P_Pa,
                                double P0_Pa,
                                double T_K)
{
    if (V0_cm3pg <= 0.0 || B_mol2pJ2 <= 0.0 || P_Pa <= 0.0 || P0_Pa <= 0.0 || T_K <= 0.0) {
        return 0.0;
    }
    if (P_Pa >= P0_Pa) return V0_cm3pg;

    double RT = CSR_R * T_K;
    double ln_term = log(P0_Pa / P_Pa);
    double exponent = -B_mol2pJ2 * (RT * ln_term) * (RT * ln_term);

    if (exponent < -700.0) return 0.0;
    return V0_cm3pg * exp(exponent);
}
