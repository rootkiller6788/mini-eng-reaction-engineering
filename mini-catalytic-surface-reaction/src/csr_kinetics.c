/**
 * csr_kinetics.c — Catalytic Reaction Kinetics Implementations
 *
 * Implements: LH, ER, MvK mechanisms, rate laws, apparent kinetics,
 * RDS identification, MASI approximation.
 */

#include "csr_kinetics.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Helper: Temperature-Dependent Equilibrium Constants ───────────── */

static double K_A_of_T(const csr_lh_params_t *params, double T_K)
{
    return csr_equilibrium_constant(params->K_A_Pa1,
                                    params->delta_H_A_kJ_per_mol, T_K);
}

static double K_B_of_T(const csr_lh_params_t *params, double T_K)
{
    return csr_equilibrium_constant(params->K_B_Pa1,
                                    params->delta_H_B_kJ_per_mol, T_K);
}

/* ── Langmuir-Hinshelwood: Competitive Adsorption ──────────────────── */

double csr_lh_rate_competitive(const csr_lh_params_t *params,
                               double P_A_Pa,
                               double P_B_Pa,
                               double T_K,
                               const double *P_inhibitors,
                               const double *K_inhibitors,
                               int n_inhibitors)
{
    if (!params || T_K <= 0.0) return 0.0;
    if (P_A_Pa < 0.0) P_A_Pa = 0.0;
    if (P_B_Pa < 0.0) P_B_Pa = 0.0;

    double k_s = csr_arrhenius_rate(params->k_surface_s1,
                                    params->Ea_surface_kJ_per_mol, T_K);
    double KA = K_A_of_T(params, T_K);
    double KB = K_B_of_T(params, T_K);

    /* Denominator: 1 + K_A*P_A + K_B*P_B + Σ K_i*P_i */
    double denom = 1.0;
    if (params->is_dissociative_A) {
        denom += sqrt(KA * P_A_Pa);
    } else {
        denom += KA * P_A_Pa;
    }
    if (params->is_dissociative_B) {
        denom += sqrt(KB * P_B_Pa);
    } else {
        denom += KB * P_B_Pa;
    }

    for (int i = 0; i < n_inhibitors; i++) {
        if (P_inhibitors && K_inhibitors) {
            denom += K_inhibitors[i] * P_inhibitors[i];
        }
    }

    if (denom <= 0.0) return 0.0;

    /* Numerator: k_s * K_A*P_A * K_B*P_B */
    double num = k_s * KA * P_A_Pa * KB * P_B_Pa;

    if (params->is_dissociative_A) {
        num = k_s * sqrt(KA * P_A_Pa) * KB * P_B_Pa;
    }
    if (params->is_dissociative_B) {
        num = k_s * KA * P_A_Pa * sqrt(KB * P_B_Pa);
    }
    if (params->is_dissociative_A && params->is_dissociative_B) {
        num = k_s * sqrt(KA * P_A_Pa) * sqrt(KB * P_B_Pa);
    }

    double rate = num / (denom * denom);
    if (rate < 0.0) rate = 0.0;

    return rate;
}

/* ── Langmuir-Hinshelwood: Dual Site ───────────────────────────────── */

double csr_lh_rate_dual_site(const csr_lh_dual_site_params_t *params,
                             double P_A_Pa,
                             double P_B_Pa,
                             double T_K)
{
    if (!params || T_K <= 0.0) return 0.0;
    if (P_A_Pa < 0.0) P_A_Pa = 0.0;
    if (P_B_Pa < 0.0) P_B_Pa = 0.0;

    double k_s = csr_arrhenius_rate(params->k_surface_s1,
                                    params->Ea_surface_kJ_per_mol, T_K);

    double denom = (1.0 + params->K_A_Pa1 * P_A_Pa)
                 * (1.0 + params->K_B_Pa1 * P_B_Pa);

    if (denom <= 0.0) return 0.0;

    double rate = k_s * params->K_A_Pa1 * P_A_Pa
                       * params->K_B_Pa1 * P_B_Pa / denom;

    if (rate < 0.0) rate = 0.0;
    return rate;
}

/* ── Langmuir-Hinshelwood: Dissociative ────────────────────────────── */

double csr_lh_rate_dissociative(const csr_lh_params_t *params,
                                double P_A_Pa,
                                double P_B_Pa,
                                double T_K)
{
    if (!params || T_K <= 0.0) return 0.0;
    if (P_A_Pa < 0.0) P_A_Pa = 0.0;
    if (P_B_Pa < 0.0) P_B_Pa = 0.0;

    double k_s = csr_arrhenius_rate(params->k_surface_s1,
                                    params->Ea_surface_kJ_per_mol, T_K);
    double KA = K_A_of_T(params, T_K);
    double KB = K_B_of_T(params, T_K);

    double denom = 1.0 + sqrt(KA * P_A_Pa) + KB * P_B_Pa;

    if (denom <= 0.0) return 0.0;

    double rate = k_s * sqrt(KA * P_A_Pa) * KB * P_B_Pa / (denom * denom);

    if (rate < 0.0) rate = 0.0;
    return rate;
}

/* ── Eley-Rideal Rate ──────────────────────────────────────────────── */

double csr_er_rate(const csr_er_params_t *params,
                   double P_A_Pa,
                   double P_B_Pa,
                   double T_K)
{
    if (!params || T_K <= 0.0) return 0.0;
    if (P_A_Pa < 0.0) P_A_Pa = 0.0;
    if (P_B_Pa < 0.0) P_B_Pa = 0.0;

    double k_er = csr_arrhenius_rate(params->k_er_s1,
                                     params->Ea_er_kJ_per_mol, T_K);
    double KA = csr_equilibrium_constant(params->K_A_Pa1,
                                         params->delta_H_A_kJ_per_mol, T_K);

    double denom = 1.0 + KA * P_A_Pa;
    if (denom <= 0.0) return 0.0;

    double rate = k_er * KA * P_A_Pa * P_B_Pa / denom;

    if (rate < 0.0) rate = 0.0;
    return rate;
}

/* ── Mars-van Krevelen Rate ────────────────────────────────────────── */

double csr_mvk_rate(const csr_mvk_params_t *params,
                    double P_RH_Pa,
                    double P_O2_Pa,
                    double T_K)
{
    if (!params || T_K <= 0.0) return 0.0;
    if (P_RH_Pa < 0.0) P_RH_Pa = 0.0;
    if (P_O2_Pa < 0.0) P_O2_Pa = 0.0;

    double k_red = csr_arrhenius_rate(params->k_red_s1,
                                      params->Ea_red_kJ_per_mol, T_K);
    double k_ox = csr_arrhenius_rate(params->k_ox_Pa1s1,
                                     params->Ea_ox_kJ_per_mol, T_K);

    double denom = k_red * P_RH_Pa + params->alpha * k_ox * P_O2_Pa;

    if (denom <= 1e-30) return 0.0;

    double rate = k_red * P_RH_Pa * k_ox * P_O2_Pa / denom;

    if (rate < 0.0) rate = 0.0;
    return rate;
}

/* ── Apparent (Power-Law) Rate ─────────────────────────────────────── */

double csr_apparent_rate(const csr_apparent_params_t *params,
                         double P_A_Pa,
                         double P_B_Pa,
                         double P_C_Pa,
                         double T_K)
{
    if (!params || T_K <= 0.0) return 0.0;
    if (P_A_Pa < 0.0) P_A_Pa = 0.0;
    if (P_B_Pa < 0.0) P_B_Pa = 0.0;
    if (P_C_Pa < 0.0) P_C_Pa = 0.0;

    double k_app = csr_arrhenius_rate(params->A_app,
                                      params->Ea_app_kJ_per_mol, T_K);

    double rate = k_app;
    if (params->order_A != 0.0) {
        rate *= pow(P_A_Pa, params->order_A);
    }
    if (params->order_B != 0.0) {
        rate *= pow(P_B_Pa, params->order_B);
    }
    if (params->order_C != 0.0) {
        rate *= pow(P_C_Pa, params->order_C);
    }

    if (rate < 0.0) rate = 0.0;
    return rate;
}

/* ── Apparent Activation Energy from LH ────────────────────────────── */

double csr_apparent_activation_energy(const csr_lh_params_t *params,
                                      double T_K,
                                      double P_A_Pa,
                                      double P_B_Pa)
{
    if (!params || T_K <= 0.0) return 0.0;

    /*
     * Ea_app = Ea_true + ΔH_A + ΔH_B - 2*(θ_A*ΔH_A + θ_B*ΔH_B)
     *
     * Where θ_A = K_A*P_A/(1+K_A*P_A+K_B*P_B)
     *       θ_B = K_B*P_B/(1+K_A*P_A+K_B*P_B)
     */

    double KA = K_A_of_T(params, T_K);
    double KB = K_B_of_T(params, T_K);

    double denom = 1.0 + KA * P_A_Pa + KB * P_B_Pa;
    if (denom <= 0.0) return params->Ea_surface_kJ_per_mol;

    double theta_A = KA * P_A_Pa / denom;
    double theta_B = KB * P_B_Pa / denom;

    double Ea_app = params->Ea_surface_kJ_per_mol
                  + params->delta_H_A_kJ_per_mol
                  + params->delta_H_B_kJ_per_mol
                  - 2.0 * (theta_A * params->delta_H_A_kJ_per_mol
                         + theta_B * params->delta_H_B_kJ_per_mol);

    return Ea_app;
}

/* ── RDS Identification ────────────────────────────────────────────── */

void csr_rds_identification(const double *rates,
                            double base_rate,
                            const double *perturbations,
                            int n_steps,
                            double *X_RC_out)
{
    if (!rates || !perturbations || !X_RC_out || n_steps <= 0) return;
    if (base_rate <= 0.0) {
        for (int i = 0; i < n_steps; i++) X_RC_out[i] = 0.0;
        return;
    }

    /*
     * X_RC,i = (k_i/r) * (∂r/∂k_i) ≈ (Δr/r) / (Δk_i/k_i)
     *
     * For each step i:
     *   X_RC,i = (rates[i] - base_rate) / base_rate / perturbations[i]
     */
    for (int i = 0; i < n_steps; i++) {
        if (fabs(perturbations[i]) < 1e-12) {
            X_RC_out[i] = 0.0;
            continue;
        }
        double dr_r = (rates[i] - base_rate) / base_rate;
        X_RC_out[i] = dr_r / perturbations[i];
    }
}

/* ── MASI Approximation ────────────────────────────────────────────── */

void csr_masi_approximation(const double *coverages,
                            int n_species,
                            int *masi_index_out,
                            double *masi_theta_out)
{
    if (!coverages || n_species <= 0) {
        if (masi_index_out) *masi_index_out = -1;
        if (masi_theta_out) *masi_theta_out = 0.0;
        return;
    }

    int max_idx = 0;
    double max_theta = coverages[0];

    for (int i = 1; i < n_species; i++) {
        if (coverages[i] > max_theta) {
            max_theta = coverages[i];
            max_idx = i;
        }
    }

    if (masi_index_out) *masi_index_out = max_idx;
    if (masi_theta_out) *masi_theta_out = max_theta;
}

/* ── LH Rate with Product Inhibition ───────────────────────────────── */

/**
 * csr_lh_rate_product_inhibition — LH rate with product adsorption
 *
 * r = k_s · K_A·P_A · K_B·P_B / (1 + K_A·P_A + K_B·P_B + K_C·P_C)²
 *
 * Product C competes for adsorption sites, reducing the rate.
 * This is commonly observed in hydrogenation and oxidation reactions.
 */
double csr_lh_rate_product_inhibition(const csr_lh_params_t *params,
                                      double P_A_Pa,
                                      double P_B_Pa,
                                      double P_C_Pa,
                                      double K_C_Pa1,
                                      double T_K)
{
    if (!params || T_K <= 0.0) return 0.0;

    double k_s = csr_arrhenius_rate(params->k_surface_s1,
                                    params->Ea_surface_kJ_per_mol, T_K);
    double KA = K_A_of_T(params, T_K);
    double KB = K_B_of_T(params, T_K);

    double denom = 1.0 + KA * P_A_Pa + KB * P_B_Pa + K_C_Pa1 * P_C_Pa;
    if (denom <= 0.0) return 0.0;

    double rate = k_s * KA * P_A_Pa * KB * P_B_Pa / (denom * denom);
    if (rate < 0.0) rate = 0.0;
    return rate;
}

/* ── Hougen-Watson Rate Expression ─────────────────────────────────── */

/**
 * csr_hougen_watson_rate — General Hougen-Watson rate expression
 *
 * L5 Method: Hougen-Watson formalism generalizes LH kinetics:
 *
 * r = (kinetic factor) * (driving force) / (adsorption term)^n
 *
 * kinetic factor = k_s * K_A * K_B * ...
 * driving force = P_A * P_B - P_C * P_D / K_eq
 * adsorption term = 1 + Σ K_i * P_i
 */
double csr_hougen_watson_rate(double k_s,
                              const double *K_ads,
                              const double *P_partial,
                              const double *stoich_reactants,
                              const double *stoich_products,
                              int n_reactants,
                              int n_products,
                              int n_adsorbing_species,
                              double K_eq,
                              double n_adsorption_exponent)
{
    if (n_reactants <= 0 || n_adsorbing_species <= 0) return 0.0;

    /* Kinetic factor */
    double kinetic_factor = k_s;
    for (int i = 0; i < n_adsorbing_species; i++) {
        kinetic_factor *= K_ads[i];
    }

    /* Driving force (forward only approximation) */
    double driving_force = 1.0;
    for (int i = 0; i < n_reactants; i++) {
        driving_force *= pow(P_partial[i], stoich_reactants[i]);
    }

    /* Adsorption term */
    double adsorption_term = 1.0;
    for (int i = 0; i < n_adsorbing_species; i++) {
        adsorption_term += K_ads[i] * P_partial[i];
    }

    if (adsorption_term <= 0.0) return 0.0;

    double rate = kinetic_factor * driving_force
                / pow(adsorption_term, n_adsorption_exponent);

    /* Reverse reaction correction */
    if (K_eq > 0.0 && n_products > 0) {
        double reverse_driving = 1.0;
        int product_offset = n_reactants;
        for (int i = 0; i < n_products; i++) {
            reverse_driving *= pow(P_partial[product_offset + i],
                                   stoich_products[i]);
        }
        rate *= (1.0 - reverse_driving / (driving_force * K_eq));
    }

    if (rate < 0.0) rate = 0.0;
    return rate;
}

/* ── Kinetic Isotope Effect for Surface Reactions ──────────────────── */

/**
 * csr_kinetic_isotope_effect — KIE from zero-point energy difference
 *
 * L8: k_H/k_D = exp((ΔZPE_H - ΔZPE_D)/(k_B*T))
 *
 * Zero-point energy difference arises from different reduced masses
 * in the transition state. For C-H vs C-D bond cleavage:
 * k_H/k_D ≈ 2-7 at room temperature (primary KIE).
 */
double csr_kinetic_isotope_effect(double ZPE_H_eV,
                                  double ZPE_D_eV,
                                  double T_K)
{
    if (T_K <= 0.0) return 1.0;
    double delta_ZPE_J = (ZPE_H_eV - ZPE_D_eV) * 1.602176634e-19;
    return exp(delta_ZPE_J / (CSR_KB * T_K));
}
