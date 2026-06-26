/**
 * csr_core.c — Core implementations for Catalytic Surface Reactions
 *
 * Implements: catalyst init, surface state, site balance, TOF,
 * impingement rate, Arrhenius, coverage estimation.
 */

#include "csr_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Catalyst Initialization ───────────────────────────────────────── */

void csr_catalyst_init(csr_catalyst_t *cat,
                       const char *name,
                       const char *active_phase,
                       const char *support,
                       double bet_area,
                       double site_density,
                       double dispersion)
{
    if (!cat) return;
    memset(cat, 0, sizeof(*cat));
    strncpy(cat->name, name ? name : "unnamed", 63);
    cat->name[63] = '\0';
    strncpy(cat->active_phase, active_phase ? active_phase : "Pt", 31);
    cat->active_phase[31] = '\0';
    strncpy(cat->support_material, support ? support : "Al2O3", 31);
    cat->support_material[31] = '\0';
    cat->bet_surface_area_m2pg = (bet_area > 0.0) ? bet_area : 100.0;
    cat->site_density_m2 = (site_density > 0.0) ? site_density : CSR_SITE_DENSITY_PT111;
    cat->metal_dispersion = (dispersion > 0.0 && dispersion <= 1.0) ? dispersion : 0.3;
    cat->pore_volume_cm3pg = 0.5;
    cat->mean_pore_diameter_nm = 10.0;
    cat->catalyst_mass_g = 1.0;
}

/* ── Surface State ─────────────────────────────────────────────────── */

void csr_surface_state_init(csr_surface_state_t *state, int n_species)
{
    if (!state || n_species <= 0) return;
    memset(state, 0, sizeof(*state));
    state->n_species = n_species;
    state->species = (csr_species_coverage_t *)calloc(
        (size_t)n_species, sizeof(csr_species_coverage_t));
    if (state->species) {
        state->vacant_fraction = 1.0;
    }
}

void csr_surface_state_free(csr_surface_state_t *state)
{
    if (!state) return;
    free(state->species);
    state->species = NULL;
    state->n_species = 0;
}

/* ── Site Balance ──────────────────────────────────────────────────── */

double csr_site_balance_check(const csr_surface_state_t *state)
{
    if (!state || !state->species) return 1.0;
    double sum = state->vacant_fraction;
    for (int i = 0; i < state->n_species; i++) {
        double theta = state->species[i].theta;
        if (theta < 0.0) theta = 0.0;
        if (theta > 1.0) theta = 1.0;
        sum += theta;
    }
    /* Return deviation from exactly 1.0 */
    return sum - 1.0;
}

/* ── Turnover Frequency ────────────────────────────────────────────── */

double csr_compute_tof(double rate_mol_per_s,
                       double site_density_m2,
                       double active_area_m2)
{
    if (site_density_m2 <= 0.0 || active_area_m2 <= 0.0) return 0.0;
    double total_sites = site_density_m2 * active_area_m2;
    if (total_sites <= 0.0) return 0.0;
    double molecules_per_s = rate_mol_per_s * CSR_NA;
    return molecules_per_s / total_sites;
}

/* ── Impingement Rate (Hertz-Knudsen) ──────────────────────────────── */

double csr_impingement_rate(double pressure_Pa,
                            double mass_kg,
                            double temperature_K)
{
    /* Z = P / sqrt(2 * pi * m * kB * T)  [molecules/(m²·s)] */
    if (pressure_Pa <= 0.0 || mass_kg <= 0.0 || temperature_K <= 0.0) {
        return 0.0;
    }
    const double two_pi = 2.0 * 3.14159265358979323846;
    double denominator = sqrt(two_pi * mass_kg * CSR_KB * temperature_K);
    if (denominator <= 0.0) return 0.0;
    return pressure_Pa / denominator;
}

/* ── Arrhenius Rate Constant ───────────────────────────────────────── */

double csr_arrhenius_rate(double A_prefactor,
                          double Ea_kJ_per_mol,
                          double temperature_K)
{
    /* k = A * exp(-Ea / (R*T)) */
    if (temperature_K <= 0.0 || A_prefactor <= 0.0) return 0.0;
    double Ea_J_per_mol = Ea_kJ_per_mol * 1000.0;
    double exponent = -Ea_J_per_mol / (CSR_R * temperature_K);
    /* Guard against underflow */
    if (exponent < -700.0) return 0.0;
    if (exponent > 700.0) return A_prefactor * exp(700.0);
    return A_prefactor * exp(exponent);
}

/* ── Arrhenius Linear Regression ───────────────────────────────────── */

double csr_arrhenius_ln_linear_fit(const double *T_K,
                                   const double *k_values,
                                   int n,
                                   double *A_out,
                                   double *Ea_out)
{
    /* ln(k) = ln(A) - (Ea/R)*(1/T) */
    /* y = a + b*x  where y = ln(k), x = 1/T */
    /* Ea = -b*R, ln(A) = a */

    if (!T_K || !k_values || n < 2 || !A_out || !Ea_out) {
        if (A_out) *A_out = 0.0;
        if (Ea_out) *Ea_out = 0.0;
        return -1.0;
    }

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0;
    double sum_x2 = 0.0, sum_y2 = 0.0;
    int valid_count = 0;

    for (int i = 0; i < n; i++) {
        if (T_K[i] <= 0.0 || k_values[i] <= 0.0) continue;
        double x = 1.0 / T_K[i];
        double y = log(k_values[i]);
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_x2 += x * x;
        sum_y2 += y * y;
        valid_count++;
    }

    if (valid_count < 2) {
        *A_out = 0.0;
        *Ea_out = 0.0;
        return -1.0;
    }

    double denom = valid_count * sum_x2 - sum_x * sum_x;
    if (fabs(denom) < 1e-30) {
        *A_out = 0.0;
        *Ea_out = 0.0;
        return -1.0;
    }

    double b = (valid_count * sum_xy - sum_x * sum_y) / denom;
    double a = (sum_y - b * sum_x) / valid_count;

    /* Compute R² */
    double y_mean = sum_y / valid_count;
    double ss_res = 0.0, ss_tot = 0.0;
    for (int i = 0; i < n; i++) {
        if (T_K[i] <= 0.0 || k_values[i] <= 0.0) continue;
        double x = 1.0 / T_K[i];
        double y = log(k_values[i]);
        double y_pred = a + b * x;
        ss_res += (y - y_pred) * (y - y_pred);
        ss_tot += (y - y_mean) * (y - y_mean);
    }

    double R2 = (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 0.0;

    *Ea_out = -b * CSR_R / 1000.0;  /* Convert J/mol to kJ/mol */
    *A_out = exp(a);

    return (R2 >= 0.0) ? R2 : 0.0;
}

/* ── Active Surface Area ───────────────────────────────────────────── */

double csr_surface_area_active(const csr_catalyst_t *cat)
{
    if (!cat) return 0.0;
    /* active_area = catalyst_mass * BET_area * metal_dispersion */
    return cat->catalyst_mass_g * cat->bet_surface_area_m2pg * cat->metal_dispersion;
}

/* ── Total Active Sites ────────────────────────────────────────────── */

double csr_total_active_sites(const csr_catalyst_t *cat)
{
    if (!cat) return 0.0;
    double area = csr_surface_area_active(cat);
    return area * cat->site_density_m2;
}

/* ── Coverage from Adsorption Energy ───────────────────────────────── */

double csr_coverage_from_adsorption_energy(double delta_H_ads_kJ_per_mol,
                                           double pressure_Pa,
                                           double temperature_K,
                                           double reference_pressure_Pa)
{
    /*
     * Langmuir isotherm using adsorption energy.
     * K_eq = (1/P_ref) * exp(-ΔH_ads/(RT))
     * θ = K_eq * P / (1 + K_eq * P)
     */

    if (temperature_K <= 0.0 || reference_pressure_Pa <= 0.0) return 0.0;
    if (pressure_Pa < 0.0) pressure_Pa = 0.0;

    double delta_H_J_per_mol = delta_H_ads_kJ_per_mol * 1000.0;
    /* For exothermic adsorption, ΔH < 0, so K increases as T decreases */
    double Keq = (1.0 / reference_pressure_Pa) * exp(-delta_H_J_per_mol / (CSR_R * temperature_K));

    /* Guard against overflow */
    if (Keq > 1e100) return 1.0;
    if (Keq < 1e-100) return 0.0;

    double theta = Keq * pressure_Pa / (1.0 + Keq * pressure_Pa);

    if (theta < 0.0) theta = 0.0;
    if (theta > 1.0) theta = 1.0;

    return theta;
}

/* ── Arrhenius Plot Data Generator ─────────────────────────────────── */

/**
 * csr_arrhenius_generate_data — Generate synthetic Arrhenius data
 *
 * Creates k values at different T for testing and demonstration.
 * k(T) = A * exp(-Ea/(RT)) * (1 + noise * random)
 *
 * L5: Used to validate Arrhenius fitting procedure.
 */
void csr_arrhenius_generate_data(double A_true,
                                 double Ea_true_kJ_per_mol,
                                 const double *T_K,
                                 double *k_out,
                                 int n,
                                 double noise_fraction)
{
    if (!T_K || !k_out || n <= 0) return;
    /* Simple deterministic "noise" using alternating sign */
    for (int i = 0; i < n; i++) {
        double k_exact = csr_arrhenius_rate(A_true, Ea_true_kJ_per_mol, T_K[i]);
        double sign = (i % 3 == 0) ? 1.0 : ((i % 3 == 1) ? -1.0 : 0.0);
        double noise = 1.0 + noise_fraction * sign * ((double)(i % 7) / 7.0);
        k_out[i] = k_exact * noise;
        if (k_out[i] < 1e-30) k_out[i] = 1e-30;
    }
}

/* ── van't Hoff Equilibrium ────────────────────────────────────────── */

/**
 * csr_vant_hoff_equilibrium_constant — Temperature-dependent K from van't Hoff
 *
 * L4: d(ln K)/dT = ΔH°/(RT²)
 * ln(K₂/K₁) = -(ΔH°/R)·(1/T₂ - 1/T₁)
 *
 * This is the thermodynamic basis for temperature-dependent
 * adsorption equilibrium constants used throughout catalytic kinetics.
 */
double csr_vant_hoff_equilibrium_constant(double K_ref,
                                          double delta_H_kJ_per_mol,
                                          double T_ref_K,
                                          double T_K)
{
    if (T_ref_K <= 0.0 || T_K <= 0.0 || K_ref <= 0.0) return 0.0;
    double delta_H_J_per_mol = delta_H_kJ_per_mol * 1000.0;
    double exponent = -(delta_H_J_per_mol / CSR_R) * (1.0 / T_K - 1.0 / T_ref_K);
    if (exponent > 700.0) return K_ref * exp(700.0);
    if (exponent < -700.0) return 0.0;
    return K_ref * exp(exponent);
}

/* ── Surface Coverage Derivative ───────────────────────────────────── */

/**
 * csr_coverage_time_derivative — dθ/dt for Langmuir adsorption kinetics
 *
 * L4: dθ/dt = k_ads * P * (1-θ) - k_des * θ
 *
 * This ODE governs the approach to adsorption equilibrium.
 * At steady state: θ_eq = K*P/(1+K*P) where K = k_ads/k_des.
 */
double csr_coverage_time_derivative(double theta,
                                    double k_ads_Pa1s1,
                                    double k_des_s1,
                                    double pressure_Pa)
{
    double adsorption_term = k_ads_Pa1s1 * pressure_Pa * (1.0 - theta);
    double desorption_term = k_des_s1 * theta;
    return adsorption_term - desorption_term;
}

/* ── Eyring Equation (Transition State Theory) ─────────────────────── */

/**
 * csr_eyring_rate_constant — TST rate constant (Eyring equation)
 *
 * L8: k = (kB*T/h) * exp(ΔS‡/R) * exp(-ΔH‡/(RT))
 *
 * Provides a theoretical basis for the Arrhenius pre-exponential factor.
 * For surface reactions, A ≈ 10¹³ s⁻¹ corresponds to ΔS‡ ≈ 0.
 */
double csr_eyring_rate_constant(double delta_S_JpmolK,
                                double delta_H_kJ_per_mol,
                                double temperature_K)
{
    if (temperature_K <= 0.0) return 0.0;
    double delta_H_J_per_mol = delta_H_kJ_per_mol * 1000.0;
    double prefactor = (CSR_KB * temperature_K) / CSR_H;
    double entropy_factor = exp(delta_S_JpmolK / CSR_R);
    double enthalpy_factor = exp(-delta_H_J_per_mol / (CSR_R * temperature_K));
    return prefactor * entropy_factor * enthalpy_factor;
}

/* ── Sticking Coefficient Model ────────────────────────────────────── */

/**
 * csr_sticking_coefficient_kisliuk — Kisliuk precursor model
 *
 * L2 Concept: Sticking coefficient depends on coverage through
 * a precursor-mediated adsorption mechanism.
 *
 * S(θ) = S₀ * (1 - θ) / (1 - K*θ + K*(1-θ)*S₀)
 *
 * For direct (Langmuir) adsorption: S(θ) = S₀ * (1-θ)
 * For precursor-mediated: S(θ) remains high even at moderate θ.
 */
double csr_sticking_coefficient_kisliuk(double S0,
                                        double theta,
                                        double K_precursor)
{
    if (theta < 0.0) theta = 0.0;
    if (theta > 1.0) theta = 1.0;
    if (S0 <= 0.0) return 0.0;
    if (K_precursor <= 0.0) {
        /* Direct Langmuir adsorption limit */
        return S0 * (1.0 - theta);
    }
    double numerator = S0 * (1.0 - theta);
    double denominator = 1.0 - K_precursor * theta + K_precursor * (1.0 - theta) * S0;
    if (denominator <= 0.0) return 0.0;
    double S = numerator / denominator;
    if (S < 0.0) S = 0.0;
    if (S > 1.0) S = 1.0;
    return S;
}

/* ── Tolman Length for Supported Catalysts ─────────────────────────── */

/**
 * csr_tolman_approximation — Particle size effect on binding energy
 *
 * L9: The Tolman equation describes how surface energy (and thus
 * adsorption energy) depends on nanoparticle size.
 *
 * Smaller particles have higher surface energy and stronger binding.
 * This affects TOF and selectivity for supported metal catalysts.
 *
 * E_bind(r) = E_bind(∞) + C_T / r
 */
double csr_tolman_approximation(double E_bind_bulk_eV,
                                double particle_radius_nm,
                                double tolman_constant_eV_nm)
{
    if (particle_radius_nm <= 0.0) return E_bind_bulk_eV;
    return E_bind_bulk_eV + tolman_constant_eV_nm / particle_radius_nm;
}
