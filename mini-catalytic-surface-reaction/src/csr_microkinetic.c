/*
 * csr_microkinetic.c -- Microkinetic Modeling Implementation
 *
 * Implements: Steady-state solver, rate constants, rate control,
 * coverage-dependent energies, surface energy, TOF, apparent Ea.
 */

#include "csr_microkinetic.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

double csr_mkm_rate_constant(double A_prefactor,
                             double Ea_eV,
                             double T_K)
{
    if (T_K <= 0.0 || A_prefactor <= 0.0) return 0.0;
    double Ea_J = Ea_eV * 1.602176634e-19;
    double tst_prefactor = (CSR_KB * T_K) / CSR_H;
    double exponent = -Ea_J / (CSR_KB * T_K);
    if (exponent > 700.0) return A_prefactor * tst_prefactor * exp(700.0);
    if (exponent < -700.0) return 0.0;
    return A_prefactor * tst_prefactor * exp(exponent);
}

double csr_mkm_net_rate(const csr_mkm_model_t *model, int step_id)
{
    if (!model || step_id < 0 || step_id >= model->n_reactions) return 0.0;

    const csr_mkm_reaction_t *rxn = &model->reactions[step_id];
    double T = model->temperature_K;

    double k_fwd = csr_mkm_rate_constant(rxn->A_forward_s1,
                                         rxn->Ea_forward_eV, T);

    double rate_fwd = k_fwd;
    for (int i = 0; i < rxn->n_reactants; i++) {
        int id = rxn->reactant_ids[i];
        if (id < 0) {
            double sum_theta = 0.0;
            for (int j = 0; j < model->n_species; j++) {
                if (model->species[j].is_surface) sum_theta += model->coverages[j];
            }
            double vacant = 1.0 - sum_theta;
            if (vacant < 0.0) vacant = 0.0;
            rate_fwd *= pow(vacant, rxn->reactant_stoich[i]);
        } else if (id < model->n_species) {
            double theta = model->coverages[id];
            if (theta < 0.0) theta = 0.0;
            rate_fwd *= pow(theta, rxn->reactant_stoich[i]);
        }
    }

    double k_rev = 0.0;
    if (rxn->A_reverse_s1 > 0.0) {
        k_rev = csr_mkm_rate_constant(rxn->A_reverse_s1,
                                      rxn->Ea_reverse_eV, T);
    }

    double rate_rev = k_rev;
    for (int i = 0; i < rxn->n_products; i++) {
        int id = rxn->product_ids[i];
        if (id < 0) {
            double sum_theta = 0.0;
            for (int j = 0; j < model->n_species; j++) {
                if (model->species[j].is_surface) sum_theta += model->coverages[j];
            }
            double vacant = 1.0 - sum_theta;
            if (vacant < 0.0) vacant = 0.0;
            rate_rev *= pow(vacant, rxn->product_stoich[i]);
        } else if (id < model->n_species) {
            double theta = model->coverages[id];
            if (theta < 0.0) theta = 0.0;
            rate_rev *= pow(theta, rxn->product_stoich[i]);
        }
    }

    return rate_fwd - rate_rev;
}
int csr_mkm_steady_state_solve(csr_mkm_model_t *model, int max_iter, double tolerance)
{
    if (!model || model->n_species <= 0 || model->n_reactions <= 0) return -1;
    int n_surf = 0;
    int surf_idx[CSR_MKM_MAX_SPECIES];
    for (int i = 0; i < model->n_species; i++)
        if (model->species[i].is_surface) surf_idx[n_surf++] = i;
    if (n_surf == 0) return 0;
    for (int iter = 0; iter < max_iter; iter++) {
        double rates[CSR_MKM_MAX_STEPS];
        for (int j = 0; j < model->n_reactions; j++)
            rates[j] = csr_mkm_net_rate(model, j);
        double dtheta[CSR_MKM_MAX_SPECIES];
        double max_dtheta = 0.0;
        for (int s = 0; s < n_surf; s++) {
            int idx = surf_idx[s];
            dtheta[idx] = 0.0;
            for (int j = 0; j < model->n_reactions; j++) {
                const csr_mkm_reaction_t *rxn = &model->reactions[j];
                for (int ri = 0; ri < rxn->n_reactants; ri++)
                    if (rxn->reactant_ids[ri] == idx)
                        dtheta[idx] -= rxn->reactant_stoich[ri] * rates[j];
                for (int pi = 0; pi < rxn->n_products; pi++)
                    if (rxn->product_ids[pi] == idx)
                        dtheta[idx] += rxn->product_stoich[pi] * rates[j];
            }
            if (fabs(dtheta[idx]) > max_dtheta) max_dtheta = fabs(dtheta[idx]);
        }
        if (max_dtheta < tolerance) return 0;
        double relaxation = 0.5;
        for (int s = 0; s < n_surf; s++) {
            int idx = surf_idx[s];
            model->coverages[idx] += relaxation * dtheta[idx];
            if (model->coverages[idx] < 0.0) model->coverages[idx] = 0.0;
            if (model->coverages[idx] > 1.0) model->coverages[idx] = 1.0;
        }
        double sum = 0.0;
        for (int s = 0; s < n_surf; s++) sum += model->coverages[surf_idx[s]];
        if (sum > 1.0)
            for (int s = 0; s < n_surf; s++) model->coverages[surf_idx[s]] /= sum;
    }
    return 1;
}

void csr_mkm_degree_of_rate_control(const csr_mkm_model_t *model,
                                    int target_id, double *X_RC_out, double delta)
{
    if (!model || !X_RC_out || model->n_reactions <= 0) return;
    double base_rate = csr_mkm_net_rate(model, target_id);
    if (base_rate <= 0.0) {
        for (int i = 0; i < model->n_reactions; i++) X_RC_out[i] = 0.0;
        return;
    }
    csr_mkm_model_t model_copy = *model;
    for (int i = 0; i < model->n_reactions; i++) {
        double orig_A = model_copy.reactions[i].A_forward_s1;
        model_copy.reactions[i].A_forward_s1 = orig_A * (1.0 + delta);
        csr_mkm_steady_state_solve(&model_copy, 100, 1e-8);
        double perturbed_rate = csr_mkm_net_rate(&model_copy, target_id);
        X_RC_out[i] = (perturbed_rate - base_rate) / base_rate / delta;
        model_copy.reactions[i].A_forward_s1 = orig_A;
    }
}

double csr_mkm_coverage_dependent_Ea(const csr_mkm_reaction_t *reaction,
                                     const double *coverages, int n_species)
{
    if (!reaction || !coverages) return 0.0;
    double Ea_eff = reaction->Ea_forward_eV;
    for (int i = 0; i < n_species && i < CSR_MKM_MAX_SPECIES; i++)
        Ea_eff += reaction->lateral_interaction[i] * coverages[i];
    return Ea_eff;
}

double csr_mkm_tof(const csr_mkm_model_t *model, int product_step_id)
{
    if (!model) return 0.0;
    return csr_mkm_net_rate(model, product_step_id);
}

double csr_mkm_apparent_Ea(csr_mkm_model_t *model, double T1_K, double T2_K)
{
    if (!model || T1_K <= 0.0 || T2_K <= 0.0) return 0.0;
    if (fabs(T1_K - T2_K) < 1e-6) return 0.0;
    double T_orig = model->temperature_K;
    model->temperature_K = T1_K;
    csr_mkm_steady_state_solve(model, 100, 1e-8);
    double TOF1 = (model->n_reactions > 0) ? csr_mkm_net_rate(model, model->n_reactions-1) : 0.0;
    model->temperature_K = T2_K;
    csr_mkm_steady_state_solve(model, 100, 1e-8);
    double TOF2 = (model->n_reactions > 0) ? csr_mkm_net_rate(model, model->n_reactions-1) : 0.0;
    model->temperature_K = T_orig;
    if (TOF1 <= 0.0 || TOF2 <= 0.0) return 0.0;
    double d_ln_TOF = log(TOF2) - log(TOF1);
    double d_inv_T = 1.0/T2_K - 1.0/T1_K;
    if (fabs(d_inv_T) < 1e-12) return 0.0;
    return -CSR_R * d_ln_TOF / d_inv_T / 1000.0;
}

double csr_mkm_reaction_order(csr_mkm_model_t *model, int target_id,
                              int gas_id, double delta)
{
    if (!model || gas_id < 0 || gas_id >= model->n_gas_species) return 0.0;
    if (target_id < 0 || target_id >= model->n_reactions) return 0.0;
    double base_rate = csr_mkm_net_rate(model, target_id);
    if (base_rate <= 0.0) return 0.0;
    double orig_P = model->gas_pressures_Pa[gas_id];
    model->gas_pressures_Pa[gas_id] = orig_P * (1.0 + delta);
    csr_mkm_steady_state_solve(model, 100, 1e-8);
    double perturbed_rate = csr_mkm_net_rate(model, target_id);
    model->gas_pressures_Pa[gas_id] = orig_P;
    if (fabs(delta) < 1e-12) return 0.0;
    return (perturbed_rate - base_rate) / base_rate / delta;
}

double csr_mkm_surface_energy(const double *coverages,
                              const double *E_ads_eV,
                              const double *epsilon_eV, int n_species)
{
    if (!coverages || !E_ads_eV || n_species <= 0) return 0.0;
    double energy = 0.0;
    for (int i = 0; i < n_species; i++) energy += coverages[i] * E_ads_eV[i];
    if (epsilon_eV)
        for (int i = 0; i < n_species; i++)
            for (int j = 0; j < n_species; j++)
                energy += 0.5 * coverages[i] * coverages[j] * epsilon_eV[i * n_species + j];
    return energy;
}

double csr_mkm_equilibrium_from_partition(double q_forward, double q_reverse,
                                          double delta_E0_eV, double T_K)
{
    if (T_K <= 0.0 || q_reverse <= 0.0) return 0.0;
    double delta_E0_J = delta_E0_eV * 1.602176634e-19;
    return (q_forward / q_reverse) * exp(-delta_E0_J / (CSR_KB * T_K));
}

double csr_mkm_adsorbate_entropy(double mass_amu, double T_K, double P_Pa)
{
    if (T_K <= 0.0 || P_Pa <= 0.0 || mass_amu <= 0.0) return 0.0;
    double mass_kg = mass_amu * 1.660539067e-27;
    double lambda = CSR_H / sqrt(2.0 * 3.14159265358979323846 * mass_kg * CSR_KB * T_K);
    double V_per_molecule = CSR_KB * T_K / P_Pa;
    double q_trans = V_per_molecule / (lambda * lambda * lambda);
    if (q_trans <= 0.0) return 0.0;
    return CSR_R * (log(q_trans) + 2.5);
}

double csr_mkm_pre_exponential_tst(double delta_S_JpmolK, double T_K)
{
    if (T_K <= 0.0) return 0.0;
    return (CSR_KB * T_K) / CSR_H * exp(delta_S_JpmolK / CSR_R);
}

void csr_mkm_model_init(csr_mkm_model_t *model, double T_K, double site_density_m2)
{
    if (!model) return;
    memset(model, 0, sizeof(*model));
    model->temperature_K = T_K;
    model->site_density_m2 = site_density_m2;
    model->total_pressure_Pa = 101325.0;
}

int csr_mkm_add_species(csr_mkm_model_t *model, const char *name,
                        int is_surface, double mass_amu)
{
    if (!model || !name) return -1;
    if (model->n_species >= CSR_MKM_MAX_SPECIES) return -1;
    int idx = model->n_species;
    strncpy(model->species[idx].name, name, 15);
    model->species[idx].name[15] = 0;
    model->species[idx].is_surface = is_surface;
    model->species[idx].is_gas = !is_surface;
    model->species[idx].mass_amu = mass_amu;
    model->species[idx].symmetry_number = 1.0;
    model->n_species++;
    if (!is_surface && model->n_gas_species < CSR_MKM_MAX_GAS) model->n_gas_species++;
    return idx;
}

int csr_mkm_add_reaction(csr_mkm_model_t *model, const char *equation,
                         const int *r_ids, const double *r_stoich, int nr,
                         const int *p_ids, const double *p_stoich, int np,
                         double A_fwd, double Ea_fwd_eV,
                         double A_rev, double Ea_rev_eV)
{
    if (!model || !equation) return -1;
    if (model->n_reactions >= CSR_MKM_MAX_STEPS) return -1;
    int idx = model->n_reactions;
    csr_mkm_reaction_t *rxn = &model->reactions[idx];
    rxn->reaction_id = idx;
    strncpy(rxn->equation, equation, 127);
    rxn->equation[127] = 0;
    rxn->n_reactants = (nr > 4) ? 4 : nr;
    for (int i = 0; i < rxn->n_reactants && i < 4; i++) {
        rxn->reactant_ids[i] = r_ids[i];
        rxn->reactant_stoich[i] = r_stoich[i];
    }
    rxn->n_products = (np > 4) ? 4 : np;
    for (int i = 0; i < rxn->n_products && i < 4; i++) {
        rxn->product_ids[i] = p_ids[i];
        rxn->product_stoich[i] = p_stoich[i];
    }
    rxn->A_forward_s1 = A_fwd;
    rxn->Ea_forward_eV = Ea_fwd_eV;
    rxn->A_reverse_s1 = A_rev;
    rxn->Ea_reverse_eV = Ea_rev_eV;
    rxn->delta_E_eV = 0.0;
    memset(rxn->lateral_interaction, 0, sizeof(rxn->lateral_interaction));
    model->n_reactions++;
    return idx;
}

void csr_mkm_set_gas_pressure(csr_mkm_model_t *model, int gas_id, double P)
{
    if (!model || gas_id < 0 || gas_id >= model->n_gas_species) return;
    model->gas_pressures_Pa[gas_id] = P;
}

double csr_mkm_get_coverage(const csr_mkm_model_t *model, int species_id)
{
    if (!model || species_id < 0 || species_id >= model->n_species) return 0.0;
    return model->coverages[species_id];
}
