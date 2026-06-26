/*
 * csr_reactor.c -- Catalytic Reactor Model Implementations
 */

#include "csr_reactor.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

void csr_pbr_mass_balance_1d(const csr_pbr_params_t *params,
                             const double *inlet_conc,
                             int n_species,
                             const csr_lh_params_t *kin_model,
                             csr_pbr_state_t *state_out)
{
    if (!params || !inlet_conc || !kin_model || !state_out) return;
    if (n_species <= 0 || params->n_axial_nodes <= 0) return;

    int N = params->n_axial_nodes;
    double dW = params->catalyst_mass_kg / (double)(N - 1);
    double bed_area = 3.14159265358979323846
                    * params->bed_diameter_m * params->bed_diameter_m / 4.0;
    double u_superficial = params->inlet_flow_m3ps / bed_area;

    state_out->n_species = n_species;
    state_out->n_nodes = N;

    for (int s = 0; s < n_species; s++) {
        state_out->concentration_mol_per_m3[s * N + 0] = inlet_conc[s];
    }
    state_out->conversion[0] = 0.0;
    state_out->temperature_K[0] = params->inlet_temperature_K;
    state_out->pressure_Pa[0] = params->inlet_pressure_Pa;
    state_out->rate_mol_per_kg_s[0] = 0.0;
    state_out->axial_position_m[0] = 0.0;

    for (int j = 1; j < N; j++) {
        double T = state_out->temperature_K[j-1];
        double C_A = state_out->concentration_mol_per_m3[0 * N + (j-1)];
        double P_A = C_A * CSR_R * T;
        double P_B = (n_species > 1)
                    ? state_out->concentration_mol_per_m3[1 * N + (j-1)] * CSR_R * T
                    : P_A;

        double rate = csr_lh_rate_competitive(kin_model, P_A, P_B, T,
                                              NULL, NULL, 0);
        double rate_per_kg = rate * params->bed_density_kgpm3
                           / params->pellet_density_kgpm3
                           * (1.0 - params->bed_void_fraction);
        state_out->rate_mol_per_kg_s[j-1] = rate_per_kg;

        for (int s = 0; s < n_species; s++) {
            double dC = (s == 0) ? -rate_per_kg * dW / u_superficial : 0.0;
            state_out->concentration_mol_per_m3[s * N + j] =
                state_out->concentration_mol_per_m3[s * N + (j-1)] + dC;
        }
        state_out->temperature_K[j] = state_out->temperature_K[j-1];
        state_out->pressure_Pa[j] = state_out->pressure_Pa[j-1];
        state_out->axial_position_m[j] =
            j * dW / (params->bed_density_kgpm3 * bed_area);
        double C_A0 = inlet_conc[0];
        double C_A_now = state_out->concentration_mol_per_m3[0 * N + j];
        state_out->conversion[j] = (C_A0 > 0.0) ? (C_A0 - C_A_now) / C_A0 : 0.0;
        if (state_out->conversion[j] < 0.0) state_out->conversion[j] = 0.0;
    }
}

void csr_pbr_energy_balance_1d(csr_pbr_state_t *state,
                               double delta_H_kJpmol,
                               double U_Wpm2K,
                               double a_m2pkg,
                               double T_cool_K,
                               const double *Cp_JpmolK)
{
    if (!state || !Cp_JpmolK) return;
    double delta_H_Jpmol = delta_H_kJpmol * 1000.0;
    int N = state->n_nodes;
    double dW = 1.0 / (double)(N - 1);
    double F_total = 1.0;
    for (int j = 1; j < N; j++) {
        double rate = state->rate_mol_per_kg_s[j-1];
        double Cp_avg = Cp_JpmolK[0];
        double dT = (delta_H_Jpmol * rate
                    - U_Wpm2K * a_m2pkg
                      * (state->temperature_K[j-1] - T_cool_K))
                  * dW / (F_total * Cp_avg);
        state->temperature_K[j] = state->temperature_K[j-1] + dT;
    }
}

double csr_ergun_pressure_drop(const csr_pbr_params_t *params,
                               double gas_viscosity_Pa_s,
                               double gas_density_kgpm3)
{
    if (!params) return 0.0;
    double eps = params->bed_void_fraction;
    double dp = params->pellet_diameter_m;
    double L = params->bed_length_m;
    double bed_area = 3.14159265358979323846
                    * params->bed_diameter_m * params->bed_diameter_m / 4.0;
    double u_s = params->inlet_flow_m3ps / bed_area;
    if (eps <= 0.0 || eps >= 1.0 || dp <= 0.0) return 0.0;
    double term1 = 150.0 * gas_viscosity_Pa_s * u_s
                 * (1.0 - eps) * (1.0 - eps)
                 / (dp * dp * eps * eps * eps);
    double term2 = 1.75 * gas_density_kgpm3 * u_s * u_s
                 * (1.0 - eps) / (dp * eps * eps * eps);
    return (term1 + term2) * L;
}

double csr_thiele_modulus_first_order(double L_m,
                                      double k_s1,
                                      double D_eff_m2ps)
{
    if (L_m <= 0.0 || D_eff_m2ps <= 0.0 || k_s1 <= 0.0) return 0.0;
    return L_m * sqrt(k_s1 / D_eff_m2ps);
}

double csr_effectiveness_factor_sphere(double phi)
{
    if (phi <= 0.0) return 1.0;
    if (phi > 50.0) return 3.0 / phi;
    double tanh_phi = tanh(phi);
    return (3.0 / phi) * (1.0 / tanh_phi - 1.0 / phi);
}

double csr_effectiveness_factor_slab(double phi)
{
    if (phi <= 0.0) return 1.0;
    if (phi > 50.0) return 1.0 / phi;
    return tanh(phi) / phi;
}

double csr_effectiveness_factor_cylinder(double phi)
{
    if (phi <= 0.0) return 1.0;
    if (phi > 50.0) return 2.0 / phi;
    double tanh_phi = tanh(phi);
    return (2.0 / phi) * (1.0 / tanh_phi - 1.0 / phi);
}

double csr_weisz_prater_criterion(double observed_rate_molpm3s,
                                  double L_m,
                                  double D_eff_m2ps,
                                  double C_surface_molpm3)
{
    if (L_m <= 0.0 || D_eff_m2ps <= 0.0 || C_surface_molpm3 <= 0.0) return 0.0;
    return (observed_rate_molpm3s * L_m * L_m) / (D_eff_m2ps * C_surface_molpm3);
}

double csr_space_velocity(double mass_flow_kgph, double catalyst_mass_kg)
{
    if (catalyst_mass_kg <= 0.0) return 0.0;
    return mass_flow_kgph / catalyst_mass_kg;
}

double csr_contact_time(double catalyst_mass_kg, double molar_flow_molps)
{
    if (molar_flow_molps <= 0.0) return 0.0;
    return catalyst_mass_kg / molar_flow_molps;
}

int csr_pbr_conversion_design(const csr_pbr_params_t *params,
                              double inlet_conc_molpm3,
                              const csr_lh_params_t *kin_model,
                              double target_conversion,
                              csr_pbr_design_t *design_out)
{
    if (!params || !kin_model || !design_out) return -1;
    if (target_conversion <= 0.0 || target_conversion >= 1.0) return -1;
    double T = params->inlet_temperature_K;
    double P_A = inlet_conc_molpm3 * CSR_R * T;
    double rate = csr_lh_rate_competitive(kin_model, P_A, P_A, T, NULL, NULL, 0);
    if (rate <= 0.0) return -1;
    double molar_flow = params->inlet_flow_m3ps * inlet_conc_molpm3;
    double catalyst_needed = molar_flow * target_conversion / rate;
    design_out->catalyst_mass_kg = catalyst_needed;
    design_out->bed_volume_m3 = catalyst_needed / params->bed_density_kgpm3;
    double bed_area = 3.14159265358979323846
                    * params->bed_diameter_m * params->bed_diameter_m / 4.0;
    design_out->bed_length_m = design_out->bed_volume_m3 / bed_area;
    design_out->pressure_drop_Pa = 0.0;
    design_out->outlet_conversion = target_conversion;
    design_out->space_velocity_h1 = params->inlet_flow_m3ps * 3600.0
                                  / design_out->bed_volume_m3;
    return 0;
}

double csr_monolith_conversion(const csr_monolith_params_t *params,
                               double P_inlet_Pa,
                               double T_K,
                               const csr_lh_params_t *kin_model,
                               double space_vel_h1)
{
    if (!params || !kin_model || T_K <= 0.0 || space_vel_h1 <= 0.0) return 0.0;
    double tau = 1.0 / (space_vel_h1 / 3600.0);
    double rate = csr_lh_rate_competitive(kin_model, P_inlet_Pa, P_inlet_Pa,
                                          T_K, NULL, NULL, 0);
    double k_eff = (P_inlet_Pa > 0.0) ? rate / P_inlet_Pa : 0.0;
    double conversion = 1.0 - exp(-k_eff * tau);
    if (conversion < 0.0) conversion = 0.0;
    if (conversion > 1.0) conversion = 1.0;
    return conversion;
}

double csr_washcoat_diffusion(double washcoat_thickness_m,
                              double k_s1,
                              double D_eff_washcoat_m2ps)
{
    if (washcoat_thickness_m <= 0.0 || D_eff_washcoat_m2ps <= 0.0) return 1.0;
    double phi = washcoat_thickness_m * sqrt(k_s1 / D_eff_washcoat_m2ps);
    return csr_effectiveness_factor_slab(phi);
}

void csr_twc_conversion(const csr_twc_params_t *twc_params,
                        double T_K,
                        double lambda,
                        double space_vel_h1,
                        double *conv_CO_out,
                        double *conv_HC_out,
                        double *conv_NOx_out)
{
    if (!twc_params) {
        if (conv_CO_out) *conv_CO_out = 0.0;
        if (conv_HC_out) *conv_HC_out = 0.0;
        if (conv_NOx_out) *conv_NOx_out = 0.0;
        return;
    }
    double sig_CO = 1.0 / (1.0 + exp(-(T_K - twc_params->light_off_temp_CO_K) / 30.0));
    double sig_HC = 1.0 / (1.0 + exp(-(T_K - twc_params->light_off_temp_HC_K) / 30.0));
    double sig_NOx = 1.0 / (1.0 + exp(-(T_K - twc_params->light_off_temp_NOx_K) / 30.0));
    double lambda_CO = exp(-10.0 * (lambda - 1.0) * (lambda - 1.0));
    double lambda_NOx = exp(-20.0 * (lambda - 1.0) * (lambda - 1.0));
    double sv_factor = 30000.0 / (space_vel_h1 + 1000.0);
    if (sv_factor > 1.0) sv_factor = 1.0;
    if (conv_CO_out) *conv_CO_out = sig_CO * lambda_CO * sv_factor;
    if (conv_HC_out) *conv_HC_out = sig_HC * sv_factor;
    if (conv_NOx_out) *conv_NOx_out = sig_NOx * lambda_NOx * sv_factor;
}

double csr_effective_diffusivity(double bulk_diffusivity_m2ps,
                                 double porosity,
                                 double tortuosity)
{
    if (tortuosity <= 0.0) return bulk_diffusivity_m2ps * porosity;
    return bulk_diffusivity_m2ps * porosity / tortuosity;
}

double csr_packed_bed_Re(double pellet_diameter_m,
                         double superficial_velocity_mps,
                         double gas_density_kgpm3,
                         double gas_viscosity_Pa_s,
                         double bed_void_fraction)
{
    if (gas_viscosity_Pa_s <= 0.0 || bed_void_fraction >= 1.0) return 0.0;
    return pellet_diameter_m * superficial_velocity_mps * gas_density_kgpm3
         / (gas_viscosity_Pa_s * (1.0 - bed_void_fraction));
}

double csr_sherwood_packed_bed(double Re, double Sc, double void_fraction)
{
    if (void_fraction <= 0.0 || void_fraction >= 1.0) return 2.0;
    double Re_mod = Re / (1.0 - void_fraction);
    double Sh = 1.0 / void_fraction * pow(Re_mod, 0.5) * pow(Sc, 1.0/3.0);
    return (Sh > 2.0) ? Sh : 2.0;
}

csr_pbr_state_t* csr_pbr_state_alloc(int n_species, int n_nodes)
{
    csr_pbr_state_t *state = (csr_pbr_state_t*)calloc(1, sizeof(csr_pbr_state_t));
    if (!state) return NULL;
    state->axial_position_m = (double*)calloc(n_nodes, sizeof(double));
    state->concentration_mol_per_m3 = (double*)calloc(n_species * n_nodes, sizeof(double));
    state->conversion = (double*)calloc(n_nodes, sizeof(double));
    state->temperature_K = (double*)calloc(n_nodes, sizeof(double));
    state->pressure_Pa = (double*)calloc(n_nodes, sizeof(double));
    state->rate_mol_per_kg_s = (double*)calloc(n_nodes, sizeof(double));
    state->n_species = n_species;
    state->n_nodes = n_nodes;
    return state;
}

void csr_pbr_state_free(csr_pbr_state_t *state)
{
    if (!state) return;
    free(state->axial_position_m);
    free(state->concentration_mol_per_m3);
    free(state->conversion);
    free(state->temperature_K);
    free(state->pressure_Pa);
    free(state->rate_mol_per_kg_s);
    free(state);
}
