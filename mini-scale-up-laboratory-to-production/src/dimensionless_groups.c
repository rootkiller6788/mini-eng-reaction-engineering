/**
 * @file dimensionless_groups.c
 * @brief Dimensionless group computation for reactor scale-up
 *
 * Implements all major dimensionless groups used in stirred tank
 * reactor scale-up: Re, Fr, We, Np, Pr, Sc, Nu, Sh, Da_I-IV,
 * Pe, Bi, Fo. Includes Buckingham Pi dimensional analysis.
 *
 * Knowledge: L1 Definitions, L3 Engineering Quantities
 */

#include "dimensionless_groups.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef GRAVITY
#define GRAVITY 9.80665
#endif

/* ---------------------------------------------------------------------------
 * L3: Complete dimensionless group set computation
 * ------------------------------------------------------------------------- */

DimensionlessGroupSet compute_dimensionless_groups(
    const ReactorGeometry *geom,
    const OperatingConditions *cond,
    const MixingCharacteristics *mix,
    double diff_coeff,
    double mass_transfer_coeff,
    double heat_transfer_coeff,
    double reaction_time)
{
    DimensionlessGroupSet dgs;
    memset(&dgs, 0, sizeof(dgs));

    if (geom == NULL || cond == NULL) return dgs;

    double d = geom->impeller_diameter;
    double N = cond->impeller_speed;
    double rho = cond->fluid_density;
    double mu  = cond->fluid_viscosity;
    double cp  = cond->specific_heat;
    double k   = cond->thermal_conductivity;
    double sigma = cond->surface_tension;

    /* Reynolds */
    dgs.reynolds_mixing = dimless_reynolds_mixing(rho, mu, N, d);

    /* Froude */
    dgs.froude = dimless_froude(N, d);

    /* Weber */
    dgs.weber = dimless_weber(rho, sigma, N, d);

    /* Power number */
    if (mix != NULL) {
        dgs.power_number = mix->power_number;
        dgs.flow_number  = mix->pumping_number;
    } else {
        dgs.power_number = 5.0;
        dgs.flow_number  = 0.72;
    }

    /* Prandtl */
    dgs.prandtl = dimless_prandtl(cp, mu, k);

    /* Schmidt */
    dgs.schmidt = dimless_schmidt(mu, rho, diff_coeff);

    /* Nusselt */
    dgs.nusselt = dimless_nusselt(heat_transfer_coeff, d, k);

    /* Sherwood */
    dgs.sherwood = dimless_sherwood(mass_transfer_coeff, d, diff_coeff);

    /* Damkoehler numbers */
    double V = reactor_volume(geom);
    double rate = (reaction_time > 0.0) ? 1.0 / reaction_time : 0.0;
    /* Da_I = reaction rate * V / (flow rate * C_A0) ≈ k * V / Q (first order) */
    dgs.damkohler_i = dimless_damkohler_i(
        rate, V, cond->feed_flow_rate, 1.0);

    /* Da_II = k * L^2 / D_AB (first order in characteristic length) */
    dgs.damkohler_ii = dimless_damkohler_ii(
        1.0 / reaction_time, 1.0, 1.0, d, diff_coeff);

    /* Da_III, Da_IV require heat of reaction (not available here) */
    dgs.damkohler_iii = 0.0;
    dgs.damkohler_iv  = 0.0;

    /* Peclet numbers — use tip speed as characteristic velocity */
    double u = M_PI * N * d;
    dgs.peclet_heat = dimless_peclet_heat(rho, u, d, cp, k);
    dgs.peclet_mass = dimless_peclet_mass(u, d, diff_coeff);

    /* Biot number */
    dgs.biot_number = dimless_biot(heat_transfer_coeff, d, k);

    /* Fourier number (using mixing time as characteristic time) */
    double t_char = (mix != NULL) ? mix->mixing_time : 10.0;
    dgs.fourier_number = dimless_fourier(k, rho, cp, t_char, d);

    return dgs;
}

/* ---------------------------------------------------------------------------
 * L1: Individual dimensionless group definitions
 * ------------------------------------------------------------------------- */

double dimless_reynolds_mixing(double density, double viscosity,
                                double impeller_speed,
                                double impeller_diameter)
{
    /* Re = rho * N * d^2 / mu */
    if (viscosity <= 0.0) return 0.0;
    return density * impeller_speed * impeller_diameter *
           impeller_diameter / viscosity;
}

double dimless_froude(double impeller_speed, double impeller_diameter)
{
    /* Fr = N^2 * d / g */
    if (impeller_diameter <= 0.0) return 0.0;
    return impeller_speed * impeller_speed * impeller_diameter / GRAVITY;
}

double dimless_weber(double density, double surface_tension,
                      double impeller_speed, double impeller_diameter)
{
    /* We = rho * N^2 * d^3 / sigma */
    if (surface_tension <= 0.0) return 0.0;
    return density * impeller_speed * impeller_speed *
           impeller_diameter * impeller_diameter * impeller_diameter
           / surface_tension;
}

double dimless_power_number(double power_input, double density,
                              double impeller_speed, double impeller_diameter)
{
    /* Np = P / (rho * N^3 * d^5) */
    double denom = density * pow(impeller_speed, 3.0) *
                   pow(impeller_diameter, 5.0);
    if (denom <= 0.0) return 0.0;
    return power_input / denom;
}

double dimless_flow_number(double pumping_capacity,
                            double impeller_speed, double impeller_diameter)
{
    /* Nq = Q_pump / (N * d^3) */
    double denom = impeller_speed * pow(impeller_diameter, 3.0);
    if (denom <= 0.0) return 0.0;
    return pumping_capacity / denom;
}

double dimless_prandtl(double specific_heat, double viscosity,
                        double thermal_conductivity)
{
    /* Pr = cp * mu / k */
    if (thermal_conductivity <= 0.0) return 0.0;
    return specific_heat * viscosity / thermal_conductivity;
}

double dimless_schmidt(double viscosity, double density, double diffusivity)
{
    /* Sc = mu / (rho * D_AB) = nu / D_AB */
    if (density <= 0.0 || diffusivity <= 0.0) return 0.0;
    return viscosity / (density * diffusivity);
}

double dimless_nusselt(double heat_transfer_coeff,
                        double characteristic_length,
                        double thermal_conductivity)
{
    /* Nu = h * L / k */
    if (thermal_conductivity <= 0.0) return 0.0;
    return heat_transfer_coeff * characteristic_length /
           thermal_conductivity;
}

double dimless_sherwood(double mass_transfer_coeff,
                         double characteristic_length, double diffusivity)
{
    /* Sh = k_L * L / D_AB */
    if (diffusivity <= 0.0) return 0.0;
    return mass_transfer_coeff * characteristic_length / diffusivity;
}

double dimless_damkohler_i(double reaction_rate, double volume,
                             double feed_flow_rate, double feed_concentration)
{
    /* Da_I = r_A * V / (Q * C_A0) */
    /* = (reaction rate in reactor) / (feed rate of reactant) */
    double denom = feed_flow_rate * feed_concentration;
    if (denom <= 0.0) return 0.0;
    return reaction_rate * volume / denom;
}

double dimless_damkohler_ii(double rate_constant, double feed_concentration,
                              double reaction_order, double characteristic_length,
                              double diffusivity)
{
    /* Da_II = k * C_A0^(n-1) * L^2 / D_AB */
    /* = (reaction rate) / (diffusion rate) */
    if (diffusivity <= 0.0) return 0.0;
    double conc_factor = (reaction_order == 1.0) ? 1.0 :
        pow(feed_concentration, reaction_order - 1.0);
    return rate_constant * conc_factor *
           characteristic_length * characteristic_length / diffusivity;
}

double dimless_damkohler_iii(double heat_of_reaction, double reaction_rate,
                               double characteristic_length, double density,
                               double specific_heat, double velocity,
                               double delta_t)
{
    /* Da_III = (-Delta_H) * r * L / (rho * cp * u * Delta_T) */
    double denom = density * specific_heat * velocity * delta_t;
    if (denom <= 0.0) return 0.0;
    return fabs(heat_of_reaction) * reaction_rate * characteristic_length
           / denom;
}

double dimless_damkohler_iv(double heat_of_reaction, double reaction_rate,
                              double characteristic_length,
                              double thermal_conductivity, double delta_t)
{
    /* Da_IV = (-Delta_H) * r * L^2 / (k * Delta_T) */
    double denom = thermal_conductivity * delta_t;
    if (denom <= 0.0) return 0.0;
    return fabs(heat_of_reaction) * reaction_rate *
           characteristic_length * characteristic_length / denom;
}

double dimless_peclet_heat(double density, double velocity,
                             double characteristic_length,
                             double specific_heat, double thermal_conductivity)
{
    /* Pe_h = Re * Pr = rho * u * L * cp / k */
    if (thermal_conductivity <= 0.0) return 0.0;
    return density * velocity * characteristic_length *
           specific_heat / thermal_conductivity;
}

double dimless_peclet_mass(double velocity, double characteristic_length,
                             double diffusivity)
{
    /* Pe_m = Re * Sc = u * L / D_AB */
    if (diffusivity <= 0.0) return 0.0;
    return velocity * characteristic_length / diffusivity;
}

double dimless_biot(double heat_transfer_coeff,
                      double characteristic_length,
                      double solid_thermal_conductivity)
{
    /* Bi = h * L / k_solid */
    if (solid_thermal_conductivity <= 0.0) return 0.0;
    return heat_transfer_coeff * characteristic_length /
           solid_thermal_conductivity;
}

double dimless_fourier(double thermal_conductivity, double density,
                         double specific_heat, double time,
                         double characteristic_length)
{
    /* Fo = alpha * t / L^2 = k*t/(rho*cp*L^2) */
    double alpha_denom = density * specific_heat;
    if (alpha_denom <= 0.0 || characteristic_length <= 0.0) return 0.0;
    double alpha = thermal_conductivity / alpha_denom;
    return alpha * time / (characteristic_length * characteristic_length);
}

/* ---------------------------------------------------------------------------
 * L5: Buckingham Pi dimensional analysis
 * ------------------------------------------------------------------------- */

int buckingham_pi_analysis(const DimensionalVariable *variables,
                            int n_vars, PiGroup *pi_groups)
{
    if (variables == NULL || pi_groups == NULL || n_vars < 4) {
        return 0;
    }

    /* For stirred tank problems with variables involving M, L, T:
       Number of Pi groups = n_vars - rank_of_dimensional_matrix
       Typically rank = 3 (M, L, T), so n_pi = n_vars - 3 */

    /* Build dimensional matrix (n_vars x 3) */
    /* For simplicity, compute using the Rayleigh method:
       For each Pi group: select 3 repeating variables (include all 3 dimensions),
       then form dimensionless product with remaining (n_vars-3) variables. */

    /* Standard repeating variables for fluid mechanics: rho, N, d (MLT) */
    int n_dim = 3; /* M, L, T */
    int n_pi = n_vars - n_dim;
    if (n_pi > 16 || n_pi <= 0) return 0;

    /* Find repeating variables: rho (M/L^3), N (1/T), d (L) */
    int rho_idx = -1, n_idx = -1, d_idx = -1;
    for (int i = 0; i < n_vars; i++) {
        if (variables[i].name != NULL) {
            if (strstr(variables[i].name, "rho") != NULL ||
                strstr(variables[i].name, "density") != NULL) {
                rho_idx = i;
            } else if (strstr(variables[i].name, "N") != NULL ||
                       strstr(variables[i].name, "speed") != NULL) {
                n_idx = i;
            } else if (strstr(variables[i].name, "d") != NULL ||
                       strstr(variables[i].name, "diameter") != NULL ||
                       strstr(variables[i].name, "length") != NULL) {
                d_idx = i;
            }
        }
    }

    /* For each non-repeating variable, solve linear system for exponents
       to make the product dimensionless */
    int pi_count = 0;
    for (int i = 0; i < n_vars && pi_count < n_pi; i++) {
        if (i == rho_idx || i == n_idx || i == d_idx) continue;

        /* Solve: a*dim(rho) + b*dim(N) + c*dim(d) = -dim(var_i) */
        /* For each dimension (M, L, T):
           a*dim(rho)[M] + b*dim(N)[M] + c*dim(d)[M] = -dim(var_i)[M]  etc. */

        /* rho: M=1, L=-3, T=0; N: M=0, L=0, T=-1; d: M=0, L=1, T=0 */
        /* Solve 3x3 system */
        double a_rho[3] = {1, -3, 0};
        double a_ni[3]  = {0, 0, -1};
        double a_d[3]   = {0, 1, 0};
        double b[3] = {
            (double)(-variables[i].dim_mass),
            (double)(-variables[i].dim_length),
            (double)(-variables[i].dim_time)
        };

        /* Manual 3x3 solve using Cramer's rule */
        double det = a_rho[0]*(a_ni[1]*a_d[2] - a_ni[2]*a_d[1])
                    - a_rho[1]*(a_ni[0]*a_d[2] - a_ni[2]*a_d[0])
                    + a_rho[2]*(a_ni[0]*a_d[1] - a_ni[1]*a_d[0]);

        if (fabs(det) < 1e-12) continue;

        /* Solve for exponents a, b, c */
        double det_a = b[0]*(a_ni[1]*a_d[2] - a_ni[2]*a_d[1])
                      - b[1]*(a_ni[0]*a_d[2] - a_ni[2]*a_d[0])
                      + b[2]*(a_ni[0]*a_d[1] - a_ni[1]*a_d[0]);

        double det_b = a_rho[0]*(b[1]*a_d[2] - b[2]*a_d[1])
                      - a_rho[1]*(b[0]*a_d[2] - b[2]*a_d[0])
                      + a_rho[2]*(b[0]*a_d[1] - b[1]*a_d[0]);

        double det_c = a_rho[0]*(a_ni[1]*b[2] - a_ni[2]*b[1])
                      - a_rho[1]*(a_ni[0]*b[2] - a_ni[2]*b[0])
                      + a_rho[2]*(a_ni[0]*b[1] - a_ni[1]*b[0]);

        double a_exp = det_a / det;
        double b_exp = det_b / det;
        double c_exp = det_c / det;

        /* Store Pi group */
        pi_groups[pi_count].group_name = variables[i].name;
        pi_groups[pi_count].n_variables = 4; /* 3 repeating + this variable */

        /* Compute Pi group value: (rho^a_exp)*(N^b_exp)*(d^c_exp)*var_i */
        double val = 1.0;
        if (rho_idx >= 0)
            val *= pow(variables[rho_idx].symbol_value, a_exp);
        if (n_idx >= 0)
            val *= pow(variables[n_idx].symbol_value, b_exp);
        if (d_idx >= 0)
            val *= pow(variables[d_idx].symbol_value, c_exp);
        val *= variables[i].symbol_value;

        pi_groups[pi_count].value = val;

        /* Store exponents (only 3 repeating + 1 target) */
        memset(pi_groups[pi_count].exponents, 0,
               sizeof(pi_groups[pi_count].exponents));
        if (rho_idx >= 0) pi_groups[pi_count].exponents[rho_idx] = (int)round(a_exp);
        if (n_idx >= 0)   pi_groups[pi_count].exponents[n_idx]   = (int)round(b_exp);
        if (d_idx >= 0)   pi_groups[pi_count].exponents[d_idx]   = (int)round(c_exp);
        pi_groups[pi_count].exponents[i] = 1;

        pi_count++;
    }

    return pi_count;
}

/* ---------------------------------------------------------------------------
 * Utility functions
 * ------------------------------------------------------------------------- */

void dimless_print(const DimensionlessGroupSet *dgs, FILE *stream)
{
    if (dgs == NULL || stream == NULL) return;

    fprintf(stream, "========================================\n");
    fprintf(stream, "  DIMENSIONLESS GROUP REPORT\n");
    fprintf(stream, "========================================\n");
    fprintf(stream, "  Re (mixing):      %12.3e\n", dgs->reynolds_mixing);
    fprintf(stream, "  Fr:               %12.3e\n", dgs->froude);
    fprintf(stream, "  We:               %12.3e\n", dgs->weber);
    fprintf(stream, "  Np:               %12.3f\n", dgs->power_number);
    fprintf(stream, "  Pr:               %12.3f\n", dgs->prandtl);
    fprintf(stream, "  Sc:               %12.3f\n", dgs->schmidt);
    fprintf(stream, "  Nu:               %12.3f\n", dgs->nusselt);
    fprintf(stream, "  Sh:               %12.3f\n", dgs->sherwood);
    fprintf(stream, "  Da_I:             %12.4f\n", dgs->damkohler_i);
    fprintf(stream, "  Da_II:            %12.4f\n", dgs->damkohler_ii);
    fprintf(stream, "  Pe_h:             %12.3e\n", dgs->peclet_heat);
    fprintf(stream, "  Pe_m:             %12.3e\n", dgs->peclet_mass);
    fprintf(stream, "  Bi:               %12.4f\n", dgs->biot_number);
    fprintf(stream, "  Fo:               %12.4f\n", dgs->fourier_number);
    fprintf(stream, "========================================\n");
}

double dimless_typical_power_number(int impeller_type_code,
                                      double reynolds_mixing)
{
    double np_turb;
    switch (impeller_type_code) {
        case 0: np_turb = 5.0;  break;  /* Rushton turbine */
        case 1: np_turb = 1.3;  break;  /* Pitched blade (45 deg) */
        case 2: np_turb = 0.35; break;  /* Marine propeller */
        case 3: np_turb = 2.0;  break;  /* Anchor (laminar use) */
        case 4: np_turb = 0.8;  break;  /* Helical ribbon */
        default: np_turb = 5.0; break;
    }

    if (reynolds_mixing <= 0.0) return np_turb;
    if (reynolds_mixing >= 10000.0) return np_turb;

    /* Transition regime: Np approx constant + 70/Re for Rushton-like */
    if (impeller_type_code == 0) {
        return np_turb + 70.0 / pow(reynolds_mixing, 0.5);
    }
    return np_turb;
}