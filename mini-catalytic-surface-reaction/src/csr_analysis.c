/*
 * csr_analysis.c -- Surface Analysis and Characterization Methods
 *
 * Implements: TPD simulation and analysis, Redhead method,
 * leading edge analysis, chemisorption calculations,
 * TPR/TPO, Sabatier volcano plot, TOF from chemisorption.
 */

#include "csr_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* --- Redhead Desorption Energy --- */

double csr_redhead_desorption_energy(double T_peak_K,
                                     double heating_rate_Kps,
                                     double A_des_s1)
{
    if (T_peak_K <= 0.0 || heating_rate_Kps <= 0.0 || A_des_s1 <= 0.0) return 0.0;
    double ratio = A_des_s1 * T_peak_K / heating_rate_Kps;
    if (ratio <= 0.0) return 0.0;
    double E_des_J_per_mol = CSR_R * T_peak_K * (log(ratio) - 3.64);
    return E_des_J_per_mol / 1000.0;
}

/* --- Redhead Order Analysis --- */

double csr_redhead_order_analysis(const double *coverages,
                                  const double *T_peaks_K,
                                  int n)
{
    if (!coverages || !T_peaks_K || n < 2) return 0.0;

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0;
    int count = 0;

    for (int i = 0; i < n; i++) {
        if (coverages[i] <= 0.0 || T_peaks_K[i] <= 0.0) continue;
        double x = log(coverages[i]);
        double y = T_peaks_K[i];
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_x2 += x * x;
        count++;
    }

    if (count < 2) return 1.0;
    double denom = count * sum_x2 - sum_x * sum_x;
    if (fabs(denom) < 1e-30) return 1.0;

    double slope = (count * sum_xy - sum_x * sum_y) / denom;
    double order = (slope < 0.0) ? 2.0 : ((slope > 0.0) ? 1.0 : 1.5);

    return order;
}

/* --- Leading Edge Analysis --- */

double csr_leading_edge_analysis(const double *temperature_K,
                                 const double *desorption_rate,
                                 int n,
                                 double initial_coverage __attribute__((unused)),
                                 double *E_des_out,
                                 double *A_out)
{
    if (!temperature_K || !desorption_rate || !E_des_out || !A_out || n < 4) {
        if (E_des_out) *E_des_out = 0.0;
        if (A_out) *A_out = 0.0;
        return -1.0;
    }

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0, sum_y2 = 0.0;
    int count = 0;

    for (int i = 0; i < n; i++) {
        if (temperature_K[i] <= 0.0 || desorption_rate[i] <= 0.0) continue;
        double x = 1.0 / temperature_K[i];
        double y = log(desorption_rate[i]);
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_x2 += x * x;
        sum_y2 += y * y;
        count++;
    }

    if (count < 2) {
        *E_des_out = 0.0;
        *A_out = 0.0;
        return -1.0;
    }

    double denom = count * sum_x2 - sum_x * sum_x;
    if (fabs(denom) < 1e-30) {
        *E_des_out = 0.0;
        *A_out = 0.0;
        return -1.0;
    }

    double slope = (count * sum_xy - sum_x * sum_y) / denom;
    double intercept = (sum_y - slope * sum_x) / count;

    *E_des_out = -slope * CSR_R / 1000.0;
    *A_out = exp(intercept);

    double y_mean = sum_y / count;
    double ss_res = 0.0, ss_tot = 0.0;
    for (int i = 0; i < n; i++) {
        if (temperature_K[i] <= 0.0 || desorption_rate[i] <= 0.0) continue;
        double x = 1.0 / temperature_K[i];
        double y = log(desorption_rate[i]);
        double y_pred = slope * x + intercept;
        ss_res += (y - y_pred) * (y - y_pred);
        ss_tot += (y - y_mean) * (y - y_mean);
    }
    return (ss_tot > 1e-30) ? 1.0 - ss_res / ss_tot : 0.0;
}

/* --- TPD Simulation: First Order --- */

void csr_tpd_simulate_first_order(const csr_tpd_params_t *params,
                                  csr_tpd_spectrum_t *spectrum)
{
    if (!params || !spectrum || params->n_points <= 0) return;

    int N = params->n_points;
    double beta = params->heating_rate_Kps;
    double A = params->A_des_s1;
    double E_des_J = params->E_des_kJ_per_mol * 1000.0;
    double dT = (params->T_end_K - params->T_start_K) / (double)(N - 1);

    if (beta <= 0.0 || dT <= 0.0) return;

    double theta = params->initial_coverage;
    spectrum->T_peak_K = params->T_start_K;
    spectrum->peak_rate = 0.0;

    for (int i = 0; i < N; i++) {
        double T = params->T_start_K + i * dT;
        spectrum->temperature_K[i] = T;

        double k_des = A * exp(-E_des_J / (CSR_R * T));
        double rate = k_des * theta;

        spectrum->desorption_rate[i] = rate;
        spectrum->coverage[i] = theta;

        if (rate > spectrum->peak_rate) {
            spectrum->peak_rate = rate;
            spectrum->T_peak_K = T;
        }

        theta -= rate * dT / beta;
        if (theta < 0.0) theta = 0.0;
    }
    spectrum->n_points = N;
}

/* --- TPD Simulation: Second Order --- */

void csr_tpd_simulate_second_order(const csr_tpd_params_t *params,
                                   csr_tpd_spectrum_t *spectrum)
{
    if (!params || !spectrum || params->n_points <= 0) return;

    int N = params->n_points;
    double beta = params->heating_rate_Kps;
    double A = params->A_des_s1;
    double E_des_J = params->E_des_kJ_per_mol * 1000.0;
    double dT = (params->T_end_K - params->T_start_K) / (double)(N - 1);

    if (beta <= 0.0 || dT <= 0.0) return;

    double theta = params->initial_coverage;
    spectrum->T_peak_K = params->T_start_K;
    spectrum->peak_rate = 0.0;

    for (int i = 0; i < N; i++) {
        double T = params->T_start_K + i * dT;
        spectrum->temperature_K[i] = T;

        double k_des = A * exp(-E_des_J / (CSR_R * T));
        double rate = k_des * theta * theta;

        spectrum->desorption_rate[i] = rate;
        spectrum->coverage[i] = theta;

        if (rate > spectrum->peak_rate) {
            spectrum->peak_rate = rate;
            spectrum->T_peak_K = T;
        }

        theta -= rate * dT / beta;
        if (theta < 0.0) theta = 0.0;
    }
    spectrum->n_points = N;
}

/* --- TPD Fit --- */

double csr_tpd_fit(const double *T_K,
                   const double *rate_exp,
                   int n_points,
                   double *E_des_out,
                   double *A_out,
                   double *n_order_out)
{
    if (!T_K || !rate_exp || !E_des_out || !A_out || !n_order_out || n_points < 3) {
        if (E_des_out) *E_des_out = 0.0;
        if (A_out) *A_out = 0.0;
        if (n_order_out) *n_order_out = 0.0;
        return 1e10;
    }

    double best_rms = 1e10;
    double best_E = 100.0, best_A = 1e13, best_n = 1.0;

    for (int iE = 0; iE < 30; iE++) {
        double E_test = 50.0 + iE * 10.0;
        for (int iA = 0; iA < 10; iA++) {
            double A_test = 1e10 * pow(10.0, iA);
            for (int in = 0; in < 3; in++) {
                double n_test = 1.0 + in * 0.5;
                double rms = 0.0;
                for (int i = 0; i < n_points; i++) {
                    double k = A_test * exp(-E_test * 1000.0 / (CSR_R * T_K[i]));
                    double rate_model = k * pow(0.5, n_test);
                    double diff = rate_model - rate_exp[i];
                    rms += diff * diff;
                }
                rms = sqrt(rms / n_points);
                if (rms < best_rms) {
                    best_rms = rms;
                    best_E = E_test;
                    best_A = A_test;
                    best_n = n_test;
                }
            }
        }
    }

    *E_des_out = best_E;
    *A_out = best_A;
    *n_order_out = best_n;

    return best_rms;
}

/* --- TPD Integral Coverage --- */

double csr_tpd_integral_coverage(const csr_tpd_spectrum_t *spectrum)
{
    if (!spectrum || !spectrum->temperature_K || !spectrum->desorption_rate) return 0.0;
    if (spectrum->n_points < 2) return 0.0;

    double integral = 0.0;
    for (int i = 1; i < spectrum->n_points; i++) {
        double dT = spectrum->temperature_K[i] - spectrum->temperature_K[i-1];
        if (dT <= 0.0) continue;
        double avg_rate = (spectrum->desorption_rate[i]
                         + spectrum->desorption_rate[i-1]) / 2.0;
        integral += avg_rate * dT;
    }

    return integral;
}

/* --- Chemisorption Metal Dispersion --- */

double csr_chemisorption_metal_dispersion(double V_chemisorbed_cm3pg,
                                          double SF,
                                          double metal_molar_mass_gpmol,
                                          double metal_loading_wt_frac)
{
    if (metal_molar_mass_gpmol <= 0.0 || metal_loading_wt_frac <= 0.0) return 0.0;

    double V_molar_STP = 22414.0;
    double moles_gas_per_g_cat = V_chemisorbed_cm3pg / V_molar_STP;
    double moles_metal_surface = moles_gas_per_g_cat / SF;
    double moles_metal_total = metal_loading_wt_frac / metal_molar_mass_gpmol;

    if (moles_metal_total <= 0.0) return 0.0;

    double D = moles_metal_surface / moles_metal_total;
    if (D < 0.0) D = 0.0;
    if (D > 1.0) D = 1.0;

    return D;
}

/* --- Crystallite Size --- */

double csr_crystallite_size(double dispersion,
                            double atomic_volume_nm3,
                            double atomic_area_nm2)
{
    if (dispersion <= 0.0 || atomic_area_nm2 <= 0.0) return 0.0;
    return 6.0 * atomic_volume_nm3 / (atomic_area_nm2 * dispersion);
}

/* --- TPR H2 Consumption --- */

double csr_tpr_h2_consumption(double peak_area_arb_units,
                              double calibration_factor_mol_per_unit,
                              double catalyst_mass_g)
{
    if (catalyst_mass_g <= 0.0) return 0.0;
    double moles_H2 = peak_area_arb_units * calibration_factor_mol_per_unit;
    return moles_H2 * 1e6 / catalyst_mass_g;
}

/* --- TOF from Chemisorption --- */

double csr_tof_from_chemisorption(double rate_mol_per_s,
                                  double uptake_mol_per_g,
                                  double catalyst_mass_g)
{
    if (uptake_mol_per_g <= 0.0 || catalyst_mass_g <= 0.0) return 0.0;
    double total_active_sites_mol = uptake_mol_per_g * catalyst_mass_g;
    return rate_mol_per_s / total_active_sites_mol;
}

/* --- Sabatier Volcano Plot --- */

double csr_sabatier_volcano(double delta_H_ads_kJpmol,
                            double Ea_surface_kJpmol,
                            double delta_H_rxn_kJpmol)
{
    double delta_H_opt = 0.5 * (delta_H_rxn_kJpmol + Ea_surface_kJpmol);
    double deviation = delta_H_ads_kJpmol - delta_H_opt;
    double sigma = 50.0;
    double activity = exp(-deviation * deviation / (2.0 * sigma * sigma));
    if (activity > 1.0) activity = 1.0;
    return activity;
}

/* --- TPD Spectrum Allocation --- */

csr_tpd_spectrum_t* csr_tpd_spectrum_alloc(int n_points)
{
    csr_tpd_spectrum_t *spec = (csr_tpd_spectrum_t*)calloc(1, sizeof(csr_tpd_spectrum_t));
    if (!spec) return NULL;
    spec->temperature_K = (double*)calloc(n_points, sizeof(double));
    spec->desorption_rate = (double*)calloc(n_points, sizeof(double));
    spec->coverage = (double*)calloc(n_points, sizeof(double));
    spec->n_points = n_points;
    return spec;
}

/* --- TPD Spectrum Free --- */

void csr_tpd_spectrum_free(csr_tpd_spectrum_t *spectrum)
{
    if (!spectrum) return;
    free(spectrum->temperature_K);
    free(spectrum->desorption_rate);
    free(spectrum->coverage);
    free(spectrum);
}
