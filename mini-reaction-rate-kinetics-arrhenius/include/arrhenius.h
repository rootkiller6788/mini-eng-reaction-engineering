/**
 * @file arrhenius.h
 * @brief Core Arrhenius Equation -- Temperature Dependence of Reaction Rates
 *
 * The Arrhenius equation (Svante Arrhenius, 1889):
 *   k(T) = A * exp(-Ea / (R * T))
 *
 * where k=rate constant, A=pre-exponential factor, Ea=activation energy [J/mol],
 * R=universal gas constant=8.314 J/(mol*K), T=absolute temperature [K].
 *
 * Reference: Levenspiel, Chemical Reaction Engineering, 3rd Ed, Ch. 2
 */

#ifndef ARRHENIUS_H
#define ARRHENIUS_H

#include <stddef.h>

#define ARRHENIUS_R_GAS    8.314462618
#define ARRHENIUS_KB       1.380649e-23
#define ARRHENIUS_H_PLANCK 6.62607015e-34
#define ARRHENIUS_NA       6.02214076e23

typedef struct {
    double A;
    double Ea;
    double T_ref;
    int    has_modified;
    double m;
} ArrheniusParams;

typedef struct {
    double k;
    double ln_k;
    double T;
    double T_inv;
} RateConstant;

typedef struct {
    double T;
    double k;
    double ln_k;
    double inv_T;
    double weight;
} KineticPoint;

typedef struct {
    KineticPoint *points;
    size_t        n;
    size_t        capacity;
} KineticDataset;

typedef struct {
    double ln_A;
    double Ea_over_R;
    double A;
    double Ea;
    double r_squared;
    double rmse;
    double A_std_err;
    double Ea_std_err;
    double m_param;
    double cov_lnA_EaR;
    int    n_points;
} ArrheniusFit;

int arrhenius_two_point(double T1, double k1, double T2, double k2, ArrheniusParams *params);
int arrhenius_rate_constant(const ArrheniusParams *params, double T, RateConstant *result);
int arrhenius_sensitivity(const ArrheniusParams *params, double T, double *dlnk_dT, double *doubling_dT);
int arrhenius_inverse_temperature(const ArrheniusParams *params, double k_target, double *T_out);
int arrhenius_acceleration_factor(const ArrheniusParams *params, double T_low, double T_high, double *af);
int arrhenius_scale_rate(double k_ref, double T_ref, double T, double Ea, double *k_out);
double arrhenius_typical_Ea(int reaction_class);
double arrhenius_typical_logA(int reaction_class, int order);
int arrhenius_half_life_temperature(const ArrheniusParams *params, double half_life, double max_T, double *T_out);
int arrhenius_linear_form(const KineticPoint *points, size_t n, double *slope, double *intercept, double *r2);
int arrhenius_collision_theory_check(double A, double sigma_AB, double reduced_mass, double T, int *plausible, double *A_max);
int arrhenius_catalysis_enhancement(double Ea_uncat, double Ea_cat, double T, double *enhancement);
double arrhenius_number(double Ea, double T);
int kinetic_dataset_init(KineticDataset *ds, size_t initial_capacity);
int kinetic_dataset_add(KineticDataset *ds, double T, double k, double weight);
void kinetic_dataset_free(KineticDataset *ds);
int arrhenius_fit_linear(const KineticDataset *ds, ArrheniusFit *fit);
int arrhenius_fit_nonlinear(const KineticDataset *ds, const ArrheniusParams *initial_guess, int max_iter, double tol, ArrheniusFit *fit);
int arrhenius_fit_modified(const KineticDataset *ds, ArrheniusFit *fit, double *m_out);
int arrhenius_predict(const ArrheniusFit *fit, const double *T_array, size_t n, double *k_pred);
int arrhenius_confidence_interval(const ArrheniusFit *fit, double T, double alpha, double *k_lower, double *k_upper);
int arrhenius_shelf_life(const ArrheniusParams *params, double T_stress, double T_storage, double degradation_measured, double t_stress, double *shelf_life_out);
int arrhenius_cstr_residence_time(const ArrheniusParams *params, double T_cstr, double X, double *tau_out);
int arrhenius_pfr_temperature(const ArrheniusParams *params, double X, double tau, double *T_out);
int arrhenius_selectivity(double A1, double Ea1, double A2, double Ea2, double T, double *selectivity);
int arrhenius_optimal_selectivity_temperature(double A1, double Ea1, double A2, double Ea2, double S_target, double *T_opt);
int arrhenius_effectiveness_factor(double Ea, double T_surface, double delta_H_rxn, double k_eff, double C_bulk, double D_eff, double *eta_max);

#endif /* ARRHENIUS_H */
