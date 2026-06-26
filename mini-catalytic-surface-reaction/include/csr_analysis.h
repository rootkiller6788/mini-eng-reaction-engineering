/**
 * csr_analysis.h — Surface Analysis & Characterization Methods
 *
 * Knowledge coverage:
 *   L1: TPD (Temperature Programmed Desorption), TPR, TPO
 *   L2: Redhead analysis, leading edge analysis
 *   L3: Desorption activation energy, heating rate effects
 *   L4: Polanyi-Wigner equation, Arrhenius desorption
 *   L5: TPD peak fitting, coverage-dependent desorption
 *   L6: Catalyst characterization by TPD
 *   L8: Monte Carlo TPD simulation
 *
 * References:
 *   - Redhead, Vacuum 12:203 (1962)
 *   - King, Surface Science 47:384 (1975)
 *   - Niemantsverdriet, "Spectroscopy in Catalysis" (2007)
 *   - Falconer & Schwarz, Catal. Rev. 25:141 (1983)
 */

#ifndef CSR_ANALYSIS_H
#define CSR_ANALYSIS_H

#include "csr_core.h"

/* ── L1: TPD Experiment ────────────────────────────────────────────── */

/**
 * csr_tpd_params_t — Temperature Programmed Desorption parameters
 *
 * L1 Definition: TPD measures desorption rate as a function of
 * temperature under controlled heating.
 *
 * L3 Quantities:
 *   - Heating rate β: typically 1-50 K/min (0.0167-0.833 K/s)
 *   - Initial coverage θ₀: 0.01-1.0 ML
 *   - Desorption order n: 1 (molecular) or 2 (recombinative)
 *   - Peak temperature T_p: 100-1200 K
 */
typedef struct {
    double   heating_rate_Kps;   /** β, heating rate (K/s)                 */
    double   initial_coverage;   /** θ₀, initial surface coverage          */
    double   desorption_order;   /** n, 1 = first order, 2 = second order  */
    double   A_des_s1;           /** pre-exponential for desorption (s⁻¹)  */
    double   E_des_kJ_per_mol;   /** desorption activation energy (kJ/mol) */
    double   T_start_K;          /** start temperature (K)                 */
    double   T_end_K;            /** end temperature (K)                   */
    int      n_points;           /** number of temperature points          */
} csr_tpd_params_t;

/**
 * csr_tpd_spectrum_t — TPD spectrum result
 */
typedef struct {
    double  *temperature_K;      /** temperature array                     */
    double  *desorption_rate;    /** desorption rate (ML/s)                */
    double  *coverage;           /** remaining coverage                    */
    double   T_peak_K;           /** peak desorption temperature           */
    double   peak_rate;          /** maximum desorption rate               */
    int      n_points;
} csr_tpd_spectrum_t;

/* ── L1: TPR / TPO ─────────────────────────────────────────────────── */

/**
 * csr_tpr_params_t — Temperature Programmed Reduction parameters
 *
 * L1: TPR measures H₂ consumption during catalyst reduction.
 * L3: H₂ consumption ~10-1000 μmol/g, T_peak ~300-1200 K.
 *
 * Used to characterize metal oxide reducibility.
 */
typedef struct {
    double   heating_rate_Kps;
    double   H2_concentration_percent;/** H₂ in carrier gas (%), typically 5-10% */
    double   catalyst_mass_g;
    double   metal_loading_wt_percent;
    double   T_start_K;
    double   T_end_K;
} csr_tpr_params_t;

/**
 * csr_tpo_params_t — Temperature Programmed Oxidation parameters
 *
 * L1: TPO measures O₂ consumption to characterize coke/carbon deposits.
 * L3: Coke burning T_peak ~500-900 K.
 */
typedef struct {
    double   heating_rate_Kps;
    double   O2_concentration_percent;
    double   catalyst_mass_g;
    double   initial_coke_wt_percent;
    double   T_start_K;
    double   T_end_K;
} csr_tpo_params_t;

/* ── L2: Chemisorption ─────────────────────────────────────────────── */

/**
 * csr_chemisorption_result_t — Chemisorption measurement result
 *
 * L2 Concept: Selective chemisorption (H₂, CO, O₂) titrates active metal
 * sites. Used to measure metal dispersion and active surface area.
 *
 * L5 Method:
 *   - H₂ chemisorption: H/M = 1 (one H per surface metal atom)
 *   - CO chemisorption: CO/M = 1 (linear) or 2 (bridged)
 */
typedef struct {
    double   gas_uptake_mol_per_g;   /** chemisorbed gas (mol/g_cat)       */
    double   metal_dispersion;        /** D = M_surface / M_total           */
    double   active_surface_area_m2pg;/** active metal surface area (m²/g)  */
    double   crystallite_size_nm;     /** estimated crystallite size (nm)   */
    double   stoichiometry_factor;    /** adsorbate : metal atom ratio      */
} csr_chemisorption_result_t;

/* ── L5: Redhead Analysis ──────────────────────────────────────────── */

/**
 * csr_redhead_desorption_energy — Redhead peak maximum method
 *
 * L5 Method: For first-order desorption with known pre-exponential:
 *
 *   E_des / (R·T_p) = ln(A·T_p/β) - 3.64
 *
 * Approximate formula (A/β ~ 10⁸-10¹³ K⁻¹):
 *   E_des ≈ R·T_p · [ln(A·T_p/β) - 3.64]
 *
 * @param T_peak_K          peak temperature (K)
 * @param heating_rate_Kps  β (K/s)
 * @param A_des_s1          pre-exponential factor (s⁻¹), typically 10¹³
 * @return                  desorption activation energy (kJ/mol)
 *
 * Complexity: O(1)
 */
double csr_redhead_desorption_energy(double T_peak_K,
                                     double heating_rate_Kps,
                                     double A_des_s1);

/**
 * csr_redhead_order_analysis — Determine desorption order from peak shape
 *
 * L5 Method:
 *   - 1st order: asymmetric peak, T_p independent of θ₀
 *   - 2nd order: symmetric peak, T_p decreases with increasing θ₀
 *
 * @param coverages       array of initial coverages
 * @param T_peaks_K       corresponding peak temperatures
 * @param n               number of measurements
 * @return                estimated desorption order (1.0-2.0)
 *
 * Complexity: O(n)
 */
double csr_redhead_order_analysis(const double *coverages,
                                  const double *T_peaks_K,
                                  int n);

/* ── L5: Leading Edge Analysis ─────────────────────────────────────── */

/**
 * csr_leading_edge_analysis — Extract E_des from leading edge of TPD
 *
 * L5 Method: At low coverage (leading edge), plot ln(rate) vs 1/T.
 * Slope = -E_des/R.
 *
 * Only uses data where coverage has dropped by < 10% to minimize
 * coverage-dependent effects.
 *
 * @param temperature_K    temperature array
 * @param desorption_rate  rate array
 * @param n                number of points
 * @param initial_coverage initial θ₀
 * @param E_des_out        output: desorption energy (kJ/mol)
 * @param A_out            output: pre-exponential factor (s⁻¹)
 * @return                 R² of linear fit
 *
 * Complexity: O(n)
 */
double csr_leading_edge_analysis(const double *temperature_K,
                                 const double *desorption_rate,
                                 int n,
                                 double initial_coverage,
                                 double *E_des_out,
                                 double *A_out);

/* ── TPD Simulation ────────────────────────────────────────────────── */

/**
 * csr_tpd_simulate_first_order — Simulate 1st-order TPD spectrum
 *
 * L4: Polanyi-Wigner equation: r_des = -dθ/dt = A·θ^n·exp(-E_des/(RT))
 *
 * For n=1: dθ/dT = -(A/β)·θ·exp(-E_des/(RT))
 *
 * Solved by numerical integration (Euler method).
 *
 * @param params     TPD parameters
 * @param spectrum   output spectrum (must pre-allocate with n_points)
 *
 * Complexity: O(n_points)
 */
void csr_tpd_simulate_first_order(const csr_tpd_params_t *params,
                                  csr_tpd_spectrum_t *spectrum);

/**
 * csr_tpd_simulate_second_order — Simulate 2nd-order TPD spectrum
 *
 * For n=2: dθ/dT = -(A/β)·θ²·exp(-E_des/(RT))
 *
 * (Recombinative desorption: 2H* → H₂(g) + 2*)
 *
 * Complexity: O(n_points)
 */
void csr_tpd_simulate_second_order(const csr_tpd_params_t *params,
                                   csr_tpd_spectrum_t *spectrum);

/**
 * csr_tpd_fit — Fit TPD spectrum to extract kinetic parameters
 *
 * L5 Method: Non-linear least squares fitting of Polanyi-Wigner
 * equation to experimental TPD data.
 *
 * Uses grid search + gradient descent on (E_des, A, n).
 *
 * @param T_K          experimental temperature array
 * @param rate_exp     experimental desorption rate array
 * @param n_points     number of data points
 * @param E_des_out    output: activation energy (kJ/mol)
 * @param A_out        output: pre-exponential (s⁻¹)
 * @param n_order_out  output: desorption order
 * @return             RMS error of fit
 *
 * Complexity: O(n_grid_points · n_points)
 */
double csr_tpd_fit(const double *T_K,
                   const double *rate_exp,
                   int n_points,
                   double *E_des_out,
                   double *A_out,
                   double *n_order_out);

/**
 * csr_tpd_integral_coverage — Compute coverage from integrated TPD area
 *
 * θ₀ = (1/β) · ∫ r_des(T) dT (from T_start to T_end)
 *
 * @param spectrum  TPD spectrum
 * @return          initial coverage θ₀
 *
 * Complexity: O(n_points)
 */
double csr_tpd_integral_coverage(const csr_tpd_spectrum_t *spectrum);

/* ── L2: Chemisorption Calculations ────────────────────────────────── */

/**
 * csr_chemisorption_metal_dispersion — Calculate metal dispersion
 *
 * D = (V_chemisorbed · M · SF) / (m_cat · w_metal · V_molar)
 *
 * @param V_chemisorbed_cm3pg  chemisorbed gas volume (cm³ STP/g_cat)
 * @param SF                   stoichiometry factor (H/M, CO/M ratio)
 * @param metal_molar_mass_gpmol metal atomic mass (g/mol)
 * @param metal_loading_wt_frac metal weight fraction in catalyst
 * @return                     metal dispersion (0-1)
 *
 * Complexity: O(1)
 */
double csr_chemisorption_metal_dispersion(double V_chemisorbed_cm3pg,
                                          double SF,
                                          double metal_molar_mass_gpmol,
                                          double metal_loading_wt_frac);

/**
 * csr_crystallite_size — Estimate crystallite size from dispersion
 *
 * L5: d (nm) ≈ 6 · (V_atom / A_atom) / D  (for spherical particles)
 * For most metals: d(nm) ≈ 1.0 / D
 *
 * @param dispersion       metal dispersion (0-1)
 * @param atomic_volume_nm3 atomic volume (nm³)
 * @param atomic_area_nm2   atomic surface area (nm²)
 * @return                  crystallite diameter (nm)
 *
 * Complexity: O(1)
 */
double csr_crystallite_size(double dispersion,
                            double atomic_volume_nm3,
                            double atomic_area_nm2);

/**
 * csr_tpr_h2_consumption — Compute H₂ consumption from TPR peak area
 *
 * L5 Method: Total H₂ consumed = integrated TCD signal area.
 * Calibrated against known standards (e.g., CuO reduction).
 *
 * @param peak_area_arb_units  Integrated TPR peak area
 * @param calibration_factor_mol_per_unit
 * @param catalyst_mass_g
 * @return                     H₂ consumption (μmol/g_cat)
 *
 * Complexity: O(1)
 */
double csr_tpr_h2_consumption(double peak_area_arb_units,
                              double calibration_factor_mol_per_unit,
                              double catalyst_mass_g);

/**
 * csr_tof_from_chemisorption — Compute TOF using chemisorption site count
 *
 * L5: TOF = reaction_rate (mol/s) / (N_active_sites / NA)
 * N_active_sites from chemisorption measurement.
 *
 * @param rate_mol_per_s      measured reaction rate (mol/s)
 * @param uptake_mol_per_g    chemisorption uptake (mol/g)
 * @param catalyst_mass_g     catalyst mass (g)
 * @return                    TOF (s⁻¹)
 *
 * Complexity: O(1)
 */
double csr_tof_from_chemisorption(double rate_mol_per_s,
                                  double uptake_mol_per_g,
                                  double catalyst_mass_g);

/* ── L8: Sabatier Volcano Analysis ─────────────────────────────────── */

/**
 * csr_sabatier_volcano — Sabatier volcano plot model
 *
 * L2 Concept: Sabatier principle — optimum catalyst binds intermediates
 * neither too weakly nor too strongly.
 *
 * L8: Volcano relationship between catalytic activity and
 * adsorption energy.
 *
 * For a two-step mechanism A₂ + 2* ⇌ 2A* → products:
 *   TOF ∝ k₂ · θ_A²
 * At optimum: ΔH_ads,opt = ½·(ΔH_rxn + Ea₂)
 *
 * @param delta_H_ads_kJpmol  adsorption enthalpy of key intermediate
 * @param Ea_surface_kJpmol   activation energy of RDS
 * @param delta_H_rxn_kJpmol  overall reaction enthalpy
 * @return                    relative activity (arbitrary units, max = 1)
 *
 * Complexity: O(1)
 */
double csr_sabatier_volcano(double delta_H_ads_kJpmol,
                            double Ea_surface_kJpmol,
                            double delta_H_rxn_kJpmol);

csr_tpd_spectrum_t* csr_tpd_spectrum_alloc(int n_points);
void csr_tpd_spectrum_free(csr_tpd_spectrum_t *spectrum);

#endif
