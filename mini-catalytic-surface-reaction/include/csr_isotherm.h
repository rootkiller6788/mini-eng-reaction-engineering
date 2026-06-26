/**
 * csr_isotherm.h — Adsorption Isotherms for Catalytic Surfaces
 *
 * Knowledge coverage:
 *   L1: Langmuir isotherm, BET isotherm, Freundlich, Temkin
 *   L2: Monolayer vs multilayer adsorption, competitive adsorption
 *   L3: Monolayer capacity (mol/g), BET C constant, heat of adsorption
 *   L4: Equilibrium between gas phase and surface phase
 *   L5: Isotherm fitting methods, linearization techniques
 *
 * References:
 *   - Langmuir, JACS 40:1361 (1918)
 *   - Brunauer, Emmett, Teller, JACS 60:309 (1938)
 *   - Freundlich, Z. Phys. Chem. 57:385 (1907)
 *   - Do, "Adsorption Analysis: Equilibria and Kinetics" (1998)
 */

#ifndef CSR_ISOTHERM_H
#define CSR_ISOTHERM_H

#include "csr_core.h"

/* ── L1: Isotherm Type ─────────────────────────────────────────────── */

typedef enum {
    CSR_ISO_LANGMUIR            = 0,
    CSR_ISO_LANGMUIR_DISSOC     = 1,
    CSR_ISO_LANGMUIR_COMPET     = 2,
    CSR_ISO_BET                 = 3,
    CSR_ISO_FREUNDLICH          = 4,
    CSR_ISO_TEMKIN              = 5,
    CSR_ISO_SIPS                = 6,
    CSR_ISO_TOTH                = 7
} csr_isotherm_type_t;

/* ── L1: Isotherm Parameters ───────────────────────────────────────── */

/**
 * csr_langmuir_params_t — Langmuir isotherm parameters
 *
 * L1: θ = K·P / (1 + K·P)
 * K = equilibrium constant, depends on ΔH_ads and T
 * K = K₀ · exp(-ΔH_ads/(R·T))
 */
typedef struct {
    double   K_eq_Pa1;           /** equilibrium constant (Pa⁻¹)          */
    double   q_mono_mol_per_g;   /** monolayer saturation capacity (mol/g) */
    double   delta_H_ads_kJ_per_mol;
} csr_langmuir_params_t;

/**
 * csr_langmuir_competitive_params_t — Competitive Langmuir
 *
 * L2: θ_A = K_A·P_A / (1 + K_A·P_A + K_B·P_B)
 * Multiple species compete for the same sites.
 */
typedef struct {
    int      n_species;
    double  *K_eq_Pa1;          /** array of equilibrium constants        */
    double  *P_Pa;              /** array of partial pressures            */
    double   q_mono_mol_per_g;
} csr_langmuir_competitive_params_t;

/**
 * csr_bet_params_t — BET isotherm parameters
 *
 * L1: V/V_mono = C·(P/P₀) / [(1-P/P₀)(1-P/P₀ + C·(P/P₀))]
 *
 * L2: Multilayer physical adsorption. First layer: heat of adsorption ΔH₁.
 * Subsequent layers: heat of liquefaction ΔH_L.
 * C ≈ exp((ΔH₁ - ΔH_L)/(RT))
 *
 * L3: C typically 10-200 for N₂ on oxides at 77 K.
 */
typedef struct {
    double   V_mono_cm3_per_g;  /** monolayer volume (cm³ STP/g)         */
    double   C;                  /** BET C constant (dimensionless)        */
    double   P0_Pa;             /** saturation vapor pressure (Pa)        */
} csr_bet_params_t;

/**
 * csr_freundlich_params_t — Freundlich isotherm parameters
 *
 * L1: q = K_F · P^(1/n)
 * Empirical model for heterogeneous surfaces.
 * n > 1: favorable adsorption
 * L3: n typically 1-10.
 */
typedef struct {
    double   K_F;               /** Freundlich constant                   */
    double   n;                 /** heterogeneity factor (>1, typically 1-10) */
} csr_freundlich_params_t;

/**
 * csr_temkin_params_t — Temkin isotherm parameters
 *
 * L2: θ = (RT/ΔQ) · ln(K₀·P)
 * Assumes linear decrease in adsorption heat with coverage.
 * ΔQ = initial heat minus heat at full coverage.
 */
typedef struct {
    double   K0_Pa1;            /** equilibrium constant at zero coverage */
    double   delta_Q_kJ_per_mol;/** heat of adsorption variation (kJ/mol) */
} csr_temkin_params_t;

/**
 * csr_sips_params_t — Sips (Langmuir-Freundlich) isotherm
 *
 * L5: q/q_mono = (K·P)^n / (1 + (K·P)^n)
 * Combines Langmuir (n=1) and Freundlich features for heterogeneous surfaces.
 */
typedef struct {
    double   K_Pa1;
    double   n;
    double   q_mono_mol_per_g;
} csr_sips_params_t;

/* ── Function Declarations ──────────────────────────────────────── */

/**
 * csr_langmuir_coverage — Compute Langmuir coverage
 *
 * @param K_eq  equilibrium constant (Pa⁻¹)
 * @param P     gas pressure (Pa)
 * @return      fractional coverage θ (0-1)
 *
 * Complexity: O(1)
 */
double csr_langmuir_coverage(double K_eq, double P);

/**
 * csr_langmuir_dissociative_coverage — Dissociative Langmuir
 *
 * L2: θ = sqrt(K·P) / (1 + sqrt(K·P))
 * For diatomic molecules that dissociate on adsorption (H₂, O₂, N₂).
 *
 * Complexity: O(1)
 */
double csr_langmuir_dissociative_coverage(double K_eq, double P);

/**
 * csr_langmuir_competitive — Competitive Langmuir for n species
 *
 * θ_i = K_i·P_i / (1 + Σ K_j·P_j)
 *
 * @param params  competitive parameters
 * @param i       species index
 * @return        coverage of species i
 *
 * Complexity: O(n_species)
 */
double csr_langmuir_competitive(const csr_langmuir_competitive_params_t *params,
                                int i);

/**
 * csr_langmuir_competitive_vacant — Vacant site fraction
 *
 * θ_* = 1 / (1 + Σ K_j·P_j)
 *
 * Complexity: O(n_species)
 */
double csr_langmuir_competitive_vacant(const csr_langmuir_competitive_params_t *params);

/**
 * csr_bet_volume — BET isotherm: adsorbed volume vs pressure
 *
 * L1: V = V_mono·C·(P/P₀) / [(1-P/P₀)(1-P/P₀+C·(P/P₀))]
 *
 * @param params  BET parameters
 * @param P_Pa    pressure (Pa)
 * @return        adsorbed volume (cm³ STP/g)
 *
 * Complexity: O(1)
 */
double csr_bet_volume(const csr_bet_params_t *params, double P_Pa);

/**
 * csr_bet_surface_area — Compute surface area from BET monolayer volume
 *
 * L5 Method: S_BET = V_mono · NA · A_cross / V_molar
 *
 * @param V_mono_cm3_per_g  monolayer volume (cm³ STP/g)
 * @param cross_section_m2  adsorbate cross-sectional area (m²)
 *                          N₂: 1.62e-19 m², Kr: 2.10e-19 m², Ar: 1.38e-19 m²
 * @return                  BET surface area (m²/g)
 *
 * Complexity: O(1)
 */
double csr_bet_surface_area(double V_mono_cm3_per_g, double cross_section_m2);

/**
 * csr_freundlich_loading — Freundlich isotherm loading
 *
 * @param params  Freundlich parameters
 * @param P_Pa    pressure (Pa)
 * @return        adsorbed amount (mol/g)
 *
 * Complexity: O(1)
 */
double csr_freundlich_loading(const csr_freundlich_params_t *params,
                              double P_Pa);

/**
 * csr_temkin_coverage — Temkin isotherm coverage
 *
 * @param params  Temkin parameters
 * @param P_Pa    pressure (Pa)
 * @param T_K     temperature (K)
 * @return        fractional coverage θ
 *
 * Complexity: O(1)
 */
double csr_temkin_coverage(const csr_temkin_params_t *params,
                           double P_Pa,
                           double T_K);

/**
 * csr_sips_loading — Sips (Langmuir-Freundlich) isotherm
 *
 * Complexity: O(1)
 */
double csr_sips_loading(const csr_sips_params_t *params, double P_Pa);

/**
 * csr_equilibrium_constant — Temperature-dependent equilibrium constant
 *
 * L4: K(T) = K₀ · exp(-ΔH_ads/(R·T))
 *
 * @param K0_Pa1                pre-exponential factor (Pa⁻¹)
 * @param delta_H_kJ_per_mol    adsorption enthalpy (kJ/mol, negative for exothermic)
 * @param T_K                   temperature (K)
 * @return                      equilibrium constant K(T)
 *
 * Complexity: O(1)
 */
double csr_equilibrium_constant(double K0_Pa1,
                                double delta_H_kJ_per_mol,
                                double T_K);

/**
 * csr_langmuir_linear_fit — Linear regression for Langmuir isotherm
 *
 * L5 Method: Transform to P/V = 1/(K·V_mono) + P/V_mono
 * Fit P/V vs P to get V_mono (from slope) and K (from intercept).
 *
 * @param P_Pa        pressure array (Pa)
 * @param V_cm3pg     volume adsorbed array (cm³/g)
 * @param n           number of data points
 * @param V_mono_out  output: monolayer volume (cm³/g)
 * @param K_out       output: equilibrium constant (Pa⁻¹)
 * @param R2_out      output: R² of fit
 *
 * Complexity: O(n)
 */
void csr_langmuir_linear_fit(const double *P_Pa,
                             const double *V_cm3pg,
                             int n,
                             double *V_mono_out,
                             double *K_out,
                             double *R2_out);

/**
 * csr_bet_linear_fit — BET linear regression
 *
 * L5 Method: Transform to (P/P₀)/(V·(1-P/P₀)) = 1/(V_mono·C) + (C-1)/(V_mono·C)·(P/P₀)
 * Linear region valid for 0.05 < P/P₀ < 0.35.
 *
 * @param P_rel       relative pressure array (P/P₀)
 * @param V_cm3pg     volume adsorbed array (cm³/g)
 * @param n           number of data points
 * @param V_mono_out  output: monolayer volume (cm³/g)
 * @param C_out       output: BET C constant
 * @param R2_out      output: R²
 *
 * Complexity: O(n)
 */
void csr_bet_linear_fit(const double *P_rel,
                        const double *V_cm3pg,
                        int n,
                        double *V_mono_out,
                        double *C_out,
                        double *R2_out);

/**
 * csr_isosteric_heat — Isosteric heat of adsorption from Clausius-Clapeyron
 *
 * L5 Method: q_st = R·(∂ln(P)/∂(1/T))_θ
 * Using two isotherms at different temperatures.
 *
 * @param P1_Pa, P2_Pa  pressures at same coverage, two temperatures
 * @param T1_K, T2_K    temperatures
 * @return              isosteric heat (kJ/mol, positive for exothermic)
 *
 * Complexity: O(1)
 */
double csr_isosteric_heat(double P1_Pa, double P2_Pa,
                          double T1_K, double T2_K);

#endif /* CSR_ISOTHERM_H */
