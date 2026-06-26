/**
 * csr_core.h — Catalytic Surface Reaction: Core Definitions
 *
 * Knowledge coverage:
 *   L1: Surface, active site, coverage, turnover frequency, sticking coefficient
 *   L2: Adsorption types (physisorption/chemisorption), catalyst structure
 *   L3: Engineering quantities: TOF (s⁻¹), site density (sites/m²), coverage (θ)
 *
 * References:
 *   - Levenspiel, "Chemical Reaction Engineering", 3rd ed. (1999), Ch. 22-23
 *   - Ertl, "Reactions at Solid Surfaces" (2009)
 *   - Chorkendorff & Niemantsverdriet, "Concepts of Modern Catalysis" (2003)
 */

#ifndef CSR_CORE_H
#define CSR_CORE_H

#include <stddef.h>
#include <stdint.h>

/* ── L3 Engineering Constants ─────────────────────────────────────── */

/** Avogadro number (mol⁻¹) */
#define CSR_NA 6.02214076e23

/** Boltzmann constant (J/K) */
#define CSR_KB 1.380649e-23

/** Universal gas constant (J/(mol·K)) */
#define CSR_R 8.314462618

/** Planck constant (J·s) */
#define CSR_H 6.62607015e-34

/** Typical metal surface atom density (atoms/m²) for Pt(111) */
#define CSR_SITE_DENSITY_PT111 1.50e19

/** Typical metal surface atom density (atoms/m²) for Ni(111) */
#define CSR_SITE_DENSITY_NI111 1.86e19

/** Typical metal surface atom density (atoms/m²) for Pd(111) */
#define CSR_SITE_DENSITY_PD111 1.53e19

/** Typical metal surface atom density (atoms/m²) for Rh(111) */
#define CSR_SITE_DENSITY_RH111 1.60e19

/** Typical metal surface atom density (atoms/m²) for Fe(110) */
#define CSR_SITE_DENSITY_FE110 1.72e19

/* ── L1: Adsorption Type Enumeration ──────────────────────────────── */

/**
 * csr_adsorption_type_t — Classification of adsorption
 *
 * Physisorption: weak van der Waals forces, ΔH_ads ~ -5 to -40 kJ/mol
 * Chemisorption: chemical bond formation, ΔH_ads ~ -40 to -200 kJ/mol
 * Dissociative: molecule splits upon adsorption (e.g., H₂ → 2H*)
 * Molecular: intact molecular adsorption
 * Competitive: multiple species compete for same sites
 */
typedef enum {
    CSR_ADS_PHYSISORPTION      = 0,
    CSR_ADS_CHEMISORPTION      = 1,
    CSR_ADS_DISSOCIATIVE       = 2,
    CSR_ADS_MOLECULAR          = 3,
    CSR_ADS_COMPETITIVE        = 4,
    CSR_ADS_NONCOMPETITIVE     = 5
} csr_adsorption_type_t;

/* ── L1: Catalyst Structure ───────────────────────────────────────── */

/**
 * csr_surface_site_t — A single catalytic active site type
 *
 * L1 Definition: An active site is a surface ensemble of atoms
 * that catalyzes a specific elementary reaction step.
 */
typedef struct {
    char     site_id[32];
    int      coordination_number;
    double   binding_energy_eV;
} csr_surface_site_t;

/**
 * csr_catalyst_t — Catalyst material definition
 *
 * L1: A catalyst increases reaction rate without being consumed.
 * L2: Provides alternative pathways with lower Ea via surface intermediates.
 * L3: BET area 1-1000 m²/g, site density ~10^19 sites/m², dispersion 0.1-1.0.
 */
typedef struct {
    char     name[64];
    char     active_phase[32];
    char     support_material[32];
    double   bet_surface_area_m2pg;
    double   site_density_m2;
    double   metal_dispersion;
    double   pore_volume_cm3pg;
    double   mean_pore_diameter_nm;
    double   catalyst_mass_g;
} csr_catalyst_t;

/* ── L1: Surface State ────────────────────────────────────────────── */

/**
 * csr_species_coverage_t — Surface coverage state for one species
 *
 * L1: θᵢ = fraction of surface sites occupied by species i, 0 ≤ θᵢ ≤ 1.
 * L3: Typical operating range 0.01-0.99.
 */
typedef struct {
    char     species_name[16];
    double   theta;
    double   binding_energy_eV;
    double   sticking_coeff;
    int      is_molecular;
} csr_species_coverage_t;

/**
 * csr_surface_state_t — Complete surface state
 *
 * L4 Site balance: θ_* + Σθ_i = 1
 */
typedef struct {
    csr_species_coverage_t  *species;
    int                      n_species;
    double                   vacant_fraction;
    double                   temperature_K;
    double                   total_pressure_Pa;
} csr_surface_state_t;

/* ── L1: Turnover Frequency ───────────────────────────────────────── */

/**
 * csr_tof_result_t — Turnover frequency result
 *
 * L1: TOF = molecules converted per active site per second (s⁻¹).
 * L3: NH₃ synthesis Fe: 1-10 s⁻¹, CO oxidation Pt: 0.1-10 s⁻¹.
 */
typedef struct {
    double   tof_s1;
    double   reaction_rate_mol_per_m2_s;
    double   site_density_m2;
    double   apparent_activation_energy_kJ_per_mol;
} csr_tof_result_t;

/* ── L1: Elementary Step ───────────────────────────────────────────── */

typedef enum {
    CSR_STEP_ADSORPTION        = 0,
    CSR_STEP_DESORPTION        = 1,
    CSR_STEP_SURFACE_REACTION  = 2,
    CSR_STEP_DISSOCIATION      = 3,
    CSR_STEP_ASSOCIATION       = 4,
    CSR_STEP_ELEY_RIDEAL       = 5
} csr_step_type_t;

/**
 * csr_elementary_step_t — One elementary surface reaction step
 *
 * L2: Catalytic cycles are composed of elementary steps following TST.
 */
typedef struct {
    int               step_id;
    csr_step_type_t   type;
    char              reactants[64];
    char              products[64];
    double            A_factor_s1;
    double            Ea_kJ_per_mol;
    double            delta_H_kJ_per_mol;
    int               is_reversible;
    int               is_rate_determining;
} csr_elementary_step_t;

/* ── Function Declarations ──────────────────────────────────────── */

void csr_catalyst_init(csr_catalyst_t *cat,
                       const char *name,
                       const char *active_phase,
                       const char *support,
                       double bet_area,
                       double site_density,
                       double dispersion);

void csr_surface_state_init(csr_surface_state_t *state, int n_species);

void csr_surface_state_free(csr_surface_state_t *state);

double csr_site_balance_check(const csr_surface_state_t *state);

double csr_compute_tof(double rate_mol_per_s,
                       double site_density_m2,
                       double active_area_m2);

double csr_impingement_rate(double pressure_Pa,
                            double mass_kg,
                            double temperature_K);

double csr_arrhenius_rate(double A_prefactor,
                          double Ea_kJ_per_mol,
                          double temperature_K);

double csr_arrhenius_ln_linear_fit(const double *T_K,
                                   const double *k_values,
                                   int n,
                                   double *A_out,
                                   double *Ea_out);

double csr_surface_area_active(const csr_catalyst_t *cat);

double csr_total_active_sites(const csr_catalyst_t *cat);

double csr_coverage_from_adsorption_energy(double delta_H_ads_kJ_per_mol,
                                           double pressure_Pa,
                                           double temperature_K,
                                           double reference_pressure_Pa);

#endif /* CSR_CORE_H */
