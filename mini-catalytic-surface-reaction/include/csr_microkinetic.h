/**
 * csr_microkinetic.h — Microkinetic Modeling of Catalytic Reactions
 *
 * Knowledge coverage:
 *   L5: Full microkinetic model construction and solution
 *   L6: Reaction network analysis, steady-state solving
 *   L7: Ammonia synthesis, CO oxidation, ethylene epoxidation
 *   L8: Coverage-dependent activation energies, lateral interactions
 *
 * References:
 *   - Dumesic et al., "The Microkinetics of Heterogeneous Catalysis" (1993)
 *   - Stoltze, "Microkinetic Simulation of Catalytic Reactions" (2000)
 *   - Norskov et al., J. Catal. 209:275 (2002)
 */

#ifndef CSR_MICROKINETIC_H
#define CSR_MICROKINETIC_H

#include "csr_core.h"
#include "csr_kinetics.h"

/* ── L5: Microkinetic Model Structure ──────────────────────────────── */

/** Maximum number of elementary steps in a microkinetic model */
#define CSR_MKM_MAX_STEPS 64

/** Maximum number of surface species */
#define CSR_MKM_MAX_SPECIES 32

/** Maximum number of gas-phase species */
#define CSR_MKM_MAX_GAS 16

/**
 * csr_mkm_species_t — A chemical species in the microkinetic model
 */
typedef struct {
    char     name[16];
    int      is_surface;         /** 1 = surface species, 0 = gas-phase    */
    int      is_gas;             /** 1 = gas-phase species                 */
    double   mass_amu;           /** molecular mass (amu)                  */
    double   symmetry_number;    /** rotational symmetry number            */
    double   gas_phase_energy_eV;/** DFT-calculated or exp. energy (eV)    */
} csr_mkm_species_t;

/**
 * csr_mkm_reaction_t — A reaction in the microkinetic model
 *
 * Each reaction is a reversible elementary step with forward and reverse
 * rate constants computed from transition state theory.
 *
 * L8: Coverage-dependent activation energy:
 *   Ea(θ) = Ea₀ + Σ ε_ij · θ_j
 * where ε_ij are lateral interaction parameters.
 */
typedef struct {
    int      reaction_id;
    char     equation[128];       /** stoichiometric equation string        */
    int      reactant_ids[4];     /** species indices, -1 = vacant site    */
    double   reactant_stoich[4];  /** stoichiometric coefficients (positive)*/
    int      n_reactants;
    int      product_ids[4];
    double   product_stoich[4];
    int      n_products;
    double   A_forward_s1;        /** forward pre-exponential (s⁻¹)        */
    double   Ea_forward_eV;       /** forward activation energy (eV)        */
    double   A_reverse_s1;        /** reverse pre-exponential (s⁻¹)        */
    double   Ea_reverse_eV;       /** reverse activation energy (eV)        */
    double   delta_E_eV;          /** reaction energy ΔE = E_products - E_reactants */
    double   lateral_interaction[CSR_MKM_MAX_SPECIES]; /** ε_ij (eV)       */
} csr_mkm_reaction_t;

/**
 * csr_mkm_model_t — Complete microkinetic model
 */
typedef struct {
    csr_mkm_species_t   species[CSR_MKM_MAX_SPECIES];
    int                 n_species;
    csr_mkm_reaction_t  reactions[CSR_MKM_MAX_STEPS];
    int                 n_reactions;
    double              coverages[CSR_MKM_MAX_SPECIES];
    double              gas_pressures_Pa[CSR_MKM_MAX_GAS];
    int                 n_gas_species;
    double              temperature_K;
    double              site_density_m2;
    double              total_pressure_Pa;
} csr_mkm_model_t;

/* ── L5: Steady-State Solver ───────────────────────────────────────── */

/**
 * csr_mkm_steady_state_solve — Solve microkinetic model to steady state
 *
 * L5 Method: Newton iteration to solve dθ_i/dt = 0 for all surface species.
 * Uses site balance Σθ_i + θ_* = 1.
 *
 * Stoichiometric matrix method:
 *   dθ_i/dt = Σ ν_ij · r_j  where ν_ij is stoichiometric coefficient
 *   and r_j is net rate of reaction j.
 *
 * @param model       microkinetic model (updated with steady-state coverages)
 * @param max_iter    maximum Newton iterations (typically 100)
 * @param tolerance   convergence tolerance (e.g., 1e-8)
 * @return            0 = converged, 1 = max iterations exceeded, -1 = error
 *
 * Complexity: O(n_species² · max_iter)
 */
int csr_mkm_steady_state_solve(csr_mkm_model_t *model,
                               int max_iter,
                               double tolerance);

/**
 * csr_mkm_net_rate — Compute net reaction rate for one step
 *
 * r_net,j = k_fwd,j · Π θ_reactant^ν - k_rev,j · Π θ_product^ν
 *
 * @param model     microkinetic model (coverages must be set)
 * @param step_id   reaction index
 * @return          net rate (s⁻¹ per site)
 *
 * Complexity: O(1)
 */
double csr_mkm_net_rate(const csr_mkm_model_t *model, int step_id);

/**
 * csr_mkm_rate_constant — Compute temperature-dependent rate constant
 *
 * k(T) = A · (k_B·T/h) · exp(-Ea/(k_B·T))
 * Using transition state theory prefactor.
 *
 * Complexity: O(1)
 */
double csr_mkm_rate_constant(double A_prefactor,
                             double Ea_eV,
                             double T_K);

/**
 * csr_mkm_degree_of_rate_control — Campbell's degree of rate control for MKM
 *
 * L5 Method: X_RC,i = (k_i/r) · (∂r/∂k_i)
 * Numerical differentiation by perturbing each forward rate constant.
 *
 * @param model     microkinetic model at steady state
 * @param target_id reaction for which to compute rate control
 * @param X_RC_out  output array of size n_reactions
 * @param delta     perturbation fraction (e.g., 0.01 for 1%)
 *
 * Complexity: O(n_reactions · n_species² · max_iter)
 */
void csr_mkm_degree_of_rate_control(const csr_mkm_model_t *model,
                                    int target_id,
                                    double *X_RC_out,
                                    double delta);

/**
 * csr_mkm_coverage_dependent_Ea — Coverage-dependent activation energy
 *
 * L8 Method: Ea_i(θ) = Ea_i₀ + Σ_j ε_ij · θ_j
 * Accounts for lateral interactions between adsorbates.
 *
 * @param reaction   reaction with lateral interaction parameters
 * @param coverages  current surface coverages
 * @param n_species  number of surface species
 * @return           effective activation energy (eV)
 *
 * Complexity: O(n_species)
 */
double csr_mkm_coverage_dependent_Ea(const csr_mkm_reaction_t *reaction,
                                     const double *coverages,
                                     int n_species);

/**
 * csr_mkm_tof — Compute turnover frequency from microkinetic model
 *
 * L3/L5: TOF = rate of product formation per active site.
 * For a catalytic cycle, TOF is the net rate of the reaction
 * that regenerates the catalyst.
 *
 * @param model            microkinetic model (steady-state coverages set)
 * @param product_step_id  reaction step that produces the desired product
 * @return                 TOF (s⁻¹)
 *
 * Complexity: O(1)
 */
double csr_mkm_tof(const csr_mkm_model_t *model, int product_step_id);

/**
 * csr_mkm_apparent_Ea — Compute apparent activation energy from MKM
 *
 * L5 Method: Ea_app = -R · d(ln TOF) / d(1/T)
 * Numerical differentiation using two nearby temperatures.
 *
 * @param model   microkinetic model at steady state
 * @param T1_K    temperature 1
 * @param T2_K    temperature 2 (close to T1)
 * @return        apparent activation energy (kJ/mol)
 *
 * Complexity: O(n_species² · max_iter)
 */
double csr_mkm_apparent_Ea(csr_mkm_model_t *model,
                           double T1_K,
                           double T2_K);

/**
 * csr_mkm_reaction_orders — Compute reaction orders from MKM
 *
 * L5 Method: α_i = (∂ ln r / ∂ ln P_i)
 * Numerical differentiation by perturbing gas pressure of species i.
 *
 * @param model     microkinetic model at steady state
 * @param target_id reaction step defining the rate
 * @param gas_id    gas species index
 * @param delta     perturbation fraction
 * @return          reaction order with respect to gas species
 *
 * Complexity: O(n_species² · max_iter)
 */
double csr_mkm_reaction_order(csr_mkm_model_t *model,
                              int target_id,
                              int gas_id,
                              double delta);

/**
 * csr_mkm_surface_energy — Compute mean-field surface energy
 *
 * L8: E_surface = Σ θ_i · E_ads,i + ½ Σ Σ ε_ij · θ_i · θ_j
 * Includes coverage-dependent lateral interaction energy.
 *
 * @param coverages  surface coverages
 * @param E_ads_eV   adsorption energies (eV) for each species
 * @param epsilon_eV lateral interaction matrix (eV), n_species × n_species
 * @param n_species  number of surface species
 * @return           mean-field surface energy (eV per site)
 *
 * Complexity: O(n_species²)
 */
double csr_mkm_surface_energy(const double *coverages,
                              const double *E_ads_eV,
                              const double *epsilon_eV,
                              int n_species);

#endif /* CSR_MICROKINETIC_H */
