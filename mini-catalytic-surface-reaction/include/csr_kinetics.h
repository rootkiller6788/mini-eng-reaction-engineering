/**
 * csr_kinetics.h — Catalytic Surface Reaction Kinetics
 *
 * Knowledge coverage:
 *   L1: Langmuir-Hinshelwood (LH), Eley-Rideal (ER), Mars-van Krevelen (MvK)
 *   L2: Rate-determining step, most abundant surface intermediate (MASI)
 *   L3: Rate constants on surfaces, activation energies
 *   L4: Surface mass balances, steady-state approximation
 *   L5: LH rate law derivation, apparent activation energy
 *
 * References:
 *   - Levenspiel, Ch. 23: Fluid-Solid Reactions, Catalysis
 *   - Ertl, "Reactions at Solid Surfaces" (2009)
 *   - Chorkendorff & Niemantsverdriet (2003), Ch. 5-7
 *   - Hougen & Watson, "Chemical Process Principles" (1947)
 */

#ifndef CSR_KINETICS_H
#define CSR_KINETICS_H

#include "csr_core.h"
#include "csr_isotherm.h"

/* ── Mechanism Type ────────────────────────────────────────────────── */

typedef enum {
    CSR_MECH_LANGMUIR_HINSHELWOOD = 0,
    CSR_MECH_ELEY_RIDEAL          = 1,
    CSR_MECH_MARS_VAN_KREVELEN   = 2,
    CSR_MECH_HOUGEN_WATSON       = 3,
    CSR_MECH_POWER_LAW            = 4
} csr_mechanism_type_t;

/* ── L1: Langmuir-Hinshelwood Mechanism ────────────────────────────── */

/**
 * csr_lh_params_t — Langmuir-Hinshelwood kinetic parameters
 *
 * L1/L2: Both reactants adsorb on the surface, then surface reaction
 * occurs between adsorbed species. The rate-determining step is the
 * surface reaction between A* and B*.
 *
 * Mechanism:
 *   1. A(g) + * ⇌ A*        (adsorption equilibrium, K_A)
 *   2. B(g) + * ⇌ B*        (adsorption equilibrium, K_B)
 *   3. A* + B* → C(g) + 2*  (surface reaction, k_s, rate-determining)
 *
 * Rate law (competitive adsorption, surface reaction RDS):
 *   r = k_s · K_A·K_B·P_A·P_B / (1 + K_A·P_A + K_B·P_B)²
 *
 * L3: k_s ~ 10¹-10⁶ s⁻¹, Ea_s ~ 40-150 kJ/mol
 */
typedef struct {
    double   k_surface_s1;        /** surface reaction rate constant (s⁻¹) */
    double   Ea_surface_kJ_per_mol;
    double   K_A_Pa1;             /** adsorption equilibrium, species A    */
    double   K_B_Pa1;             /** adsorption equilibrium, species B    */
    double   delta_H_A_kJ_per_mol;/** adsorption enthalpy A                */
    double   delta_H_B_kJ_per_mol;/** adsorption enthalpy B                */
    int      is_dissociative_A;   /** 1 if A adsorbs dissociatively        */
    int      is_dissociative_B;
} csr_lh_params_t;

/**
 * csr_lh_dual_site_params_t — LH with two distinct site types
 *
 * L2 Concept: A adsorbs on site type 1, B on site type 2.
 * Rate: r = k_s·K_A·P_A·K_B·P_B / [(1+K_A·P_A)(1+K_B·P_B)]
 * No competition between A and B for sites.
 */
typedef struct {
    double   k_surface_s1;
    double   Ea_surface_kJ_per_mol;
    double   K_A_Pa1;
    double   K_B_Pa1;
} csr_lh_dual_site_params_t;

/* ── L1: Eley-Rideal Mechanism ─────────────────────────────────────── */

/**
 * csr_er_params_t — Eley-Rideal kinetic parameters
 *
 * L1/L2: One reactant adsorbs, the other reacts directly from gas phase.
 *
 * Mechanism:
 *   1. A(g) + * ⇌ A*        (adsorption equilibrium, K_A)
 *   2. B(g) + A* → C(g) + * (direct reaction, k_er, rate-determining)
 *
 * Rate law:
 *   r = k_er · K_A·P_A·P_B / (1 + K_A·P_A)
 *
 * L3: ER is less common than LH but important for H-atom reactions.
 */
typedef struct {
    double   k_er_s1;             /** ER rate constant (s⁻¹)               */
    double   Ea_er_kJ_per_mol;
    double   K_A_Pa1;             /** equilibrium constant for adsorbed A  */
    double   delta_H_A_kJ_per_mol;
} csr_er_params_t;

/* ── L1: Mars-van Krevelen Mechanism ───────────────────────────────── */

/**
 * csr_mvk_params_t — Mars-van Krevelen (redox) kinetic parameters
 *
 * L1/L2: The catalyst lattice oxygen participates in the reaction.
 * Hydrocarbon is oxidized by lattice oxygen, then gas-phase O₂
 * replenishes the oxygen vacancy.
 *
 * Mechanism:
 *   1. RH + [O]_lattice → products + [ ]_vacancy  (reduction, k_red)
 *   2. O₂ + 2[ ]_vacancy → 2[O]_lattice            (oxidation, k_ox)
 *
 * Rate law (steady-state):
 *   r = k_red·k_ox·P_RH·P_O2 / (k_red·P_RH + α·k_ox·P_O2)
 *
 * L3: Typical for V₂O₅, MoO₃, BiMoO catalysts in selective oxidation.
 */
typedef struct {
    double   k_red_s1;            /** reduction rate constant (s⁻¹)        */
    double   Ea_red_kJ_per_mol;
    double   k_ox_Pa1s1;          /** oxidation rate constant (Pa⁻¹s⁻¹)    */
    double   Ea_ox_kJ_per_mol;
    double   alpha;               /** stoichiometric coefficient            */
    double   oxygen_coverage;     /** θ_O, fraction of oxidized sites      */
} csr_mvk_params_t;

/* ── L5: Apparent Kinetics ─────────────────────────────────────────── */

/**
 * csr_apparent_params_t — Apparent (power-law) kinetic parameters
 *
 * L5 Method: When the full mechanism is unknown, use empirical power-law:
 *   r = k_app · P_A^α · P_B^β
 *
 * k_app = A_app · exp(-Ea_app/(RT))
 */
typedef struct {
    double   A_app;               /** apparent pre-exponential factor      */
    double   Ea_app_kJ_per_mol;
    double   order_A;             /** reaction order w.r.t. A              */
    double   order_B;             /** reaction order w.r.t. B              */
    double   order_C;             /** order w.r.t. product (if inhibitory) */
} csr_apparent_params_t;

/* ── Function Declarations ──────────────────────────────────────── */

/**
 * csr_lh_rate_competitive — LH rate with competitive adsorption
 *
 * r = k_s · K_A·P_A · K_B·P_B / (1 + K_A·P_A + K_B·P_B + Σ K_i·P_i)²
 *
 * @param params     LH parameters
 * @param P_A_Pa     partial pressure of A (Pa)
 * @param P_B_Pa     partial pressure of B (Pa)
 * @param T_K        temperature (K)
 * @param P_inhibitors array of inhibitor partial pressures (can be NULL)
 * @param K_inhibitors array of inhibitor equilibrium constants (can be NULL)
 * @param n_inhibitors number of inhibitors
 * @return           rate (mol/(m²·s))
 *
 * Complexity: O(n_inhibitors)
 */
double csr_lh_rate_competitive(const csr_lh_params_t *params,
                               double P_A_Pa,
                               double P_B_Pa,
                               double T_K,
                               const double *P_inhibitors,
                               const double *K_inhibitors,
                               int n_inhibitors);

/**
 * csr_lh_rate_dual_site — LH rate with two distinct site types
 *
 * r = k_s · K_A·P_A · K_B·P_B / [(1 + K_A·P_A)(1 + K_B·P_B)]
 *
 * Complexity: O(1)
 */
double csr_lh_rate_dual_site(const csr_lh_dual_site_params_t *params,
                             double P_A_Pa,
                             double P_B_Pa,
                             double T_K);

/**
 * csr_lh_rate_dissociative — LH rate with dissociative adsorption of A
 *
 * r = k_s · (K_A·P_A)^(1/2) · K_B·P_B / (1 + (K_A·P_A)^(1/2) + K_B·P_B)²
 *
 * Common for H₂ reactions: H₂(g) ⇌ 2H*
 *
 * Complexity: O(1)
 */
double csr_lh_rate_dissociative(const csr_lh_params_t *params,
                                double P_A_Pa,
                                double P_B_Pa,
                                double T_K);

/**
 * csr_er_rate — Eley-Rideal rate
 *
 * r = k_er · K_A·P_A·P_B / (1 + K_A·P_A)
 *
 * Complexity: O(1)
 */
double csr_er_rate(const csr_er_params_t *params,
                   double P_A_Pa,
                   double P_B_Pa,
                   double T_K);

/**
 * csr_mvk_rate — Mars-van Krevelen redox rate
 *
 * r = k_red·k_ox·P_RH·P_O2 / (k_red·P_RH + α·k_ox·P_O2)
 *
 * Complexity: O(1)
 */
double csr_mvk_rate(const csr_mvk_params_t *params,
                    double P_RH_Pa,
                    double P_O2_Pa,
                    double T_K);

/**
 * csr_apparent_rate — Power-law rate expression
 *
 * r = k_app · P_A^α · P_B^β · P_C^γ
 *
 * Complexity: O(1)
 */
double csr_apparent_rate(const csr_apparent_params_t *params,
                         double P_A_Pa,
                         double P_B_Pa,
                         double P_C_Pa,
                         double T_K);

/**
 * csr_apparent_activation_energy — Extract apparent Ea from LH mechanism
 *
 * L5: Ea_app = Ea_true + ΔH_A + ΔH_B - 2·(θ_A·ΔH_A + θ_B·ΔH_B)
 * At low coverage: Ea_app ≈ Ea_true + ΔH_A + ΔH_B
 * At high coverage of A: Ea_app ≈ Ea_true + ΔH_B - ΔH_A
 *
 * This explains why apparent activation energies can be negative
 * (when strong adsorption inhibits at high T).
 *
 * @param params       LH parameters
 * @param T_K          temperature (K)
 * @param P_A_Pa, P_B_Pa partial pressures
 * @return             apparent activation energy (kJ/mol)
 *
 * Complexity: O(1)
 */
double csr_apparent_activation_energy(const csr_lh_params_t *params,
                                      double T_K,
                                      double P_A_Pa,
                                      double P_B_Pa);

/**
 * csr_rds_identification — Identify rate-determining step via degree of rate control
 *
 * L5 Method: Campbell's degree of rate control
 * X_RC,i = (k_i / r) · (∂r/∂k_i) = (∂ln r / ∂ln k_i)
 *
 * The step with largest |X_RC| is the rate-determining step.
 *
 * @param rates        array of rates perturbing each step
 * @param base_rate    rate at reference conditions
 * @param perturbations array of fractional changes in k_i
 * @param n_steps      number of elementary steps
 * @param X_RC_out     output array of degree of rate control values
 *
 * Complexity: O(n_steps)
 */
void csr_rds_identification(const double *rates,
                            double base_rate,
                            const double *perturbations,
                            int n_steps,
                            double *X_RC_out);

/**
 * csr_masi_approximation — Most Abundant Surface Intermediate approximation
 *
 * L2 Concept: The catalytic cycle has one dominant surface species.
 * MASI approximation: θ_MASI ≈ 1, all other θ_i ≈ 0.
 *
 * This simplifies rate expressions dramatically.
 *
 * @param coverages    array of coverages for each species
 * @param n_species    number of surface species
 * @param masi_index_out output: index of MASI (species with largest θ)
 * @param masi_theta_out output: coverage of MASI
 *
 * Complexity: O(n_species)
 */
void csr_masi_approximation(const double *coverages,
                            int n_species,
                            int *masi_index_out,
                            double *masi_theta_out);

#endif /* CSR_KINETICS_H */
