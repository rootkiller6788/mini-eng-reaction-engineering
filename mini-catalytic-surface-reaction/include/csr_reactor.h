/**
 * csr_reactor.h — Catalytic Reactor Models
 *
 * Knowledge coverage:
 *   L1: Packed bed reactor (PBR), monolith reactor, slurry reactor
 *   L2: Plug flow, axial dispersion, effectiveness factor
 *   L3: Space velocity (h⁻¹), WHSV, LHSV, contact time
 *   L4: Mass and energy balances in catalytic reactors
 *   L5: PBR design equations, Thiele modulus, effectiveness factor
 *   L6: Three-way catalytic converter, Haber-Bosch reactor
 *   L7: Automotive emissions control, industrial ammonia production
 *
 * References:
 *   - Levenspiel (1999), Ch. 18-23
 *   - Froment, Bischoff, De Wilde, "Chemical Reactor Analysis" (2010)
 *   - Hayes & Kolaczkowski, "Catalytic Combustion and Pollution Control" (1997)
 */

#ifndef CSR_REACTOR_H
#define CSR_REACTOR_H

#include "csr_core.h"
#include "csr_kinetics.h"

/* ── L1: Reactor Types ─────────────────────────────────────────────── */

typedef enum {
    CSR_REACTOR_PBR             = 0,  /** Packed Bed Reactor                */
    CSR_REACTOR_MONOLITH        = 1,  /** Monolith / Honeycomb Reactor      */
    CSR_REACTOR_SLURRY          = 2,  /** Slurry Bubble Column              */
    CSR_REACTOR_FLUIDIZED_BED   = 3,  /** Fluidized Bed Reactor             */
    CSR_REACTOR_MEMBRANE        = 4,  /** Catalytic Membrane Reactor        */
    CSR_REACTOR_CSTR_CATALYTIC  = 5   /** CSTR with suspended catalyst      */
} csr_reactor_type_t;

/* ── L1: Packed Bed Reactor ────────────────────────────────────────── */

/**
 * csr_pbr_params_t — Packed bed reactor parameters
 *
 * L1: A PBR is a tubular reactor packed with catalyst pellets.
 * Gas flows through the void spaces between pellets.
 *
 * L3 Quantities:
 *   - Bed void fraction ε_b ~ 0.35-0.45
 *   - Pellet diameter d_p ~ 1-10 mm
 *   - Bed density ρ_b = ρ_p · (1-ε_b)
 *   - L/D ratio typically > 50 for plug flow assumption
 *
 * L4: Mass balance (plug flow, isothermal):
 *   dF_i/dW = r_i  where W is catalyst mass
 *   or: u_s · dC_i/dz = ρ_b · r_i
 */
typedef struct {
    double   bed_length_m;        /** bed length (m)                        */
    double   bed_diameter_m;      /** bed diameter (m)                      */
    double   bed_void_fraction;   /** ε_b, void fraction (0.3-0.5)         */
    double   pellet_diameter_m;   /** d_p, pellet diameter (m)              */
    double   pellet_density_kgpm3;/** ρ_p (kg/m³)                          */
    double   catalyst_mass_kg;    /** total catalyst mass (kg)              */
    double   bed_density_kgpm3;   /** ρ_b = ρ_p·(1-ε_b) (kg/m³)            */
    double   inlet_flow_m3ps;     /** volumetric flow rate at inlet (m³/s) */
    double   inlet_pressure_Pa;
    double   inlet_temperature_K;
    int      n_axial_nodes;       /** discretization points for simulation  */
} csr_pbr_params_t;

/**
 * csr_pbr_state_t — PBR simulation state along the bed
 */
typedef struct {
    double  *axial_position_m;
    double  *concentration_mol_per_m3;  /** n_species × n_axial_nodes       */
    double  *conversion;                /** conversion along bed            */
    double  *temperature_K;
    double  *pressure_Pa;
    double  *rate_mol_per_kg_s;         /** reaction rate per kg catalyst   */
    int      n_species;
    int      n_nodes;
} csr_pbr_state_t;

/* ── L1: Monolith Reactor ──────────────────────────────────────────── */

/**
 * csr_monolith_params_t — Monolith (honeycomb) reactor parameters
 *
 * L2: Monolith reactors have parallel channels coated with catalyst
 * washcoat. Used in automotive three-way catalysts.
 *
 * L3:
 *   - Cell density: 200-1200 cpsi (cells per square inch)
 *   - Wall thickness: 2-6 mil (0.05-0.15 mm)
 *   - Washcoat thickness: 10-50 μm
 *   - Space velocity: 10,000-200,000 h⁻¹
 *   - Channel hydraulic diameter: 0.5-2 mm
 */
typedef struct {
    double   length_m;            /** monolith length (m)                   */
    double   diameter_m;          /** monolith diameter (m)                 */
    double   cpsi;                /** cell density (cells/in²)             */
    double   wall_thickness_m;    /** wall thickness (m)                   */
    double   washcoat_thickness_m;/** catalyst washcoat thickness (m)      */
    double   channel_open_fraction;/** open frontal area fraction           */
    double   geometric_surface_area_m2pm3; /** GSA (m²/m³)                 */
    double   washcoat_loading_gpm3;/** washcoat loading (g/m³)             */
    double   catalyst_loading_gpm3;/** precious metal loading (g/m³)       */
} csr_monolith_params_t;

/* ── L2: Diffusion and Reaction in Catalyst Pellet ─────────────────── */

/**
 * csr_thiele_params_t — Thiele modulus and effectiveness factor
 *
 * L2 Concept: The effectiveness factor η accounts for internal
 * diffusion limitations in porous catalyst pellets.
 *
 * η = actual rate / rate at surface conditions
 *
 * Thiele modulus φ = L · sqrt(k_v / D_eff)
 * where L = V_p/S_p (characteristic length)
 *       k_v = rate constant per unit volume
 *       D_eff = effective diffusivity in pellet
 *
 * L3: φ < 0.4 → η ≈ 1 (no diffusion limitation)
 *     φ > 3   → η ≈ 1/φ (strong diffusion limitation)
 *
 * For spherical pellet (first order):
 *   η = (3/φ) · [1/tanh(φ) - 1/φ]
 */
typedef struct {
    double   thiele_modulus;      /** φ, dimensionless                     */
    double   effectiveness_factor;/** η (0-1)                              */
    double   characteristic_length_m; /** L = V_p/S_p                      */
    double   rate_constant_s1;    /** k_v, first-order rate constant (s⁻¹) */
    double   effective_diffusivity_m2ps; /** D_eff (m²/s)                  */
    double   pellet_porosity;     /** ε_p, pellet porosity                  */
    double   tortuosity;          /** τ, tortuosity factor (>1)            */
} csr_thiele_params_t;

/* ── L5: Reactor Design ────────────────────────────────────────────── */

/**
 * csr_pbr_design_t — PBR design result
 */
typedef struct {
    double   catalyst_mass_kg;    /** required catalyst mass                */
    double   bed_volume_m3;       /** required bed volume                   */
    double   bed_length_m;        /** required bed length (for given dia)   */
    double   pressure_drop_Pa;    /** Ergun equation pressure drop          */
    double   outlet_conversion;   /** predicted outlet conversion           */
    double   space_velocity_h1;   /** WHSV (h⁻¹)                           */
} csr_pbr_design_t;

/* ── Function Declarations ──────────────────────────────────────── */

/**
 * csr_pbr_mass_balance_1d — 1D plug-flow PBR mass balance
 *
 * L4: dF/dW = r (differential form)
 * Solved by Euler integration along catalyst mass coordinate.
 *
 * @param params    PBR parameters
 * @param inlet_conc inlet concentrations (mol/m³), array of size n_species
 * @param n_species number of chemical species
 * @param kin_model kinetic model parameters
 * @param state_out output state (must pre-allocate with n_axial_nodes)
 *
 * Complexity: O(n_axial_nodes · n_species)
 */
void csr_pbr_mass_balance_1d(const csr_pbr_params_t *params,
                             const double *inlet_conc,
                             int n_species,
                             const csr_lh_params_t *kin_model,
                             csr_pbr_state_t *state_out);

/**
 * csr_pbr_energy_balance_1d — 1D plug-flow PBR energy balance
 *
 * L4: dT/dW = [(-ΔH_rxn)·r - U·a·(T-T_cool)] / (Σ F_i · Cp_i)
 *
 * @param state         PBR state (updated in place)
 * @param delta_H_kJpmol reaction enthalpy (kJ/mol, negative for exothermic)
 * @param U_Wpm2K       overall heat transfer coefficient (W/(m²·K))
 * @param a_m2pkg       heat transfer area per catalyst mass (m²/kg)
 * @param T_cool_K      coolant temperature (K)
 * @param Cp_JpmolK     array of heat capacities (J/(mol·K))
 *
 * Complexity: O(n_axial_nodes · n_species)
 */
void csr_pbr_energy_balance_1d(csr_pbr_state_t *state,
                               double delta_H_kJpmol,
                               double U_Wpm2K,
                               double a_m2pkg,
                               double T_cool_K,
                               const double *Cp_JpmolK);

/**
 * csr_ergun_pressure_drop — Ergun equation for packed bed pressure drop
 *
 * L5 Method: ΔP/L = 150·μ·u_s·(1-ε)²/(d_p²·ε³) + 1.75·ρ·u_s²·(1-ε)/(d_p·ε³)
 *
 * @param params         PBR parameters
 * @param gas_viscosity_Pa_s dynamic viscosity (Pa·s)
 * @param gas_density_kgpm3  gas density (kg/m³)
 * @return               pressure drop (Pa)
 *
 * Complexity: O(1)
 */
double csr_ergun_pressure_drop(const csr_pbr_params_t *params,
                               double gas_viscosity_Pa_s,
                               double gas_density_kgpm3);

/**
 * csr_thiele_modulus_first_order — Thiele modulus for 1st-order reaction
 *
 * L2: φ = L · sqrt(k / D_eff) for first-order irreversible reaction
 *
 * @param L_m         characteristic length = V_p/S_p (m)
 *                    sphere: R/3, cylinder: R/2, slab: L/2
 * @param k_s1        first-order rate constant per pellet volume (s⁻¹)
 * @param D_eff_m2ps  effective diffusivity in pellet (m²/s)
 * @return            Thiele modulus φ
 *
 * Complexity: O(1)
 */
double csr_thiele_modulus_first_order(double L_m,
                                      double k_s1,
                                      double D_eff_m2ps);

/**
 * csr_effectiveness_factor_sphere — η for spherical pellet, 1st order
 *
 * L5: η = (3/φ) · [1/tanh(φ) - 1/φ]
 *
 * Complexity: O(1)
 */
double csr_effectiveness_factor_sphere(double phi);

/**
 * csr_effectiveness_factor_slab — η for slab geometry, 1st order
 *
 * L5: η = tanh(φ) / φ
 *
 * Complexity: O(1)
 */
double csr_effectiveness_factor_slab(double phi);

/**
 * csr_effectiveness_factor_cylinder — η for cylinder geometry, 1st order
 *
 * L5: η = (2/φ) · I₁(φ)/I₀(φ)  [Bessel functions]
 *      ≈ tanh(φ)/φ for practical purposes (approximation)
 *
 * Complexity: O(1)
 */
double csr_effectiveness_factor_cylinder(double phi);

/**
 * csr_weisz_prater_criterion — Weisz-Prater criterion for internal diffusion
 *
 * L5 Method: C_WP = η · φ² = (observed rate · L²) / (D_eff · C_s)
 *
 * C_WP << 1 → no internal diffusion limitation (η ≈ 1)
 * C_WP >> 1 → strong internal diffusion limitation
 *
 * @param observed_rate_molpm3s observed reaction rate per pellet volume
 * @param L_m                  characteristic length (m)
 * @param D_eff_m2ps           effective diffusivity (m²/s)
 * @param C_surface_molpm3     reactant concentration at pellet surface
 * @return                     Weisz-Prater criterion
 *
 * Complexity: O(1)
 */
double csr_weisz_prater_criterion(double observed_rate_molpm3s,
                                  double L_m,
                                  double D_eff_m2ps,
                                  double C_surface_molpm3);

/**
 * csr_space_velocity — Compute weight hourly space velocity (WHSV)
 *
 * L3: WHSV = mass flow rate / catalyst mass (h⁻¹)
 *
 * @param mass_flow_kgph    mass flow rate (kg/h)
 * @param catalyst_mass_kg  catalyst mass (kg)
 * @return                  WHSV (h⁻¹)
 *
 * Complexity: O(1)
 */
double csr_space_velocity(double mass_flow_kgph, double catalyst_mass_kg);

/**
 * csr_contact_time — Compute contact time
 *
 * L3: τ = catalyst_mass / molar_flow (kg·s/mol) or (g·s/mol)
 *
 * @param catalyst_mass_kg  catalyst mass (kg)
 * @param molar_flow_molps  inlet molar flow (mol/s)
 * @return                  contact time (kg·s/mol)
 *
 * Complexity: O(1)
 */
double csr_contact_time(double catalyst_mass_kg, double molar_flow_molps);

/**
 * csr_pbr_conversion_design — Design PBR for target conversion
 *
 * L6: Given inlet conditions, kinetics, and target conversion,
 * compute required catalyst mass and bed dimensions.
 *
 * @param params           PBR parameters (inlet conditions, bed dia)
 * @param inlet_conc_molpm3 inlet concentration (mol/m³)
 * @param kin_model        LH kinetic model
 * @param target_conversion desired conversion (0-1)
 * @param design_out       output design result
 * @return                 0 = success, -1 = target not achievable
 *
 * Complexity: O(n_axial_nodes)
 */
int csr_pbr_conversion_design(const csr_pbr_params_t *params,
                              double inlet_conc_molpm3,
                              const csr_lh_params_t *kin_model,
                              double target_conversion,
                              csr_pbr_design_t *design_out);

/**
 * csr_monolith_conversion — Monolith reactor conversion calculation
 *
 * L6/L7: Three-way catalyst conversion model.
 * Uses mass transfer correlation for channel flow (Sherwood number).
 *
 * @param params       monolith parameters
 * @param P_inlet_Pa   inlet partial pressure of reactant (Pa)
 * @param T_K          temperature (K)
 * @param kin_model    LH kinetic model
 * @param space_vel_h1 space velocity (h⁻¹)
 * @return             conversion (0-1)
 *
 * Complexity: O(1)
 */
double csr_monolith_conversion(const csr_monolith_params_t *params,
                               double P_inlet_Pa,
                               double T_K,
                               const csr_lh_params_t *kin_model,
                               double space_vel_h1);

/**
 * csr_washcoat_diffusion — Washcoat diffusion effectiveness
 *
 * L7: For monolith catalysts, the washcoat layer introduces an
 * additional diffusion resistance. The washcoat effectiveness
 * factor modifies the intrinsic rate.
 *
 * @param washcoat_thickness_m  washcoat thickness (m)
 * @param k_s1                  first-order rate constant (s⁻¹)
 * @param D_eff_washcoat_m2ps   effective diffusivity in washcoat (m²/s)
 * @return                      washcoat effectiveness factor (0-1)
 *
 * Complexity: O(1)
 */
double csr_washcoat_diffusion(double washcoat_thickness_m,
                              double k_s1,
                              double D_eff_washcoat_m2ps);

/* ── L7: Three-Way Catalyst ────────────────────────────────────────── */

/**
 * csr_twc_params_t — Three-way catalyst parameters (automotive)
 *
 * L7 Application: Three-way catalysts simultaneously oxidize CO
 * and hydrocarbons while reducing NOx.
 *
 * Typical composition: Pt/Pd/Rh on γ-Al₂O₃ washcoat on cordierite monolith.
 * Operating T: 200-900°C, λ window: 0.99-1.01 for optimal conversion.
 */
typedef struct {
    double   Pt_loading_gpL;      /** Pt loading (g/L catalyst volume)     */
    double   Pd_loading_gpL;
    double   Rh_loading_gpL;
    double   washcoat_loading_gpL;
    double   monolith_volume_L;
    double   light_off_temp_CO_K; /** T₅₀ for CO oxidation                 */
    double   light_off_temp_HC_K; /** T₅₀ for HC oxidation                 */
    double   light_off_temp_NOx_K;/** T₅₀ for NOx reduction                */
    double   oxygen_storage_capacity_molpL; /** CeO₂ OSC                   */
} csr_twc_params_t;

/**
 * csr_twc_conversion — Three-way catalyst conversion simulation
 *
 * @param twc_params   TWC parameters
 * @param T_K          operating temperature (K)
 * @param lambda       air-fuel equivalence ratio
 * @param space_vel_h1 space velocity (h⁻¹)
 * @param conv_CO_out  output: CO conversion
 * @param conv_HC_out  output: HC conversion
 * @param conv_NOx_out output: NOx conversion
 *
 * Complexity: O(1)
 */
void csr_twc_conversion(const csr_twc_params_t *twc_params,
                        double T_K,
                        double lambda,
                        double space_vel_h1,
                        double *conv_CO_out,
                        double *conv_HC_out,
                        double *conv_NOx_out);

#endif /* CSR_REACTOR_H */
