/**
 * @file ideal_reactor.h
 * @brief Core definitions for ideal chemical reactors: CSTR, PFR, Batch
 *
 * Reference: Levenspiel, "Chemical Reaction Engineering", 3rd Ed. (1999)
 *            Fogler, "Elements of Chemical Reaction Engineering", 5th Ed. (2016)
 *
 * L1 Definitions: Reactor types, space time, conversion, Damköhler number
 * L2 Core Concepts: Ideal mixing, plug flow, mole balance frameworks
 * L3 Engineering Quantities: Reactor volume, space velocity, residence time
 *
 * Course mapping:
 *   MIT 10.37 Chemical Kinetics and Reactor Design
 *   Stanford CHEMENG 170 Chemical Reaction Engineering
 *   Berkeley CHM ENG 150A Transport and Reaction Engineering
 *   Caltech ChE 101 Chemical Reaction Engineering
 *   Cambridge 4M12 Chemical Reaction Engineering
 */

#ifndef IDEAL_REACTOR_H
#define IDEAL_REACTOR_H

#include <stddef.h>
#include <stdbool.h>

/* Portable M_PI definition for Windows/MSVC compatibility */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * L1: Core Definitions — Reactor types, operating modes
 * ========================================================================== */

/** Reactor operation mode */
typedef enum {
    REACTOR_MODE_BATCH,         /**< Batch: no flow in/out, unsteady */
    REACTOR_MODE_CSTR,          /**< Continuous Stirred Tank: steady, perfect mixing */
    REACTOR_MODE_PFR,           /**< Plug Flow: steady, no axial mixing */
    REACTOR_MODE_SEMIBATCH,     /**< Semi-batch: one stream fed gradually */
    REACTOR_MODE_PBR            /**< Packed Bed: heterogeneous catalytic */
} ReactorMode;

/** Phase condition of the reaction mixture */
typedef enum {
    PHASE_HOMOGENEOUS_LIQUID,   /**< Single liquid phase */
    PHASE_HOMOGENEOUS_GAS,      /**< Single gas phase */
    PHASE_GAS_LIQUID,           /**< Two-phase gas-liquid */
    PHASE_LIQUID_SOLID,         /**< Slurry or fixed bed */
    PHASE_GAS_SOLID             /**< Heterogeneous catalytic */
} ReactorPhase;

/** Reaction order types relevant to design equation selection */
typedef enum {
    ORDER_ZERO   = 0,           /**< -r_A = k */
    ORDER_FIRST  = 1,           /**< -r_A = k * C_A */
    ORDER_SECOND = 2,           /**< -r_A = k * C_A^2 or k * C_A * C_B */
    ORDER_NTH    = -1           /**< -r_A = k * C_A^n (general n) */
} ReactionOrder;

/* ==========================================================================
 * L1: Core Data Structures
 * ========================================================================== */

/**
 * @brief Kinetic parameters for a single elementary reaction
 *
 * Supports Arrhenius temperature dependence:
 *   k(T) = A * T^beta * exp(-Ea / (R * T))
 * where A = pre-exponential factor, Ea = activation energy [J/mol],
 * R = 8.314 J/(mol·K) universal gas constant, beta = temperature exponent
 */
typedef struct {
    double pre_exponential;     /**< A [appropriate units depending on order] */
    double activation_energy;   /**< Ea [J/mol] */
    double temperature_exponent;/**< beta (usually 0, 0.5, or 1) */
    double reference_temp;      /**< T_ref [K] for re-parameterized form */
} ArrheniusParams;

/**
 * @brief Rate law descriptor for reaction: A + B -> products (or variants)
 *
 * General form: -r_A = k * C_A^alpha * C_B^beta
 */
typedef struct {
    double rate_constant;           /**< k at current temperature */
    double order_A;                 /**< alpha, reaction order w.r.t. A */
    double order_B;                 /**< beta, reaction order w.r.t. B */
    double overall_order;           /**< n = alpha + beta */
    ArrheniusParams arrhenius;      /**< Temperature dependence parameters */
    double activation_energy;       /**< Convenience copy [J/mol] */
} RateLaw;

/**
 * @brief Stoichiometric coefficients for a general reaction
 *
 * Reaction:  nu_A A + nu_B B -> nu_C C + nu_D D
 * Convention: reactants have negative nu, products have positive nu
 */
typedef struct {
    double nu_A;    /**< Stoichiometric coefficient for species A */
    double nu_B;    /**< Stoichiometric coefficient for species B */
    double nu_C;    /**< Stoichiometric coefficient for species C */
    double nu_D;    /**< Stoichiometric coefficient for species D */
    double sum_nu;  /**< Sum of stoichiometric coefficients (= delta_nu) */
} Stoichiometry;

/**
 * @brief Inlet / initial conditions for the reacting mixture
 */
typedef struct {
    double concentration_A;     /**< C_A0 [mol/m³] inlet/initial A concentration */
    double concentration_B;     /**< C_B0 [mol/m³] inlet/initial B concentration */
    double concentration_C;     /**< C_C0 [mol/m³] inlet/initial C concentration */
    double concentration_D;     /**< C_D0 [mol/m³] inlet/initial D concentration */
    double volumetric_flow;     /**< v0 [m³/s] volumetric flow rate */
    double molar_flow_A;        /**< F_A0 [mol/s] inlet molar flow of A */
    double molar_flow_B;        /**< F_B0 [mol/s] inlet molar flow of B */
    double temperature;         /**< T0 [K] inlet/initial temperature */
    double pressure;            /**< P0 [Pa] inlet/initial pressure */
} ReactorFeed;

/* ==========================================================================
 * L2: Core Concepts — Reactor state and operating conditions
 * ========================================================================== */

/**
 * @brief Ideal reactor state descriptor
 *
 * Encodes the complete thermodynamic and kinetic state of a single
 * ideal reactor unit. Covers CSTR (steady, uniform), PFR (steady,
 * axial profile), and Batch (time-dependent, uniform).
 */
typedef struct {
    /* Identity */
    ReactorMode mode;               /**< Reactor type */
    ReactorPhase phase;             /**< Phase condition */

    /* Geometry */
    double volume;                  /**< V [m³] reactor volume */
    double cross_section_area;      /**< A_c [m²] for PFR axial profile */
    double length;                  /**< L [m] for PFR */
    double diameter;                /**< D [m] reactor diameter */

    /* Operating conditions */
    double temperature;             /**< T [K] (spatially uniform or inlet) */
    double pressure;                /**< P [Pa] */
    double space_time;              /**< tau = V/v0 [s] */
    double space_velocity;          /**< SV = 1/tau = v0/V [1/s] */
    double mean_residence_time;     /**< t_m [s] actual mean residence time */

    /* Kinetics */
    RateLaw rate_law;               /**< Intrinsic kinetics */
    Stoichiometry stoich;           /**< Reaction stoichiometry */
    double heat_of_reaction;        /**< Delta_H_rxn [J/mol] negative = exothermic */

    /* State variables */
    double conversion;              /**< X_A conversion of key reactant A */
    double yield_C;                 /**< Y_C = (C_C - C_C0)/(C_A0 * nu_C/|nu_A|) */
    double selectivity;             /**< S_C/D = Y_C / Y_D */
    double outlet_conc_A;           /**< C_A [mol/m³] at outlet */
    double outlet_conc_B;           /**< C_B [mol/m³] at outlet */
    double outlet_conc_C;           /**< C_C [mol/m³] at outlet */

    /* Energy */
    double heat_duty;               /**< Q [W] heat added/removed */
    double coolant_temp;            /**< T_c [K] coolant temperature */
    double heat_transfer_area;      /**< A_ht [m²] heat transfer area */
    double overall_U;               /**< U [W/(m²·K)] overall heat transfer coefficient */

    /* Performance indicators */
    double damkohler_number;        /**< Da = (reaction rate) / (convection rate) */
    double peclet_number;           /**< Pe = (convection)/(dispersion) for PFR */
    double effectiveness_factor;    /**< eta for non-ideal effects */
} IdealReactor;

/* ==========================================================================
 * L3: Engineering Quantities — Dimensionless groups and operations
 * ========================================================================== */

/**
 * @brief Damköhler number definition
 *
 * Da_I = (-r_A0 * V) / (F_A0) = reaction rate / inlet flow rate
 * Represents the ratio of reaction rate to convection rate.
 *
 * For first-order reaction:
 *   Da_I = k * tau  (CSTR: Da_I = k*tau,  PFR: Da_I = k*tau)
 *
 * Da < 0.1 : reaction-limited
 * Da > 10  : transport-limited
 */
double damkohler_number(double rate_constant, double residence_time, int order,
                        double conc_A0);

/**
 * @brief Calculate Peclet number for a PFR (axial dispersion)
 *
 * Pe = u * L / D_ax
 * where u = superficial velocity, L = reactor length, D_ax = axial dispersion coefficient
 *
 * Pe → infinity : ideal PFR (no dispersion)
 * Pe → 0       : ideal CSTR (infinite dispersion)
 * Pe > 100     : near plug flow
 */
double peclet_number(double velocity, double length, double axial_dispersion);

/**
 * @brief Space time: tau = V / v0 [s]
 *
 * The time required to process one reactor volume of feed at specified conditions.
 */
double space_time_from_volume(double volume, double volumetric_flow);

/**
 * @brief Space velocity: SV = v0 / V [1/s]
 *
 * Commonly expressed as GHSV (Gas Hourly Space Velocity) or LHSV (Liquid Hourly
 * Space Velocity).  SV = 1/tau.
 */
double space_velocity(double volumetric_flow, double volume);

/**
 * @brief Mears criterion for external mass transfer limitation
 *
 * Checks if external mass transfer resistance is negligible (< 0.15).
 * C_M = (-r_A_obs * r_p * n) / (k_c * C_Ab)
 */
double mears_criterion(double obs_rate, double particle_radius,
                       int reaction_order, double mass_transfer_coeff,
                       double bulk_concentration);

/**
 * @brief Weisz-Prater criterion for internal diffusion limitation
 *
 * C_WP = (-r_A_obs * r_p^2) / (D_eff * C_As)
 * If C_WP << 1, internal diffusion resistance is negligible.
 */
double weisz_prater_criterion(double obs_rate, double particle_radius,
                              double effective_diffusivity,
                              double surface_concentration);

/* ==========================================================================
 * L5: Engineering Methods — Reactor construction and initialization
 * ========================================================================== */

/** Initialize a CSTR with given volume and kinetics */
IdealReactor cstr_create(double volume, double volumetric_flow,
                          ReactorFeed feed, RateLaw kinetics, Stoichiometry stoich);

/** Initialize a PFR with given volume, cross-section, and kinetics */
IdealReactor pfr_create(double volume, double cross_section, double length,
                         double volumetric_flow, ReactorFeed feed,
                         RateLaw kinetics, Stoichiometry stoich);

/** Initialize a Batch reactor with given volume and kinetics */
IdealReactor batch_create(double volume, ReactorFeed initial_charge,
                           RateLaw kinetics, Stoichiometry stoich);

/** Initialize Arrhenius parameters */
ArrheniusParams arrhenius_create(double A, double Ea, double beta, double Tref);

/** Initialize a rate law */
RateLaw rate_law_create(double k, double alpha, double beta,
                         ArrheniusParams arr);

/** Initialize stoichiometry for aA + bB -> cC + dD */
Stoichiometry stoich_create(double a, double b, double c, double d);

/** Initialize reactor feed conditions */
ReactorFeed feed_create(double Ca0, double Cb0, double Cc0, double Cd0,
                         double v0, double T0, double P0);

/* ==========================================================================
 * L6: Engineering Problems — Reactor diagnostics
 * ========================================================================== */

/** Check if reactor parameters are physically valid */
bool reactor_validate(const IdealReactor *reactor);

/** Print reactor state summary to stdout */
void reactor_print(const IdealReactor *reactor);

/** Get the reactor type as a human-readable string */
const char* reactor_mode_name(ReactorMode mode);

/** Calculate the total molar flow rate at inlet [mol/s] */
double total_inlet_molar_flow(const ReactorFeed *feed);

/** Compute concentration from molar flow for gaseous systems */
double concentration_from_molar_flow(double molar_flow, double volumetric_flow);

/* ==========================================================================
 * L8: Advanced Methods — Reactor networks and optimization
 * ========================================================================== */

/**
 * @brief Optimal volume ratio for two CSTRs in series
 *
 * For first-order reaction, the minimum total volume for a given overall
 * conversion is achieved when V1 = V2. Returns optimal intermediate
 * conversion for a two-CSTR cascade.
 */
double optimal_intermediate_conversion_cstr_cascade(double overall_conversion,
                                                      double rate_constant,
                                                      double space_time_total);

/**
 * @brief Determine if a PFR or CSTR is more efficient for given kinetics
 *
 * Returns the CSTR/PFR volume ratio for the same conversion.
 * V_cstr / V_pfr > 1 means PFR is more efficient.
 */
double cstr_pfr_volume_ratio(int reaction_order, double conversion,
                              double rate_constant, double flow_rate,
                              double inlet_conc);

/**
 * @brief Recycle reactor analysis — calculate optimal recycle ratio
 *
 * For a PFR with recycle stream, computes the conversion as a function
 * of recycle ratio R.  R = 0 → PFR, R → ∞ → CSTR behavior.
 */
double recycle_reactor_conversion(double rate_constant, double space_time,
                                   double recycle_ratio, int order,
                                   double inlet_conc);

#endif /* IDEAL_REACTOR_H */
