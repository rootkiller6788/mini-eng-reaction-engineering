/**
 * @file eyring.h
 * @brief Transition State Theory (Eyring Equation)
 *
 * Developed by Henry Eyring (1935), Transition State Theory (TST)
 * provides a molecular-level interpretation of the Arrhenius
 * pre-exponential factor and activation energy.
 *
 * The Eyring equation:
 *   k = (k_B * T / h) * exp(DeltaS_ddag / R) * exp(-DeltaH_ddag / (R*T))
 *
 * where:
 *   k_B = Boltzmann constant
 *   h   = Planck constant
 *   DeltaS_ddag = entropy of activation
 *   DeltaH_ddag = enthalpy of activation
 *
 * Key TST concepts:
 *   1. Reactants must pass through a transition state (activated complex)
 *   2. The transition state is in quasi-equilibrium with reactants
 *   3. The rate is proportional to the concentration of transition state
 *   4. The transmission coefficient kappa accounts for recrossing
 *
 * Comparison with Arrhenius:
 *   Ea = DeltaH_ddag + RT  (for unimolecular gas-phase)
 *   Ea = DeltaH_ddag + 2RT (for bimolecular gas-phase)
 *   A  = (k_B*T/h) * exp(DeltaS_ddag/R) * exp(Delta_n_ddag)
 *
 * Reference: Eyring, H. (1935) J. Chem. Phys. 3:107.
 *            Laidler & King (1983) J. Phys. Chem. 87:2657.
 *            Truhlar et al. (1996) J. Phys. Chem. 100:12771.
 */

#ifndef EYRING_H
#define EYRING_H

#include "arrhenius.h"

/* ===================================================================
 * L1: Core Definitions
 * =================================================================== */

/** Standard pressure for standard-state TST [Pa] (1 bar) */
#define EYRING_P0 100000.0

/** Standard concentration at 298 K [mol/m^3] (1 mol/dm^3 = 1000 mol/m^3) */
#define EYRING_C0 1000.0

/**
 * Transition State Theory (Eyring) parameters.
 *
 * The activation parameters provide molecular insight into the
 * reaction mechanism. The entropy of activation is particularly
 * informative:
 *   DeltaS_ddag > 0: loose TS, more degrees of freedom (dissociative)
 *   DeltaS_ddag ~ 0: TS similar to reactants (concerted)
 *   DeltaS_ddag < 0: tight TS, fewer degrees of freedom (associative)
 */
typedef struct {
    double delta_H_ddag;  /* Enthalpy of activation [J/mol] */
    double delta_S_ddag;  /* Entropy of activation [J/(mol*K)] */
    double delta_G_ddag;  /* Gibbs energy of activation [J/mol] */
    double kappa;         /* Transmission coefficient (0 < kappa <= 1) */
    int    molecularity;  /* 1 = unimolecular, 2 = bimolecular, 3 = termolecular */
    double T_ref;         /* Reference temperature for Delta_G [K] */
} EyringParams;

/**
 * Arrhenius parameters derived from TST.
 */
typedef struct {
    double A_TST;    /* Pre-exponential from TST */
    double Ea_TST;   /* Activation energy from TST [J/mol] */
    double A_ratio;  /* A_TST / A_Arrhenius (should be ~1 if TST valid) */
} EyringToArrhenius;

/* ===================================================================
 * L2: Core Concepts -- Eyring Equation
 * =================================================================== */

/**
 * Compute rate constant from Eyring parameters at temperature T.
 *
 * k(T) = kappa * (k_B * T / h) * exp(DeltaS_ddag/R) * exp(-DeltaH_ddag/(R*T))
 *
 * For solution-phase reactions, the standard-state correction
 * factor (RT/p0)^(1-molecularity) or (c0)^(1-molecularity)
 * is automatically applied for bimolecular reactions.
 *
 * @param params Eyring activation parameters
 * @param T Temperature [K]
 * @param result Output RateConstant
 * @return 0 on success, -1 if T <= 0
 */
int eyring_rate_constant(const EyringParams *params, double T,
                          RateConstant *result);

/**
 * Compute Gibbs energy of activation from enthalpy and entropy.
 *
 * DeltaG_ddag = DeltaH_ddag - T*DeltaS_ddag
 *
 * This is the fundamental thermodynamic relationship applied
 * to the activation process. A positive DeltaG_ddag corresponds
 * to a barrier; the larger the barrier, the slower the reaction.
 *
 * @param params Eyring parameters (delta_H_ddag, delta_S_ddag used)
 * @param T Temperature [K]
 * @return DeltaG_ddag [J/mol]
 */
double eyring_delta_G(const EyringParams *params, double T);

/**
 * Convert Eyring parameters to Arrhenius parameters.
 *
 * The conversion depends on molecularity:
 *
 * Unimolecular (gas):
 *   Ea = DeltaH_ddag + RT
 *   A  = (e*k_B*T/h) * exp(DeltaS_ddag/R)
 *
 * Bimolecular (gas):
 *   Ea = DeltaH_ddag + 2RT
 *   A  = (e^2*k_B*T/h) * (RT/p0) * exp(DeltaS_ddag/R)
 *
 * Bimolecular (solution):
 *   Ea = DeltaH_ddag + RT
 *   A  = (e*k_B*T/h) * (1/c0) * exp(DeltaS_ddag/R)
 *
 * These relations reveal that the Arrhenius activation energy
 * is NOT simply the barrier height -- it includes the temperature
 * dependence of the pre-exponential factor.
 *
 * @param params Eyring parameters
 * @param T Temperature [K]
 * @param phase 0=gas, 1=solution
 * @param result Output EyringToArrhenius struct
 * @return 0 on success
 */
int eyring_to_arrhenius(const EyringParams *params, double T,
                         int phase, EyringToArrhenius *result);

/**
 * Extract Eyring parameters from Arrhenius parameters.
 *
 * Inverse of the above. Given A and Ea at temperature T,
 * compute DeltaH_ddag and DeltaS_ddag.
 *
 * This is the key analysis: "what does the measured Arrhenius
 * behavior tell us about the transition state?"
 *
 * @param arrhenius Arrhenius parameters
 * @param T Temperature at which to evaluate [K]
 * @param molecularity 1 or 2
 * @param phase 0=gas, 1=solution
 * @param params Output EyringParams
 * @return 0 on success
 */
int arrhenius_to_eyring(const ArrheniusParams *arrhenius, double T,
                         int molecularity, int phase,
                         EyringParams *params);

/* ===================================================================
 * L4: Fundamental Laws -- TST Theoretical Foundations
 * =================================================================== */

/**
 * Compute the equilibrium constant for transition state formation.
 *
 * K_ddag = (k_B*T/h) * (1/k)  [for unimolecular]
 *
 * Or more directly from TST:
 * K_ddag = exp(-DeltaG_ddag/(R*T))
 *
 * Since DeltaG_ddag is typically 40-150 kJ/mol, K_ddag is
 * extremely small (10^-7 to 10^-26), confirming that the
 * transition state concentration is always negligible.
 *
 * @param k Experimentally measured rate constant
 * @param T Temperature [K]
 * @param molecularity 1 or 2
 * @param phase 0=gas, 1=solution
 * @param K_ddag_out Output: equilibrium constant for TS formation
 * @return 0 on success
 */
int eyring_equilibrium_constant(double k, double T, int molecularity,
                                 int phase, double *K_ddag_out);

/**
 * Compute tunneling correction factor (Wigner approximation).
 *
 * Quantum mechanical tunneling through the activation barrier
 * increases the rate beyond the classical TST prediction.
 *
 * Wigner tunneling correction (1932):
 *   Gamma(T) = 1 + (1/24)*(h*nu_ddag/(k_B*T))^2
 *
 * where nu_ddag is the imaginary frequency at the transition
 * state (barrier curvature). This is the simplest tunneling
 * correction; more sophisticated treatments use the Bell
 * correction or the full Eckart barrier model.
 *
 * Significance: Tunneling is important at low T for reactions
 * involving H-atom transfer (nu_ddag ~ 1000 cm^-1 = 3e13 Hz).
 * At 300 K, Gamma ~ 1.05-2.0 for typical organic reactions.
 *
 * @param nu_ddag_dash Imaginary frequency magnitude [cm^-1]
 * @param T Temperature [K]
 * @param gamma Output: tunneling correction factor (>= 1)
 * @return 0 on success
 */
int eyring_wigner_tunneling(double nu_ddag_dash, double T, double *gamma);

/**
 * Compute kinetic isotope effect (KIE) from TST.
 *
 * Isotopic substitution changes the vibrational frequencies
 * and zero-point energies, affecting both DeltaH_ddag and
 * the tunneling contribution.
 *
 * Primary KIE (k_H/k_D) from zero-point energy difference:
 *   k_H/k_D = exp[ (h*c/2k_B*T) * (nu_H - nu_D) ]
 *   where nu_H ~ sqrt(2)*nu_D for C-H vs C-D stretch
 *
 * At 298 K, a primary KIE of 6-8 is typical for C-H bond
 * breaking when tunneling is negligible. Values > 10
 * indicate significant tunneling.
 *
 * Reference: Bell, R.P. (1980) The Tunnel Effect in Chemistry.
 *
 * @param nu_light Vibrational frequency of light isotope [cm^-1]
 * @param nu_heavy Vibrational frequency of heavy isotope [cm^-1]
 * @param T Temperature [K]
 * @param kie Output: k_light / k_heavy
 * @return 0 on success
 */
int eyring_kie_zero_point(double nu_light, double nu_heavy,
                           double T, double *kie);

/* ===================================================================
 * L8: Advanced Methods -- Non-Arrhenius TST
 * =================================================================== */

/**
 * Compute rate constant with temperature-dependent activation
 * parameters (heat capacity of activation).
 *
 * When DeltaCp_ddag != 0:
 *   DeltaH_ddag(T) = DeltaH_ddag(T0) + DeltaCp_ddag*(T - T0)
 *   DeltaS_ddag(T) = DeltaS_ddag(T0) + DeltaCp_ddag*ln(T/T0)
 *
 * This produces curved Arrhenius plots (nonlinear ln(k) vs 1/T),
 * which are common in enzyme kinetics and protein folding.
 * The curvature indicates a significant heat capacity difference
 * between the transition state and reactants.
 *
 * Reference: Oliveberg et al. (1995) Biochemistry 34:9424.
 *
 * @param params Eyring parameters at T0
 * @param DeltaCp_ddag Heat capacity of activation [J/(mol*K)]
 * @param T0 Reference temperature for params [K]
 * @param T Target temperature [K]
 * @param result Output RateConstant
 * @return 0 on success
 */
int eyring_with_delta_Cp(const EyringParams *params,
                          double DeltaCp_ddag, double T0,
                          double T, RateConstant *result);

/**
 * Kramers theory rate in the high-friction limit.
 *
 * When solvent friction is significant (solution reactions,
 * protein folding), the transmission coefficient kappa is
 * reduced below unity because the solvent must reorganize
 * for the reaction to proceed.
 *
 * Kramers (1940) rate in the high-friction (Smoluchowski) limit:
 *   k = (omega_R*omega_b / 2*pi*gamma) * exp(-DeltaG_ddag/(R*T))
 *
 * where omega_R is the reactant well frequency, omega_b is
 * the barrier frequency, and gamma is the friction coefficient.
 *
 * This connects TST to the broader framework of stochastic
 * reaction rate theory.
 *
 * Reference: Kramers, H.A. (1940) Physica 7:284.
 *            Hanggi et al. (1990) Rev. Mod. Phys. 62:251.
 *
 * @param params Eyring parameters (delta_G_ddag used)
 * @param T Temperature [K]
 * @param omega_R Reactant well frequency [s^-1]
 * @param omega_b Barrier curvature frequency [s^-1]
 * @param gamma Friction coefficient [s^-1]
 * @param k_kramers Output: Kramers rate constant
 * @return 0 on success
 */
int eyring_kramers_rate(const EyringParams *params, double T,
                         double omega_R, double omega_b,
                         double gamma, double *k_kramers);

#endif /* EYRING_H */
