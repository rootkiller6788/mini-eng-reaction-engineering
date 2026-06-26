/**
 * @file thermal_safety.h
 * @brief Thermal Runaway Prediction Using Semenov and Frank-Kamenetskii Theory
 *
 * Exothermic reactions pose a thermal runaway risk when the rate of
 * heat generation exceeds the rate of heat removal. The Arrhenius
 * temperature dependence creates a positive feedback loop:
 *   T increases -> k increases -> rate increases -> more heat -> T increases
 *
 * This module implements the fundamental thermal explosion theories:
 *
 * Semenov theory (uniform temperature):
 *   Applicable to well-stirred liquids and gases (Bi < 0.1)
 *   Critical condition: dQ_gen/dT = dQ_rem/dT
 *
 * Frank-Kamenetskii theory (temperature gradients):
 *   Applicable to solids and viscous liquids (Bi >> 1)
 *   Critical condition depends on geometry (slab, cylinder, sphere)
 *
 * References:
 *   Semenov, N.N. (1928) Z. Phys. Chem. 48:571.
 *   Frank-Kamenetskii, D.A. (1969) Diffusion and Heat Transfer in
 *     Chemical Kinetics, 2nd Ed, Plenum Press.
 *   Bowes, P.C. (1984) Self-Heating: Evaluating and Controlling
 *     the Hazards, Elsevier.
 *   Barton & Rogers (1997) Chemical Reaction Hazards, 2nd Ed, IChemE.
 */

#ifndef THERMAL_SAFETY_H
#define THERMAL_SAFETY_H

#include "arrhenius.h"

/* ===================================================================
 * L1: Core Definitions
 * =================================================================== */

/** Geometry types for Frank-Kamenetskii analysis */
typedef enum {
    FK_SLAB_INFINITE = 0,  /* Infinite parallel plates (1D) */
    FK_CYLINDER_INF  = 1,  /* Infinite cylinder (1D radial) */
    FK_SPHERE        = 2,  /* Sphere (1D radial) */
} FK_Geometry;

/**
 * Parameters for Semenov thermal explosion analysis.
 *
 * Assumes uniform temperature throughout the reacting mass
 * (low Biot number, Bi = h*L/k < 0.1).
 */
typedef struct {
    ArrheniusParams arrhenius; /* Reaction kinetics */
    double delta_H_rxn;       /* Enthalpy of reaction [J/mol] (<0 exo) */
    double C_A0;              /* Initial concentration [mol/m^3] */
    double V;                 /* Volume of reacting mass [m^3] */
    double UA;                /* Heat transfer coefficient * area [W/K] */
    double T_ambient;         /* Ambient/coolant temperature [K] */
    double rho;               /* Density [kg/m^3] */
    double Cp;                /* Specific heat [J/(kg*K)] */
    double order;             /* Reaction order */
} SemenovParams;

/**
 * Parameters for Frank-Kamenetskii thermal explosion analysis.
 *
 * Accounts for internal temperature gradients (finite Bi).
 */
typedef struct {
    ArrheniusParams arrhenius;
    double delta_H_rxn;       /* Enthalpy of reaction [J/mol] */
    double C_A0;              /* Initial concentration [mol/m^3] */
    double k_thermal;         /* Thermal conductivity [W/(m*K)] */
    double T_surface;         /* Surface temperature [K] */
    double half_thickness;    /* Characteristic length r [m] */
    FK_Geometry geometry;     /* Geometric shape */
    double order;             /* Reaction order */
} FK_Params;

/**
 * Result of thermal stability analysis.
 */
typedef struct {
    double T_critical;     /* Critical ignition temperature [K] */
    double T_steady_low;   /* Lower steady-state temperature [K] */
    double T_steady_high;  /* Upper steady-state temperature [K] (ignited) */
    int    n_steady_states; /* Number of steady states (1 or 3) */
    double psi;             /* Semenov number (dimensionless) */
    double delta;           /* Frank-Kamenetskii delta (dimensionless) */
    double margin_of_safety; /* Safety margin: (T_crit - T_ambient) [K] */
    int    is_safe;         /* 1 = safe, 0 = runaway possible */
    int    is_parametric_sensitive; /* 1 = near critical boundary */
} ThermalSafetyResult;

/**
 * Time-to-maximum-rate (TMR) under adiabatic conditions.
 *
 * This is the most important safety parameter for chemical processes.
 * The TMR_ad is the time from current conditions to maximum reaction
 * rate assuming no heat loss (adiabatic). It is the worst-case
 * response time available for emergency measures.
 */
typedef struct {
    double tmr_ad;          /* Time to maximum rate [s] */
    double T_final;         /* Final adiabatic temperature [K] */
    double delta_T_ad;      /* Adiabatic temperature rise = |delta_H_rxn*C_A0/(rho*Cp)| [K] */
    double TMR_class;       /* Stoessel criticality class (1-5) */
} AdiabaticTMR;

/* ===================================================================
 * L2: Core Concepts -- Semenov Theory
 * =================================================================== */

/**
 * Heat generation rate Q_gen(T) from Arrhenius kinetics.
 *
 * Q_gen = (-delta_H_rxn) * V * A * C_A0^n * exp(-Ea/(R*T))
 *
 * This is the S-shaped (exponential) heat generation curve.
 * The strong temperature dependence through the Arrhenius
 * exponential makes Q_gen increase dramatically with T.
 *
 * @param params Semenov parameters
 * @param T Temperature [K]
 * @param Q_gen_out Output: heat generation rate [W]
 * @return 0 on success
 */
int semonov_heat_generation(const SemenovParams *params,
                             double T, double *Q_gen_out);

/**
 * Heat removal rate Q_rem(T) -- Newtonian cooling.
 *
 * Q_rem = UA * (T - T_ambient)
 *
 * This is a straight line with slope UA. The intersection of
 * Q_gen(T) and Q_rem(T) determines steady-state temperatures.
 *
 * @param params Semenov parameters
 * @param T Temperature [K]
 * @param Q_rem_out Output: heat removal rate [W]
 * @return 0 on success
 */
int semonov_heat_removal(const SemenovParams *params,
                          double T, double *Q_rem_out);

/**
 * Full Semenov thermal stability analysis.
 *
 * Finds all steady-state solutions (intersections of Q_gen and Q_rem),
 * determines stability of each, and identifies the critical ignition
 * temperature.
 *
 * Algorithm: Newton-Raphson iteration on Q_gen(T) - Q_rem(T) = 0
 * starting from multiple initial guesses to find all roots.
 *
 * @param params Semenov parameters
 * @param result Output ThermalSafetyResult
 * @return 0 on success, -1 if solver fails
 */
int semonov_stability_analysis(const SemenovParams *params,
                                ThermalSafetyResult *result);

/**
 * Compute Semenov critical condition directly.
 *
 * At the critical point, the heat generation and removal curves
 * are tangent:
 *   Q_gen(T_crit)   = Q_rem(T_crit)
 *   dQ_gen/dT(T_crit) = dQ_rem/dT(T_crit)  = UA
 *
 * This gives the transcendent equation:
 *   Ea/(R*T_crit^2) = UA / Q_gen(T_crit)
 *
 * Solving yields T_crit. T_ambient is then:
 *   T_ambient = T_crit - Q_gen(T_crit) / UA
 *
 * @param params Semenov parameters
 * @param result Output ThermalSafetyResult
 * @return 0 on success
 */
int semonov_critical_condition(const SemenovParams *params,
                                ThermalSafetyResult *result);

/* ===================================================================
 * L5: Engineering Methods -- TMR and Criticality Classes
 * =================================================================== */

/**
 * Compute adiabatic time-to-maximum-rate (TMR_ad).
 *
 * Under adiabatic conditions (Q_rem = 0), the energy balance is:
 *   rho*Cp*dT/dt = (-delta_H_rxn) * A * C_A0^n * exp(-Ea/(R*T)) * f(X)
 *
 * The TMR_ad is the time from current temperature to the maximum
 * rate (which occurs when reactant is nearly depleted).
 *
 * Zero-order approximation (valid for high Ea, small conversion):
 *   TMR_ad ~ (rho*Cp*R*T0^2) / (|delta_H_rxn|*Ea * k(T0)*C_A0^n)
 *
 * This is the classic formula used in process safety.
 *
 * Reference: Stoessel, F. (2008) Thermal Safety of Chemical
 *   Processes, Wiley-VCH. Ch. 3.
 *
 * @param params Semenov parameters
 * @param T0 Starting temperature [K]
 * @param tmr Output: AdiabaticTMR struct
 * @return 0 on success
 */
int adiabatic_tmr_zero_order(const SemenovParams *params,
                              double T0, AdiabaticTMR *tmr);

/**
 * Full numerical TMR_ad calculation with reactant consumption.
 *
 * Integrates the coupled ODEs:
 *   dX/dt = k(T) * (1-X)^n * C_A0^(n-1)
 *   dT/dt = delta_T_ad * dX/dt
 *
 * until the rate dT/dt reaches its maximum.
 *
 * @param params Semenov parameters
 * @param T0 Starting temperature [K]
 * @param dt_max Maximum time step [s]
 * @param tmr Output AdiabaticTMR
 * @return 0 on success, -1 if integration fails
 */
int adiabatic_tmr_numerical(const SemenovParams *params,
                             double T0, double dt_max,
                             AdiabaticTMR *tmr);

/**
 * Stoessel criticality class from TMR_ad at process temperature.
 *
 * Stoessel (1993) proposed a classification based on TMR_ad:
 *   Class 1: TMR_ad > 24 hr   -- low risk
 *   Class 2: 8 < TMR_ad <= 24 hr -- moderate risk
 *   Class 3: 1 < TMR_ad <= 8 hr  -- high risk
 *   Class 4: 1 min < TMR_ad <= 1 hr -- critical
 *   Class 5: TMR_ad <= 1 min  -- instantaneous, extreme risk
 *
 * This classification, together with the process temperature
 * relative to T_D24 (temperature where TMR_ad = 24 hr),
 * forms the basis of the "cooling failure scenario" assessment.
 *
 * Reference: Stoessel, F. (1993) Chem. Eng. Prog. 89(10):68.
 *
 * @param tmr_ad Time to maximum rate [s]
 * @return Criticality class (1-5), or -1 for invalid input
 */
int stoessel_criticality_class(double tmr_ad);

/**
 * Determine T_D24: temperature where TMR_ad = 24 hours.
 *
 * This is the reference temperature for process safety.
 * Operating above T_D24 requires special precautions.
 * The T_D24 is found by solving the implicit equation:
 *   TMR_ad(T_D24) = 24*3600 seconds
 *
 * @param params Semenov parameters
 * @param T_D24_out Output: temperature for TMR_ad = 24 hr [K]
 * @return 0 on success
 */
int thermal_safety_T_D24(const SemenovParams *params,
                          double *T_D24_out);

/* ===================================================================
 * L6: Engineering Problems -- Frank-Kamenetskii
 * =================================================================== */

/**
 * Compute Frank-Kamenetskii delta parameter.
 *
 * delta = (|delta_H_rxn| * r^2 * A * C_A0^n * Ea) /
 *         (k_thermal * R * T_surface^2) * exp(-Ea/(R*T_surface))
 *
 * Critical delta values (delta_crit):
 *   Infinite slab: 0.878
 *   Infinite cylinder: 2.000
 *   Sphere: 3.322
 *
 * If delta > delta_crit, thermal explosion occurs.
 *
 * @param params Frank-Kamenetskii parameters
 * @param delta_out Output: dimensionless delta
 * @return 0 on success
 */
int fk_delta_parameter(const FK_Params *params, double *delta_out);

/**
 * Frank-Kamenetskii critical half-thickness.
 *
 * The maximum safe dimension for a given material at T_surface:
 *   r_crit = sqrt(delta_crit * k_thermal * R * T^2 /
 *                  (|delta_H| * A * C_A0^n * Ea * exp(-Ea/(R*T))))
 *
 * This is used to determine safe storage/packaging dimensions
 * for self-heating materials.
 *
 * @param params Frank-Kamenetskii parameters (half_thickness ignored)
 * @param r_crit_out Output: critical half-thickness [m]
 * @return 0 on success
 */
int fk_critical_dimension(const FK_Params *params, double *r_crit_out);

/**
 * Frank-Kamenetskii critical temperature.
 *
 * The surface temperature above which thermal explosion occurs
 * for a given material size.
 *
 * @param params Frank-Kamenetskii parameters
 * @param T_crit_out Output: critical surface temperature [K]
 * @return 0 on success
 */
int fk_critical_temperature(const FK_Params *params,
                             double *T_crit_out);

/* ===================================================================
 * L7: Applications -- Industrial Safety Assessment
 * =================================================================== */

/**
 * Assess runaway risk using the Zurich hazard assessment methodology.
 *
 * Combines:
 *   1. Cooling failure scenario (TMR_ad at process T)
 *   2. Severity (adiabatic temperature rise delta_T_ad)
 *   3. Probability (operating margin from T_D24)
 *
 * Risk matrix: Low/Medium/High/Extreme based on severity vs probability.
 *
 * References:
 *   Gygax, R. (1988) Chem. Eng. Sci. 43:1759.
 *   IChemE (2014) BP Process Safety Series: Hazards of Thermal
 *     Decomposition.
 *
 * @param params Semenov parameters
 * @param T_process Normal operating temperature [K]
 * @param risk_level Output: 0=Low, 1=Medium, 2=High, 3=Extreme
 * @param delta_T_ad Output: adiabatic temperature rise [K]
 * @param TMR_at_process Output: TMR at process temperature [s]
 * @return 0 on success
 */
int thermal_safety_risk_assessment(const SemenovParams *params,
                                    double T_process,
                                    int *risk_level,
                                    double *delta_T_ad,
                                    double *TMR_at_process);

#endif /* THERMAL_SAFETY_H */
