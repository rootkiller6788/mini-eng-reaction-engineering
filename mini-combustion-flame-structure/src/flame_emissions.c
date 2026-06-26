/**
 * @file flame_emissions.c
 * @brief Implementation: NOx, CO, soot emissions from combustion
 *
 * L2 Core Concepts:
 *   - Thermal NOx: Extended Zeldovich mechanism
 *   - Prompt NOx: Fenimore mechanism
 *   - CO oxidation kinetics
 *
 * L7 Applications:
 *   - Gas turbine emissions
 *   - IC engine emissions
 *   - Industrial furnace emissions
 */

#include "flame_types.h"
#include "flame_emissions.h"
#include <math.h>

#define R_UNIVERSAL 8.314462618

/* ================================================================
 * L2: Thermal NOx Formation Rate (Extended Zeldovich)
 *
 * N2 + O -> NO + N      k1 = 1.8e14 * exp(-38370/T) [cm3/(mol*s)]
 * N + O2 -> NO + O      k2 = 6.4e9 * T * exp(-3150/T) [cm3/(mol*s)]
 * N + OH -> NO + H      k3 = 3.8e13 [cm3/(mol*s)]
 *
 * With N-atom steady state:
 *   d[NO]/dt = 2 * k1 * [O] * [N2] *
 *     (1 - ([NO]^2)/(K_eq * [N2] * [O2])) /
 *     (1 + (k1b*[NO])/(k2*[O2] + k3*[OH]))
 *
 * For initial formation (NO << equilibrium), simplified:
 *   d[NO]/dt = 2 * k1 * [O] * [N2]
 *
 * Rate constants in [cm3,mol,s] converted to [m3,mol,s]
 * Multiply by 1e-6 to convert cm3 -> m3.
 *
 * Reference: Hanson & Salimian, Combustion Chemistry (1984)
 * ================================================================ */

double flame_nox_thermal_rate(double temperature, double o_conc,
                                double n2_conc) {
    if (temperature <= 0 || o_conc < 0 || n2_conc < 0) return -1.0;

    /* k1 = 1.8e14 * exp(-38370/T) cm3/(mol*s)
       Convert to m3/(mol*s): multiply by 1e-6 */
    double k1f = 1.8e8 * exp(-38370.0 / temperature);

    /* d[NO]/dt = 2 * k1f * [O] * [N2] mol/(m3*s) */
    return 2.0 * k1f * o_conc * n2_conc;
}

/* ================================================================
 * L2: O Atom Equilibrium Concentration
 *
 * O2 <-> 2O, Kp_O2 = exp(-DeltaG/RT)
 *
 * [O]_eq = K_O * [O2]^(1/2)
 * K_O = sqrt(Kp_O2 * P0/(RT))
 *
 * Empirical fit:
 * K_O = 3.97e5 * T^(-1/2) * exp(-31090/T) [mol^(1/2)/m^(3/2)]
 *
 * ================================================================ */

double flame_o_atom_equilibrium(double temperature, double o2_conc) {
    if (temperature <= 0 || o2_conc < 0) return -1.0;
    double k_o = 3.97e5 * pow(temperature, -0.5) * exp(-31090.0 / temperature);
    return k_o * sqrt(o2_conc);
}

/* ================================================================
 * L2: OH Radical Equilibrium Concentration
 *
 * 1/2 O2 + 1/2 H2O <-> 2OH
 *
 * Simplified equilibrium:
 * [OH]_eq = K_OH * [O2]^(1/4) * [H2O]^(1/2) * exp(-deltaH/RT)
 *
 * More accurate: [OH]_eq = (K * [O2] * [H2O])^(1/2) (rough)
 *
 * Using correlation from Turns (2012):
 * [OH]_eq = 2.0e-8 * T^0.5 * exp(-4570/T) * [O2]^0.5 * [H2O]^0.5
 *
 * Units: [OH] in mol/m3, concentrations in mol/m3
 * ================================================================ */

double flame_oh_equilibrium(double temperature, double o2_conc,
                              double h2o_conc) {
    if (temperature <= 0 || o2_conc < 0 || h2o_conc < 0) return -1.0;
    /* Turns correlation with K_OH scaling */
    double k_oh = 2.2e14 * exp(-8450.0 / temperature);
    return k_oh * sqrt(o2_conc * h2o_conc) * 1e-6;
}

/* ================================================================
 * L2: Prompt NOx Formation Rate (Fenimore Mechanism)
 *
 * Prompt NO forms rapidly (~1 ms) in the flame front via
 * reactions of hydrocarbon radicals (CH, CH2) with N2:
 *
 * CH + N2 -> HCN + N
 * HCN + O -> NCO + H -> ... -> NO
 *
 * Fenimore correlation:
 * d[NO]_prompt/dt = f * k_p * [O2]^a * [N2] * [Fuel] * exp(-Ea/RT)
 *
 * f = correction factor for fuel type and phi:
 *     f = 4.75 + 0.0819*phi - 23.2*(phi-1)^2 for alkanes
 *
 * Reference: Fenimore, Proc. Combust. Inst. 13 (1971) 373
 * ================================================================ */

double flame_nox_prompt_rate(double temperature, double fuel_conc,
                               double o2_conc, double n2_conc) {
    if (temperature <= 0 || fuel_conc < 0 || o2_conc < 0 || n2_conc < 0) {
        return -1.0;
    }

    /* k_prompt = 6.4e6 * (RT/P)^(a+1) * exp(-36400/T)
       but simplified rate parameter: */
    double k_prompt = 2.0e8 * exp(-30200.0 / temperature);

    /* a ~ 0.5 for methane flames (O2 exponent) */
    double a = 0.5;

    return k_prompt * pow(o2_conc, a) * n2_conc * fuel_conc;
}

/* ================================================================
 * L7: Fuel NOx Formation Rate
 *
 * Fuel-bound nitrogen (e.g., in coal, heavy oils, biomass)
 * converts to NOx with a certain efficiency.
 *
 * m_dot_NOx = eta * m_dot_N_fuel * (MW_NO2 / MW_N)
 *
 * where:
 *   eta = conversion efficiency (~0.3-0.6 for coal, ~1.0 for oil)
 *   m_dot_N_fuel = mass flow rate of nitrogen in fuel [kg_N/s]
 *   MW_NO2/MW_N = 46/14 for reporting as NO2 equivalent
 * ================================================================ */

double flame_nox_fuel_rate(double fuel_n_mass_fraction,
                             double fuel_mass_flow,
                             double conversion_efficiency) {
    if (fuel_n_mass_fraction < 0 || fuel_n_mass_fraction > 1.0) return -1.0;
    if (fuel_mass_flow < 0) return -1.0;
    if (conversion_efficiency < 0 || conversion_efficiency > 1.0) return -1.0;

    double m_dot_n = fuel_n_mass_fraction * fuel_mass_flow;
    /* Report as NO2 equivalent: MW_NO2/MW_N = 46.006/14.007 = 3.284 */
    return conversion_efficiency * m_dot_n * 3.284;
}

/* ================================================================
 * L2: CO Oxidation Rate
 *
 * CO + OH -> CO2 + H (dominant at T > 1500 K)
 * k = 1.36e7 * T^1.55 * exp(+259/T) [cm3/(mol*s)]
 *
 * d[CO]/dt = -k * [CO] * [OH]
 *
 * At equilibrium (water-gas shift):
 * [CO]_eq = [CO2] * [H2] / (Kp * [H2O])
 *
 * Reference: Baulch et al., J. Phys. Chem. Ref. Data 34 (2005)
 * ================================================================ */

double flame_co_oxidation_rate(double temperature, double co_conc,
                                 double oh_conc) {
    if (temperature <= 0 || co_conc < 0 || oh_conc < 0) return -1.0;

    /* k_CO+OH in cm3/(mol*s), convert to m3/(mol*s) */
    double k = 1.36e1 * pow(temperature, 1.55) * exp(259.0 / temperature);

    return k * co_conc * oh_conc;
}

double flame_co_equilibrium(double co2_conc, double h2_conc,
                              double h2o_conc, double kp) {
    if (kp <= 0 || h2o_conc <= 0) return -1.0;
    return co2_conc * h2_conc / (kp * h2o_conc);
}

/* ================================================================
 * L7: Soot Formation Tendency
 *
 * Soot forms when there is insufficient oxygen to convert all
 * carbon to CO2. The critical equivalence ratio depends on the
 * number of carbon atoms in the fuel molecule.
 *
 * phi_crit ~ 1.8 / sqrt(n_carbon)  (empirical)
 *
 * For methane (n_C=1): phi_crit ~ 1.8
 * For diesel (n_C~12): phi_crit ~ 0.52
 *
 * Also known as the "smoke point" equivalence ratio.
 *
 * Reference: Glassman, Combustion (3rd Ed.), Chapter 6
 * ================================================================ */

int flame_sooting_tendency(FuelType fuel, double phi) {
    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    if (!fp) return 0;
    if (fp->n_carbon <= 0) return 0;  /* Hydrogen, CO: no soot */

    double phi_crit = 1.8 / sqrt(fp->n_carbon);
    return (phi > phi_crit) ? 1 : 0;
}

/* ================================================================
 * L7: Soot Yield Correlation
 *
 * Y_soot = A * phi^m * P^n * exp(-Ea/RT)
 *
 * Empirical correlation for soot mass yield [kg_soot/kg_fuel].
 *
 * For methane: A = 0.004, m = 2.5, n = 0.5, Ea/R = 4000 K
 * For ethylene: A = 0.02, m = 2.0, n = 1.0, Ea/R = 3000 K
 * For kerosene: A = 0.01, m = 1.5, n = 0.5, Ea/R = 3500 K
 *
 * Reference: Moss et al., Combust. Flame 101 (1995)
 * ================================================================ */

double flame_soot_yield(FuelType fuel, double phi,
                          double temperature, double pressure) {
    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    if (!fp || phi <= 0 || temperature <= 0 || pressure <= 0) return -1.0;

    if (!flame_sooting_tendency(fuel, phi)) return 0.0;

    /* Parameters based on carbon number */
    double nc = fp->n_carbon;
    double A = 0.001 * nc;          /* Scale with carbon number */
    double m = 2.5 - 0.1 * nc;     /* Decrease with carbon number */
    double n = 0.5;
    double ea_over_r = 4000.0;
    double p_ref = 101325.0;

    if (m < 1.0) m = 1.0;

    return A * pow(phi, m) * pow(pressure / p_ref, n)
           * exp(-ea_over_r / temperature);
}

/* ================================================================
 * L7: Emission Indices from Combustor Parameters
 *
 * Uses semi-empirical correlations based on operating conditions.
 *
 * EI_NOx formulation based on:
 *   - Temperature effect: EI ~ exp(T/constant)
 *   - Residence time: EI ~ tau^n
 *   - Equivalence ratio: minimum near phi=0.8, rises for lean/rich
 *
 * EI_CO formulation:
 *   - High at low T (< 1700 K): incomplete oxidation
 *   - High at rich conditions: insufficient O2
 *   - Minimum near phi=0.95, T > 1800 K
 *
 * Reference (gas turbines):
 *   - Lefebvre & Ballal, "Gas Turbine Combustion" (2010)
 *   - Turns, "An Introduction to Combustion" (2012)
 * ================================================================ */

int flame_compute_emissions(const CombustorParameters *params,
                              EmissionIndices *ei) {
    if (!params || !ei) return -1;

    double phi = params->phi_global;
    double t_in = params->inlet_temperature;
    double p = params->inlet_pressure;
    double tau = params->residence_time;

    /* Estimate flame temperature */
    double tad = 1800.0 + 300.0 * phi + 0.2 * (t_in - 300.0);
    double p_atm = p / 101325.0;
    double p_ref = 10.0;  /* Reference: 10 atm (typical gas turbine) */

    /* ---- NOx (thermal-dominated above 1800 K) ---- */
    if (tad > 1800.0) {
        /* Thermal NOx dominates */
        ei->ei_nox = 0.5 * exp((tad - 1800.0) / 150.0)
                     * pow(p_atm / p_ref, 0.5)
                     * pow(tau / 0.005, 0.5)  /* tau_ref = 5 ms */
                     * (1.0 + 5.0 * fabs(phi - 0.75));  /* Minimum near 0.75 */
    } else {
        /* Mostly prompt NOx at low T */
        ei->ei_nox = 0.1 * exp((tad - 1400.0) / 500.0)
                     * pow(p_atm / p_ref, 0.3)
                     * (1.0 + 3.0 * phi);
    }
    if (ei->ei_nox < 0) ei->ei_nox = 0;

    /* ---- CO ---- */
    if (tad < 1700.0 || phi > 1.0) {
        /* Incomplete combustion */
        ei->ei_co = 50.0 * exp(-(tad - 1200.0) / 200.0)
                    * pow(phi, 3.0);
    } else {
        /* Well-burned */
        ei->ei_co = 2.0 * exp(-(tad - 1700.0) / 100.0);
    }
    if (ei->ei_co < 0) ei->ei_co = 0;

    /* ---- UHC ---- */
    if (tad < 1500.0) {
        ei->ei_uhc = 20.0 * exp(-(tad - 1000.0) / 150.0);
    } else {
        ei->ei_uhc = 0.1 * exp(-(tad - 1500.0) / 50.0);
    }
    if (ei->ei_uhc < 0) ei->ei_uhc = 0;

    /* ---- Soot ---- */
    ei->ei_soot = flame_soot_yield(FUEL_METHANE, phi, tad, p);
    if (ei->ei_soot < 0) ei->ei_soot = 0;

    /* ---- CO2 (stoichiometric) ---- */
    const FuelProperties *fp = flame_get_fuel_properties(FUEL_METHANE);
    if (fp) {
        /* CO2 from stoichiometry: 44.01 * n_carbon / MW_fuel * 1000 [g/kg_fuel] */
        ei->ei_co2 = 44.01 * fp->n_carbon / fp->mw * 1000.0;
    } else {
        ei->ei_co2 = 2750.0;  /* Default for CH4: ~2750 g/kg */
    }

    /* ---- SO2 (zero for sulfur-free fuels) ---- */
    ei->ei_so2 = 0.0;

    return 0;
}

/* ================================================================
 * L7: Residence Time Effect on NOx
 *
 * Longer residence times increase thermal NOx formation.
 *
 * EI_NOx(tau) / EI_NOx(tau_ref) = (tau / tau_ref)^n
 *
 * n ~ 0.5 for well-stirred reactors
 * n ~ 1.0 for plug-flow reactors (longer tails)
 *
 * This correction is important when comparing engines with
 * different combustor volumes or flow rates.
 *
 * Example: Boeing 787 GEnx engine (tau ~ 7 ms) vs
 *          older CF6 engine (tau ~ 10 ms)
 * ================================================================ */

double flame_nox_residence_time_correction(double ei_nox_ref,
                                             double tau, double tau_ref,
                                             double n_exp) {
    if (tau_ref <= 0 || tau <= 0) return -1.0;
    return ei_nox_ref * pow(tau / tau_ref, n_exp);
}
