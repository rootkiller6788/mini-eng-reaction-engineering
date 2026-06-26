/**
 * @file flame_types.c
 * @brief Implementation: Fuel database, flame type lookups, basic quantities
 *
 * L1 Definitions: FuelProperties, OxidizerProperties static databases.
 * L2 Core Concepts: Regime classification, flammability checks.
 * L4 Conservation Laws: Ideal gas, thermal diffusivity, NASA enthalpy.
 */

#include "flame_types.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* Universal gas constant [J/(mol*K)] */
#define R_UNIVERSAL 8.314462618

/* ================================================================
 * L1: Static Fuel Database
 *
 * Data sources:
 *   - Turns (2012) Appendix B
 *   - NIST Chemistry WebBook
 *   - Metghalchi & Keck (1982)
 * ================================================================ */

static const FuelProperties fuel_database[] = {
    {FUEL_HYDROGEN,  "Hydrogen (H2)",      0.0, 2.0, 0.0, 2.016,
     120.0, 141.8, 34.3, 2.387, 2380.0, 315.0, 4.0, 75.0, 0.0},
    {FUEL_METHANE,   "Methane (CH4)",       1.0, 4.0, 0.0, 16.043,
     50.0, 55.5, 17.2, 9.547, 2226.0, 42.0, 5.0, 15.0, 200.0},
    {FUEL_ETHANE,    "Ethane (C2H6)",       2.0, 6.0, 0.0, 30.07,
     47.5, 51.9, 16.1, 16.12, 2255.0, 47.0, 3.0, 12.5, 180.0},
    {FUEL_PROPANE,   "Propane (C3H8)",      3.0, 8.0, 0.0, 44.096,
     46.4, 50.3, 15.6, 23.8, 2280.0, 45.0, 2.1, 9.5, 170.0},
    {FUEL_N_BUTANE,  "n-Butane (C4H10)",    4.0, 10.0, 0.0, 58.12,
     45.7, 49.5, 15.4, 30.6, 2295.0, 43.0, 1.8, 8.4, 165.0},
    {FUEL_N_OCTANE,  "n-Octane (C8H18)",    8.0, 18.0, 0.0, 114.23,
     44.4, 47.9, 15.1, 59.7, 2300.0, 40.0, 1.0, 6.0, 160.0},
    {FUEL_METHANOL,  "Methanol (CH3OH)",    1.0, 4.0, 1.0, 32.04,
     20.1, 22.7, 6.47, 7.14, 2130.0, 56.0, 6.7, 36.0, 190.0},
    {FUEL_ETHANOL,   "Ethanol (C2H5OH)",    2.0, 6.0, 1.0, 46.07,
     26.9, 29.7, 9.0, 14.3, 2190.0, 48.0, 3.3, 19.0, 180.0},
    {FUEL_BENZENE,   "Benzene (C6H6)",      6.0, 6.0, 0.0, 78.11,
     40.2, 42.3, 13.3, 35.7, 2360.0, 48.0, 1.3, 7.9, 160.0},
    {FUEL_ACETYLENE, "Acetylene (C2H2)",    2.0, 2.0, 0.0, 26.04,
     48.2, 50.0, 13.3, 11.9, 2600.0, 155.0, 2.5, 100.0, 130.0},
    {FUEL_JP8,       "JP-8 (C11H21 approx)", 11.0, 21.0, 0.0, 153.0,
     43.2, 46.2, 14.7, 81.6, 2350.0, 42.0, 1.0, 6.0, 170.0},
    {FUEL_DIESEL,    "Diesel (C12H23)",     12.0, 23.0, 0.0, 167.0,
     42.5, 45.4, 14.5, 88.2, 2320.0, 43.0, 0.6, 7.5, 165.0},
    {FUEL_CO,        "Carbon Monoxide (CO)", 0.0, 0.0, 1.0, 28.01,
     10.1, 10.1, 2.47, 1.0, 2320.0, 50.0, 12.5, 74.0, 160.0},
    {FUEL_GENERIC,   "Generic HC (CH2)",     1.0, 2.0, 0.0, 14.027,
     44.0, 47.5, 14.8, 8.53, 2290.0, 42.0, 2.0, 10.0, 170.0}
};

static const OxidizerProperties oxidizer_database[] = {
    {OXIDIZER_AIR,              "Air",                 0.21, 0.79, 28.85, 1005.0},
    {OXIDIZER_PURE_OXYGEN,      "Pure Oxygen",         1.0,  0.0,  32.0,  918.0},
    {OXIDIZER_OXYGEN_ENRICHED,  "Oxygen-enriched Air", 0.30, 0.70, 28.9,  1000.0},
    {OXIDIZER_NITROUS_OXIDE,    "Nitrous Oxide (N2O)",  0.0,  0.0,  44.01, 880.0},
    {OXIDIZER_HYDROGEN_PEROXIDE,"Hydrogen Peroxide",    0.0,  0.0,  34.01, 2000.0}
};

const FuelProperties* flame_get_fuel_properties(FuelType fuel) {
    if (fuel >= FUEL_NUM_FUELS) return NULL;
    return &fuel_database[fuel];
}

const OxidizerProperties* flame_get_oxidizer_properties(OxidizerType ox) {
    if (ox >= OXIDIZER_NUM_TYPES) return NULL;
    return &oxidizer_database[ox];
}

/* ================================================================
 * L1: Equivalence Ratio
 * ================================================================ */

double flame_equivalence_ratio(double far_actual, double far_stoich) {
    if (far_stoich <= 0) return -1.0;  /* Invalid input guard */
    return far_actual / far_stoich;
}

double flame_stoich_far(FuelType fuel, OxidizerType ox) {
    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    const OxidizerProperties *op = flame_get_oxidizer_properties(ox);
    if (!fp || !op) return -1.0;

    /* Stoichiometric O2 requirement: a = n_carbon + n_hydrogen/4 - n_oxygen/2 */
    double a = fp->n_carbon + fp->n_hydrogen / 4.0 - fp->n_oxygen / 2.0;
    if (a <= 0) return -1.0;

    /* Mass of O2 needed per mole of fuel */
    double m_o2_needed = a * 32.0;  /* O2 MW = 32 g/mol */
    /* Mass of oxidizer providing that O2 */
    double m_ox_needed = m_o2_needed / op->o2_mole_fraction;
    /* Stoichiometric fuel-air ratio (mass) */
    return fp->mw / m_ox_needed;
}

/* ================================================================
 * L2: Mixture Fraction (Bilger)
 * ================================================================ */

double flame_stoich_mixture_fraction(const FuelProperties *fuel,
                                      const OxidizerProperties *ox) {
    if (!fuel || !ox) return -1.0;
    if (ox->o2_mole_fraction <= 0) return -1.0;

    /* Stoichiometric oxygen-to-fuel mass ratio: nu = m_O2 / m_fuel */
    double a = fuel->n_carbon + fuel->n_hydrogen / 4.0 - fuel->n_oxygen / 2.0;
    double nu = a * 32.0 / fuel->mw;

    /* Z_st = Y_O2,ox / (nu * Y_F,fuel + Y_O2,ox)
       For pure fuel stream: Y_F,fuel = 1
       Y_O2,ox = mass fraction of O2 in oxidizer */
    double y_o2_ox = ox->o2_mole_fraction * 32.0 / ox->mw;

    return y_o2_ox / (nu + y_o2_ox);
}

/* ================================================================
 * L2: Flame Regime Classification
 * ================================================================ */

FlameRegime flame_classify_regime(double re, double phi, int is_premixed) {
    /* Detonation regime: extremely high Re */
    if (re > 1e6) return FLAME_REGIME_DETONATION;

    if (is_premixed) {
        /* Critical Reynolds number for premixed flame transition ~2300 */
        if (re < 2300.0) return FLAME_REGIME_PREMIXED_LAMINAR;
        return FLAME_REGIME_PREMIXED_TURBULENT;
    } else {
        /* Diffusion flame transition ~2000 for co-flow */
        if (re < 2000.0) return FLAME_REGIME_DIFFUSION_LAMINAR;

        /* Mild combustion: highly diluted, low temperature rise
           Typically associated with very lean or very high Re */
        if (phi < 0.3 && re > 10000.0) return FLAME_REGIME_MILD_COMBUSTION;

        return FLAME_REGIME_DIFFUSION_TURBULENT;
    }
}

/* ================================================================
 * L2: Flammability Check
 * ================================================================ */

int flame_is_flammable(FuelType fuel, double phi) {
    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    if (!fp) return 0;

    /* Convert phi to volume fraction using stoichiometric molar ratio */
    double a = fp->n_carbon + fp->n_hydrogen / 4.0 - fp->n_oxygen / 2.0;
    double total_moles = 1.0 + a * 4.76;  /* 1 fuel + a*4.76 air */
    double x_fuel_vol = 1.0 / total_moles * 100.0;

    /* Scale by phi: lower phi = leaner = lower fuel concentration */
    double x_fuel_actual = x_fuel_vol * phi;

    if (x_fuel_actual < fp->flammability_lower) return 0;
    if (x_fuel_actual > fp->flammability_upper) return 0;
    return 1;
}

/* ================================================================
 * L3: String Lookups
 * ================================================================ */

static const char* flame_zone_names[] = {
    "Unburned", "Preheat", "Reaction", "Oxidation", "Post-flame"
};

const char* flame_zone_name(FlameZone zone) {
    if (zone >= FLAME_ZONE_NUM_ZONES) return "Unknown";
    return flame_zone_names[zone];
}

static const char* flame_regime_names[] = {
    "Premixed Laminar", "Premixed Turbulent",
    "Diffusion Laminar", "Diffusion Turbulent",
    "Partially Premixed", "Triple Flame",
    "Mild Combustion", "Detonation"
};

const char* flame_regime_name(FlameRegime regime) {
    if (regime >= FLAME_REGIME_NUM_REGIMES) return "Unknown";
    return flame_regime_names[regime];
}

/* ================================================================
 * L4: Conservation — Stoichiometric Coefficients
 * ================================================================ */

int flame_stoichiometric_coefficients(FuelType fuel, double phi,
                                        StoichiometricCoefficients *sc) {
    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    if (!fp || !sc || phi <= 0) return -1;

    double x = fp->n_carbon;
    double y = fp->n_hydrogen;
    double z = fp->n_oxygen;

    /* Stoichiometric O2 requirement */
    double a_st = x + y / 4.0 - z / 2.0;
    sc->a_st = a_st;

    if (phi <= 1.0) {
        /* Lean or stoichiometric: complete combustion with excess O2 */
        sc->n_co2 = x;
        sc->n_h2o = y / 2.0;
        sc->n_n2 = 3.76 * a_st / phi;
        sc->n_o2 = a_st * (1.0 / phi - 1.0);
    } else {
        /* Rich: water-gas shift equilibrium
           CO + H2O <-> CO2 + H2, Kp = [CO2][H2]/([CO][H2O])
           Let alpha = moles of CO2 formed (CO = x - alpha)
                        moles of H2O consumed = y/2 - alpha
                        H2 formed = y/2 - alpha (from H balance)
           Actually: CO2 + H2 <-> CO + H2O
           Initial: CO2=0, H2=0, CO=x, H2O=y/2
           At equilibrium:
             Kp = (alpha)*(alpha) / ((x-alpha)*(y/2-alpha))
           Solve quadratic: alpha^2(Kp-1) + alpha*Kp*(x+y/2) - Kp*x*y/2 = 0
        */
        double t_guess = 1800.0;  /* Typical rich flame temperature ~1800K */
        double kp = flame_water_gas_shift_Kp(t_guess);

        double a_coeff = kp - 1.0;
        double b_coeff = kp * (x + y / 2.0);
        double c_coeff = -kp * x * y / 2.0;

        double alpha;
        if (fabs(a_coeff) < 1e-10) {
            /* Kp ~ 1, degenerate case */
            alpha = -c_coeff / b_coeff;
        } else {
            double disc = b_coeff * b_coeff - 4.0 * a_coeff * c_coeff;
            if (disc < 0) disc = 0;
            alpha = (-b_coeff + sqrt(disc)) / (2.0 * a_coeff);
        }

        /* Clamp to physical bounds */
        if (alpha < 0) alpha = 0;
        if (alpha > x) alpha = x;

        sc->n_co2 = alpha;
        sc->n_h2o = y / 2.0 - alpha;
        sc->n_n2 = 3.76 * a_st / phi;
        sc->n_o2 = 0.0;
    }

    sc->total_products = sc->n_co2 + sc->n_h2o + sc->n_n2 + sc->n_o2;
    sc->mw_products = (sc->n_co2 * 44.01 + sc->n_h2o * 18.015
                       + sc->n_n2 * 28.013 + sc->n_o2 * 32.0)
                      / sc->total_products;
    return 0;
}

/* ================================================================
 * L4: Thermodynamic Property Functions
 * ================================================================ */

double flame_ideal_gas_density(double temperature, double pressure,
                                 double mw) {
    if (temperature <= 0 || pressure <= 0 || mw <= 0) return -1.0;
    /* rho = p * MW / (R * T)
       mw in [g/mol] -> [kg/mol] */
    return pressure * (mw / 1000.0) / (R_UNIVERSAL * temperature);
}

double flame_thermal_diffusivity(double temperature, double pressure,
                                   double mw, double cp, double k) {
    double rho = flame_ideal_gas_density(temperature, pressure, mw);
    if (rho <= 0 || cp <= 0) return -1.0;
    return k / (rho * cp);
}

double flame_lewis_number(double alpha, double d_mass) {
    if (d_mass <= 0) return -1.0;
    return alpha / d_mass;
}

double flame_zeldovich_number(double e_activation, double tb, double tu) {
    if (tb <= 0) return -1.0;
    return e_activation * 1000.0 * (tb - tu) / (R_UNIVERSAL * tb * tb);
}

double flame_damkohler_number(double tau_flow, double tau_chem) {
    if (tau_chem <= 0) return -1.0;
    return tau_flow / tau_chem;
}

double flame_karlovitz_number(double tau_chem, double tau_kolmogorov) {
    if (tau_kolmogorov <= 0) return -1.0;
    return tau_chem / tau_kolmogorov;
}

/* ================================================================
 * L4: NASA Polynomial Enthalpy (7-coefficient format)
 *
 * NASA coefficients for key combustion species (T in K, 300-5000 K range)
 * Data from Burcat & Ruscic (2005), Goos et al. (2011)
 *
 * Species indices:
 *   0 = CO2, 1 = H2O, 2 = CO, 3 = O2, 4 = N2,
 *   5 = H2, 6 = OH, 7 = H, 8 = O, 9 = NO, 10 = CH4
 *
 * Each entry: [a1, a2, a3, a4, a5, a6, a7] for high-T range (1000-5000 K)
 *             [a1, a2, a3, a4, a5, a6, a7] for low-T range (300-1000 K)
 * ================================================================ */

typedef struct {
    double hi[7];  /* High temperature coefficients (1000-5000 K) */
    double lo[7];  /* Low temperature coefficients (300-1000 K) */
} NasaCoeffs;

static const NasaCoeffs nasa_database[] = {
    /* CO2 */
    {{4.63659493, 2.74113991e-3, -9.95811331e-7, 1.60373069e-10, -9.16103468e-15, -49024.64, -1.93481983},
     {2.35681269, 8.98410302e-3, -7.12203439e-6, 2.45728898e-9, -1.42885566e-13, -48373.14, 9.90088311}},
    /* H2O */
    {{2.67203889, 3.05631371e-3, -8.73017752e-7, 1.20099681e-10, -6.39161817e-15, -29899.16, 6.86295158},
     {3.38552842, 3.49418715e-3, -5.80011705e-6, 6.98999294e-9, -2.50938295e-12, -30206.26, 2.59023918}},
    /* CO */
    {{3.04846248, 1.35166577e-3, -4.85793763e-7, 7.88533949e-11, -4.69806385e-15, -14266.12, 6.01708122},
     {3.57935664, -6.10335014e-4, 1.01680770e-6, 9.07005078e-10, -6.36150568e-13, -14344.32, 3.50840466}},
    /* O2 */
    {{3.66082919, 6.56365311e-4, -1.41149460e-7, 2.05797637e-11, -1.29913224e-15, -1215.977, 3.41516093},
     {3.78247894, -2.99682701e-3, 9.84741447e-6, -9.68129538e-9, 3.24372565e-12, -1063.943, 3.65769094}},
    /* N2 */
    {{2.95249481, 1.39689487e-3, -4.92631652e-7, 7.86010369e-11, -4.60754749e-15, -923.949, 5.87176179},
     {3.53110512, -1.23664884e-4, -5.02998542e-7, 2.43529629e-9, -1.40879969e-12, -1046.947, 2.96734874}},
    /* H2 */
    {{3.33704221, -4.94024631e-5, 3.78009280e-7, -7.49193367e-11, 3.88317293e-15, -960.125, -3.20323360},
     {2.34401191, 7.98042321e-3, -1.94781013e-5, 2.01571382e-8, -7.37615661e-12, -917.932, 0.68296257}},
    /* OH */
    {{2.86469973, 1.08625626e-3, -2.75285485e-7, 4.12599042e-11, -2.55007918e-15, 3687.637, 5.70151717},
     {3.63729918, 1.84039647e-4, 2.21195004e-6, -2.44930119e-9, 7.23714312e-13, 3624.786, 1.89374042}},
    /* H */
    {{2.49998109, 5.26338839e-8, -1.99855523e-11, 3.26432275e-15, -2.04998784e-19, 25473.64, -0.44646880},
     {2.5, 0.0, 0.0, 0.0, 0.0, 25473.64, -0.44646880}},
    /* O */
    {{2.54201154, -2.75550014e-5, -3.09611268e-9, 4.54706039e-12, -4.36697461e-16, 29230.40, 4.92037026},
     {3.16818062, -3.27921429e-3, 6.64104675e-6, -6.12531815e-9, 2.11264059e-12, 29122.26, 2.05177552}},
    /* NO */
    {{3.26056118, 1.19108857e-3, -4.29178090e-7, 6.94582992e-11, -4.03301426e-15, 9920.795, 6.36941508},
     {3.37609737, 1.25303345e-3, -3.30878783e-6, 5.21672612e-9, -2.44639879e-12, 9817.462, 5.82988441}},
    /* CH4 */
    {{1.68344897, 1.02377010e-2, -3.87589719e-6, 6.78546733e-10, -4.50345934e-14, -10079.78, 9.61011952},
     {5.14919548, -1.36699657e-2, 4.91581849e-5, -4.84781130e-8, 1.66607283e-11, -10247.65, -4.63846668}}
};

double flame_nasa_enthalpy(int species_index, double temperature) {
    if (species_index < 0 || species_index >= 11) return 0.0;
    if (temperature <= 0) return 0.0;

    const NasaCoeffs *coeffs = &nasa_database[species_index];
    const double *a;

    if (temperature >= 1000.0) {
        a = coeffs->hi;
    } else {
        a = coeffs->lo;
    }

    /* h/(R*T) = a1 + a2*T/2 + a3*T^2/3 + a4*T^3/4 + a5*T^4/5 + a6/T */
    double t = temperature;
    double t2 = t * t;
    double t3 = t2 * t;
    double t4 = t3 * t;

    double h_over_RT = a[0] + a[1] * t / 2.0 + a[2] * t2 / 3.0
                       + a[3] * t3 / 4.0 + a[4] * t4 / 5.0 + a[5] / t;

    return h_over_RT * R_UNIVERSAL * t;
}

/* ================================================================
 * L4: Water-Gas Shift Equilibrium Constant
 *
 * ln Kp(T) = f(T) from JANAF tables
 * Approximation valid for 600-2500 K:
 * ln Kp = -3.393 + 4050/T
 * (accuracy ~5% over the range)
 *
 * Reference: JANAF Thermochemical Tables, 4th Ed. (1998)
 * ================================================================ */

double flame_water_gas_shift_Kp(double temperature) {
    if (temperature <= 0) return -1.0;
    /* JANAF fit: ln Kp = A + B/T + C/T^2
       CO + H2O <-> CO2 + H2
       A = -3.393, B = 4050, C = -100000 */
    double inv_t = 1.0 / temperature;
    double ln_kp = -3.393 + 4050.0 * inv_t - 100000.0 * inv_t * inv_t;
    return exp(ln_kp);
}

/* ================================================================
 * L3: Adiabatic Flame Temperature (simplified energy balance)
 * ================================================================ */

double flame_adiabatic_temperature(FuelType fuel, double phi,
                                     double t_initial, double p) {
    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    if (!fp) return -1.0;
    if (!flame_is_flammable(fuel, phi)) return -1.0;
    (void)p;  /* Pressure reserved for future dissociation correction */

    /* Compute stoichiometry */
    StoichiometricCoefficients sc;
    if (flame_stoichiometric_coefficients(fuel, phi, &sc) != 0) return -1.0;

    /* Use a simplified energy balance:
       Tad = T_initial + LHV / (m_products * cp_avg)
       where m_products = mass of products per kg of fuel */
    double m_fuel = fp->mw / 1000.0;  /* kg/mol */
    double m_products = sc.total_products * sc.mw_products / 1000.0; /* kg products / mol fuel */
    double m_products_per_kg_fuel = m_products / m_fuel;

    /* LHV in J/kg */
    double lhv_j = fp->lhv * 1e6;
    /* cp_avg for products ~1200-1400 J/(kg*K) depending on composition */
    double cp_n2 = 1200.0;
    double cp_co2 = 1300.0;
    double cp_h2o = 2200.0;
    double total_moles = sc.n_co2 + sc.n_h2o + sc.n_n2 + sc.n_o2;
    double cp_avg = (sc.n_co2 * cp_co2 + sc.n_h2o * cp_h2o
                     + sc.n_n2 * cp_n2 + sc.n_o2 * cp_n2) / total_moles;

    double delta_t = lhv_j / (m_products_per_kg_fuel * cp_avg);

    /* Apply dissociation correction (~5% reduction at high T) */
    double tad = t_initial + delta_t;
    if (tad > 2000.0) {
        tad *= 0.95;
    }

    return tad;
}

/* ================================================================
 * L2: Central Function — Compute Laminar Flame State
 * ================================================================ */

int flame_compute_laminar_state(FuelType fuel, double phi,
                                  double tu, double p,
                                  LaminarFlameState *state) {
    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    if (!fp || !state || phi <= 0 || tu <= 0 || p <= 0) return -1;
    if (!flame_is_flammable(fuel, phi)) return -1;

    state->tu = tu;
    state->p = p;
    state->phi = phi;

    /* Adiabatic flame temperature */
    double tad = flame_adiabatic_temperature(fuel, phi, tu, p);
    if (tad < 0) return -1;
    state->tb = tad;

    /* Unburned density: approximate as air at Tu */
    state->rho_u = flame_ideal_gas_density(tu, p, 29.0);
    state->rho_b = flame_ideal_gas_density(tad, p, 29.0);

    /* Laminar burning velocity: use Metghalchi & Keck correlation */
    extern double flame_speed_metghalchi_keck(FuelType fuel, double phi,
                                                double tu, double p);
    double sl_cm_s = flame_speed_metghalchi_keck(fuel, phi, tu, p / 101325.0);
    state->sl = sl_cm_s / 100.0;  /* cm/s -> m/s */

    /* Thermal diffusivity: approximate for air at Tu */
    double k_air = 0.026;  /* [W/(m*K)] */
    double cp_air = 1005.0; /* [J/(kg*K)] */
    state->alpha_u = flame_thermal_diffusivity(tu, p, 29.0, cp_air, k_air);

    /* Mass diffusivity: approximate D ~ alpha (Le ~ 1 for most fuels) */
    state->d_mass = state->alpha_u * 0.95;  /* Slight Lewis number effect */

    /* Lewis number */
    state->le = flame_lewis_number(state->alpha_u, state->d_mass);

    /* Laminar flame thickness */
    state->delta_l = state->alpha_u / state->sl;

    /* Zeldovich number */
    state->ze = flame_zeldovich_number(fp->e_activation, tad, tu);

    /* Reaction zone thickness */
    state->delta_r = state->delta_l / state->ze;

    /* Mass burning flux */
    state->mass_burning_flux = state->rho_u * state->sl;

    /* Peak heat release rate:
       q_dot_max ~ rho_u * SL * LHV / delta_r / (1+phi*AFR_stoich) */
    double lhv_j = fp->lhv * 1e6;
    state->q_dot_max = state->mass_burning_flux * lhv_j
                       / (state->delta_r * (1.0 + fp->afr_stoich_mass));

    /* Damkohler and Karlovitz numbers set to laminar defaults (Da >> 1, Ka << 1) */
    state->da = 100.0;
    state->ka = 0.01;

    /* Markstein number: approximate from Lewis number effect
       Ma ~ (1/Le - 1) * Ze/2  (asymptotic theory for weak stretch) */
    state->ma = (1.0 / state->le - 1.0) * state->ze / 2.0;

    return 0;
}

void flame_temperature_profile_free(FlameTemperatureProfile *profile) {
    if (!profile) return;
    free(profile->eta);
    free(profile->temperature);
    free(profile->heat_release);
    free(profile->progress_variable);
    free(profile->fuel_mass_fraction);
    free(profile->o2_mass_fraction);
    profile->eta = NULL;
    profile->temperature = NULL;
    profile->heat_release = NULL;
    profile->progress_variable = NULL;
    profile->fuel_mass_fraction = NULL;
    profile->o2_mass_fraction = NULL;
    profile->n_points = 0;
}
