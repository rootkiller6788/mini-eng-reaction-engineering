/**
 * @file flame_types.h
 * @brief Combustion flame types, classification, and core definitions
 *
 * Covers L1 (Definitions): All fundamental flame type structs and enumerations.
 * Knowledge sources:
 *   - Turns, "An Introduction to Combustion" (2012)
 *   - Kuo, "Principles of Combustion" (2005)
 *   - Law, "Combustion Physics" (2006)
 *   - Williams, "Combustion Theory" (1985)
 */

#ifndef FLAME_TYPES_H
#define FLAME_TYPES_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    FLAME_REGIME_PREMIXED_LAMINAR       = 0,
    FLAME_REGIME_PREMIXED_TURBULENT     = 1,
    FLAME_REGIME_DIFFUSION_LAMINAR      = 2,
    FLAME_REGIME_DIFFUSION_TURBULENT    = 3,
    FLAME_REGIME_PARTIALLY_PREMIXED     = 4,
    FLAME_REGIME_TRIPLE_FLAME           = 5,
    FLAME_REGIME_MILD_COMBUSTION        = 6,
    FLAME_REGIME_DETONATION             = 7,
    FLAME_REGIME_NUM_REGIMES            = 8
} FlameRegime;

typedef enum {
    FUEL_HYDROGEN       = 0,
    FUEL_METHANE        = 1,
    FUEL_ETHANE         = 2,
    FUEL_PROPANE        = 3,
    FUEL_N_BUTANE       = 4,
    FUEL_N_OCTANE       = 5,
    FUEL_METHANOL       = 6,
    FUEL_ETHANOL        = 7,
    FUEL_BENZENE        = 8,
    FUEL_ACETYLENE      = 9,
    FUEL_JP8            = 10,
    FUEL_DIESEL         = 11,
    FUEL_CO              = 12,
    FUEL_GENERIC        = 13,
    FUEL_NUM_FUELS      = 14
} FuelType;

typedef enum {
    OXIDIZER_AIR              = 0,
    OXIDIZER_PURE_OXYGEN      = 1,
    OXIDIZER_OXYGEN_ENRICHED  = 2,
    OXIDIZER_NITROUS_OXIDE    = 3,
    OXIDIZER_HYDROGEN_PEROXIDE = 4,
    OXIDIZER_NUM_TYPES        = 5
} OxidizerType;

typedef enum {
    FLAME_ZONE_UNBURNED     = 0,
    FLAME_ZONE_PREHEAT      = 1,
    FLAME_ZONE_REACTION     = 2,
    FLAME_ZONE_OXIDATION    = 3,
    FLAME_ZONE_POST_FLAME   = 4,
    FLAME_ZONE_NUM_ZONES    = 5
} FlameZone;

typedef enum {
    PROD_CO2       = 0,
    PROD_H2O       = 1,
    PROD_CO         = 2,
    PROD_NO         = 3,
    PROD_NO2        = 4,
    PROD_SO2        = 5,
    PROD_UHC        = 6,
    PROD_SOOT       = 7,
    PROD_O2         = 8,
    PROD_N2         = 9,
    PROD_OH         = 10,
    PROD_NUM        = 11
} ProductSpecies;

typedef enum {
    TURB_REGIME_WELL_STIRRED     = 0,
    TURB_REGIME_DISTRIBUTED_RXNS = 1,
    TURB_REGIME_CORRUGATED       = 2,
    TURB_REGIME_WRINKLED         = 3,
    TURB_REGIME_THIN_RXNS        = 4,
    TURB_REGIME_BROKEN_RXNS      = 5,
    TURB_REGIME_NUM_REGIMES      = 6
} TurbulentRegime;

typedef enum {
    COMBUSTOR_TYPE_BUNSEN_BURNER      = 0,
    COMBUSTOR_TYPE_SLOT_BURNER        = 1,
    COMBUSTOR_TYPE_SWIRL_STABILIZED   = 2,
    COMBUSTOR_TYPE_BLUFF_BODY         = 3,
    COMBUSTOR_TYPE_GAS_TURBINE_CAN    = 4,
    COMBUSTOR_TYPE_GAS_TURBINE_ANNULAR = 5,
    COMBUSTOR_TYPE_SI_ENGINE          = 6,
    COMBUSTOR_TYPE_CI_ENGINE          = 7,
    COMBUSTOR_TYPE_ROCKET_CHAMBER     = 8,
    COMBUSTOR_TYPE_INDUSTRIAL_FURNACE = 9,
    COMBUSTOR_TYPE_NUM_TYPES          = 10
} CombustorType;

typedef struct {
    FuelType type;
    const char *name;
    double n_carbon;
    double n_hydrogen;
    double n_oxygen;
    double mw;
    double lhv;
    double hhv;
    double afr_stoich_mass;
    double afr_stoich_molar;
    double tad_max;
    double sl_max;
    double flammability_lower;
    double flammability_upper;
    double e_activation;
} FuelProperties;

typedef struct {
    OxidizerType type;
    const char *name;
    double o2_mole_fraction;
    double n2_mole_fraction;
    double mw;
    double cp;
} OxidizerProperties;

typedef struct {
    double tu;
    double tb;
    double p;
    double phi;
    double sl;
    double delta_l;
    double delta_r;
    double rho_u;
    double rho_b;
    double alpha_u;
    double d_mass;
    double le;
    double ze;
    double da;
    double ka;
    double ma;
    double q_dot_max;
    double mass_burning_flux;
} LaminarFlameState;

typedef struct {
    double z_st;
    double beta_fuel;
    double beta_ox;
} MixtureFraction;

typedef struct {
    double r_inner;
    double r_outer;
    double v_fuel;
    double v_ox;
    double d_coeff;
    double flame_height;
    double flame_width;
    int is_overventilated;
} BurkeSchumannFlame;

typedef struct {
    double x_co2;
    double x_h2o;
    double x_co;
    double x_h2;
    double x_o2;
    double x_n2;
    double x_oh;
    double x_h;
    double x_o;
    double x_no;
    double x_ch4;
    double x_soot_ppm;
} SpeciesMoleFractions;

typedef struct {
    int n_points;
    double *eta;
    double *temperature;
    double *heat_release;
    double *progress_variable;
    double *fuel_mass_fraction;
    double *o2_mass_fraction;
} FlameTemperatureProfile;

typedef struct {
    double ei_nox;
    double ei_co;
    double ei_uhc;
    double ei_soot;
    double ei_co2;
    double ei_so2;
} EmissionIndices;

typedef struct {
    double a_st;
    double n_co2;
    double n_h2o;
    double n_n2;
    double n_o2;
    double total_products;
    double mw_products;
} StoichiometricCoefficients;

typedef struct {
    CombustorType type;
    const char *name;
    double characteristic_length;
    double inlet_temperature;
    double inlet_pressure;
    double mass_flow_rate;
    double phi_global;
    double residence_time;
    double thermal_power;
} CombustorParameters;

typedef struct {
    double u_prime;
    double l_integral;
    double l_taylor;
    double l_kolmogorov;
    double t_kolmogorov;
    double re_t;
    double da;
    double ka;
    double st;
    TurbulentRegime regime;
} TurbulentFlameState;

const FuelProperties* flame_get_fuel_properties(FuelType fuel);

const OxidizerProperties* flame_get_oxidizer_properties(OxidizerType ox);

double flame_equivalence_ratio(double far_actual, double far_stoich);

double flame_stoich_far(FuelType fuel, OxidizerType ox);

double flame_stoich_mixture_fraction(const FuelProperties *fuel,
                                      const OxidizerProperties *ox);

double flame_adiabatic_temperature(FuelType fuel, double phi,
                                     double t_initial, double p);

FlameRegime flame_classify_regime(double re, double phi, int is_premixed);

int flame_compute_laminar_state(FuelType fuel, double phi,
                                  double tu, double p,
                                  LaminarFlameState *state);

int flame_stoichiometric_coefficients(FuelType fuel, double phi,
                                        StoichiometricCoefficients *sc);

const char* flame_zone_name(FlameZone zone);

const char* flame_regime_name(FlameRegime regime);

int flame_is_flammable(FuelType fuel, double phi);

double flame_thermal_diffusivity(double temperature, double pressure,
                                   double mw, double cp, double k);

double flame_ideal_gas_density(double temperature, double pressure,
                                 double mw);

double flame_nasa_enthalpy(int species_index, double temperature);

double flame_water_gas_shift_Kp(double temperature);

void flame_temperature_profile_free(FlameTemperatureProfile *profile);

double flame_lewis_number(double alpha, double d_mass);

double flame_zeldovich_number(double e_activation, double tb, double tu);

double flame_damkohler_number(double tau_flow, double tau_chem);

double flame_karlovitz_number(double tau_chem, double tau_kolmogorov);

#ifdef __cplusplus
}
#endif

#endif /* FLAME_TYPES_H */
