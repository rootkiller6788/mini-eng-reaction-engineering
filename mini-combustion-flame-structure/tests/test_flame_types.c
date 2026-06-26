/**
 * @file test_flame_types.c
 * Tests for flame type definitions, fuel database, basic lookups
 * Tests L1-L4 definitions and conservation laws
 */
#include "flame_types.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>

static int run = 0, pass = 0;
#define T(n) do{run++;printf("  TEST: %s... ",n);}while(0)
#define P() do{pass++;printf("PASS\n");}while(0)
#define C(c) do{if(!(c)){printf("FAIL at %d: %s\n",__LINE__,#c);return 1;}}while(0)
#define CA(a,b,t) C(fabs((a)-(b))<(t))

int main(void) {
    printf("=== Test: flame_types ===\n");

    T("Fuel database"); {
        const FuelProperties *f = flame_get_fuel_properties(FUEL_METHANE);
        C(f != NULL); C(f->n_carbon == 1.0); C(f->n_hydrogen == 4.0);
        C(f->lhv > 40.0); C(f->sl_max > 30.0);
        C(f->flammability_lower > 0); C(f->flammability_upper > f->flammability_lower);
        C(flame_get_fuel_properties(FUEL_NUM_FUELS) == NULL);
    } P();

    T("Oxidizer database"); {
        const OxidizerProperties *a = flame_get_oxidizer_properties(OXIDIZER_AIR);
        C(a != NULL); C(fabs(a->o2_mole_fraction - 0.21) < 0.01);
        C(fabs(a->n2_mole_fraction - 0.79) < 0.01);
    } P();

    T("Equivalence ratio"); {
        double phi = flame_equivalence_ratio(0.05, 0.058);
        C(phi > 0 && phi < 1.0);
        phi = flame_equivalence_ratio(0.058, 0.058);
        CA(phi, 1.0, 0.001);
        phi = flame_equivalence_ratio(0.07, 0.058);
        C(phi > 1.0);
        C(flame_equivalence_ratio(0.05, 0.0) < 0);
    } P();

    T("Stoich FAR"); {
        double far = flame_stoich_far(FUEL_METHANE, OXIDIZER_AIR);
        C(far > 0.0 && far < 0.1);
    } P();

    T("Mixture fraction"); {
        const FuelProperties *ch4 = flame_get_fuel_properties(FUEL_METHANE);
        const OxidizerProperties *air = flame_get_oxidizer_properties(OXIDIZER_AIR);
        double zst = flame_stoich_mixture_fraction(ch4, air);
        C(zst > 0.01 && zst < 0.15);
    } P();

    T("Regime classification"); {
        C(flame_classify_regime(100, 1.0, 1) == FLAME_REGIME_PREMIXED_LAMINAR);
        C(flame_classify_regime(5000, 1.0, 1) == FLAME_REGIME_PREMIXED_TURBULENT);
        C(flame_classify_regime(100, 1.0, 0) == FLAME_REGIME_DIFFUSION_LAMINAR);
        C(flame_classify_regime(5000, 1.0, 0) == FLAME_REGIME_DIFFUSION_TURBULENT);
        C(flame_classify_regime(1e7, 1.0, 1) == FLAME_REGIME_DETONATION);
        C(flame_classify_regime(20000, 0.2, 0) == FLAME_REGIME_MILD_COMBUSTION);
    } P();

    T("Flammability"); {
        C(flame_is_flammable(FUEL_METHANE, 1.0) == 1);
        C(flame_is_flammable(FUEL_METHANE, 0.8) == 1);
        C(flame_is_flammable(FUEL_METHANE, 0.01) == 0);
        C(flame_is_flammable(FUEL_METHANE, 10.0) == 0);
    } P();

    T("Thermal diffusivity"); {
        double a = flame_thermal_diffusivity(298, 101325, 29, 1005, 0.026);
        C(a > 1e-6 && a < 1e-3);
        C(flame_thermal_diffusivity(0, 101325, 29, 1005, 0.026) < 0);
    } P();

    T("Ideal gas density"); {
        double r = flame_ideal_gas_density(298, 101325, 29);
        CA(r, 1.18, 0.15);
        C(flame_ideal_gas_density(0, 101325, 29) < 0);
    } P();

    T("NASA enthalpy"); {
        double h = flame_nasa_enthalpy(0, 298);
        C(h < 0); h = flame_nasa_enthalpy(0, 2000);
        C(h > -5e5);
        C(flame_nasa_enthalpy(-1, 300) == 0);
        C(flame_nasa_enthalpy(11, 300) == 0);
    } P();

    T("Water-gas shift Kp"); {
        double kp = flame_water_gas_shift_Kp(1000);
        C(kp > 0.1 && kp < 10);
        C(flame_water_gas_shift_Kp(0) < 0);
    } P();

    T("Adiabatic flame temp"); {
        double tad = flame_adiabatic_temperature(FUEL_METHANE, 1.0, 298, 101325);
        C(tad > 1800 && tad < 2600);
        C(flame_adiabatic_temperature(FUEL_METHANE, 0.001, 298, 101325) < 0);
    } P();

    T("Lewis number"); {
        CA(flame_lewis_number(2e-5, 2e-5), 1.0, 0.001);
        CA(flame_lewis_number(2e-5, 1e-5), 2.0, 0.001);
        C(flame_lewis_number(2e-5, 0) < 0);
    } P();

    T("Zeldovich number"); {
        double ze = flame_zeldovich_number(200, 2200, 300);
        C(ze > 5 && ze < 20);
        C(flame_zeldovich_number(200, 0, 300) < 0);
    } P();

    T("Damkohler/Karlovitz"); {
        CA(flame_damkohler_number(0.01, 0.001), 10.0, 0.01);
        CA(flame_karlovitz_number(0.01, 0.02), 0.5, 0.01);
        C(flame_damkohler_number(0.01, 0) < 0);
    } P();

    T("Laminar state"); {
        LaminarFlameState s;
        C(flame_compute_laminar_state(FUEL_METHANE, 1.0, 298, 101325, &s) == 0);
        C(s.tb > 1800); C(s.sl > 0); C(s.delta_l > 0); C(s.ze > 0);
    } P();

    T("Stoich coefficients"); {
        StoichiometricCoefficients sc;
        C(flame_stoichiometric_coefficients(FUEL_METHANE, 0.8, &sc) == 0);
        C(sc.n_co2 > 0); C(sc.n_o2 > 0);
        C(flame_stoichiometric_coefficients(FUEL_METHANE, 1.2, &sc) == 0);
        C(sc.n_co2 > 0);
    } P();

    printf("\n%d/%d tests passed\n", pass, run);
    return (pass == run) ? 0 : 1;
}
