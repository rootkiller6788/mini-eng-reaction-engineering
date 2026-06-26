/**
 * @file flame_structure.c
 * @brief Implementation: Flame zone structure, temperature/species profiles
 *
 * L2 Core Concepts: Premixed flame zone model, diffusion flame (Burke-Schumann)
 * L4 Conservation Laws: Energy equation, species conservation
 * L5 Engineering Methods: 1D profile computation, species equilibrium
 */

#include "flame_types.h"
#include "flame_structure.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define R_UNIVERSAL 8.314462618

/* ================================================================
 * L2: Premixed Flame Temperature Profile
 *
 * Uses piecewise model:
 *   Preheat zone (eta <= 0): T(eta) = Tu + (Tb-Tu) * exp(eta)
 *   Reaction zone (eta > 0): T(eta) = Tb - (Tb-Tu) * exp(-Ze*eta)
 *
 * This captures:
 *   - Exponential temperature rise in preheat zone (conduction-dominated)
 *   - Sharp temperature approach to Tb in reaction/post-flame zone
 *
 * Reference: Law (2006), Combustion Physics, Chapter 7
 * ================================================================ */

double flame_temperature_premixed_1d(double eta, double tu, double tb,
                                       double ze) {
    if (tu <= 0 || tb <= tu || ze <= 0) return -1.0;
    if (eta <= 0.0) {
        return tu + (tb - tu) * exp(eta);
    } else {
        return tb - (tb - tu) * exp(-ze * eta);
    }
}

/* ================================================================
 * L2: Heat Release Rate Profile
 *
 * Modeled as Gaussian centered at the reaction zone (eta ~ 0):
 * q_dot(eta) = q_dot_max * exp(-(eta*Ze)^2)
 *
 * This respects that the reaction zone width is deltaL/Ze.
 * ================================================================ */

double flame_heat_release_profile(double eta, double q_dot_max, double ze) {
    if (q_dot_max < 0 || ze <= 0) return -1.0;
    return q_dot_max * exp(-eta * eta * ze * ze);
}

/* ================================================================
 * L2: Reaction Progress Variable
 *
 * c(eta) = (T(eta) - Tu) / (Tb - Tu)
 *
 * c = 0 in unburned gas, c = 1 in burned gas.
 * The progress variable is a key concept in flamelet modeling
 * (Peters, 2000).
 * ================================================================ */

double flame_progress_variable(double eta, double tu, double tb, double ze) {
    double t = flame_temperature_premixed_1d(eta, tu, tb, ze);
    if (t < 0) return -1.0;
    return (t - tu) / (tb - tu);
}

/* ================================================================
 * L5: Compute Full Temperature Profile
 *
 * Allocates arrays and computes T, q_dot, c, Y_F, Y_O2
 * at n_points uniformly spaced from eta_min to eta_max.
 * ================================================================ */

int flame_compute_temperature_profile(int n_points, double eta_min,
                                       double eta_max,
                                       const LaminarFlameState *state,
                                       FlameTemperatureProfile *profile) {
    if (!state || !profile || n_points < 2) return -1;
    if (eta_max <= eta_min) return -1;

    profile->n_points = n_points;
    profile->eta = (double*)malloc(n_points * sizeof(double));
    profile->temperature = (double*)malloc(n_points * sizeof(double));
    profile->heat_release = (double*)malloc(n_points * sizeof(double));
    profile->progress_variable = (double*)malloc(n_points * sizeof(double));
    profile->fuel_mass_fraction = (double*)malloc(n_points * sizeof(double));
    profile->o2_mass_fraction = (double*)malloc(n_points * sizeof(double));

    if (!profile->eta || !profile->temperature || !profile->heat_release
        || !profile->progress_variable || !profile->fuel_mass_fraction
        || !profile->o2_mass_fraction) {
        flame_temperature_profile_free(profile);
        return -1;
    }

    double deta = (eta_max - eta_min) / (n_points - 1);
    double ze = state->ze;
    double tu = state->tu;
    double tb = state->tb;

    for (int i = 0; i < n_points; i++) {
        double eta = eta_min + i * deta;
        profile->eta[i] = eta;
        profile->temperature[i] = flame_temperature_premixed_1d(
            eta, tu, tb, ze);
        profile->heat_release[i] = flame_heat_release_profile(
            eta, state->q_dot_max, ze);
        profile->progress_variable[i] = flame_progress_variable(
            eta, tu, tb, ze);
    }

    return 0;
}

/* ================================================================
 * L3: Species Mass Fraction Profile
 *
 * For lean premixed flame: both fuel and O2 decrease linearly
 * with progress variable (assuming fast chemistry, unity Lewis).
 *
 * Y_F(c) = Y_F,u * (1 - c)
 * Y_O2(c) = Y_O2,u - (Y_O2,u - Y_O2,b) * c
 *
 * For stoichiometric: Y_O2,b ~ Y_F,b ~ 0
 *
 * Returns profile values at a single eta position.
 * ================================================================ */

void flame_species_profile_premixed(double eta, double y_fuel_u,
                                      double y_o2_u, double tu,
                                      double tb, double ze,
                                      double *y_fuel, double *y_o2) {
    double c = flame_progress_variable(eta, tu, tb, ze);

    if (y_fuel) {
        *y_fuel = y_fuel_u * (1.0 - c);
        if (*y_fuel < 0) *y_fuel = 0.0;
    }
    if (y_o2) {
        /* Assume complete O2 consumption at c=1 for stoichiometric */
        double y_o2_b = 0.0;
        *y_o2 = y_o2_u - (y_o2_u - y_o2_b) * c;
        if (*y_o2 < 0) *y_o2 = 0.0;
    }
}

/* ================================================================
 * L4: Product Species from Atom Balances
 *
 * For complete combustion CxHyOz + a_st(O2+3.76N2):
 *
 * Lean (phi <= 1): complete conversion to CO2, H2O, excess O2
 * Rich (phi > 1): water-gas shift equilibrium
 *
 * The water-gas shift reaction:
 *   CO + H2O <-> CO2 + H2,  Kp(T)
 *
 * At equilibrium:
 *   Kp = (n_CO2 * n_H2) / (n_CO * n_H2O)
 *
 * Atom balances (per mole fuel):
 *   C: n_CO2 + n_CO = x
 *   H: 2*n_H2O + 2*n_H2 = y  (water + molecular hydrogen)
 *   O: 2*n_CO2 + n_CO + n_H2O + 2*n_O2 = 2*a_st + z
 *   N: n_N2 = 3.76*a_st
 *
 * For rich mixtures, we assume O2 is fully consumed (n_O2 = 0).
 * Solve for n_CO2, n_CO, n_H2O, n_H2 using atom balance and
 * water-gas shift equilibrium.
 * ================================================================ */

int flame_product_species(FuelType fuel, double phi, double t,
                            SpeciesMoleFractions *species) {
    const FuelProperties *fp = flame_get_fuel_properties(fuel);
    if (!fp || !species || phi <= 0) return -1;

    double x = fp->n_carbon;
    double y = fp->n_hydrogen;
    double z = fp->n_oxygen;
    double a_st = x + y / 4.0 - z / 2.0;

    double n_co2, n_h2o, n_co, n_h2, n_o2, n_n2;

    if (phi <= 1.0) {
        /* Lean: complete combustion */
        n_co2 = x;
        n_h2o = y / 2.0;
        n_co = 0.0;
        n_h2 = 0.0;
        n_o2 = a_st * (1.0 / phi - 1.0);
        n_n2 = 3.76 * a_st / phi;
    } else {
        /* Rich: water-gas shift equilibrium */
        /* O2 fully consumed, n_o2 = 0 */
        n_o2 = 0.0;
        n_n2 = 3.76 * a_st / phi;

        /* Available O atoms from intake air + fuel:
           O_from_air = 2*a_st/phi
           O_from_fuel = z
           Total O = 2*a_st/phi + z */

        double o_total = 2.0 * a_st / phi + z;

        /* CO2 + CO = x (carbon)
           2*CO2 + CO + H2O = o_total (oxygen: CO2 uses 2 O, CO uses 1, H2O uses 1)
           H2O + H2 = y/2 (hydrogen: H2O has 2 H, H2 has 2 H) */

        /* Let n_CO2 = alpha, n_CO = x - alpha
           Then H2O = o_total - 2*alpha - (x - alpha) = o_total - alpha - x
           And H2 = y/2 - H2O = y/2 - o_total + alpha + x */

        double kp = flame_water_gas_shift_Kp(t);

        /* Solve: Kp = (n_CO2 * n_H2) / (n_CO * n_H2O)
           = alpha * (y/2 - o_total + alpha + x) / ((x - alpha) * (o_total - alpha - x))

           Rearranged: Kp * (x - alpha) * (o_total - alpha - x)
                      = alpha * (y/2 - o_total + alpha + x)

           Let: A = o_total - x
                B = y/2 - o_total + x
           Then: Kp * (x - alpha) * (A - alpha) = alpha * (B + alpha)

           Kp * (x*A - x*alpha - A*alpha + alpha^2) = alpha*B + alpha^2
           Kp*x*A - Kp*(x+A)*alpha + Kp*alpha^2 = alpha*B + alpha^2

           (Kp - 1)*alpha^2 - [Kp*(x+A) + B]*alpha + Kp*x*A = 0 */

        double A = o_total - x;
        double B = y / 2.0 - o_total + x;

        /* Clamp values */
        if (A < 0) A = 0;

        double a_coeff = kp - 1.0;
        double b_coeff = -(kp * (x + A) + B);
        double c_coeff = kp * x * A;

        double alpha;
        if (fabs(a_coeff) < 1e-10) {
            alpha = (b_coeff != 0) ? -c_coeff / b_coeff : x / 2.0;
        } else {
            double disc = b_coeff * b_coeff - 4.0 * a_coeff * c_coeff;
            if (disc < 0) disc = 0;
            double root1 = (-b_coeff + sqrt(disc)) / (2.0 * a_coeff);
            double root2 = (-b_coeff - sqrt(disc)) / (2.0 * a_coeff);
            /* Pick the root in [0, x] */
            if (root1 >= 0 && root1 <= x)
                alpha = root1;
            else
                alpha = root2;
        }

        if (alpha < 0) alpha = 0;
        if (alpha > x) alpha = x;

        n_co2 = alpha;
        n_co = x - alpha;
        n_h2o = o_total - 2.0 * alpha - n_co;
        n_h2 = y / 2.0 - n_h2o;

        /* Clamp */
        if (n_h2o < 0) { n_h2o = 0; n_h2 = y / 2.0; }
        if (n_h2 < 0) n_h2 = 0;
    }

    double total = n_co2 + n_h2o + n_co + n_h2 + n_o2 + n_n2;
    if (total <= 0) return -1;

    memset(species, 0, sizeof(SpeciesMoleFractions));
    species->x_co2 = n_co2 / total;
    species->x_h2o = n_h2o / total;
    species->x_co = n_co / total;
    species->x_h2 = n_h2 / total;
    species->x_o2 = n_o2 / total;
    species->x_n2 = n_n2 / total;

    return 0;
}

/* ================================================================
 * L2: Burke-Schumann Diffusion Flame Solution
 *
 * For a co-flow configuration (fuel in inner tube, oxidizer in
 * outer annulus), the mixture fraction field is:
 *
 * Z(r,x) = C_0 + sum_{n=1}^\infty C_n * J_0(lambda_n * r/R_o)
 *           * exp(-lambda_n^2 * D * x / (v * R_o^2))
 *
 * where J_0 is the Bessel function of the first kind, order 0.
 *
 * The flame height L_f is found by solving Z(0, L_f) = Z_st.
 *
 * For overventilated flames (excess oxidizer):
 *   L_f ~ (v_f * R_i^2) / (4 * D) * (1 / Z_st)
 *
 * Reference: Burke & Schumann, Ind. Eng. Chem. 20 (1928) 998
 *
 * Implementation note: We use the analytical approximation for
 * the flame height derived from the first eigenmode.
 * ================================================================ */

/* Compute J_0(x) using series expansion (sufficient for near-axis) */
static double bessel_j0(double x) {
    double sum = 0.0;
    double term = 1.0;
    double x2 = -x * x / 4.0;
    for (int k = 0; k < 20; k++) {
        sum += term;
        if (fabs(term) < 1e-15 * fabs(sum)) break;
        term *= x2 / ((k + 1) * (k + 1));
    }
    return sum;
}

/* Find the nth positive zero of J_0(x) */
static double bessel_j0_zero(int n) {
    /* First 20 zeros of J_0 from Abramowitz & Stegun */
    static const double zeros[] = {
        2.4048255577, 5.5200781103, 8.6537279129,
        11.7915344390, 14.9309177086, 18.0710639679,
        21.2116366299, 24.3524715308, 27.4934791320,
        30.6346064684, 33.7758192137, 36.9170983537,
        40.0584257646, 43.1997917132, 46.3411871881,
        49.4826098974, 52.6240518411, 55.7655107550,
        58.9069839261, 62.0484691902
    };
    if (n < 1) n = 1;
    if (n <= 20) return zeros[n - 1];
    /* Large-n asymptotic: lambda_n ~ (n - 1/4)*pi */
    return (n - 0.25) * M_PI;
}

int flame_burke_schumann_solve(BurkeSchumannFlame *flame) {
    if (!flame) return -1;
    if (flame->r_inner <= 0 || flame->r_outer <= flame->r_inner) return -1;
    if (flame->d_coeff <= 0) return -1;

    double ri = flame->r_inner;
    double ro = flame->r_outer;
    double v_f = flame->v_fuel;
    double v_o = flame->v_ox;

    /* Effective velocity (assuming near-unity density ratio) */
    double v_eff = (ri * ri / (ro * ro)) * v_f
                   + (1.0 - ri * ri / (ro * ro)) * v_o;

    /* Stoichiometric mixture fraction (simplified:
       Z_st ~ 1 / (1 + nu) where nu is stoichiometric O2/F ratio) */
    double z_st = 0.065;  /* Default for methane-air ~0.065 */
    /* For fuel in inner tube: C_0 = (v_f/v_eff)*(ri/ro)^2 */
    double c0 = (v_f / v_eff) * (ri * ri) / (ro * ro);

    flame->is_overventilated = (c0 < z_st) ? 1 : 0;

    /* Compute flame height using first eigenmode approximation:
       Z(0, x) = C_0 + sum C_n * exp(-lambda_n^2 * D * x / (v_eff * ro^2))
       At x = L_f: Z(0, L_f) = z_st

       For C_0 < Z_st (overventilated):
         L_f ~ (v_eff * ro^2 / D) * (1/lambda_1^2) * ln((C_1)/(z_st - C_0))
       where C_1 = (2/ro^2) * integral_0^ro r * (Z(r,0) - C_0) * J_0(lambda_1*r/ro) dr

       Simplified: C_1 ~ 2*(ri/ro)*(v_f/v_eff)*J_1(lambda_1*ri/ro)/lambda_1
    */

    double lambda_1 = bessel_j0_zero(1);

    /* J_1(x) approximation: J_1(x) = -J_0'(x) */
    /* Approximate C_1 coefficient */
    double j1_arg = lambda_1 * ri / ro;
    /* J_1(x) ~ x/2 - x^3/16 + x^5/384 for small x */
    double j1_val = j1_arg / 2.0 - j1_arg * j1_arg * j1_arg / 16.0
                    + j1_arg * j1_arg * j1_arg * j1_arg * j1_arg / 384.0;

    double c1 = 2.0 * ri / ro * v_f / v_eff * j1_val / lambda_1;

    if (flame->is_overventilated) {
        double ratio = (z_st - c0) / c1;
        if (ratio > 0 && ratio < 1.0) {
            flame->flame_height = v_eff * ro * ro / flame->d_coeff
                                  / (lambda_1 * lambda_1) * log(1.0 / ratio);
        } else if (ratio <= 0) {
            flame->flame_height = 0.0;
        } else {
            flame->flame_height = v_eff * ro * ro / flame->d_coeff
                                  / (lambda_1 * lambda_1) * log(c1 / (z_st - c0));
        }
    } else {
        /* Underventilated: flame reaches outer wall */
        flame->flame_height = v_eff * ro * ro / flame->d_coeff
                              / (lambda_1 * lambda_1)
                              * log(c1 / (c0 - z_st));
    }

    flame->flame_width = 2.0 * ri * 1.2;

    return 0;
}

double flame_burke_schumann_Z(double r, double x,
                                const BurkeSchumannFlame *flame) {
    if (!flame) return -1.0;
    if (r < 0 || r > flame->r_outer) return -1.0;

    double ri = flame->r_inner;
    double ro = flame->r_outer;
    double v_f = flame->v_fuel;
    double v_o = flame->v_ox;
    double D = flame->d_coeff;

    double v_eff = (ri * ri / (ro * ro)) * v_f
                   + (1.0 - ri * ri / (ro * ro)) * v_o;

    double c0 = (v_f / v_eff) * (ri * ri) / (ro * ro);
    double z = c0;

    /* Sum over eigenmodes (first 5 modes sufficient) */
    for (int n = 1; n <= 5; n++) {
        double lambda_n = bessel_j0_zero(n);
        double j1_arg = lambda_n * ri / ro;
        /* J_1 approximation */
        double j1 = j1_arg / 2.0 - j1_arg * j1_arg * j1_arg / 16.0;
        double cn = 2.0 * ri / ro * v_f / v_eff * j1
                    / (lambda_n * bessel_j0(lambda_n) * bessel_j0(lambda_n));

        z += cn * bessel_j0(lambda_n * r / ro)
             * exp(-lambda_n * lambda_n * D * x / (v_eff * ro * ro));
    }

    return z;
}

/* ================================================================
 * L2: Flame Temperature from Mixture Fraction (Fast Chemistry)
 *
 * Linear relationship from mixture fraction in each zone:
 *   Z < Z_st: rich in oxidizer, temperature rises
 *   Z > Z_st: rich in fuel, temperature decreases
 *
 * Peak temperature at Z = Z_st (stoichiometric)
 * ================================================================ */

double flame_temperature_from_mixture_fraction(double z, double z_st,
                                                 double tu, double t_st,
                                                 double t_f) {
    if (z < 0 || z > 1.0) return -1.0;
    if (z_st <= 0 || z_st >= 1.0) return -1.0;

    if (z <= z_st) {
        return tu + (t_st - tu) * (z / z_st);
    } else {
        return t_st + (t_f - t_st) * ((z - z_st) / (1.0 - z_st));
    }
}

/* ================================================================
 * L3: Flame Zone Determination
 * ================================================================ */

FlameZone flame_determine_zone(double eta, double ze) {
    if (eta < -3.0) return FLAME_ZONE_UNBURNED;
    if (eta < -1.0 / ze) return FLAME_ZONE_PREHEAT;
    if (eta < 1.0 / ze) return FLAME_ZONE_REACTION;
    if (eta < 3.0 / ze) return FLAME_ZONE_OXIDATION;
    return FLAME_ZONE_POST_FLAME;
}

/* ================================================================
 * L4: CO2 Dissociation at High Temperature
 *
 * CO2 <-> CO + 1/2 O2
 * Kp(T) = [CO]*[O2]^(1/2) / [CO2] * sqrt(P/P0)
 *
 * At 2500 K, ~5% CO2 dissociates; at 3000 K, ~15%
 * ================================================================ */

double flame_co2_dissociation(double t, double p, double phi) {
    if (t < 1500.0 || t > 5000.0) return 0.0;

    /* Equilibrium constant for CO2 <-> CO + 1/2 O2
       log10(Kp) = A + B/T, from JANAF data */
    double log10_Kp = 4.56 - 28800.0 / t;
    double Kp = pow(10.0, log10_Kp);

    /* Approximate: x_co = sqrt(Kp * x_co2 / sqrt(p/p0)) */
    double p_atm = p / 101325.0;
    double x_co2_initial = 1.0 / (1.0 + 3.76 / phi);  /* very rough */

    double x_co = sqrt(Kp * x_co2_initial / sqrt(p_atm));

    if (x_co > 0.3) x_co = 0.3;  /* Cap at 30% */
    return x_co;
}

/* ================================================================
 * L5: Iterative Adiabatic Flame Temperature
 *
 * Solves H_reactants(Tu) = H_products(T_ad) via Newton-Raphson.
 *
 * H(T) = sum_i n_i * h_i(T)
 * dH/dT = sum_i n_i * cp_i(T)
 *
 * cp_i from NASA polynomial derivative.
 * ================================================================ */

/* NASA cp derivative: cp/R = a1 + a2*T + a3*T^2 + a4*T^3 + a5*T^4 */
static double nasa_cp(int species_index, double t) {
    /* Same database as in flame_types.c */
    static const double cp_data[11][5] = {
        {4.63659493, 2.74113991e-3, -9.95811331e-7, 1.60373069e-10, -9.16103468e-15}, /* CO2 */
        {2.67203889, 3.05631371e-3, -8.73017752e-7, 1.20099681e-10, -6.39161817e-15}, /* H2O */
        {3.04846248, 1.35166577e-3, -4.85793763e-7, 7.88533949e-11, -4.69806385e-15}, /* CO */
        {3.66082919, 6.56365311e-4, -1.41149460e-7, 2.05797637e-11, -1.29913224e-15}, /* O2 */
        {2.95249481, 1.39689487e-3, -4.92631652e-7, 7.86010369e-11, -4.60754749e-15}, /* N2 */
        {3.33704221, -4.94024631e-5, 3.78009280e-7, -7.49193367e-11, 3.88317293e-15},  /* H2 */
        {2.86469973, 1.08625626e-3, -2.75285485e-7, 4.12599042e-11, -2.55007918e-15}, /* OH */
        {2.49998109, 5.26338839e-8, -1.99855523e-11, 3.26432275e-15, -2.04998784e-19}, /* H */
        {2.54201154, -2.75550014e-5, -3.09611268e-9, 4.54706039e-12, -4.36697461e-16}, /* O */
        {3.26056118, 1.19108857e-3, -4.29178090e-7, 6.94582992e-11, -4.03301426e-15}, /* NO */
        {1.68344897, 1.02377010e-2, -3.87589719e-6, 6.78546733e-10, -4.50345934e-14}  /* CH4 */
    };
    if (species_index < 0 || species_index >= 11) return 0.0;
    const double *a = cp_data[species_index];
    double t2 = t * t, t3 = t2 * t, t4 = t3 * t;
    return R_UNIVERSAL * (a[0] + a[1]*t + a[2]*t2 + a[3]*t3 + a[4]*t4);
}

double flame_tad_iterative(const FuelProperties *fuel, double phi,
                             double tu, double p, double tol, int max_iter) {
    if (!fuel || phi <= 0 || tu <= 0 || tol <= 0 || max_iter < 1) return -1.0;
    (void)p;  /* Reserved for pressure-dependent dissociation */

    /* Reactant enthalpies: fuel + oxidizer at Tu */
    double h_fuel_tu = flame_nasa_enthalpy(10, tu);  /* CH4 approximation */
    double h_o2_tu = flame_nasa_enthalpy(3, tu);
    double h_n2_tu = flame_nasa_enthalpy(4, tu);

    double a_st = fuel->n_carbon + fuel->n_hydrogen/4.0 - fuel->n_oxygen/2.0;
    double n_o2 = a_st / phi;
    double n_n2 = 3.76 * n_o2;

    double h_reactants = h_fuel_tu + n_o2 * h_o2_tu + n_n2 * h_n2_tu;

    /* Product composition at phi=1 */
    double n_co2 = fuel->n_carbon;
    double n_h2o = fuel->n_hydrogen / 2.0;
    double n_o2_excess = (phi <= 1.0) ? a_st * (1.0/phi - 1.0) : 0.0;

    /* Newton iteration */
    double t = 2000.0;  /* Initial guess */
    for (int iter = 0; iter < max_iter; iter++) {
        double h_co2_t = flame_nasa_enthalpy(0, t);
        double h_h2o_t = flame_nasa_enthalpy(1, t);
        double h_o2_t = flame_nasa_enthalpy(3, t);
        double h_n2_t = flame_nasa_enthalpy(4, t);

        double h_products = n_co2 * h_co2_t + n_h2o * h_h2o_t
                            + n_o2_excess * h_o2_t + n_n2 * h_n2_t;

        double f = h_products - h_reactants;

        double cp_co2 = nasa_cp(0, t);
        double cp_h2o = nasa_cp(1, t);
        double cp_o2 = nasa_cp(3, t);
        double cp_n2 = nasa_cp(4, t);

        double cp_products = n_co2 * cp_co2 + n_h2o * cp_h2o
                             + n_o2_excess * cp_o2 + n_n2 * cp_n2;

        if (fabs(cp_products) < 1e-10) break;

        double dt = f / cp_products;
        t -= dt;

        if (fabs(dt) < tol) break;
        if (t < tu || t > 6000.0) return -1.0;  /* Diverged */
    }

    return t;
}
