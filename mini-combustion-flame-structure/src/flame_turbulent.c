/**
 * @file flame_turbulent.c
 * @brief Implementation: Turbulent combustion, Borghi diagram, flame speed
 *
 * L8 Advanced Methods:
 *   - Turbulent Reynolds number, Kolmogorov scales
 *   - Damkohler, Zimont, Peters turbulent flame speed models
 *   - Borghi-Peters regime classification
 *   - Flame surface density, wrinkling factor, Gibson scale
 */

#include "flame_types.h"
#include "flame_turbulent.h"
#include <math.h>
#include <stdlib.h>

/* ================================================================
 * L8: Turbulent Scales
 *
 * Integral scale l: largest eddies (geometry-dependent)
 * Taylor microscale lambda_T: intermediate scale
 * Kolmogorov scale eta_k: smallest eddies, dissipate energy
 *
 * Re_t = u' * l / nu
 * eta_k = l * Re_t^(-3/4)
 * tau_k = tau_integral * Re_t^(-1/2) = (l/u') * Re_t^(-1/2)
 * lambda_T = l * sqrt(15/Re_t)
 * ================================================================ */

double flame_turbulent_reynolds(double u_prime, double l_integral,
                                  double nu) {
    if (nu <= 0 || l_integral <= 0) return -1.0;
    return u_prime * l_integral / nu;
}

double flame_kolmogorov_length(double l_integral, double re_t) {
    if (re_t <= 0 || l_integral <= 0) return -1.0;
    return l_integral * pow(re_t, -0.75);
}

double flame_kolmogorov_time(double l_integral, double u_prime,
                               double nu) {
    if (l_integral <= 0 || nu <= 0) return -1.0;
    double re_t = flame_turbulent_reynolds(u_prime, l_integral, nu);
    if (re_t <= 0) return -1.0;
    double tau_integral = l_integral / u_prime;
    return tau_integral / sqrt(re_t);
}

double flame_taylor_microscale(double l_integral, double re_t) {
    if (re_t <= 0 || l_integral <= 0) return -1.0;
    return l_integral * sqrt(15.0 / re_t);
}

/* ================================================================
 * L8: Damkohler Turbulent Flame Speed Model
 *
 * For small-scale turbulence (Da >> 1, corrugated flamelet regime):
 *
 * ST / SL = 1 + u'/SL
 *
 * This is the simplest model, valid when Kolmogorov eddies
 * are larger than the flame thickness (Ka < 1).
 *
 * Reference: Damkohler, Z. Elektrochem. 46 (1940) 601
 * ================================================================ */

double flame_st_damkohler(double sl, double u_prime) {
    if (sl <= 0) return -1.0;
    return sl * (1.0 + u_prime / sl);
}

/* ================================================================
 * L8: Peters Turbulent Flame Speed (G-Equation Based)
 *
 * ST / SL = 1 + C * (u'/SL)^n
 *
 * Based on level-set (G-equation) analysis of turbulent
 * premixed flames in the corrugated and thin reaction zones
 * regimes.
 *
 * Typical values: C = 2.0, n = 0.7 (corrugated flamelets)
 *                 C = 1.0, n = 1.0 (thin reaction zones)
 *
 * Reference: Peters, "Turbulent Combustion" (2000), Chapter 2
 * ================================================================ */

double flame_st_peters(double sl, double u_prime, double c_param,
                         double n_exp) {
    if (sl <= 0) return -1.0;
    if (u_prime < 1e-15) return sl;
    return sl * (1.0 + c_param * pow(u_prime / sl, n_exp));
}

/* ================================================================
 * L8: Zimont Turbulent Flame Speed Model
 *
 * ST = A * u'^(3/4) * SL^(1/2) * l^(1/4) * alpha^(-1/4)
 *
 * Widely used in RANS CFD combustion codes (ANSYS Fluent, etc.)
 *
 * A is the Zimont constant (~0.52 for many flames).
 *
 * Validity: Da >> 1, Ka > 1 (thin reaction zones)
 *
 * Reference: Zimont & Lipatnikov, Chem. Phys. Rep. 14 (1995)
 * ================================================================ */

double flame_st_zimont(double sl, double u_prime, double l_integral,
                         double alpha, double a_param) {
    if (sl <= 0 || u_prime < 1e-15 || l_integral <= 0 || alpha <= 0) {
        return -1.0;
    }
    return a_param * pow(u_prime, 0.75) * sqrt(sl)
           * pow(l_integral, 0.25) / pow(alpha, 0.25);
}

/* ================================================================
 * L8: Borghi-Peters Regime Diagram Classification
 *
 * The Borghi diagram partitions (log(u'/SL), log(l/deltaL)) space
 * into distinct turbulent combustion regimes.
 *
 * Boundaries:
 *   Re_t = 1: l/deltaL = (u'/SL)^-1 * (nu/SL*deltaL)
 *   Ka = 1: l/deltaL = (u'/SL)^3 * (deltaL * SL / nu)
 *   Da = 1: l/deltaL = (u'/SL)
 *
 * Regimes:
 *   - Well-stirred reactor: Re_t > 1, Da < 1
 *   - Distributed reactions: Ka > 1, Da > 1
 *   - Corrugated flamelets: u'/SL < 1, Ka < 1
 *   - Wrinkled flamelets: u'/SL > 1, Ka < 1
 *   - Thin reaction zones: Ka > 1, Ka_delta < 1
 *   - Broken reaction zones: Ka_delta > 1
 *
 * Simplified classification using velocity and length ratios.
 * ================================================================ */

TurbulentRegime flame_borghi_regime(double velocity_ratio,
                                      double length_ratio) {
    /* velocity_ratio = u'/SL, length_ratio = l/deltaL */
    if (velocity_ratio < 0 || length_ratio < 0) {
        return TURB_REGIME_NUM_REGIMES;  /* Invalid */
    }

    /* Assume nu/(SL*deltaL) ~ 0.1 for typical flames */
    double nu_factor = 0.1;

    /* Ka = (u'/SL)^(3/2) * (l/deltaL)^(-1/2) * sqrt(nu/(SL*deltaL))
       But commonly simplified: Ka ~ (u'/SL)^2 / (l/deltaL)  for Le~1 */
    double ka = velocity_ratio * velocity_ratio / length_ratio * nu_factor;

    /* Da = (l/u') / (deltaL/SL) = (l/deltaL) / (u'/SL) */
    double da = length_ratio / velocity_ratio;

    /* Ret = u'*l/nu = (u'/SL) * (l/deltaL) * (SL*deltaL/nu) */
    double re_t = velocity_ratio * length_ratio / nu_factor;

    if (re_t < 1.0) {
        return TURB_REGIME_CORRUGATED;  /* Laminar-like */
    }

    if (da < 1.0) {
        return TURB_REGIME_WELL_STIRRED;
    }

    if (ka > 1.0) {
        /* Check if reaction zone is also disrupted (Ka_delta > 1) */
        /* Ka_delta = Ka * Ze ~ Ka * 10 */
        double ka_delta = ka * 10.0;
        if (ka_delta > 1.0) {
            return TURB_REGIME_BROKEN_RXNS;
        }
        return TURB_REGIME_THIN_RXNS;
    }

    if (velocity_ratio < 1.0) {
        return TURB_REGIME_CORRUGATED;
    }

    return TURB_REGIME_WRINKLED;
}

/* ================================================================
 * L8: Full Turbulent Flame State Computation
 * ================================================================ */

int flame_compute_turbulent_state(double sl, double delta_l,
                                    double alpha, double u_prime,
                                    double l_integral, double nu,
                                    TurbulentFlameState *state) {
    if (!state || sl <= 0 || delta_l <= 0 || alpha <= 0
        || l_integral <= 0 || nu <= 0) {
        return -1;
    }

    state->u_prime = u_prime;
    state->l_integral = l_integral;

    state->re_t = flame_turbulent_reynolds(u_prime, l_integral, nu);
    state->l_kolmogorov = flame_kolmogorov_length(l_integral, state->re_t);
    state->t_kolmogorov = flame_kolmogorov_time(l_integral, u_prime, nu);
    state->l_taylor = flame_taylor_microscale(l_integral, state->re_t);

    /* Chemical time */
    double tau_chem = delta_l / sl;
    /* Flow time (integral) */
    double tau_flow = l_integral / u_prime;

    state->da = tau_flow / tau_chem;
    state->ka = tau_chem / state->t_kolmogorov;

    /* Turbulent burning velocity (Peters model) */
    double vel_ratio = u_prime / sl;
    state->st = flame_st_peters(sl, u_prime, 2.0, 0.7);

    /* Borghi regime */
    double length_ratio = l_integral / delta_l;
    state->regime = flame_borghi_regime(vel_ratio, length_ratio);

    return 0;
}

/* ================================================================
 * L8: Turbulent Flame Brush Thickness
 *
 * delta_T = deltaL * (1 + C * (u'/SL)^n)
 *
 * The turbulent flame brush is the region over which the
 * mean reaction progress variable goes from 0 to 1.
 *
 * ================================================================ */

double flame_turbulent_brush_thickness(double delta_l, double u_prime,
                                         double sl, double c_param) {
    if (delta_l <= 0 || sl <= 0) return -1.0;
    return delta_l * (1.0 + c_param * pow(u_prime / sl, 1.0));
}

/* ================================================================
 * L8: Flame Surface Density (Bray-Moss-Libby)
 *
 * Sigma = g * c * (1-c) / (sigma_y * L_y)
 *
 * In the BML model of turbulent premixed combustion, the
 * flame surface density determines the mean reaction rate.
 *
 * Mean reaction rate: w_dot = rho_u * SL_0 * I_0 * Sigma
 *
 * where I_0 is the mean stretch factor.
 *
 * Reference: Bray, Moss, Libby, Combust. Flame 61 (1985) 87
 * ================================================================ */

double flame_surface_density(double progress_var, double l_y,
                               double g_param) {
    if (l_y <= 0) return -1.0;
    if (progress_var < 0) progress_var = 0;
    if (progress_var > 1) progress_var = 1;
    return g_param * progress_var * (1.0 - progress_var) / l_y;
}

/* ================================================================
 * L8: Wrinkling Factor
 *
 * Xi = AT / AL = ST / SL
 *
 * Ratio of turbulent to laminar flame surface area.
 * Directly related to the increase in burning rate.
 * ================================================================ */

double flame_wrinkling_factor(double st, double sl) {
    if (sl <= 0) return -1.0;
    return st / sl;
}

/* ================================================================
 * L8: Gibson Scalar Scale
 *
 * l_G = l * (SL / u')^3
 *
 * Below the Gibson scale, scalar fluctuations are suppressed
 * by molecular diffusion. The Gibson scale separates the
 * inertial-convective range from the inertial-diffusive range
 * in the scalar spectrum.
 *
 * Important for LES subgrid-scale combustion modeling.
 * ================================================================ */

double flame_gibson_scale(double l_integral, double sl, double u_prime) {
    if (u_prime <= 0 || sl <= 0 || l_integral <= 0) return -1.0;
    double ratio = sl / u_prime;
    return l_integral * ratio * ratio * ratio;
}
