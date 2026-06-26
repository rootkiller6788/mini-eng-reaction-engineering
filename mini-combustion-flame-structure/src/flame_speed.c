/**
 * @file flame_speed.c
 * @brief Implementation: Laminar flame speed models and flame thickness
 *
 * L2 Core Concepts: Thermal theory (Mallard-Le Chatelier),
 *                   ZFK asymptotic theory
 * L5 Engineering Methods:
 *   - Metghalchi & Keck correlation (spherical bomb data)
 *   - Gulder empirical correlation
 *   - Temperature, pressure, diluent corrections
 *   - Bunsen cone angle method
 *   - Flame stretch corrections (linear, nonlinear)
 */

#include "flame_types.h"
#include "flame_speed.h"
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define R_UNIVERSAL 8.314462618

/* ================================================================
 * L2: Mallard-Le Chatelier Thermal Theory (1883)
 *
 * Earliest theoretical model for laminar flame propagation.
 * Assumes: conduction from reaction zone heats fresh gas to
 * ignition temperature Ti before reaction occurs.
 *
 * SL = sqrt(k*(Tb-Ti)*w_dot / (rho_u*cp*(Ti-Tu)))
 *
 * Limitation: requires empirical ignition temperature Ti.
 * Accuracy: ~30% for hydrocarbon-air.
 * ================================================================ */

double flame_speed_mallard_le_chatelier(double k, double rho_u, double cp,
                                         double tu, double ti, double tb,
                                         double w_dot) {
    if (rho_u <= 0 || cp <= 0 || (ti - tu) <= 0 || (tb - ti) <= 0) {
        return -1.0;
    }
    double numerator = k * (tb - ti) * w_dot;
    double denominator = rho_u * cp * (ti - tu);
    if (denominator <= 0 || numerator < 0) return -1.0;
    return sqrt(numerator / denominator);
}

/* ================================================================
 * L2: Zeldovich-Frank-Kamenetskii Asymptotic Theory (1938)
 *
 * Based on large activation energy asymptotic analysis.
 * Assumes: reaction rate is negligible until T ~ Tb.
 * The flame structure consists of:
 *   - Preheat zone (convection-diffusion balance)
 *   - Reaction zone (reaction-diffusion balance, thin, O(1/Ze))
 *
 * SL = sqrt(2*alpha*B * (R*Tu^2/Ea)^2 * (Tb-Tu)^(-2)
 *           * exp(-Ea/(R*Tb)) * (Tb/Tu)^n)
 *
 * Reference: Zeldovich & Frank-Kamenetskii, Zh. Fiz. Khim. 12 (1938) 100
 *
 * @note This is the single-step, one-reactant version.
 *       For multi-step chemistry, see Williams (1985).
 * ================================================================ */

double flame_speed_zeldovich_fk(double alpha, double B, double ea,
                                  double tu, double tb, double n) {
    if (alpha <= 0 || B <= 0 || ea <= 0 || tu <= 0 || tb <= tu) {
        return -1.0;
    }

    double rt = R_UNIVERSAL * tu;
    double rtb = R_UNIVERSAL * tb;
    double delta_t = tb - tu;

    /* ZFK formula */
    double pre_exp_factor = (rt * tu / ea) * (rt * tu / ea);
    double exp_term = exp(-ea / rtb);
    double temp_ratio = pow(tb / tu, n);

    double inside = 2.0 * alpha * B * pre_exp_factor
                    / (delta_t * delta_t) * exp_term * temp_ratio;

    if (inside < 0) return -1.0;
    return sqrt(inside);
}

/* ================================================================
 * L5: Metghalchi & Keck Correlation (1982)
 *
 * SL(phi,T,P) = SL_ref(phi) * (Tu/T_ref)^alpha * (P/P_ref)^beta
 *                * (1 - 2.1 * f_diluent)
 *
 * SL_ref(phi) = SL_max * (phi^a) * exp(-b*(phi-c)^2)
 *
 * Parameters from spherical bomb experiments for various fuels.
 *
 * Reference: Metghalchi & Keck, Combust. Flame 48 (1982) 191-210
 * ================================================================ */

typedef struct {
    double sl_max;      /**< Peak laminar burning velocity [cm/s] */
    double phi_max;     /**< Equivalence ratio at peak SL */
    double alpha_exp;   /**< Temperature exponent */
    double beta_exp;    /**< Pressure exponent */
    double a_shape;     /**< Shape parameter a */
    double b_shape;     /**< Shape parameter b */
} MkCorrelation;

static const MkCorrelation mk_database[] = {
    /* H2 */       {315.0, 1.80, 2.0,  -0.20, 0.5, 2.0},
    /* CH4 */      {42.0,  1.05, 2.0,  -0.35, 2.0, 3.0},
    /* C2H6 */     {47.0,  1.10, 2.0,  -0.30, 1.8, 2.8},
    /* C3H8 */     {45.0,  1.10, 2.0,  -0.25, 1.7, 2.6},
    /* C4H10 */    {43.0,  1.10, 2.0,  -0.20, 1.6, 2.4},
    /* C8H18 */    {40.0,  1.08, 2.0,  -0.18, 1.5, 2.2},
    /* CH3OH */    {56.0,  1.10, 1.8,  -0.25, 1.5, 2.5},
    /* C2H5OH */   {48.0,  1.10, 1.9,  -0.22, 1.6, 2.6},
    /* C6H6 */     {48.0,  1.10, 1.8,  -0.30, 2.0, 3.0},
    /* C2H2 */     {155.0, 1.30, 1.7,  -0.20, 1.5, 2.0},
    /* JP8 */      {42.0,  1.05, 2.0,  -0.20, 2.0, 3.0},
    /* Diesel */   {43.0,  1.05, 2.0,  -0.20, 2.0, 3.0},
    /* CO */       {50.0,  0.50, 1.5,  -0.30, 1.0, 1.5},
    /* Generic */  {42.0,  1.05, 2.0,  -0.30, 2.0, 3.0}
};

double flame_speed_metghalchi_keck(FuelType fuel, double phi,
                                     double tu, double p) {
    if (fuel >= FUEL_NUM_FUELS || phi <= 0) return -1.0;

    const MkCorrelation *mk = &mk_database[fuel];

    /* Reference conditions: Tu_ref = 298 K, P_ref = 1 atm */
    double tu_ref = 298.0;
    double p_ref = 1.0;

    /* SL_ref(phi) */
    double sl_ref = mk->sl_max * pow(phi, mk->a_shape)
                    * exp(-mk->b_shape * pow(phi - mk->phi_max, 2.0));

    /* Temperature correction */
    double temp_corr = pow(tu / tu_ref, mk->alpha_exp);

    /* Pressure correction */
    double press_corr = pow(p / p_ref, mk->beta_exp);

    return sl_ref * temp_corr * press_corr;
}

/* ================================================================
 * L5: Gulder Correlation (1984)
 *
 * SL = omega * phi^eta * exp(-xi * (phi - 1.075)^2)
 *
 * Simpler 3-parameter fit, valid near phi = 1.0
 * Reference: Gulder, O.L., Combust. Flame 43 (1984)
 * ================================================================ */

typedef struct {
    double omega;  /**< Scale factor [cm/s] */
    double eta;    /**< Power exponent */
    double xi;     /**< Gaussian width parameter */
} GulderCoeffs;

static const GulderCoeffs gulder_database[] = {
    {315.0, 0.5, 2.0},   /* H2 */
    {42.0,  0.3, 5.0},   /* CH4 */
    {48.0,  0.3, 5.0},   /* C2H6 */
    {46.0,  0.3, 5.0},   /* C3H8 */
    {44.0,  0.2, 5.0},   /* C4H10 */
    {42.0,  0.2, 5.0},   /* C8H18 */
    {56.0,  0.3, 5.0},   /* CH3OH */
    {50.0,  0.3, 5.0},   /* C2H5OH */
    {50.0,  0.3, 5.0},   /* C6H6 */
    {160.0, 0.5, 3.0},   /* C2H2 */
    {43.0,  0.3, 5.0},   /* JP8 */
    {44.0,  0.3, 5.0},   /* Diesel */
    {50.0,  0.3, 3.0},   /* CO */
    {43.0,  0.3, 5.0}    /* Generic */
};

double flame_speed_gulder(FuelType fuel, double phi) {
    if (fuel >= FUEL_NUM_FUELS || phi <= 0) return -1.0;

    const GulderCoeffs *gc = &gulder_database[fuel];
    return gc->omega * pow(phi, gc->eta)
           * exp(-gc->xi * pow(phi - 1.075, 2.0));
}

/* ================================================================
 * L5: Flame Thickness Models
 * ================================================================ */

double flame_thickness_thermal(double alpha_u, double sl) {
    if (sl <= 0 || alpha_u <= 0) return -1.0;
    return alpha_u / sl;
}

double flame_thickness_reaction_zone(double delta_l, double ze) {
    if (ze <= 0 || delta_l <= 0) return -1.0;
    return delta_l / ze;
}

double flame_speed_from_mass_flux(double mass_flux, double rho_u) {
    if (rho_u <= 0) return -1.0;
    return mass_flux / rho_u;
}

/* ================================================================
 * L5: Temperature, Pressure, Diluent Corrections
 * ================================================================ */

double flame_speed_temperature_correction(double sl_ref, double t,
                                            double t_ref, double alpha) {
    if (t_ref <= 0 || t <= 0 || sl_ref < 0) return -1.0;
    return sl_ref * pow(t / t_ref, alpha);
}

double flame_speed_pressure_correction(double sl_ref, double p,
                                         double p_ref, double beta) {
    if (p_ref <= 0 || p <= 0 || sl_ref < 0) return -1.0;
    return sl_ref * pow(p / p_ref, beta);
}

double flame_speed_diluent_correction(double sl_undiluted,
                                        double f_diluent, double c) {
    if (f_diluent < 0 || f_diluent > 1.0) return -1.0;
    double factor = 1.0 - c * f_diluent;
    if (factor < 0) return 0.0;
    return sl_undiluted * factor;
}

/* ================================================================
 * L5: Bunsen Cone Method
 *
 * In a Bunsen burner, the flame forms a conical shape.
 * The laminar burning velocity is related to the cone angle:
 *
 * SL = v_u * sin(alpha)
 *
 * where alpha is the half-cone angle (angle between the flame
 * surface and the flow direction).
 *
 * The area of the cone: A_flame = pi * R * sqrt(R^2 + H^2)
 * ================================================================ */

double flame_speed_bunsen_cone(double v_unburned, double alpha_deg) {
    if (v_unburned <= 0 || alpha_deg <= 0 || alpha_deg >= 90.0) {
        return -1.0;
    }
    double alpha_rad = alpha_deg * M_PI / 180.0;
    return v_unburned * sin(alpha_rad);
}

/* ================================================================
 * L5: Markstein Length & Flame Stretch
 *
 * The Markstein length L_b characterizes the sensitivity of the
 * local burning velocity to flame stretch rate kappa.
 *
 * L_b = Ma * deltaL
 *
 * where Ma is the Markstein number (dimensionless).
 *
 * For a spherically expanding flame:
 *   kappa = (2/R) * dR/dt
 *
 * The linear stretch model:
 *   SL(kappa) = SL_0 - L_b * kappa
 * ================================================================ */

double flame_markstein_length(double ma, double delta_l) {
    if (delta_l <= 0) return -1.0;
    return ma * delta_l;
}

double flame_stretch_rate(double area, double d_area_dt) {
    if (area <= 0) return -1.0;
    return d_area_dt / area;
}

double flame_speed_stretched(double sl_0, double l_b, double kappa) {
    double sl_kappa = sl_0 - l_b * kappa;
    if (sl_kappa < 0) return 0.0;  /* Extinction by stretch */
    return sl_kappa;
}

/* ================================================================
 * L8: Nonlinear Flame Stretch Correction
 *
 * For large stretch rates, the linear model breaks down.
 * The nonlinear relation (from asymptotic theory) is:
 *
 * (SL/SL_0)^2 * ln(SL/SL_0)^2 = -2 * L_b * kappa / SL_0
 *
 * Solved by Newton-Raphson:
 * Let x = SL/SL_0, then:
 * F(x) = x^2 * (ln x)^2 + 2*L_b*kappa/SL_0 = 0
 * F'(x) = 2x*(ln x)^2 + 2x*ln x = 2x*ln x*(ln x + 1)
 *
 * x_{n+1} = x_n - F(x_n)/F'(x_n)
 * ================================================================ */

double flame_speed_stretched_nonlinear(double sl_0, double l_b,
                                         double kappa, double tol,
                                         int max_iter) {
    if (sl_0 <= 0 || max_iter <= 0 || tol <= 0) return -1.0;

    double c = 2.0 * l_b * kappa / sl_0;

    /* For no stretch, return SL_0 */
    if (fabs(kappa) < 1e-15) return sl_0;

    /* Initial guess: linear solution */
    double x = 1.0 - l_b * kappa / sl_0;
    if (x <= 0.01) x = 0.01;  /* Avoid log(0) */
    if (x > 1.0) x = 1.0;

    for (int i = 0; i < max_iter; i++) {
        double lnx = log(x);
        double lnx2 = lnx * lnx;

        double f = x * x * lnx2 + c;
        double fprime = 2.0 * x * lnx * (lnx + 1.0);

        if (fabs(fprime) < 1e-15) break;

        double dx = f / fprime;
        x -= dx;

        if (x <= 1e-10) return 0.0;  /* Extinction */

        if (fabs(dx) < tol) break;
    }

    return sl_0 * x;
}
