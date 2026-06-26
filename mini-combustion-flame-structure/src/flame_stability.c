/**
 * @file flame_stability.c
 * @brief Implementation: Flame stabilization, blow-off, flashback, extinction
 *
 * L6 Engineering Problems:
 *   - Gas turbine combustor flame stabilization
 *   - Blow-off limits
 *   - Flashback prevention
 *   - Flame quenching at walls
 *
 * Key references:
 *   - Lewis & von Elbe (1987)
 *   - Zukoski & Marble (1956)
 *   - Kalghatgi (1984)
 */

#include "flame_types.h"
#include "flame_stability.h"
#include <math.h>

/* ================================================================
 * L6: Blow-off Velocity Gradient (Lewis & von Elbe)
 *
 * The velocity gradient at the burner rim determines whether
 * the flame can remain anchored.
 *
 * g = dV/dr at burner wall
 * g_crit = 4 * SL / d_quench
 *
 * When g > g_crit, the flame lifts off.
 * ================================================================ */

double flame_blowoff_velocity_gradient(double sl, double d_quench) {
    if (d_quench <= 0 || sl <= 0) return -1.0;
    return 4.0 * sl / d_quench;
}

/* ================================================================
 * L6: Quenching Distance
 *
 * The minimum distance between two parallel plates through which
 * a flame can propagate. Below this distance, heat loss to walls
 * extinguishes the flame.
 *
 * d_quench = 2 * deltaL * sqrt(Ze)
 *
 * or the more precise expression:
 * d_quench = deltaL * sqrt(Ze * (Le - 1 + (Tb/Tu)^n))
 *
 * For typical hydrocarbon-air: d_quench ~ 2.0-3.0 mm at 1 atm.
 * ================================================================ */

double flame_quenching_distance(double delta_l, double ze) {
    if (delta_l <= 0 || ze <= 0) return -1.0;
    return 2.0 * delta_l * sqrt(ze);
}

/* ================================================================
 * L6: Flashback Velocity
 *
 * Flashback occurs when the flame propagates upstream into the
 * burner tube. The critical condition is when the burning
 * velocity in the boundary layer exceeds the local flow velocity.
 *
 * V_flashback = SL * (delta_bl / d_quench)
 *
 * For laminar pipe flow, delta_bl ~ d_tube / sqrt(Re)
 *
 * Prevention: maintain V_bulk > V_flashback
 * ================================================================ */

double flame_flashback_velocity(double sl, double delta_bl,
                                  double d_quench) {
    if (d_quench <= 0 || delta_bl <= 0 || sl <= 0) return -1.0;
    return sl * delta_bl / d_quench;
}

/* ================================================================
 * L6: Extinction Strain Rate
 *
 * Premixed counterflow flame extinction.
 *
 * kappa_ext = SL^2 / (2 * alpha_u)
 *
 * When the imposed strain rate exceeds kappa_ext, the flame
 * cannot sustain itself and extinguishes.
 *
 * Typical values: 1000-5000 1/s for hydrocarbon-air.
 * ================================================================ */

double flame_extinction_strain_rate(double sl, double alpha_u) {
    if (alpha_u <= 0 || sl <= 0) return -1.0;
    return sl * sl / (2.0 * alpha_u);
}

/* ================================================================
 * L6: Diffusion Flame Extinction (Scalar Dissipation Rate)
 *
 * In turbulent non-premixed combustion (flamelet model),
 * extinction occurs when the scalar dissipation rate exceeds
 * a critical value.
 *
 * chi_ext = 2 * Z_st^2 * (1-Z_st)^2 * a_ext
 *
 * where a_ext is the extinction strain rate for the corresponding
 * premixed stoichiometric flame.
 *
 * Simplified: chi_ext = Z_st^2 * (1-Z_st)^2 * SL^2 / alpha
 * ================================================================ */

double flame_extinction_scalar_dissipation(double sl, double z_st,
                                             double alpha) {
    if (sl <= 0 || alpha <= 0 || z_st <= 0 || z_st >= 1.0) return -1.0;
    double z_factor = z_st * z_st * (1.0 - z_st) * (1.0 - z_st);
    return 2.0 * z_factor * sl * sl / alpha;
}

/* ================================================================
 * L6: Bluff-Body Flame Stabilization
 *
 * A bluff body creates a recirculation zone of hot products
 * behind it, which continuously ignites the fresh mixture.
 *
 * Blow-off velocity:
 *   U_bo = SL * (1 + C * D / d_quench)
 *
 * where D is the bluff-body diameter and C ~ 2-4.
 *
 * For a V-gutter: D is the gutter width.
 * For a disk: D is the disk diameter.
 *
 * This model captures the competition between:
 *   - Chemical kinetics (via SL and d_quench)
 *   - Fluid mechanics (via D)
 *   - Heat loss to the bluff body
 *
 * Reference: Zukoski & Marble, Proc. Gas Dynamics Symp. (1956)
 * ================================================================ */

double flame_blowoff_bluff_body(double sl, double d_bluff,
                                  double d_quench, double c_empirical) {
    if (sl <= 0 || d_bluff <= 0 || d_quench <= 0) return -1.0;
    return sl * (1.0 + c_empirical * d_bluff / d_quench);
}

/* ================================================================
 * L6: Residence Time and Chemical Time
 * ================================================================ */

double flame_residence_time(double l_char, double u_inlet) {
    if (u_inlet <= 0) return -1.0;
    return l_char / u_inlet;
}

double flame_chemical_time_scale(double delta_l, double sl) {
    if (sl <= 0) return -1.0;
    return delta_l / sl;
}

/* ================================================================
 * L6: Flame Stabilization Criterion
 *
 * For stable combustion, two conditions must hold:
 *   1. tau_res > tau_chem (enough time for reaction)
 *   2. U_inlet < U_bo (flow doesn't blow flame off)
 *
 * Both must be satisfied for stable combustion.
 * ================================================================ */

int flame_stabilization_criterion(double tau_res, double tau_chem,
                                    double u_inlet, double u_bo) {
    if (tau_res <= 0 || tau_chem <= 0) return 0;
    if (tau_res <= tau_chem) return 0;
    if (u_inlet >= u_bo) return 0;
    return 1;
}

/* ================================================================
 * L6: Critical Damkohler Number for Extinction
 *
 * Da_crit = (SL * L_char) / (u_prime * deltaL)
 *
 * For turbulent flames, if Da < Da_crit, local extinction occurs.
 * Da_crit is typically O(1) for premixed flames.
 * ================================================================ */

double flame_critical_damkohler(double sl, double l_char,
                                  double u_prime, double delta_l) {
    if (u_prime <= 0 || delta_l <= 0 || sl <= 0) return -1.0;
    return (sl * l_char) / (u_prime * delta_l);
}

/* ================================================================
 * L6: Thermal Quenching Parameter
 *
 * Q = (T_wall - Tu) / (Tb - Tu)
 *
 * When Q > ~0.7, the flame is quenched by the cold wall.
 * This is important for:
 *   - Spark plug electrode quenching
 *   - Crevice volumes in engines
 *   - Micro-combustors
 * ================================================================ */

double flame_quenching_parameter(double t_wall, double tu, double tb) {
    if (tb <= tu) return -1.0;
    return (t_wall - tu) / (tb - tu);
}

/* ================================================================
 * L6: Lifted Flame Height (Turbulent Jet)
 *
 * Empirical correlation for lifted turbulent jet diffusion flames.
 *
 * H_lift / d_jet = C * (U_jet / SL) * (rho_u / rho_f)^0.5
 *
 * This represents the balance between:
 *   - Jet momentum (U_jet)
 *   - Chemical kinetics (SL)
 *   - Turbulent flame propagation at the stabilization point
 *
 * C ~ 0.003 for methane, 0.001 for hydrogen
 *
 * Reference: Kalghatgi, Combust. Flame 56 (1984)
 * ================================================================ */

double flame_lifted_height(double d_jet, double u_jet, double sl,
                             double rho_u, double rho_f) {
    if (d_jet <= 0 || u_jet <= 0 || sl <= 0 || rho_u <= 0 || rho_f <= 0) {
        return -1.0;
    }
    /* C depends on fuel: ~0.003 for CH4 */
    double c = 0.003;
    return c * d_jet * (u_jet / sl) * sqrt(rho_u / rho_f);
}
