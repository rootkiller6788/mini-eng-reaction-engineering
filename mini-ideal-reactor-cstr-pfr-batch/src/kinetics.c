/**
 * @file kinetics.c
 * @brief Implementation of reaction kinetics: rate laws, Arrhenius, complex kinetics
 *
 * Knowledge coverage:
 *   L1 — Rate law evaluation (n-th order, zero/first/second order)
 *   L2 — Elementary reactions and molecularity, transition state theory
 *   L3 — Collision theory, half-life formulas
 *   L5 — Arrhenius parameter fitting (linear regression)
 *   L5 — Rate at conversion (const vol and variable vol)
 *   L8 — Complex kinetics: series and parallel reactions
 *
 * Reference: Levenspiel (1999) Ch. 3, Laidler (1987) Chemical Kinetics
 */

#include "kinetics.h"
#include "energy_balance.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ==========================================================================
 * L1: Rate law computation
 * ========================================================================== */

double arrhenius_rate_constant(const ArrheniusParams *params, double T)
{
    /* k(T) = A * T^beta * exp(-Ea / (R * T)) */
    if (!params || T <= 0.0) return 0.0;
    double A = params->pre_exponential;
    double Ea = params->activation_energy;
    double beta = params->temperature_exponent;
    double exponent = -Ea / (GAS_CONSTANT_R * T);
    /* Guard against underflow/overflow */
    if (exponent < -700.0) return 0.0;
    if (exponent > 700.0) return INFINITY;
    return A * pow(T, beta) * exp(exponent);
}

double arrhenius_rate_constant_reference(const ArrheniusParams *params, double T)
{
    /* k(T) = k(T_ref) * exp[(Ea/R) * (1/T_ref - 1/T)]
     * Numerically more stable — avoids large A values. */
    if (!params || T <= 0.0) return 0.0;
    double Tref = params->reference_temp;
    if (Tref <= 0.0) Tref = 298.15;
    double Ea = params->activation_energy;
    double k_ref = arrhenius_rate_constant(params, Tref);
    double exponent = (Ea / GAS_CONSTANT_R) * (1.0/Tref - 1.0/T);
    if (exponent < -700.0) return 0.0;
    if (exponent > 700.0) return INFINITY;
    return k_ref * exp(exponent);
}

double rate_law_evaluate(const RateLaw *law, double C_A, double C_B)
{
    if (!law) return 0.0;
    if (C_A < 0.0) C_A = 0.0;
    if (C_B < 0.0) C_B = 0.0;

    double rate = law->rate_constant;
    if (law->order_A > 0.0) {
        rate *= pow(C_A, law->order_A);
    }
    if (law->order_B > 0.0) {
        rate *= pow(C_B, law->order_B);
    }
    return rate;
}

double rate_first_order(double k, double C_A)
{
    return k * C_A;
}

double rate_second_order_type1(double k, double C_A)
{
    /* -r_A = k * C_A^2 */
    return k * C_A * C_A;
}

double rate_second_order_type2(double k, double C_A, double C_B)
{
    /* -r_A = k * C_A * C_B */
    return k * C_A * C_B;
}

double rate_zero_order(double k)
{
    return k;
}

double rate_nth_order(double k, double C_A, double order_n)
{
    if (C_A < 0.0) C_A = 0.0;
    return k * pow(C_A, order_n);
}

double rate_at_conversion_const_vol(const RateLaw *law, double C_A0,
                                     double C_B0, double stoich_ratio_ba,
                                     double conversion)
{
    /* C_A = C_A0 * (1 - X)
     * C_B = C_B0 - (b/a) * C_A0 * X
     * rate = k * C_A^alpha * C_B^beta */
    if (!law || conversion < 0.0 || conversion >= 1.0) return 0.0;
    double Ca = C_A0 * (1.0 - conversion);
    double Cb = C_B0 - stoich_ratio_ba * C_A0 * conversion;
    if (Ca < 0.0) Ca = 0.0;
    if (Cb < 0.0) Cb = 0.0;
    return rate_law_evaluate(law, Ca, Cb);
}

double rate_at_conversion_var_vol(const RateLaw *law, double C_A0, double C_B0,
                                   double stoich_ratio_ba, double conversion,
                                   double epsilon_A)
{
    /* Variable volume gas-phase:
     * C_A = C_A0 * (1-X) / (1 + ε_A * X)
     * C_B = (C_B0 - (b/a)*C_A0*X) / (1 + ε_A * X) */
    if (!law || conversion < 0.0 || conversion >= 1.0) return 0.0;
    double denom = 1.0 + epsilon_A * conversion;
    if (denom <= 0.0) return 0.0;
    double Ca = C_A0 * (1.0 - conversion) / denom;
    double Cb = (C_B0 - stoich_ratio_ba * C_A0 * conversion) / denom;
    if (Ca < 0.0) Ca = 0.0;
    if (Cb < 0.0) Cb = 0.0;
    return rate_law_evaluate(law, Ca, Cb);
}

/* ==========================================================================
 * L2: Elementary reactions and molecularity
 * ========================================================================== */

bool is_elementary_order(double overall_order)
{
    /* Elementary reactions have integer molecularity:
     * Unimolecular = 1, Bimolecular = 2, Termolecular = 3 */
    double int_part;
    double frac = modf(overall_order, &int_part);
    if (frac > 1e-10) return false;
    int order_int = (int)int_part;
    return (order_int == 1 || order_int == 2 || order_int == 3);
}

double transition_state_pre_exponential(double T, double entropy_act,
                                         int molecularity)
{
    /* Eyring equation: k = (k_B * T / h) * exp(ΔS‡/R) * exp(-ΔH‡/RT)
     * Pre-exponential: A = (k_B * T / h) * exp(ΔS‡/R)
     *
     * For solutions (unimolecular): A ≈ (k_B * T / h) * exp(ΔS‡/R) [1/s]
     * For bimolecular: A ≈ (k_B * T / h) * exp(ΔS‡/R) / C° [m³/(mol·s)]
     *   where C° = 1 mol/L = 1000 mol/m³ for standard state correction
     */
    if (T <= 0.0) return 0.0;
    double kb_over_h = BOLTZMANN_CONST / PLANCK_CONST; /* ≈ 2.0837e10 [1/(s·K)] */
    double A_s = kb_over_h * T * exp(entropy_act / GAS_CONSTANT_R);

    /* For gas-phase bimolecular, correction factor ~ (RT/P°)
     * P° = 1 bar = 1e5 Pa, correction ≈ (R*T)/(P°) ≈ 2.48e-2 at 298K
     * For liquid-phase, correction factor ~ 1/C° = 1/1000 = 0.001 m³/mol */
    double A;
    switch (molecularity) {
        case 1:
            A = A_s; /* 1/s */
            break;
        case 2: {
            /* Liquid phase standard state correction */
            double C_standard = 1000.0; /* 1 mol/L = 1000 mol/m³ */
            A = A_s / C_standard; /* m³/(mol·s) */
            break;
        }
        case 3: {
            double C_standard = 1000.0;
            A = A_s / (C_standard * C_standard); /* m⁶/(mol²·s) */
            break;
        }
        default:
            A = A_s;
            break;
    }
    return A;
}

/* ==========================================================================
 * L5: Arrhenius parameter fitting
 * ========================================================================== */

double arrhenius_fit_linear(const double *T, const double *k_obs, int n,
                             double *ln_A_out, double *Ea_out)
{
    /* Linear regression: ln(k) = ln(A) - (Ea/R) * (1/T)
     * y = ln(k), x = 1/T, a = ln(A), b = -Ea/R
     *
     * Normal equations:
     *   a = (Σy - b*Σx) / n
     *   b = (n*Σxy - Σx*Σy) / (n*Σx² - (Σx)²)
     */
    if (!T || !k_obs || n < 2) return -1.0;

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0, sum_y2 = 0.0;

    for (int i = 0; i < n; i++) {
        if (T[i] <= 0.0 || k_obs[i] <= 0.0) return -1.0;
        double x = 1.0 / T[i];
        double y = log(k_obs[i]);
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_x2 += x * x;
        sum_y2 += y * y;
    }

    double denominator = n * sum_x2 - sum_x * sum_x;
    if (fabs(denominator) < 1e-15) return -1.0;

    double b = (n * sum_xy - sum_x * sum_y) / denominator;
    double a = (sum_y - b * sum_x) / (double)n;

    /* ln(A) = a, Ea = -b * R */
    if (ln_A_out) *ln_A_out = a;
    if (Ea_out) *Ea_out = -b * GAS_CONSTANT_R;

    /* R² goodness of fit */
    double y_mean = sum_y / (double)n;
    double ss_res = 0.0, ss_tot = 0.0;
    for (int i = 0; i < n; i++) {
        double x = 1.0 / T[i];
        double y_pred = a + b * x;
        double y_obs = log(k_obs[i]);
        ss_res += (y_obs - y_pred) * (y_obs - y_pred);
        ss_tot += (y_obs - y_mean) * (y_obs - y_mean);
    }
    if (ss_tot < 1e-15) return 1.0;
    return 1.0 - ss_res / ss_tot;
}

double arrhenius_predict(const ArrheniusParams *params, double T)
{
    return arrhenius_rate_constant(params, T);
}

/* ==========================================================================
 * L3: Collision theory and half-life
 * ========================================================================== */

double collision_theory_rate(double T, double sigma_AB, double mu_AB,
                              double Ea)
{
    /* Collision theory for bimolecular gas-phase reaction:
     * k = N_A * σ_AB * sqrt(8*k_B*T/(π*μ_AB)) * exp(-Ea/(R*T))
     *
     * σ_AB = collision cross-section [m²]
     * μ_AB = reduced mass [kg/mol] = (M_A * M_B) / (M_A + M_B)
     * N_A = Avogadro's number = 6.02214076e23 [1/mol]
     */
    if (T <= 0.0 || sigma_AB <= 0.0 || mu_AB <= 0.0) return 0.0;

    double NA = 6.02214076e23;
    double sqrt_term = sqrt(8.0 * BOLTZMANN_CONST * T / (M_PI * mu_AB));
    double steric_factor = 1.0; /* P: often 0.1-1 for orientation */
    double Z = NA * sigma_AB * sqrt_term;
    double exponent = -Ea / (GAS_CONSTANT_R * T);
    if (exponent < -700.0) return 0.0;

    return steric_factor * Z * exp(exponent);
}

double half_life_nth_order(double k, double C_A0, double order_n)
{
    /* t_{1/2}: time for concentration to drop to half
     *
     * n=1:   t_1/2 = ln(2) / k
     * n≠1:   t_1/2 = (2^{n-1} - 1) / (k * (n-1) * C_A0^{n-1})
     */
    if (k <= 0.0 || C_A0 <= 0.0) return INFINITY;
    if (order_n == 0.0) {
        return C_A0 / (2.0 * k);
    }
    if (fabs(order_n - 1.0) < 1e-10) {
        return log(2.0) / k;
    }
    double numerator = pow(2.0, order_n - 1.0) - 1.0;
    double denominator = k * (order_n - 1.0) * pow(C_A0, order_n - 1.0);
    if (fabs(denominator) < 1e-15) return INFINITY;
    return numerator / denominator;
}

double time_to_conversion_general(const RateLaw *kin, double C_A0,
                                   double conversion, int n_intervals)
{
    /* General batch time via numerical integration.
     * t = C_A0 * ∫_0^X dX / (-r_A(X))
     * Uses trapezoidal rule.
     */
    if (!kin || conversion <= 0.0 || conversion >= 1.0) return 0.0;
    if (n_intervals < 2) n_intervals = 100;

    double dX = conversion / (double)(n_intervals - 1);
    double sum = 0.0;

    for (int i = 0; i < n_intervals; i++) {
        double Xi = i * dX;
        if (Xi > conversion) Xi = conversion;
        double Ca = C_A0 * (1.0 - Xi);
        double Cb = 0.0;
        if (kin->order_B > 0.0) Cb = Ca; /* Simplified equimolar */

        double rate = rate_law_evaluate(kin, Ca, Cb);
        if (rate <= 0.0) return INFINITY;

        double ordinate = 1.0 / rate;
        if (i == 0 || i == n_intervals - 1) {
            sum += 0.5 * ordinate;
        } else {
            sum += ordinate;
        }
    }

    return C_A0 * dX * sum;
}

/* ==========================================================================
 * L8: Complex kinetics — series and parallel reactions
 * ========================================================================== */

void series_reaction_first_order(double k1, double k2, double C_A0,
                                  double time, double *C_A_out,
                                  double *C_B_out, double *C_C_out)
{
    /* A --k1--> B --k2--> C
     *
     * Analytical solution (first-order, constant volume):
     *   C_A(t) = C_A0 * exp(-k1 * t)
     *   C_B(t) = C_A0 * k1/(k2-k1) * [exp(-k1*t) - exp(-k2*t)]   (k1 ≠ k2)
     *   C_B(t) = C_A0 * k1 * t * exp(-k1*t)                        (k1 = k2)
     *   C_C(t) = C_A0 - C_A - C_B
     */
    if (!C_A_out || !C_B_out || !C_C_out) return;

    double exp1 = exp(-k1 * time);
    *C_A_out = C_A0 * exp1;

    if (fabs(k1 - k2) < 1e-12) {
        /* Degenerate case: k1 = k2 */
        *C_B_out = C_A0 * k1 * time * exp1;
    } else {
        double exp2 = exp(-k2 * time);
        *C_B_out = C_A0 * (k1 / (k2 - k1)) * (exp1 - exp2);
    }

    *C_C_out = C_A0 - *C_A_out - *C_B_out;
    if (*C_C_out < 0.0) *C_C_out = 0.0;
}

double series_reaction_tmax(double k1, double k2)
{
    /* Time at which C_B is maximum for A->B->C (first-order):
     * t_max = ln(k2/k1) / (k2 - k1)  when k1 ≠ k2
     * t_max = 1/k1                     when k1 = k2
     *
     * Note: t_max > 0 for any k1,k2 > 0 with k1 ≠ k2.
     * If k1 > k2: numerator < 0, denominator < 0 → t_max > 0
     * If k1 < k2: numerator > 0, denominator > 0 → t_max > 0
     *
     * Only k2 → 0 gives t_max → ∞ (B is stable product).
     */
    if (k1 <= 0.0) return INFINITY;
    if (fabs(k1 - k2) < 1e-12) return 1.0 / k1;
    if (k2 <= 1e-15) return INFINITY; /* B never consumed → max at ∞ */
    return log(k2 / k1) / (k2 - k1);
}

double series_reaction_Bmax(double k1, double k2, double C_A0)
{
    /* Maximum concentration of intermediate B:
     * C_B_max = C_A0 * (k1/k2)^{k2/(k2-k1)}  when k1 ≠ k2
     * For k1 = k2: C_B_max = C_A0 / e
     * For k2 → 0: C_B_max → C_A0 (B is stable product)
     */
    if (C_A0 <= 0.0 || k1 <= 0.0 || k2 <= 0.0) return 0.0;
    if (fabs(k1 - k2) < 1e-12) {
        return C_A0 / exp(1.0); /* C_A0 / e */
    }
    if (k2 <= 1e-15) return C_A0; /* B never consumed */
    return C_A0 * pow(k1 / k2, k2 / (k2 - k1));
}

void parallel_reaction_first_order(double k1, double k2, double C_A0,
                                    double time, double *C_A_out,
                                    double *C_B_out, double *C_C_out)
{
    /* A --k1--> B  (desired)
     * A --k2--> C  (undesired)
     *
     * First-order parallel:
     *   C_A(t) = C_A0 * exp(-(k1+k2)*t)
     *   C_B(t) = C_A0 * k1/(k1+k2) * [1 - exp(-(k1+k2)*t)]
     *   C_C(t) = C_A0 * k2/(k1+k2) * [1 - exp(-(k1+k2)*t)]
     *
     * Yield_B = k1/(k1+k2) (constant, independent of time)
     */
    if (!C_A_out || !C_B_out || !C_C_out) return;

    double k_sum = k1 + k2;
    if (k_sum <= 0.0) {
        *C_A_out = C_A0;
        *C_B_out = 0.0;
        *C_C_out = 0.0;
        return;
    }

    double exp_term = exp(-k_sum * time);
    *C_A_out = C_A0 * exp_term;
    double converted = C_A0 * (1.0 - exp_term);
    *C_B_out = (k1 / k_sum) * converted;
    *C_C_out = (k2 / k_sum) * converted;
}

double instantaneous_selectivity(double k1, double k2, double C_A,
                                  double alpha1, double alpha2)
{
    /* S_{B/C} = (dC_B/dt) / (dC_C/dt) = (k1/k2) * C_A^{alpha1 - alpha2}
     *
     * For parallel reactions A->B (order alpha1) and A->C (order alpha2):
     * If alpha1 > alpha2: selectivity increases with C_A → use PFR/batch
     * If alpha1 < alpha2: selectivity decreases with C_A → use CSTR
     */
    if (k2 <= 0.0) return INFINITY;
    if (C_A <= 0.0) return (alpha1 <= 0.0 && alpha2 <= 0.0) ? k1/k2 : 0.0;
    return (k1 / k2) * pow(C_A, alpha1 - alpha2);
}
