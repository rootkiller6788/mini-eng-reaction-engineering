# Knowledge Graph — Reaction Rate Kinetics & Arrhenius Equation

## L1: Definitions (Complete)

| # | Concept | C Struct / typedef | File |
|---|---------|-------------------|------|
| 1 | Arrhenius parameters (A, Ea) | `ArrheniusParams` | arrhenius.h |
| 2 | Rate constant at temperature T | `RateConstant` | arrhenius.h |
| 3 | Kinetic data point (T, k) | `KineticPoint` | arrhenius.h |
| 4 | Kinetic measurement dataset | `KineticDataset` | arrhenius.h |
| 5 | Arrhenius fit result | `ArrheniusFit` | arrhenius.h |
| 6 | Rate law specification | `RateLaw` | reaction_rate.h |
| 7 | Concentration state | `ConcentrationState` | reaction_rate.h |
| 8 | Reaction progress (X, xi, yield) | `ReactionProgress` | reaction_rate.h |
| 9 | Order determination data | `OrderData` | reaction_rate.h |
| 10 | Eyring (TST) parameters | `EyringParams` | eyring.h |
| 11 | Eyring-to-Arrhenius conversion | `EyringToArrhenius` | eyring.h |
| 12 | Semenov parameters | `SemenovParams` | thermal_safety.h |
| 13 | Frank-Kamenetskii parameters | `FK_Params` | thermal_safety.h |
| 14 | Thermal safety result | `ThermalSafetyResult` | thermal_safety.h |
| 15 | Adiabatic TMR | `AdiabaticTMR` | thermal_safety.h |
| 16 | Batch solution | `BatchSolution` | rate_integration.h |
| 17 | Non-isothermal batch params | `NonIsothermalBatch` | rate_integration.h |
| 18 | Linear fit statistics | `LinearFitStats` | arrhenius_fit.h |
| 19 | Outlier information | `OutlierInfo` | arrhenius_fit.h |
| 20 | Model criteria (AIC/BIC) | `ModelCriteria` | arrhenius_fit.h |

## L2: Core Concepts (Complete)

| # | Concept | Implementation | File |
|---|---------|---------------|------|
| 1 | Arrhenius equation: k = A·exp(-Ea/RT) | `arrhenius_rate_constant()` | arrhenius.c |
| 2 | Two-point Ea/A determination | `arrhenius_two_point()` | arrhenius.c |
| 3 | Temperature sensitivity d(ln k)/dT | `arrhenius_sensitivity()` | arrhenius.c |
| 4 | Inverse Arrhenius (T from k) | `arrhenius_inverse_temperature()` | arrhenius.c |
| 5 | Acceleration factor | `arrhenius_acceleration_factor()` | arrhenius.c |
| 6 | Rate scaling from T_ref | `arrhenius_scale_rate()` | arrhenius.c |
| 7 | Elementary rate law | `reaction_rate_elementary()` | reaction_rate.c |
| 8 | nth-order rate law | `reaction_rate_nth_order()` | reaction_rate.c |
| 9 | Rate from conversion | `reaction_rate_from_conversion()` | reaction_rate.c |
| 10 | Eyring equation (TST) | `eyring_rate_constant()` | eyring.c |
| 11 | Gibbs energy of activation | `eyring_delta_G()` | eyring.c |
| 12 | Semenov heat generation | `semonov_heat_generation()` | thermal_safety.c |
| 13 | Semenov heat removal | `semonov_heat_removal()` | thermal_safety.c |
| 14 | Modified Arrhenius: k = A·T^m·exp(-Ea/RT) | `arrhenius_rate_constant()` (m != 0) | arrhenius.c |

## L3: Engineering Quantities (Complete)

| # | Quantity | Implementation | File |
|---|----------|---------------|------|
| 1 | Typical Ea for 10 reaction classes | `arrhenius_typical_Ea()` | arrhenius.c |
| 2 | Typical log10(A) for reaction types | `arrhenius_typical_logA()` | arrhenius.c |
| 3 | Half-life (all orders) | `reaction_half_life()` | reaction_rate.c |
| 4 | Fractional life (t_f) | `reaction_fractional_life()` | reaction_rate.c |
| 5 | Conversion at time t | `reaction_conversion_at_time()` | reaction_rate.c |
| 6 | Half-life temperature (inverse) | `arrhenius_half_life_temperature()` | arrhenius.c |
| 7 | Arrhenius number Ea/(RT) | `arrhenius_number()` | arrhenius.c |
| 8 | Collision theory A_max | `arrhenius_collision_theory_check()` | arrhenius.c |
| 9 | Reaction order from experimental data | `reaction_order_differential()` | reaction_rate.c |
| 10 | Stoessel criticality class | `stoessel_criticality_class()` | thermal_safety.c |

## L4: Conservation Laws / Fundamental Theorems (Complete)

| # | Law/Theorem | C Implementation | Lean Theorem | File |
|---|------------|-----------------|--------------|------|
| 1 | Arrhenius linear form (ln k vs 1/T) | `arrhenius_linear_form()` | `arrhenius_plot_linear` | arrhenius.c, reaction_kinetics.lean |
| 2 | Collision theory upper bound | `arrhenius_collision_theory_check()` | — | arrhenius.c |
| 3 | Catalysis enhancement exponential | `arrhenius_catalysis_enhancement()` | — | arrhenius.c |
| 4 | Integrated rate law (0th order) | `batch_integrate_zero_order()` | — | rate_integration.c |
| 5 | Integrated rate law (1st order) | `batch_integrate_first_order()` | `integrated_first_order` | rate_integration.c |
| 6 | Integrated rate law (2nd order) | `batch_integrate_second_order()` | — | rate_integration.c |
| 7 | Integrated rate law (nth order) | `batch_integrate_nth_order()` | — | rate_integration.c |
| 8 | Half-life independence of C_A0 (1st order) | `reaction_half_life()` | `half_life_first_order_constant` | reaction_rate.c, reaction_kinetics.lean |
| 9 | Semenov stability criterion | `semonov_stability_criterion()` | `semonov_criterion` | thermal_safety.c, reaction_kinetics.lean |
| 10 | Rate constant monotonic in T | — | `rate_constant_monotonic_in_T` | reaction_kinetics.lean |
| 11 | Reaction order injectivity | — | `order_discrimination` | reaction_kinetics.lean |
| 12 | First-order half-life progression | — | `half_life_progression` | reaction_kinetics.lean |

## L5: Engineering Methods (Complete)

| # | Method | Implementation | File |
|---|--------|---------------|------|
| 1 | Arrhenius weighted linear fit | `arrhenius_fit_linear()` | arrhenius.c |
| 2 | Nonlinear least-squares fit (Gauss-Newton) | `arrhenius_fit_nonlinear()` | arrhenius.c |
| 3 | Modified Arrhenius fit (Kooij) | `arrhenius_fit_modified()` | arrhenius.c |
| 4 | Rate prediction from fit | `arrhenius_predict()` | arrhenius.c |
| 5 | Confidence intervals for k(T) | `arrhenius_confidence_interval()` | arrhenius.c |
| 6 | Weighted linear regression stats | `arrhenius_weighted_linear_fit()` | arrhenius_fit.c |
| 7 | Outlier detection (studentized residuals) | `arrhenius_outlier_detect()` | arrhenius_fit.c |
| 8 | Bootstrap confidence intervals | `arrhenius_bootstrap_ci()` | arrhenius_fit.c |
| 9 | Model selection (AIC/AICc/BIC) | `arrhenius_model_criteria()` | arrhenius_fit.c |
| 10 | Differential method (order determination) | `reaction_order_differential()` | reaction_rate.c |
| 11 | Half-life method (order determination) | `reaction_order_half_life()` | reaction_rate.c |
| 12 | Integral method (order determination) | `reaction_order_integral()` | reaction_rate.c |
| 13 | Semenov critical temperature (Newton) | `semonov_critical_temperature()` | rate_integration.c |
| 14 | Non-isothermal batch Euler step | `nonisothermal_batch_step()` | rate_integration.c |
| 15 | Non-isothermal batch simulation | `nonisothermal_batch_simulate()` | rate_integration.c |
| 16 | Adiabatic TMR (zero-order) | `adiabatic_tmr_zero_order()` | thermal_safety.c |
| 17 | Adiabatic TMR (numerical) | `adiabatic_tmr_numerical()` | thermal_safety.c |
| 18 | T_D24 determination | `thermal_safety_T_D24()` | thermal_safety.c |

## L6: Engineering Problems (Complete)

| # | Problem | Implementation | File |
|---|---------|---------------|------|
| 1 | Pharmaceutical shelf-life (ICH Q1A) | `arrhenius_shelf_life()` | arrhenius.c |
| 2 | CSTR residence time | `arrhenius_cstr_residence_time()` | arrhenius.c |
| 3 | PFR temperature determination | `arrhenius_pfr_temperature()` | arrhenius.c |
| 4 | Competing selectivity analysis | `arrhenius_selectivity()` | arrhenius.c |
| 5 | Optimal selectivity temperature | `arrhenius_optimal_selectivity_temperature()` | arrhenius.c |
| 6 | Non-isothermal catalyst effectiveness | `arrhenius_effectiveness_factor()` | arrhenius.c |
| 7 | Semenov stability analysis (full) | `semonov_stability_analysis()` | thermal_safety.c |
| 8 | Semenov critical condition | `semonov_critical_condition()` | thermal_safety.c |
| 9 | FK delta parameter | `fk_delta_parameter()` | thermal_safety.c |
| 10 | FK critical dimension | `fk_critical_dimension()` | thermal_safety.c |
| 11 | FK critical temperature | `fk_critical_temperature()` | thermal_safety.c |
| 12 | Batch reactor volume sizing | `batch_reactor_volume()` | rate_integration.c |
| 13 | Temperature-programmed reaction | `batch_temperature_programmed()` | rate_integration.c |
| 14 | Reversible reaction kinetics | `reaction_rate_reversible()` | reaction_rate.c |
| 15 | Parallel reaction kinetics | `reaction_rate_parallel()` | reaction_rate.c |
| 16 | Series (consecutive) reaction kinetics | `reaction_rate_series()` | reaction_rate.c |

## L7: Applications (Complete)

| # | Application | Implementation | Keywords | File |
|---|------------|---------------|----------|------|
| 1 | Pharmaceutical stability (ICH Q1A) | `arrhenius_shelf_life()` | FDA, ISO, degradation | arrhenius.c |
| 2 | Thermal safety (Zurich methodology) | `thermal_safety_risk_assessment()` | nuclear, Fukushima, runaway | thermal_safety.c |
| 3 | Accelerated aging prediction | example_shelf_life.c | shelf life, supplier | examples/ |
| 4 | Reactor temperature optimization | example_reactor_sizing.c | Toyota, ISO, CSTR | examples/ |
| 5 | Runaway hazard assessment | example_thermal_runaway.c | nuclear, IChemE | examples/ |
| 6 | Kissinger thermal analysis (DSC/TGA) | `kissinger_method()` | polymer, thermal | arrhenius_fit.c |
| 7 | Ozawa-Flynn-Wall isoconversional | `ozawa_flynn_wall_method()` | polymer, NASA | arrhenius_fit.c |

## L8: Advanced Methods (Partial+)

| # | Method | Implementation | File |
|---|--------|---------------|------|
| 1 | Wigner tunneling correction | `eyring_wigner_tunneling()` | eyring.c |
| 2 | Kinetic isotope effect (ZPE) | `eyring_kie_zero_point()` | eyring.c |
| 3 | Temp-dependent DeltaCp | `eyring_with_delta_Cp()` | eyring.c |
| 4 | Kramers high-friction rate | `eyring_kramers_rate()` | eyring.c |
| 5 | Friedman isoconversional | `friedman_method()` | arrhenius_fit.c |
| 6 | Vyazovkin advanced integral | `vyazovkin_method()` | arrhenius_fit.c |
| 7 | Bootstrap CIs (non-parametric) | `arrhenius_bootstrap_ci()` | arrhenius_fit.c |

## L9: Research Frontiers (Documented)

| # | Topic | Status |
|---|-------|--------|
| 1 | Quantum tunneling (Wigner/Bell/Eckart) | Implemented (Wigner) |
| 2 | Marcus electron transfer theory | Documented in Lean |
| 3 | Distributed activation energy (DAEM) | Documented in Lean |
| 4 | Machine learning for Ea prediction | Documented in Lean |
| 5 | Single-molecule Arrhenius kinetics | Documented in Lean |
| 6 | Non-Arrhenius super-Arrhenius behavior | Partially (modified Arrhenius) |
