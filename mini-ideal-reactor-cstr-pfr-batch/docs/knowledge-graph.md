# Knowledge Graph — Ideal Reactors (CSTR/PFR/Batch)

## L1: Definitions — COMPLETE ✅

| # | Concept | C Implementation | Lean Definition |
|---|---------|-----------------|-----------------|
| 1 | CSTR (Continuous Stirred Tank Reactor) | `REACTOR_MODE_CSTR` in `ideal_reactor.h` | `ReactorMode.cstr` in `ideal_reactor.lean` |
| 2 | PFR (Plug Flow Reactor) | `REACTOR_MODE_PFR` in `ideal_reactor.h` | `ReactorMode.pfr` in `ideal_reactor.lean` |
| 3 | Batch Reactor | `REACTOR_MODE_BATCH` in `ideal_reactor.h` | `ReactorMode.batch` in `ideal_reactor.lean` |
| 4 | Space time τ = V/v₀ | `space_time_from_volume()` | `spaceTime` in Lean |
| 5 | Space velocity SV = v₀/V | `space_velocity()` | `spaceVelocity` in Lean |
| 6 | Conversion X | `conversion` field in `IdealReactor` | `conversion : Float` |
| 7 | Damköhler number Da | `damkohler_number()` | `damkohlerFirstOrder`, `damkohlerNthOrder` |
| 8 | Rate law -r_A = k·C_A^α·C_B^β | `RateLaw` struct, `rate_law_evaluate()` | `RateLaw` structure |
| 9 | Arrhenius equation k(T) = A·exp(-Ea/RT) | `ArrheniusParams`, `arrhenius_rate_constant()` | `ArrheniusParams`, `arrheniusRate` |
| 10 | Peclet number Pe = uL/D | `peclet_number()` | — |
| 11 | Residence time distribution E(t) | `RTDCurve`, `rtd_cstr_e()`, `rtd_pfr_e()` | `rtdE_cstr`, `rtdE_pfr` |
| 12 | Stoichiometry | `Stoichiometry` struct | `Stoichiometry` structure |
| 13 | Yield Y_C | `yield_C` field, `instantaneous_yield()` | — |
| 14 | Selectivity S_C/D | `selectivity` field, `selectivity()` | — |
| 15 | Half-life t_1/2 | `half_life_nth_order()` | — |

## L2: Core Concepts — COMPLETE ✅

| # | Concept | Location |
|---|---------|----------|
| 1 | Perfect mixing (CSTR) | `cstr_create()`, CSTR design equations |
| 2 | No axial mixing, perfect radial mixing (PFR) | `pfr_create()`, PFR design equations |
| 3 | Unsteady batch operation | `batch_create()`, batch design equations |
| 4 | Mol balance → design equations | `mole_balance_accumulation()`, `net_generation()` |
| 5 | Rate-determining step concept | `is_elementary_order()` |
| 6 | Molecularity (uni/bi/termolecular) | `is_elementary_order()`, `transition_state_pre_exponential()` |
| 7 | Macro-mixing vs micro-mixing | `rtd_conversion_segregated_first_order()`, `rtd_conversion_max_mixed_first_order()` |
| 8 | Ignition/extinction hysteresis | `cstr_ignition_temperature()`, `cstr_extinction_temperature()` |
| 9 | PFR more efficient than CSTR for n>0 | `cstr_pfr_volume_ratio_nth()`, theorem in Lean |
| 10 | Earliness of mixing | RTD segregated vs max mixed bounds |

## L3: Engineering Quantities — COMPLETE ✅

| # | Quantity | Implementation |
|---|----------|---------------|
| 1 | Heat transfer coefficient U [W/(m²·K)] | `overall_heat_transfer_coeff()` |
| 2 | Inside film coefficient for agitated vessel | `stirred_tank_heat_transfer_coeff()` |
| 3 | Jacket heat transfer area | `jacket_heat_transfer_area()` |
| 4 | Mears criterion (external MT) | `mears_criterion()` |
| 5 | Weisz-Prater criterion (internal diffusion) | `weisz_prater_criterion()` |
| 6 | Collision theory rate estimate | `collision_theory_rate()` |
| 7 | Transition state theory A estimate | `transition_state_pre_exponential()` |
| 8 | Adiabatic temperature rise ΔT_ad | `adiabatic_temperature_rise()` |

## L4: Conservation Laws — COMPLETE ✅

| # | Law | C Implementation | Lean Theorem |
|---|-----|-----------------|-------------|
| 1 | General mole balance | `mole_balance_accumulation()` | `steadyStateMoleBalance` |
| 2 | CSTR design equation | `cstr_volume()`, `cstr_conversion()` | `cstrDesignEquation` |
| 3 | PFR design equation (integral) | `pfr_volume_by_integration()` | `pfrDesignEquationIntegral` |
| 4 | PFR design equation (differential) | `pfr_differential()` | `pfrDifferentialForm` |
| 5 | Batch design equation | `batch_reaction_time()` | `batchTimeFirstOrder` |
| 6 | Arrhenius rate law | `arrhenius_rate_constant()` | `arrheniusRate`, `arrheniusMonotonic` |
| 7 | Energy balance — CSTR | `cstr_heat_generation()`, `cstr_heat_removal()` | — |
| 8 | Energy balance — PFR | `pfr_adiabatic_profile()`, `pfr_non_adiabatic_profile()` | — |

## L5: Engineering Methods — COMPLETE ✅

| # | Method | Implementation |
|---|--------|---------------|
| 1 | CSTR sizing (explicit formulas) | `cstr_conversion_first_order()`, `_second_order()`, `_nth_order()` |
| 2 | PFR sizing (Simpson integration) | `pfr_volume_by_integration()` |
| 3 | PFR conversion (RK4 ODE solver) | `pfr_conversion_rk4()` |
| 4 | Batch time (Simpson integration) | `batch_reaction_time()` |
| 5 | Levenspiel plot analysis | `levenspiel_ordinate()`, `levenspiel_integrate_trapezoidal()` |
| 6 | Arrhenius parameter fitting | `arrhenius_fit_linear()` |
| 7 | RTD model generation (tanks-in-series) | `rtd_tanks_in_series_e()`, `rtd_generate_tanks_series_curve()` |
| 8 | RTD model fitting (N, Pe) | `rtd_fit_tanks_N()`, `rtd_fit_peclet()` |
| 9 | Axial dispersion model | `rtd_dispersion_model_e()` |
| 10 | CSTR steady-state multiplicity | `cstr_steady_state_temperatures()` |
| 11 | Newton's method for n-th order CSTR | `cstr_conversion_nth_order()` |

## L6: Engineering Problems — COMPLETE ✅

| # | Problem | Implementation / Example |
|---|---------|------------------------|
| 1 | CSTR sizing for hydrolysis | `examples/example_cstr_sizing.c` |
| 2 | PFR sizing for saponification | `examples/example_pfr_batch.c` |
| 3 | Batch reactor cycle time | `examples/example_pfr_batch.c` |
| 4 | RTD diagnosis (dead zone, bypass) | `examples/example_rtd_analysis.c` |
| 5 | CSTR vs PFR volume comparison | `cstr_pfr_volume_ratio()`, `cstr_pfr_volume_ratio_nth()` |
| 6 | Reactor network optimization | `cstr_pfr_series_conversion()`, `parallel_pfr_optimal_split()` |
| 7 | CSTR ignition/extinction | `cstr_ignition_temperature()`, `cstr_extinction_temperature()` |
| 8 | PFR hot spot detection | `pfr_hot_spot_temperature()` |
| 9 | Multiple reactions (series A→B→C) | `series_reaction_first_order()`, `series_reaction_optimal_tau()` |
| 10 | Multiple reactions (parallel A→B, A→C) | `parallel_reaction_first_order()`, `parallel_reaction_yield()` |

## L7: Applications — COMPLETE ✅

| # | Application | Where |
|---|------------|-------|
| 1 | Pharmaceutical CSTR RTD validation (FDA) | `examples/example_rtd_analysis.c` |
| 2 | Industrial hydrolysis reactor sizing | `examples/example_cstr_sizing.c` |
| 3 | Saponification PFR/batch design | `examples/example_pfr_batch.c` |
| 4 | Reactor cost estimation (six-tenths rule) | `reactor_cost_index()`, examples |

## L8: Advanced Methods — Partial ⚠️

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | CSTR steady-state multiplicity (van Heerden) | `cstr_steady_state_temperatures()` ✅ |
| 2 | Semenov thermal runaway criterion | `semenov_criterion()` ✅ |
| 3 | Time to maximum rate (TMR_ad) | `time_to_maximum_rate()` ✅ |
| 4 | Recycle reactor analysis | `recycle_reactor_conversion()` ✅ |
| 5 | Reaction network optimization (series/parallel) | `cstr_pfr_series_conversion()`, `parallel_reaction_yield()` ✅ |

## L9: Research Frontiers — Partial ⚠️ (Documented)

| # | Topic | Status |
|---|-------|--------|
| 1 | Microreactors and microfluidics | Documented, not implemented |
| 2 | Oscillating reactions (Belousov-Zhabotinsky) | Documented, not implemented |
| 3 | Electrochemical reactors | Documented, not implemented |
| 4 | Photocatalytic reactor design | Documented, not implemented |
