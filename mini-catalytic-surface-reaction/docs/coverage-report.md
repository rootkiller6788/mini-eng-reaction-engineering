# Coverage Report — Catalytic Surface Reaction

## L1: Definitions — COMPLETE
All core definitions have corresponding C struct/enum types and Lean inductive types.
- `csr_adsorption_type_t`: 6 adsorption types
- `csr_surface_site_t`: active site with coordination
- `csr_catalyst_t`: full catalyst characterization
- `csr_species_coverage_t`: per-species coverage state
- `csr_tof_result_t`: turnover frequency
- `csr_elementary_step_t`: elementary reaction step
- Lean: `SiteState` (vacant | occupied), `AdsorptionType`

## L2: Core Concepts — COMPLETE
- LH mechanism: `csr_lh_params_t`, `csr_lh_rate_competitive()`
- ER mechanism: `csr_er_params_t`, `csr_er_rate()`
- MvK mechanism: `csr_mvk_params_t`, `csr_mvk_rate()`
- Sabatier principle: `csr_sabatier_volcano()`
- MASI approximation: `csr_masi_approximation()`
- Competitive adsorption: `csr_langmuir_competitive()`
- BET multilayer: `csr_bet_volume()`
- Structure sensitivity: coordination_number in site struct

## L3: Engineering Quantities — COMPLETE
All key quantities embedded in struct fields:
- Site density constants (Pt, Ni, Pd, Rh, Fe)
- BET surface area, pore volume, pore diameter
- Space velocity and contact time
- Thiele modulus and effectiveness factor
- Adsorption enthalpies and activation energies
- Typical TOF ranges documented in comments

## L4: Conservation Laws — COMPLETE
- Site balance: `csr_site_balance_check()`, Lean theorem `site_balance_total`
- Arrhenius: `csr_arrhenius_rate()`, Lean `massAction_monotonic_A`
- Vant Hoff: `csr_vant_hoff_equilibrium_constant()`, Lean `vantHoff_direction`
- Polanyi-Wigner: `csr_tpd_simulate_first_order()`, `csr_tpd_simulate_second_order()`
- Hertz-Knudsen: `csr_impingement_rate()`
- Ergun: `csr_ergun_pressure_drop()`
- Mass action: `massActionRate` in Lean

## L5: Engineering Methods — COMPLETE
- Langmuir linear fit: `csr_langmuir_linear_fit()`
- BET linear fit: `csr_bet_linear_fit()`
- Redhead TPD: `csr_redhead_desorption_energy()`
- Leading edge: `csr_leading_edge_analysis()`
- Rate control: `csr_rds_identification()`, `csr_mkm_degree_of_rate_control()`
- Thiele/effectiveness: sphere, slab, cylinder
- Weisz-Prater criterion: `csr_weisz_prater_criterion()`
- Chemisorption dispersion: `csr_chemisorption_metal_dispersion()`

## L6: Engineering Problems — COMPLETE
- Haber-Bosch: `examples/example_haber_bosch.c`
- Three-way catalyst: `examples/example_three_way_catalyst.c`
- TPD analysis: `examples/example_tpd_analysis.c`
- PBR design: `csr_pbr_conversion_design()`
- Monolith reactor: `csr_monolith_conversion()`

## L7: Applications — COMPLETE (3 applications)
- Industrial ammonia synthesis
- Automotive emissions control (TWC)
- Catalyst characterization by TPD

## L8: Advanced Methods — PARTIAL+ (4/7)
- ✅ Coverage-dependent Ea: `csr_mkm_coverage_dependent_Ea()`
- ✅ Microkinetic modeling: `csr_mkm_steady_state_solve()`
- ✅ TST prefactor: `csr_eyring_rate_constant()`, `csr_mkm_pre_exponential_tst()`
- ✅ Sabatier volcano: `csr_sabatier_volcano()`
- ⬜ Kinetic Monte Carlo (documented, not implemented)
- ⬜ DFT-based screening (documented, not implemented)
- ⬜ Lateral interaction matrix (parameterized but not from DFT)

## L9: Research Frontiers — PARTIAL
- ✅ Tolman size effect: `csr_tolman_approximation()`
- ✅ Kisliuk precursor model: `csr_sticking_coefficient_kisliuk()`
- ⬜ Single-atom catalysis (documented only)
- ⬜ Operando spectroscopy (documented only)

## Summary

| Level | Status | Score |
|-------|--------|-------|
| L1 | COMPLETE | 2 |
| L2 | COMPLETE | 2 |
| L3 | COMPLETE | 2 |
| L4 | COMPLETE | 2 |
| L5 | COMPLETE | 2 |
| L6 | COMPLETE | 2 |
| L7 | COMPLETE | 2 |
| L8 | PARTIAL+ | 1 |
| L9 | PARTIAL | 1 |
| **TOTAL** | | **16/18** → COMPLETE |
