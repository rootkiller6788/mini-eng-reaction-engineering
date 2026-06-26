# Knowledge Graph — Reactor Scale-Up (Laboratory to Production)

## L1: Definitions

| # | Concept | C Type | Lean Type | Status |
|---|---------|--------|-----------|--------|
| 1 | Scale-up ratio λ = D_prod/D_lab | ScaleUpState.scale_ratio_diameter | ScaleUpRatio | Complete |
| 2 | Reactor geometry parameters | ReactorGeometry struct | — | Complete |
| 3 | Operating conditions | OperatingConditions struct | — | Complete |
| 4 | Mixing characteristics (P/V, Re, Np) | MixingCharacteristics struct | PowerPerVolume, ImpellerSpeed | Complete |
| 5 | Mass transfer parameters (kLa) | MassTransferScale struct | — | Complete |
| 6 | Heat transfer parameters (UA, A/V) | HeatTransferScale struct | HeatTransferArea | Complete |
| 7 | Reaction kinetics context | ReactionKinetics struct | — | Complete |
| 8 | Scale-up constraints | ScaleUpConstraints struct | — | Complete |
| 9 | Reynolds, Froude, Weber, Power numbers | DimensionlessGroupSet | — | Complete |
| 10 | Damköhler numbers (I-IV) | DimensionlessGroupSet | — | Complete |
| 11 | Geometric similarity deviation | GeometricSimilarityReport | — | Complete |
| 12 | Regime classification | RegimeMap, RateLimitingRegime | RegimeLean | Complete |

## L2: Core Concepts

| # | Concept | Implementation | Status |
|---|---------|---------------|--------|
| 1 | Five-level similarity theory | similarity_analysis.c | Complete |
| 2 | Geometric similarity (aspect ratio matching) | analyze_geometric_similarity() | Complete |
| 3 | Kinematic similarity (Re matching) | analyze_kinematic_similarity() | Complete |
| 4 | Dynamic similarity (Re, Fr, We matching) | analyze_dynamic_similarity() | Complete |
| 5 | Thermal similarity (Nu, Pr matching) | analyze_thermal_similarity() | Complete |
| 6 | Chemical similarity (Da matching) | analyze_chemical_similarity() | Complete |
| 7 | Regime analysis concept | analyze_regime() | Complete |
| 8 | Regime transition prediction | predict_regime_transition() | Complete |
| 9 | Micromixing (Bourne engulfment model) | analyze_micromixing() | Complete |
| 10 | Scale-down methodology | pilot_plant_design_scale_down() | Complete |

## L3: Engineering Quantities

| # | Quantity | Typical Range | Implementation | Status |
|---|----------|---------------|---------------|--------|
| 1 | Power per volume (P/V) | 0.01–5 kW/m³ | compute_power_per_volume() | Complete |
| 2 | Mixing Reynolds number (Re) | 1–10⁶ | compute_reynolds_mixing() | Complete |
| 3 | Froude number (Fr) | 0.001–10 | compute_froude_mixing() | Complete |
| 4 | Weber number (We) | 1–10⁴ | compute_weber_mixing() | Complete |
| 5 | Power number (Np) | 0.3–5.0 | dimless_typical_power_number() | Complete |
| 6 | kLa | 0.001–1.0 s⁻¹ | compute_kla_vant_riet() | Complete |
| 7 | Mixing time (t_95) | 1–1000 s | compute_mixing_time_turbulent() | Complete |
| 8 | Heat transfer coefficient (h) | 100–5000 W/m²K | compute_heat_transfer_coeff_jacket() | Complete |
| 9 | Kolmogorov microscale (η_k) | 1–1000 μm | compute_kolmogorov_length() | Complete |
| 10 | Adiabatic temperature rise (ΔT_ad) | 10–500 K | compute_adiabatic_temp_rise() | Complete |

## L4: Conservation Laws

| # | Law/Theorem | Implementation | Formal Proof | Status |
|---|-------------|---------------|-------------|--------|
| 1 | Volume scaling: V_prod = λ³·V_lab | reactor_geometry_scale() | volume_scaling_geometric_similarity | Complete |
| 2 | A/V ratio scaling: (A/V) ∝ 1/D | reactor_area_to_volume() | av_ratio_scaling | Complete |
| 3 | Power number invariance (turbulent) | compute_power_input() | power_number_invariance | Complete |
| 4 | Buckingham Pi theorem (stirred tank) | buckingham_pi_analysis() | buckingham_pi_stirred_tank | Complete |
| 5 | Semenov thermal stability criterion | check_thermal_runaway_risk() | — | Complete |
| 6 | Heat removal bottleneck at scale | scale_up_cooling_margin() | heat_removal_bottleneck | Complete |
| 7 | Damköhler scaling laws | dimless_damkohler_i–iv() | — | Complete |

## L5: Engineering Methods

| # | Method | Implementation | Status |
|---|--------|---------------|--------|
| 1 | Constant P/V scale-up rule | scale_up_compute_n_prod() | Complete |
| 2 | Constant tip speed rule | scale_up_compute_n_prod() | Complete |
| 3 | Constant Re scale-up rule | scale_up_compute_n_prod() | Complete |
| 4 | Constant mixing time rule | scale_up_compute_n_prod() | Complete |
| 5 | Constant kLa scale-up rule | scale_up_compute_n_prod() | Complete |
| 6 | Constant shear scale-up rule | scale_up_compute_n_prod() | Complete |
| 7 | Multi-rule comparison | scale_up_compare_rules() | Complete |
| 8 | Limiting criterion identification | scale_up_limiting_criterion() | Complete |
| 9 | Jacketed vessel heat transfer (Sieder-Tate) | compute_heat_transfer_coeff_jacket() | Complete |
| 10 | van't Riet kLa correlation | compute_kla_vant_riet() | Complete |
| 11 | Grenville mixing time correlation | compute_mixing_time_turbulent() | Complete |
| 12 | Complete mixing characterization | compute_mixing_characteristics() | Complete |

## L6: Engineering Problems

| # | Problem | Implementation | Status |
|---|---------|---------------|--------|
| 1 | Batch exothermic reactor scale-up | example_batch_scaleup.c | Complete |
| 2 | CSTR scale-up with RTD effects | example_cstr_scaleup.c | Complete |
| 3 | Aerobic fermenter scale-up (kLa-limited) | example_fermenter_scaleup.c | Complete |
| 4 | Pilot plant intermediate volume design | pilot_plant_design_geometric_mean() | Complete |
| 5 | Scale-up validation protocol | validate_scale_up() | Complete |
| 6 | Reactor cost estimation (six-tenths rule) | estimate_reactor_cost() | Complete |
| 7 | Heat transfer area requirement | required_heat_transfer_area() | Complete |

## L7: Applications

| # | Application | Location | Status |
|---|-------------|----------|--------|
| 1 | Pharmaceutical batch crystallization scale-up | pilot_plant_design.c | Complete |
| 2 | Polymerization reactor scale-up | scale_up_rules.c (shear-sensitive) | Complete |
| 3 | Bioreactor/fermenter scale-up | example_fermenter_scaleup.c | Complete |
| 4 | Scale-up success probability estimation | scale_up_success_probability() | Complete |
| 5 | Economic optimal capacity | optimal_production_capacity() | Complete |

## L8: Advanced Methods

| # | Method | Implementation | Status |
|---|--------|---------------|--------|
| 1 | Regime transition severity analysis | regime_shift_severity() | Complete |
| 2 | Micromixing analysis (Bourne model) | analyze_micromixing() | Complete |
| 3 | Automated strategy recommendation | regime_recommend_strategy() | Complete |
| 4 | Thermal runaway risk (Semenov) | check_thermal_runaway_risk() | Complete |
| 5 | Buckingham Pi dimensional analysis | buckingham_pi_analysis() | Complete |

## L9: Research Frontiers

| # | Topic | Location | Status |
|---|-------|----------|--------|
| 1 | Numbering-up vs scale-up (microreactors) | docs/course-tree.md | Partial |
| 2 | AI/ML-driven scale-up prediction | docs/gap-report.md | Partial |
| 3 | Continuous manufacturing paradigm | docs/course-tree.md | Partial |