# mini-catalytic-surface-reaction

**Catalytic Surface Reaction Engineering** — Heterogeneous catalysis, adsorption, kinetics, reactor design, and surface characterization.

## Module Status: COMPLETE ✅

- **L1** Definitions: Complete (10 struct/enum types defined)
- **L2** Core Concepts: Complete (LH, ER, MvK mechanisms, Sabatier, MASI)
- **L3** Engineering Quantities: Complete (site density, TOF, space velocity, BET)
- **L4** Conservation Laws: Complete (site balance, mass balance, Arrhenius, vant Hoff)
- **L5** Engineering Methods: Complete (Redhead TPD, Langmuir/BET fitting, rate control)
- **L6** Engineering Problems: Complete (Haber-Bosch, TWC, TPD analysis)
- **L7** Applications: Complete (3 examples: ammonia synthesis, automotive TWC, TPD)
- **L8** Advanced Methods: Partial+ (coverage-dependent Ea, MKM, TST rate constants)
- **L9** Research Frontiers: Partial (Tolman size effect, Kisliuk precursor model)

**Line count**: include/ + src/ = **4285 lines** (threshold: 3000 ✅)
**Tests**: 15/15 passing ✅
**Examples**: 3 end-to-end examples ✅

---

## Core Definitions (L1)

| Concept | C Type | Description |
|---------|--------|-------------|
| Active Site | `csr_surface_site_t` | Surface ensemble catalyzing elementary steps |
| Catalyst | `csr_catalyst_t` | Material with active phase, support, BET area |
| Surface Coverage | `csr_species_coverage_t` | θ ∈ [0,1], fraction of occupied sites |
| Turnover Frequency | `csr_tof_result_t` | TOF (s⁻¹), molecules per site per second |
| Adsorption Type | `csr_adsorption_type_t` | Physisorption, chemisorption, dissociative, etc. |
| Elementary Step | `csr_elementary_step_t` | One step in a catalytic cycle |

## Core Theorems (L4)

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| Site Balance | θ_* + Σ θ_i = 1 | `csr_site_balance_check()` |
| Arrhenius Rate | k = A·exp(-Ea/RT) | `csr_arrhenius_rate()` |
| Vant Hoff | ln(K₂/K₁) = -(ΔH/R)(1/T₂-1/T₁) | `csr_vant_hoff_equilibrium_constant()` |
| Polanyi-Wigner | r_des = A·θ^n·exp(-E_des/RT) | `csr_tpd_simulate_first_order()` |
| Hertz-Knudsen | Z = P/√(2πmkT) | `csr_impingement_rate()` |
| Eyring TST | k = (k_B·T/h)·exp(ΔS‡/R)·exp(-ΔH‡/RT) | `csr_eyring_rate_constant()` |
| Ergun Equation | ΔP/L = 150·μ·u/... + 1.75·ρ·u²/... | `csr_ergun_pressure_drop()` |

## Core Algorithms (L5)

| Algorithm | Description | Function |
|-----------|-------------|----------|
| Langmuir Isotherm | θ = K·P/(1+K·P) | `csr_langmuir_coverage()` |
| BET Surface Area | S_BET from multilayer adsorption | `csr_bet_surface_area()` |
| LH Rate Law | Surface reaction between co-adsorbed species | `csr_lh_rate_competitive()` |
| ER Rate Law | Gas-phase + adsorbed species | `csr_er_rate()` |
| MvK Redox Rate | Lattice oxygen mechanism | `csr_mvk_rate()` |
| Redhead TPD | E_des from peak temperature | `csr_redhead_desorption_energy()` |
| Thiele Modulus | φ = L·√(k/D_eff) | `csr_thiele_modulus_first_order()` |
| Effectiveness Factor | η for sphere/slab/cylinder | `csr_effectiveness_factor_sphere()` |
| MKM Steady State | Relaxation solver for microkinetics | `csr_mkm_steady_state_solve()` |

## Classic Problems (L6)

1. **Haber-Bosch Ammonia Synthesis** (`examples/example_haber_bosch.c`)
   - N₂ dissociative adsorption on Fe catalyst
   - Temkin-Pyzhev kinetics, apparent activation energy

2. **Three-Way Catalytic Converter** (`examples/example_three_way_catalyst.c`)
   - Simultaneous CO/HC oxidation and NOx reduction
   - Light-off behavior, lambda window

3. **TPD Analysis** (`examples/example_tpd_analysis.c`)
   - First-order vs second-order desorption
   - Redhead energy extraction, heating rate effects

## Course Mapping (L7)

| University | Course | Coverage |
|------------|--------|----------|
| MIT | 10.37 Chemical Kinetics | LH/ER mechanisms, MKM |
| Stanford | CHEMENG 340 | Catalysis fundamentals |
| Berkeley | CHM ENG 170B | Reaction engineering |
| Michigan | AERO 533 Combustion | Catalytic combustion |
| Purdue | ME 597 | Surface science |
| TU Munich | MW 0798 | Heterogeneous catalysis |
| ETH | 151-0111 | Heat & mass transfer with reaction |

## File Structure

```
mini-catalytic-surface-reaction/
├── Makefile                          # make test, make examples
├── README.md                         # This file
├── include/
│   ├── csr_core.h                    # Core types and constants
│   ├── csr_isotherm.h                # Adsorption isotherms
│   ├── csr_kinetics.h                # Reaction mechanisms
│   ├── csr_microkinetic.h            # Microkinetic modeling
│   ├── csr_reactor.h                 # Reactor models
│   └── csr_analysis.h                # TPD/TPR/chemisorption
├── src/
│   ├── csr_core.c                    # Core implementations
│   ├── csr_isotherm.c                # Isotherm implementations
│   ├── csr_kinetics.c                # Kinetic implementations
│   ├── csr_microkinetic.c            # MKM solver
│   ├── csr_reactor.c                 # Reactor implementations
│   ├── csr_analysis.c                # Analysis implementations
│   └── csr_surface.lean              # Lean 4 formalization
├── tests/
│   └── test_csr.c                    # 15 assert-based tests
├── examples/
│   ├── example_haber_bosch.c         # NH₃ synthesis
│   ├── example_three_way_catalyst.c  # Automotive TWC
│   └── example_tpd_analysis.c        # TPD characterization
└── docs/
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
```

## Build & Run

```bash
make                  # build everything
make test             # run all tests (15/15)
make examples         # build examples
./examples/example_haber_bosch
./examples/example_three_way_catalyst
./examples/example_tpd_analysis
```

## References

- Levenspiel, "Chemical Reaction Engineering" (1999)
- Ertl, "Reactions at Solid Surfaces" (2009)
- Chorkendorff & Niemantsverdriet, "Concepts of Modern Catalysis" (2003)
- Dumesic et al., "The Microkinetics of Heterogeneous Catalysis" (1993)
- Brunauer, Emmett, Teller, JACS 60:309 (1938)
- Redhead, Vacuum 12:203 (1962)
