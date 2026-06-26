# Mini Reaction Rate Kinetics & Arrhenius Equation

**Reaction rate kinetics with Arrhenius temperature dependence, engineered for physical accuracy.**

## Module Status: COMPLETE

- **L1-L6**: Complete
- **L7**: Complete (7 applications)
- **L8**: Partial+ (7/10 advanced topics)
- **L9**: Partial (documented, Wigner tunneling implemented)

**include/ + src/ total**: 5614 lines (threshold: 3000)

---

## Core Definitions

| Term | Symbol | Definition |
|------|--------|------------|
| Rate constant | k | k = A · exp(-Ea/(R·T)) [s⁻¹ or dm³/(mol·s)] |
| Activation energy | Ea | Energy barrier for reaction [J/mol] |
| Pre-exponential factor | A | Frequency of collisions with correct orientation |
| Reaction order | n | Exponent in rate law r = k·[A]ⁿ |
| Conversion | X | Fraction of reactant converted: X = (N₀−N)/N₀ |
| Half-life | t₁/₂ | Time for concentration to halve |
| Arrhenius number | Arr | Ea/(R·T), dimensionless temperature sensitivity |
| Semenov number | ψ | Dimensionless thermal stability criterion |

## Core Theorems

1. **Arrhenius Linearity**: ln(k) = ln(A) − (Ea/R)·(1/T) is linear in 1/T
2. **Half-Life Independence**: First-order t₁/₂ = ln(2)/k is independent of C₀
3. **Collision Theory Bound**: A ≤ A_max = Nᴀ·σ·√(8kT/πμ)
4. **Catalysis Enhancement**: k_cat/k_uncat = exp((Ea_u−Ea_c)/(RT))
5. **Semenov Criterion**: ψ > 1/e enables thermal runaway (multiple steady states)
6. **Integrated First-Order**: C_A(t) = C_A0 · exp(−k·t)
7. **CSTR Design**: τ = X/(k·(1−X)) for first-order irreversible
8. **PFR Efficiency**: V_CSTR/V_PFR ≥ 1 for all X ∈ (0,1), n > 0

## Core Algorithms

| Algorithm | Function | Complexity |
|-----------|----------|------------|
| Arrhenius rate constant | `arrhenius_rate_constant()` | O(1) |
| Two-point Ea estimation | `arrhenius_two_point()` | O(1) |
| Weighted linear Arrhenius fit | `arrhenius_fit_linear()` | O(n) |
| Nonlinear Arrhenius fit (Gauss-Newton) | `arrhenius_fit_nonlinear()` | O(n·iter) |
| Modified Arrhenius fit (Kooij) | `arrhenius_fit_modified()` | O(n) |
| Bootstrap confidence intervals | `arrhenius_bootstrap_ci()` | O(B·n) |
| Semenov stability analysis | `semonov_stability_analysis()` | O(n_scan·log n_bisect) |
| Kissinger isoconversional | `kissinger_method()` | O(n_rates) |
| Vyazovkin advanced integral | `vyazovkin_method()` | O(n_rates² · grid) |

## Classic Problems

1. **Pharmaceutical Shelf Life** — Predict t₉₀ from accelerated aging (ICH Q1A)
2. **Reactor Temperature Optimization** — Maximize selectivity when Ea_desired ≠ Ea_undesired
3. **Thermal Runaway Assessment** — Semenov + Stoessel classification for batch reactors
4. **Reaction Order Determination** — Differential, half-life, and integral methods
5. **CSTR vs PFR Sizing** — Volume comparison for first-order kinetics
6. **Catalyst Pellet Effectiveness** — Non-isothermal η > 1 for exothermic reactions

## Nine-School Curriculum Mapping

| School | Course | Coverage |
|--------|--------|----------|
| MIT | 2.005, 10.37 | L1-L8 |
| Stanford | ME 346A, CHEM 271 | L1-L8 |
| Berkeley | ME 105, CHEM 220A | L1-L8 |
| Michigan | AERO 533 | L1-L6 |
| Purdue | ME 597 | L1-L5 |
| TU Munich | MW 0798 | L1-L4 |
| ETH | 151-0103, 529-0424 | L1-L8 |
| Tsinghua | 工程热力学, 化学反应工程 | L1-L6 |

## Building

```bash
make          # Build library
make test     # Run all tests
make examples # Build examples
make bench    # Run benchmarks
make clean    # Clean build artifacts
```

## File Structure

```
mini-reaction-rate-kinetics-arrhenius/
├── Makefile
├── README.md                     ← This file
├── include/
│   ├── arrhenius.h               Core Arrhenius equation
│   ├── reaction_rate.h           Rate laws and order analysis
│   ├── rate_integration.h        Integrated rate laws
│   ├── arrhenius_fit.h           Fitting, statistics, isoconversional
│   ├── eyring.h                  Transition state theory
│   └── thermal_safety.h          Semenov & Frank-Kamenetskii theory
├── src/
│   ├── arrhenius.c               (1022 lines)
│   ├── reaction_rate.c           (528 lines)
│   ├── rate_integration.c        (528 lines)
│   ├── arrhenius_fit.c           (673 lines)
│   ├── eyring.c                  (451 lines)
│   ├── thermal_safety.c          (788 lines)
│   └── reaction_kinetics.lean    Lean 4 formalization
├── tests/
│   ├── test_arrhenius.c          22 core tests
│   └── test_reaction_rate.c      25 extended tests
├── examples/
│   ├── example_shelf_life.c      Pharmaceutical stability
│   ├── example_reactor_sizing.c  Temperature optimization
│   └── example_thermal_runaway.c Runaway risk assessment
├── demos/
│   └── arrhenius_demo.py         Arrhenius plot generator
├── benches/
│   └── bench_arrhenius.c         Performance benchmarks
└── docs/
    ├── knowledge-graph.md        L1-L9 coverage map
    ├── coverage-report.md        Status assessment
    ├── gap-report.md             Missing topics
    ├── course-alignment.md       Nine-school mapping
    └── course-tree.md            Prerequisites and dependencies
```

## References

- Levenspiel, O. (1999) *Chemical Reaction Engineering*, 3rd Ed, Wiley.
- Laidler, K.J. (1987) *Chemical Kinetics*, 3rd Ed, Harper & Row.
- Eyring, H. (1935) *J. Chem. Phys.* 3:107.
- Semenov, N.N. (1928) *Z. Phys. Chem.* 48:571.
- Frank-Kamenetskii, D.A. (1969) *Diffusion and Heat Transfer in Chemical Kinetics*, 2nd Ed.
- Stoessel, F. (2008) *Thermal Safety of Chemical Processes*, Wiley-VCH.
- Vyazovkin, S. et al. (2011) *Thermochimica Acta* 520:1 (ICTAC Recommendations).
- ICH Q1A(R2) (2003) *Stability Testing of New Drug Substances and Products*.
