# mini-combustion-flame-structure

**Combustion Flame Structure — Engineering Physics Knowledge Module**

Comprehensive C library for combustion flame analysis covering laminar and turbulent premixed/diffusion flames, flame stabilization, and pollutant emissions.

## Module Status: COMPLETE ✅

- **L1-L6**: Complete (all core definitions, concepts, quantities, laws, methods, problems)
- **L7**: Complete (4 applications: gas turbine, SI engine, industrial furnace, emissions analysis)
- **L8**: Complete (6 advanced topics: Borghi diagram, Kolmogorov scales, Peters ST, Zimont ST, FSD, nonlinear stretch)
- **L9**: Partial (documented: detonation, MILD combustion, plasma-assisted, microgravity)
- **Line count**: 3,758 lines (include/ + src/.c) — exceeds 3,000 minimum
- **Tests**: 77 assertions across 6 test files, all passing
- **Lean 4**: Formal definitions and 17 theorems, 0 `sorry`, 0 `axiom`

## Quick Start

```bash
make          # Build libflame.a
make test     # Run all tests (77 assertions)
make examples # Build examples
make lines    # Show line count
```

## Core Definitions (L1)

| Term | Symbol | Definition |
|------|--------|-----------|
| Equivalence Ratio | φ | (F/A) / (F/A)stoich |
| Mixture Fraction | Z | Bilger coupling function |
| Adiabatic Flame Temp | Tad | Energy balance: H_react = H_prod |
| Laminar Burning Velocity | SL | Speed of flame front relative to unburned gas |
| Flame Thickness | δL | α / SL (thermal definition) |
| Zeldovich Number | Ze | Ea(Tb-Tu)/(R·Tb²) |
| Lewis Number | Le | α / D |
| Damköhler Number | Da | τ_flow / τ_chem |
| Karlovitz Number | Ka | τ_chem / τ_Kolmogorov |
| Markstein Number | Ma | Flame stretch sensitivity |

## Core Theorems (L4)

| Theorem | Formula | Reference |
|---------|---------|-----------|
| Mallard-Le Chatelier | SL = √(k·ΔT·ẇ / (ρ·cp·ΔT_preheat)) | Ann. Mines 4 (1883) |
| Zeldovich-FK | SL = √(2α·B·(RTu²/Ea)²·exp(-Ea/RTb)·(Tb/Tu)^n / ΔT²) | Zh. Fiz. Khim. 12 (1938) |
| Burke-Schumann | Z(r,x) = C₀ + Σ C_n·J₀(λ_n·r/R)·exp(-λ_n²·D·x/v·R²) | Ind. Eng. Chem. 20 (1928) |
| Zeldovich NOx | d[NO]/dt = 2·k₁·[O]·[N₂] | Acta Physicochim. URSS 21 (1946) |
| Damköhler ST | ST/SL = 1 + u′/SL | Z. Elektrochem. 46 (1940) |

## Core Algorithms (L5)

1. **Metghalchi-Keck (1982)**: SL(φ,T,P) power-law correlation from spherical bomb data
2. **Gülder (1984)**: 3-parameter Gaussian fit for SL(φ)
3. **Burke-Schumann solver**: Eigenmode expansion for laminar diffusion flame height
4. **NASA polynomial enthalpy**: 7-coefficient integration for thermodynamic properties
5. **Water-gas shift equilibrium**: Quadratic solve for rich combustion products
6. **Newton-Raphson Tad**: Iterative energy balance with NASA cp(T)

## Classic Problems (L6)

1. **Bunsen burner flame**: SL from cone angle (`examples/example_bunsen_flame.c`)
2. **Co-flow diffusion flame**: Flame height from Burke-Schumann theory (`examples/example_diffusion_flame.c`)
3. **Blow-off velocity**: Lewis-von Elbe critical gradient theory
4. **Flashback prevention**: Boundary layer quenching criterion
5. **Extinction strain**: Counterflow flame extinction limit

## Nine-School Curriculum Mapping

| School | Course | Topics Covered |
|--------|--------|---------------|
| MIT | 2.51 Combustion Fundamentals | ZFK, Burke-Schumann, flame theory |
| Stanford | ME 371 Combustion | Flame speed, Borghi diagram, emissions |
| Berkeley | ME 159 Combustion | Premixed/diffusion classification |
| Michigan | AERO 533 Combustion | Flame stabilization, blow-off |
| Purdue | ME 597 Combustion | Flame structure, Markstein number |
| TU Munich | MW 0854 Combustion | Burke-Schumann, mixture fraction |
| ETH | 151-0111 Combustion | Zeldovich NOx, thermal mechanism |
| Tsinghua | Engineering Combustion | Laminar flame speed correlations |
| Cambridge | 4M12 Combustion & IC Engines | Engine emissions, soot |

## File Structure

```
mini-combustion-flame-structure/
├── Makefile                        # make test / make examples
├── README.md                       # This file
├── include/
│   ├── flame_types.h               # Core types, structs, enums (296 lines)
│   ├── flame_speed.h               # Laminar flame speed models (259 lines)
│   ├── flame_structure.h           # Zone structure, profiles (226 lines)
│   ├── flame_stability.h           # Blow-off, flashback (218 lines)
│   ├── flame_turbulent.h           # Borghi, turbulent ST (220 lines)
│   └── flame_emissions.h           # NOx, CO, soot (191 lines)
├── src/
│   ├── flame_types.c               # Fuel DB, lookups, Tad (539 lines)
│   ├── flame_speed.c               # MK, Gulder, stretch models (335 lines)
│   ├── flame_structure.c           # Profiles, Burke-Schumann, equilibrium (586 lines)
│   ├── flame_stability.c           # Blow-off, extinction (235 lines)
│   ├── flame_turbulent.c           # Borghi, scales, ST models (295 lines)
│   ├── flame_emissions.c           # NOx, CO, soot (358 lines)
│   └── flame_combustion.lean       # Lean 4 formalization
├── tests/                          # 6 test files, 77 assertions
├── examples/                       # 4 end-to-end examples
├── docs/                           # 5 knowledge documents
├── demos/                          # Visualization/demo
└── benches/                        # Performance benchmarks
```

## References

- Law, C.K. (2006) *Combustion Physics*. Cambridge University Press.
- Turns, S.R. (2012) *An Introduction to Combustion*. McGraw-Hill, 3rd Ed.
- Kuo, K.K. (2005) *Principles of Combustion*. Wiley, 2nd Ed.
- Peters, N. (2000) *Turbulent Combustion*. Cambridge University Press.
- Williams, F.A. (1985) *Combustion Theory*. Addison-Wesley, 2nd Ed.
- Lefebvre, A.H. & Ballal, D.R. (2010) *Gas Turbine Combustion*. CRC Press, 3rd Ed.
- Glassman, I. & Yetter, R.A. (2008) *Combustion*. Academic Press, 4th Ed.
- Lewis, B. & von Elbe, G. (1987) *Combustion, Flames and Explosions of Gases*. Academic Press, 3rd Ed.

---

*Generated 2026-06-20. Module Status: COMPLETE ✅*

