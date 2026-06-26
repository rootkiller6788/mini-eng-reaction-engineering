# Course Tree — Ideal Reactors (CSTR/PFR/Batch)

## Prerequisite Dependency Tree

```
                    ┌─────────────────────────────┐
                    │  Thermodynamics              │
                    │  (1st Law, enthalpy, ΔH_rxn) │
                    └─────────────┬───────────────┘
                                  │
                    ┌─────────────┴───────────────┐
                    │  Chemical Kinetics           │
                    │  (rate law, Arrhenius, mol)  │
                    └─────────────┬───────────────┘
                                  │
                    ┌─────────────┴───────────────┐
                    │  Fluid Mechanics             │
                    │  (flow, Re, dispersion)      │
                    └─────────────┬───────────────┘
                                  │
              ┌───────────────────┼───────────────────┐
              │                   │                   │
    ┌─────────┴─────────┐ ┌──────┴──────┐ ┌─────────┴─────────┐
    │ Transport Phenomena│ │ Heat Transfer│ │ Numerical Methods │
    │ (mass transfer)    │ │ (U, Nu, Pr) │ │ (ODE, integration)│
    └─────────┬─────────┘ └──────┬──────┘ └─────────┬─────────┘
              │                   │                   │
              └───────────────────┼───────────────────┘
                                  │
                    ┌─────────────┴───────────────┐
                    │  IDEAL REACTORS              │  ← THIS MODULE
                    │  CSTR / PFR / Batch          │
                    └─────────────┬───────────────┘
                                  │
        ┌─────────────────────────┼─────────────────────────┐
        │                         │                         │
┌───────┴────────┐    ┌──────────┴──────────┐    ┌─────────┴─────────┐
│ Real Reactors   │    │ Reactor Networks    │    │ Catalytic Reactors│
│ (non-ideal)     │    │ (optimization)      │    │ (PBR, slurry)     │
└────────────────┘    └─────────────────────┘    └───────────────────┘
```

## Knowledge Dependencies Within This Module

```
L1: Definitions (reactor types, Da, Pe, τ, SV, E(t))
  │
  ├── L4: Conservation Laws (mole balance, CSTR/PFR/Batch eqns)
  │     │
  │     ├── L5: Engineering Methods (design eqns, numerical solutions)
  │     │     │
  │     │     ├── L6: Engineering Problems (sizing, comparison)
  │     │     │     │
  │     │     │     ├── L7: Applications (industrial cases)
  │     │     │     │
  │     │     │     └── L8: Advanced Methods (multiplicity, safety)
  │     │     │
  │     │     └── L3: Engineering Quantities (U, transport criteria)
  │     │
  │     └── L2: Core Concepts (ideal mixing, ignition/extinction)
  │
  └── L9: Research Frontiers (microreactors, oscillating rxns)
```

## Required Background

### Essential Prerequisites
1. **Thermodynamics** (mini-eng-thermodynamics)
   - First law: energy balance → reactor energy balance
   - Enthalpy of reaction: ΔH_rxn → heat generation
   - Heat capacity: Cp → temperature effects

2. **Chemical Kinetics** (this module's `kinetics.h/c`)
   - Rate laws: -r_A = f(C, T)
   - Arrhenius equation: k(T) temperature dependence
   - Reaction order, molecularity

3. **Calculus** (integration, ODEs)
   - Simpson's rule → Levenspiel plot integration
   - RK4 → PFR axial integration
   - Newton's method → n-th order CSTR

4. **Fluid Mechanics** (mini-eng-fluid-mechanics)
   - Reynolds number → stirred tank HTC
   - Laminar flow RTD → parabolic velocity profile
   - Axial dispersion → Peclet number

### Helpful Background
5. **Heat Transfer** (mini-eng-heat-mass-transfer)
   - Overall HTC: U calculation
   - Nusselt correlations: Nu = f(Re, Pr)
   - Jacketed vessel design

6. **Numerical Methods**
   - Fixed-point iteration, Newton's method
   - Simpson/trapezoidal integration
   - RK4 for coupled ODEs

### Dependents (modules that depend on this)
- Real reactor design (non-ideal flow corrections)
- Catalytic reactor engineering (PBR)
- Bioreactor engineering (Monod kinetics)
- Reactor network synthesis and optimization
- Process safety (thermal runaway analysis)
