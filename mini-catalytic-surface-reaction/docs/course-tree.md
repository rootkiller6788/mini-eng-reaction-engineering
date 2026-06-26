# Course Tree — Catalytic Surface Reaction

## Prerequisites

```
Chemical Thermodynamics
  ├── Equilibrium constants (vant Hoff)
  ├── Free energy and adsorption
  └── Reaction enthalpy/entropy
        │
Chemical Kinetics ──────────────────────┐
  ├── Rate laws (mass action)           │
  ├── Arrhenius temperature dependence  │
  ├── Transition state theory           │
  └── Reaction order analysis           │
        │                               │
        ▼                               ▼
  ┌─────────────────────────────────────────┐
  │   Catalytic Surface Reaction (this)      │
  ├─────────────────────────────────────────┤
  │  Adsorption Isotherms (Langmuir, BET)    │
  │  Surface Kinetics (LH, ER, MvK)          │
  │  Microkinetic Modeling                    │
  │  Reactor Design (PBR, Monolith)           │
  │  Surface Characterization (TPD, TPR)      │
  └─────────────────────────────────────────┘
        │
        ├──▶ Transport Phenomena (diffusion, Thiele modulus)
        │
        ├──▶ Combustion (catalytic combustion, TWC)
        │
        ├──▶ Vacuum/Thin Film (surface preparation, UHV)
        │
        ├──▶ Multiphysics Coupling (thermal + reaction)
        │
        └──▶ Phase/Interface (adsorbate-adsorbate interactions)

## Dependency Graph

### Upstream Dependencies
1. **mini-eng-thermodynamics** — Equilibrium, vant Hoff, enthalpy
2. **mini-eng-heat-mass-transfer** — Diffusion, heat transfer in reactors
3. **mini-eng-transport-phenomena** — Mass transfer, effectiveness factor

### Downstream Dependents
1. **mini-combustion-flame-structure** — Catalytic combustion
2. **mini-scale-up-laboratory-to-production** — Reactor scale-up
3. **mini-eng-phase-interface-physics** — Surface phase transitions
4. **mini-eng-multiphysics-coupling** — Thermal + reaction coupling

## Knowledge Level Prerequisites

| Level | Prerequisite | Module |
|-------|-------------|--------|
| L3 | Thermodynamic equilibrium | mini-eng-thermodynamics |
| L3 | Diffusion coefficients | mini-eng-heat-mass-transfer |
| L4 | Mass conservation | mini-eng-transport-phenomena |
| L5 | Numerical integration (ODE) | mini-eng-computational-methods |
| L8 | TST partition functions | Physical chemistry |
| L9 | DFT methods | Quantum chemistry |
