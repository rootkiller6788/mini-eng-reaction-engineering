# Course Tree — mini-combustion-flame-structure

## Prerequisites

```
Thermodynamics (L1-L4)
  ├── Ideal gas law
  ├── Enthalpy, specific heat
  ├── Chemical equilibrium
  └── Adiabatic flame temperature
        │
        ▼
Chemical Kinetics (L1-L5)
  ├── Arrhenius rate law
  ├── Activation energy
  ├── Reaction mechanisms
  └── NASA polynomial fits
        │
        ▼
Transport Phenomena (L1-L4)
  ├── Thermal diffusivity
  ├── Mass diffusivity
  └── Lewis number
        │
        ▼
FLAME STRUCTURE (this module)
  ├── Laminar premixed flames (L2-L5)
  │     ├── Mallard-Le Chatelier (1883)
  │     ├── ZFK asymptotic theory (1938)
  │     ├── MK/Gulder correlations (1982/1984)
  │     └── Flame thickness, Zeldovich number
  ├── Laminar diffusion flames (L2-L5)
  │     ├── Burke-Schumann solution (1928)
  │     ├── Mixture fraction (Bilger)
  │     └── Fast chemistry limit
  ├── Flame stability (L6)
  │     ├── Blow-off, flashback
  │     ├── Quenching distance
  │     └── Extinction strain
  ├── Turbulent combustion (L8)
  │     ├── Borghi diagram
  │     ├── Kolmogorov scales
  │     ├── ST models (Damkohler, Peters, Zimont)
  │     └── Flame surface density
  └── Emissions (L2, L7)
        ├── Thermal NOx (Zeldovich)
        ├── Prompt NOx (Fenimore)
        ├── CO oxidation
        └── Soot formation
              │
              ▼
     Applications (L7)
       ├── Gas turbine combustors
       ├── IC engines
       ├── Industrial furnaces
       └── Rocket chambers
```

## Dependencies on Other mini-eng-* Modules

| Dependency | Why Needed |
|-----------|------------|
| `mini-eng-thermodynamics` | Enthalpy, equilibrium, adiabatic temperature |
| `mini-eng-fluid-mechanics` | Reynolds number, turbulence scales |
| `mini-eng-heat-mass-transfer` | Thermal/mass diffusivity, Lewis number |
| `mini-eng-reaction-kinetics` | Arrhenius rate, activation energy |

