# Engineering Reaction Engineering

A collection of **from-scratch, zero-dependency C implementations** of chemical reaction engineering theory. Each module covers fundamental topics in reactor analysis and design, translating reactor design equations, kinetic models, and transport-reaction coupling into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-reaction-rate-kinetics-arrhenius](mini-reaction-rate-kinetics-arrhenius/) | Arrhenius law, Eyring transition-state theory, rate-law analysis, parameter fitting, thermal runaway (Semenov, Frank-Kamenetskii) | MIT 10.37, Fogler Ch.3-5 |
| [mini-ideal-reactor-cstr-pfr-batch](mini-ideal-reactor-cstr-pfr-batch/) | Mole balance design equations for CSTR/PFR/Batch, energy balance, multiple-reaction comparison, conversion-selectivity optimization | MIT 10.37, Stanford CME 330 |
| [mini-residence-time-distribution](mini-residence-time-distribution/) | RTD theory, E(t)/F(t) curves, tracer experiment design, compartment models, non-ideal reactor networks, deconvolution | MIT 10.542, Fogler Ch.13-18 |
| [mini-catalytic-surface-reaction](mini-catalytic-surface-reaction/) | Langmuir-Hinshelwood kinetics, Eley-Rideal mechanism, adsorption isotherms, microkinetic modeling, surface coverage analysis | MIT 10.37, UC Berkeley CBE 142 |
| [mini-combustion-flame-structure](mini-combustion-flame-structure/) | Laminar flame speed, flame zone structure (temperature/species profiles), flame stability (blow-off, flashback), turbulent combustion regimes, emissions (NOx, CO, soot) | MIT 10.37, Princeton MAE 531 |
| [mini-scale-up-laboratory-to-production](mini-scale-up-laboratory-to-production/) | Dimensionless group analysis, pilot plant design methodology, regime characterization, similarity criteria, empirical scale-up rules for stirred tanks | MIT 10.542, U. Michigan CBE 450 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `tests/`
- **Theory-to-code mapping** — every module maps directly to textbook equations from Fogler, Levenspiel, and standard reaction engineering curricula
- **Practical solvers** — ODE integration for reactor design, nonlinear root-finding for energy balances, moment analysis for RTD

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-catalytic-surface-reaction
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-eng-reaction-engineering/
├── mini-reaction-rate-kinetics-arrhenius/  # Arrhenius & Eyring kinetics, thermal runaway theory
├── mini-ideal-reactor-cstr-pfr-batch/      # CSTR, PFR, batch reactor design equations
├── mini-residence-time-distribution/       # RTD theory, tracer methods, non-ideal reactor models
├── mini-catalytic-surface-reaction/        # Langmuir-Hinshelwood, Eley-Rideal, microkinetics
├── mini-combustion-flame-structure/        # Flame speed, stability, turbulent combustion, emissions
└── mini-scale-up-laboratory-to-production/ # Dimensionless groups, pilot plant, similarity analysis
```

## License

MIT
