# mini-residence-time-distribution

Residence Time Distribution (RTD) in Chemical Reaction Engineering.

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (10 struct/typedef, Lean formalization)
- **L2 Core Concepts**: Complete (10 concepts, all ideal/non-ideal models)
- **L3 Engineering Quantities**: Complete (10 dimensionless groups/metrics)
- **L4 Conservation Laws**: Complete (8 laws, C verification + Lean theorems)
- **L5 Engineering Methods**: Complete (14 methods across 6 source files)
- **L6 Engineering Problems**: Complete (9 problems, 3 end-to-end examples)
- **L7 Applications**: Complete (Pharma, Wastewater, Polymer, Food, Diagnostics)
- **L8 Advanced Methods**: Partial (Monte Carlo, Time-Varying RTD)
- **L9 Research Frontiers**: Partial (documented)

**Score**: 16/18 → COMPLETE

## Line Count

| Directory | Lines |
|-----------|-------|
| include/ (6 headers) | 1,909 |
| src/ (6 .c + 1 .lean) | 4,268 |
| **Total** | **6,177** ✅ |

## Quick Start

```bash
make test       # Run all tests (3 suites, 33 tests)
make examples   # Run all examples (3 end-to-end)
make count-lines # Line count verification
```

## Core Definitions

- **E(t)** — Exit age distribution: E(t)dt = fraction with τ ∈ [t, t+dt)
- **F(t)** — Cumulative distribution: F(t) = ∫₀ᵗ E(t') dt'
- **τ** — Mean residence time = V/Q [s]
- **σ²** — Variance of RTD [s²]
- **σ²_θ** — Dimensionless variance = σ²/τ² (0=PFR, 1=CSTR)

## Core Models

| Model | E(t) | σ²_θ |
|-------|------|------|
| PFR | δ(t-τ) | 0 |
| CSTR | (1/τ)exp(-t/τ) | 1 |
| Tanks-in-Series | Gamma(N, τ/N) | 1/N |
| Dispersion (open) | √(Pe/4πθ)·exp(-Pe(1-θ)²/4θ) | 2/Pe+8/Pe² |
| Laminar Flow | τ²/2t³ (t≥τ/2) | ∞ |
| Bypass+DeadZone | βδ(t)+(1-β)(α/τ)exp(-αt/τ) | variable |

## Core Theorems

1. **Normalization**: ∫₀∞ E(t) dt = 1
2. **Mean**: τ = ∫₀∞ t·E(t) dt
3. **Variance**: σ² = ∫₀∞ (t-τ)² E(t) dt
4. **Convolution**: E_series = E₁ * E₂
5. **Danckwerts Relation**: I(t) = [1-F(t)]/τ
6. **Segregated Flow**: X = ∫₀∞ X_batch(t)·E(t) dt
7. **Micromixing Independence**: For 1st-order, X_seg = X_mm
8. **Method of Moments**: N = 1/σ²_θ for tanks-in-series
9. **Dispersion Variance**: σ²_θ = 2/Pe + 8/Pe² (open-open)
10. **Danckwerts Boundary**: Closed-closed: σ²_θ = 2/Pe - 2(1-e⁻ᴾᵉ)/Pe²

## Core Algorithms

- RTD normalization via trapezoidal integration
- Moments computation (μ₀-μ₄) with skewness/kurtosis
- CSTR/PFR/tanks-in-series RTD generation
- Axial dispersion eigenfunction expansion
- Laminar flow RTD analytical computation
- Segregated flow conversion (1st and nth order)
- Method of moments parameter estimation
- Golden-section least-squares fitting
- Fourier deconvolution with Wiener regularization
- Savitzky-Golay tracer data smoothing

## Canonical Problems (examples/)

1. **CSTR Cascade** — Pharmaceutical continuous manufacturing RTD
2. **Dispersion Model** — Industrial tubular reactor parameter estimation
3. **Tracer Deconvolution** — Wastewater treatment non-ideal injection

## Nine-School Course Mapping

| School | Key Course(s) |
|--------|---------------|
| MIT | 10.37 Chemical Kinetics and Reactor Design |
| Stanford | CHEMENG 180 Chemical Engineering Plant Design |
| UC Berkeley | CHM ENG 160 Chemical Process Design |
| Michigan | CHE 344 Reaction Engineering and Design |
| Purdue | CHE 348 Chemical Reaction Engineering |
| TU Munich | MW 0798 Chemical Reaction Engineering |
| ETH Zurich | 151-0926-00L Reaction Engineering |
| Tsinghua | 工程反应工程 (Engineering Reaction Engineering) |

## References

- Danckwerts, P.V. (1953) "Continuous flow systems", *Chem. Eng. Sci.*, 2(1), 1-13
- Levenspiel, O. (1999) "Chemical Reaction Engineering", 3rd ed., Wiley
- Nauman, E.B. & Buffham, B.A. (1983) "Mixing in Continuous Flow Systems", Wiley
- Zwietering, Th.N. (1959) "The degree of mixing in continuous flow systems", *Chem. Eng. Sci.*, 11(1), 1-15
- Fogler, H.S. (2016) "Elements of Chemical Reaction Engineering", 5th ed., Prentice Hall
- FDA (2004) "Guidance for Industry: PAT — A Framework for Innovative Pharmaceutical Development"
- EPA (2006) "LT2ESWTR — Long Term 2 Enhanced Surface Water Treatment Rule"
- Metcalf & Eddy (2014) "Wastewater Engineering", 5th ed., McGraw-Hill
