# Knowledge Graph — Residence Time Distribution (RTD)

## L1: Definitions ✅ Complete
- **E(t)** — Exit age distribution (probability density), E(t)dt = fraction with residence time in [t, t+dt)
- **F(t)** — Cumulative distribution, F(t) = ∫₀ᵗ E(t') dt'
- **τ (tau)** — Mean residence time = V/Q = ∫₀∞ t E(t) dt
- **σ²** — Variance of residence time = ∫₀∞ (t-τ)² E(t) dt
- **θ** — Dimensionless time = t/τ
- **E(θ)** — Dimensionless RTD = τ·E(t)
- **σ²_θ** — Dimensionless variance = σ²/τ²
- **I(t)** — Internal age distribution = [1-F(t)]/τ
- **λ(t)** — Intensity function = E(t)/[1-F(t)]
- **W(t)** — Washout function = 1-F(t)

## L2: Core Concepts ✅ Complete
- **Macromixing** — Large-scale mixing characterized by RTD (vessel-scale)
- **Micromixing** — Molecular-level mixing (segregated vs. maximum mixedness)
- **Segregated Flow** — Fluid elements retain identity, no exchange between elements
- **Maximum Mixedness** — Maximum possible micromixing for given RTD
- **Space Time** — τ = V/Q (nominal residence time)
- **Bypassing** — Short-circuiting of fluid past active reactor volume
- **Dead Zones** — Stagnant regions with poor exchange with active volume
- **Recirculation** — Internal recycle leading to multiple RTD peaks
- **Channeling** — Preferential flow paths in packed beds
- **Tracer Methods** — Experimental techniques for RTD measurement

## L3: Engineering Quantities ✅ Complete
- **Dimensionless Variance σ²_θ** — Key mixing index (0=PFR, 1=CSTR)
- **Peclet Number Pe** — uL/D = advection/dispersion ratio
- **Tanks-in-Series N** — Equivalent number of ideal CSTRs
- **Baffling Factor** — t10/τ for wastewater disinfection design
- **Morrill Index** — t90/t10 dispersion index
- **Spread Ratio** — t99/t01 pharmaceutical uniformity metric
- **CT Value** — Concentration × Time for disinfection efficacy
- **F-value** — Integrated thermal lethality for food sterilization
- **Disperion Coefficient D_L** — Axial dispersion coefficient [m²/s]
- **Recycle Ratio R** — Recycle flow/feed flow

## L4: Conservation Laws ✅ Complete
- **Tracer Mass Balance** — m_in = Q∫C_out dt (conservation of tracer)
- **Convolution Theorem** — C_out(t) = ∫₀ᵗ C_in(τ) E(t-τ) dτ
- **Series Convolution** — E_series = E1 * E2 (series reactors)
- **Parallel Superposition** — E_parallel = f·E1 + (1-f)·E2
- **Recycle Series** — E_R = (1-R) Σ R^(k-1) E^{*k}
- **Normalization Constraint** — ∫₀∞ E(t) dt = 1
- **Non-negativity** — E(t) ≥ 0 for all t
- **Monotonicity** — F(t) is non-decreasing

## L5: Engineering Methods ✅ Complete
- **Method of Moments** — Parameter estimation from σ²_θ
- **Least-Squares Fitting** — Model parameter optimization
- **Golden-Section Search** — 1D optimization for model fitting
- **Fourier Deconvolution** — Frequency-domain RTD extraction
- **Wiener Regularization** — Noise-robust deconvolution
- **Parametric Deconvolution** — Model-based deconvolution
- **Savitzky-Golay Smoothing** — Noise reduction in tracer data
- **Baseline Correction** — Drift removal from concentration data
- **Tracer Experiment Design** — Optimal sampling parameters
- **Segregated Flow Model** — Conversion prediction from batch kinetics
- **Nth-Order Conversion** — Non-first-order kinetics + RTD
- **Conversion Bounds** — Micromixing extremes for nth-order
- **RTD Comparison** — KL divergence, JS distance, overlap index
- **Goodness-of-Fit** — R² and RMSE for RTD models

## L6: Engineering Problems ✅ Complete
- **CSTR Cascade Design** — Pharmaceutical continuous manufacturing
- **Dispersion Model Fitting** — Industrial tubular reactor characterization
- **Tracer Deconvolution** — Non-ideal injection RTD extraction
- **Reactor Network RTD** — Series, parallel, recycle topology
- **Conversion from RTD** — Reactor performance prediction
- **Yield for Series Reactions** — A→B→C selectivity from RTD
- **Reactor Design for Conversion** — Sizing from target conversion
- **Reactor Diagnostics** — Dead zone, bypass, recirculation detection
- **Dead Volume Estimation** — From τ_actual vs τ_nominal

## L7: Applications ✅ Complete (3+ applications)
1. **Pharmaceutical Continuous Manufacturing** (FDA PAT)
   - PharmaRtdMetrics: spread ratio, FDA compliance check
   - Disturbance propagation time
   - Material traceability window
2. **Wastewater Treatment** (EPA LT2ESWTR)
   - WastewaterRtdMetrics: baffling factor, Morrill index
   - Effective CT computation
   - Pathogen log removal from RTD
3. **Polymerization Reactor RTD**
   - PolymerRtdMetrics: PDI contribution, gel risk
   - Monomer conversion distribution
4. **Food Processing** (Aseptic, Thermal Sterilization)
   - FoodProcessingRtdMetrics: F₀ value, 12D check
5. **Chemical Reactor Troubleshooting**
   - RtdDiagnosis: automated problem identification
   - Bypass fraction estimation

## L8: Advanced Methods ✅ Partial (2 topics)
1. **Monte Carlo RTD Ensemble** — Stochastic perturbation of RTD
2. **Time-Varying RTD** — Startup/shutdown/grade transitions
3. Axial dispersion eigenfunction expansion (documented, partially implemented)
4. Wiener filter deconvolution (implemented)

## L9: Research Frontiers ✅ Partial (documented)
- Microreactor RTD — residence time in microchannels
- Nanoparticle RTD — Brownian motion effects
- Non-Fickian RTD — anomalous diffusion in complex fluids
- Machine-learned RTD — neural network prediction
- Quantum tracer — single-particle RTD measurement
