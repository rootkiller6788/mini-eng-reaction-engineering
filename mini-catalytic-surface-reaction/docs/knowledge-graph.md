# Knowledge Graph — Catalytic Surface Reaction

## L1: Definitions
- Surface active site, site density
- Surface coverage θ ∈ [0,1]
- Turnover frequency TOF (s⁻¹)
- Sticking coefficient S(θ)
- Adsorption types: physisorption, chemisorption, dissociative, molecular
- Catalyst: active phase, support, dispersion
- Elementary step: adsorption, desorption, surface reaction, Eley-Rideal

## L2: Core Concepts
- Langmuir-Hinshelwood mechanism (both reactants adsorbed)
- Eley-Rideal mechanism (gas + adsorbed)
- Mars-van Krevelen redox mechanism
- Rate-determining step (RDS)
- Most Abundant Surface Intermediate (MASI)
- Sabatier principle (volcano plot)
- Competitive vs non-competitive adsorption
- Monolayer vs multilayer adsorption (BET)
- Structure sensitivity

## L3: Engineering Quantities
- Site density: ~10¹⁹ sites/m² (metal surfaces)
- TOF: 10⁻² to 10² s⁻¹ (thermal catalysis)
- BET surface area: 1-1000 m²/g
- Metal dispersion: 0.01-1.0
- Space velocity: 10³-10⁵ h⁻¹
- Activation energy on surfaces: 20-200 kJ/mol
- Adsorption enthalpy: -20 to -200 kJ/mol
- Thiele modulus: 0.1-50
- Effectiveness factor: 0.01-1.0

## L4: Conservation Laws
- Site balance: θ_* + Σθ_i = 1
- Surface mass balance: dθ_i/dt = Σ ν_ij · r_j
- Arrhenius law: k = A·exp(-Ea/RT)
- Polanyi-Wigner: r_des = A·θ^n·exp(-E_des/RT)
- Hertz-Knudsen impingement: Z = P/√(2πmkT)
- Vant Hoff: d(ln K)/dT = ΔH/(RT²)
- Langmuir adsorption equilibrium: θ = K·P/(1+K·P)
- Ergun equation for packed bed pressure drop

## L5: Engineering Methods
- Langmuir isotherm linear fitting (P/V vs P)
- BET linear fitting (0.05 < P/P₀ < 0.35)
- Redhead TPD analysis (E_des from T_peak)
- Leading edge analysis for TPD
- Campbell degree of rate control
- MASI approximation
- Hougen-Watson rate expressions
- Thiele modulus and effectiveness factor
- Microkinetic steady-state solving
- Chemisorption for metal dispersion

## L6: Engineering Problems
- Haber-Bosch NH₃ synthesis (N₂ dissociation RDS)
- Three-way catalytic converter (CO/HC/NOx)
- CO oxidation on Pt
- TPD characterization of binding energies
- Catalytic reactor design (PBR sizing)

## L7: Applications
- Industrial ammonia production (Haber-Bosch, 150-300 bar, 400-500°C)
- Automotive emissions control (TWC, λ=1.0 window)
- Catalyst characterization by TPD/TPR
- Fuel cell catalysts
- Catalytic cracking (FCC)
- Selective oxidation (MvK mechanism)

## L8: Advanced Methods
- Coverage-dependent activation energies (lateral interactions)
- Microkinetic modeling with transition state theory
- Monte Carlo surface kinetics (kinetic Monte Carlo)
- Sabatier volcano analysis
- DFT-based catalyst screening
- Kinetic isotope effect

## L9: Research Frontiers
- Single-atom catalysis
- Size-dependent catalysis (Tolman effect)
- Operando spectroscopy
- Plasmon-enhanced catalysis
- Machine learning for catalyst discovery
