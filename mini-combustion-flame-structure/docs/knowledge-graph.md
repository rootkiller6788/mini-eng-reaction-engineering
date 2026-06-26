# Knowledge Graph — mini-combustion-flame-structure

## L1: Definitions (Complete)

| Term | C Definition | Location |
|------|-------------|----------|
| Flame Regime | `FlameRegime` enum (8 values) | `include/flame_types.h` |
| Fuel Type | `FuelType` enum (14 values) | `include/flame_types.h` |
| Oxidizer Type | `OxidizerType` enum (5 values) | `include/flame_types.h` |
| Flame Zone | `FlameZone` enum (5 values) | `include/flame_types.h` |
| Product Species | `ProductSpecies` enum (11 values) | `include/flame_types.h` |
| Turbulent Regime | `TurbulentRegime` enum (6 values) | `include/flame_types.h` |
| Fuel Properties | `FuelProperties` struct | `include/flame_types.h` + `src/flame_types.c` |
| Oxidizer Properties | `OxidizerProperties` struct | `include/flame_types.h` + `src/flame_types.c` |
| Equivalence Ratio | `flame_equivalence_ratio()` | `include/flame_types.h` + `src/flame_types.c` |

## L2: Core Concepts (Complete)

| Concept | Implementation | File |
|---------|---------------|------|
| Laminar Flame State | `LaminarFlameState` struct + `flame_compute_laminar_state()` | `include/flame_types.h`, `src/flame_types.c` |
| Mixture Fraction (Bilger) | `MixtureFraction` struct + `flame_stoich_mixture_fraction()` | `include/flame_types.h`, `src/flame_types.c` |
| Burke-Schumann Flame | `BurkeSchumannFlame` struct + `flame_burke_schumann_solve()` | `include/flame_types.h`, `src/flame_structure.c` |
| Premixed Flame Structure | `flame_temperature_premixed_1d()`, `flame_heat_release_profile()` | `include/flame_structure.h`, `src/flame_structure.c` |
| Thermal Theory (Mallard-Le Chatelier) | `flame_speed_mallard_le_chatelier()` | `include/flame_speed.h`, `src/flame_speed.c` |
| ZFK Asymptotic Theory | `flame_speed_zeldovich_fk()` | `include/flame_speed.h`, `src/flame_speed.c` |
| Thermal NOx (Zeldovich) | `flame_nox_thermal_rate()` | `include/flame_emissions.h`, `src/flame_emissions.c` |
| Prompt NOx (Fenimore) | `flame_nox_prompt_rate()` | `include/flame_emissions.h`, `src/flame_emissions.c` |
| Borghi Regime Diagram | `flame_borghi_regime()`, `TurbulentRegime` enum | `include/flame_turbulent.h`, `src/flame_turbulent.c` |

## L3: Engineering Quantities (Complete)

| Quantity | Function/Struct | Typical Range |
|----------|----------------|---------------|
| Laminar Burning Velocity | `flame_speed_metghalchi_keck()` | 30-315 cm/s |
| Flame Thickness | `flame_thickness_thermal()` | 0.1-1.0 mm |
| Adiabatic Flame Temperature | `flame_adiabatic_temperature()` | 1800-2600 K |
| Zeldovich Number | `flame_zeldovich_number()` | 5-15 |
| Lewis Number | `flame_lewis_number()` | 0.3-2.0 |
| Mass Burning Flux | `LaminarFlameState.mass_burning_flux` | 0.3-5.0 kg/(m2*s) |
| Emission Indices | `EmissionIndices` struct + `flame_compute_emissions()` | 0-50 g/kg_fuel |

## L4: Conservation Laws (Complete)

| Law | Implementation | Verification |
|-----|---------------|-------------|
| Mass Conservation (Stoichiometry) | `flame_stoichiometric_coefficients()` | `test_flame_types.c` |
| Energy Conservation (Enthalpy) | `flame_adiabatic_temperature()`, `flame_tad_iterative()` | `test_flame_types.c`, `test_flame_structure.c` |
| Ideal Gas Law | `flame_ideal_gas_density()` | `test_flame_types.c` |
| Water-Gas Shift Equilibrium | `flame_water_gas_shift_Kp()` | `test_flame_types.c` |
| NASA Polynomial Enthalpy | `flame_nasa_enthalpy()` | `test_flame_types.c` |
| Atom Balance (Species) | `flame_product_species()` | `test_flame_structure.c` |

## L5: Engineering Methods (Complete)

| Method | Function | File |
|--------|---------|------|
| Metghalchi-Keck Correlation | `flame_speed_metghalchi_keck()` | `src/flame_speed.c` |
| Gulder Correlation | `flame_speed_gulder()` | `src/flame_speed.c` |
| Bunsen Cone Method | `flame_speed_bunsen_cone()` | `src/flame_speed.c` |
| Burke-Schumann Solution | `flame_burke_schumann_solve()` | `src/flame_structure.c` |
| 1D Temperature Profile | `flame_compute_temperature_profile()` | `src/flame_structure.c` |
| Newton-Raphson Tad | `flame_tad_iterative()` | `src/flame_structure.c` |
| Flame Stretch Correction | `flame_speed_stretched_nonlinear()` | `src/flame_speed.c` |

## L6: Canonical Problems (Complete)

| Problem | Example/Test | File |
|---------|-------------|------|
| Bunsen Burner Flame | `example_bunsen_flame.c` | `examples/` |
| Jet Diffusion Flame (Burke-Schumann) | `example_diffusion_flame.c` | `examples/` |
| Blow-off Velocity (Lewis-von Elbe) | `flame_blowoff_velocity_gradient()` | `src/flame_stability.c` |
| Flashback Analysis | `flame_flashback_velocity()` | `src/flame_stability.c` |
| Extinction Strain Rate | `flame_extinction_strain_rate()` | `src/flame_stability.c` |

## L7: Applications (Partial+: 4 applications)

| Application | Example/Function | Context |
|------------|-----------------|---------|
| Gas Turbine Combustor | `example_gas_turbine.c` | Boeing 787 GEnx / CFM LEAP |
| Automotive SI Engine | `example_emissions.c` | Toyota-like conditions |
| Emissions Analysis | `flame_compute_emissions()` | Cross-platform |
| Soot Formation | `flame_soot_yield()` | Diesel/methane |
| Bluff-Body Stabilization | `flame_blowoff_bluff_body()` | Zukoski-Marble (1956) |

## L8: Advanced Methods (Partial+: 6 topics)

| Topic | Implementation | File |
|-------|---------------|------|
| Borghi Diagram | `flame_borghi_regime()` | `src/flame_turbulent.c` |
| Kolmogorov Scales | `flame_kolmogorov_length()`, `flame_kolmogorov_time()` | `src/flame_turbulent.c` |
| Peters G-equation ST | `flame_st_peters()` | `src/flame_turbulent.c` |
| Zimont ST Model | `flame_st_zimont()` | `src/flame_turbulent.c` |
| Flame Surface Density | `flame_surface_density()` | `src/flame_turbulent.c` |
| Nonlinear Stretch | `flame_speed_stretched_nonlinear()` | `src/flame_speed.c` |

## L9: Research Frontiers (Partial: documented)

| Topic | Status | Reference |
|-------|--------|-----------|
| Detonation (PDE/RDE) | `FLAME_REGIME_DETONATION` enum | Lee (2008) |
| Mild Combustion | `FLAME_REGIME_MILD_COMBUSTION` | Cavaliere (2004) |
| Microgravity Flames | Documented in docs/ | NASA microgravity program |
| Plasma-Assisted Combustion | Documented in docs/ | Starikovskii (2015) |

