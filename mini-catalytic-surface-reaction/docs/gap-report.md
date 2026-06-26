# Gap Report — Catalytic Surface Reaction

## Identified Gaps

### L7: Applications (COMPLETE — no critical gaps)
- ✅ 3 applications implemented (Haber-Bosch, TWC, TPD)
- Additional applications documented but not implemented:
  - PEM fuel cell catalyst modeling
  - FCC catalytic cracking kinetics
  - Selective oxidation reactor design

### L8: Advanced Methods (3 missing)
1. **Kinetic Monte Carlo (kMC)** — Implemented rate equations use mean-field
   approximation. kMC would capture spatial correlations and fluctuations.
   Priority: Medium

2. **DFT-based catalyst screening** — Sabatier volcano uses phenomenological
   model. DFT would provide first-principles adsorption energies.
   Priority: Low (requires external DFT codes)

3. **Full lateral interaction matrix** — Currently parameterized as constants.
   DFT-derived ε_ij matrix would improve coverage-dependent Ea accuracy.
   Priority: Low

### L9: Research Frontiers (3 missing)
1. **Single-atom catalysis** — site isolation effects, different kinetics
2. **Operando spectroscopy** — coupling kinetics with in-situ spectroscopy
3. **Machine learning for catalyst discovery** — surrogate models for DFT

## Non-Gaps (Correctly Omitted)
- **External mass/heat transfer**: Covered by effectiveness factor and Weisz-Prater
- **Deactivation kinetics**: Beyond scope of clean-surface reaction engineering
- **Photocatalysis/Electrocatalysis**: Different physical mechanisms, separate modules
- **Homogeneous catalysis**: Different kinetics (no surface sites)

## Gap Priority

| Gap | Level | Priority | Effort | Impact |
|-----|-------|----------|--------|--------|
| kMC simulation | L8 | Medium | High | High |
| DFT screening | L8 | Low | Very High | Medium |
| Lateral interactions | L8 | Low | High | Medium |
| Single-atom catalysis | L9 | Low | Medium | Medium |
| Operando methods | L9 | Low | Low | Low |
