# Course Alignment — Ideal Reactors (CSTR/PFR/Batch)

## Reference Curriculum Mapping

### MIT — 10.37 Chemical Kinetics and Reactor Design
| Chapter | Topic | This Module |
|---------|-------|-------------|
| Mole balances | General mole balance, design equations | `design_equation.h/c` — all reactor types |
| Conversion and reactor sizing | CSTR, PFR, Batch sizing | `ideal_reactor.h/c` — full implementation |
| Rate laws | Elementary, non-elementary, Arrhenius | `kinetics.h/c` — complete rate law framework |
| Isothermal reactor design | CSTR/PFR design, Levenspiel plot | `design_equation.h/c` — all design equations |
| Collection and analysis of rate data | Integral/differential methods | `arrhenius_fit_linear()` — regression |
| Multiple reactions | Series, parallel, selectivity | `reactor_comparison.h/c` — full treatment |
| Non-isothermal design | Energy balance, adiabatic, stability | `energy_balance.h/c` — CSTR/PFR energy |

### Stanford — CHEMENG 170 Chemical Reaction Engineering
| Topic | Coverage |
|-------|----------|
| Ideal reactor types | ✅ All three (CSTR, PFR, Batch) |
| Reactor design equations | ✅ Volume and conversion forms |
| Levenspiel plot analysis | ✅ `levenspiel_integrate_trapezoidal()` |
| RTD theory | ✅ Complete: CSTR, PFR, laminar, tanks-in-series, dispersion |
| Non-ideal flow diagnostics | ✅ Dead zone, bypass, recirculation |
| Segregation model | ✅ Zwietering bounds |

### Berkeley — CHM ENG 150A Transport and Reaction Engineering
| Topic | Coverage |
|-------|----------|
| Mole balances | ✅ General and steady-state forms |
| Rate laws | ✅ n-th order, Arrhenius |
| CSTR design | ✅ Explicit + iterative solutions |
| PFR design | ✅ Integration + RK4 |
| Batch design | ✅ Time and conversion forms |
| Energy balances | ✅ Adiabatic, non-adiabatic |
| Heat transfer in reactors | ✅ U calculation, stirred tank correlation |

### Caltech — ChE 101 Chemical Reaction Engineering
| Topic | Coverage |
|-------|----------|
| Reactor analysis | ✅ CSTR, PFR, Batch comparison |
| Multiple steady states | ✅ van Heerden analysis |
| RTD and mixing | ✅ Full RTD implementation |
| Reactor networks | ✅ Series, parallel, recycle |

### Cambridge — 4M12 Chemical Reaction Engineering
| Topic | Coverage |
|-------|----------|
| Design for single reactions | ✅ All orders (0, 1, 2, n) |
| Reactor comparison | ✅ Volume ratio, cost, productivity |
| Temperature effects | ✅ Arrhenius, adiabatic, non-isothermal |
| Safety (runaway) | ✅ Semenov, TMR_ad |

### Purdue — CHE 597 Chemical Reactor Analysis and Design
| Topic | Coverage |
|-------|----------|
| Reactor design fundamentals | ✅ CSTR, PFR, Batch |
| Non-isothermal reactor analysis | ✅ Stability, ignition/extinction |
| RTD analysis | ✅ Full RTD with diagnostics |
| Mass transfer effects | ✅ Mears, Weisz-Prater criteria |

### TU Munich — MW 0798 Thermodynamics/Reaction Kinetics
| Topic | Coverage |
|-------|----------|
| Reaction kinetics | ✅ Arrhenius, collision theory, TST |
| Ideal reactors | ✅ CSTR, PFR, Batch |
| Reactor safety | ✅ Semenov criterion, TMR_ad |

### ETH — 151-0103 Fluid Dynamics (Reactor aspects)
| Topic | Coverage |
|-------|----------|
| Residence time analysis | ✅ RTD theory and models |
| Axial dispersion | ✅ Dispersion model with Pe fitting |
| Tracer methods | ✅ RTD curve generation and analysis |

### Tsinghua — 工程热力学/反应工程
| Topic | Coverage |
|-------|----------|
| 反应器设计基础 | ✅ 全三种理想反应器 |
| 动力学 | ✅ 阿伦尼乌斯方程，碰撞理论 |
| 停留时间分布 | ✅ RTD完整实现 |
| 反应器热稳定性 | ✅ 稳态多重性分析 |

## Coverage Assessment
- **9/9** reference institutions covered
- All core topics present in at least one implementation
- Course-specific emphasis handled (e.g., MIT's multiple reactions, Purdue's transport effects)
