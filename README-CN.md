# 工程反应工程（Engineering Reaction Engineering）

**从零开始、零依赖的 C 语言实现**，涵盖化学反应工程的核心理论。每个模块对应反应器分析与设计的基础主题，将反应器设计方程、动力学模型和输运-反应耦合转化为可运行的 C 代码。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|--------|------|----------|
| [mini-reaction-rate-kinetics-arrhenius](mini-reaction-rate-kinetics-arrhenius/) | Arrhenius 定律、Eyring 过渡态理论、速率方程分析、参数拟合、热失控理论（Semenov、Frank-Kamenetskii） | MIT 10.37, Fogler 第3-5章 |
| [mini-ideal-reactor-cstr-pfr-batch](mini-ideal-reactor-cstr-pfr-batch/) | CSTR/PFR/间歇釜的摩尔衡算设计方程、能量衡算、多反应系统比较、转化率-选择性优化 | MIT 10.37, Stanford CME 330 |
| [mini-residence-time-distribution](mini-residence-time-distribution/) | 停留时间分布(RTD)理论、E(t)/F(t)曲线、示踪实验设计、分区模型、非理想反应器网络、解卷积 | MIT 10.542, Fogler 第13-18章 |
| [mini-catalytic-surface-reaction](mini-catalytic-surface-reaction/) | Langmuir-Hinshelwood 动力学、Eley-Rideal 机理、吸附等温线、微观动力学建模、表面覆盖率分析 | MIT 10.37, UC Berkeley CBE 142 |
| [mini-combustion-flame-structure](mini-combustion-flame-structure/) | 层流火焰速度、火焰区结构（温度/组分分布）、火焰稳定性（吹熄、回火）、湍流燃烧区域、排放物（NOx、CO、碳烟） | MIT 10.37, Princeton MAE 531 |
| [mini-scale-up-laboratory-to-production](mini-scale-up-laboratory-to-production/) | 无量纲群分析、中试装置设计方法学、反应区特征化、相似性准则、搅拌釜经验放大准则 | MIT 10.542, U. Michigan CBE 450 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`tests/`
- **理论到代码的映射** — 每个模块直接对应 Fogler、Levenspiel 等标准反应工程教材中的方程
- **实用求解器** — 反应器设计的 ODE 积分、能量衡算的非线性寻根、RTD 的矩分析

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-catalytic-surface-reaction
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-eng-reaction-engineering/
├── mini-reaction-rate-kinetics-arrhenius/  # Arrhenius 与 Eyring 动力学、热失控理论
├── mini-ideal-reactor-cstr-pfr-batch/      # CSTR、PFR、间歇釜反应器设计方程
├── mini-residence-time-distribution/       # 停留时间分布理论、示踪方法、非理想反应器模型
├── mini-catalytic-surface-reaction/        # Langmuir-Hinshelwood、Eley-Rideal、微观动力学
├── mini-combustion-flame-structure/        # 火焰速度、稳定性、湍流燃烧、排放物
└── mini-scale-up-laboratory-to-production/ # 无量纲群、中试装置、相似性分析
```

## 许可证

MIT
