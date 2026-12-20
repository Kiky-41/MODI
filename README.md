# MODI

**A Discretized Transportation-Based Methods Reformulation for Solving Quadratic Economic Dispatch Using Incremental Block Decomposition and MODI Optimization**

Jangkung Raharjo · Rifki Rahman Nur Ikhsan · Ardiansyah Ramadhan

*An International Journal of Optimization and Control: Theories & Applications (IJOCTA), accepted, 2026*

No DOI assigned yet.

VAM-MODI and NWC-MODI as transportation-based economic-dispatch solvers, benchmarked against PSO, ABC, GWO, ACO, BA and continuous QP references on 42-unit and 110-unit systems.

## Abstract

This study evaluates two transportation-based economic-dispatch solvers, VAM-MODI and NWC-MODI, against five metaheuristics on a 42-unit, 24-hour Java–Madura–Bali system. Dispatch is sequential by hour; a joint ramp-coupled QP is an additional comparator. Because MODI is exact only for the discretized transportation LP, convex QP supplies the continuous reference. Thirty paired runs give an overall Friedman difference (χ²(6) = 171.9, p < 0.001); VAM-MODI and NWC-MODI are equivalent in cost at a 0.001% margin and approximately 0.0005% above the sequential QP, while metaheuristic gaps are 0.44%–2.80%. With deterministic lexicographic tie-breaking, VAM-MODI is faster here. A separate 110-unit dataset with a 109-active-unit fixed-schedule case explicitly codes Unit 51 off throughout; both transportation solvers are 0.0031% above its QP. An all-available 15,000-MW sensitivity additionally reconstructs all 110 source units. Solver agreement and small residuals are numerical validation, not a formal optimality certificate. Direct QP is substantially faster, and the observed sequential/joint agreement is specific to these scenarios.

## Proposed method

Dispatch is sequential by hour: each hour is solved, the schedule is frozen, and the frozen result sets the next hour's effective ramp bounds. Each generator's feasible incremental range is split into uniform blocks; block secant slopes form the transportation cost matrix. VAM or NWC builds the initial basic feasible solution and MODI resolves it. Metaheuristics use the same feasibility repair, the same load profile within a paired run, and reproducible RNG streams (population 40, 150 iterations).

### Objective and constraints

$$F_i(P_i)=a_i+b_iP_i+c_iP_i^2,\qquad \frac{dF_i}{dP_i}=b_i+2c_iP_i$$

$$\min_{\{P_i(t)\}}\sum_{t=1}^{T}\sum_{i=1}^{N_G}F_i\left(P_i(t)\right)$$

$$\sum_{i=1}^{N_G}P_i(t)=P_d(t),\qquad P_i^{\min,\mathrm{eff}}(t)\le P_i(t)\le P_i^{\max,\mathrm{eff}}(t)$$

Ramp-coupled effective bounds, with the initial dispatch assumed mid-range:

$$P_i^{\min,\mathrm{eff}}(t)=\max\left(P_i^{\min},P_i(t-1)-RD_i\right),\qquad P_i^{\max,\mathrm{eff}}(t)=\min\left(P_i^{\max},P_i(t-1)+RU_i\right)$$

$$P_i(0)=\tfrac{1}{2}\left(P_i^{\min}+P_i^{\max}\right)$$

| Symbol | Meaning |
|---|---|
| $N_G$ | number of generators |
| $T$ | number of hours ($T=24$) |
| $P_i(t)$ | output of unit $i$ at hour $t$ (MW) |
| $P_d(t)$ | system demand at hour $t$ (MW) |
| $a_i,b_i,c_i$ | quadratic cost coefficients |
| $P_i^{\min},P_i^{\max}$ | static unit limits (MW) |
| $RU_i,RD_i$ | ramp-up and ramp-down limits (MW/h) |

### Transportation reformulation

Each effective interval is split into $K_i$ uniform blocks of width $w_{i,k}$, with secant slope $s_{i,k}$ and flow $x_{i,k,j}$ from block $(i,k)$ to demand column $j$:

$$s_{i,k}=\frac{F_i\left(P_{i,k}^{\mathrm{end}}\right)-F_i\left(P_{i,k}^{\mathrm{start}}\right)}{w_{i,k}},\qquad x_{i,k,j}\ge 0$$

$$\min_{x}\sum_{i=1}^{N_G}\sum_{k=1}^{K_i}\sum_{j=1}^{N_d}s_{i,k}x_{i,k,j}$$

$$\sum_{j=1}^{N_d}x_{i,k,j}=w_{i,k},\qquad \sum_{i,k}x_{i,k,j}=d_j$$

A dummy demand column absorbs unused incremental capacity, and the dispatch is recovered as

$$P_i(t)=P_i^{\min,\mathrm{eff}}(t)+\sum_{k=1}^{K_i}\sum_{j=1}^{N_d}x_{i,k,j}$$

Individual-block chord error, reported separately from the true-cost gap:

$$\Delta_{i,k}^{\mathrm{chord}}=\frac{c_iw_{i,k}^2}{4}$$

### Tie handling and merit-order limitation

- No demand-column objective perturbation is applied.
- An additive per-column term is constant over the feasible set and cannot change the optimizer or resolve ties.
- Tied entering and leaving cells use deterministic row-major lexicographic order: smallest row index, then smallest column index.
- Tied `(row,column)` candidates are sorted explicitly because MATLAB linear indexing is column-major.
- NWC and VAM differ only in initial BFS construction; both then use the shared MODI optimizer.
- Real demand-column cost is row-independent, `c_{r,j} = s_{i,k}`, so the LP is row-separable. The same discretized optimum is obtainable by filling incremental blocks in nondecreasing `s_{i,k}` merit order, with at most one partially used marginal block.
- Demand columns partition a scalar demand and do not change dispatch.
- MODI certifies only the discretized transportation LP, not the continuous quadratic optimum.
- Finite reduced-cost tolerance and near-degeneracy can produce tiny differences in recovered exact costs even when both routes target the same discretized optimum.
- The final rerun found practical cost equivalence, not exact numerical identity.

### Implementation note

Written for MATLAB R2026b and GNU Octave compatible code paths; no toolbox is required, since statistical distributions and tests are implemented in `ed_dist_*` and `ed_stat_*`. `cd matlab; self_check` runs an invented three-unit synthetic case and asserts power balance, box limits, and VAM/NWC cost agreement.

### Reported result

VAM-MODI is equivalent to NWC-MODI in cost at a 0.001% margin yet `14.7949 s` against `68.3054 s` per 24-hour day on the 42-unit case, and `1.5330 s` against `2.5110 s` on the fixed-schedule 109-active-unit case.

## Contents

```text
matlab/
  ed_run_horizon.m              shared hour-by-hour driver
  ed_build_blocks.m             incremental block construction
  ed_build_transport_vam.m      VAM transportation matrix
  ed_build_transport_nwc.m      NWC transportation matrix
  ed_vam_initial_bfs.m          VAM initial basis
  ed_nwc_initial_bfs.m          NWC initial basis
  ed_modi_*.m                   MODI optimizer and adjacency internals
  ed_method_*.m                 VAM/NWC-MODI, PSO, ABC, GWO, ACO, BA wrappers
  ed_stat_*.m                   Friedman, Nemenyi, Tukey, t, Wilcoxon, TOST, Holm, FDR
  ed_dist_*.m                   Normal, t, chi-square, F, studentized-range functions
  ed_export_analysis.m          table and workbook export
  ed_example_system.m           invented three-unit example
  run_synthetic_example.m       example driver
  self_check.m                  assert-based smoke test
```

## Data

Input data **not included**. Source-system matrices, the 110-unit CSV, and load/fixed-schedule inputs are not redistributed; supply your own.

| Input | Shape / columns |
|---|---|
| `unit_data` | `NG × 7`: `a`, `b`, `c`, `Pmin`, `Pmax`, `RampUp`, `RampDown` |
| `load_demand` | `NT × 1` demand vector in MW; main benchmark `24 × 1` |
| `commitMask` | logical `NG × NT` availability matrix; omitted means all committed |
| Full-110 case | exactly `110 × 7`, `Pd = 15000`, ramps disabled (`RampUp = RampDown = Pmax`) |

Validation expects finite numeric values, `Pmin ≥ 0`, `Pmax ≥ Pmin`, non-negative ramps, a common currency convention, and `c > 0` for the convex QP reference. Common options: `genBlockMW_default`, `genBlockMW_fine`, `demandBlockMW`, `modiTol`, `maxModiIter`, `EPS_BFS`, `stallLimit`, `objRelTol`, `initialP0`.

Solver entry points and result fields:

```matlab
R = ed_method_vam_modi(unit_data, load_demand, opts, commitMask);
R = ed_method_nwc_modi(unit_data, load_demand, opts, commitMask);
```

| Field | Meaning |
|---|---|
| `P_result` | `NG × NT` dispatch |
| `CostByUnit` | unit/period quadratic costs |
| `Cost_total` | total cost per period |
| `lambda_arr` | estimated marginal cost per period |
| `status_text` | normal or ramp-relaxed status |
| `hour1_history` | first-period convergence trace |
| `total_func_evals` | MODI pivot count for transportation methods |
| `runtime_sec` | solver runtime |

## Results

### 42-unit JAMALI, 30 paired runs

Daily cost in IDR and runtime per 24-hour day:

| Quantity | VAM-MODI | NWC-MODI |
|---|---:|---:|
| Mean cost (IDR/day) | 38,100,019,683,662.7 | 38,100,016,759,039.1 |
| Runtime (s/day) | 14.7949 ± 1.6143 | 68.3054 ± 24.3319 |
| Mean MODI pivots | 0.0 | 51,897.5 |

VAM minus NWC cost difference was `2,924,623.6 IDR/day`, 95% CI `[1,634,176.5, 4,215,070.7]`, paired t-test `p = 6.98e-5`, Wilcoxon `p = 1.72e-6`, relative difference about `0.00000768%`; TOST declares equivalence at the 0.001% margin. Runtime difference was `−53.5105 s`, 95% CI `[−62.8759, −44.1452]`, `p = 1.72e-12`.

Friedman over seven methods: `χ²(6) = 171.87`, `p < 0.001`, Kendall's `W = 0.955`. Independent-groups ANOVA is reported as a contrast only, `F(6, 203) = 141.91`, `p < 0.001`.

| Rank | Method | Mean rank |
|---:|---|---:|
| 1 | NWC-MODI | 1.40 |
| 2 | VAM-MODI | 1.60 |
| 3 | ACO | 3.00 |
| 4 | ABC | 4.20 |
| 5 | PSO | 4.80 |
| 6 | BA | 6.37 |
| 7 | GWO | 6.63 |

Transportation solvers sit about `0.0005%` above the sequential QP; metaheuristic gaps span `0.44%–2.80%`.

### Block-width convergence

Gap of the transportation solution against the continuous QP:

| Fine block target (MW) | Gap vs QP (%) |
|---:|---:|
| 20 | 0.0054 |
| 10 | 0.0017 |
| 7.5 | 0.0010 |
| 5 | 0.00056 |
| 3.75 | 0.00027 |
| 2.5 | 0.00014 |
| 1.25 | 0.000031 |
| 0.5 | 0.0000048 |

Approximation error is reported separately as the largest individual chord error (`10,369,756 IDR`), the aggregate surrogate-minus-true cost at the transportation dispatch (`54,501,362 IDR/day`, `0.000143083%`), and the actual gap to the QP optimum (`211,090,304 IDR/day`, `0.000554179%`).

### 109-active-unit fixed schedule

Unit 51 is coded off throughout as a study assumption, not a source-established status; ramps are disabled because the source reports none.

| Quantity | VAM-MODI | NWC-MODI |
|---|---:|---:|
| Mean cost (USD/day) | 3,806,747.1656 | 3,806,747.0272 |
| Runtime (s/day) | 1.5330 | 2.5110 |
| Mean MODI pivots | 0.0 | 5,593.2 |

Cost difference `USD 0.1384/day`, 95% CI `[−0.0477, 0.3246]`, paired t-test `p = 0.139`, TOST equivalent at 0.001%. Both solvers are `0.0031%` above the QP reference. Friedman `χ²(6) = 176.22`, `p < 0.001`, `W = 0.979`.

### All-available 110 units, 15,000 MW

Single period; QP reference `USD 198,076.226385/h`.

| Method | Cost (USD/h) | Gap vs QP (%) |
|---|---:|---:|
| VAM-MODI | 198,086.806071 | 0.00534122 |
| NWC-MODI | 198,087.581177 | 0.00573254 |
| ABC | 200,536.3401 | 1.24 |
| ACO | 200,974.6062 | 1.46 |
| PSO | 203,055.1801 | 2.51 |
| GWO | 203,001.9780 | 2.49 |
| BA | 204,527.4368 | 3.26 |

### Statistical tests

Primary procedure is the Friedman repeated-measures test with Kendall's `W`, matched to the paired design. Supporting procedures: Nemenyi post-hoc, independent-groups ANOVA with `η²` and `ω²` (contrast only), Tukey HSD, paired `t` and Wilcoxon tests, Cohen's `d_z`, paired 95% confidence intervals, Holm and Benjamini–Hochberg corrections, TOST equivalence at predeclared margins of 0.5%, 0.1%, 0.05%, 0.01% and 0.001%, Shapiro–Wilk diagnostics, and lag-1 autocorrelation for the supplementary per-hour design. Primary experimental unit is one 24-hour trial (`n = 30`); the per-hour design (`n = 24`) is descriptive because hours are serially dependent.

### Result workbooks

Analysis writes `<tag>_descriptive.csv`, `_shapiro_wilk.csv`, `_anova_omnibus.csv`, `_anova_group_means.csv`, `_tukey_hsd.csv`, `_friedman_summary.csv`, `_friedman_mean_ranks.csv`, `_nemenyi.csv`, `_pairwise_detail.csv`, `_summary_metric_table.csv`, and `<tag>_full_report.xlsx`, where `<tag>` is `A_PerHour` or `B_MultiRun`. Workbook sheets: `Descriptive`, `ShapiroWilk`, `ANOVA_Omnibus`, `ANOVA_GroupMeans`, `TukeyHSD`, `Friedman_Summary`, `Friedman_MeanRanks`, `Nemenyi`, `Pairwise_Detail`, `Summary_Metric`.

Trial CSV columns are `method,trial,cost,runtime_sec,pivots`; full-110 raw columns are `method,run,seed,cost_usd_h,gap_usd_h_vs_qp,gap_pct_vs_qp,runtime_s`. These files are generated locally and are not versioned.

## Requirements

MATLAB R2026b (verified) or GNU Octave with no additional toolboxes. No Python or third-party package is needed.

```matlab
cd matlab
self_check                  % asserts power balance, bounds, VAM/NWC agreement
results = run_synthetic_example();
results.VAM_MODI.P_result
```

## Citation

```bibtex
@article{Raharjo_MODI_IJOCTA,
  title   = {A Discretized Transportation-Based Methods Reformulation for Solving Quadratic Economic Dispatch Using Incremental Block Decomposition and MODI Optimization},
  author  = {Raharjo, Jangkung and Ikhsan, Rifki Rahman Nur and Ramadhan, Ardiansyah},
  journal = {An International Journal of Optimization and Control: Theories \& Applications (IJOCTA)},
  year    = {2026},
  note    = {Accepted; volume, issue, pages, and DOI not yet assigned}
}
```

## License

[![CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](LICENSE)

Licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). **Attribution is required**: any use of this code, results, or figures, including in publications, must cite:

> Jangkung Raharjo; Rifki Rahman Nur Ikhsan; Ardiansyah Ramadhan (2026). A Discretized Transportation-Based Methods Reformulation for Solving Quadratic Economic Dispatch Using Incremental Block Decomposition and MODI Optimization. *An International Journal of Optimization and Control: Theories & Applications (IJOCTA)*, accepted. DOI not yet assigned.
