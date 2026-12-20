# MODI Economic Dispatch

MATLAB/Octave implementation accompanying:

> **A Discretized Transportation-Based Methods Reformulation for Solving Quadratic Economic Dispatch Using Incremental Block Decomposition and MODI Optimization**  
> Jangkung Raharjo; Rifki Rahman Nur Ikhsan; Ardiansyah Ramadhan  
> *IJOCTA, accepted*

Publication metadata remains intentionally limited to accepted status. No publication date, volume, issue, or DOI has been assigned here.

## Abstract

This study evaluates two transportation-based economic-dispatch solvers, VAM-MODI and NWC-MODI, against five metaheuristics on a 42-unit, 24-hour Java–Madura–Bali system. Dispatch is sequential by hour; a joint ramp-coupled QP is an additional comparator. Because MODI is exact only for the discretized transportation LP, convex QP supplies the continuous reference. Thirty paired runs give an overall Friedman difference (χ²(6) = 171.9, p < 0.001); VAM-MODI and NWC-MODI are equivalent in cost at a 0.001% margin and approximately 0.0005% above the sequential QP, while metaheuristic gaps are 0.44%–2.80%. With deterministic lexicographic tie-breaking, VAM-MODI is faster here. A separate 110-unit dataset with a 109-active-unit fixed-schedule case explicitly codes Unit 51 off throughout; both transportation solvers are 0.0031% above its QP. An all-available 15,000-MW sensitivity additionally reconstructs all 110 source units. Solver agreement and small residuals are numerical validation, not a formal optimality certificate. Direct QP is substantially faster, and observed sequential/joint agreement is specific to these scenarios.

## Repository scope

Code-only release. Repository includes generic solvers, statistical routines, export helpers, and invented synthetic example. It deliberately excludes:

- `ed_system_data*.m` and source-system inputs;
- real dispatch/load datasets;
- generated MAT/XLSX/CSV results;
- manuscripts, reviews, letters, figures, and archives.

Study numbers below document paper analyses. They are not bundled result files and cannot be regenerated without separately authorized source data.

## Quick start

MATLAB or GNU Octave:

```matlab
cd matlab
self_check
```

Or inspect synthetic run:

```matlab
results = run_synthetic_example();
results.VAM_MODI.P_result
```

Synthetic values are invented solely to exercise code. No Python environment or extra package is required.

## Input contract

Each solver accepts:

```matlab
R = ed_method_vam_modi(unit_data, load_demand, opts, commitMask);
R = ed_method_nwc_modi(unit_data, load_demand, opts, commitMask);
```

`unit_data` has one row per generator and seven columns:

| Col. | Symbol | Meaning |
|---:|---|---|
| 1 | `a` | Fixed/no-load cost coefficient |
| 2 | `b` | Linear cost coefficient |
| 3 | `c` | Quadratic cost coefficient |
| 4 | `Pmin` | Minimum output (MW) |
| 5 | `Pmax` | Maximum output (MW) |
| 6 | `RampUp` | Per-period ramp-up limit (MW) |
| 7 | `RampDown` | Per-period ramp-down limit (MW) |

`load_demand` is an `NT × 1` demand vector. Optional `commitMask` is logical `NG × NT`; omitted means every unit is committed in every period. Uncommitted units remain at zero and incur no fixed cost. Common options include `genBlockMW_default`, `genBlockMW_fine`, `demandBlockMW`, `modiTol`, `maxModiIter`, `EPS_BFS`, `stallLimit`, `objRelTol`, and `initialP0`.

Main result fields:

| Field | Meaning |
|---|---|
| `P_result` | `NG × NT` dispatch |
| `CostByUnit` | Unit/period quadratic costs |
| `Cost_total` | Total cost per period |
| `lambda_arr` | Estimated marginal cost per period |
| `status_text` | Normal or ramp-relaxed status |
| `hour1_history` | First-period convergence trace |
| `total_func_evals` | MODI pivot count for transportation methods |
| `runtime_sec` | Solver runtime |

## Formulation

For generator `i` and period `t`, quadratic cost is

```text
F_i(P_i) = a_i + b_i P_i + c_i P_i².
```

Hourly economic dispatch minimizes

```text
Σ_i F_i(P_i(t))
```

subject to

```text
Σ_i P_i(t) = P_d(t)
Pmin_i,eff(t) ≤ P_i(t) ≤ Pmax_i,eff(t)
```

with sequential ramp bounds

```text
Pmin_i,eff(t) = max(Pmin_i, P_i(t−1) − RD_i)
Pmax_i,eff(t) = min(Pmax_i, P_i(t−1) + RU_i).
```

If ramp-limited bounds cannot cover demand, shared driver relaxes that period to nameplate bounds and records `Ramp relaxed`.

Each feasible incremental range is split into blocks `k` of width `w_i,k`. Block secant slope is

```text
s_i,k = [F_i(P_i,k,end) − F_i(P_i,k,start)] / w_i,k.
```

Transportation LP allocates block flow `x_i,k,j` to demand blocks `j`, minimizes `Σ_i,k,j s_i,k x_i,k,j`, fills each real demand block, and sends unused supply to dummy demand. Dispatch recovers as effective minimum plus real-column allocations.

### Tie handling and merit-order limitation

- No demand-column perturbation is applied.
- Additive per-column perturbation cannot change optimizer or resolve ties because each demand-column total is fixed; its objective contribution is constant over feasible set.
- Tied entering and leaving cells use deterministic row-major lexicographic order: smallest row index, then smallest column index.
- Code explicitly sorts tied `(row,column)` candidates because MATLAB linear indexing is column-major.
- NWC and VAM differ only in initial BFS construction; both then use shared MODI optimizer.
- Real demand-column cost is row-independent: `c_{r,j}=s_{i,k}`.
- Therefore LP is row-separable. Same discretized optimum can be obtained directly by filling incremental supply blocks in nondecreasing `s_{i,k}` merit order, with at most one partially used marginal block.
- Demand columns only partition scalar demand; they do not change dispatch.
- MODI is retained to compare established VAM/NWC initialization routes, not because MODI is necessary for this convex separable case.
- MODI certifies only discretized transportation LP. It does not certify continuous quadratic ED optimum.
- Finite reduced-cost tolerance and near-degeneracy can produce tiny differences in recovered exact quadratic costs even when both routes target same discretized optimum.
- Round 3 rerun found practical cost equivalence, not exact numerical identity.

Evidence:

- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/ed_assemble_transport.m:1-9`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/ed_modi_optimize.m:95-107`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/LaTeX_source/manuscript_ijocta.tex:306-308`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/ROUND3_COMPUTATIONAL_AUDIT.md:5-19,61-63`

## Expected input columns

Unit-data matrix: seven numeric columns, no header required:

```text
[a, b, c, Pmin, Pmax, RampUp, RampDown]
```

Meaning:

1. `a` — fixed/no-load cost coefficient
2. `b` — linear cost coefficient
3. `c` — quadratic cost coefficient
4. `Pmin` — minimum generation, MW
5. `Pmax` — maximum generation, MW
6. `RampUp` — per-period ramp-up limit (MW)
7. `RampDown` — per-period ramp-down limit (MW)

Cost convention:

```text
F(P) = a + b*P + c*P^2
```

Other inputs:

- `load_demand`: hourly MW load vector; main benchmark uses `24x1`.
- `commitMask`: logical units-by-hours availability matrix for fixed-schedule benchmark.
- Full-110 CSV must be exactly `110x7`.
- Full-110 single-period run uses all 110 units, `Pd = 15000`, no ramps; code sets columns 6 and 7 equal to `Pmax`.
- Fixed-schedule source lacks ramp rates; implementation likewise sets `RampUp = RampDown = Pmax`, effectively disabling ramps.
- Full-110 CSV contains raw numeric rows without header.

Evidence:

- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/ed_system_data.m:1-10`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/ed_system_data_110unit.m:23-41`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/run_full110_table31_r2.m:10-20`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/data/unit_data_110_r2.csv`

## Benchmark scenarios

1. **JAMALI sequential**
   - 42 units, 24 hours.
   - Seven methods: VAM-MODI, NWC-MODI, PSO, ABC, GWO, ACO, BA.
   - Hourly continuous QP reference.
   - Unit limits and source ramp rates.
   - All units available.
   - Sequential hourly dispatch; previous dispatch sets next effective bounds.
   - Thirty paired trials.
   - Multiplicative Gaussian load perturbation: 1% standard deviation, clipped to ±3 standard deviations.

2. **JAMALI joint QP**
   - Same 42-unit, 24-hour problem.
   - All hourly dispatch vectors optimized simultaneously.
   - Includes all inter-hour ramp constraints.
   - Comparator only; observed agreement with sequential QP is scenario-specific.

3. **Orero–Irving fixed schedule**
   - 110 source-unit dataset, Unit 51 explicitly off throughout.
   - 109 active/dispatchable units.
   - Published commitment schedule treated as fixed input, not optimized.
   - 24 sequential hourly solves.
   - No published ramp data; ramps disabled.
   - Thirty paired trials.

4. **Orero–Irving all available**
   - All 110 source units active.
   - Single period at 15,000 MW.
   - Seven methods plus continuous QP.
   - Thirty runs.

5. **Published full-110 comparator**
   - Context only.
   - Non-identical external conventions and constraints.
   - Not like-for-like evidence.

6. **Sensitivity scenarios**
   - Transportation block-size multiplier.
   - Load level.
   - Load-perturbation magnitude: 0.5%, 1%, 2%, 3%, 5%; pilot uses two trials per level.
   - Population size: 20, 30, 40, 60, 80.
   - Iteration budget: 50, 100, 150, 225, 300.
   - Initial dispatch: midpoint, bounded 25% economic-order tilt, reverse tilt.

## Experimental designs

- **Design A — `A_PerHour`**
  - `n=24` hourly observations.
  - Supplementary/descriptive only.
  - Hours are serially dependent through daily load profile and ramp limits; inferential `p`-values considered anti-conservative.

- **Design B — `B_MultiRun`**
  - Primary design.
  - `n=30` independent runs per method.
  - Each run contributes one total daily cost.
  - Methods share identical perturbed load profile within run.
  - Pairing by run index supports paired `t`, Wilcoxon, Friedman, and TOST.

## Statistical tests

Primary and supporting battery:

- Shapiro–Wilk normality test on each method sample.
- Friedman test: primary omnibus test for paired blocked design.
- Kendall’s W: Friedman concordance effect size.
- Nemenyi matched post-hoc test.
- Independent-groups one-way ANOVA: contrast only, not primary.
- ANOVA effect sizes: η², ω².
- Tukey HSD: independent-groups contrast.
- Paired t-tests for all pairwise contrasts.
- Wilcoxon signed-rank tests for all pairwise contrasts.
- Cohen’s dz: paired effect size.
- 95% paired mean-difference CI.
- Holm step-down and Benjamini–Hochberg FDR corrections.
- TOST equivalence tests for selected contrasts.
- Paired confidence intervals.
- Significance level: α=0.05.
- Headline VAM-MODI/NWC-MODI cost equivalence margin: 0.001%.
- Cost-equivalence sensitivity margins: 0.5%, 0.1%, 0.05%, 0.01%, 0.001%.

Evidence:

- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/LaTeX_source/manuscript_ijocta.tex:906-919`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/ed_export_analysis.m:15-103`

## Analysis output table/file names

Per `A_PerHour` or `B_MultiRun` tag:

```text
<tag>_descriptive.csv
<tag>_shapiro_wilk.csv
<tag>_anova_omnibus.csv
<tag>_anova_group_means.csv
<tag>_tukey_hsd.csv
<tag>_friedman_summary.csv
<tag>_friedman_mean_ranks.csv
<tag>_nemenyi.csv
<tag>_pairwise_detail.csv
<tag>_summary_metric_table.csv
<tag>_full_report.xlsx
```

Workbook sheet names:

```text
Descriptive
ShapiroWilk
ANOVA_Omnibus
ANOVA_GroupMeans
TukeyHSD
Friedman_Summary
Friedman_MeanRanks
Nemenyi
Pairwise_Detail
Summary_Metric
```

Round 3 audit outputs:

```text
round3_main42.mat
main42_trials.csv
main42_summary.csv
round3_fixed110.mat
fixed110_trials.csv
fixed110_summary.csv
round3_reference_validation.mat
reference_summary.csv
round3_statistical_summary.json
Sensitivity_BlockSize.xlsx
full110_table31_raw.csv
full110_table31_dispatch.csv
full110_table31_summary.csv
full110_table31_results.mat
```

Trial CSV columns:

```text
method,trial,cost,runtime_sec,pivots
```

Full-110 raw columns:

```text
method,run,seed,cost_usd_h,gap_usd_h_vs_qp,gap_pct_vs_qp,runtime_s
```

Full-110 summary columns:

```text
method,best,worst,median,mean,sd,mean_gap_usd_h_vs_qp,mean_gap_pct_vs_qp
```

Sensitivity workbook sheets:

```text
BlockSize_Sensitivity
LoadLevel_Sensitivity
Perturbation_Sensitivity
HyperparamBudget_Sensitivity
```

Evidence:

- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/ed_export_analysis.m`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/export_round3_trials.m`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/computational_rerun/full110_v14/run_full110_table31_r2.m`
- `/Users/workk/Documents/[FMK]/Research Things/[Accepted]/MODI (IJOCTA)/Round 3/README_ROUND3.md`