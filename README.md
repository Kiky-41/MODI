# MODI

**A Discretized Transportation-Based Methods Reformulation for Solving Quadratic Economic Dispatch Using Incremental Block Decomposition and MODI Optimization**

Jangkung Raharjo · Rifki Rahman Nur Ikhsan · Ardiansyah Ramadhan

*An International Journal of Optimization and Control: Theories & Applications (IJOCTA), accepted, 2026*

No DOI assigned yet.

VAM-MODI and NWC-MODI as transportation-based economic-dispatch solvers, benchmarked against PSO, ABC, GWO, ACO, BA and continuous QP references on 42-unit and 110-unit systems.

## Abstract

This study evaluates two transportation-based economic-dispatch solvers, VAM-MODI and NWC-MODI, against five metaheuristics on a 42-unit, 24-hour Java–Madura–Bali system. Dispatch is sequential by hour; a joint ramp-coupled QP is an additional comparator. Because MODI is exact only for the discretized transportation LP, convex QP supplies the continuous reference. Thirty paired runs give an overall Friedman difference (χ²(6) = 171.9, p < 0.001); VAM-MODI and NWC-MODI are equivalent in cost at a 0.001% margin and approximately 0.0005% above the sequential QP, while metaheuristic gaps are 0.44%–2.80%. With deterministic lexicographic tie-breaking, VAM-MODI is faster here. A separate 110-unit dataset with a 109-active-unit fixed-schedule case explicitly codes Unit 51 off throughout; both transportation solvers are 0.0031% above its QP. An all-available 15,000-MW sensitivity additionally reconstructs all 110 source units. Solver agreement and small residuals are numerical validation, not a formal optimality certificate. Direct QP is substantially faster, and the observed sequential/joint agreement is specific to these scenarios.

## Proposed method

Dispatch is sequential by hour: each hour is solved, the schedule is frozen, and the frozen result sets the next hour's effective ramp bounds. Each generator's feasible incremental range is split into uniform blocks; block secant slopes form the transportation cost matrix. VAM or NWC builds the initial basic feasible solution and MODI resolves it. The five metaheuristics instead evolve the continuous dispatch vector directly, under the same feasibility repair, the same load profile within a paired run, and reproducible RNG streams.

### Objective and constraints

$$F_i(P_i)=a_i+b_iP_i+c_iP_i^2,\qquad \frac{dF_i}{dP_i}=b_i+2c_iP_i$$

$$\min_{\{P_i(t)\}}\sum_{t=1}^{T}\sum_{i=1}^{N_G}F_i\left(P_i(t)\right)$$

$$\sum_{i=1}^{N_G}P_i(t)=P_d(t),\qquad P_i^{\min,\mathrm{eff}}(t)\le P_i(t)\le P_i^{\max,\mathrm{eff}}(t)$$

$$P_i^{\min,\mathrm{eff}}(t)=\max\left(P_i^{\min},P_i(t-1)-RD_i\right),\qquad P_i^{\max,\mathrm{eff}}(t)=\min\left(P_i^{\max},P_i(t-1)+RU_i\right)$$

$$P_i(0)=\tfrac{1}{2}\left(P_i^{\min}+P_i^{\max}\right)$$

Two quadratic programs are reported: the sequential hourly QP, in which each hour is solved and frozen before the next hour's ramp box is built, and the joint 24-hour QP, which optimizes all $p_1,\dots,p_{24}$ simultaneously with inter-hour ramps (1,008 variables, 24 balance equalities for the 42-unit case).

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

Each effective interval is split into $K_i$ uniform blocks of width $w_{i,k}$, with secant slope $s_{i,k}$ and flow $x_{i,k,j}$ from block $(i,k)$ to demand column $j$, and $R=\sum_i K_i$ supply rows:

$$s_{i,k}=\frac{F_i\left(P_{i,k}^{\mathrm{end}}\right)-F_i\left(P_{i,k}^{\mathrm{start}}\right)}{w_{i,k}},\qquad x_{i,k,j}\ge 0$$

$$\min_{x}\sum_{i=1}^{N_G}\sum_{k=1}^{K_i}\sum_{j=1}^{N_d}s_{i,k}x_{i,k,j}$$

$$\sum_{j=1}^{N_d}x_{i,k,j}=w_{i,k},\qquad \sum_{i,k}x_{i,k,j}=d_j$$

A dummy demand column absorbs unused incremental capacity, the basis satisfies $|B|=R+N_d-1$, and the dispatch is recovered as

$$P_i(t)=P_i^{\min,\mathrm{eff}}(t)+\sum_{k=1}^{K_i}\sum_{j=1}^{N_d}x_{i,k,j}$$

Chords overestimate the convex quadratic, so the LP optimum is an upper bound in cost on the true quadratic. Three distinct error quantities are reported: the largest individual chord error $c_iw_{i,k}^2/4$, the aggregate surrogate-minus-true cost at the transportation dispatch, and the actual gap between that dispatch's true cost and the continuous-QP optimum.

### Initial basis: NWC and VAM

Both rules build a basic feasible solution with exactly $R+J-1$ basic cells; a basis-augmentation safeguard tops up zero-valued basic cells if a rule exhausts a row and a column at once. North-West Corner ignores cost and allocates greedily from the top-left corner:

$$x_{r,j}=\min\left(\sigma_r,\delta_j\right),\qquad \sigma_r\leftarrow\sigma_r-x_{r,j},\quad \delta_j\leftarrow\delta_j-x_{r,j}$$

VAM instead scores each surviving row and column by the penalty of passing over its cheapest cell,

$$\pi_r=\begin{cases}c_r^{(2)}-c_r^{(1)}, & |\mathcal{J}|\ge2,\\ c_r^{(1)}, & |\mathcal{J}|=1,\end{cases}$$

with the column penalty $\pi_j$ defined symmetrically, and then allocates at the row or column carrying the largest penalty:

$$(r^\star,j^\star)=\begin{cases}(r^\dagger,j^\dagger), & \pi_{r^\dagger}\ge\pi_{j^\ddagger},\\ (r^\ddagger,j^\ddagger), & \text{otherwise,}\end{cases}$$

where $r^\dagger=\arg\max_r\pi_r$ and $j^\ddagger=\arg\max_j\pi_j$, ties settled by lowest index. The allocation amount then follows the NWC rule.

Worked generic instance, $R=J=3$ (not the ED case). Cost matrix in IDR/MWh, supplies and demands in MW:

| | $j=1$ | $j=2$ | $j=3$ | $\sigma_r$ |
|---|---:|---:|---:|---:|
| $r=1$ | 10 | 2 | 8 | 30 |
| $r=2$ | 7 | 5 | 3 | 40 |
| $r=3$ | 6 | 9 | 4 | 50 |
| $\delta_j$ | 20 | 60 | 40 | 120 |

North-West Corner trace:

| Step | Cell | $x_{r,j}$ | $\sigma_r$ left | $\delta_j$ left | Next |
|---:|---|---:|---:|---:|---|
| 1 | (1,1) | 20 | 10 | 0 | $\delta_1=0\Rightarrow j\to2$ |
| 2 | (1,2) | 10 | 0 | 50 | $\sigma_1=0\Rightarrow r\to2$ |
| 3 | (2,2) | 40 | 0 | 10 | $\sigma_2=0\Rightarrow r\to3$ |
| 4 | (3,2) | 10 | 40 | 0 | $\delta_2=0\Rightarrow j\to3$ |
| 5 | (3,3) | 40 | 0 | 0 | done |

VAM trace ($r^\dagger$ and $j^\ddagger$ are the argmax penalties, "picks" is the branch of the selection rule):

| Step | Row penalty | Column penalty | Picks | Cell | $x$ |
|---:|---|---|---|---|---:|
| 1 | (1, 6) | (2, 3) | row | (1,2) | 30 |
| 2 | (2, 2) | (2, 4) | column | (2,2) | 30 |
| 3 | (2, 4) | (1, 1) | row | (2,3) | 10 |
| 4 | (3, 2) | (1, 6) | column | (3,1) | 20 |
| 5 | — | — | only (3,3) left | (3,3) | 30 |

Outcome after MODI:

| Start | Initial cost | MODI pivots | Final cost | Basic cells at optimum |
|---|---:|---:|---:|---|
| NWC | 670 | 2 | 480 | (1,2), (2,2), (2,3), (3,1), (3,3) |
| VAM | 480 | 0 | 480 | same |

LP optimum confirmed independently: cost 480 with optimal potentials $u=(0,3,4)$ and $v=(2,2,0)$. The example shows why the two routes can be cost-equivalent yet differ in pivots: NWC starts 190 units of cost away and needs two pivots, while VAM starts optimal and needs none.

### MODI optimization

For a basis, potentials $u_{i,k}$ and $v_j$ satisfy $u_{i,k}+v_j=s_{i,k}$ on basic cells, obtained by breadth-first traversal of the basis spanning tree. Reduced costs are

$$\bar c_{i,k,j}=s_{i,k}-u_{i,k}-v_j$$

and optimality is declared when all reduced costs are $\ge -10^{-6}$. Otherwise the entering cell and pivot quantity are

$$(r^{\mathrm{in}},j^{\mathrm{in}})=\arg\min_{(r,j)\ \mathrm{non\text{-}basic}}\bar c_{r,j},\qquad \theta=\min_{(r,j)\in\mathcal{M}}x_{r,j}$$

where $\mathcal{M}$ is the set of minus-labelled cells on the unique cycle formed by adjoining the entering edge to the basis tree; $+$-cells grow by $\theta$, $-$-cells shrink by $\theta$, and the entering cell replaces the leaving cell. Stopping rules: reduced-cost tolerance $10^{-6}$, 150 tolerated degenerate pivots, a 150-pivot objective stall below relative $10^{-7}$, and an iteration cap. VAM-MODI and NWC-MODI differ only in the initial BFS.

### Tie handling and merit-order limitation

- No demand-column objective perturbation is applied: an additive per-column term is constant over the feasible set and cannot change the optimizer or resolve ties.
- Tied entering and leaving cells use deterministic row-major lexicographic order, smallest row index then smallest column index, sorted explicitly because MATLAB linear indexing is column-major.
- Real demand-column cost is row-independent, $c_{r,j}=s_{i,k}$, so the LP is row-separable. The same discretized optimum is attainable by filling incremental blocks in nondecreasing $s_{i,k}$ merit order, with at most one partially used marginal block.
- Demand columns partition a scalar demand and do not change dispatch; MODI is retained as the established transportation route and diagnostic, not as a necessary solver.
- MODI certifies only the discretized transportation LP, never the continuous quadratic optimum. Finite reduced-cost tolerance and near-degeneracy allow tiny cost differences between the two routes even at the same discretized optimum.

### Metaheuristic algorithms

All five use $NP=40$ and $\mathrm{maxIter}=150$ per hour, with candidate vectors projected onto the feasible box and then equality-repaired (clip to effective bounds, then at most 30 redistribution iterations).

$$v_i\leftarrow w v_i+c_1 r_1\left(p_i-x_i\right)+c_2 r_2\left(g-x_i\right),\qquad x_i\leftarrow x_i+v_i$$

PSO uses linearly decaying inertia $w:0.9\to0.4$, $c_1=c_2=1.6$, $r_1,r_2\sim U(0,1)$ fresh per dimension, and a velocity fraction cap of 0.2. ABC alternates employed, onlooker, and scout phases with abandonment limit $\max(10,\operatorname{round}(0.6NPN_G))=1008$. GWO steers the pack through an $\alpha/\beta/\delta$ leader triad with $\vec a$ decaying linearly $2\to0$. ACO keeps an archive of $k=40$ solutions, locality $q=0.5$, convergence speed $\xi=0.85$, and 40 new candidates per iteration. BA uses $f\in[0,2]$, $A_0=1.0$, $r_0=0.5$, loudness decay $\alpha=0.9$, pulse-rate growth $\gamma=0.9$, and a local-walk fraction of 0.2.

### Statistical battery

Design B is primary ($n=30$ runs, each run's daily cost is one observation); Design A ($n=24$ hourly costs) is descriptive because hours are serially dependent. Friedman statistic and Kendall's concordance:

$$\chi^2_F=\frac{12}{nk(k+1)}\sum_{j=1}^{k}\left(R_j-\frac{n(k+1)}{2}\right)^2,\qquad W=\frac{\chi^2_F}{n(k-1)}$$

Nemenyi critical distance and paired contrasts:

$$\mathrm{CD}=q_{\alpha}\sqrt{\frac{k(k+1)}{6n}},\qquad t=\frac{\bar d}{s_d/\sqrt{n}},\qquad d_z=\frac{\bar d}{s_d}$$

$$\mathrm{CI}_{95}=\bar d\pm t_{0.975,n-1}\frac{s_d}{\sqrt{n}}$$

Two one-sided tests at margin $\Delta$: $p_{\mathrm{TOST}}=\max\left(p_{H_0:\,\mu-\mu' \le -\Delta},\ p_{H_0:\,\mu-\mu' \ge \Delta}\right)$, declared equivalent when $p_{\mathrm{TOST}}<0.05$, i.e. the 90% interval lies inside $\pm\Delta$. Holm and Benjamini–Hochberg corrections are applied across the 21 pairs; Shapiro–Wilk and lag-1 autocorrelation are diagnostic only.

### Implementation note

MATLAB R2026b, single thread, no parallel pool, AMD Ryzen 7 7700X with 31 GB RAM on Windows 11; QP references solved with Clarabel 0.11.1 from Python 3.11.6. Ramp checks: ramp-up limits bind on 119.30–126.30 units per run (11.8–12.5% of 1,008 unit-hours), while ramp-down limits bind on at most one unit-hour.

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

Validation expects finite numeric values, `Pmin ≥ 0`, `Pmax ≥ Pmin`, non-negative ramps, a common currency convention, and $c>0$ for the convex QP reference. Options: `genBlockMW_default`, `genBlockMW_fine`, `demandBlockMW`, `modiTol`, `maxModiIter`, `EPS_BFS`, `stallLimit`, `objRelTol`, `initialP0`.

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

Daily total cost in $10^{12}$ IDR, with normality diagnostics:

| Method | Mean | SD | CV (%) | Shapiro–Wilk p |
|---|---:|---:|---:|---:|
| VAM-MODI | 38.1000 | 0.2030 | 0.5328 | 0.3223 |
| NWC-MODI | 38.1000 | 0.2030 | 0.5328 | 0.3223 |
| ACO | 38.2678 | 0.2057 | 0.5376 | 0.2347 |
| ABC | 38.6243 | 0.2085 | 0.5399 | 0.1584 |
| PSO | 38.6944 | 0.2086 | 0.5390 | 0.9478 |
| BA | 39.1496 | 0.2218 | 0.5665 | 0.1698 |
| GWO | 39.1667 | 0.2129 | 0.5436 | 0.4244 |

VAM-MODI versus NWC-MODI: mean difference `2,924,623.6 IDR/day`, 95% CI `[1,634,176.5, 4,215,070.7]`, paired $t = 1.50$ with $p = 0.146$, Wilcoxon $W = 161$ with $p = 0.144$, $d_z = 0.27$, relative difference about `0.00000768%`; TOST declares equivalence at the 0.001% margin. Runtime and work units:

| Method | Runtime (s) | Work units | Unit type |
|---|---:|---:|---|
| VAM-MODI | 14.7949 ± 1.6143 | 0.00 | MODI pivots |
| NWC-MODI | 68.3054 ± 24.3319 | 51,897.50 | MODI pivots |
| PSO | 0.3506 ± 0.0182 | 144,960.00 | fitness evals |
| ABC | 0.8112 ± 0.0435 | 288,965.47 | fitness evals |
| GWO | 0.4688 ± 0.0177 | 144,960.00 | fitness evals |
| ACO | 0.6179 ± 0.0317 | 144,960.00 | fitness evals |
| BA | 0.3753 ± 0.0206 | 144,960.00 | fitness evals |

Runtime difference VAM minus NWC is `−53.5105 s`, 95% CI `[−62.8759, −44.1452]`, $p = 1.72\times10^{-12}$; because MODI pivots are not tunable while fitness evaluations are, the two work-unit columns are not comparable operations.

### Accuracy against the sequential hourly QP

Costs recomputed with the exact quadratic; gap is the paired percentage difference.

| Method | Mean cost ($10^{12}$ IDR/day) | Mean gap (%) | 95% CI (%) |
|---|---:|---:|---:|
| QP reference | 38.09982945 | 0 | — |
| VAM-MODI | 38.10001240 | 0.000480 | [0.000463, 0.000497] |
| NWC-MODI | 38.10001042 | 0.000475 | [0.000458, 0.000492] |
| ACO | 38.26782262 | 0.4409 | [0.4307, 0.4511] |
| ABC | 38.62431894 | 1.3766 | [1.3549, 1.3983] |
| PSO | 38.69443485 | 1.5608 | [1.4885, 1.6331] |
| BA | 39.14957055 | 2.7553 | [2.7026, 2.8080] |
| GWO | 39.16667815 | 2.8001 | [2.7650, 2.8353] |

QP numerical validation at tolerance $10^{-8}$: native primal residual $3.10\times10^{-10}$ hourly and $9.47\times10^{-12}$ joint; native dual residual $9.02\times10^{-14}$ and $5.39\times10^{-14}$; relative objective gap $9.93\times10^{-9}$ and $9.58\times10^{-9}$; raw balance/bound/ramp residuals $1.80\times10^{-10}/9.08\times10^{-8}/0$ MW and $6.13\times10^{-10}/0/0$ MW. Lambda agreement with the sequential QP is $1.233\times10^{-7}\%$, and the joint QP differs from the sequential one by $1.245\times10^{-7}\%$ in objective.

### Block-width convergence

| Block target regular/fine (MW) | Daily cost ($10^{12}$ IDR) | Excess ($10^6$ IDR/day) | Gap (%) |
|---|---:|---:|---:|
| 40 / 20 | 38.092694 | 2,072.7 | 0.0054 |
| 20 / 10 | 38.091277 | 655.7 | 0.0017 |
| 15 / 7.5 | 38.091007 | 385.9 | 0.0010 |
| 10 / 5 | 38.090835 | 213.2 | 0.00056 |
| 7.5 / 3.75 | 38.090723 | 101.2 | 0.00027 |
| 5 / 2.5 | 38.090674 | 52.3 | 0.00014 |
| 2.5 / 1.25 | 38.090633 | 11.7 | 0.000031 |
| 1 / 0.5 | 38.090623 | 1.8 | 0.0000048 |

This sweep runs on the single reference-load horizon, so its QP value ($38.090622\times10^{12}$ IDR/day) differs slightly from the Design-B mean above; the joint 24-h QP differs by less than $2\times10^{4}$ IDR. At the finest configuration, the three error quantities are `10,369,756 IDR` (largest chord), `54,501,362 IDR/day` or `0.000143083%` (aggregate surrogate), and `211,090,304 IDR/day` or `0.000554179%` (true gap).

### Omnibus tests and rankings

| Test | df | Statistic | p | Effect size |
|---|---|---|---|---|
| Friedman (primary) | 6 | $\chi^2=171.87$ | < 0.001 | $W=0.955$ |
| ANOVA (contrast) | (6, 203) | $F=141.91$ | < 0.001 | $\eta^2=0.807,\ \omega^2=0.801$ |

| Method | Mean rank | Rank sum | Nemenyi group |
|---|---:|---:|---|
| NWC-MODI | 1.40 | 42.0 | a |
| VAM-MODI | 1.60 | 48.0 | a |
| ACO | 3.00 | 90.0 | a, b |
| ABC | 4.20 | 126.0 | b, c |
| PSO | 4.80 | 144.0 | c, d |
| BA | 6.37 | 191.1 | d, e |
| GWO | 6.63 | 198.9 | e |

Nemenyi critical distance is $1.6445$; 14 of 21 pairs are non-significant, including VAM-MODI and NWC-MODI against ACO ($p = 0.156$ and $0.0627$) and PSO against ABC, PSO against BA, ABC against ACO, and GWO against BA.

### Cross-procedure agreement

Across the 21 pairs, four procedures (Tukey HSD, Nemenyi, Holm-corrected paired $t$, Holm-corrected Wilcoxon) give identical verdicts for 19 pairs. They diverge only for VAM-MODI versus ACO and NWC-MODI versus ACO: Tukey and both paired tests reject while Nemenyi does not. Representative Holm-corrected paired contrasts: VAM-MODI versus PSO $t=-44.38$, $d_z=-8.10$; versus ABC $t=-127.13$, $d_z=-23.21$; versus GWO $t=-160.14$, $d_z=-29.24$; versus ACO $t=-89.52$, $d_z=-16.34$; versus BA $t=-105.16$, $d_z=-19.20$, all Holm-adjusted $p\le3.83\times10^{-5}$. PSO versus GWO is $t=-35.39$, $d_z=-6.46$; GWO versus BA is not significant ($q=0.45$, $p=1.0000$).

### Equivalence testing

| Contrast | Metric | Mean diff. | SESOI | $p_{\mathrm{TOST}}$ | Equivalent |
|---|---|---:|---:|---:|:---:|
| VAM vs NWC | IDR/day | 2,924,623.60 | $3.810\times10^{8}$ | < $10^{-60}$ | yes |
| ACO vs VAM | IDR/day | $1.678\times10^{11}$ | $1.909\times10^{11}$ | $2.35\times10^{-13}$ | yes |
| ABC vs ACO | IDR/day | $3.565\times10^{11}$ | $1.922\times10^{11}$ | 1.00 | no |
| VAM vs NWC | runtime (s) | 1.3406 | 0.1388 | 1.00 | no |

Cost-equivalence margins as percentages of the grand mean $38.586\times10^{12}$ IDR/day, which is why they differ from the $0.00000768\%$ figure above that is taken relative to the VAM-MODI cost: VAM–NWC `0.0000052%` with 95% CI `[−0.0000019, 0.0000122]` remains equivalent down to 0.001%; VAM–ACO `−0.4385%` is equivalent only at 0.5%; ABC–PSO `−0.1812%` equivalent only at 0.5%; GWO–BA `0.0437%` equivalent at 0.5% and 0.1% but not below.

### Convergence checkpoints, hour 1

Hour-1 dispatch cost in $10^9$ IDR at selected checkpoints of the manuscript's convergence table; every entry is computed, none frozen. The final column is each transportation solver at its own convergence pivot and the metaheuristics at generation 1220:

| Iter./pivot | VAM-MODI | NWC-MODI | PSO | ABC | GWO | ACO | BA |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1907.03 | 1805.40 | 1722.45 | 1714.02 | 1703.36 | 1714.46 | 1702.70 |
| 100 | 1668.08 | 1766.02 | 1496.14 | 1438.26 | 1556.60 | 1424.57 | 1502.41 |
| 500 | 1481.66 | 1584.66 | 1496.14 | 1435.05 | 1511.94 | 1408.71 | 1464.64 |
| Final | 1408.70 | 1408.70 | 1447.82 | 1433.75 | 1437.28 | 1408.70 | 1455.59 |

VAM-MODI converges at pivot 881 and NWC-MODI at pivot 1220, both reaching the same hour-1 value; PSO and ABC plateau early, while GWO, ACO and BA keep improving slowly to the generation cap.

### Load-level and perturbation sensitivity

| Load level | VAM cost ($10^{12}$ IDR) | VAM (s) | NWC cost | NWC (s) |
|---|---:|---:|---:|---:|
| 95.0% | 35.832253 | 25.67 | 35.832251 | 21.03 |
| 97.5% | 36.825655 | 29.87 | 36.825653 | 28.83 |
| 100.0% | 38.090823 | 35.52 | 38.090829 | 34.31 |
| 102.0% | 39.781991 | 42.00 | 39.782002 | 34.99 |
| 105.0% | 41.843711 | 46.81 | 41.843709 | 35.03 |

Perturbation sweep (pilot only, $n=2$ per level): mean daily cost stays within `37.878–38.149` ($10^{12}$ IDR) as the per-hour noise SD rises from 0.5% to 5%, while the sample SD grows from `0.167` to `1.639`; VAM and NWC agree to within $10^{-6}$ at every level. The pilot size supports no robustness claim.

### Hyperparameter-budget sensitivity

Population sweep at $\mathrm{maxIter}=150$ (cost, $10^{12}$ IDR):

| Method | NP=20 | NP=30 | NP=40 | NP=60 | NP=80 |
|---|---:|---:|---:|---:|---:|
| PSO | 38.7928 | 38.7690 | 38.6778 | 38.5832 | 38.4145 |
| ABC | 38.6607 | 38.6283 | 38.6187 | 38.6398 | 38.6132 |
| GWO | 39.5401 | 39.3389 | 39.1790 | 39.0034 | 38.8668 |
| ACO | 38.3134 | 38.2637 | 38.2750 | 38.2477 | 38.2392 |
| BA | 39.4119 | 39.2634 | 39.1579 | 38.9256 | 38.9353 |

Iteration sweep at $NP=40$:

| Method | 50 | 100 | 150 | 225 | 300 |
|---|---:|---:|---:|---:|---:|
| PSO | 38.9153 | 38.7183 | 38.6778 | 38.6470 | 38.5825 |
| ABC | 38.7338 | 38.6297 | 38.6187 | 38.6021 | 38.5968 |
| GWO | 39.9784 | 39.3437 | 39.1790 | 38.9972 | 38.8735 |
| ACO | 39.2156 | 38.4598 | 38.2750 | 38.1643 | 38.1279 |
| BA | 40.0789 | 39.3753 | 39.1579 | 38.9179 | 38.8241 |

Costs improve monotonically with budget for every method except ABC, which is near-flat, so the shared baseline does not quietly favour the two transportation solvers; the baseline is in fact unfavourable to the metaheuristics.

### 110-unit fixed schedule, 109 active units

Unit 51 is coded off throughout as a study assumption, not a source-established status; ramps are disabled because the source reports none.

| Quantity | VAM-MODI | NWC-MODI |
|---|---:|---:|
| Mean cost (USD/day) | 3,806,747.17 | 3,806,747.05 |
| Runtime (s/day) | 1.5330 | 2.5110 |
| Mean MODI pivots | 0.0 | 5,593.2 |

Gaps against the QP mean of `USD 3,806,628.05/day`: VAM-MODI `0.00313%`, NWC-MODI `0.00313%`, ACO `0.0619%`, ABC `0.1563%`, PSO `0.1692%`, BA `0.6824%`, GWO `0.7922%`. Cost difference VAM minus NWC is `USD 0.1384/day`, 95% CI `[−0.0477, 0.3246]`, paired $t$-test $p = 0.139$; TOST confirms cost equivalence at the 0.001% margin; the runtime contrast is not equivalent. Friedman `χ²(6) = 176.22`, `p < 0.001`, `W = 0.979`.

### All-available 110 units, 15,000 MW

Single period; QP reference `USD 198,076.23/h`.

| Method | Mean (USD/h) | SD | Gap (%) |
|---|---:|---:|---:|
| VAM-MODI | 198,086.81 | 0.00 | 0.00534 |
| NWC-MODI | 198,087.58 | 0.00 | 0.00573 |
| ABC | 200,536.34 | 175.57 | 1.24200 |
| ACO | 200,974.61 | 297.07 | 1.46326 |
| GWO | 203,001.98 | 557.77 | 2.48680 |
| PSO | 203,055.18 | 2,227.94 | 2.51366 |
| BA | 204,527.44 | 812.79 | 3.25772 |

Both transportation solvers are deterministic here, so their SD is zero across the 30 seeded runs.

### Result workbooks

Analysis writes `<tag>_descriptive.csv`, `_shapiro_wilk.csv`, `_anova_omnibus.csv`, `_anova_group_means.csv`, `_tukey_hsd.csv`, `_friedman_summary.csv`, `_friedman_mean_ranks.csv`, `_nemenyi.csv`, `_pairwise_detail.csv`, `_summary_metric_table.csv`, and `<tag>_full_report.xlsx`, where `<tag>` is `A_PerHour` or `B_MultiRun`. Workbook sheets: `Descriptive`, `ShapiroWilk`, `ANOVA_Omnibus`, `ANOVA_GroupMeans`, `TukeyHSD`, `Friedman_Summary`, `Friedman_MeanRanks`, `Nemenyi`, `Pairwise_Detail`, `Summary_Metric`.

Trial CSV columns are `method,trial,cost,runtime_sec,pivots`; full-110 raw columns are `method,run,seed,cost_usd_h,gap_usd_h_vs_qp,gap_pct_vs_qp,runtime_s`. These files are generated locally and are not versioned.

## Requirements

MATLAB R2026b, the version used for all reported runs, with no additional toolboxes: the statistical distributions and tests are implemented locally in `ed_dist_*` and `ed_stat_*`. No Python or third-party package is needed for the solver and statistical battery. The code avoids MATLAB-only syntax where practical, but GNU Octave execution has not been validated.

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
