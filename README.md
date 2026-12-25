# Voluntary participation in peer-to-peer insurance

**MATLAB replication materials** for *Voluntary Partial Participation in Peer-to-Peer Insurance with Heterogeneous Risks*  
Tim J. Boonen, Ka Chun Cheung and Mai Zhang

How much risk will people share when they can choose their own contribution rates? This code compares a planner’s menu of contracts with a decentralized insurance pool. It computes feasible contracts, finds equilibrium contributions and measures the welfare cost of lower participation.

[Quick check](#quick-check) · [Full replication](#full-replication) · [Output guide](docs/outputs.md) · [MATLAB source](matlab/)

![Benchmark low-risk contribution rates as the mean-loss gap rises. At a gap of 2, the planner rate is 0.901 and the market rate is zero.](docs/participation.svg)

In the balanced benchmark, the market loses all low-risk contributions at a mean-loss gap of **2**. At that same gap, low-risk participants contribute about **90%** under the planner’s menu. The market forgoes **21.83%** of the planner’s welfare gain over autarky. These values depend on the calibration.

## Quick check

[Download the source ZIP](https://github.com/zhangmai19/p2p-insurance-replication/archive/refs/heads/main.zip) and extract it, or clone the repository. In MATLAB, set the Current Folder to the directory containing this README and run

```matlab
addpath('matlab')
result = check_benchmark();
```

This [short example](matlab/check_benchmark.m) runs the solvers without creating files or opening figures. It checks two cases.

| Case | Expected result |
| --- | --- |
| 20 high-risk and 20 low-risk members, mean-loss gap 2 | Planner rates (0.9674, 0.9008), market rates (1, 0) |
| 3 high-risk and 6 low-risk members, mean-loss gap 1.02 | Three active low-risk equilibrium rates of 0, 0.10 and 0.20 |

Rates in each pair are ordered **high risk, low risk**. In the second case, the two positive roots coexist with low-risk exclusion. [How the solver distinguishes the branches](docs/outputs.md#multiple-equilibria).

## Full replication

Use base MATLAB with graphics support. We recommend R2022b or later. The calibrations are defined in the code. No external data or additional toolboxes are needed.

Save any open figures first. The driver closes figures and overwrites outputs with matching names in `matlab/figures_output_revision/`. It leaves files from skipped stages in place.

```matlab
addpath('matlab')
out = generate_all_figures();
disp(out.outdir)
```

For only the main figures and core tables, use `out = generate_all_figures(false, false);`. The first switch controls the adjustment plot. The second controls the local multiplicity study.

| Research question | Code | Outputs |
| --- | --- | --- |
| Which contracts satisfy participation and incentive constraints? | [Planner solver](matlab/planner_solve.m) · [Exact IC](matlab/exact_ic_slacks.m) | Figures 1–2 and Table 1 |
| How does the market outcome change with the mean-loss gap? | [Equilibrium solver](matlab/find_ne.m) · [Parameter sweep](matlab/figure3_wedge.m) | Figure 3 and its underlying CSV |
| How sensitive are the results to pool composition, risk and preferences? | [Sensitivity cases](matlab/export_revision_tables.m) | Tables 2 and S1 |
| When can several equilibrium rates coexist? | [Adjustment plot](matlab/figureS1_two_root_adjustment.m) · [Local check](matlab/check_local_multiplicity.m) | Two-root comparison, optional plot and local diagnostics |

The [driver](matlab/generate_all_figures.m) runs [eight preflight checks](matlab/preflight.m) and checks benchmark values throughout the calculation. On success, the console prints `All requested outputs generated.` See the [output guide](docs/outputs.md) for filenames, interpretation and troubleshooting.

## Explore a different mean-loss gap

Use the parameters returned by the quick check to change one input while keeping the reference cases intact.

```matlab
p = result.parameters;
p.muH = p.muL + 1.5;
plan = planner_solve(p);
[~, ~, ~, rates] = find_ne(p);
disp(plan.cone_optimum)
disp(rates)
```

The planner search uses the paper’s benchmark assumptions. Read [the numerical scope](docs/outputs.md#numerical-scope) before changing welfare weights or the dependence structure.

## Citation and feedback

If you use these calculations, please cite the paper named above and identify the commit you used. To report a discrepancy, [open an issue](https://github.com/zhangmai19/p2p-insurance-replication/issues) with your MATLAB release, the command and the first failing check. Remove local paths from any log excerpts.
