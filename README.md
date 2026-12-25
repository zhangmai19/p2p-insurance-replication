# Voluntary participation in peer-to-peer insurance

**MATLAB replication materials** for *Voluntary Partial Participation in Peer-to-Peer Insurance with Heterogeneous Risks*

Tim J. Boonen, Ka Chun Cheung and Mai Zhang

How much risk do people share when they choose their own contributions? The code compares a planner’s menu of contracts with a decentralized insurance pool. It computes feasible contracts, finds equilibrium contribution rates and measures the welfare difference between the two arrangements.

[Quick check](#quick-check) · [Full replication](#full-replication) · [Output guide](docs/outputs.md) · [MATLAB source](matlab/)

## Planner and market outcomes

In a pool with 20 members of each risk type and a mean-loss gap of 2, low-risk members contribute **90%** under the planner’s menu and **0%** in the market. The market forgoes **21.83%** of the welfare gain the planner can achieve over autarky.

<p align="center">
  <img src="docs/figure2_geometry.png" width="510" alt="A red circle marks the planner's allocation at (0.97, 0.90). A triangle marks the market equilibrium at (1, 0). The shaded area contains feasible allocations.">
</p>

**Figure 2.** Planner and market allocations at a mean-loss gap of 2. Each axis shows the fraction of losses shared by one risk type. The blue line traces the upper boundary of the feasible set. [MATLAB source](matlab/figure2_geometry.m)

**Table 2.** Sensitivity to pool composition and the variance ratio at the same mean-loss gap. [MATLAB source](matlab/export_revision_tables.m)

| Members (H, L) | Variance ratio H/L | Planner rates (H, L) | Market rate L | Welfare loss |
| :--- | ---: | :--- | ---: | ---: |
| (20, 20) | 4 | (0.97, 0.90) | 0 | 21.83% |
| (30, 10) | 4 | (1, 0) | 0 | 0% |
| (10, 30) | 4 | (1, 1) | 0.61 | 6.42% |
| (20, 20) | 2 | (0.97, 0.95) | 0 | 34.96% |
| (20, 20) | 8 | (0.96, 0.80) | 0 | 12.82% |

H and L denote the high-risk and low-risk types. Welfare loss is measured at the stable active market equilibrium as a percentage of the planner’s attainable gain over autarky. The first row corresponds to Figure 2.

## Quick check

[Download the source ZIP](https://github.com/zhangmai19/p2p-insurance-replication/archive/refs/heads/main.zip) and extract it, or clone the repository. In MATLAB, set the Current Folder to the directory containing this README and run

```matlab
addpath('matlab')
result = check_benchmark();
```

The [quick check](matlab/check_benchmark.m) verifies the first row of Table 2 without writing files or opening figures. It also checks a second example with three active low-risk equilibrium rates of 0, 0.10 and 0.20. [How the solver distinguishes these outcomes](docs/outputs.md#multiple-equilibria).

## Full replication

Use base MATLAB with graphics support. We recommend R2022b or later. The calibrations are defined in the code. No external data or additional toolboxes are needed.

Save any open figures first. The driver closes figures and overwrites outputs with matching names in `matlab/figures_output_revision/`. It leaves files from skipped stages in place.

```matlab
addpath('matlab')
out = generate_all_figures();
disp(out.outdir)
```

For only the main figures and core tables, use `out = generate_all_figures(false, false);`. The first switch controls the adjustment plot. The second controls the local multiplicity study.

The [driver](matlab/generate_all_figures.m) runs [eight preflight checks](matlab/preflight.m) and verifies benchmark values throughout the calculation. On success, the console prints `All requested outputs generated.` See the [output guide](docs/outputs.md) for filenames, interpretation and troubleshooting.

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
