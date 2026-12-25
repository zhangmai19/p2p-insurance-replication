# Guide to the numerical results

[Return to the README](../README.md) · [Open the driver](../matlab/generate_all_figures.m)

## Reading the benchmark

The reference pool contains 20 members of each type. Both types have risk aversion 2 and equal welfare weights. The low-risk mean loss is 1. The high-risk mean loss varies with the gap Δ. Independent loss variances are 4 for high-risk members and 1 for low-risk members.

The contribution rate is the fraction of a member’s loss put into the pool. A rate of zero means the member keeps that risk. Autarky is the allocation in which both rates are zero.

The reported welfare loss is

$$
100 \times \frac{W_{\mathrm{planner}}-W_{\mathrm{market}}}{W_{\mathrm{planner}}-W_{\mathrm{autarky}}}.
$$

This percentage measures the share of the planner’s attainable surplus that the market forgoes. The README displays the MATLAB export of Figure 2 converted from PDF to PNG. Its table reports the five rows of `table2_sensitivity.csv` at the precision used in the paper.

## Output files

A full run writes to `matlab/figures_output_revision/`. For an auditable run, start with an empty output directory and record the commit and MATLAB release.

| Output | What to inspect |
| --- | --- |
| `figure1_taxonomy.pdf` | Four planner regimes. Shading uses both participation constraints and both exact incentive constraints. |
| `figure2_geometry.pdf` | The planner allocation and market outcome at Δ = 2. |
| `figure3_wedge.pdf` | Contribution rates and welfare losses across the gap grid. |
| `figure3_wedge_data.csv` | One row per grid point with rates, equilibrium count, welfare levels and percentage loss. |
| `table1_planner_regimes.csv` | Example optima and interval endpoints. At the exclusion cutoff, a positive diagonal contract ties with exclusion. |
| `table2_sensitivity.csv` | Five cases varying population mix or the variance ratio. |
| `tableS1_additional_sensitivity.csv` | Six additional cases covering pool size, risk aversion, welfare weights and a common factor. |
| `two_root_benchmarks.csv` | Comparisons with the larger interior root and low-risk exclusion. |
| `figureS1_two_root_adjustment.pdf` | Optional plot of the adjustment dynamics, including the projected drift at zero. |
| `candidate_local_multiplicity.csv` and `candidate_local_multiplicity_report.txt` | Optional equilibrium checks for the 20/20 and 17/23 pools near Δ = 2. |

The driver also saves intermediate `stage*.mat` files, a `manifest.mat` with parameters and results, a run summary in `summary.txt` and a transcript in `console_log.txt`. Files from previous runs can remain when a switch is off. Check the switches in the summary before using an optional output.

To inspect the five cases shown in the README after a successful full run, use

```matlab
T = out.revision_tables.sensitivity;
disp(T(:, {'nH','nL','VarianceRatio','PlannerAlphaH','PlannerAlphaL','MarketAlphaL','WelfareLossPct'}))
```

## Multiple equilibria

[find_ne](../matlab/find_ne.m) checks interior roots of the symmetric cubic and tests the zero boundary. Its fourth output lists the active low-risk rates, including unstable rates. The first output reports the largest verified interior rate when one exists. That reporting convention does not establish which equilibrium participants will select.

In the 3/6 example, projected symmetric adjustment makes 0 and 0.20 attracting. The unstable rate 0.10 separates their basins. The two-root CSV compares the two attracting outcomes. The optional adjustment plot illustrates all three.

The [local multiplicity check](../matlab/check_local_multiplicity.m) compares both types’ deviation utilities over the full unit interval. To locate the merger of two positive roots, it solves the derivative condition along the cubic’s zero set and checks both residuals. In the 17/23 calibration the merger occurs near Δ = 2.001856 and a low-risk rate of 0.031301.

## Numerical scope

- The planner solver searches the upper frontier and checks exact incentive compatibility at the reported optimum under the benchmark assumptions. Arbitrary welfare weights may require a different search.
- The market solver evaluates active, type-symmetric, pure ex post equilibria under independence. The common-factor sensitivity case removes a neutral shared variance component before solving the residual model.
- The adjustment plot uses one specified dynamic. Attraction is a property of that dynamic.
- The main driver checks the reference calibrations against fixed targets. For other parameters, call the individual solvers as shown in the README.

## If a check fails

Use `which generate_all_figures -all` to check for another copy on the MATLAB path. Read the first error in the Command Window and check the last completed stage in the transcript. For a graphics error, run [check_benchmark](../matlab/check_benchmark.m) separately to isolate the numerical calculations. A failed assertion should be investigated before using partial outputs.
