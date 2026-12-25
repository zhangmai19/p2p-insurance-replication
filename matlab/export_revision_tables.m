function results = export_revision_tables(p, fig1, fig3, two_root, outdir)
% Export the approved benchmark tables and the data behind Figure 3.
    assert(isequal([p.nH, p.nL, p.gamma, p.s2H, p.s2L, p.omegaH, p.omegaL], ...
        [20, 20, 2, 4, 1, 1, 1]), 'Tables 1 and 2 use the paper benchmark.');

    % Table 1. Sort the four Figure 1 examples into increasing mean gap.
    examples = [fig1{:}];
    [~, order] = sort([examples.mean_gap]);
    examples = examples(order);
    delta_fp = compute_delta_fp(p);
    delta_d = 4017/1705;
    delta_e = 15/8 + 27*sqrt(8385)/2600;
    lower = [0; delta_fp; delta_d; delta_e];
    upper = [delta_fp; delta_d; delta_e; Inf];
    % The exact exclusion cutoff is a tie and is excluded from both rows.
    include_lower = [false; false; true; false];
    include_upper = [true; false; false; false];
    regimes = table({examples.title}', [examples.mean_gap]', ...
        [examples.aH_ref]', [examples.aL_ref]', lower, upper, ...
        include_lower, include_upper, 'VariableNames', ...
        {'Regime', 'ExampleDelta', 'PlannerAlphaH', 'PlannerAlphaL', ...
         'LowerDelta', 'UpperDelta', 'IncludeLower', 'IncludeUpper'});
    assert(isequal(round([regimes.PlannerAlphaH, regimes.PlannerAlphaL], 2), ...
        [1, 1; 0.97, 0.90; 0.69, 0.69; 1, 0]), ...
        'Table 1 planner rates differ from the paper.');
    writetable(regimes, fullfile(outdir, 'table1_planner_regimes.csv'));

    % Table 2. Change one parameter at a time, keeping Delta=2.
    cases = [20, 20, 4; 30, 10, 4; 10, 30, 4; 20, 20, 2; 20, 20, 8];
    n_cases = size(cases, 1);
    rates_and_losses = zeros(n_cases, 5);
    for row = 1:n_cases
        pp = p;
        pp.nH = cases(row, 1);
        pp.nL = cases(row, 2);
        pp.s2H = cases(row, 3) * p.s2L;
        pp.muH = pp.muL + 2;

        rates_and_losses(row, :) = compare_planner_market(pp);
    end
    expected = [0.97, 0.90, 0, 21.83; 1, 0, 0, 0; 1, 1, 0.61, 6.42; ...
                0.97, 0.95, 0, 34.96; 0.96, 0.80, 0, 12.82];
    assert(isequal(round(rates_and_losses(:, [1:3, 5]), 2), expected), ...
        'Table 2 displayed values differ from the paper.');
    sensitivity = array2table([cases, rates_and_losses], 'VariableNames', ...
        {'nH', 'nL', 'VarianceRatio', 'PlannerAlphaH', 'PlannerAlphaL', ...
         'MarketAlphaL', 'AbsoluteWelfareGap', 'WelfareLossPct'});
    writetable(sensitivity, fullfile(outdir, 'table2_sensitivity.csv'));

    % Table S1. Vary one benchmark feature per row at Delta=2.
    % Columns: nH, nL, gamma, omegaH, omegaL, and common-factor variance.
    extra_cases = [10, 10, 2, 1, 1, 0; 40, 40, 2, 1, 1, 0; ...
                   20, 20, 1.50, 1, 1, 0; 20, 20, 2.50, 1, 1, 0; ...
                   20, 20, 2, 2, 1, 0; 20, 20, 2, 1, 1, 0.50];
    extra_results = zeros(size(extra_cases, 1), 5);
    for row = 1:size(extra_cases, 1)
        pp = p;
        pp.muH = pp.muL + 2;
        pp.nH = extra_cases(row, 1);
        pp.nL = extra_cases(row, 2);
        pp.gamma = extra_cases(row, 3);
        pp.omegaH = extra_cases(row, 4);
        pp.omegaL = extra_cases(row, 5);

        % The common component cancels from utility differences (Section 5.4).
        % Subtract its variance from both margins before solving the residual model.
        common_variance = extra_cases(row, 6);
        pp.s2H = p.s2H - common_variance;
        pp.s2L = p.s2L - common_variance;
        extra_results(row, :) = compare_planner_market(pp);
    end
    expected_s1 = [0.92, 0.81, 0, 23.22; 0.99, 0.95, 0, 20.96; ...
                   0.61, 0.61, 0, 7.99; 1, 1, 0.37, 8.20; ...
                   0.97, 0.90, 0, 21.83; 1, 0, 0, 0];
    assert(isequal(round(extra_results(:, [1:3, 5]), 2), expected_s1), ...
        'Table S1 displayed values differ from the supplement.');
    supplementary = array2table([extra_cases, extra_results], 'VariableNames', ...
        {'nH', 'nL', 'Gamma', 'OmegaH', 'OmegaL', 'CommonFactorVariance', ...
         'PlannerAlphaH', 'PlannerAlphaL', 'MarketAlphaL', 'AbsoluteWelfareGap', ...
         'WelfareLossPct'});
    writetable(supplementary, fullfile(outdir, 'tableS1_additional_sensitivity.csv'));

    writetable(two_root.comparison, fullfile(outdir, 'two_root_benchmarks.csv'));
    sweep = table(fig3.Delta_vec, fig3.alphaH_P, fig3.alphaL_P, ...
        fig3.alphaL_NE, fig3.active_NE_count, fig3.W_P, fig3.W_NE, ...
        fig3.W_A_vec, fig3.welfare_loss_pct, 'VariableNames', ...
        {'Delta', 'PlannerAlphaH', 'PlannerAlphaL', 'MarketAlphaL', ...
         'ActiveMarketEquilibria', 'PlannerWelfare', 'MarketWelfare', ...
         'AutarkyWelfare', 'WelfareLossPct'});
    writetable(sweep, fullfile(outdir, 'figure3_wedge_data.csv'));
    results = struct('regimes', regimes, 'sensitivity', sensitivity, ...
        'supplementary', supplementary, 'sweep', sweep);
end

function row = compare_planner_market(p)
    solution = planner_solve(p);
    [~, ~, ~, active_rates] = find_ne(p);
    market_rate = attracting_rate(p, active_rates);
    W_market = planner_welfare(1, market_rate, p);
    welfare_gap = solution.cone_W - W_market;
    surplus = solution.cone_W - solution.W_A;
    row = [solution.cone_optimum.alphaH, solution.cone_optimum.alphaL, ...
        market_rate, welfare_gap, 100*welfare_gap/surplus];
end

function rate = attracting_rate(p, active_rates)
% Each calibration in Tables 2 and S1 has a unique attracting active rate.
    [c3, c2, c1, c0] = cubic_coeffs(p);
    positive = active_rates > 0;
    attracts = false(size(active_rates));
    attracts(positive) = polyval([3*c3, 2*c2, c1], active_rates(positive)) > p.tol;
    ascending = [c0, c1, c2, c3];
    first = find(abs(ascending) > p.tol, 1);
    attracts(~positive) = ~isempty(first) && ascending(first) > 0;
    rate = active_rates(attracts);
    assert(isscalar(rate), 'Expected exactly one attracting active market rate.');
end
