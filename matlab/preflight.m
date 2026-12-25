function example = preflight(p, outdir)
% preflight  Check model identities and return the two-root example.
    if nargin < 2
        outdir = fullfile(pwd, 'figures_output_revision');
    end
    if ~exist(outdir, 'dir')
        mkdir(outdir);
    end
    tol = p.tol;
    fprintf('--- Preflight Tests ---\n');

    % Test 1: truthful = deviation at truthful rate
    aH_test = 0.7;  aL_test = 0.5;
    [UH_truth, UL_truth] = truthful_utility(aH_test, aL_test, p);
    UH_dev = deviation_utility(aH_test, aH_test, aL_test, 'H', p);
    UL_dev = deviation_utility(aL_test, aH_test, aL_test, 'L', p);
    assert(abs(UH_truth - UH_dev) < tol, 'Test 1 FAIL: truthful H != deviation H');
    assert(abs(UL_truth - UL_dev) < tol, 'Test 1 FAIL: truthful L != deviation L');
    fprintf('  Test 1 PASS: truthful = deviation at truthful rate\n');

    % Test 2: IR slack = α_L * FL / T²  (paper identity)
    [~, sL] = ir_slacks(aH_test, aL_test, p);
    FL_val = fl_polynomial(aH_test, aL_test, p);
    T = p.nH * aH_test + p.nL * aL_test;
    sL_from_FL = aL_test * FL_val / T^2;
    assert(abs(sL - sL_from_FL) < tol * max(1, abs(sL)), 'Test 2 FAIL: IR slack != aL*FL/T^2');
    fprintf('  Test 2 PASS: IR-L slack = aL*FL/T^2\n');

    % Test 3: IC slacks = 0 on diagonal (exact equality by symmetry)
    [icH, icL] = exact_ic_slacks(aH_test, aH_test, p);
    assert(abs(icH) < tol, 'Test 3 FAIL: IC-H != 0 on diagonal');
    assert(abs(icL) < tol, 'Test 3 FAIL: IC-L != 0 on diagonal');
    fprintf('  Test 3 PASS: IC slacks = 0 on diagonal\n');

    % Test 4: IC slacks > 0 at heterogeneous benchmark
    [icH_bench, icL_bench] = exact_ic_slacks(0.9675, 0.9, p);
    assert(icH_bench > tol, 'Test 4 FAIL: IC-H not positive at benchmark');
    assert(icL_bench > tol, 'Test 4 FAIL: IC-L not positive at benchmark');
    fprintf('  Test 4 PASS: IC slacks positive at benchmark (0.9675,0.9)\n');

    % Test 5: FL(1,1) = 0 at Delta_FP
    pp = p;
    Delta_FP = compute_delta_fp(p);
    pp.muH = p.muL + Delta_FP;
    FL_fp = fl_polynomial(1, 1, pp);
    assert(abs(FL_fp) < tol * max(1, (p.gamma/2)*p.nH^2*p.s2L), 'Test 5 FAIL: FL(1,1) != 0 at Delta_FP');
    fprintf('  Test 5 PASS: FL(1,1) = 0 at Delta_FP = %.4f\n', Delta_FP);

    % Test 6: the benchmark cubic has an interior root at Delta=1
    pp2 = p;
    pp2.muH = p.muL + 1.0;  % Delta = 1
    [c3, c2, c1, c0] = cubic_coeffs(pp2);
    % The symmetric FOC should equal -b(α)*G(α)/T³
    % We verify that the cubic root at Delta=1 indeed gives G≈0
    r = roots([c3, c2, c1, c0]);
    r = r(abs(imag(r)) < 1e-10 & real(r) > 0 & real(r) < 1);
    assert(~isempty(r), 'Test 6 FAIL: no cubic root at Delta=1');
    G_root = polyval([c3, c2, c1, c0], r(1));
    assert(abs(G_root) < tol * max(1, max(abs([c3, c2, c1, c0]))), 'Test 6 FAIL: G(root) != 0');
    fprintf('  Test 6 PASS: cubic root at Delta=1, G(root)=%.2e\n', G_root);

    % Test 7: two interior roots and coexisting low-risk exclusion.
    two_root = p;
    two_root.nH = 3;
    two_root.nL = 6;
    two_root.gamma = 1;
    two_root.omegaH = 1;
    two_root.omegaL = 1;
    two_root.s2H = 59/50;
    two_root.s2L = 1;
    two_root.muL = 1;
    two_root.muH = two_root.muL + 51/50;
    [upper_rate, is_interior, n_roots, active_rates] = find_ne(two_root);
    assert(n_roots == 2 && is_interior && abs(upper_rate - 0.2) < tol, ...
           'Test 7 FAIL: the upper interior root should be 0.2.');
    assert(isequal(size(active_rates), [3, 1]) && ...
           norm(active_rates - [0; 0.1; 0.2], Inf) < tol, ...
           'Test 7 FAIL: expected active rates 0, 0.1 and 0.2.');

    % Full pooling is the planner optimum under equal welfare weights.
    assert(two_root.muH - two_root.muL < compute_delta_fp(two_root), ...
           'Test 7 FAIL: full pooling should satisfy low-risk IR.');
    W_pl = planner_welfare(1, 1, two_root);
    W_A = planner_welfare(0, 0, two_root);
    policy_rates = [upper_rate, active_rates(1)];
    rate_gaps_pp = 100 * (1 - policy_rates);
    W_market = arrayfun(@(z) planner_welfare(1, z, two_root), policy_rates);
    welfare_gaps_pct = 100 * (W_pl - W_market) / (W_pl - W_A);
    assert(norm(rate_gaps_pp - [80, 100], Inf) < tol, ...
           'Test 7 FAIL: expected contribution rate gaps of 80 and 100 percentage points.');
    assert(norm(welfare_gaps_pct - [15600/371, 3825/53], Inf) < tol, ...
           'Test 7 FAIL: expected welfare gaps rounding to 42 and 72 percent.');
    fprintf(['  Test 7 PASS. Larger root, then exit: contribution rate gaps %.0f and %.0f pp, ' ...
             'welfare gaps %.2f%% and %.2f%%\n'], rate_gaps_pp(1), rate_gaps_pp(2), welfare_gaps_pct(1), welfare_gaps_pct(2));

    comparison = table({'Larger root'; 'Exclusion'}, policy_rates(:), ...
        rate_gaps_pp(:), welfare_gaps_pct(:), 'VariableNames', ...
        {'MarketOutcome', 'MarketAlphaL', 'RateGapPP', 'WelfareLossPct'});
    example = struct('p', two_root, 'active_rates', active_rates, 'comparison', comparison);

    % Test 8: exportgraphics works
    fig = figure('Visible', 'off');
    plot([0,1], [0,1]);
    tmp = fullfile(outdir, '_preflight_test.pdf');
    try
        exportgraphics(fig, tmp, 'ContentType', 'vector');
        delete(tmp);
        fprintf('  Test 8 PASS: exportgraphics works\n');
    catch ME
        close(fig);
        error('Test 8 FAIL: exportgraphics error: %s', ME.message);
    end
    close(fig);

    fprintf('  ALL 8 PREFLIGHT TESTS PASSED\n\n');
end
