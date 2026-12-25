function result = check_benchmark()
% check_benchmark  Run two numerical checks without graphics or file output.
%   From the repository root, run addpath('matlab') followed by
%   result = check_benchmark(). The first case matches the baseline row
%   of Table 2. The second case has three active equilibrium rates.

    p = struct('nH', 20, 'nL', 20, 'muH', 3, 'muL', 1, ...
        's2H', 4, 's2L', 1, 'gamma', 2, 'omegaH', 1, 'omegaL', 1, ...
        'Ngrid', 401, 'tol', 1e-10);

    plan = planner_solve(p);
    [market, ~, ~, rates] = find_ne(p);
    assert(isscalar(rates) && market == 0, 'Unexpected market outcome.');
    aH = plan.cone_optimum.alphaH;
    aL = plan.cone_optimum.alphaL;
    surplus = plan.cone_W - plan.W_A;
    assert(surplus > 0, 'Planner surplus must be positive.');
    loss = 100 * (plan.cone_W - planner_welfare(1, market, p)) / surplus;
    assert(max(abs([aH, aL] - [0.967410, 0.900758])) < 1e-5, ...
        'Benchmark planner rates differ from the reference values.');
    assert(abs(loss - 21.82750) < 1e-4, 'Unexpected benchmark welfare loss.');

    q = p;
    q.nH = 3;
    q.nL = 6;
    q.gamma = 1;
    q.s2H = 59/50;
    q.muH = q.muL + 51/50;
    [~, ~, ~, alternative_rates] = find_ne(q);
    assert(numel(alternative_rates) == 3 && ...
        norm(alternative_rates(:) - [0; 0.1; 0.2], inf) < q.tol, ...
        'Unexpected equilibrium rates in the two-root example.');

    result = struct('parameters', p, 'planner_rates', [aH, aL], ...
        'market_rates', [1, market], 'welfare_loss_pct', loss, ...
        'two_root_low_rates', alternative_rates);
    fprintf('Planner (H, L) = (%.4f, %.4f)   Market (H, L) = (1, 0)\n', aH, aL);
    fprintf('Welfare loss = %.2f%% of planner surplus over autarky\n', loss);
    fprintf('Two-root example, low-risk rates = %s\n', mat2str(alternative_rates', 4));
end
