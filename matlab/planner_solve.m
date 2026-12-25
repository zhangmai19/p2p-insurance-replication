function result = planner_solve(p)
% planner_solve  Planner optimum with full boundary search.
%
%   result = planner_solve(p)
%
%   Returns a struct with BOTH cone and exact-IC optima.
%   Computes the cone optimum without IC prefiltering, then asserts exact
%   IC at that point and equality with the IC-filtered optimum. A failed
%   assertion stops execution.
%
%   Scan the cone upper frontier under the benchmark weight ordering.
%   Include the upper endpoint at alpha_H=1 and refine the best interior
%   grid point before checking exact IC.

    tol = p.tol;
    W_A = autarky_welfare(p);

    % --- Pre-allocate ---
    result = struct();
    result.p = p;
    result.W_A = W_A;

    % --- Corners ---
    corners = {[1,1], [1,0], [0,0]};
    corner_names = {'full_pooling', 'corner_10', 'autarky'};
    W_best_cone = -inf;
    W_best_exact = -inf;
    best_cone = struct('alphaH', NaN, 'alphaL', NaN, 'method', 'none');
    best_exact = struct('alphaH', NaN, 'alphaL', NaN, 'method', 'none');

    for c = 1:3
        aH = corners{c}(1);  aL = corners{c}(2);
        [sH, sL] = ir_slacks(aH, aL, p);
        if sH >= -tol && sL >= -tol
            W = planner_welfare(aH, aL, p);
            % Cone optimum (no IC prefiltering)
            if W > W_best_cone
                W_best_cone = W;
                best_cone.alphaH = aH;  best_cone.alphaL = aL;
                best_cone.method = corner_names{c};
            end
            % Exact-IC optimum
            [icH, icL] = exact_ic_slacks(aH, aL, p);
            if icH >= -tol && icL >= -tol && W > W_best_exact
                W_best_exact = W;
                best_exact.alphaH = aH;  best_exact.alphaL = aL;
                best_exact.method = corner_names{c};
            end
        end
    end

    % --- Scan the upper frontier, including the slice at alpha_H=1 ---
    N_frontier = 2001;
    aH_vec = [linspace(0.001, 0.999, N_frontier), 1];
    for i = 1:numel(aH_vec)
        aH = aH_vec(i);
        aL_root = find_frontier_alphaL(aH, p);
        if isnan(aL_root) || aL_root <= 0 || aL_root > aH
            continue;
        end
        W = planner_welfare(aH, aL_root, p);
        % Cone optimum (no IC prefiltering)
        if W > W_best_cone
            W_best_cone = W;
            best_cone.alphaH = aH;  best_cone.alphaL = aL_root;
            best_cone.method = 'frontier';
        end
        % Exact-IC optimum (with IC check)
        [icH, icL] = exact_ic_slacks(aH, aL_root, p);
        if icH >= -tol && icL >= -tol && W > W_best_exact
            W_best_exact = W;
            best_exact.alphaH = aH;  best_exact.alphaL = aL_root;
            best_exact.method = 'frontier';
        end
    end

    if strcmp(best_cone.method, 'frontier')
        step = aH_vec(2) - aH_vec(1);
        left = max(0, best_cone.alphaH - step);
        right = min(1, best_cone.alphaH + step);
        aH = fminbnd(@(x) -frontier_welfare(x, p), left, right, ...
            optimset('TolX', 1e-11, 'Display', 'off'));
        [W, aL] = frontier_welfare(aH, p);
        if W > W_best_cone
            W_best_cone = W;
            best_cone = struct('alphaH', aH, 'alphaL', aL, 'method', 'frontier_refined');
            [icH, icL] = exact_ic_slacks(aH, aL, p);
            if icH >= -tol && icL >= -tol && W > W_best_exact
                W_best_exact = W;
                best_exact = best_cone;
            end
        end
    end

    % --- Assert exact IC at cone optimum ---
    [icH_cone, icL_cone] = exact_ic_slacks(best_cone.alphaH, best_cone.alphaL, p);
    cone_ic_ok = (icH_cone >= -tol) && (icL_cone >= -tol);

    % --- Welfare comparison ---
    welfare_gap = abs(W_best_cone - W_best_exact);
    welfare_match = welfare_gap < tol * max(1, abs(W_best_cone));

    % --- Assemble result ---
    result.cone_optimum = best_cone;
    result.cone_W = W_best_cone;
    result.cone_icH = icH_cone;
    result.cone_icL = icL_cone;
    result.cone_ic_ok = cone_ic_ok;

    result.exact_optimum = best_exact;
    result.exact_W = W_best_exact;
    result.exact_icH = NaN;  % by definition IC holds at exact optimum
    result.exact_icL = NaN;

    result.welfare_gap = welfare_gap;
    result.welfare_match = welfare_match;

    % Assert exact IC under the benchmark assumptions
    assert(cone_ic_ok, ...
        'planner_solve: cone optimum (%.4f,%.4f) violates exact IC: (%.2e, %.2e)', ...
        best_cone.alphaH, best_cone.alphaL, icH_cone, icL_cone);
    assert(welfare_match, ...
        'planner_solve: cone W=%.8f vs exact W=%.8f (gap=%.2e)', ...
        W_best_cone, W_best_exact, welfare_gap);
end

function [W, alphaL] = frontier_welfare(alphaH, p)
    alphaL = find_frontier_alphaL(alphaH, p);
    if isnan(alphaL)
        alphaL = 0;
    end
    W = planner_welfare(alphaH, alphaL, p);
end

function W_A = autarky_welfare(p)
    UH0 = autarky_utility('H', p);
    UL0 = autarky_utility('L', p);
    W_A = p.nH * p.omegaH * UH0  +  p.nL * p.omegaL * UL0;
end
