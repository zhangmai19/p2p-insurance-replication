function local_results = check_local_multiplicity(p, outdir)
% check_local_multiplicity  Independent MATLAB verification near the 40-member
%   benchmark: holds n = 40, gamma = 2, (sigma_H^2, sigma_L^2) = (4, 1), and
%   equal welfare weights fixed; compares (n_H, n_L) = (20, 20) and (17, 23)
%   across Delta in {2.000, 2.001, 2.002}.
%
%   Checks performed at full double precision for every case and equilibrium:
%     1. Planner optimum via planner_solve(pp) (and Corollary 4.14 agreement
%        with (1,1) when Delta <= Delta_FP), both IR slacks, both exact IC
%        slacks, and strictly positive welfare denominator W_pl - W_A.
%     2. All cubic roots of G(z) = 0 in (0,1) plus independent boundary check
%        at z = 0, cubic residuals |G(z)|, G(0), G'(0), and G'(z).
%     3. Full-interval global best-response certification over [0,1] (grid +
%        fminbnd + closed-form y = a/(a+b) check + both endpoints 0 and 1)
%        for BOTH high-risk and low-risk participants.
%     4. Numerical computation of the (17,23) upper root-merger endpoint
%        where G(z) = G'(z) = 0.
%
%   Saves unrounded results to candidate_local_multiplicity.csv and a
%   formatted full-precision summary to candidate_local_multiplicity_report.txt.

    specs = [
        20, 20, 2.000;
        20, 20, 2.001;
        17, 23, 2.000;
        17, 23, 2.001;
        17, 23, 2.002
    ];

    rows = cell(0, 21);
    for k = 1:size(specs, 1)
        pp = p;
        pp.nH = specs(k, 1);
        pp.nL = specs(k, 2);
        delta = specs(k, 3);
        pp.muL = 1.0;
        pp.muH = pp.muL + delta;

        % --- Planner optimum & full IR / exact-IC / denominator checks ---
        delta_fp = compute_delta_fp(pp);
        ps = planner_solve(pp);
        aH_pl = ps.cone_optimum.alphaH;
        aL_pl = ps.cone_optimum.alphaL;
        W_pl  = ps.cone_W;

        if delta <= delta_fp + pp.tol
            W_fp = planner_welfare(1, 1, pp);
            assert(abs(aH_pl - 1) < 1e-6 && abs(aL_pl - 1) < 1e-6 && ...
                   abs(W_pl - W_fp) < 1e-9 * max(1, abs(W_fp)), ...
                'Planner solver disagreed with Corollary 4.14 full pooling at (%d,%d), Delta=%.3f.', ...
                pp.nH, pp.nL, delta);
            aH_pl = 1.0;
            aL_pl = 1.0;
            W_pl  = W_fp;
        end

        [sH_pl, sL_pl]   = ir_slacks(aH_pl, aL_pl, pp);
        [icH_pl, icL_pl] = exact_ic_slacks(aH_pl, aL_pl, pp);
        assert(sH_pl >= -pp.tol && sL_pl >= -pp.tol, ...
            'Planner IR check failed at (%d,%d), Delta=%.3f (sH=%.3e, sL=%.3e).', ...
            pp.nH, pp.nL, delta, sH_pl, sL_pl);
        assert(icH_pl >= -pp.tol && icL_pl >= -pp.tol, ...
            'Planner exact-IC check failed at (%d,%d), Delta=%.3f (icH=%.3e, icL=%.3e).', ...
            pp.nH, pp.nL, delta, icH_pl, icL_pl);

        W_A = planner_welfare(0, 0, pp);
        denom = W_pl - W_A;
        assert(denom > pp.tol, ...
            'Nonpositive planner surplus denominator at (%d,%d), Delta=%.3f (denom=%.3e).', ...
            pp.nH, pp.nL, delta, denom);

        % --- Cubic G(z) and all active equilibrium candidates ---
        [c3, c2, c1, c0] = cubic_coeffs(pp);
        g0 = c0;
        gp0 = c1;

        raw_roots = roots([c3, c2, c1, c0]);
        interior_roots = sort(real(raw_roots(abs(imag(raw_roots)) < 1e-10 & ...
            real(raw_roots) > 1e-12 & real(raw_roots) < 1 - 1e-12)));

        % Check z = 0 independently over [0,1] for low-risk type
        [brL0_ok, ~, ~] = check_full_interval_br(0.0, 1.0, 0.0, 'L', pp);
        assert(brL0_ok == (c0 >= -1e-12), ...
            'Zero-boundary BR check disagreed with sign of G(0)=%.3e at (%d,%d), Delta=%.3f.', ...
            c0, pp.nH, pp.nL, delta);

        candidates = interior_roots(:);
        if brL0_ok
            candidates = [0.0; candidates]; %#ok<AGROW>
        end

        % Cross-check candidate list against find_ne
        [~, ~, ~, ne_rates] = find_ne(pp);
        assert(numel(candidates) == numel(ne_rates) && ...
               max(abs(sort(candidates(:)) - sort(ne_rates(:)))) < 1e-10, ...
            'Candidate root list disagreed with find_ne at (%d,%d), Delta=%.3f.', ...
            pp.nH, pp.nL, delta);

        for r_idx = 1:numel(candidates)
            z = candidates(r_idx);

            % Full-interval global best-response certification for BOTH types
            [brH_ok, brH_gap, brH_a_opt] = check_full_interval_br(1.0, 1.0, z, 'H', pp);
            [brL_ok, brL_gap, brL_a_opt] = check_full_interval_br(z,   1.0, z, 'L', pp);
            assert(brH_ok, ...
                'High-risk full-interval BR failed at (%d,%d), Delta=%.3f, z=%.8f (opt=%.8f, gap=%.3e).', ...
                pp.nH, pp.nL, delta, z, brH_a_opt, brH_gap);
            assert(brL_ok, ...
                'Low-risk full-interval BR failed at (%d,%d), Delta=%.3f, z=%.8f (opt=%.8f, gap=%.3e).', ...
                pp.nH, pp.nL, delta, z, brL_a_opt, brL_gap);

            if z > 0
                g_res = abs(polyval([c3, c2, c1, c0], z));
                assert(g_res < 1e-10 * max(1, max(abs([c3, c2, c1, c0]))), ...
                    'Cubic residual too large (%.3e) at (%d,%d), Delta=%.3f, z=%.8f.', ...
                    g_res, pp.nH, pp.nL, delta, z);
                gp_z = polyval([3*c3, 2*c2, c1], z);
                if gp_z > pp.tol
                    stability = 'attracting';
                elseif gp_z < -pp.tol
                    stability = 'unstable';
                else
                    stability = 'nonhyperbolic';
                end
            else
                g_res = abs(c0);
                gp_z = c1;
                if c0 > pp.tol || (abs(c0) <= pp.tol && c1 > pp.tol)
                    stability = 'attracting';
                elseif c0 < -pp.tol || (abs(c0) <= pp.tol && c1 < -pp.tol)
                    stability = 'repelling_from_right';
                else
                    stability = 'nonhyperbolic';
                end
            end

            W_ne = planner_welfare(1.0, z, pp);
            surplus_ne = W_ne - W_A;
            loss_pct = 100.0 * (W_pl - W_ne) / denom;

            rows(end+1, :) = { ...
                pp.nH, pp.nL, delta, delta_fp, ...
                aH_pl, aL_pl, sH_pl, sL_pl, icH_pl, icL_pl, ...
                z, stability, g0, gp0, g_res, gp_z, ...
                brH_gap, brL_gap, denom, surplus_ne, loss_pct}; %#ok<AGROW>

            fprintf('  (%d,%d) Delta=%.3f | pl=(%.8f,%.8f) | z=%.8f [%s] | loss=%.8f%% | BRgap=(%.1e,%.1e)\n', ...
                pp.nH, pp.nL, delta, aH_pl, aL_pl, z, stability, loss_pct, brH_gap, brL_gap);
        end
    end

    % --- Compute (17,23) upper root-merger endpoint where G(z) = G'(z) = 0 ---
    pp17_base = p;
    pp17_base.nH = 17; pp17_base.nL = 23;
    pp17_base.muL = 1.0;
    pp17_base.muH = pp17_base.muL + pp17_base.gamma * pp17_base.s2L;
    [cb3, cb2, cb1, ~] = cubic_coeffs(pp17_base);
    % Along G(z, Delta(z)) = 0, the merger satisfies partial G / partial z = 0.
    % Directly solve this condition to avoid loss of precision near the flat
    % maximum of Delta(z). At the entry cutoff, G(z) = N(z) and
    % G(z, Delta) = N(z) + (Delta - Delta_entry) * D(z), with D(z) > 0.
    N = @(z) ((cb3*z + cb2)*z + cb1)*z;
    D = @(z) pp17_base.nH^2 + pp17_base.nH*pp17_base.nL*z;
    slope = @(z) (3*cb3*z + 2*cb2)*z + cb1 ...
        - N(z)*pp17_base.nH*pp17_base.nL/D(z);
    z_merge = fzero(slope, [0, 0.2], optimset('TolX', 1e-14, 'Display', 'off'));
    delta_merge = pp17_base.gamma*pp17_base.s2L - N(z_merge)/D(z_merge);
    pp17 = pp17_base;
    pp17.muH = pp17.muL + delta_merge;
    [cm3, cm2, cm1, cm0] = cubic_coeffs(pp17);
    g_merge_res  = abs(polyval([cm3, cm2, cm1, cm0], z_merge));
    gp_merge_res = abs(polyval([3*cm3, 2*cm2, cm1], z_merge));
    assert(g_merge_res < 1e-11 && gp_merge_res < 1e-8, ...
        'Upper root-merger residual check failed (|G|=%.3e, |G''|=%.3e).', g_merge_res, gp_merge_res);
    fprintf('  (17,23) upper root merger: Delta_max = %.14f at z_merge = %.14f (|G|=%.2e, |G''|=%.2e)\n', ...
            delta_merge, z_merge, g_merge_res, gp_merge_res);

    tbl = cell2table(rows, 'VariableNames', ...
        {'nH', 'nL', 'Delta', 'DeltaFP', ...
         'PlannerAlphaH', 'PlannerAlphaL', 'IRSlackH', 'IRSlackL', 'ICSlackH', 'ICSlackL', ...
         'MarketAlphaL', 'Stability', 'G0', 'Gp0', 'CubicResidual', 'GpAtZ', ...
         'BRGapH', 'BRGapL', 'PlannerSurplusDenom', 'MarketSurplus', 'WelfareLossPct'});

    local_results = struct( ...
        'table', tbl, ...
        'delta_merge_17_23', delta_merge, ...
        'z_merge_17_23', z_merge, ...
        'g_merge_res', g_merge_res, ...
        'gp_merge_res', gp_merge_res);

    if nargin >= 2 && ~isempty(outdir)
        out_csv = fullfile(outdir, 'candidate_local_multiplicity.csv');
        writetable(tbl, out_csv);
        out_txt = fullfile(outdir, 'candidate_local_multiplicity_report.txt');
        fid = fopen(out_txt, 'w');
        fprintf(fid, 'Full-precision local multiplicity verification report\n');
        fprintf(fid, '=====================================================\n');
        for i = 1:height(tbl)
            fprintf(fid, '(%2d,%2d) Delta=%.3f | Delta_FP=%.12f | pl=(%.12f, %.12f) | IR=(%.3e, %.3e) IC=(%.3e, %.3e)\n', ...
                tbl.nH(i), tbl.nL(i), tbl.Delta(i), tbl.DeltaFP(i), ...
                tbl.PlannerAlphaH(i), tbl.PlannerAlphaL(i), ...
                tbl.IRSlackH(i), tbl.IRSlackL(i), tbl.ICSlackH(i), tbl.ICSlackL(i));
            fprintf(fid, '        z=%.12f [%s] | G(0)=%.6f G''(0)=%.6f | |G(z)|=%.3e G''(z)=%.6f\n', ...
                tbl.MarketAlphaL(i), tbl.Stability{i}, tbl.G0(i), tbl.Gp0(i), ...
                tbl.CubicResidual(i), tbl.GpAtZ(i));
            fprintf(fid, '        SurplusPl=%.12f SurplusNE=%.12f | Loss=%.12f%% | BRGapH=%.3e BRGapL=%.3e\n\n', ...
                tbl.PlannerSurplusDenom(i), tbl.MarketSurplus(i), tbl.WelfareLossPct(i), tbl.BRGapH(i), tbl.BRGapL(i));
        end
        fprintf(fid, '(17,23) upper merger: Delta_max = %.14f at z_merge = %.14f (|G|=%.3e, |G''|=%.3e)\n', ...
            delta_merge, z_merge, g_merge_res, gp_merge_res);
        fclose(fid);
        fprintf('  -> %s\n', out_csv);
        fprintf('  -> %s\n', out_txt);
    end
end

% =========================================================================
function [ok, gap, a_opt] = check_full_interval_br(a_star, alphaH, alphaL, k_type, p)
% check_full_interval_br  Certify global unilateral optimality over [0,1]
%   (including endpoints 0 and 1) for a participant of type k_type facing
%   all other participants fixed at (alphaH, alphaL).
%   Combines dense grid search, fminbnd refinement, and the exact
%   y = a/(a+b) closed-form solution under independence.

    % 1. Dense grid including both endpoints 0 and 1
    a_grid = linspace(0, 1, 2001);
    u_grid = zeros(size(a_grid));
    for i = 1:numel(a_grid)
        u_grid(i) = deviation_utility(a_grid(i), alphaH, alphaL, k_type, p);
    end
    [u_max_grid, idx_max] = max(u_grid);
    a_grid_best = a_grid(idx_max);

    % 2. Local fminbnd refinement around grid maximizer
    lo = max(0, a_grid_best - 0.01);
    hi = min(1, a_grid_best + 0.01);
    a_fmin = fminbnd(@(a) -deviation_utility(a, alphaH, alphaL, k_type, p), ...
        lo, hi, optimset('TolX', 1e-13, 'Display', 'off'));
    u_fmin = deviation_utility(a_fmin, alphaH, alphaL, k_type, p);

    % 3. Exact analytical best response in y = a/(a+b) under independence
    if strcmp(k_type, 'H')
        b = (p.nH - 1)*alphaH + p.nL*alphaL;
        C = p.nL*alphaL*(p.muL - p.muH);
        S = (p.nH - 1)*alphaH^2*p.s2H + p.nL*alphaL^2*p.s2L;
        s2_k = p.s2H;
    else
        b = p.nH*alphaH + (p.nL - 1)*alphaL;
        C = p.nH*alphaH*(p.muH - p.muL);
        S = p.nH*alphaH^2*p.s2H + (p.nL - 1)*alphaL^2*p.s2L;
        s2_k = p.s2L;
    end
    if b > 0
        y_unc = (b*s2_k - C/p.gamma) / (b^2*s2_k + S);
        y_opt = min(max(y_unc, 0.0), 1.0/(1.0 + b));
        a_ana = b*y_opt / (1.0 - y_opt);
    else
        a_ana = a_star;
    end
    u_ana = deviation_utility(a_ana, alphaH, alphaL, k_type, p);

    % 4. Explicit endpoints and candidate utility
    u0    = deviation_utility(0.0, alphaH, alphaL, k_type, p);
    u1    = deviation_utility(1.0, alphaH, alphaL, k_type, p);
    u_can = deviation_utility(a_star, alphaH, alphaL, k_type, p);

    [u_best, best_idx] = max([u_max_grid, u_fmin, u_ana, u0, u1]);
    a_list = [a_grid_best, a_fmin, a_ana, 0.0, 1.0];
    a_opt = a_list(best_idx);

    scale = max(1.0, max(abs([u_best, u_can, u0, u1])));
    tol = 1e-10 * scale;
    gap = max(0.0, u_best - u_can);
    ok = (gap <= tol);
end
