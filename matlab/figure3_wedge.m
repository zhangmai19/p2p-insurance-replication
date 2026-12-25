function fig3_results = figure3_wedge(p, outdir)
% figure3_wedge  Figure 3: Participation wedge and welfare cost.
%
%   Layout:
%   - Welfare loss ylabel simplified; formula in caption only
%   - Peak marker at Delta=2 with "max 21.8%"
%   - Delta=2 callout: "participation gap = 0.90"
%   - 60/40 panel split
%   - Threshold labels once at top

    Delta_FP = compute_delta_fp(p);
    Delta_entry = p.gamma * p.s2L;

    % Continuous Delta grid
    Delta_vec = [linspace(0, 1.5, 76)'; ...
                 linspace(1.51, 1.84, 34)'; ...
                 linspace(1.86, 1.99, 14)'; ...
                 linspace(2.01, 2.15, 15)'; ...
                 linspace(2.2, 3.0, 41)'];
    Delta_extra = [0; Delta_FP; Delta_entry; 3.0];
    Delta_vec = unique([Delta_vec; Delta_extra]);
    Delta_vec = Delta_vec(:);
    nD = length(Delta_vec);

    alphaL_P = nan(nD, 1);  alphaH_P = nan(nD, 1);
    alphaL_NE = nan(nD, 1);
    active_NE_count = zeros(nD, 1);
    W_P = nan(nD, 1);  W_NE = nan(nD, 1);
    W_A_vec = nan(nD, 1);

    for k = 1:nD
        Delta = Delta_vec(k);
        pp = p;
        pp.muH = p.muL + Delta;
        W_A_vec(k) = autarky_welfare_sub(pp);

        ps = planner_solve(pp);
        alphaH_P(k) = ps.cone_optimum.alphaH;
        alphaL_P(k) = ps.cone_optimum.alphaL;
        W_P(k) = ps.cone_W;

        [alphaL_NE(k), ~, ~, active_rates] = find_ne(pp);
        active_NE_count(k) = numel(active_rates);
        assert(active_NE_count(k) == 1, ...
            'Figure 3 requires one active equilibrium at Delta=%.2f.', Delta);
        W_NE(k) = planner_welfare(1, alphaL_NE(k), pp);

        if mod(k, 30) == 0 || k == 1 || k == nD
            fprintf('    Delta sweep: %d/%d (Delta=%.2f)\n', k, nD, Delta);
        end
    end

    surplus_P = W_P - W_A_vec;
    welfare_loss_pct = 100 * (W_P - W_NE) ./ surplus_P;

    % Assertions before plotting
    [~, idx_verify] = min(abs(Delta_vec - Delta_entry));
    assert(alphaL_NE(idx_verify) < 1e-6, ...
        'alpha_L^NE should be 0 at entry threshold');
    fprintf('  Verify: alpha_L^NE=0 at Delta=%.4f  OK\n', Delta_vec(idx_verify));

    [~, idx0] = min(abs(Delta_vec - 0));
    fprintf('  Delta=0: alpha_L^NE=%.4f, welfare_loss=%.4f%%\n', ...
            alphaL_NE(idx0), welfare_loss_pct(idx0));

    [peak_loss, idx_peak] = max(welfare_loss_pct);
    assert(idx_peak == idx_verify, 'The benchmark peak should occur at the entry cutoff.');
    fprintf('  Welfare loss at Delta=2: %.2f%% (peak)\n', peak_loss);

    % --- Plot ---
    fig = figure('Color', 'w', 'Position', [100, 100, 800, 900]);

    % Upper panel: participation (60% height)
    ax1 = subplot('Position', [0.12, 0.42, 0.82, 0.52]);
    hold on;

    x_fill = [Delta_vec; flipud(Delta_vec)];
    y_fill = [alphaL_P; flipud(alphaL_NE)];
    fill(x_fill, y_fill, [0.85, 0.88, 0.92], 'EdgeColor', 'none', ...
         'FaceAlpha', 0.5);

    h1 = plot(Delta_vec, alphaL_P, '-', 'Color', [0.13, 0.37, 0.61], 'LineWidth', 2.2);
    h2 = plot(Delta_vec, alphaL_NE, '-', 'Color', [0.80, 0.40, 0.15], 'LineWidth', 2.2);
    h3 = plot(Delta_vec, alphaH_P, '--', 'Color', [0.30, 0.55, 0.75], 'LineWidth', 1.2);

    plot([0, 3], [1, 1], ':', 'Color', [0.50, 0.30, 0.10], 'LineWidth', 0.7);
    text(2.8, 0.97, '\alpha_H^{NE}=1 (Thm 5.1)', 'FontSize', 8, ...
         'Color', [0.50, 0.30, 0.10], 'HorizontalAlignment', 'right', ...
         'FontName', 'Times New Roman');

    % Thresholds — labeled at top only
    xline(Delta_FP, ':', 'Color', [0.25, 0.25, 0.25], 'LineWidth', 1.3);
    xline(Delta_entry, '--', 'Color', [0.40, 0.40, 0.40], 'LineWidth', 1.0);
    text(Delta_FP - 0.02, 1.03, '\Delta_{FP}=15/8', 'FontSize', 8, ...
         'Color', [0.25, 0.25, 0.25], 'HorizontalAlignment', 'right', ...
         'FontName', 'Times New Roman');
    text(Delta_entry + 0.02, 1.03, '\Delta_{entry}=2', 'FontSize', 8, ...
         'Color', [0.40, 0.40, 0.40], 'FontName', 'Times New Roman');

    % Participation gap callout at Delta=2
    [~, idx2] = min(abs(Delta_vec - 2.0));
    gap_val = alphaL_P(idx2) - alphaL_NE(idx2);
    plot([2.0, 2.0], [0, alphaL_P(idx2)], '-', 'Color', [0.4, 0.4, 0.4], 'LineWidth', 0.8);
    text(2.05, alphaL_P(idx2)/2, sprintf('gap = %.2f', gap_val), ...
         'FontSize', 8, 'Color', [0.35, 0.35, 0.35], 'FontName', 'Times New Roman');

    ylabel('\alpha', 'FontName', 'Times New Roman', 'FontSize', 11);
    title('(a) Planner vs. decentralized participation', ...
          'FontName', 'Times New Roman', 'FontSize', 11, 'FontWeight', 'normal');
    lgd = legend([h1, h2, h3], ...
          {'$\alpha_L^{\mathrm{pl}}$ (planner)', '$\alpha_L^{\mathrm{NE}}$ (market)', ...
           '$\alpha_H^{\mathrm{pl}}$ (planner)'}, ...
          'Location', 'southwest', 'Interpreter', 'latex', 'FontSize', 9);
    set(lgd, 'Box', 'off');
    xlim([0, 3]);  ylim([0, 1.08]);
    grid on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 10, 'Layer', 'top', ...
        'XTickLabel', []);  % hide x-labels, shared with lower

    % Lower panel: welfare loss (40% height)
    ax2 = subplot('Position', [0.12, 0.10, 0.82, 0.28]);
    hold on;

    plot(Delta_vec, welfare_loss_pct, '-', 'Color', [0.15, 0.15, 0.15], 'LineWidth', 2.0);
    yline(0, '-', 'Color', [0.35, 0.35, 0.35], 'LineWidth', 0.8);

    % Threshold lines (no repeated labels)
    xline(Delta_FP, ':', 'Color', [0.25, 0.25, 0.25], 'LineWidth', 1.3);
    xline(Delta_entry, '--', 'Color', [0.40, 0.40, 0.40], 'LineWidth', 1.0);

    % Peak marker
    plot(Delta_vec(idx_peak), peak_loss, 'o', 'MarkerSize', 8, ...
         'MarkerFaceColor', [0.80, 0.20, 0.20], 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
    text(Delta_vec(idx_peak) + 0.05, peak_loss, sprintf('max %.2f%%', peak_loss), ...
         'FontSize', 9, 'Color', [0.60, 0.05, 0.05], 'FontName', 'Times New Roman');

    xlabel('\Delta = \mu_H - \mu_L', 'FontName', 'Times New Roman', 'FontSize', 11);
    ylabel('Welfare loss (% of planner surplus)', 'FontName', 'Times New Roman', 'FontSize', 11);
    title('(b) Pooling surplus lost under decentralization', ...
          'FontName', 'Times New Roman', 'FontSize', 11, 'FontWeight', 'normal');
    xlim([0, 3]);
    grid on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 10, 'Layer', 'top');

    linkaxes([ax1, ax2], 'x');

    % Export
    fname = fullfile(outdir, 'figure3_wedge.pdf');
    exportgraphics(fig, fname, 'ContentType', 'vector');
    fprintf('  -> %s\n', fname);

    fig3_results = struct('Delta_vec', Delta_vec, ...
        'alphaL_P', alphaL_P, 'alphaH_P', alphaH_P, ...
        'alphaL_NE', alphaL_NE, 'active_NE_count', active_NE_count, ...
        'W_P', W_P, 'W_NE', W_NE, 'W_A_vec', W_A_vec, ...
        'welfare_loss_pct', welfare_loss_pct, ...
        'peak_loss', peak_loss, 'peak_Delta', Delta_vec(idx_peak), ...
        'Delta_FP', Delta_FP, 'Delta_entry', Delta_entry);
end

function W_A = autarky_welfare_sub(p)
    UH0 = autarky_utility('H', p);
    UL0 = autarky_utility('L', p);
    W_A = p.nH * p.omegaH * UH0  +  p.nL * p.omegaL * UL0;
end
