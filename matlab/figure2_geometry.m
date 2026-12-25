function fig2_results = figure2_geometry(p, outdir)
% figure2_geometry  Figure 2: Planner geometry vs market outcome at Delta=2.
%   Exact IR/IC feasible set, cone upper frontier, and both allocations.

    pp = p;
    pp.muH = p.muL + 2.0;

    % Planner
    ps = planner_solve(pp);
    aH_P = ps.cone_optimum.alphaH;
    aL_P = ps.cone_optimum.alphaL;

    % Decentralized
    [neL, ~, ~, active_rates] = find_ne(pp);
    assert(isscalar(active_rates) && neL == 0, ...
        'Figure 2 requires a unique active equilibrium at (1,0).');

    % Grid evaluation for feasible-set fill (contourf, no polygon edge cases)
    Ng = p.Ngrid;
    aHg = linspace(0, 1, Ng);
    aLg = linspace(0, 1, Ng);
    [AHg, ALg] = meshgrid(aHg, aLg);
    feasible = false(Ng, Ng);
    for i = 1:Ng
        for j = 1:Ng
            [sH, sL] = ir_slacks(AHg(i,j), ALg(i,j), pp);
            [icH, icL] = exact_ic_slacks(AHg(i,j), ALg(i,j), pp);
            feasible(i,j) = (sH >= -p.tol) && (sL >= -p.tol) ...
                         && (icH >= -p.tol) && (icL >= -p.tol);
        end
    end
    F_shade = double(feasible);
    F_shade(~feasible) = NaN;

    % Upper endpoint of each cone-feasible vertical slice, including alpha_H=1.
    aH_scan = linspace(0, 1, 501)';
    aL_frontier = zeros(size(aH_scan));
    for i = 2:numel(aH_scan)
        aL_root = find_frontier_alphaL(aH_scan(i), pp);
        if ~isnan(aL_root)
            aL_frontier(i) = aL_root;
        end
    end

    % --- Plot ---
    fig = figure('Color', 'w', 'Position', [100, 100, 680, 620]);
    hold on;

    % Layer 0: Feasible set fill (contourf grid, no polygon artifacts)
    contourf(AHg, ALg, F_shade, [0.5, 1.5], 'LineColor', 'none');
    colormap(gca, [0.90, 0.93, 0.98]);

    % Layer 1: cone upper frontier, which includes a diagonal segment.
    plot(aH_scan, aL_frontier, '-', ...
         'Color', [0.13, 0.37, 0.61], 'LineWidth', 2.5);
    idx_l = round(numel(aH_scan) / 2);
    text(aH_scan(idx_l) + 0.02, aL_frontier(idx_l) - 0.06, ...
         'Cone upper frontier', 'FontSize', 9, ...
         'Color', [0.13, 0.37, 0.61], 'FontName', 'Times New Roman');

    % Layer 2: IC diagonal (subtle reference)
    plot([0, 1], [0, 1], ':', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.0);
    text(0.43, 0.36, '\alpha_H=\alpha_L', 'FontSize', 8, ...
         'Color', [0.50, 0.50, 0.50], 'Rotation', 45, 'FontName', 'Times New Roman');

    % Layer 3: Planner optimum (prominent)
    plot(aH_P, aL_P, 'o', 'MarkerSize', 13, ...
         'MarkerFaceColor', [0.80, 0.20, 0.20], 'MarkerEdgeColor', 'k', 'LineWidth', 1.0);
    text(aH_P - 0.05, aL_P + 0.04, sprintf('planner  (%.2f, %.2f)', aH_P, aL_P), ...
         'FontSize', 9, 'Color', [0.55, 0.05, 0.05], 'FontName', 'Times New Roman', ...
         'HorizontalAlignment', 'right');

    % Layer 4: Market equilibrium (distinct shape)
    plot(1, 0, '^', 'MarkerSize', 11, ...
         'MarkerFaceColor', [0.45, 0.45, 0.45], 'MarkerEdgeColor', 'k', 'LineWidth', 1.0);
    text(0.96, 0.07, 'market  (1, 0)', 'FontSize', 9, ...
         'Color', [0.30, 0.30, 0.30], 'HorizontalAlignment', 'right', ...
         'FontName', 'Times New Roman');

    % Layer 5: connector between the two institutions' allocations.
    plot([aH_P, 1], [aL_P, 0], '--', 'Color', [0.35, 0.35, 0.35], 'LineWidth', 1.6);

    % Axes (small margin keeps boundary markers and labels inside the canvas)
    xlim([0, 1.02]);  ylim([0, 1.02]);
    xticks(0:0.2:1);  yticks(0:0.2:1);
    xlabel('\alpha_H  (high-risk contribution rate)', 'FontName', 'Times New Roman', 'FontSize', 11);
    ylabel('\alpha_L  (low-risk contribution rate)', 'FontName', 'Times New Roman', 'FontSize', 11);
    title('Planner versus decentralized outcome at \Delta = 2', ...
          'FontName', 'Times New Roman', 'FontSize', 12, 'FontWeight', 'normal');
    grid on;
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 10, 'Layer', 'top');

    fname = fullfile(outdir, 'figure2_geometry.pdf');
    exportgraphics(fig, fname, 'ContentType', 'vector');
    fprintf('  -> %s\n', fname);
    fprintf('  Planner: (%.4f, %.4f), Market: (1, 0)\n', aH_P, aL_P);

    fig2_results = struct('aH_P', aH_P, 'aL_P', aL_P, ...
        'aH_NE', 1, 'aL_NE', neL, 'Delta', 2.0, ...
        'aH_frontier', aH_scan, 'aL_frontier', aL_frontier);
end
