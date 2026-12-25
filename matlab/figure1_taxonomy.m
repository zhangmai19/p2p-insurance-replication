function results = figure1_taxonomy(p, outdir)
% figure1_taxonomy  Figure 1: Four planner regimes (2x2).
%   Feasible set filled via contourf mask on IR+IC grid.

    calibrations = {
        {1.00, 'Full pooling',             '(a)'}
        {2.50, 'Diagonal frontier',         '(b)'}
        {4.00, 'Exclusion',                 '(c)'}
        {2.00, 'Heterogeneous frontier',    '(d)'}
    };

    ir_color = [0.13, 0.37, 0.61];
    N = p.Ngrid;
    aH_vec = linspace(0, 1, N);
    aL_vec = linspace(0, 1, N);
    [AH, AL] = meshgrid(aH_vec, aL_vec);

    fig = figure('Color', 'w', 'Position', [50, 50, 1200, 1080]);
    tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    ax_handles = gobjects(4, 1);
    results = cell(4, 1);

    for panel = 1:4
        pp = p;
        mean_gap = calibrations{panel}{1};
        pp.muH = pp.muL + mean_gap;
        ptitle = calibrations{panel}{2};
        ptag = calibrations{panel}{3};

        % Grid evaluation
        feasible = false(N, N);
        IR_L = nan(N, N);
        for i = 1:N
            for j = 1:N
                [sH, sL] = ir_slacks(AH(i,j), AL(i,j), pp);
                IR_L(i,j) = sL;
                [icH, icL] = exact_ic_slacks(AH(i,j), AL(i,j), pp);
                feasible(i,j) = (sH >= -p.tol) && (sL >= -p.tol) ...
                             && (icH >= -p.tol) && (icL >= -p.tol);
            end
        end

        % Planner optimum
        ps = planner_solve(pp);
        aH_ref = ps.cone_optimum.alphaH;
        aL_ref = ps.cone_optimum.alphaL;
        fprintf('  %s: optimum (%.4f, %.4f)\n', ptitle, aH_ref, aL_ref);

        % --- Plot ---
        ax = nexttile(tl, panel);
        ax_handles(panel) = ax;
        hold(ax, 'on');

        % Feasible set: grid-based fill (clean, complete, no polygon edge cases)
        F_shade = double(feasible);
        F_shade(~feasible) = NaN;
        contourf(ax, AH, AL, F_shade, [0.5, 1.5], 'LineColor', 'none');
        colormap(ax, [0.90, 0.93, 0.98]);

        % IR-L frontier
        contour(ax, AH, AL, IR_L, [0, 0], '-', 'Color', ir_color, 'LineWidth', 1.8);

        % IC diagonal
        plot(ax, [0, 1], [0, 1], '-.', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 0.8);

        % Planner optimum
        plot(ax, aH_ref, aL_ref, 'o', 'MarkerSize', 9, ...
             'MarkerFaceColor', [0.80, 0.20, 0.20], 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);

        xlim(ax, [0, 1]);  ylim(ax, [0, 1]);
        xticks(ax, 0:0.2:1);  yticks(ax, 0:0.2:1);
        xlabel(ax, '\alpha_H');  ylabel(ax, '\alpha_L');
        title(ax, sprintf('%s %s (\\Delta = %.2f)', ptag, ptitle, mean_gap), 'FontSize', 11);
        grid(ax, 'on');
        set(ax, 'FontName', 'Times New Roman', 'FontSize', 10, 'Layer', 'top');

        results{panel} = struct('muL', pp.muL, 'muH', pp.muH, 'mean_gap', mean_gap, ...
            'aH_ref', aH_ref, 'aL_ref', aL_ref, 'title', ptitle);
    end

    title(tl, 'Four planner regimes under independent risks', ...
          'FontName', 'Times New Roman', 'FontSize', 13);

    % Shared legend in dedicated southern outer tile
    h_ir = plot(ax_handles(4), NaN, NaN, '-', 'Color', ir_color, 'LineWidth', 1.8);
    h_p = plot(ax_handles(4), NaN, NaN, 'o', 'MarkerSize', 8, ...
        'MarkerFaceColor', [0.80, 0.20, 0.20], 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
    leg = legend(ax_handles(4), [h_ir, h_p], {'Binding IR-L', 'Planner optimum'}, ...
        'Orientation', 'horizontal', 'FontName', 'Times New Roman', 'FontSize', 9);
    leg.Layout.Tile = 'south';
    set(leg, 'Box', 'off');

    % Verify that all four plotting rectangles share equal width and height
    drawnow;
    pos = zeros(4, 4);
    for panel = 1:4
        pos(panel, :) = ax_handles(panel).InnerPosition;
        fprintf('  Panel %d InnerPosition: [%.5f, %.5f, %.5f, %.5f]\n', ...
                panel, pos(panel, 1), pos(panel, 2), pos(panel, 3), pos(panel, 4));
    end
    max_w_diff = max(abs(pos(:, 3) - pos(1, 3)));
    max_h_diff = max(abs(pos(:, 4) - pos(1, 4)));
    assert(max_w_diff < 1e-3 && max_h_diff < 1e-3, ...
        'Figure 1 panels do not have equal dimensions (dw=%.4g, dh=%.4g).', ...
        max_w_diff, max_h_diff);

    fname = fullfile(outdir, 'figure1_taxonomy.pdf');
    exportgraphics(fig, fname, 'ContentType', 'vector');
    fprintf('  -> %s (equal panel sizes verified: dw=%.2e, dh=%.2e)\n', ...
            fname, max_w_diff, max_h_diff);
end
