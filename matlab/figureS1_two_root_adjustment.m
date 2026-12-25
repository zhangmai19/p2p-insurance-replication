function figureS1_two_root_adjustment(example, outdir)
% Optional supplementary figure for the two positive roots in Section 6.2.
% Distinguishes the projected drift at z = 0 from the interior drift limit.
    p = example.p;
    [c3, c2, c1, c0] = cubic_coeffs(p);
    rates = example.active_rates;
    z = linspace(0, 0.30, 401);
    % Interior drift. The projected drift at the zero endpoint is zero.
    b = p.nH + (p.nL - 1)*z;
    total = p.nH + p.nL*z;
    drift = -b.*polyval([c3, c2, c1, c0], z)./total.^3;
    drift_right_limit = drift(1);

    fig = figure('Color', 'w', 'Position', [100, 100, 680, 425]);
    hold on;
    % Subtle vertical separator at the unstable interior root
    xline(rates(2), '--', 'Color', [0.65, 0.65, 0.65], 'LineWidth', 1.0);
    yline(0, ':', 'Color', [0.40, 0.40, 0.40]);

    % Interior drift curve on (0, 0.30] and open limit marker at z -> 0+
    h_drift = plot(z(2:end), drift(2:end), 'Color', [0.13, 0.37, 0.61], 'LineWidth', 2);
    h_limit = plot(0, drift_right_limit, 'o', 'Color', [0.13, 0.37, 0.61], ...
        'MarkerFaceColor', 'w', 'MarkerSize', 6, 'LineWidth', 1.4);
    plot([0, 0], [0, drift_right_limit], ':', 'Color', [0.13, 0.37, 0.61], 'LineWidth', 1.0);

    % Projected equilibrium at z = 0 and attracting interior root z_+ = 0.20
    h_proj = plot(0, 0, 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
    h_attract = plot(rates(3), 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6);
    h_unstable = plot(rates(2), 0, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 7, 'LineWidth', 1.2);

    xlabel('Common low-risk rate z');
    ylabel('Rate adjustment dz/dt');
    xlim([-0.015, 0.30]);
    xticks([0, reshape(rates(2:3), 1, []), 0.30]);
    set(gca, 'FontName', 'Times New Roman', 'LineWidth', 0.8);
    legend([h_drift, h_limit, h_proj, h_attract, h_unstable], ...
        {'Interior drift (z > 0)', 'Right-hand limit as z \rightarrow 0^+', ...
         'Projected drift at z = 0 (attracting)', 'Attracting interior Nash rate', ...
         'Unstable Nash rate (basin boundary)'}, ...
        'Location', 'southwest', 'Box', 'off');
    grid on;

    fname = fullfile(outdir, 'figureS1_two_root_adjustment.pdf');
    exportgraphics(fig, fname, 'ContentType', 'vector');
    fprintf('  -> %s (projected drift at z=0: 0; right-hand interior limit: %.6f)\n', ...
            fname, drift_right_limit);
end
