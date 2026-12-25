function out = generate_all_figures(include_two_root_figure, include_local_multiplicity_check)
% generate_all_figures  Single entry point for all figures, tables, and checks.
%
%   generate_all_figures
%       Runs all core stages (preflight, cone regression, Figures 1--3,
%       comparative statics, Tables 1, 2, and S1) PLUS the optional
%       supplementary two-root drift figure (figureS1_two_root_adjustment.pdf)
%       and the local multiplicity verification near (20,20)
%       (candidate_local_multiplicity.csv).
%
%   generate_all_figures(include_two_root_figure, include_local_multiplicity_check)
%       Overrides the two optional logical switches explicitly, e.g.
%       generate_all_figures(false, false) runs only the core manuscript
%       figures and tables.
%
%   Recommended environment: MATLAB R2022b or later (base MATLAB).
%   Set the MATLAB Current Folder to matlab/ before running.

    if nargin < 1 || isempty(include_two_root_figure)
        include_two_root_figure = true;
    end
    if nargin < 2 || isempty(include_local_multiplicity_check)
        include_local_multiplicity_check = true;
    end

    close all;

    script_dir = fileparts(mfilename('fullpath'));
    if ~isempty(script_dir)
        addpath(script_dir);
    end
    outdir = fullfile(script_dir, 'figures_output_revision');
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    diary_file = fullfile(outdir, 'console_log.txt');
    if exist(diary_file, 'file'), delete(diary_file); end
    diary(diary_file);
    diary on;
    cleanup_diary = onCleanup(@() diary('off'));

    fprintf('=== P2P insurance figures, numerical tables, and verification ===\n');
    fprintf('Started: %s\n', datestr(now));
    fprintf('MATLAB:  %s\n', version);
    fprintf('OS:      %s\n', computer);
    fprintf('Folder:  %s\n', pwd);
    fprintf('Switches: include_two_root_figure=%d, include_local_multiplicity_check=%d\n', ...
            logical(include_two_root_figure), logical(include_local_multiplicity_check));

    % Benchmark parameters
    p = struct();
    p.nH = 20;   p.nL = 20;
    p.gamma  = 2;
    p.omegaH = 1;  p.omegaL = 1;
    p.muL = 1.00;  p.muH = 1.50;
    p.s2L = 1.00;  p.s2H = 4.00;
    p.Ngrid = 401;
    p.tol   = 1e-10;

    fprintf('Parameters: nH=%d, nL=%d, gamma=%.1f, sigma_L^2=%.1f, sigma_H^2=%.1f\n\n', ...
            p.nH, p.nL, p.gamma, p.s2L, p.s2H);

    % Stage 0: Preflight
    fprintf('--- Stage 0: Preflight ---\n');
    tic;
    two_root_example = preflight(p, outdir);
    fprintf('  [%.1f s]\n\n', toc);

    % Stage 1: Historical cone regression and the mean shift used in Figure 1
    fprintf('--- Stage 1: Cone-IC Regression ---\n');
    tic;
    cone_vals = {[2,3], [0.5,3], [1,5], [1,3]};
    cone_expected = [1,1,-102.5; 0.69,0.69,-81.86975; 1,0,-144.0; 0.9675,0.9,-82.78165546];
    pp_reg = p;
    for panel = 1:4
        pp_reg.muL = cone_vals{panel}(1);
        pp_reg.muH = cone_vals{panel}(2);
        aH = cone_expected(panel,1);
        aL = cone_expected(panel,2);
        W = planner_welfare(aH, aL, pp_reg);
        assert(abs(W - cone_expected(panel,3)) < 1e-6, 'Cone regression panel %d failed', panel);
        shift = p.muL - pp_reg.muL;
        shifted = pp_reg;
        shifted.muH = shifted.muH + shift;
        shifted.muL = shifted.muL + shift;
        weighted_size = pp_reg.nH*pp_reg.omegaH + pp_reg.nL*pp_reg.omegaL;
        assert(abs(planner_welfare(aH, aL, shifted) - W + weighted_size*shift) < p.tol, ...
            'Common mean shift check failed for panel %d.', panel);
    end
    fprintf('  Cone-IC regression: ALL 4 PANELS PASS\n');
    fprintf('  [%.1f s]\n\n', toc);

    % Stage 2: Figure 1 — Taxonomy (tiled layout with shared southern legend)
    fprintf('--- Stage 2: Figure 1 (four regimes) ---\n');
    tic;
    fig1_results = figure1_taxonomy(p, outdir);
    save(fullfile(outdir, 'stage2_fig1.mat'), 'fig1_results');
    fprintf('  [%.1f s]\n\n', toc);

    % Stage 3: Figure 2 — Geometry
    fprintf('--- Stage 3: Figure 2 (planner geometry) ---\n');
    tic;
    fig2_results = figure2_geometry(p, outdir);
    save(fullfile(outdir, 'stage3_fig2.mat'), 'fig2_results');
    fprintf('  [%.1f s]\n\n', toc);

    % Stage 4: Figure 3 — Wedge
    fprintf('--- Stage 4: Figure 3 (participation wedge) ---\n');
    tic;
    fig3_results = figure3_wedge(p, outdir);
    save(fullfile(outdir, 'stage4_fig3.mat'), 'fig3_results');
    fprintf('  [%.1f s]\n\n', toc);

    % Stage 5: Comparative statics
    fprintf('--- Stage 5: Comparative statics ---\n');
    cs = check_comparative_statics(p);
    save(fullfile(outdir, 'stage5_cs.mat'), 'cs');
    fprintf('\n');

    % Stage 6: Core numerical tables (Tables 1, 2, S1, two-root CSV, Figure 3 CSV)
    fprintf('--- Stage 6: Numerical tables ---\n');
    revision_tables = export_revision_tables(p, fig1_results, fig3_results, two_root_example, outdir);
    fprintf('\n');

    % Optional Stage 7a: Supplementary two-root drift figure
    if include_two_root_figure
        fprintf('--- Stage 7a: Supplementary two-root drift figure ---\n');
        tic;
        figureS1_two_root_adjustment(two_root_example, outdir);
        fprintf('  [%.1f s]\n\n', toc);
    end

    % Optional Stage 7b: Local multiplicity candidate check near (20,20)
    local_multiplicity = [];
    if include_local_multiplicity_check
        fprintf('--- Stage 7b: Local multiplicity check near (20,20) ---\n');
        tic;
        local_multiplicity = check_local_multiplicity(p, outdir);
        save(fullfile(outdir, 'stage7_local_multiplicity.mat'), 'local_multiplicity');
        fprintf('  [%.1f s]\n\n', toc);
    end

    % Manifest and summary
    manifest_file = fullfile(outdir, 'manifest.mat');
    timestamp = datestr(now);
    v = version();
    save(manifest_file, 'p', 'fig1_results', 'fig2_results', 'fig3_results', 'cs', ...
        'revision_tables', 'two_root_example', 'local_multiplicity', ...
        'include_two_root_figure', 'include_local_multiplicity_check', ...
        'timestamp', 'v');

    fid = fopen(fullfile(outdir, 'summary.txt'), 'w');
    fprintf(fid, 'P2P insurance figures, numerical tables, and verification\n');
    fprintf(fid, 'MATLAB: %s\n', v);
    fprintf(fid, 'Platform: %s\n', computer);
    fprintf(fid, 'Timestamp: %s\n', timestamp);
    fprintf(fid, 'Core outputs: 3 main-text PDFs and 5 numerical CSV files.\n');
    fprintf(fid, 'Supplementary two-root figure enabled: %d\n', logical(include_two_root_figure));
    fprintf(fid, 'Local multiplicity check enabled: %d\n', logical(include_local_multiplicity_check));
    fclose(fid);

    fprintf('Manifest saved to %s\n', manifest_file);
    fprintf('Console log: %s\n', diary_file);
    fprintf('=== All requested outputs generated. ===\n');
    fprintf('Finished: %s\n', datestr(now));

    if nargout > 0
        out = struct('p', p, 'fig1_results', {fig1_results}, ...
            'fig2_results', fig2_results, 'fig3_results', fig3_results, ...
            'cs', cs, 'revision_tables', revision_tables, ...
            'two_root_example', two_root_example, ...
            'local_multiplicity', local_multiplicity, 'outdir', outdir);
    end
    clear cleanup_diary;
end

% =========================================================================
function cs = check_comparative_statics(p)
    base = p;
    base.muH = p.muL + 1.0;
    Delta_ref = 1.0;
    neL0 = find_ne(base);
    h = 1e-2;

    pp = base; pm = base;
    pp.muH = base.muH + h; pm.muH = base.muH - h;
    dD_val = (find_ne(pp) - find_ne(pm)) / (2 * h);

    pp = base; pm = base;
    pp.gamma = base.gamma + h; pm.gamma = base.gamma - h;
    dg_val = (find_ne(pp) - find_ne(pm)) / (2 * h);

    pp = base; pm = base;
    pp.s2H = base.s2H + h; pm.s2H = base.s2H - h;
    dsH_val = (find_ne(pp) - find_ne(pm)) / (2 * h);

    pp = base; pm = base;
    pp.s2L = base.s2L + h; pm.s2L = base.s2L - h;
    dsL_val = (find_ne(pp) - find_ne(pm)) / (2 * h);

    fprintf('  d(alpha_L)/d(Delta)  = %+.6f  d(alpha_L)/d(gamma)  = %+.6f\n', dD_val, dg_val);
    fprintf('  d(alpha_L)/d(s2H)    = %+.6f  d(alpha_L)/d(s2L)    = %+.6f\n', dsH_val, dsL_val);

    eps_Delta = Delta_ref / neL0 * dD_val;
    eps_gamma = p.gamma / neL0 * dg_val;
    eps_s2H   = p.s2H / neL0 * dsH_val;
    eps_s2L   = p.s2L / neL0 * dsL_val;
    fprintf('  Elasticities: eps_Delta=%.2f, eps_gamma=%.2f, eps_s2H=%.2f, eps_s2L=%.2f\n', ...
            eps_Delta, eps_gamma, eps_s2H, eps_s2L);

    assert(dD_val < 0);  assert(dg_val > 0);
    assert(dsH_val < 0);  assert(dsL_val > 0);
    fprintf('  ALL SIGNS VERIFIED\n');

    cs = struct('neL0', neL0, 'h', h, ...
        'd_Delta', dD_val, 'd_gamma', dg_val, 'd_s2H', dsH_val, 'd_s2L', dsL_val, ...
        'eps_Delta', eps_Delta, 'eps_gamma', eps_gamma, ...
        'eps_s2H', eps_s2H, 'eps_s2L', eps_s2L);
end
