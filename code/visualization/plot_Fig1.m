function plot_Fig1()
% PLOT_FIG1 - Figure 1: The cardiac duty cycle converges on 1/e in
%   healthy hearts and deviates with pathological aging
%
%   Panel a: ΔCDC from the theoretical optimum (1/e) across the adult
%     lifespan, by clinical group. Individual subjects shown as
%     semi-transparent dots; linear regression with 95% CI shading
%     per group. The near-zero slope in healthy controls vs the
%     positive slopes in clinical groups is the core finding.
%
%   Panel b: Diastolic duration (ms) across the adult
%     lifespan, by clinical group. Derived from subject-level median
%     CDC and HR as: diastole = RR × (1 − CDC), where RR = 60000/HR.
%
% Linear regression was chosen over LOESS because the healthy control
% group (N = 1,165) is drawn from databases with coarse or bimodal age
% distributions (Fantasia: bimodal at ~26/~74 yr; Autonomic Aging:
% age-range midpoints), causing LOESS to overfit to cluster structure.
% OLS regression with 95% CI bands is robust to uneven age density and
% transparently communicates uncertainty (wider bands for smaller N).
%
% Data source: hierarchical_results.mat (via analyze_hierarchical_model.m)
%
% Publication formatting: double-column (183 mm), bold lowercase
%   panel labels outside axes, 7-pt tick labels, no sgtitle.
%
% Tom Froese, OIST Embodied Cognitive Science Unit

    paths = config();
    inv_e = 1 / exp(1);

    %% ================================================================
    %  LOAD DATA
    %  ================================================================

    S = load(fullfile(paths.results, 'hierarchical_results.mat'), ...
             'all_data', 'group_modes', 'group_mode_cis', 'inv_e');
    D = S.all_data;

    % Bootstrap mode results (order: HC, NPE, PE — matches analyze_hierarchical_model)
    group_modes    = S.group_modes;
    group_mode_cis = S.group_mode_cis;

    % Derived quantities
    D.delta_CDC = D.CDC - inv_e;              % deviation from optimum
    D.RR_ms     = 60000 ./ D.HR;              % RR interval (ms)
    D.Dias_ms   = D.RR_ms .* (1 - D.CDC);    % diastolic duration (ms)

    % Group masks
    is_hc   = D.Group == 'HealthyControl';
    is_npe   = D.Group == 'NonPathECG';
    is_pe = D.Group == 'PathECG';

    n_hc   = sum(is_hc);
    n_npe   = sum(is_npe);
    n_pe = sum(is_pe);

    fprintf('Figure 1 — data loaded:\n');
    fprintf('  Healthy Control:   N = %s\n', format_comma(n_hc));
    fprintf('  Patients (non-pathological ECG): N = %s\n', format_comma(n_npe));
    fprintf('  Patients (pathological ECG):      N = %s\n', format_comma(n_pe));
    fprintf('  Total:             N = %s\n', format_comma(height(D)));

    %% ================================================================
    %  COLOUR SCHEME (consistent across all main figures)
    %  ================================================================

    col_hc   = [0.20 0.55 0.85];   % Blue  — verified healthy volunteers
    col_npe   = [0.25 0.70 0.35];   % Green — Patients (non-pathological ECG)
    col_pe = [0.85 0.25 0.20];   % Red   — pathological

    colors = [col_hc; col_npe; col_pe];
    masks  = {is_hc, is_npe, is_pe};
    ns     = [n_hc, n_npe, n_pe];

    % Legend labels for panel (a): n, mode, 95% CI, 1/e containment
    % The thermodynamic prediction concerns the most probable state (mode),
    % not the mean. Labels report the bootstrap mode with CI.
    group_names = {'Healthy Control', 'Patients (non-pathological ECG)', 'Patients (pathological ECG)'};
    labels_a = cell(3, 1);
    for g = 1:3
        m  = group_modes(g);
        lo = group_mode_cis(g, 1);
        hi = group_mode_cis(g, 2);
        in_ci = inv_e >= lo && inv_e <= hi;
        if in_ci
            ci_note = ', 1/\ite\rm \in CI';
        else
            ci_note = '';
        end
        % Two-line format keeps the legend within panel width given the
        % long group labels (group name + n on line 1; mode + CI on line 2).
        labels_a{g} = sprintf('%s (\\itn\\rm = %s)\nmode: %.3f [%.3f, %.3f]%s', ...
            group_names{g}, format_comma(ns(g)), m, lo, hi, ci_note);
    end

    % Legend labels for panel (b): n only (diastole panel)
    labels_b = { ...
        sprintf('Healthy Control (\\itn\\rm = %s)', format_comma(n_hc)), ...
        sprintf('Patients (non-pathological ECG) (\\itn\\rm = %s)', format_comma(n_npe)), ...
        sprintf('Patients (pathological ECG) (\\itn\\rm = %s)', format_comma(n_pe))};

    %% ================================================================
    %  FIGURE SETUP
    %  ================================================================
    %  Publication double-column width: 183 mm.
    %  Two panels, slightly taller for clean bottom-legend space.

    fig_w_cm = 18.3;
    fig_h_cm = 8.4;

    fig = figure('Color', 'w', 'Units', 'centimeters', ...
        'Position', [2 5 fig_w_cm fig_h_cm]);

    % Font sizes
    ax_fs    = 7.0;  % tick labels
    lab_fs   = 8.0;  % axis labels
    panel_fs = 10.5; % panel labels (a, b, c)

    % Scatter aesthetics
    alpha_dot = 0.08;
    dot_size  = 3;

    % Shared axis limits
    age_lim = [15 95];
    xfit = linspace(age_lim(1), age_lim(2), 300)';

    %% ================================================================
    %  PANEL (a): ΔCDC from optimal (1/e) vs Age
    %  ================================================================

    ax1 = subplot(1, 3, 1);
    hold on; box on;

    % Individual scatter — back-to-front so HC visible on top
    scatter(D.Age(is_pe), D.delta_CDC(is_pe), dot_size, ...
        col_pe, 'filled', 'MarkerFaceAlpha', alpha_dot, ...
        'HandleVisibility', 'off');
    scatter(D.Age(is_npe), D.delta_CDC(is_npe), dot_size, ...
        col_npe, 'filled', 'MarkerFaceAlpha', alpha_dot, ...
        'HandleVisibility', 'off');
    scatter(D.Age(is_hc), D.delta_CDC(is_hc), dot_size, ...
        col_hc, 'filled', 'MarkerFaceAlpha', alpha_dot * 2.5, ...
        'HandleVisibility', 'off');

    % Reference line at ΔCDC = 0 (CDC = 1/e)
    yline(0, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
    text(age_lim(2) - 1, -0.008, '1/\ite reference', ...
        'FontSize', ax_fs, 'Color', [0.3 0.3 0.3], ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');

    % Linear regression with 95% CI per group
    h_lines = gobjects(3, 1);
    for g = 1:3
        mask = masks{g};
        mdl = fitlm(D.Age(mask), D.delta_CDC(mask));
        [yfit, ci] = predict(mdl, xfit, 'Alpha', 0.05);

        fill([xfit; flipud(xfit)], [ci(:,1); flipud(ci(:,2))], ...
            colors(g,:), 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');

        h_lines(g) = plot(xfit, yfit, '-', 'Color', colors(g,:) * 0.8, ...
            'LineWidth', 2.0);
    end

    xlim(age_lim);
    ylim([-0.08 0.12]);
    xlabel('Age (years)', 'FontSize', lab_fs);
    ylabel('\DeltaCDC from 1/\ite', 'FontSize', lab_fs);
    set(ax1, 'FontSize', ax_fs, 'LineWidth', 0.5, ...
        'TickDir', 'out', 'TickLength', [0.02 0.02]);

    % Legend at bottom of panel (a)
    leg1 = legend(h_lines, labels_a, 'Location', 'southwest', ...
        'FontSize', 5.8, 'Box', 'on');
    set(leg1, 'Color', 'w', 'EdgeColor', 'k', 'FontSize', 5.8);
    leg1.ItemTokenSize = [9 6];

    text(-0.14, 1.08, '\bfa', 'Units', 'normalized', ...
        'FontSize', panel_fs, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top');

    hold off;

    %% ================================================================
    %  PANEL (b): Electrical diastole, RR - RT (ms) vs Age
    %  ================================================================

    ax2 = subplot(1, 3, 2);
    hold on; box on;

    % Individual scatter
    scatter(D.Age(is_pe), D.Dias_ms(is_pe), dot_size, ...
        col_pe, 'filled', 'MarkerFaceAlpha', alpha_dot, ...
        'HandleVisibility', 'off');
    scatter(D.Age(is_npe), D.Dias_ms(is_npe), dot_size, ...
        col_npe, 'filled', 'MarkerFaceAlpha', alpha_dot, ...
        'HandleVisibility', 'off');
    scatter(D.Age(is_hc), D.Dias_ms(is_hc), dot_size, ...
        col_hc, 'filled', 'MarkerFaceAlpha', alpha_dot * 2.5, ...
        'HandleVisibility', 'off');

    % Linear regression with 95% CI per group
    h_lines2 = gobjects(3, 1);
    for g = 1:3
        mask = masks{g};
        mdl = fitlm(D.Age(mask), D.Dias_ms(mask));
        [yfit, ci] = predict(mdl, xfit, 'Alpha', 0.05);

        fill([xfit; flipud(xfit)], [ci(:,1); flipud(ci(:,2))], ...
            colors(g,:), 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');

        h_lines2(g) = plot(xfit, yfit, '-', 'Color', colors(g,:) * 0.8, ...
            'LineWidth', 2.0);

        beta = mdl.Coefficients.Estimate(2);
        p_val = mdl.Coefficients.pValue(2);
        fprintf('  Panel b — %s: slope = %+.2f ms/yr, p = %.2e\n', ...
            labels_b{g}, beta, p_val);
    end

    xlim(age_lim);
    xlabel('Age (years)', 'FontSize', lab_fs);
    ylabel('Electrical diastole, RR - RT (ms)', 'FontSize', lab_fs);
    set(ax2, 'FontSize', ax_fs, 'LineWidth', 0.5, ...
        'TickDir', 'out', 'TickLength', [0.02 0.02]);

    leg2 = legend(h_lines2, labels_b, ...
        'Location', 'northeast', 'FontSize', 5.8, 'Box', 'off');
    leg2.ItemTokenSize = [9 6];

    % Panel label
    text(-0.18, 1.08, '\bfb', 'Units', 'normalized', ...
        'FontSize', panel_fs, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top');

    hold off;

    %% ================================================================
    %  PANEL (c): Heart rate (bpm) vs Age
    %  ================================================================

    ax3 = subplot(1, 3, 3);
    hold on; box on;

    scatter(D.Age(is_pe), D.HR(is_pe), dot_size, ...
        col_pe, 'filled', 'MarkerFaceAlpha', alpha_dot, ...
        'HandleVisibility', 'off');
    scatter(D.Age(is_npe), D.HR(is_npe), dot_size, ...
        col_npe, 'filled', 'MarkerFaceAlpha', alpha_dot, ...
        'HandleVisibility', 'off');
    scatter(D.Age(is_hc), D.HR(is_hc), dot_size, ...
        col_hc, 'filled', 'MarkerFaceAlpha', alpha_dot * 2.5, ...
        'HandleVisibility', 'off');

    h_lines3 = gobjects(3, 1);
    for g = 1:3
        mask = masks{g};
        mdl = fitlm(D.Age(mask), D.HR(mask));
        [yfit, ci] = predict(mdl, xfit, 'Alpha', 0.05);

        fill([xfit; flipud(xfit)], [ci(:,1); flipud(ci(:,2))], ...
            colors(g,:), 'FaceAlpha', 0.12, 'EdgeColor', 'none', ...
            'HandleVisibility', 'off');

        h_lines3(g) = plot(xfit, yfit, '-', 'Color', colors(g,:) * 0.8, ...
            'LineWidth', 2.0);
    end

    xlim(age_lim);
    ylim([35 145]);
    xlabel('Age (years)', 'FontSize', lab_fs);
    ylabel('Heart rate (bpm)', 'FontSize', lab_fs);
    set(ax3, 'FontSize', ax_fs, 'LineWidth', 0.5, ...
        'TickDir', 'out', 'TickLength', [0.02 0.02]);

    text(-0.18, 1.08, '\bfc', 'Units', 'normalized', ...
        'FontSize', panel_fs, 'FontWeight', 'bold', ...
        'VerticalAlignment', 'top');

    hold off;

    %% ================================================================
    %  LAYOUT AND SAVE
    %  ================================================================

    set(ax1, 'Position', [0.070 0.165 0.260 0.725]);
    set(ax2, 'Position', [0.395 0.165 0.255 0.725]);
    set(ax3, 'Position', [0.715 0.165 0.255 0.725]);

    out_pdf = fullfile(paths.figures, 'Fig1_cdc_aging.pdf');
    out_png = fullfile(paths.figures, 'Fig1_cdc_aging.png');
    out_fig = fullfile(paths.figures, 'Fig1_cdc_aging.fig');

    save_large_figure(fig, out_pdf, out_png, out_fig, fig_w_cm, fig_h_cm);

    fprintf('\nFigure 1 saved.\n');

    %% ================================================================
    %  SUMMARY STATISTICS (for legend / Methods)
    %  ================================================================

    fprintf('\n--- Summary for figure legend ---\n');
    fprintf('Total subjects: N = %s\n', format_comma(height(D)));
    fprintf('  HC:   N = %5s, age %d-%d yr\n', format_comma(n_hc), ...
        round(min(D.Age(is_hc))), round(max(D.Age(is_hc))));
    fprintf('  NPE:  N = %5s, age %d-%d yr\n', format_comma(n_npe), ...
        round(min(D.Age(is_npe))), round(max(D.Age(is_npe))));
    fprintf('  PE:   N = %5s, age %d-%d yr\n', format_comma(n_pe), ...
        round(min(D.Age(is_pe))), round(max(D.Age(is_pe))));

    fprintf('\nDiastole summary (ms):\n');
    for g = 1:3
        m = masks{g};
        fprintf('  %-20s  %.0f +/- %.0f ms\n', ...
            group_names{g}, ...
            mean(D.Dias_ms(m)), std(D.Dias_ms(m)));
    end
end


%% ========================================================================
%  HELPERS
%  ========================================================================

function save_large_figure(fig, out_pdf, out_png, out_fig, w_cm, h_cm)
% SAVE_LARGE_FIGURE - Save figure with many graphic objects without crashing
%
% For figures with large scatter plots (>10k points), MATLAB's painters
% renderer and savefig serialize every point as a vector element, consuming
% gigabytes of memory and often hanging the process.
%
% Strategy:
%   PNG: exportgraphics (raster, always safe)
%   PDF: exportgraphics with ContentType 'image' (raster-in-PDF wrapper,
%        avoids the painters memory explosion while producing a PDF file
%        that embeds at 300 dpi — sufficient for main figures)
%   FIG: skipped for large figures (the .fig format stores all graphic
%        objects and can itself become multi-GB)

    set(fig, 'PaperUnits', 'centimeters');
    set(fig, 'PaperSize', [w_cm h_cm]);
    set(fig, 'PaperPosition', [0 0 w_cm h_cm]);

    % PNG — raster, always safe
    exportgraphics(fig, out_png, 'Resolution', 300);
    fprintf('  Saved: %s (raster, 300 dpi)\n', out_png);

    % PDF — raster-in-PDF (avoids painters memory explosion)
    exportgraphics(fig, out_pdf, 'ContentType', 'image', 'Resolution', 300);
    fprintf('  Saved: %s (raster-in-PDF, 300 dpi)\n', out_pdf);

    % FIG — skip for large figures
    fprintf('  Skipped: %s (too many graphic objects for .fig format)\n', out_fig);

    close(fig);
end


function s = format_comma(n)
    s = num2str(n);
    if n >= 1000
        idx = length(s) - 2;
        while idx > 1
            s = [s(1:idx-1) ',' s(idx:end)];
            idx = idx - 3;
        end
    end
end