function plot_comparison(Results, MaxFEs, optimizers, save_figs, fig_dir)
%% PLOT_COMPARISON  (fast version - downsampled, no per-line alpha)
%
%  Fig 1 - mean ± std              (semilogy)
%  Fig 2 - median + IQR            (semilogy)
%  Fig 3 - best-of-all-runs        (semilogy)
%  Fig 4 - all individual runs     (heavy - downsampled to 300 pts/line)
%  Fig 5 - manual boxplot + jitter (final weights)

    if nargin < 2 || isempty(MaxFEs),     MaxFEs     = size(Results(1).Weights_History,1); end
    if nargin < 3 || isempty(optimizers), optimizers = {Results.name};                    end
    if nargin < 4, save_figs = false;                end
    if nargin < 5, fig_dir   = '';                   end

    PLOT_FIG4 = true;            % set false to skip the per-run plot entirely
    N_PLOT_FINE = 500;           % downsampling for figs 1-3
    N_PLOT_RUNS = 300;           % downsampling for fig  4

    % --- Resolve output directory (no mkdir('') warning) ---
    if isempty(fig_dir)
        out_dir = pwd;
    elseif exist(fig_dir, 'dir')
        out_dir = fullfile(pwd, fig_dir);
    else
        [ok, msg] = mkdir(fig_dir);
        if ok
            out_dir = fullfile(pwd, fig_dir);
        else
            warning('plot_comparison: mkdir failed (%s) - saving to pwd', msg);
            out_dir = pwd;
        end
    end
    if save_figs
        fprintf('  [plot_comparison] output dir: %s\n', out_dir);
    end

    % --- Common data ---
    n      = numel(Results);
    colors = lines(n);
    fes    = (1:MaxFEs)';

    idx_fine = round(linspace(1, MaxFEs, min(MaxFEs, N_PLOT_FINE)));
    idx_runs = round(linspace(1, MaxFEs, min(MaxFEs, N_PLOT_RUNS)));
    fes_fine = fes(idx_fine);
    fes_runs = fes(idx_runs);

    Hs     = cell(n, 1);
    finals = cell(n, 1);
    for o = 1:n
        feas      = isfinite(Results(o).B_Weights);
        Hs{o}     = Results(o).Weights_History(:, feas)';   % Runs x MaxFEs
        finals{o} = Results(o).B_Weights(feas);
    end

    %% ============ FIGURE 1 - mean ± std ============
    fprintf('  [fig1] building...\n');
    fig1 = figure('Name', 'Mean convergence', 'Color', 'w', ...
                  'Position', [80 80 820 520]);
    ax1 = axes(fig1); hold(ax1, 'on'); grid(ax1, 'on'); box(ax1, 'on');
    for o = 1:n
        H = Hs{o};
        if isempty(H), continue; end
        Hd = H(:, idx_fine);
        m = mean(Hd, 1, 'omitnan');
        s = std(Hd, 0, 1, 'omitnan');
        fill(ax1, [fes_fine; flipud(fes_fine)], [m - s, fliplr(m + s)]', ...
             colors(o,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(ax1, fes_fine, m, 'Color', colors(o,:), 'LineWidth', 2, ...
             'DisplayName', optimizers{o});
    end
    set(ax1, 'YScale', 'log');
    xlabel(ax1, 'Function Evaluations (FEs)');
    ylabel(ax1, 'Mean best-so-far weight  (log scale)');
    title(ax1, 'Mean best-so-far weight vs FEs  (shaded = \pm 1 std)');
    legend(ax1, 'Location', 'northeast');
    if save_figs
        save_fig(fig1, out_dir, 'fig1_mean_convergence.png');
        close(fig1);
    end

    %% ============ FIGURE 2 - median + IQR ============
    fprintf('  [fig2] building...\n');
    fig2 = figure('Name', 'Median + IQR convergence', 'Color', 'w', ...
                  'Position', [100 100 820 520]);
    ax2 = axes(fig2); hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
    for o = 1:n
        H = Hs{o};
        if isempty(H), continue; end
        Hd  = H(:, idx_fine);
        med = median(Hd, 1, 'omitnan');
        q25 = zeros(1, numel(idx_fine));
        q75 = zeros(1, numel(idx_fine));
        for k = 1:numel(idx_fine)
            col = Hd(:, k);
            col = col(isfinite(col));
            if isempty(col)
                q25(k) = NaN; q75(k) = NaN;
            else
                q25(k) = q_lin(col, 0.25);
                q75(k) = q_lin(col, 0.75);
            end
        end
        fill(ax2, [fes_fine; flipud(fes_fine)], [q25, fliplr(q75)]', ...
             colors(o,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        plot(ax2, fes_fine, med, 'Color', colors(o,:), 'LineWidth', 2, ...
             'DisplayName', optimizers{o});
    end
    set(ax2, 'YScale', 'log');
    xlabel(ax2, 'Function Evaluations (FEs)');
    ylabel(ax2, 'Median best-so-far weight  (log scale)');
    title(ax2, 'Median best-so-far weight vs FEs  (shaded = inter-quartile range)');
    legend(ax2, 'Location', 'northeast');
    if save_figs
        save_fig(fig2, out_dir, 'fig2_median_convergence.png');
        close(fig2);
    end

    %% ============ FIGURE 3 - best-of-all-runs ============
    fprintf('  [fig3] building...\n');
    fig3 = figure('Name', 'Best-of-runs convergence', 'Color', 'w', ...
                  'Position', [120 120 820 520]);
    ax3 = axes(fig3); hold(ax3, 'on'); grid(ax3, 'on'); box(ax3, 'on');
    for o = 1:n
        H = Hs{o};
        if isempty(H), continue; end
        env = min(H(:, idx_fine), [], 1, 'omitnan');
        plot(ax3, fes_fine, env, 'Color', colors(o,:), 'LineWidth', 2, ...
             'DisplayName', optimizers{o});
    end
    set(ax3, 'YScale', 'log');
    xlabel(ax3, 'Function Evaluations (FEs)');
    ylabel(ax3, 'Best weight so far  (log scale)');
    title(ax3, 'Best-of-all-runs weight vs FEs');
    legend(ax3, 'Location', 'northeast');
    if save_figs
        save_fig(fig3, out_dir, 'fig3_best_convergence.png');
        close(fig3);
    end

    %% ============ FIGURE 4 - all individual runs (fast version) ============
    if PLOT_FIG4
        fprintf('  [fig4] building (downsampled to %d pts/line)...\n', N_PLOT_RUNS);
        fig4 = figure('Name', 'All runs', 'Color', 'w', ...
                      'Position', [140 140 900 320*n]);
        ax4 = gobjects(n, 1);
        for o = 1:n
            ax4(o) = subplot(n, 1, o);
            hold(ax4(o), 'on'); grid(ax4(o), 'on'); box(ax4(o), 'on');
            H = Hs{o};
            if ~isempty(H)
                Hd = H(:, idx_runs);
                % Pre-blended light grey (NO per-line alpha - this was the slow bit)
                plot(ax4(o), fes_runs, Hd, 'Color', [0.82 0.82 0.82]);
                plot(ax4(o), fes_runs, mean(Hd, 1, 'omitnan'), ...
                     'Color', colors(o,:), 'LineWidth', 2);
            end
            set(ax4(o), 'YScale', 'log');
            ylabel(ax4(o), 'weight');
            title(ax4(o), sprintf('%s  -  all feasible runs (grey) + mean (coloured)', ...
                                  optimizers{o}));
        end
        xlabel(ax4(end), 'Function Evaluations (FEs)');
        linkaxes(ax4, 'x');
        if save_figs
            save_fig(fig4, out_dir, 'fig4_all_runs.png');
            close(fig4);
        end
    else
        fprintf('  [fig4] skipped (PLOT_FIG4 = false)\n');
    end

    %% ============ FIGURE 5 - manual boxplot + jitter ============
    fprintf('  [fig5] building...\n');
    fig5 = figure('Name', 'Final weights', 'Color', 'w', ...
                  'Position', [160 160 720 480]);
    ax5 = axes(fig5); hold(ax5, 'on'); grid(ax5, 'on'); box(ax5, 'on');
    set(ax5, 'XTick', 1:n, 'XTickLabel', optimizers, 'XLim', [0.4, n+0.6]);

    for o = 1:n
        d = finals{o};
        d = d(isfinite(d));
        if isempty(d), continue; end
        d    = sort(d);
        q1   = q_lin(d, 0.25);
        q3   = q_lin(d, 0.75);
        med  = q_lin(d, 0.50);
        iqr_ = q3 - q1;
        lo_fence = q1 - 1.5*iqr_;
        hi_fence = q3 + 1.5*iqr_;
        inliers  = d(d >= lo_fence & d <= hi_fence);
        lo = min(inliers); hi = max(inliers);
        draw_box(ax5, o, q1, med, q3, lo, hi, colors(o,:));
        xjit = o + 0.20 * (rand(size(d)) - 0.5);
        scatter(ax5, xjit, d, 42, colors(o,:), 'filled', ...
                'MarkerFaceAlpha', 0.7, 'MarkerEdgeColor', 'k');
    end
    ylabel(ax5, 'Final best weight');
    title(ax5, 'Distribution of final best weight (per optimizer)');
    if save_figs
        save_fig(fig5, out_dir, 'fig5_boxplot.png');
        close(fig5);
    end
end

% =====================================================================
%                        LOCAL HELPERS
% =====================================================================

function q = q_lin(v, p)
%Q_LIN  Linear-interpolation quantile (base MATLAB, no Statistics Toolbox).
    v = sort(v(:));  n = numel(v);
    if n == 0,  q = NaN; return; end
    if n == 1,  q = v;   return; end
    p  = min(max(p, 0), 1);
    if p <= 0,  q = v(1);   return; end
    if p >= 1,  q = v(end); return; end
    pos = 1 + (n-1)*p;
    lo  = floor(pos);  hi = ceil(pos);
    if lo == hi,  q = v(lo);
    else,         q = v(lo) + (pos - lo)*(v(hi) - v(lo));
    end
end

function draw_box(ax, x0, q1, med, q3, lo, hi, color)
    ec = color*0.65;
    patch(ax, [x0-0.25, x0+0.25, x0+0.25, x0-0.25], ...
              [q1,      q1,      q3,      q3], ...
          color, 'FaceAlpha', 0.30, 'EdgeColor', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.25, x0+0.25], [med, med], ...
         'Color', ec, 'LineWidth', 2.4);
    plot(ax, [x0, x0], [lo, q1], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0, x0], [q3, hi], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.15, x0+0.15], [lo, lo], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.15, x0+0.15], [hi, hi], 'Color', ec, 'LineWidth', 1.4);
end

function save_fig(fig, out_dir, name)
%SAVE_FIG  Save to out_dir, preferring methods that are fast on headless
%          clusters.  Chain: exportgraphics -> print -painters -> saveas.
    if ~exist(out_dir, 'dir')
        [ok, msg] = mkdir(out_dir);
        if ~ok
            warning('save_fig: mkdir failed (%s) - saving to pwd', msg);
            out_dir = pwd;
        end
    end
    path = fullfile(out_dir, name);
    ok   = false;
    why  = '';

    % 1) exportgraphics (fastest when available)
    try
        exportgraphics(fig, path, 'Resolution', 120);
        ok = true;
    catch me
        why = me.message;
    end

    % 2) print with painters renderer (avoids slow OpenGL on clusters)
    if ~ok
        try
            print(fig, path, '-dpng', '-painters', '-r120');
            ok = true;
        catch me
            why = me.message;
        end
    end

    % 3) print with default renderer
    if ~ok
        try
            print(fig, path, '-dpng', '-r120');
            ok = true;
        catch me
            why = me.message;
        end
    end

    % 4) saveas (last resort)
    if ~ok
        try
            saveas(fig, path);
            ok = true;
        catch me
            why = me.message;
        end
    end

    if ok
        d = dir(path);
        if ~isempty(d)
            fprintf('  saved: %s  (%.1f KB)\n', path, d.bytes/1024);
        else
            fprintf('  saved: %s\n', path);
        end
    else
        warning('save_fig: could not save "%s": %s', path, why);
    end
end