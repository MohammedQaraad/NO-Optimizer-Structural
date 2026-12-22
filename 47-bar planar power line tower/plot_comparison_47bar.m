function plot_comparison_47bar(Results, MaxFEs, optimizers, save_figs, fig_dir)
    if nargin < 2 || isempty(MaxFEs),     MaxFEs     = size(Results(1).Weights_History,1); end
    if nargin < 3 || isempty(optimizers), optimizers = {Results.name};                    end
    if nargin < 4, save_figs = false;                end
    if nargin < 5, fig_dir   = '';                   end

    if isempty(fig_dir), out_dir = pwd; else, out_dir = fullfile(pwd, fig_dir); end
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    n = numel(Results);
    colors = lines(n);
    fes = (1:MaxFEs)';
    idx = round(linspace(1, MaxFEs, min(MaxFEs, 500)));

    Hs = cell(n, 1);
    finals = cell(n, 1);
    for o = 1:n
        feas = isfinite(Results(o).B_Weights);
        Hs{o} = Results(o).Weights_History(:, feas)';
        finals{o} = Results(o).B_Weights(feas);
    end

    %% ============ FIGURE A: Mean convergence ============
    figA = figure('Name', '47-bar Mean convergence', 'Color', 'w', 'Position', [80 80 820 520]);
    axA = axes(figA); hold(axA, 'on'); grid(axA, 'on'); box(axA, 'on');
    for o = 1:n
        H = Hs{o};
        if isempty(H), continue; end
        m = mean(H, 1, 'omitnan');
        plot(axA, fes(idx), m(idx), 'Color', colors(o,:), 'LineWidth', 2, 'DisplayName', optimizers{o});
    end
    set(axA, 'YScale', 'log');
    xlabel(axA, 'Function Evaluations (FEs)'); ylabel(axA, 'Mean best-so-far weight (log scale)');
    title(axA, '47-bar Tower: Mean convergence');
    legend(axA, 'Location', 'northeast');
    if save_figs, save_fig_local(figA, out_dir, 'figA_47bar_convergence.png'); end

    %% ============ FIGURE B: Boxplot ============
    figB = figure('Name', '47-bar Final weights', 'Color', 'w', 'Position', [160 160 720 480]);
    axB = axes(figB); hold(axB, 'on'); grid(axB, 'on'); box(axB, 'on');
    set(axB, 'XTick', 1:n, 'XTickLabel', optimizers, 'XLim', [0.4, n+0.6]);
    for o = 1:n
        d = finals{o}; d = d(isfinite(d)); d = sort(d);
        if isempty(d), continue; end
        q1 = q_lin(d, 0.25); q3 = q_lin(d, 0.75); med = q_lin(d, 0.50);
        iqr_ = q3 - q1;
        inliers = d(d >= q1-1.5*iqr_ & d <= q3+1.5*iqr_);
        lo = min(inliers); hi = max(inliers);
        
        % Draw box manually
        ec = colors(o,:)*0.65;
        patch(axB, [o-0.25, o+0.25, o+0.25, o-0.25], [q1, q1, q3, q3], colors(o,:), 'FaceAlpha', 0.30, 'EdgeColor', ec, 'LineWidth', 1.4);
        plot(axB, [o-0.25, o+0.25], [med, med], 'Color', ec, 'LineWidth', 2.4);
        plot(axB, [o, o], [lo, q1], 'Color', ec, 'LineWidth', 1.4);
        plot(axB, [o, o], [q3, hi], 'Color', ec, 'LineWidth', 1.4);
        
        xjit = o + 0.20 * (rand(size(d)) - 0.5);
        scatter(axB, xjit, d, 42, colors(o,:), 'filled', 'MarkerFaceAlpha', 0.7, 'MarkerEdgeColor', 'k');
    end
    ylabel(axB, 'Final best weight (lb)');
    title(axB, '47-bar Tower: Final weights (20 runs)');
    if save_figs, save_fig_local(figB, out_dir, 'figB_47bar_boxplot.png'); end
end

function q = q_lin(v, p)
    v = sort(v(:)); n = numel(v); p = min(max(p,0),1);
    pos = 1 + (n-1)*p; lo = floor(pos); hi = ceil(pos);
    if lo == hi, q = v(lo); else, q = v(lo) + (pos-lo)*(v(hi)-v(lo)); end
end

function save_fig_local(fig, dir_, name)
    path = fullfile(dir_, name);
    try, exportgraphics(fig, path, 'Resolution', 120);
    catch, try, print(fig, path, '-dpng', '-r120', '-painters'); catch, end; end
    fprintf('  saved: %s\n', path);
end