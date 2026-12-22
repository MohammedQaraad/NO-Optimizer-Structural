function plot_GO_47bar_sensitivity()
    G20 = load('go_47bar_n20.mat');
    G30 = load('go_47bar_n30.mat');
    S   = load('comparison_results_47bar.mat');

    IHGO = []; NO = [];
    for k = 1:numel(S.Results)
        if strcmpi(S.Results(k).name, 'IHGO'), IHGO = S.Results(k); end
        if strcmpi(S.Results(k).name, 'NO'),   NO   = S.Results(k); end
    end

    MaxFEs = S.MaxFEs;
    series = struct( ...
        'name',  {'GO (N=20)', 'GO (N=30)', 'IHGO (N=30)', 'NO (N=30)'}, ...
        'color', {[0.85 0.33 0.10], [0.00 0.45 0.74], [0.47 0.67 0.19], [0.49 0.18 0.56]}, ...
        'H',     {G20.Weights_History, G30.Weights_History, IHGO.Weights_History, NO.Weights_History}, ...
        'final', {G20.B_Weights, G30.B_Weights, IHGO.B_Weights, NO.B_Weights});

    idx = round(linspace(1, MaxFEs, min(MaxFEs, 500)));
    fes = (1:MaxFEs)';

    % Figure A
    figA = figure('Name','47-bar convergence','Color','w','Position',[100 100 880 560]);
    axA = axes(figA); hold(axA,'on'); grid(axA,'on'); box(axA,'on');
    for s = 1:numel(series)
        H = series(s).H;
        if isempty(H), continue; end
        m = mean(H, 2, 'omitnan')';
        plot(axA, fes(idx), m(idx), 'Color', series(s).color, 'LineWidth', 2, 'DisplayName', series(s).name);
    end
    set(axA, 'YScale', 'log');
    xlabel(axA, 'Function Evaluations (FEs)'); ylabel(axA, 'Mean best-so-far weight (lb, log scale)');
    title(axA, '47-bar tower — GO population-size sensitivity vs IHGO and NO');
    legend(axA, 'Location', 'northeast');
    save_fig_local(figA, 'figA_47bar_convergence.png'); close(figA);

    % Figure B
    figB = figure('Name','47-bar final weights','Color','w','Position',[120 120 760 520]);
    axB = axes(figB); hold(axB,'on'); grid(axB,'on'); box(axB,'on');
    set(axB, 'XTick', 1:numel(series), 'XTickLabel', {series.name}, 'XLim', [0.4, numel(series)+0.6]);

    for s = 1:numel(series)
        d = series(s).final; d = d(isfinite(d)); d = sort(d);
        if isempty(d), continue; end
        q1 = q_lin(d, 0.25); q3 = q_lin(d, 0.75); med = q_lin(d, 0.50);
        inl = d(d >= q1-1.5*(q3-q1) & d <= q3+1.5*(q3-q1));
        draw_box(axB, s, q1, med, q3, min(inl), max(inl), series(s).color);
        scatter(axB, s + 0.18*(rand(size(d)) - 0.5), d, 40, series(s).color, 'filled', 'MarkerFaceAlpha', 0.7, 'MarkerEdgeColor', 'k');
    end
    ylabel(axB, 'Final best weight (lb)');
    title(axB, '47-bar tower — distribution of final weights (20 runs each)');
    save_fig_local(figB, 'figB_47bar_boxplot.png'); close(figB);
end

function q = q_lin(v, p)
    v = sort(v(:)); n = numel(v); p = min(max(p,0),1);
    pos = 1 + (n-1)*p; lo = floor(pos); hi = ceil(pos);
    if lo==hi, q = v(lo); else, q = v(lo) + (pos-lo)*(v(hi)-v(lo)); end
end

function draw_box(ax, x0, q1, med, q3, lo, hi, color)
    ec = color*0.65;
    patch(ax, [x0-0.25, x0+0.25, x0+0.25, x0-0.25], [q1, q1, q3, q3], color, 'FaceAlpha', 0.30, 'EdgeColor', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.25, x0+0.25], [med, med], 'Color', ec, 'LineWidth', 2.4);
    plot(ax, [x0, x0], [lo, q1], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0, x0], [q3, hi], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.15, x0+0.15], [lo, lo], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.15, x0+0.15], [hi, hi], 'Color', ec, 'LineWidth', 1.4);
end

function save_fig_local(fig, name)
    path = fullfile(pwd, name); ok = false;
    try, exportgraphics(fig, path, 'Resolution', 120); ok = true; catch, end
    if ~ok, try, print(fig, path, '-dpng', '-r120', '-painters'); ok = true; catch, end; end
    if ok, fprintf('  saved: %s\n', path); end
end