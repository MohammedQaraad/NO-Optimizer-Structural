function plot_GO_N_sensitivity()
%% PLOT_GO_N_SENSITIVITY
%  Produces two figures for the 72-bar truss that make the story for the
%  NO paper explicit:
%
%     Fig A — mean best-so-far convergence, GO N=20 vs GO N=30 vs IHGO
%             vs NO   (semilogy)
%     Fig B — boxplot of final weights for GO N=20, GO N=30, IHGO, NO
%
%  Loads:  go_n20.mat, go_n30.mat, comparison_results.mat
%  Saves:  figA_go_sensitivity_convergence.png
%          figB_go_sensitivity_boxplot.png
%  (saved in pwd — PanFS-safe)

    assert(exist('go_n20.mat','file')          == 2, 'go_n20.mat missing');
    assert(exist('go_n30.mat','file')          == 2, 'go_n30.mat missing');
    assert(exist('comparison_results.mat','file') == 2, 'comparison_results.mat missing');

    G20 = load('go_n20.mat');
    G30 = load('go_n30.mat');
    S   = load('comparison_results.mat');

    % Extract IHGO and NO from comparison_results.mat
    IHGO = [];  NO = [];
    for k = 1:numel(S.Results)
        switch upper(S.Results(k).name)
            case 'IHGO', IHGO = S.Results(k);
            case 'NO',   NO   = S.Results(k);
        end
    end
    assert(~isempty(IHGO) && ~isempty(NO), ...
           'IHGO or NO not found in comparison_results.mat');

    MaxFEs = S.MaxFEs;

    % Bundle for uniform access
    series = struct( ...
        'name',  {'GO (N=20)', 'GO (N=30)', 'IHGO (N=30)', 'NO (N=30)'}, ...
        'color', {[0.85 0.33 0.10], [0.00 0.45 0.74], [0.47 0.67 0.19], [0.49 0.18 0.56]}, ...
        'H',     {G20.Weights_History, G30.Weights_History, ...
                  IHGO.Weights_History, NO.Weights_History}, ...
        'final', {G20.B_Weights, G30.B_Weights, ...
                  IHGO.B_Weights, NO.B_Weights});

    % Downsampling for fast rendering
    idx = round(linspace(1, MaxFEs, min(MaxFEs, 500)));
    fes = (1:MaxFEs)';

    %% ===== Figure A : mean convergence =====
    fprintf('[figA] building...\n');
    figA = figure('Name','GO N-sensitivity  convergence','Color','w', ...
                  'Position',[100 100 880 560]);
    axA = axes(figA); hold(axA,'on'); grid(axA,'on'); box(axA,'on');

    for s = 1:numel(series)
        H = series(s).H;
        if isempty(H), continue; end
        % Normalize shape: Weights_History is MaxFEs x Runs (3990 x 20).
        % mean over dimension 2 gives the per-FE mean across runs.
        m = mean(H, 2, 'omitnan')';          % 1 x MaxFEs
        plot(axA, fes(idx), m(idx), 'Color', series(s).color, ...
             'LineWidth', 2, 'DisplayName', series(s).name);
    end
    
    set(axA, 'YScale', 'log');
    xlabel(axA, 'Function Evaluations (FEs)');
    ylabel(axA, 'Mean best-so-far weight  (lb, log scale)');
    title(axA, '72-bar truss — GO population-size sensitivity vs IHGO and NO (mean of 20 runs)');
    legend(axA, 'Location', 'northeast');

    save_fig_local(figA, 'figA_go_sensitivity_convergence.png');
    close(figA);

    %% ===== Figure B : boxplot of final weights =====
    fprintf('[figB] building...\n');
    figB = figure('Name','GO N-sensitivity — final weights','Color','w', ...
                  'Position',[120 120 760 520]);
    axB = axes(figB); hold(axB,'on'); grid(axB,'on'); box(axB,'on');
    set(axB, 'XTick', 1:numel(series), ...
             'XTickLabel', {series.name}, 'XLim', [0.4, numel(series)+0.6]);

    for s = 1:numel(series)
        d = series(s).final;
        d = d(isfinite(d));
        d = sort(d);
        if isempty(d), continue; end
        q1  = q_lin(d, 0.25);
        q3  = q_lin(d, 0.75);
        med = q_lin(d, 0.50);
        iqr_ = q3 - q1;
        inl  = d(d >= q1-1.5*iqr_ & d <= q3+1.5*iqr_);
        lo   = min(inl);  hi = max(inl);
        draw_box(axB, s, q1, med, q3, lo, hi, series(s).color);
        xjit = s + 0.18*(rand(size(d)) - 0.5);
        scatter(axB, xjit, d, 40, series(s).color, 'filled', ...
                'MarkerFaceAlpha', 0.7, 'MarkerEdgeColor', 'k');
    end

    ylabel(axB, 'Final best weight (lb)');
    title(axB, '72-bar truss — distribution of final weights (20 runs each)');

    save_fig_local(figB, 'figB_go_sensitivity_boxplot.png');
    close(figB);

    fprintf('Done.\n');
end

% =====================================================================
%                        LOCAL HELPERS
% =====================================================================

function q = q_lin(v, p)
    v = sort(v(:)); n = numel(v);
    if n==0, q=NaN; return; end
    if n==1, q=v;   return; end
    p = min(max(p,0),1);
    if p<=0, q=v(1); end
    if p>=1, q=v(end); return; end
    pos = 1 + (n-1)*p;
    lo  = floor(pos); hi = ceil(pos);
    if lo==hi, q = v(lo);
    else,       q = v(lo) + (pos-lo)*(v(hi)-v(lo));
    end
end

function draw_box(ax, x0, q1, med, q3, lo, hi, color)
    ec = color*0.65;
    patch(ax, [x0-0.25, x0+0.25, x0+0.25, x0-0.25], ...
              [q1,      q1,      q3,      q3], ...
          color, 'FaceAlpha', 0.30, 'EdgeColor', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.25, x0+0.25], [med, med], 'Color', ec, 'LineWidth', 2.4);
    plot(ax, [x0, x0], [lo, q1], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0, x0], [q3, hi], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.15, x0+0.15], [lo, lo], 'Color', ec, 'LineWidth', 1.4);
    plot(ax, [x0-0.15, x0+0.15], [hi, hi], 'Color', ec, 'LineWidth', 1.4);
end

function save_fig_local(fig, name)
    path = fullfile(pwd, name);
    ok = false;
    try
        exportgraphics(fig, path, 'Resolution', 120);
        ok = true;
    catch
    end
    if ~ok
        try
            print(fig, path, '-dpng', '-r120', '-painters');
            ok = true;
        catch
        end
    end
    if ~ok
        try
            saveas(fig, path);
            ok = true;
        catch me
            warning('save_fig_local: %s', me.message);
        end
    end
    if ok
        d = dir(path);
        if ~isempty(d)
            fprintf('  saved: %s  (%.1f KB)\n', path, d.bytes/1024);
        else
            fprintf('  saved: %s\n', path);
        end
    end
end