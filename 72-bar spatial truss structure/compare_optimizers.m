function compare_optimizers()
%% COMPARE_OPTIMIZERS
%  Runs GO, IHGO, and NO on the 72-bar spatial truss benchmark under
%  identical settings, saves the results, prints a summary, and calls
%  plot_comparison.m to generate figures.
%
%  Requirements (all in the current folder / on the path):
%      GO.m, IHGO.m, NO.m          -> optimizers
%      fobj.m, pool.m              -> objective and section pool
%      Stiffness_Matrix.m, Reduced_Force.m, Displacements.m, Stresses.m
%                                  -> finite-element helpers
%
%  Outputs:
%      comparison_results.mat      -> full Results struct
%      comparison_summary.txt      -> human-readable summary table
%      figures/*.png               -> all plots (if save_figs = true)

    %% ===================== USER-TUNABLE PARAMETERS =====================
    xmin       = 1;                 % lower bound (index into pool)
    xmax       = 64;                % upper bound (index into pool)
    popsize    = 30;                % common popsize for ALL optimizers
    dimension  = 16;                % design variables (72-bar problem)
    MaxFEs     = 3990;              % FE budget per run
    Runs       = 20;                % independent runs per optimizer
    Parameter  = 0.00001;           % early-stopping tolerance
    seed       = 42;                % fixed seed for reproducibility
    optimizers = {'GO', 'IHGO', 'NO'};

    reject_infeasible   = true;     % reject a run whose best is infeasible
    max_attempts_factor = 10;       % safety cap: <= 10*Runs attempts per algo
    results_file        = 'comparison_results.mat';
    summary_file        = 'comparison_summary.txt';
    RECOMPUTE           = false;     % false -> reuse existing .mat file
    save_figs           = true;
    fig_dir             = '';          % '' = save directly to pwd
    %% ====================================================================

    % -------- 0) Verify required files --------
    required = [optimizers, {'fobj','pool','Stiffness_Matrix', ...
                              'Reduced_Force','Displacements','Stresses'}];
    for k = 1:numel(required)
        if ~exist(required{k}, 'file')
            error('Required file not found: %s.m', required{k});
        end
    end

    % -------- 1) Optional: reload existing results --------
    if ~RECOMPUTE && exist(results_file, 'file')
        fprintf('Loading existing results from %s\n', results_file);
        S = load(results_file);
        Results   = S.Results;
        MaxFEs    = S.MaxFEs;
        Runs      = S.Runs;
        optimizers = S.optimizers;
    else
        % -------- 2) Pre-allocate result struct --------
        n_opt = numel(optimizers);
        Results = struct( ...
            'name', {}, 'B_Designs', {}, 'B_Weights', {}, ...
            'B_P_Weights', {}, 'Weights_History', {}, ...
            'P_Weights_History', {}, 'NFEs_Runs', {}, ...
            'n_attempts', {}, 'n_rejected', {});
        for o = 1:n_opt
            Results(o).name              = optimizers{o};
            Results(o).B_Designs         = zeros(Runs, dimension);
            Results(o).B_Weights         = nan(Runs, 1);
            Results(o).B_P_Weights       = nan(Runs, 1);
            Results(o).Weights_History   = nan(MaxFEs, Runs);
            Results(o).P_Weights_History = nan(MaxFEs, Runs);
            Results(o).NFEs_Runs         = nan(Runs, 1);
            Results(o).n_attempts        = 0;
            Results(o).n_rejected        = 0;
        end

        % -------- 3) Run each optimizer --------
        t_start = tic;
        for o = 1:n_opt
            name = optimizers{o};
            fprintf('\n========== %s (pop=%d, MaxFEs=%d, Runs=%d) ==========\n', ...
                    name, popsize, MaxFEs, Runs);

            % All optimizers start from the same RNG seed.  This gives all
            % three the SAME initial population -> fair initial comparison.
            rng(seed);

            run_id       = 0;
            max_attempts = Runs * max_attempts_factor;

            while run_id < Runs
                Results(o).n_attempts = Results(o).n_attempts + 1;
                if Results(o).n_attempts > max_attempts
                    warning('%s exceeded %d attempts. Accepting last run.', ...
                            name, max_attempts);
                    run_id = min(run_id + 1, Runs);
                    break;
                end

                run_id  = run_id + 1;
                t_run   = tic;
                [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs] = ...
                    call_optimizer(name, popsize, dimension, xmin, xmax, ...
                                   MaxFEs, Parameter);
                elapsed = toc(t_run);

                gh_w = pad_history(gh_w, MaxFEs);
                gh_f = pad_history(gh_f, MaxFEs);

                Results(o).B_Designs(run_id, :)         = gbestX;
                Results(o).B_Weights(run_id, 1)         = gbestweight;
                Results(o).B_P_Weights(run_id, 1)       = gbestfitness;
                Results(o).Weights_History(:, run_id)   = gh_w;
                Results(o).P_Weights_History(:, run_id) = gh_f;
                Results(o).NFEs_Runs(run_id, 1)         = FEs;

                feasible = isfinite(gbestweight) && (gbestweight == gbestfitness);
                status   = 'feasible';
                if ~feasible, status = 'INFEASIBLE'; end

                fprintf('  Run %2d/%d: w = %10.4f  [%-10s]  FEs = %4d  (%.1fs)\n', ...
                        run_id, Runs, gbestweight, status, FEs, elapsed);

                if ~feasible && reject_infeasible
                    fprintf('    -> rejecting, will retry\n');
                    Results(o).n_rejected = Results(o).n_rejected + 1;
                    run_id = run_id - 1;
                end
            end
        end
        fprintf('\nTotal wall time: %.1f s\n', toc(t_start));

        % -------- 4) Save --------
        save(results_file, 'Results', 'popsize', 'MaxFEs', 'Runs', ...
             'optimizers', 'dimension', 'seed');
        fprintf('Results saved to %s\n', results_file);
    end

    % -------- 5) Summary text --------
    summary_text = build_summary(Results);
    fprintf('\n%s\n', summary_text);
    fid = fopen(summary_file, 'w');
    fprintf(fid, '%s\n', summary_text);
    fclose(fid);
    fprintf('Summary saved to %s\n', summary_file);

    % -------- 6) Plots --------
    plot_comparison(Results, MaxFEs, optimizers, save_figs, fig_dir);
end

% =====================================================================
%                        LOCAL HELPER FUNCTIONS
% =====================================================================

function [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs] = ...
        call_optimizer(name, popsize, dimension, xmin, xmax, MaxFEs, Parameter)
% Dispatch to the requested optimizer, discarding the unused outputs.
    switch upper(name)
        case 'GO'
            [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs, ...
             ~, ~, ~, ~, ~] = GO(popsize, dimension, xmin, xmax, ...
                                  MaxFEs, Parameter);
        case 'IHGO'
            [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs, ...
             ~, ~, ~, ~, ~] = IHGO(popsize, dimension, xmin, xmax, ...
                                    MaxFEs, Parameter);
        case 'NO'
            [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs, ...
             ~, ~, ~, ~, ~, ~] = NO(popsize, dimension, xmin, xmax, ...
                                     MaxFEs, Parameter);
        otherwise
            error('Unknown optimizer: %s', name);
    end
end

function v = pad_history(v, n)
% Pad (or trim) a history vector to length n; pad with its last value.
    v = v(:);
    m = numel(v);
    if m == 0
        v = nan(n, 1);
    elseif m < n
        v(m+1:n) = v(m);
    elseif m > n
        v = v(1:n);
    end
end

function txt = build_summary(Results)
% Build a plain-text summary with statistics + feasibility + checkpoint table.
    n     = numel(Results);
    lines = {};
    lines{end+1} = repmat('=', 1, 82);
    lines{end+1} = '  COMPARISON SUMMARY  —  72-bar truss';
    lines{end+1} = repmat('=', 1, 82);

    %% -- Final weight statistics --
    lines{end+1} = '';
    lines{end+1} = '  Final best weight (per run):';
    lines{end+1} = sprintf('  %-6s | %10s | %10s | %10s | %10s | %10s', ...
        'Algo', 'Mean', 'Std', 'Best', 'Median', 'Worst');
    lines{end+1} = repmat('-', 1, 82);
    for o = 1:n
        w = Results(o).B_Weights;
        w = w(isfinite(w));
        if isempty(w)
            lines{end+1} = sprintf('  %-6s | (no feasible runs)', ...
                                   Results(o).name);
            continue;
        end
        lines{end+1} = sprintf( ...
            '  %-6s | %10.4f | %10.4f | %10.4f | %10.4f | %10.4f', ...
            Results(o).name, mean(w), std(w), min(w), median(w), max(w));
    end
    lines{end+1} = repmat('-', 1, 82);

    %% -- Feasibility / FEs --
    lines{end+1} = '';
    lines{end+1} = '  Feasibility & function evaluations:';
    lines{end+1} = sprintf('  %-6s | %10s | %10s | %10s | %10s', ...
        'Algo', 'Avg FEs', 'Min FEs', 'Attempts', 'Rejected');
    lines{end+1} = repmat('-', 1, 82);
    for o = 1:n
        lines{end+1} = sprintf( ...
            '  %-6s | %10.1f | %10d | %10d | %10d', ...
            Results(o).name, mean(Results(o).NFEs_Runs), ...
            min(Results(o).NFEs_Runs), ...
            Results(o).n_attempts, Results(o).n_rejected);
    end

    %% -- Best-so-far at FEs checkpoints --
    checkpoints = unique([500, 1000, 2000, size(Results(1).Weights_History,1)]);
    lines{end+1} = '';
    lines{end+1} = '  Mean best-so-far weight at FE checkpoints:';
    header = '  Algo  ';
    for c = checkpoints
        header = [header sprintf('| %9d ', c)]; %#ok<AGROW>
    end
    lines{end+1} = header;
    lines{end+1} = repmat('-', 1, numel(header));
    for o = 1:n
        H   = Results(o).Weights_History;
        row = sprintf('  %-6s', Results(o).name);
        for c = checkpoints
            vals = H(c, :);
            vals = vals(isfinite(vals));
            row  = [row sprintf('| %9.4f ', mean(vals))]; %#ok<AGROW>
        end
        lines{end+1} = row; %#ok<AGROW>
    end

    %% -- Pairwise Wilcoxon rank-sum test (if available) --
    lines{end+1} = '';
    lines{end+1} = '  Pairwise Wilcoxon rank-sum test (final weights):';
    has_stats = license('test', 'Statistics_Toolbox');
    if has_stats
        for i = 1:n
            for j = i+1:n
                wi = Results(i).B_Weights; wi = wi(isfinite(wi));
                wj = Results(j).B_Weights; wj = wj(isfinite(wj));
                if ~isempty(wi) && ~isempty(wj)
                    [p, ~] = ranksum(wi, wj);
                    lines{end+1} = sprintf('    %-5s vs %-5s : p = %.4g', ...
                        Results(i).name, Results(j).name, p); %#ok<AGROW>
                end
            end
        end
    else
        lines{end+1} = '    (Statistics Toolbox not available - skipped)';
    end

    %% -- Best design per optimizer --
    lines{end+1} = '';
    lines{end+1} = '  Best design (16 integers in [1,64] indexing pool.m):';
    for o = 1:n
        w = Results(o).B_Weights;
        [wmin, idx] = min(w);
        lines{end+1} = sprintf('    %-5s  w = %.4f  x = [%s]', ...
            Results(o).name, wmin, ...
            num2str(Results(o).B_Designs(idx, :))); %#ok<AGROW>
    end

    lines{end+1} = repmat('=', 1, 82);
    txt = strjoin(lines, newline);
end