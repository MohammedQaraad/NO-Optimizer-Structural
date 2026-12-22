function compare_optimizers_frame()
%% Runs GO, IHGO, and NO on the 3-bay 15-story frame structure.

    xmin       = 1;                 
    xmax       = 267;                % <-- CHECK YOUR pool.m LENGTH AND UPDATE THIS
    popsize    = 30;                
    dimension  = 11;                % 11 design variables for the frame
    MaxFEs     = 20000;             % MaxFEs for the frame problem
    Runs       = 20;                
    Parameter  = 0.00001;           
    seed       = 42;                
    optimizers = {'GO', 'IHGO', 'NO'};

    reject_infeasible   = true;     
    max_attempts_factor = 10;       
    results_file        = 'comparison_results_frame.mat';
    summary_file        = 'comparison_summary_frame.txt';
    RECOMPUTE           = true;     
    save_figs           = true;
    fig_dir             = '';       
    %% ====================================================================

    required = [optimizers, {'fobj','pool','Stiffness_Matrix', 'Reduced_Force','Displacements','Stresses'}];
    for k = 1:numel(required)
        if ~exist(required{k}, 'file'), error('Required file not found: %s.m', required{k}); end
    end

    if ~RECOMPUTE && exist(results_file, 'file')
        fprintf('Loading existing results from %s\n', results_file);
        S = load(results_file);
        Results = S.Results; MaxFEs = S.MaxFEs; Runs = S.Runs; optimizers = S.optimizers;
    else
        n_opt = numel(optimizers);
        Results = struct('name', {}, 'B_Designs', {}, 'B_Weights', {}, 'B_P_Weights', {}, ...
            'Weights_History', {}, 'P_Weights_History', {}, 'NFEs_Runs', {}, 'n_attempts', {}, 'n_rejected', {});
        for o = 1:n_opt
            Results(o).name = optimizers{o};
            Results(o).B_Designs = zeros(Runs, dimension);
            Results(o).B_Weights = nan(Runs, 1);
            Results(o).B_P_Weights = nan(Runs, 1);
            Results(o).Weights_History = nan(MaxFEs, Runs);
            Results(o).P_Weights_History = nan(MaxFEs, Runs);
            Results(o).NFEs_Runs = nan(Runs, 1);
            Results(o).n_attempts = 0; Results(o).n_rejected = 0;
        end

        t_start = tic;
        for o = 1:n_opt
            name = optimizers{o};
            fprintf('\n========== %s (pop=%d, MaxFEs=%d, Runs=%d) ==========\n', name, popsize, MaxFEs, Runs);
            rng(seed); run_id = 0; max_attempts = Runs * max_attempts_factor;

            while run_id < Runs
                Results(o).n_attempts = Results(o).n_attempts + 1;
                if Results(o).n_attempts > max_attempts
                    warning('%s exceeded %d attempts. Accepting last run.', name, max_attempts);
                    run_id = min(run_id + 1, Runs); break;
                end

                run_id = run_id + 1; t_run = tic;
                [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs] = call_optimizer(name, popsize, dimension, xmin, xmax, MaxFEs, Parameter);
                elapsed = toc(t_run);

                gh_w = pad_history(gh_w, MaxFEs); gh_f = pad_history(gh_f, MaxFEs);
                feasible = isfinite(gbestweight) && (gbestweight == gbestfitness);
                status = 'feasible'; if ~feasible, status = 'INFEASIBLE'; end
                fprintf('  Run %2d/%d: w = %10.4f  [%-10s]  FEs = %5d  (%.1fs)\n', run_id, Runs, gbestweight, status, FEs, elapsed);

                if feasible
                    Results(o).B_Designs(run_id, :) = gbestX; Results(o).B_Weights(run_id, 1) = gbestweight;
                    Results(o).B_P_Weights(run_id, 1) = gbestfitness; Results(o).Weights_History(:, run_id) = gh_w;
                    Results(o).P_Weights_History(:, run_id) = gh_f; Results(o).NFEs_Runs(run_id, 1) = FEs;
                else
                    if reject_infeasible
                        fprintf('    -> rejecting, will retry\n');
                        Results(o).n_rejected = Results(o).n_rejected + 1; run_id = run_id - 1;
                    else
                        Results(o).B_Designs(run_id, :) = gbestX; Results(o).B_Weights(run_id, 1) = gbestweight;
                        Results(o).B_P_Weights(run_id, 1) = gbestfitness; Results(o).Weights_History(:, run_id) = gh_w;
                        Results(o).P_Weights_History(:, run_id) = gh_f; Results(o).NFEs_Runs(run_id, 1) = FEs;
                    end
                end
            end
        end
        fprintf('\nTotal wall time: %.1f s\n', toc(t_start));
        save(results_file, 'Results', 'popsize', 'MaxFEs', 'Runs', 'optimizers', 'dimension', 'seed');
        fprintf('Results saved to %s\n', results_file);
    end

    summary_text = build_summary(Results);
    fprintf('\n%s\n', summary_text);
    fid = fopen(summary_file, 'w'); fprintf(fid, '%s\n', summary_text); fclose(fid);
    
    plot_comparison_frame(Results, MaxFEs, optimizers, save_figs, fig_dir);
end

function [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs] = call_optimizer(name, popsize, dimension, xmin, xmax, MaxFEs, Parameter)
    switch upper(name)
        case 'GO',   [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs, ~, ~, ~, ~, ~] = GO(popsize, dimension, xmin, xmax, MaxFEs, Parameter);
        case 'IHGO', [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs, ~, ~, ~, ~, ~] = IHGO(popsize, dimension, xmin, xmax, MaxFEs, Parameter);
        case 'NO',   [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs, ~, ~, ~, ~, ~, ~] = NO(popsize, dimension, xmin, xmax, MaxFEs, Parameter);
    end
end

function v = pad_history(v, n)
    v = v(:); m = numel(v);
    if m == 0, v = nan(n, 1); elseif m < n, v(m+1:n) = v(m); elseif m > n, v = v(1:n); end
end

function txt = build_summary(Results)
    n = numel(Results); lines = {};
    lines{end+1} = repmat('=', 1, 82); lines{end+1} = '  COMPARISON SUMMARY  -  3-bay 15-story frame'; lines{end+1} = repmat('=', 1, 82);
    lines{end+1} = ''; lines{end+1} = '  Final best weight (per run):';
    lines{end+1} = sprintf('  %-6s | %10s | %10s | %10s | %10s | %10s', 'Algo', 'Mean', 'Std', 'Best', 'Median', 'Worst');
    lines{end+1} = repmat('-', 1, 82);
    for o = 1:n
        w = Results(o).B_Weights; w = w(isfinite(w));
        if isempty(w), lines{end+1} = sprintf('  %-6s | (no feasible runs)', Results(o).name); continue; end
        lines{end+1} = sprintf('  %-6s | %10.4f | %10.4f | %10.4f | %10.4f | %10.4f', Results(o).name, mean(w), std(w), min(w), median(w), max(w));
    end
    lines{end+1} = repmat('-', 1, 82);
    lines{end+1} = ''; lines{end+1} = '  Feasibility & function evaluations:';
    lines{end+1} = sprintf('  %-6s | %10s | %10s | %10s | %10s', 'Algo', 'Avg FEs', 'Min FEs', 'Attempts', 'Rejected');
    lines{end+1} = repmat('-', 1, 82);
    for o = 1:n
        lines{end+1} = sprintf('  %-6s | %10.1f | %10d | %10d | %10d', Results(o).name, mean(Results(o).NFEs_Runs), min(Results(o).NFEs_Runs), Results(o).n_attempts, Results(o).n_rejected);
    end
    checkpoints = unique([3000, 5000, 10000, size(Results(1).Weights_History,1)]);
    lines{end+1} = ''; lines{end+1} = '  Mean best-so-far weight at FE checkpoints:';
    header = '  Algo  '; for c = checkpoints, header = [header sprintf('| %9d ', c)]; end
    lines{end+1} = header; lines{end+1} = repmat('-', 1, numel(header));
    for o = 1:n
        H = Results(o).Weights_History; row = sprintf('  %-6s', Results(o).name);
        for c = checkpoints
            vals = H(c, :); vals = vals(isfinite(vals)); row = [row sprintf('| %9.1f ', mean(vals))];
        end
        lines{end+1} = row;
    end
    lines{end+1} = ''; lines{end+1} = '  Pairwise Wilcoxon rank-sum test (final weights):';
    for i = 1:n
        for j = i+1:n
            wi = Results(i).B_Weights; wi = wi(isfinite(wi)); wj = Results(j).B_Weights; wj = wj(isfinite(wj));
            if ~isempty(wi) && ~isempty(wj)
                [p, ~] = ranksum(wi, wj); lines{end+1} = sprintf('    %-5s vs %-5s : p = %.4g', Results(i).name, Results(j).name, p);
            end
        end
    end
    lines{end+1} = ''; lines{end+1} = '  Best design (11 integers):';
    for o = 1:n
        w = Results(o).B_Weights; [wmin, idx] = min(w);
        lines{end+1} = sprintf('    %-5s  w = %.4f  x = [%s]', Results(o).name, wmin, num2str(Results(o).B_Designs(idx, :)));
    end
    lines{end+1} = repmat('=', 1, 82); txt = strjoin(lines, newline);
end