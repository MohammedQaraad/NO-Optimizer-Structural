function run_GO_N20()
%% RUN_GO_N20
%  Runs the original GO twice — at N=20 (paper's recommended size, Table 3)
%  and at N=30 (matching your previous harness) — with the SAME rejection
%  policy and seed used in compare_optimizers.m.
%
%  Saves:
%     go_n20.mat   — 20 runs at N = 20   (paper configuration)
%     go_n30.mat   — 20 runs at N = 30   (confirmation of prior results)
%
%  Prints a summary aligned with Tables 3 and 5 of Kaveh & Biabani Hamedani
%  (2024, Computers and Structures, 303, 107496).
%
%  Requirements (all in current folder):
%     GO.m, fobj.m, pool.m, Stiffness_Matrix.m, Reduced_Force.m,
%     Displacements.m, Stresses.m
%     (unifrnd.m is not required for GO here — see note at bottom.)

    %% -------- parameters --------
    xmin       = 1;
    xmax       = 64;
    dimension  = 16;
    MaxFEs     = 3990;
    Runs       = 20;
    Parameter  = 0.00001;
    seed       = 42;                     % same seed as compare_optimizers
    max_attempts_factor = 10;

    %% -------- run N = 20 (paper configuration) --------
    fprintf('\n================ GO  N = 20  (paper configuration) ================\n');
    go_n20 = run_one_config(20, dimension, xmin, xmax, MaxFEs, Runs, ...
                            Parameter, seed, max_attempts_factor);
    save('go_n20.mat', '-struct', 'go_n20');
    fprintf('Saved go_n20.mat\n');
    print_config_summary(go_n20);

    %% -------- run N = 30 (confirmation of prior results) --------
    fprintf('\n================ GO  N = 30  (confirmation) ================\n');
    go_n30 = run_one_config(30, dimension, xmin, xmax, MaxFEs, Runs, ...
                            Parameter, seed, max_attempts_factor);
    save('go_n30.mat', '-struct', 'go_n30');
    fprintf('Saved go_n30.mat\n');
    print_config_summary(go_n30);

    %% -------- side-by-side comparison --------
    fprintf('\n=========== GO N-sensitivity (Kaveh & Biabani Hamedani 2024, Table 3) ===========\n');
    fprintf('%-5s | %10s | %10s | %10s | %10s | %10s\n', ...
            'N', 'Best', 'Mean', 'Worst', 'SD', 'AvgFEs');
    fprintf('%s\n', repmat('-', 1, 72));
    for c = {go_n20, go_n30}
        g = c{1};
        w = g.B_Weights(isfinite(g.B_Weights));
        if isempty(w), continue; end
        fprintf('%-5d | %10.4f | %10.4f | %10.4f | %10.4f | %10.1f\n', ...
                g.popsize, min(w), mean(w), max(w), std(w), mean(g.NFEs_Runs));
    end
    fprintf('\nPaper reference (Table 3, "this study", GO):\n');
    fprintf('  N=20  ->  Best 389.4579  Mean 396.4235  Worst 404.5135  SD 4.1075  MinFEs 3967\n');
    fprintf('  N=30  ->  Best 396.1434  Mean 406.5774  Worst 421.2942  SD 6.5799  MinFEs 3850\n');
    fprintf('\nIf N=20 lands near the paper row above, your GO implementation is\n');
    fprintf('verified and ready to be cited as the reference GO in Table 5.\n');
end

% =====================================================================
%                        LOCAL HELPERS
% =====================================================================

function g = run_one_config(popsize, dimension, xmin, xmax, MaxFEs, Runs, ...
                            Parameter, seed, max_attempts_factor)
% Run `popsize` configuration 20 times with retry-on-infeasible policy.

    rng(seed);

    g.popsize        = popsize;
    g.MaxFEs         = MaxFEs;
    g.Runs           = Runs;
    g.seed           = seed;
    g.optimizer_name = 'GO';
    g.B_Designs      = zeros(Runs, dimension);
    g.B_Weights      = nan(Runs, 1);
    g.B_P_Weights    = nan(Runs, 1);
    g.Weights_History   = nan(MaxFEs, Runs);
    g.P_Weights_History = nan(MaxFEs, Runs);
    g.NFEs_Runs      = nan(Runs, 1);
    g.n_attempts     = 0;
    g.n_rejected     = 0;

    run_id       = 0;
    max_attempts = Runs * max_attempts_factor;

    while run_id < Runs
        g.n_attempts = g.n_attempts + 1;
        if g.n_attempts > max_attempts
            warning('GO N=%d: exceeded %d attempts.', popsize, max_attempts);
            break;
        end

        run_id = run_id + 1;
        t0 = tic;

        [gbestX, gbestweight, gbestfitness, gh_w, gh_f, FEs] = ...
            GO(popsize, dimension, xmin, xmax, MaxFEs, Parameter);

        gh_w = pad(gh_w, MaxFEs);
        gh_f = pad(gh_f, MaxFEs);

        feasible = isfinite(gbestweight) && (gbestweight == gbestfitness);
        status   = 'feasible';  if ~feasible, status = 'INFEASIBLE'; end

        fprintf('  Run %2d/%d: w = %10.4f  [%-10s]  FEs = %4d  (%.1fs)\n', ...
                run_id, Runs, gbestweight, status, FEs, toc(t0));

        if feasible
            g.B_Designs(run_id, :)          = gbestX;
            g.B_Weights(run_id, 1)          = gbestweight;
            g.B_P_Weights(run_id, 1)        = gbestfitness;
            g.Weights_History(:, run_id)    = gh_w;
            g.P_Weights_History(:, run_id)  = gh_f;
            g.NFEs_Runs(run_id, 1)          = FEs;
        else
            g.n_rejected = g.n_rejected + 1;
            run_id = run_id - 1;            % reject, retry
        end
    end
end

function v = pad(v, n)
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

function print_config_summary(g)
    w = g.B_Weights(isfinite(g.B_Weights));
    if isempty(w)
        fprintf('  (no feasible runs)\n');
        return;
    end
    fprintf('  Best   = %10.4f\n', min(w));
    fprintf('  Mean   = %10.4f\n', mean(w));
    fprintf('  Worst  = %10.4f\n', max(w));
    fprintf('  SD     = %10.4f\n', std(w));
    fprintf('  AvgFEs = %10.1f  (attempts = %d, rejected = %d)\n', ...
            mean(g.NFEs_Runs), g.n_attempts, g.n_rejected);
end