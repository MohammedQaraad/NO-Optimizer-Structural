function run_GO_frame_N20()
    xmin = 1; xmax = 267; dimension = 11; MaxFEs = 20000; Runs = 20; Parameter = 0.00001; seed = 42;
    %                 ^^^^^^^^ CHECK YOUR pool.m LENGTH
    
    fprintf('\n================ GO  N = 20  (Frame) ================\n');
    go_n20 = run_one_config(20, dimension, xmin, xmax, MaxFEs, Runs, Parameter, seed);
    save('go_frame_n20.mat', '-struct', 'go_n20');
    print_config_summary(go_n20);
end

function g = run_one_config(popsize, dimension, xmin, xmax, MaxFEs, Runs, Parameter, seed)
    rng(seed);
    g = struct('popsize',popsize,'MaxFEs',MaxFEs,'Runs',Runs,'seed',seed, ...
               'B_Designs',zeros(Runs,dimension),'B_Weights',nan(Runs,1), ...
               'B_P_Weights',nan(Runs,1),'Weights_History',nan(MaxFEs,Runs), ...
               'NFEs_Runs',nan(Runs,1),'n_attempts',0,'n_rejected',0);
    run_id = 0; max_attempts = Runs * 10;
    while run_id < Runs
        g.n_attempts = g.n_attempts + 1;
        if g.n_attempts > max_attempts, warning('Max attempts reached.'); break; end
        run_id = run_id + 1; t0 = tic;
        [gbestX, gbestweight, gbestfitness, gh_w, ~, FEs] = GO(popsize, dimension, xmin, xmax, MaxFEs, Parameter);
        feasible = isfinite(gbestweight) && (gbestweight == gbestfitness);
        fprintf('  Run %2d/%d: w = %10.4f  [%s]  FEs = %5d  (%.1fs)\n', run_id, Runs, gbestweight, ternary(feasible,'feasible','INFEASIBLE'), FEs, toc(t0));
        if feasible
            g.B_Designs(run_id,:) = gbestX; g.B_Weights(run_id) = gbestweight;
            g.B_P_Weights(run_id) = gbestfitness; g.Weights_History(:,run_id) = gh_w; g.NFEs_Runs(run_id) = FEs;
        else
            g.n_rejected = g.n_rejected + 1; run_id = run_id - 1;
        end
    end
end

function print_config_summary(g)
    w = g.B_Weights(isfinite(g.B_Weights));
    fprintf('  Best   = %10.4f\n  Mean   = %10.4f\n  Worst  = %10.4f\n  SD     = %10.4f\n', min(w), mean(w), max(w), std(w));
end
function s = ternary(c, a, b), if c, s = a; else, s = b; end, end