%-----------------------------------------------------------------
% Nemertea Optimization (NO) - MATLAB port for the IHGO test-bed
% Drop-in replacement for GO.m / IHGO.m: same inputs, same outputs,
% same fobj(X,Lb,Ub,FEs,MaxFEs) interface, same termination rule.
%
% Changes relative to NO.py (needed for discrete index design variables):
%   1) Every candidate goes through fobj, which rounds and clips it, and
%      the ROUNDED position returned by fobj is what gets stored.
%   2) Evaluations are counted one by one (a missed strike costs 2 FEs)
%      and the run stops exactly at MaxFEs.
%   3) The 1/5-rule step size sigma has a floor of one index step
%      (1/range). The Python floor (1e-15) would produce moves that
%      round back to the same design, wasting FEs in a discrete space.
%   4) Same stopping test as IHGO: abs(mean(fitness)/min(fitness)-1) < Parameter
%-----------------------------------------------------------------

function [gbestX,gbestweight,gbestfitness,gbesthistory_weight,gbesthistory_fitness,FEs,e1,e2,e3,P1,P2,P3] = NO(popsize,dimension,xmin,xmax,MaxFEs,Parameter)

%% Parameter setting (the only algorithm parameter is S_c)
S_c = 5;
P1 = S_c; P2 = NaN; P3 = NaN;     % P1 returns S_c; P2/P3 unused (kept for signature compatibility)
FEs = 0;

%% Initialization
VarMin = xmin*ones(1,dimension);
VarMax = xmax*ones(1,dimension);
scale  = VarMax - VarMin;
sigma_min = 1/(xmax-xmin);        % one index step, as a fraction of the range
sigma_max = 0.5;

x = xmin + (xmax-xmin)*rand(popsize,dimension);   % no toolbox needed (replaces unifrnd)
weight  = zeros(popsize,1);
fitness = zeros(popsize,1);
sigma     = 0.2*ones(popsize,1);
last_step = zeros(popsize,dimension);
stagn     = zeros(popsize,1);
gbesthistory_fitness = zeros(MaxFEs,1);
gbesthistory_weight  = zeros(MaxFEs,1);
gbestfitness = inf;
gbestweight = inf;
gbestX = x(1,:);

for i = 1:popsize
    FEs = FEs+1;
    [x(i,:),weight(i,1),fitness(i,1),e1,e2,e3] = fobj(x(i,:),VarMin,VarMax,FEs,MaxFEs);
    if fitness(i,1) < gbestfitness
        gbestfitness = fitness(i,1);
        gbestweight = weight(i,1);
        gbestX = x(i,:);
    end
    gbesthistory_fitness(FEs,1) = gbestfitness;
    gbesthistory_weight(FEs,1) = gbestweight;
end

%% Main loop
while FEs < MaxFEs

    [~,ind] = sort(fitness);              % ind(1) = best worm
    rnk = zeros(popsize,1);
    rnk(ind) = (1:popsize)';              % rnk = 1 means leader
    f_best  = fitness(ind(1));
    f_worst = fitness(ind(end));
    f_norm  = (fitness - f_best)/(f_worst - f_best + 1e-300);

    for i = 1:popsize

        is_leader = (rnk(i) == 1);

        if stagn(i) >= S_c && ~is_leader
            %% ============ STRIKE ============
            diff = gbestX - x(i,:);
            lam = rand()*(1 + f_norm(i));
            x_s = x(i,:) + lam*diff;
            x_s = x_s + 0.1*abs(diff).*randn(1,dimension)*(1 - f_norm(i) + 0.1);

            FEs = FEs+1;
            [x_s,w_s,f_s,e1,e2,e3] = fobj(x_s,VarMin,VarMax,FEs,MaxFEs);
            gbest_check = false;

            if f_s < fitness(i)                       % capture
                last_step(i,:) = x_s - x(i,:);
                x(i,:) = x_s; fitness(i) = f_s; weight(i) = w_s;
                stagn(i) = 0;
                gbest_check = true;
            else                                      % miss: retract + escape
                % the failed strike is still a valid evaluated design
                if f_s < gbestfitness
                    gbestfitness = f_s; gbestweight = w_s; gbestX = x_s;
                end
                gbesthistory_fitness(FEs,1) = gbestfitness;
                gbesthistory_weight(FEs,1)  = gbestweight;
                if FEs >= MaxFEs, break; end

                x_e = x(i,:) + 0.5*abs(diff).*randn(1,dimension);
                FEs = FEs+1;
                [x_e,w_e,f_e,e1,e2,e3] = fobj(x_e,VarMin,VarMax,FEs,MaxFEs);
                x(i,:) = x_e; fitness(i) = f_e; weight(i) = w_e;   % unconditional
                last_step(i,:) = 0;
                sigma(i) = max(sigma(i),sigma_min);
                stagn(i) = 0;
                gbest_check = true;
            end
        else
            %% ============ TAXIS ============
            probing = is_leader || rand() < 0.5;
            if probing
                % mechanotaxis: tactile probing of a few coordinates
                mask = rand(1,dimension) < max(1/dimension, rand());
                x_n = x(i,:) + mask.*(sigma(i)*scale.*randn(1,dimension));
            else
                % chemotaxis: drift toward a better worm + persistence + neighbour contact
                k = ind(randi(rnk(i)-1));
                ab = randi(popsize,1,2);
                x_n = x(i,:) + rand(1,dimension).*(x(k,:) - x(i,:)) ...
                    + rand()*last_step(i,:) ...
                    + rand()*(x(ab(1),:) - x(ab(2),:));
            end

            FEs = FEs+1;
            [x_n,w_n,f_n,e1,e2,e3] = fobj(x_n,VarMin,VarMax,FEs,MaxFEs);

            if f_n < fitness(i)                       % greedy acceptance
                last_step(i,:) = x_n - x(i,:);
                x(i,:) = x_n; fitness(i) = f_n; weight(i) = w_n;
                stagn(i) = 0;
                if probing
                    sigma(i) = min(sigma(i)*1.5, sigma_max);   % 1/5-rule: widen
                end
            else
                last_step(i,:) = last_step(i,:)*0.5;
                stagn(i) = stagn(i)+1;
                if probing
                    sigma(i) = max(sigma(i)*0.9, sigma_min);   % 1/5-rule: narrow
                end
            end
            gbest_check = true;
        end

        if gbest_check
            if fitness(i) < gbestfitness
                gbestfitness = fitness(i);
                gbestweight = weight(i);
                gbestX = x(i,:);
            end
            gbesthistory_fitness(FEs,1) = gbestfitness;
            gbesthistory_weight(FEs,1)  = gbestweight;
        end
        if FEs >= MaxFEs, break; end
    end

    if FEs < MaxFEs && abs((mean(fitness)/min(fitness))-1) < Parameter
        break
    end
end

%% Deal with the situation of too little or too much evaluation
if FEs < MaxFEs
    gbesthistory_fitness(FEs+1:MaxFEs,1) = gbestfitness;
    gbesthistory_weight(FEs+1:MaxFEs,1)  = gbestweight;
end

end
