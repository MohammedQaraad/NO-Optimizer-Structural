%% verify_designs.m  --  Step-1 diagnostic for the 72-bar truss
%  Runs fobj on the three design vectors that matter and reports
%  the weight, penalty factor, and per-constraint violations.
%  Prints a verdict per design.

clear; clc;
format long g

xmin = 1;  xmax = 64;
Lb = xmin * ones(1,16);
Ub = xmax * ones(1,16);

designs = {
    'Paper IHGO (Table 5)', [20 8 1 1 14 8 1 1 8 8 8 1 7 8 7 8];
    'Your IHGO (= your NO)', [20 8 1 1 14 8 1 1 8 7 1 1 3 8 6 8];
    'Your GO',               [18 7 1 1 15 7 1 1 10 8 1 6 2 9 9 9];
};

fprintf('\n%-24s | %10s | %12s | %10s | %s\n', ...
        'Design', 'Weight(lb)', 'Penalized', 'Penalty', 'Feasible?');
fprintf('%s\n', repmat('-', 1, 90));

for k = 1:size(designs,1)
    name = designs{k,1};
    X0   = designs{k,2};

    % Evaluate with strict penalty (final iteration settings)
    [X, fit, pfit, ~, ~, ~] = fobj(X0, Lb, Ub, 3990, 3990);

    feasible = (abs(pfit - fit) / max(fit, 1e-12)) < 1e-10;
    if feasible
        verdict = 'YES';
    else
        verdict = 'NO';
    end

    fprintf('%-24s | %10.4f | %12.4f | %10.4f | %s\n', ...
            name, fit, pfit, pfit/max(fit,1e-12), verdict);
end

% --- Also print the raw stress / displacement violations for the two
%     designs claimed to have equal weight, so we can see which is really
%     the more constrained one.
fprintf('\n-- Detailed constraint check for the two 389.3342 designs --\n');
check_detailed('[20 8 1 1 14 8 1 1 8 8 8 1 7 8 7 8]', 'Paper IHGO', Lb, Ub);
check_detailed('[20 8 1 1 14 8 1 1 8 7 1 1 3 8 6 8]', 'Your  IHGO', Lb, Ub);


% =====================================================================
function check_detailed(X0, label, Lb, Ub)

    % Build the same model fobj builds (copy of the logic, no penalty)
    AA_groups = X0;
    [poolarea] = pool;
    AA = zeros(1,72);
    AA(1,1:4)   = poolarea(1,AA_groups(1));
    AA(1,5:12)  = poolarea(1,AA_groups(2));
    AA(1,13:16) = poolarea(1,AA_groups(3));
    AA(1,17:18) = poolarea(1,AA_groups(4));
    AA(1,19:22) = poolarea(1,AA_groups(5));
    AA(1,23:30) = poolarea(1,AA_groups(6));
    AA(1,31:34) = poolarea(1,AA_groups(7));
    AA(1,35:36) = poolarea(1,AA_groups(8));
    AA(1,37:40) = poolarea(1,AA_groups(9));
    AA(1,41:48) = poolarea(1,AA_groups(10));
    AA(1,49:52) = poolarea(1,AA_groups(11));
    AA(1,53:54) = poolarea(1,AA_groups(12));
    AA(1,55:58) = poolarea(1,AA_groups(13));
    AA(1,59:66) = poolarea(1,AA_groups(14));
    AA(1,67:70) = poolarea(1,AA_groups(15));
    AA(1,71:72) = poolarea(1,AA_groups(16));

    E = 10000;  Density = 0.1;
    XCOORD = zeros(1,20); YCOORD = zeros(1,20); ZCOORD = zeros(1,20);
    for j=1:4
        ZCOORD(1,j)=0; ZCOORD(1,j+4)=60; ZCOORD(1,j+8)=120;
        ZCOORD(1,j+12)=180; ZCOORD(1,j+16)=240;
    end
    for j=1:5
        XCOORD(1,4*j-2)=120; XCOORD(1,4*j-1)=120;
        YCOORD(1,4*j)=120;   YCOORD(1,4*j-1)=120;
    end
    B = [1,5;2,6;3,7;4,8; 2,5;1,6;2,7;3,6; 3,8;4,7;1,8;4,5;
         5,6;6,7;7,8;5,8; 5,7;6,8;
         5,9;6,10;7,11;8,12; 6,9;5,10;6,11;7,10; 7,12;8,11;5,12;8,9;
         9,10;10,11;11,12;9,12; 9,11;10,12;
         9,13;10,14;11,15;12,16; 10,13;9,14;10,15;11,14; 11,16;12,15;9,16;12,13;
         13,14;14,15;15,16;13,16; 13,15;14,16;
         13,17;14,18;15,19;16,20; 14,17;13,18;14,19;15,18; 15,20;16,19;13,20;16,17;
         17,18;18,19;19,20;17,20; 17,19;18,20];

    Constr = zeros(1,60); Constr(1:12) = 1;
    Force  = zeros(2,60);
    Force(1,49)=5; Force(1,50)=5; Force(1,51)=-5;
    Force(2,49)=-5; Force(2,52)=-5; Force(2,55)=-5; Force(2,58)=-5;

    [R_SS,XT,YT,ZT,EAL,~,ELEM,B2] = Stiffness_Matrix(XCOORD,YCOORD,ZCOORD,AA,B,E,Constr);

    W = Density * sum(AA .* ELEM);
    fprintf('\n  [%s]  Sum A*L = %10.4f in^3  ->  weight = %10.4f lb\n', ...
            label, sum(AA.*ELEM), W);

    maxstress = 0; maxdisp = 0;
    for lc = 1:2
        [R_Force] = Reduced_Force(Force(lc,:), Constr);
        R_D = R_SS \ R_Force';
        D   = Displacements(R_D, Constr);
        S   = Stresses(B2, EAL, AA, ELEM, XT, YT, ZT, D);
        maxstress = max(maxstress, max(abs(S)));
        maxdisp   = max(maxdisp,   max(abs(D)));
        fprintf('    LC%d : max|stress| = %7.4f ksi   max|disp| = %7.4f in\n', ...
                lc, max(abs(S)), max(abs(D)));
    end
    fprintf('    --> %s   (limits: 25 ksi, 0.25 in)\n', ...
            ternary(maxstress<=25 && maxdisp<=0.25, 'FEASIBLE', '*** VIOLATED ***'));
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end