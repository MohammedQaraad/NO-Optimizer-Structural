function [p, h, stats] = ranksum(x, y, varargin)
%RANKSUM  Base-MATLAB replacement for Statistics Toolbox's ranksum (2-sample).
%
%  Implements the normal-approximation Wilcoxon rank-sum test with tie
%  correction and continuity correction.  This is exactly what MATLAB's
%  ranksum uses when both samples have >~10 elements, which is the case
%  for the 20-run comparison harness.
%
%  Usage identical to ranksum(x, y):
%      p = ranksum(x, y)
%      [p, h] = ranksum(x, y)
%      [p, h, stats] = ranksum(x, y)
%  Options 'alpha' and 'method' are accepted but only 'alpha' is honoured.
%
%  Notes
%  -----
%  * MATLAB function-resolution prefers the folder on the path with
%    higher priority; the folder you run from beats the toolbox, so this
%    shim will shadow the real ranksum.  Delete this file once the
%    Statistics Toolbox is fully installed.
%  * For samples <= 9 elements, MATLAB switches to an exact method; this
%    shim always uses the normal approximation.  Not an issue for n = 20.

    x = x(:); y = y(:);
    x = x(isfinite(x)); y = y(isfinite(y));
    n1 = numel(x); n2 = numel(y);
    if n1 < 1 || n2 < 1
        error('ranksum:EmptySample', 'Both samples must be non-empty.');
    end

    alpha = 0.05;
    for k = 1:2:numel(varargin)
        if ischar(varargin{k}) && strcmpi(varargin{k}, 'alpha')
            alpha = varargin{k+1};
        end
    end

    % --- pooled ranks with tie-averaging ---
    Z = [x; y];
    [~, sort_idx] = sort(Z);
    ranks = zeros(size(Z));
    ranks(sort_idx) = 1:numel(Z);
    [~, ~, ic] = unique(Z);
    for k = 1:max(ic)
        m = (ic == k);
        if sum(m) > 1
            ranks(m) = mean(ranks(m));
        end
    end

    R1 = sum(ranks(1:n1));
    U1 = R1 - n1*(n1+1)/2;

    % --- tie correction for the variance of U1 ---
    tie_sizes = accumarray(ic, 1);
    tie_corr  = sum(tie_sizes.^3 - tie_sizes) / ((n1+n2)*(n1+n2-1));
    mu        = n1 * n2 / 2;
    sigma2    = (n1*n2/12) * ((n1+n2+1) - tie_corr);
    sigma     = sqrt(max(sigma2, eps));

    % --- continuity-corrected z-statistic ---
    d = U1 - mu;
    if d == 0
        z = 0;
    else
        z = (d - sign(d)*0.5) / sigma;
    end

    % --- two-sided p-value using erfc (base MATLAB) ---
    %    1 - normcdf(z) == 0.5*erfc(z/sqrt(2))
    p = erfc(abs(z)/sqrt(2));
    p = min(max(p, 0), 1);
    h = (p < alpha);

    stats.zval    = z;
    stats.ranksum = U1;
end