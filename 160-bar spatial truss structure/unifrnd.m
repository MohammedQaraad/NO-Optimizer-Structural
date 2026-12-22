function r = unifrnd(a, b, varargin)
%UNIFRND  Base-MATLAB replacement for Statistics Toolbox's unifrnd.
%
%  Supports the call signatures used by metaheuristic code:
%      unifrnd(a, b)               -> scalar in [a, b]
%      unifrnd(a, b, m, n, ...)    -> m x n x ... array in [a, b]
%      unifrnd(a, b, sz)           -> array of size sz
%      unifrnd(a, b) with arrays   -> element-wise in [a(i), b(i)]
%
%  If the toolbox function exists elsewhere on the path, this file will
%  shadow it.  Delete this file once you install Statistics Toolbox.

    if nargin < 2
        error('unifrnd:NotEnoughInputs', ...
              'unifrnd requires at least two inputs (a, b).');
    end

    % ---- unifrnd(a, b): scalar / element-wise ----
    if nargin == 2
        if isscalar(a) && isscalar(b)
            r = a + (b - a) * rand();
        else
            if isscalar(a), a = a * ones(size(b)); end
            if isscalar(b), b = b * ones(size(a)); end
            if ~isequal(size(a), size(b))
                error('unifrnd:SizeMismatch', ...
                      'Arrays A and B must be the same size, or scalar.');
            end
            r = a + (b - a) .* rand(size(a));
        end
        return;
    end

    % ---- unifrnd(a, b, m, n, ...) or unifrnd(a, b, sz) ----
    if numel(varargin) == 1 && numel(varargin{1}) > 1
        sz = varargin{1};          % size vector
    else
        sz = [varargin{:}];        % individual dims
    end
    if isempty(sz), sz = 1; end

    if isscalar(a) && isscalar(b)
        r = a + (b - a) * rand(sz);
    else
        if isscalar(a), a = a * ones(sz); end
        if isscalar(b), b = b * ones(sz); end
        if ~isequal(size(a), sz) || ~isequal(size(b), sz)
            if ~isequal(size(a), size(b))
                error('unifrnd:SizeMismatch', ...
                      'Cannot broadcast A and B to the requested size.');
            end
            r = a + (b - a) .* rand(size(a));
        else
            r = a + (b - a) .* rand(sz);
        end
    end
end