function r = normrnd(mu, sigma, varargin)
%NORMRND  Base-MATLAB replacement for Statistics Toolbox's normrnd.

    if nargin < 2
        error('normrnd:NotEnoughInputs', 'normrnd requires mu, sigma.');
    end

    if nargin == 2
        if isscalar(mu) && isscalar(sigma)
            r = mu + sigma * randn();
        else
            if isscalar(mu),    mu    = mu    * ones(size(sigma)); end
            if isscalar(sigma), sigma = sigma * ones(size(mu));    end
            r = mu + sigma .* randn(size(mu));
        end
        return;
    end

    if numel(varargin) == 1 && numel(varargin{1}) > 1
        sz = varargin{1};
    else
        sz = [varargin{:}];
    end
    if isempty(sz), sz = 1; end

    if isscalar(mu) && isscalar(sigma)
        r = mu + sigma * randn(sz);
    else
        if isscalar(mu),    mu    = mu    * ones(sz); end
        if isscalar(sigma), sigma = sigma * ones(sz); end
        r = mu + sigma .* randn(sz);
    end
end