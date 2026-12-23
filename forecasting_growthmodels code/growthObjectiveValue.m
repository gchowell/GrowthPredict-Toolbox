function objfunction = growthObjectiveValue(fitcurve, observations, method1, alpha, d, conditionOnFirst)
%GROWTHOBJECTIVEVALUE  Score a fitted incidence curve against the data.
%
%   objfunction = growthObjectiveValue(fitcurve, observations, method1, alpha, d)
%
%   method1 = 0  sum of squared residuals
%           = 1  Poisson negative log-likelihood
%           = 3  negative binomial NLL, VAR = mean + alpha*mean
%           = 4  negative binomial NLL, VAR = mean + alpha*mean^2
%           = 5  negative binomial NLL, VAR = mean + alpha*mean^d
%
%   The likelihoods leave out the term that depends only on the data,
%   sum(log(y!)); growthAICcCountAdjustment adds it back for AICc.
%
%   Zero means are exact. A positive count at zero mean has infinite
%   negative log-likelihood. Invalid observations raise an error.
if nargin < 4, alpha = 1; end
if nargin < 5, d = 1; end
if nargin < 6, conditionOnFirst = false; end

if ~isvector(fitcurve) || ~isvector(observations) || isempty(fitcurve) || ...
        numel(fitcurve) ~= numel(observations) || ...
        ~isreal(fitcurve) || ~isreal(observations) || ...
        any(~isfinite(fitcurve(:)))
    error('GrowthPredict:growthObjectiveValue:InvalidInput', ...
        'A score requires matching finite real observation and curve vectors.');
end

yfit  = double(fitcurve(:));
ydata = double(observations(:));
growthValidateCounts(ydata, method1, conditionOnFirst);
if any(~isfinite(ydata))
    error('GrowthPredict:growthObjectiveValue:InvalidInput', ...
        'A score requires matching finite real observation and curve vectors.');
end

if any(yfit < 0)
    error('GrowthPredict:growthObjectiveValue:NegativeCurve', ...
        'The fitted incidence curve must be nonnegative.');
end

if conditionOnFirst
    yfit = yfit(2:end);
    ydata = ydata(2:end);
end
switch method1
    case 0
        objfunction = sum((ydata - yfit).^2);
    case {1, 3, 4, 5}
        if method1 ~= 1
            if method1 == 3, d = 1; elseif method1 == 4, d = 2; end
            if ~isscalar(alpha) || ~isreal(alpha) || ~isfinite(alpha) || alpha <= 0 || ...
                    ~isscalar(d) || ~isreal(d) || ~isfinite(d) || d <= 0
                error('GrowthPredict:growthObjectiveValue:InvalidObjective', ...
                    'Negative-binomial dispersion and power must be finite and positive.');
            end
        end
        % At zero mean the count distribution puts all mass at zero.
        zero = yfit == 0;
        if any(ydata(zero) > 0)
            objfunction = Inf;
            return
        end
        yfit = yfit(~zero);
        ydata = ydata(~zero);
        if method1 == 1
            objfunction = sum(yfit - ydata .* log(yfit));
        else
            objfunction = negbinNLL(yfit, ydata, alpha, d);
        end
    otherwise
        error('GrowthPredict:growthObjectiveValue:UnsupportedMethod', ...
            'method1 = %g is not supported; use 0, 1, 3, 4 or 5.', method1);

end

if ~isscalar(objfunction) || ~isreal(objfunction) || ~isfinite(objfunction)
    error('GrowthPredict:growthObjectiveValue:InvalidObjective', ...
        'The parameters do not give a finite real objective.');
end

end

function nll = negbinNLL(mu, y, alpha, d)
% NLL excluding log(y!), for mu > 0 and variance mu + alpha*mu^d.
% v = alpha * mu^(d-1), m = mu/v. Work per row is independent of y.
logMu = log(mu);
logV = log(alpha) + (d-1).*logMu;
logM = logMu-logV;
large = logM >= log(256);
terms = zeros(size(mu));

if any(large)
    % Stirling expansion of log Gamma(m+y) - log Gamma(m) - y*log(m).
    % At m >= 256 the first omitted term is <= 1/(1260*256^5).
    % Inverse shape handles even m beyond floating-point range.
    k = y(large);
    invM = exp(-logM(large));
    x = k.*invM;
    invNext = invM./(1+x);
    correction = k.*(log1pRatio(x)-1) + (k-.5).*log1p(x) ...
        + (invNext-invM)/12 - (invNext.^3-invM.^3)/360;
    v = exp(logV(large));
    terms(large) = correction + k.*(logMu(large)-log1p(v)) - mu(large).*log1pRatio(v);
end

if any(~large)
    % Gamma(m) = Gamma(1+m)/m remains stable for tiny shape. At
    % k=0 the rising factorial is exactly one, even when m underflows.
    lm = logM(~large);
    m = exp(lm);
    k = y(~large);
    rising = zeros(size(m));
    pos = k > 0;
    rising(pos) = gammaln(m(pos)+k(pos)) - gammaln(1+m(pos)) + lm(pos);
    x = logV(~large);
    soft = log1p(exp(-abs(x)));
    terms(~large) = rising - k.*(max(-x,0)+soft) - m.*(max(x,0)+soft);
end
nll = -sum(terms);
end

function ratio = log1pRatio(v)
% Extend log(1+v)/v continuously to v=0.
ratio = ones(size(v));
nz = v ~= 0;
ratio(nz) = log1p(v(nz))./v(nz);
end
