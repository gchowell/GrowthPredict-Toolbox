function [AICc,part1,part2,numparams,nEff]=getAICc(method1,dist1,flag1,fixI0,fval,n,fvalAdjust,nFree)
%GETAICC  Corrected Akaike information criterion of a growth-model fit.
%
%   [AICc, part1, part2, numparams, nEff] = getAICc(method1, dist1, flag1, fixI0, fval, n)
%   [...] = getAICc(method1, dist1, flag1, fixI0, fval, n, fvalAdjust)
%
%   fval        objective value at the fit (sum of squares for method1 = 0,
%               negative log-likelihood without the sum(log(y!)) term otherwise)
%   n           number of observations in the calibration window
%   fvalAdjust  (count likelihoods) amount that completes fval to the full
%               negative log-likelihood, from growthAICcCountAdjustment.
%               Omitted or empty -> 0, i.e. the value reported before
%               November 2026.
%
%   AICc = part1 + part2, part1 = -2 log L, part2 = 2k + 2k(k+1)/(nEff-k-1).
%
%   Revised November 2026 (following QuantDiffForecast):
%     * Least squares uses the complete Gaussian log-likelihood,
%           -2 log L = nEff*log(SSE/nEff) + nEff*log(2*pi) + nEff.
%       Compare models on a common observation scale and likelihood measure.
%     * nEff = n - 1 when fixI0 = 1: the first fitted value equals the first
%       observation by construction, so that point carries no information.
%     * Effect on least-squares model ranking within one window: with
%       fixI0 = 0 the new value differs from the former n*log(SSE) + ... by
%       a constant, so differences between models are unchanged. With
%       fixI0 = 1 the sample size is n - 1 instead of n, so differences
%       change by a factor (n-1)/n in the fit term and slightly in the
%       small-sample term; close calls can change order.
%     * Pass the optimizer nFree as the eighth argument for constrained fits.
%       The model-based count is retained for calls without bounds information.
%
%   Revised v1.2.0: with nEff <= k + 1 the small-sample term is not defined and
%   the function stops with the error GrowthPredict:getAICc:tooFewData, as
%   getAICc of QuantDiffForecast does. It used to return AICc = Inf with a
%   warning, and the two runners compared k with the window length (with > in
%   one and >= in the other), so a window that was too short for AICc was still
%   fitted and exported with AICc = Inf.

if nargin < 7 || isempty(fvalAdjust)
    fvalAdjust = 0;
end

if nargin < 8 || isempty(nFree)
    numparams = get_nparams(method1,dist1,flag1,fixI0);
else
    numparams = nFree + (method1 == 0);  % least squares estimates residual variance
end

nEff=n;
if ~isempty(fixI0) && fixI0==1
    nEff=n-1;
end

if nEff <= numparams + 1

    error('GrowthPredict:getAICc:tooFewData', ...
        ['AICc needs at least k + 2 informative data points: n = %g, k = %g estimated quantities ' ...
        '(k must be at most n - 2). Increase the calibration period.'], ...
        nEff,numparams);

end

part2=2*numparams + (2*numparams*(numparams+1))/(nEff-numparams-1);

switch method1

    case 0

        % An exact fit has no positive Gaussian variance estimate.
        % Keep the parameter count and penalty available for diagnostics.
        if fval==0
            warning('GrowthPredict:DegenerateAICc','Zero residual variance. Gaussian AICc is undefined.');
            part1=NaN;
            AICc=NaN;
            return
        end
        if ~isscalar(fval) || ~isfinite(fval) || fval<0
            error('GrowthPredict:InvalidSSE','SSE must be finite and nonnegative.');
        end
        if fval/nEff>0
            logMSE=log(fval/nEff);
        else
            logMSE=log(fval)-log(nEff); % division underflow for a positive SSE
        end
        part1=nEff*logMSE + nEff*log(2*pi) + nEff;

    otherwise

        part1=2*(fval+fvalAdjust);

end

AICc=part1+part2;

end
