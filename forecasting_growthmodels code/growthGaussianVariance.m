function [var1,usable] = growthGaussianVariance(residuals, nEff, nFree)
%GROWTHGAUSSIANVARIANCE  Residual variance for least-squares bootstrap draws.
%   USABLE is false if Gaussian bootstrap sampling would collapse or overflow.
%   nEff excludes the first observation if it fixes the initial condition.
%   Its residual is then zero. nFree counts free curve parameters, including
%   an estimated initial condition. Only AICc counts the variance itself.
residualDF = nEff - nFree;
if residualDF <= 0
    error('GrowthPredict:GaussianDegreesOfFreedom', ...
        ['Gaussian bootstrap variance requires more informative observations ' ...
         'than free curve parameters. Increase the calibration period.']);
end
var1 = sum(residuals(:).^2) / residualDF;
usable = isfinite(var1) && var1>0;
end
