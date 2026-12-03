function step = scoresAtStep(average)
%SCORESATSTEP  Score at step h alone, from the averages over the first h steps.
%
%   step = scoresAtStep(average)
%
%   average  one row per forecast (window) and one column per horizon:
%            average(k,h) is the mean of a score (absolute error, WIS,
%            coverage, ...) over forecast steps 1 to h, as computeWIS.m and
%            computeforecastperformance.m return it
%   step     same size: the score of step h alone,
%                h*average(h) - (h-1)*average(h-1)
%
%   The identity is exact for any score that is a mean over the steps. NaN
%   stays NaN. No toolbox is required.

[nRows,nHorizons] = size(average);

steps = repmat(1:nHorizons,nRows,1);

step = steps.*average-(steps-1).*[zeros(nRows,1) average(:,1:end-1)];

end
