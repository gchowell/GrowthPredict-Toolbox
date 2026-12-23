function [adj, info] = growthAICcCountAdjustment(method1, ydata, fixI0, alpha, d, conditioned)
%GROWTHAICCCOUNTADJUSTMENT  Complete the count objective to a full log-likelihood for AICc.
%
%   [adj, info] = growthAICcCountAdjustment(method1, ydata, fixI0, alpha, d)
%
%   For count methods, restore the log-factorials of the informative counts.
%   Current fits already omit a pinned first row (conditioned=true by default).
%   For older all-row objectives pass conditioned=false and the fitted alpha and d.
%   Least-squares fits require no count-likelihood adjustment.

adj = 0;
info = struct('logFactorialTerm', 0, 'firstPointTerm', 0, 'nInformative', numel(ydata));

if ~any(method1 == [1 3 4 5])
    return
end
if nargin < 4 || isempty(alpha), alpha = 1; end
if nargin < 5 || isempty(d),     d = 1;     end

y = double(ydata(:));

pinned = false(size(y));
if nargin >= 3 && ~isempty(fixI0) && fixI0 == 1 && ~isempty(y)
    pinned(1) = true;
end

growthValidateCounts(y, method1, any(pinned));
logFact = sum(gammaln(y(~pinned) + 1));

firstTerm = 0;
% A conditional fitting objective has already omitted the first term.
if any(pinned) && nargin >= 6 && ~conditioned
    y1 = y(pinned);
    firstTerm = growthObjectiveValue(y1, y1, method1, alpha, d);
end

adj = logFact - firstTerm;
info = struct('logFactorialTerm', logFact, 'firstPointTerm', firstTerm, 'nInformative', nnz(~pinned));

end
