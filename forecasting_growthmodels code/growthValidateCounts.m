function growthValidateCounts(y,method,conditionOnFirst)
%GROWTHVALIDATECOUNTS  Reject non-count observations used in a count fit.
% The reported row is one-based within the supplied observation vector.
if ~any(method == [1 3 4 5]), return, end
if nargin < 3, conditionOnFirst = false; end
first = 1 + double(conditionOnFirst ~= 0);
y = double(y(:));
v = y(first:end);
bad = find(~isfinite(v) | imag(v) ~= 0 | real(v) < 0 | real(v) ~= floor(real(v)), 1);
if ~isempty(bad)
    error('GrowthPredict:InvalidCount', ...
        ['Count likelihoods require finite nonnegative integers. Found %s at row %d. ' ...
         'Check for corrections after differencing.'], num2str(v(bad),17), first+bad-1);
end
end
