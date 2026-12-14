function width = growthIntervalLogWidth(lower,upper)
%GROWTHINTERVALLOGWIDTH  log10(upper/lower) of an interval, NaN unless both limits are positive.
%
%   width = growthIntervalLogWidth(lower,upper)
%
%   The span of a 95% bootstrap interval in decades (SCI): 1 means the interval
%   covers a factor of ten. Before v1.2.0 the runners evaluated
%   log10(upper/lower) directly, so a zero lower limit gave Inf and a negative
%   one a complex number. Same rule as quantdiffPII.m of QuantDiffForecast.

width = NaN(size(lower));
ok = lower>0 & upper>0;
width(ok) = log10(upper(ok))-log10(lower(ok));

end
