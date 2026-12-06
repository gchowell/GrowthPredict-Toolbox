function [WISC,WISFS,quantilesc1,quantilesf1,atLead] = computeWIS(data1,datalatest,curvesforecasts2,forecastingperiod)
% Score the issued quantiles after truncation at zero, including the median.
% WISFS(h,2) is mean WIS over forecast leads 1 through h.
atLead = zeros(0,1);
n = size(data1,1);
if size(datalatest,1) < n + forecastingperiod
    [quantilesc1,~,levels] = computeQuantiles(data1,curvesforecasts2,0);
    WISC = mean(wisFromQuantiles(quantilesc1,datalatest(1:n,2),levels));
    WISFS = [];
    quantilesf1 = zeros(forecastingperiod,numel(levels));
    warning('forecasting period is too long to evaluate with available data');
    return
end
[quantilesc1,quantilesf1,levels] = computeQuantiles(data1,curvesforecasts2,forecastingperiod);
WISC = mean(wisFromQuantiles(quantilesc1,datalatest(1:n,2),levels));
WISFS = [];
if forecastingperiod > 0
    lead = (1:forecastingperiod)';
    atLead = wisFromQuantiles(quantilesf1,datalatest(n+lead,2),levels);
    WISFS = [lead, cumsum(atLead)./lead];
end
end
