function T = growthForecastTable(timeGrid,observed,predictiveMedian,LB,UB,modelMedian)
% Build trajectory CSV rows on the model grid, including targets awaiting verification.
time = timeGrid(:);
data = NaN(size(time));
n = min(numel(data),numel(observed));
data(1:n) = observed(1:n);
T = table(time,data,predictiveMedian(:),LB(:),UB(:), ...
    'VariableNames',{'time','data','median','LB','UB'});
% point_forecast is the issued predictive median (v1.2.0; the model median before).
T = addForecastMedians(T,modelMedian,false);
end
