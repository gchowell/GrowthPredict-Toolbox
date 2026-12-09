function truth = growthForecastTruth(data, nCalibration, horizon)
% One observation per forecast lead. Unavailable outcomes remain missing.
truth = NaN(horizon,1);
n = min(horizon, max(0,size(data,1)-nCalibration));
truth(1:n) = data(nCalibration+(1:n),2);
truth(~isfinite(truth)) = NaN;
end
