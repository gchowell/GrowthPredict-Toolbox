function truth = growthForecastTruth(data, nCalibration, horizon, calibration)
% One observation per forecast lead. Unavailable outcomes remain missing.
growthValidateTimeGrid(data);
if size(data,1)<nCalibration || (nargin>=4 && size(calibration,2)>=2 && ...
        any(abs(calibration(:,1)-data(1:nCalibration,1))>1e-9))
    error('GrowthPredict:TimeGrid','Calibration and scoring time labels must agree.');
end
truth = NaN(horizon,1);
n = min(horizon, max(0,size(data,1)-nCalibration));
truth(1:n) = data(nCalibration+(1:n),2);
truth(~isfinite(truth)) = NaN;
end
