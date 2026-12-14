function point = growthPointForecast(curvesforecasts2)
%GROWTHPOINTFORECAST  Point forecast scored by MAE, MSE and RMSE.
%
%   point = growthPointForecast(curvesforecasts2)
%
%   curvesforecasts2  trajectories with observation noise, one row per time
%                     point and one column per trajectory (forecast_model12)
%   point             column: the median across the trajectories, set to zero
%                     where it is negative
%
%   This is the issued predictive median, the 0.50 quantile written to the
%   quantile files, and the point forecast of QuantDiffForecast. Since v1.2.0
%   the runners pass it to computeforecastperformance.m and
%   forecastScoresByHorizon.m. Before v1.2.0 they passed the model trajectories
%   without observation noise, whose median is still exported as model_median.

point = median(curvesforecasts2,2);
point(point<0) = 0;

end
