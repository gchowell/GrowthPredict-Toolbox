function testPointForecastMedians()
% Recompute point errors from the exported fields for a deliberately asymmetric example.
model = [5 6 7; 0 2 4; 5 6 7];
predictive = [-3 -1 1; -4 -2 1; 10 12 15];
obs = [1 3; 2 1; 3 4];
cal = obs(1,:);
[qc,qf] = computeQuantiles(cal,predictive,2);
raw = median(predictive,2);
T = growthForecastTable((0:2)',obs(:,2),raw,raw,raw,median(model,2));
assert(isequal(T.predictive_median,[qc(:,12);qf(:,12)]));
assert(isequal(T.model_median,[6;2;6]));
% Since v1.2.0 the point forecast is the issued predictive median, as in QuantDiffForecast.
assert(isequal(T.point_score_uses_model_median,0*ones(3,1)));
assert(isequal(T.point_forecast,[0;0;12]));
assert(isequal(T.point_forecast,growthPointForecast(predictive)));
% A direct call avoids multi-output evalc in Octave and name conflicts
% with the Deep Learning Toolbox functions mse and mae in MATLAB.
[~,~,~,~,~,~,mseF,maeF] = computeforecastperformance(cal,obs,growthPointForecast(predictive),predictive,2);
err=obs(2:end,2)-T.point_forecast(2:end);
assert(max(abs(maeF(:,2)-cumsum(abs(err))./(1:2)'))<1e-12);
assert(max(abs(mseF(:,2)-cumsum(err.^2)./(1:2)'))<1e-12);
end
