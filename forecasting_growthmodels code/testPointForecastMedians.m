function testPointForecastMedians()
% Recompute point errors from the exported fields for a deliberately asymmetric example.
model = [5 6 7; 0 2 4; 5 6 7];
predictive = [-3 -1 1; -4 -2 1; 10 12 15];
obs = [1 3; 2 1; 3 4];
cal = obs(1,:);
[qc,qf] = computeQuantiles(cal,predictive,2);
raw = median(predictive,2);
T = addForecastMedians(table(raw,'VariableNames',{'median'}),median(model,2),true);
assert(isequal(T.predictive_median,[qc(:,12);qf(:,12)]));
assert(isequal(T.model_median,[6;2;6]));
assert(isequal(T.point_score_uses_model_median,1*ones(3,1)));
assert(isequal(T.point_forecast,[6;2;6]));
% Outputs are assigned here, outside the evalc string, and are not named mse or mae:
% a variable created inside evalc is unknown when MATLAB parses this file, so with the
% Deep Learning Toolbox installed mae(:,2) was read as a call to its function mae.
[~,~,~,~,~,~,~,mseF,maeF]=evalc('computeforecastperformance(cal,obs,model,predictive,2)');
err=obs(2:end,2)-T.point_forecast(2:end);
assert(max(abs(maeF(:,2)-cumsum(abs(err))./(1:2)'))<1e-12);
assert(max(abs(mseF(:,2)-cumsum(err.^2)./(1:2)'))<1e-12);
end
