function [doubles,sequence,curves,rt] = growthSkippedPlot(file,folder,s,i,gi)
%GROWTHSKIPPEDPLOT Keep the observed series and window dates in exports.
% Never draw a fit or infer doubling times or Rt from a withheld estimate.
% Write matching files so earlier flat copies cannot supply stale forecasts.
S = load(file,'timevect2','data_all');
t = S.timevect2(:);
n = numel(t);
obs = S.data_all(:);
forecast = strcmp(s.mode,'forecast');
missing = NaN(n,1);
curves = NaN(n,s.M);
doubles = NaN(1,3);
sequence = zeros(0,5);
rt = [t(end) NaN(1,4)];
flag = sprintf('-flag1-%g',s.flag1);
start = sprintf('-tstart-%g',i);
settings = sprintf('-fixI0-%g-method-%g-dist-%g',s.fixI0,s.method1,s.dist1);
suffix = sprintf('-calibrationperiod-%g-horizon-%g-%s-%s.csv', ...
    s.windowsize1,s.forecastingperiod,s.disease,s.datatype);
first = [flag start settings suffix];
last = [flag settings start suffix];
if forecast
    T = growthForecastTable(t,obs,missing,missing,missing,missing);
    T.point_score_uses_model_median = missing;
    writetable(T,fullfile(folder,['Forecast' last]));
else
    T = array2table([t obs(1:n) NaN(n,3)], ...
        'VariableNames',{'time','data','median','LB','UB'});
    writetable(T,fullfile(folder,['Fit' first]));
end
T = array2table(sequence,'VariableNames', ...
    {'i_th doubling','db mean','db 95%CI LB','db 95% CI UB','prob. i_th doubling'});
writetable(T,fullfile(folder,['doublingtimes' first]));
levels = [.01 .025 .05:.05:.95 .975 .99];
names = arrayfun(@(q) sprintf('Q_%.3f',q),levels,'UniformOutput',false);
T = array2table(NaN(n,numel(levels)),'VariableNames',names);
if forecast
    writetable(T,fullfile(folder,['quantile-forecast' last]));
    writetable(T,fullfile(folder,['quantile' first]));
else
    writetable(T,fullfile(folder,['quantile-fit' first]));
end
if nargin>=5
    T = array2table(rt,'VariableNames', ...
        {'time','Rt median','Rt 95%CI LB','Rt 95% CI UB','GI coverage'});
    writetable(T,fullfile(gi,['Rt' first]));
end
end
