function [scores,baseline,columns] = forecastScoresByHorizon(data1,datalatest,curvesforecasts1,curvesforecasts2,forecastingperiod,baselineWindow)
%FORECASTSCORESBYHORIZON  Forecast scores of the model and of the flat baseline at every horizon.
%
%   [scores,baseline,columns] = forecastScoresByHorizon(data1,datalatest, ...
%       curvesforecasts1,curvesforecasts2,forecastingperiod)
%   [...] = forecastScoresByHorizon(...,baselineWindow)
%
%   The first five inputs are those of computeforecastperformance.m:
%     data1             observations available at the forecast origin, [time,value]
%     datalatest        observations from the start of the window to the end
%                       of the series, [time, value]
%     curvesforecasts1  point forecast: point errors use the row median of
%                       this input. The runner passes one column, the issued
%                       predictive median (growthPointForecast.m); before
%                       v1.2.0 it passed the model trajectories of the
%                       bootstrap refits
%     curvesforecasts2  trajectories with observation noise; coverage and
%                       WIS use them
%     forecastingperiod forecast horizon
%   baselineWindow      averaging window of the baseline (default 1, the last
%                       observation; see baselineForecast.m)
%
%   The baseline is built from the observations of the calibration window and
%   scored with the functions that score the model (computeWIS.m,
%   computeforecastperformance.m), on the same held-out observations.
%
%   scores    one row per model and horizon, 2*horizon rows; empty (0-by-11)
%             without a forecast. Unverified scores are NaN:
%      1  model: 0 = flat baseline, 1 = growth model
%      2  horizon h
%      3  MAE over forecast steps 1 to h
%      4  MSE over forecast steps 1 to h
%      5  coverage of the 95% prediction interval over steps 1 to h (%)
%      6  WIS over forecast steps 1 to h
%      7  WIS of the baseline over the same steps
%      8  WIS relative to the baseline, column 6 / column 7 (below 1: better
%         than the baseline)
%      9  absolute error at step h alone
%      10 coverage of the 95% prediction interval at step h alone (0 or 100)
%      11 WIS at step h alone
%   Columns 3 to 6 are the values of performance-forecasting-*.csv, which
%   summarize the first h steps together. Columns 9 to 11 separate the steps
%   (scoresAtStep.m), so that an error one step ahead is not averaged with an
%   error four steps ahead.
%
%   baseline  output of baselineForecast.m ([] when scores is empty)
%   columns   names of the columns of scores
%
%   If the window is too short to give the baseline an interval, its MAE and
%   MSE are reported, its WIS and coverage are NaN, and a warning is issued.

columns = {'model','horizon','MAE','MSE','Coverage 95%PI','WIS','WIS of the baseline', ...
    'WIS relative to baseline','absolute error at this step','Coverage 95%PI at this step','WIS at this step'};

scores = zeros(0,numel(columns));
baseline = [];

if nargin<6 || isempty(baselineWindow)
    baselineWindow = 1;
end

tf2 = size(data1,1);
h = forecastingperiod;

if h<1
    return
end

if size(data1,2) >= 2
    yc = data1(:,2);  % as reported at the forecast origin
else
    yc = datalatest(1:tf2,2);  % older length-only inputs
end

% Empty growth trajectories mean inference was withheld. Keep the baseline
% and lead identifiers, with missing model scores (including coverage).
withheld=isempty(curvesforecasts1) && isempty(curvesforecasts2);
if ~withheld
    [~,~,~,~,~,~,MSEFS,MAEFS,PIFS] = computeforecastperformance(data1,datalatest,curvesforecasts1,curvesforecasts2,h);
    [~,WISFS,~,issued,wisStep] = computeWIS(data1,datalatest,curvesforecasts2,h);
end

% flat baseline
baseline = baselineForecast(yc,h,baselineWindow);

hasInterval = all(isfinite(baseline.samples(:)));
if hasInterval
    samples = baseline.samples;
else
    samples = [baseline.point baseline.point];
end

% curves in the layout of the model curves: calibration rows hold the data
% (they are not scored), forecast rows hold the baseline
baseline1 = [yc;baseline.point];
baseline2 = [repmat(yc,1,size(samples,2));samples];

[~,~,~,~,~,~,MSEFS_base,MAEFS_base,PIFS_base] = computeforecastperformance(data1,datalatest,baseline1,baseline2,h);

if hasInterval
    [~,WISFS_base,~,issuedBase,wisStepBase] = computeWIS(data1,datalatest,baseline2,h);
else
    % too few past errors for an interval: point scores only
    WISFS_base = [(1:h)' NaN(h,1)];
    PIFS_base(:,2) = NaN;
    wisStepBase = NaN(h,1);
    issuedBase = NaN(h,23);
    warning('GrowthPredict:BaselineWithoutInterval', ...
        ['The calibration window is too short to give the flat baseline an interval ', ...
         '(%d observations, window %d, horizon %d). Its MAE and MSE are reported; its WIS and coverage are not.'], ...
        tf2,baseline.window,h);
end

rows = tf2+(1:h);
truth = growthForecastTruth(datalatest,tf2,h,data1);
scores=localBlock(0,MAEFS_base(:,2),MSEFS_base(:,2),PIFS_base(:,2),WISFS_base(:,2), ...
    WISFS_base(:,2),wisStepBase,truth,baseline.point,issuedBase);
if withheld
    scores=[scores;ones(h,1) (1:h)' NaN(h,9)];
else
    scores=[scores;localBlock(1,MAEFS(:,2),MSEFS(:,2),PIFS(:,2),WISFS(:,2), ...
        WISFS_base(:,2),wisStep,truth,median(curvesforecasts1(rows,:),2),issued)];
end

end


% <============================================================================>
% <============================ Local functions ===============================>
% <============================================================================>

function block = localBlock(model,MAE,MSE,PI,WIS,WISbase,wisStep,truth,point,issued)
% Rows of one model: scores over steps 1 to h, and at step h alone.

h = numel(MAE);

relative = NaN(h,1);
positive = WISbase>0;
relative(positive) = WIS(positive)./WISbase(positive);

errorStep = abs(truth-point);
lower = issued(:,2); upper = issued(:,22);
coverageStep = 100*double(truth>=lower & truth<=upper);
coverageStep(~isfinite(truth) | ~isfinite(lower) | ~isfinite(upper)) = NaN;

block = [model+zeros(h,1) (1:h)' MAE MSE PI WIS WISbase relative errorStep coverageStep wisStep];

end
