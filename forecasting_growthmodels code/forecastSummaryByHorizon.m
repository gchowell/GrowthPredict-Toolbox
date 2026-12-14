function [summary,columns] = forecastSummaryByHorizon(scores,horizon)
%FORECASTSUMMARYBYHORIZON  Average forecast scores over the rolling windows, by model and horizon.
%
%   [summary,columns] = forecastSummaryByHorizon(scores,horizon)
%
%   scores   one row per window, model and horizon, as collected by
%            Run_Forecasting_GrowthModels.m: window start, model, horizon,
%            MAE, MSE, coverage of the 95% PI (%), WIS, WIS of the baseline
%            (further columns are ignored). Model 0 is the flat baseline
%            (baselineForecast.m). The scores of horizon h are averages over
%            the first h steps of a forecast.
%   horizon  the largest horizon
%
%   summary  one row per model and horizon:
%     1  model
%     2  horizon h
%     3  number of windows with a score
%     4  MAE over the first h steps, mean over the windows
%     5  coverage of the 95% PI over the first h steps (%), mean over the windows
%     6  WIS over the first h steps, mean over the windows
%     7  WIS relative to the baseline, ratio of means: mean WIS of the model /
%        mean WIS of the baseline, over the windows where both have a value
%     8  WIS relative to the baseline, typical ratio: geometric mean over the
%        windows of (WIS of the model / WIS of the baseline)
%     9  share of windows on which the model's WIS is below the baseline's
%        (a tie counts half)
%     10 MAE relative to the baseline, ratio of means
%     11 WIS at step h alone, mean over the windows
%     12 WIS at step h alone relative to the baseline, ratio of means
%     13 coverage of the 95% PI at step h alone (%): the share of windows in
%        which the observation at step h was inside the interval
%     14 MAE at step h alone, mean over the windows
%     15 MAE at step h alone relative to the baseline, ratio of means
%
%   The score at step h alone is recovered from the averages (scoresAtStep.m).
%   Where columns 10 to 12 of scores hold the same score computed directly, that
%   value is used, which avoids the rounding error of the difference.
%   Columns 7, 10, 12 and 15 weigh windows with large counts more (the scores
%   grow with the counts); columns 8 and 9 weigh every window the same. Values
%   below 1 (column 9: above 0.5) favour the model. Rolling windows overlap,
%   so their scores are not independent: a difference seen on a handful of
%   windows is weak evidence.
%
%   Ported from subepidemicRollingSummary.m of the SubEpiPredict toolbox, with
%   columns 14 and 15 added. No toolbox is required.

columns = {'model','horizon','windows','MAE','Coverage 95%PI','WIS', ...
    'WIS relative to baseline (ratio of means)','WIS relative to baseline (typical ratio)', ...
    'share of windows better than baseline','MAE relative to baseline (ratio of means)', ...
    'WIS at this step','WIS at this step relative to baseline','Coverage 95%PI at this step', ...
    'MAE at this step','MAE at this step relative to baseline'};

nColumns = numel(columns);

summary = zeros(0,nColumns);

if isempty(scores)
    return
end

windows = unique(scores(:,1));
models = unique(scores(:,2));
nWindows = numel(windows);

% scores of each model as window-by-horizon arrays (NaN where there is no row)
maeOf = cell(numel(models),1); covOf = maeOf; wisOf = maeOf;
leadScores = cell(numel(models),1);
for m = 1:numel(models)
    maeOf{m} = NaN(nWindows,horizon); covOf{m} = NaN(nWindows,horizon); wisOf{m} = NaN(nWindows,horizon);
    rowsModel = scores(scores(:,2)==models(m),:);
    [~,windowIndex] = ismember(rowsModel(:,1),windows);
    for k = 1:size(rowsModel,1)
        h = rowsModel(k,3);
        if h>=1 && h<=horizon
            maeOf{m}(windowIndex(k),h) = rowsModel(k,4);
            covOf{m}(windowIndex(k),h) = rowsModel(k,6);
            wisOf{m}(windowIndex(k),h) = rowsModel(k,7);
        end
    end
    step = cat(3,scoresAtStep(maeOf{m}),scoresAtStep(covOf{m}),scoresAtStep(wisOf{m}));
    % Differencing the running means, h*average(h) - (h-1)*average(h-1), leaves
    % rounding error of the order of 1e-14, which showed as a coverage of -0.0.
    % Where columns 10 to 12 hold the score that forecastScoresByHorizon.m computed
    % directly for step h, and it agrees with the difference, the direct value is
    % used (v1.2.1). It is also used when a missing earlier outcome prevents
    % differencing. Other content of those columns is ignored, as before.
    if size(rowsModel,2) >= 12
        for k = 1:size(rowsModel,1)
            h = rowsModel(k,3);
            if h >= 1 && h <= horizon
                direct = reshape(rowsModel(k,10:12),1,1,3);
                current = step(windowIndex(k),h,:);
                missing = ~isfinite(current);
                agrees = isfinite(direct) & ~missing & abs(direct-current) <= 1e-8*max(1,abs(current));
                current(missing | agrees) = direct(missing | agrees);
                step(windowIndex(k),h,:) = current;
            end
        end
    end
    leadScores{m} = step;
end

base = find(models==0,1);

for m = 1:numel(models)

    maeM = maeOf{m}; covM = covOf{m}; wisM = wisOf{m};

    % scores at step h alone
    wisStep = leadScores{m}(:,:,3);
    covStep = leadScores{m}(:,:,2);
    maeStep = leadScores{m}(:,:,1);

    if isempty(base)
        maeB = NaN(nWindows,horizon); wisB = maeB; wisStepB = maeB; maeStepB = maeB;
    else
        maeB = maeOf{base}; wisB = wisOf{base};
        wisStepB = leadScores{base}(:,:,3);
        maeStepB = leadScores{base}(:,:,1);
    end

    for h = 1:horizon

        row = NaN(1,nColumns);
        row(1) = models(m);
        row(2) = h;

        have = isfinite(maeM(:,h));
        row(3) = sum(have);
        if any(have), row(4) = mean(maeM(have,h)); end

        haveCov = isfinite(covM(:,h));
        if any(haveCov), row(5) = mean(covM(haveCov,h)); end

        haveWIS = isfinite(wisM(:,h));
        if any(haveWIS), row(6) = mean(wisM(haveWIS,h)); end

        both = haveWIS & isfinite(wisB(:,h));
        if any(both)
            row(7) = localRatioOfSums(wisM(:,h),wisB(:,h),both);
            positive = both & wisM(:,h)>0 & wisB(:,h)>0;
            if any(positive)
                row(8) = exp(mean(log(wisM(positive,h)./wisB(positive,h))));
            end
            if models(m)~=0
                row(9) = (sum(wisM(both,h)<wisB(both,h))+0.5*sum(wisM(both,h)==wisB(both,h)))/sum(both);
            end
        end

        row(10) = localRatioOfSums(maeM(:,h),maeB(:,h),have & isfinite(maeB(:,h)));

        haveStep = isfinite(wisStep(:,h));
        if any(haveStep), row(11) = mean(wisStep(haveStep,h)); end
        row(12) = localRatioOfSums(wisStep(:,h),wisStepB(:,h),haveStep & isfinite(wisStepB(:,h)));

        haveCovStep = isfinite(covStep(:,h));
        if any(haveCovStep), row(13) = mean(covStep(haveCovStep,h)); end

        haveMaeStep = isfinite(maeStep(:,h));
        if any(haveMaeStep), row(14) = mean(maeStep(haveMaeStep,h)); end
        row(15) = localRatioOfSums(maeStep(:,h),maeStepB(:,h),haveMaeStep & isfinite(maeStepB(:,h)));

        summary = [summary;row]; %#ok<AGROW>

    end

end

end


% <============================================================================>
% <============================ Local functions ===============================>
% <============================================================================>

function ratio = localRatioOfSums(a,b,both)
% sum(a)/sum(b) over the rows where both have a value; NaN when there is no
% such row or the denominator is not positive.
ratio = NaN;
if any(both) && sum(b(both))>0
    ratio = sum(a(both))/sum(b(both));
end
end
