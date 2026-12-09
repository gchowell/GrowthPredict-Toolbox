function tests = test_forecastScoresByHorizon
%TEST_FORECASTSCORESBYHORIZON  Regression tests for the forecast scores at every horizon.
%
%   Run from the code folder:
%       results = runtests('tests/test_forecastScoresByHorizon.m');
%       table(results)
%
%   Covers scoresAtStep.m, forecastScoresByHorizon.m and
%   forecastSummaryByHorizon.m. The forecast curves are built from the U.S.
%   mpox series by fixed formulas (localCurves below), with no random numbers
%   and no fit, so the same input is scored by the Python port
%   (python/tests/test_forecastScoresByHorizon.py), whose values are the
%   reference table of testReferenceTable.
%
%   The tests call quantile and median through computeWIS.m and
%   computeforecastperformance.m (Statistics and Machine Learning Toolbox).

tests = functiontests(localfunctions);

end


function setupOnce(testCase)

codeDir = fileparts(fileparts(mfilename('fullpath')));
addpath(codeDir);

testCase.TestData.codeDir = codeDir;
testCase.TestData.mpox = load(fullfile(codeDir, 'input', 'Most_Recent_Timeseries_US-CDC.txt'));

end


function teardownOnce(testCase)

rmpath(testCase.TestData.codeDir);

end


function [curves1, curves2] = localCurves(mpox)
% Rows 1-24 of the series (20 calibration rows, 4 forecast rows).
%   curves1: 15 model trajectories, the observations times 0.82 ... 1.10 (median 0.96)
%   curves2: 90 trajectories with "noise", some below zero; the row of forecast
%            step 2 is raised so that its 95% interval misses the observation

obs = mpox(1:24, 2);

curves1 = obs * (0.80 + 0.02 * (1:15));

k = 1:90;
curves2 = obs * (0.50 + 0.01 * k) + repmat(3 * mod(7 * k, 11) - 15, 24, 1);
curves2(22, :) = 2.2 * curves2(22, :);

end


% <============================================================================>
% <================================ Tests =====================================>
% <============================================================================>

function testScoresAtStep(testCase)
% Averages over steps 1..h of the values [2 4 9] and [1 1 7].

values = [2 4 9; 1 1 7];
averages = cumsum(values, 2) ./ repmat(1:3, 2, 1);

verifyEqual(testCase, scoresAtStep(averages), values, 'AbsTol', 1e-12);

% NaN stays NaN, and a single horizon is returned as it is
verifyTrue(testCase, all(isnan(scoresAtStep([NaN NaN]))));
verifyEqual(testCase, scoresAtStep([5; 7]), [5; 7]);

end


function testReferenceTable(testCase)
% Values of the Python port for the same curves.

mpox = testCase.TestData.mpox;
[curves1, curves2] = localCurves(mpox);

[scores, baseline, columns] = forecastScoresByHorizon(mpox(1:20, :), mpox, curves1, curves2, 4);

expected = [ ...
    0, 1, 135, 18225, 100, 99.330652173913, 99.330652173913, 1, 135, 100, 99.330652173913; ...
    0, 2, 196.5, 42394.5, 100, 148.203804347826, 148.203804347826, 1, 258, 100, 197.076956521739; ...
    0, 3, 264.333333333333, 81596.3333333333, 100, 195.042789855072, 195.042789855072, 1, 400, 100, 288.720760869565; ...
    0, 4, 317, 117603.5, 100, 229.801222826087, 229.801222826087, 1, 475, 100, 334.07652173913; ...
    1, 1, 26.76, 716.097599999999, 100, 46.1073104347826, 99.330652173913, 0.464180083646845, 26.76, 100, 46.1073104347826; ...
    1, 2, 24.3, 596.541599999998, 50, 213.241069826087, 148.203804347826, 1.43883668010048, 21.8399999999999, 0, 380.374829217391; ...
    1, 3, 21.5866666666666, 484.742933333332, 66.6666666666667, 151.620673217391, 195.042789855072, 0.777371331337364, 16.16, 100, 28.37988; ...
    1, 4, 19.48, 406.853599999998, 75, 119.459148173913, 229.801222826087, 0.519836869033197, 13.16, 100, 22.9745730434782];

verifyEqual(testCase, size(scores), [8 11]);
verifyEqual(testCase, numel(columns), 11);
verifyEqual(testCase, scores, expected, 'RelTol', 1e-9, 'AbsTol', 1e-9);

verifyEqual(testCase, baseline.level, 804);

end


function testAgreesWithTheScoringFunctions(testCase)
% Columns 3-6 are the outputs of computeforecastperformance.m and computeWIS.m;
% the values at a single step are the errors written out.

mpox = testCase.TestData.mpox;
[curves1, curves2] = localCurves(mpox);

scores = forecastScoresByHorizon(mpox(1:20, :), mpox, curves1, curves2, 4);
model = scores(scores(:, 1) == 1, :);
base = scores(scores(:, 1) == 0, :);

[~, ~, ~, ~, ~, ~, MSEFS, MAEFS, PIFS] = computeforecastperformance(mpox(1:20, :), mpox, curves1, curves2, 4);
[~, WISFS] = computeWIS(mpox(1:20, :), mpox, curves2, 4);

verifyEqual(testCase, model(:, 3:6), [MAEFS(:, 2) MSEFS(:, 2) PIFS(:, 2) WISFS(:, 2)], 'RelTol', 1e-12);

observed = mpox(21:24, 2);                          % 669, 546, 404, 329

verifyEqual(testCase, model(:, 9), 0.04 * observed, 'RelTol', 1e-9);       % |obs - 0.96*obs|
verifyEqual(testCase, base(:, 9), abs(observed - 804), 'RelTol', 1e-12);   % |obs - last observation|
verifyEqual(testCase, model(:, 10), [100; 0; 100; 100]);                   % step 2 is outside its interval

% the averages over steps 1..h are the running means of the single steps
verifyEqual(testCase, cumsum(model(:, 11)) ./ (1:4)', model(:, 6), 'RelTol', 1e-9);
verifyEqual(testCase, cumsum(model(:, 10)) ./ (1:4)', model(:, 5), 'RelTol', 1e-9);

% the baseline relative to itself is 1; the model relative to the baseline is the ratio
verifyEqual(testCase, base(:, 8), ones(4, 1));
verifyEqual(testCase, model(:, 8), model(:, 6) ./ base(:, 6), 'RelTol', 1e-12);

end


function testBaselineWindowIsPassedOn(testCase)

mpox = testCase.TestData.mpox;
[curves1, curves2] = localCurves(mpox);

[scores, baseline] = forecastScoresByHorizon(mpox(1:20, :), mpox, curves1, curves2, 4, 7);

verifyEqual(testCase, baseline.window, 7);
verifyEqual(testCase, baseline.level, mean(mpox(14:20, 2)), 'RelTol', 1e-12);
verifyEqual(testCase, scores(1, 9), abs(669 - baseline.level), 'RelTol', 1e-12);

end


function testWindowTooShortForAnInterval(testCase)
% Five observations, two steps: the baseline has 4 and 3 past errors, fewer than 5.

mpox = testCase.TestData.mpox;
[curves1, curves2] = localCurves(mpox);

score = @() forecastScoresByHorizon(mpox(1:5, :), mpox, curves1(1:7, :), curves2(1:7, :), 2);

verifyWarning(testCase, score, 'GrowthPredict:BaselineWithoutInterval');

warningState = warning('off', 'GrowthPredict:BaselineWithoutInterval');
restore = onCleanup(@() warning(warningState));
scores = score();

verifyEqual(testCase, size(scores), [4 11]);

% baseline: point scores only
verifyEqual(testCase, scores(1:2, [3 4 9]), [112 12544 112; 221 60722 330], 'RelTol', 1e-12);
verifyTrue(testCase, all(all(isnan(scores(1:2, [5 6 7 8 10 11])))));

% model: its own scores are there, the comparison with the baseline is not
verifyEqual(testCase, scores(3:4, [3 6 9 11]), ...
    [10.44 17.9216791304348 10.44 17.9216791304348; 14.8 25.5720730434783 19.16 33.2224669565217], 'RelTol', 1e-9);
verifyTrue(testCase, all(all(isnan(scores(3:4, [7 8])))));

end


function testNothingToScore(testCase)

mpox = testCase.TestData.mpox;
[curves1, curves2] = localCurves(mpox);

% no forecast
[scores, baseline] = forecastScoresByHorizon(mpox(1:20, :), mpox, curves1, curves2, 0);
verifyEqual(testCase, size(scores), [0 11]);
verifyEmpty(testCase, baseline);

% the series ends before the horizon does
scores = forecastScoresByHorizon(mpox(1:20, :), mpox(1:22, :), curves1, curves2, 4);
verifyEqual(testCase, size(scores), [8 11]);
verifyTrue(testCase, all(isfinite(scores([1 2 5 6],6))));
verifyTrue(testCase, all(isnan(scores([3 4 7 8],6))));

end


function testSummaryOverWindows(testCase)
% Two windows, two horizons, written out by hand.
% window, model, horizon, MAE, MSE, coverage, WIS, WIS of the baseline

scores = [ ...
    10 0 1 4 16 100  2 2; 10 0 2 5 26 100 3 3; ...
    10 1 1 2  4 100  1 2; 10 1 2 3 10  50 2 3; ...
    17 0 1 8 64   0  6 6; 17 0 2 8 64  50 6 6; ...
    17 1 1 9 81   0 12 6; 17 1 2 7 50  50 9 6];

[summary, columns] = forecastSummaryByHorizon(scores, 2);

verifyEqual(testCase, numel(columns), 15);
verifyEqual(testCase, size(summary), [4 15]);

model = summary(summary(:, 1) == 1 & summary(:, 2) == 2, :);

verifyEqual(testCase, model(3:6), [2 5 50 5.5]);
verifyEqual(testCase, model(7), 11 / 9, 'RelTol', 1e-12);                  % ratio of means
verifyEqual(testCase, model(8), sqrt((2 / 3) * (9 / 6)), 'RelTol', 1e-12); % geometric mean of the ratios
verifyEqual(testCase, model(9), 0.5);                                      % better in one window of two
verifyEqual(testCase, model(10), 10 / 13, 'RelTol', 1e-12);

% step 2 alone: 2*score(2) - score(1)
verifyEqual(testCase, model(11), ((2*2 - 1) + (2*9 - 12)) / 2, 'RelTol', 1e-12);
verifyEqual(testCase, model(12), ((2*2 - 1) + (2*9 - 12)) / ((2*3 - 2) + (2*6 - 6)), 'RelTol', 1e-12);
verifyEqual(testCase, model(13), ((2*50 - 100) + (2*50 - 0)) / 2, 'AbsTol', 1e-12);
verifyEqual(testCase, model(14), ((2*3 - 2) + (2*7 - 9)) / 2, 'RelTol', 1e-12);
verifyEqual(testCase, model(15), ((2*3 - 2) + (2*7 - 9)) / ((2*5 - 4) + (2*8 - 8)), 'RelTol', 1e-12);

base = summary(summary(:, 1) == 0 & summary(:, 2) == 1, :);
verifyEqual(testCase, base(7), 1);
verifyTrue(testCase, isnan(base(9)));

% further columns (those of the by-horizon table) are ignored
verifyEqual(testCase, forecastSummaryByHorizon([scores zeros(8, 4)], 2), summary);

end


function testSummaryEdgeCases(testCase)

% nothing scored
[summary, columns] = forecastSummaryByHorizon(zeros(0, 12), 4);
verifyEqual(testCase, size(summary), [0 15]);
verifyEqual(testCase, numel(columns), 15);

% no baseline rows: the model's own scores, no comparison
scores = [10 1 1 2 4 100 1 NaN; 10 1 2 3 10 50 2 NaN];
summary = forecastSummaryByHorizon(scores, 2);
verifyEqual(testCase, summary(:, [1 2 3 4 6]), [1 1 1 2 1; 1 2 1 3 2]);
verifyTrue(testCase, all(all(isnan(summary(:, [7 8 9 10 12 15])))));

% a baseline without interval: MAE is compared, WIS is not
scores = [10 0 1 4 16 NaN NaN NaN; 10 1 1 2 4 100 1 NaN];
summary = forecastSummaryByHorizon(scores, 1);
model = summary(summary(:, 1) == 1, :);
verifyEqual(testCase, model(10), 0.5);
verifyTrue(testCase, isnan(model(7)));

end
