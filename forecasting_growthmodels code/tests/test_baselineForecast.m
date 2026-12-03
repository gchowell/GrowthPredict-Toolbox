function tests = test_baselineForecast
%TEST_BASELINEFORECAST  Regression tests for baselineForecast.m.
%
%   Run from the code folder:
%       results = runtests('tests/test_baselineForecast.m');
%       table(results)
%
%   baselineForecast.m is the flat forecast the growth model is compared with:
%   the last observation (or the mean of the last few), with an interval taken
%   from the errors the same rule made earlier in the calibration window.
%   Expected values are written out from the rule, or are those of the Python
%   port (python/tests/test_baselineForecast.py) for the same input.
%
%   No toolbox is required.

tests = functiontests(localfunctions);

end


function setupOnce(testCase)

codeDir = fileparts(fileparts(mfilename('fullpath')));
addpath(codeDir);

testCase.TestData.codeDir = codeDir;

data = load(fullfile(codeDir, 'input', 'Most_Recent_Timeseries_US-CDC.txt'));
testCase.TestData.mpox = data(:, 2);

end


function teardownOnce(testCase)

rmpath(testCase.TestData.codeDir);

end


% <============================================================================>
% <================================ Tests =====================================>
% <============================================================================>

function testQuickStartWindow(testCase)
% Rows 1-20 of the U.S. mpox series, four steps ahead: the README quick start.

y = testCase.TestData.mpox(1:20);

B = baselineForecast(y, 4);

verifyEqual(testCase, B.level, 804);                 % the last observation
verifyEqual(testCase, B.point, repmat(804, 4, 1));
verifyEqual(testCase, B.window, 1);
verifyEqual(testCase, B.nErrors, [19; 18; 17; 16]);  % n - h past errors of the rule
verifyFalse(testCase, any(B.borrowed));
verifyEqual(testCase, size(B.samples), [4 200]);
verifyTrue(testCase, all(B.samples(:) >= 0));

% errors and their negatives: the median stays at the point forecast
verifyEqual(testCase, median(B.samples, 2), repmat(804, 4, 1), 'AbsTol', 1e-9);

% values of the Python port
verifyEqual(testCase, B.samples(1, [1 50 100 151 200]), [152 553.15 803.62 1054.85 1456], 'AbsTol', 1e-9);
verifyEqual(testCase, B.samples(4, [1 50 100 151 200]), [0 0 782.4 2064.94 3004], 'AbsTol', 1e-9);

end


function testRuleWrittenOut(testCase)
% One-step errors of "repeat the last observation" are the differences of the series.

y = [3 5 4 8 7 9 12 10]';

B = baselineForecast(y, 2, 1);

verifyEqual(testCase, B.level, 10);
verifyEqual(testCase, B.nErrors, [7; 6]);

e1 = diff(y);
both = sort([e1; -e1]);
probabilities = ((1:200) - 0.5) / 200;
n = numel(both);
position = min(max(probabilities * n + 0.5, 1), n);
lower = floor(position);
upper = min(lower + 1, n);
expected = both(lower)' .* (1 - (position - lower)) + both(upper)' .* (position - lower);

verifyEqual(testCase, B.samples(1, :), max(10 + expected, 0), 'AbsTol', 1e-12);

% a row vector gives the same forecast
B2 = baselineForecast(y', 2, 1);
verifyEqual(testCase, B2.samples, B.samples);

end


function testShortHistory(testCase)

y = [3 5 4 8 7 9 12 10]';

% too few errors at a long horizon: those of the longest shorter horizon are used
B = baselineForecast(y, 5, 1);
verifyEqual(testCase, B.nErrors, [7; 6; 5; 5; 5]);
verifyEqual(testCase, B.borrowed, [false; false; false; true; true]);
verifyEqual(testCase, B.samples(4, :), B.samples(3, :));
verifyEqual(testCase, B.samples(5, :), B.samples(3, :));

% no horizon with five errors: point forecast only
B = baselineForecast(y(1:4), 2, 1);
verifyEqual(testCase, B.level, 8);
verifyTrue(testCase, all(isnan(B.samples(:))));
verifyEqual(testCase, B.nErrors, [3; 2]);

% a window longer than the series is cut to the series
B = baselineForecast(y, 1, 50);
verifyEqual(testCase, B.window, 8);
verifyEqual(testCase, B.level, mean(y));

end


function testAveragingWindow(testCase)
% window = 7: the mean of the last seven observations (daily data with a weekly cycle).

y = testCase.TestData.mpox(1:20);

B = baselineForecast(y, 4, 7);

verifyEqual(testCase, B.level, mean(y(14:20)), 'RelTol', 1e-12);
verifyEqual(testCase, B.level, 1711.142857142857, 'RelTol', 1e-12);
verifyEqual(testCase, B.nErrors, [13; 12; 11; 10]);      % n - h - window + 1
verifyEqual(testCase, B.samples(4, [1 200]), [0 4553], 'AbsTol', 1e-9);

end


function testInvalidInputs(testCase)

y = [3 5 4 8 7 9 12 10]';

verifyError(testCase, @() baselineForecast([], 1, 1), 'GrowthPredict:baselineForecast:series');
verifyError(testCase, @() baselineForecast([1 NaN 3], 1, 1), 'GrowthPredict:baselineForecast:series');
verifyError(testCase, @() baselineForecast(ones(3, 2), 1, 1), 'GrowthPredict:baselineForecast:series');
verifyError(testCase, @() baselineForecast(y, 0, 1), 'GrowthPredict:baselineForecast:horizon');
verifyError(testCase, @() baselineForecast(y, 1.5, 1), 'GrowthPredict:baselineForecast:horizon');
verifyError(testCase, @() baselineForecast(y, 1, 0), 'GrowthPredict:baselineForecast:window');
verifyError(testCase, @() baselineForecast(y, 1, 1, 0), 'GrowthPredict:baselineForecast:nSamples');

end
