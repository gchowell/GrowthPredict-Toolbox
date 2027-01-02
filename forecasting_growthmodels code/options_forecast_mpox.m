% Author: Gerardo Chowell
function [cadfilename1, caddisease, datatype, dist1, numstartpoints, B, ...
    flag1, model_name1, fixI0, getperformance, forecastingperiod, ...
    windowsize1, tstart1, tend1, baselineWindow] = options_forecast_mpox()
% OPTIONS_FORECAST_MPOX  Estimate the initial state by Poisson likelihood in two US windows.
% All seven weekly targets are available at both origins.
% Copy this function to customize the example. See options_forecast.m for method codes.

global method1
cadfilename1 = 'Most_Recent_Timeseries_US-CDC';
caddisease = 'MpoxUS';
datatype = 'cases';

method1 = 1; % 0 for least squares, 1 for Poisson, 3 to 5 for negative binomial.
dist1 = 1; % For least squares, choose 0 Gaussian, 1 Poisson or 2 dispersed counts.
if method1 ~= 0, dist1 = method1; end
numstartpoints = 10; % Box-wide starts for the observed data.
B = 100; % Bootstrap refits per window.

flag1 = 1; % EXP -1, GGM 0, GLM 1, GRM 2, LM 3, RICH 4, GOM 5.
model_name1 = 'GLM';
fixI0 = 0; % 1 conditions on the first value. 0 estimates the initial state.
getperformance = 1;
forecastingperiod = 7;

windowsize1 = 20;
tstart1 = 4;
tend1 = 5; % Last start row, inclusive.
baselineWindow = 1; % Number of past observations to average.
end
