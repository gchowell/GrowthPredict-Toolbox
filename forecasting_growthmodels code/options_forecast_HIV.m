% Author: Gerardo Chowell
function [cadfilename1, caddisease, datatype, dist1, numstartpoints, B, ...
    flag1, model_name1, fixI0, getperformance, forecastingperiod, ...
    windowsize1, tstart1, tend1, baselineWindow] = options_forecast_HIV()
% OPTIONS_FORECAST_HIV  Estimate the initial state for a Gompertz forecast.
% Four of eleven annual targets are present. The remaining seven retain
% their times and predictions with missing observations and scores.
% Copy this function to customize the example. See options_forecast.m for method codes.

global method1
cadfilename1 = 'yearly-HIV-cases-national-National';
caddisease = 'HIV';
datatype = 'cases';

method1 = 0; % 0 for least squares, 1 for Poisson, 3 to 5 for negative binomial.
dist1 = 0; % For least squares, choose 0 Gaussian, 1 Poisson or 2 dispersed counts.
if method1 ~= 0, dist1 = method1; end
numstartpoints = 20; % Box-wide starts for the observed data.
B = 100; % Bootstrap refits per window.

flag1 = 5; % EXP -1, GGM 0, GLM 1, GRM 2, LM 3, RICH 4, GOM 5.
model_name1 = 'GOM';
fixI0 = 0; % 1 conditions on the first value. 0 estimates the initial state.
getperformance = 1;
forecastingperiod = 11;

windowsize1 = 12;
tstart1 = 1;
tend1 = 1; % Last start row, inclusive.
baselineWindow = 1; % Number of past observations to average.
end
