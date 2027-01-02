% Author: Gerardo Chowell
function [cadfilename1, caddisease, datatype, dist1, numstartpoints, B, ...
    flag1, model_name1, fixI0, getperformance, forecastingperiod, ...
    windowsize1, tstart1, tend1, baselineWindow] = options_forecast_NYC()
% OPTIONS_FORECAST_NYC  Use the NYC validation window with logistic growth and a negative
% binomial variance of mean + alpha * mean^2. Compare against the trailing
% seven observations. A baseline window of seven assumes daily counts.
% Copy this function to customize the example. See options_forecast.m for method codes.

global method1
cadfilename1 = 'curve-covid-nyc-cases';
caddisease = 'CovidNYC';
datatype = 'cases';

method1 = 4; % 0 for least squares, 1 for Poisson, 3 to 5 for negative binomial.
dist1 = 4; % For least squares, choose 0 Gaussian, 1 Poisson or 2 dispersed counts.
if method1 ~= 0, dist1 = method1; end
numstartpoints = 10; % Box-wide starts for the observed data.
B = 100; % Bootstrap refits per window.

flag1 = 3; % EXP -1, GGM 0, GLM 1, GRM 2, LM 3, RICH 4, GOM 5.
model_name1 = 'LM';
fixI0 = 1; % 1 conditions on the first value. 0 estimates the initial state.
getperformance = 1;
forecastingperiod = 4;

windowsize1 = 20;
tstart1 = 22;
tend1 = 22; % Last start row, inclusive.
baselineWindow = 7; % Number of past observations to average.
end
