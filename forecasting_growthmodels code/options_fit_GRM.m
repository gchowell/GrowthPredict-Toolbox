% Author: Gerardo Chowell
function [cadfilename1, caddisease, datatype, dist1, numstartpoints, B, ...
    flag1, model_name1, fixI0, windowsize1, tstart1, tend1] = options_fit_GRM()
% OPTIONS_FIT_GRM  Fit a generalized Richards curve to NYC rows 10 to 59.
% Check the shape estimate and its bound hits before interpreting the interval.
% Copy this function to customize the example. See options_fit.m for method codes.

global method1
cadfilename1 = 'curve-covid-nyc-cases';
caddisease = 'Covid';
datatype = 'cases';

method1 = 0; % 0 for least squares, 1 for Poisson, 3 to 5 for negative binomial.
dist1 = 0; % For least squares, choose 0 Gaussian, 1 Poisson or 2 dispersed counts.
if method1 ~= 0, dist1 = method1; end
numstartpoints = 10; % Box-wide starts for the observed data.
B = 100; % Bootstrap refits per window.

flag1 = 2; % EXP -1, GGM 0, GLM 1, GRM 2, LM 3, RICH 4, GOM 5.
model_name1 = 'GRM';
fixI0 = 1; % 1 conditions on the first value. 0 estimates the initial state.

windowsize1 = 50;
tstart1 = 10;
tend1 = 10; % Last start row, inclusive.
end
