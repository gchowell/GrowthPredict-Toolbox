% Author: Gerardo Chowell
function [cadfilename1, caddisease, datatype, dist1, numstartpoints, B, ...
    flag1, model_name1, fixI0, windowsize1, tstart1, tend1] = options_fit_cholera()
% OPTIONS_FIT_CHOLERA  Fit three overlapping windows around the main cholera wave.
% Use unweighted least squares and Pearson dispersion for count draws.
% Check poissonFallback in the window file.
% Copy this function to customize the example. See options_fit.m for method codes.

global method1
cadfilename1 = 'cholera-epidemic';
caddisease = 'Cholera';
datatype = 'cases';

method1 = 0; % 0 for least squares, 1 for Poisson, 3 to 5 for negative binomial.
dist1 = 2; % For least squares, choose 0 Gaussian, 1 Poisson or 2 dispersed counts.
if method1 ~= 0, dist1 = method1; end
numstartpoints = 20; % Box-wide starts for the observed data.
B = 100; % Bootstrap refits per window.

flag1 = 1; % EXP -1, GGM 0, GLM 1, GRM 2, LM 3, RICH 4, GOM 5.
model_name1 = 'GLM';
fixI0 = 1; % 1 conditions on the first value. 0 estimates the initial state.

windowsize1 = 12;
tstart1 = 51;
tend1 = 53; % Last start row, inclusive.
end
