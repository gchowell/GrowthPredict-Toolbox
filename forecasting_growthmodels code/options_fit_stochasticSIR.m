% Author: Gerardo Chowell
function [cadfilename1, caddisease, datatype, dist1, numstartpoints, B, ...
    flag1, model_name1, fixI0, windowsize1, tstart1, tend1] = options_fit_stochasticSIR()
% OPTIONS_FIT_STOCHASTICSIR  Fit the full simulated SIR wave, including the decline, with a logistic curve.
% The simulation supplies observations, and the fit is phenomenological.
% Copy this function to customize the example. See options_fit.m for method codes.

global method1
cadfilename1 = 'Stochastic SIR simulation results (n=2) Poisson R=10 TimeStep=0.1 Aggregated';
caddisease = 'SIRsim';
datatype = 'cases';

method1 = 1; % 0 for least squares, 1 for Poisson, 3 to 5 for negative binomial.
dist1 = 1; % For least squares, choose 0 Gaussian, 1 Poisson or 2 dispersed counts.
if method1 ~= 0, dist1 = method1; end
numstartpoints = 10; % Box-wide starts for the observed data.
B = 100; % Bootstrap refits per window.

flag1 = 3; % EXP -1, GGM 0, GLM 1, GRM 2, LM 3, RICH 4, GOM 5.
model_name1 = 'LM';
fixI0 = 1; % 1 conditions on the first value. 0 estimates the initial state.

windowsize1 = 30;
tstart1 = 1;
tend1 = 1; % Last start row, inclusive.
end
