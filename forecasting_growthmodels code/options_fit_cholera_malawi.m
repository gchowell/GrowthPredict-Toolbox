% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>
function [cadfilename1,caddisease,datatype, dist1, numstartpoints,B,flag1,model_name1,fixI0,windowsize1,tstart1,tend1]=options_fit_cholera_malawi(varargin)
% OPTIONS_FIT_CHOLERA_MALAWI  Earlier name of options_fit_simulated.m.
%
%   This options file fits the bundled series 'simulated' (input/simulated.txt),
%   not a cholera series: no Malawi data are distributed with the toolbox. The
%   settings are now in options_fit_simulated.m. This function is kept so that
%   existing scripts run unchanged: it returns the same values as before v1.2.1,
%   including the output label 'cholera-malawi', so file names do not change.
%   Inputs are ignored, as before.
%
%   For new analyses use @options_fit_simulated, or copy it and set
%   cadfilename1 and caddisease for your own series.

[cadfilename1,caddisease,datatype,dist1,numstartpoints,B,flag1,model_name1,fixI0,windowsize1,tstart1,tend1]=options_fit_simulated;

caddisease = 'cholera-malawi'; % output label of earlier versions

end
