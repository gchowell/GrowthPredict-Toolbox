function s = growthInferenceValidity(y,conditioned,flag,method,dist,P,fval,simulations)
%GROWTHINFERENCEVALIDITY Check the data, observed fit and bootstrap in turn.
% Y is the original incidence vector, before any initial-state substitution.
% CONDITIONED indicates that the first observation fixes the initial state.
% Later inputs are optional. Each column of SIMULATIONS is a replicate.
% An eligible stage has passed the checks possible with the inputs so far.
% Exact comparisons protect legitimate very small response units.
y=y(:);
obs=y(1+double(conditioned):end);
empty=all(obs==0);
shape=NaN;
if nargin>=6 && ~isempty(P) && any(flag==[2 4])
    shape=P(3);
end
degenerate=shape==0;
near=abs(shape)>0 && abs(shape)<=sqrt(eps);
zero=method==0 && nargin>=7 && ~isempty(fval) && fval==0;
distinct=NaN;
identical=false;
if nargin>=8 && ~isempty(simulations)
    distinct=size(unique(simulations.','rows'),1);
    identical=size(simulations,2)>1 && distinct==1;
end
if empty
    status='NO_POSITIVE_INCIDENCE';
elseif degenerate
    status='DEGENERATE_SHAPE';
elseif identical
    status='IDENTICAL_BOOTSTRAP';
elseif zero
    status='ZERO_RESIDUAL_VARIANCE';
else
    status='OK';
end
% Least squares always uses a Gaussian AICc. Its bootstrap may use counts.
fit=~(empty || degenerate);
bootstrap=fit && ~identical && ~(zero && dist==0);
s=struct('status',status,'allZeroWindow',empty,'nInformative',numel(obs), ...
    'nPositive',nnz(obs>0),'conditionOnFirst',logical(conditioned), ...
    'fitEligible',fit,'aiccEligible',fit && ~zero,'bootstrapEligible',bootstrap, ...
    'forecastEligible',bootstrap,'degenerateShape',degenerate,'nearZeroShape',near, ...
    'zeroResidualVariance',zero,'nUniqueBootstrap',distinct,'identicalBootstrap',identical);
end
