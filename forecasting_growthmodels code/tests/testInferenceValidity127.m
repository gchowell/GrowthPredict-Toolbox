function testInferenceValidity127()
%TESTINFERENCEVALIDITY127 Run from the code folder after addpath('tests').
% All data and outputs used by these regression tests live in a temporary
% folder. Like the public runners, these checks close open figures.
global method1
base=fileparts(fileparts(mfilename('fullpath')));
work=tempname;
old=pwd; oldPath=path; state=rng; visibility=get(0,'DefaultFigureVisible');
oldMethod=method1; oldWarnings=warning;
cleanup=onCleanup(@() restore(old,oldPath,state,visibility,oldMethod,oldWarnings,work)); %#ok<NASGU>
addpath(base,fullfile(base,'tests'),'-begin');
set(0,'DefaultFigureVisible','off');
mkdir(work); mkdir(fullfile(work,'input')); cd(work);
rng(3,'twister');
warning('off','GrowthPredict:InferenceUnavailable');
warning('off','GrowthPredict:DegenerateAICc');
warning('off','GrowthPredict:NearZeroShape');
warning('off','GrowthPredict:FirstPointZero');
warning('off','GrowthPredict:EstimateOutsideCI');

% Condition only on a first observation that actually pins the initial state.
tail=[1;zeros(11,1)];
a=growthInferenceValidity(tail,true,2,0,0);
b=growthInferenceValidity(tail,false,2,0,0);
assert(a.allZeroWindow && ~a.fitEligible && a.nInformative==11 && a.nPositive==0);
assert(~b.allZeroWindow && b.fitEligible && b.nInformative==12 && b.nPositive==1);
s=growthInferenceValidity(3*ones(8,1),true,2,0,0);
assert(s.fitEligible && s.nPositive==7);
z=[.2 1 0 100 3 0 0];
for flag=[2 4]
    s=growthInferenceValidity(ones(8,1),true,flag,0,0,z,7);
    assert(s.degenerateShape && ~s.fitEligible && ~s.aiccEligible && ~s.bootstrapEligible);
end
s=growthInferenceValidity([3;-1;0;0],true,5,0,0,z,1);
assert(~s.degenerateShape && ~s.allZeroWindow && s.fitEligible);
z(3)=1e-10;
s=growthInferenceValidity(ones(8,1),true,2,0,0,z,1);
assert(s.nearZeroShape && s.aiccEligible && s.bootstrapEligible);

% An exact least-squares fit and a zero count objective have distinct meanings.
[aic,ll,pen,k,n]=getAICc(0,0,-1,1,0,8,0,1);
assert(isnan(aic) && isnan(ll) && isfinite(pen) && k==2 && n==7);
assert(isfinite(getAICc(1,1,-1,1,0,8,0,1)));
assert(isfinite(getAICc(0,0,-1,1,1e-24,8,0,1)));
tiny=realmin*eps;
if tiny>0, assert(isfinite(getAICc(0,0,-1,1,tiny,8,0,1))); end
[v,ok]=growthGaussianVariance(zeros(8,1),7,1);
assert(v==0 && ~ok);
[v,ok]=growthGaussianVariance([3;4],2,0);
assert(v==12.5 && ok);
for dist=[1 2]
    s=growthInferenceValidity(ones(8,1),true,-1,0,dist,[],0);
    assert(~s.aiccEligible && s.bootstrapEligible);
end
s=growthInferenceValidity(ones(8,1),true,-1,1,1,[],0);
assert(s.aiccEligible && s.bootstrapEligible);
sim=repmat((1:8)',1,3);
s=growthInferenceValidity(ones(8,1),true,-1,0,0,[],1,sim);
assert(s.identicalBootstrap && ~s.forecastEligible && s.aiccEligible && s.nUniqueBootstrap==1);
s=growthInferenceValidity(ones(8,1),true,-1,0,0,[],1,sim(:,1));
assert(s.bootstrapEligible && ~s.identicalBootstrap);
sim(end,2)=0;
s=growthInferenceValidity(ones(8,1),true,-1,0,0,[],1,sim);
assert(s.nUniqueBootstrap==2 && s.bootstrapEligible);

% Canada: one case followed by eleven zeros. Next counts remain available
% to score the baseline, without entering the screening decision.
name='weekly-Mpox-cases-Canada-05-31-2023.txt';
copyfile(fullfile(base,'input',name),fullfile('input','fixture.txt'));
[aic,fc,scores,summary]=Run_Forecasting_GrowthModels(35,35,12,4,@grmOptions);
assert(isequal(size(aic),[1 5]) && aic(1)==35 && isnan(aic(2)));
assert(isequal(size(fc),[16 3]) && all(isnan(fc(:))));
assert(isequal(scores(scores(:,2)==0,10),[18;0;2;0]));
assert(all(all(isnan(scores(scores(:,2)==1,4:end)))));
assert(isequal(summary(:,3),[ones(4,1);zeros(4,1)]));
w=savedWindow(35,35,4,2,0);
assert(strcmp(w.inferenceStatus,'NO_POSITIVE_INCIDENCE') && ~w.inferenceEligible);
assert(isempty(w.f_model1_sims) && all(w.bootAttempts(:)==0) && isnan(w.exitflag_model1d));
assert(isequal(w.datac,tail) && isequal(w.timevect2(:),(35:50)'));
assert(isfile(fullfile(w.runPrefix,'inference-status.csv')));
manifest=load(fullfile(w.runPrefix,'run.mat'),'run');
assert(strcmp(manifest.run.version,'1.2.8') && manifest.run.windowsWithoutInference==1);

% All skipped, including an initial raw zero. First-point substitution must
% neither create information nor alter the saved observations.
writeInput(zeros(10,1));
[aic,fit]=Run_Fit_GrowthModels(1,2,8,@fitOptions);
assert(all(isnan(aic(:,2))) && all(isnan(fit(:))));
w=savedWindow(2,2,0,-1,0);
assert(~w.inferenceEligible && all(w.datac==0) && all(isnan(w.param_rs(:))));
[~,~,replay]=plotFit_GrowthModels(1,2,8,@fitOptions,w.runPrefix);
assert(isequaln(replay,fit));
rt=plotFit_ReproductionNumber(1,2,8,@fitOptions,@options_Rt_mpox,w.runPrefix);
assert(all(all(isnan(rt(:,2:end)))));
[~,params,perf,aics]=plotRt(1,2,8,@fitOptions,@options_Rt_mpox,w.runPrefix);
assert(all(all(isnan(params(:,2:end)))) && all(all(isnan(perf(:,3:end)))));
assert(all(isnan(aics(:,2))));

% Force the shape boundary on nonzero observations, independently of SSE.
writeInput(3*ones(10,1));
z=[.2 1 0 100 3 0 0];
[aic,fc]=Run_Forecasting_GrowthModels(1,1,8,2,@grmOptions,fixedBounds(z));
w=savedWindow(1,1,2,2,0);
assert(strcmp(w.inferenceStatus,'DEGENERATE_SHAPE') && w.fval>0);
assert(isnan(aic(2)) && all(isnan(fc(:))) && all(isnan(w.P_model1d)));
assert(isequal(w.timevect2(:),(0:9)'));

% Exact positive trajectory, round-tripped as 17-digit text.
z=[.2 1 1 0 3 0 0];
y=growthIncidenceCurve(z,(0:7)',-1);
writeInput(y);
[aic,fc]=Run_Forecasting_GrowthModels(1,1,8,2,@forecastOptions,fixedBounds(z));
w=savedWindow(1,1,2,-1,0);
assert(strcmp(w.inferenceStatus,'ZERO_RESIDUAL_VARIANCE') && w.fval==0);
assert(isnan(aic(2)) && all(isnan(fc(:))) && w.inferenceDiagnostics.fitEligible);
assert(all(w.bootAttempts(:)==0) && isequal(w.timevect2(:),(0:9)'));

% A flat fixed curve with Poisson draws generates exactly one dataset. The
% observed fit has positive SSE and its AICc stays available.
writeInput(3*ones(10,1)); z(1)=0;
[aic,fc]=Run_Forecasting_GrowthModels(1,1,8,2,@countOptions,fixedBounds(z));
w=savedWindow(1,1,2,-1,1);
assert(strcmp(w.inferenceStatus,'IDENTICAL_BOOTSTRAP') && isfinite(aic(2)));
assert(w.inferenceDiagnostics.nUniqueBootstrap==1 && all(w.bootAccepted));
assert(all(isnan(fc(:))) && all(isnan(w.param_r(2:3))) && w.param_r(1)==0);

% Valid / skipped / valid. Only the middle origin has no informative cases.
% The fixed EXP box removes solver variability and the refits still run.
writeInput([3;3;zeros(7,1);20;3;4]);
z=[.2 1 1 0 3 0 0];
[aic,fc,scores,summary]=Run_Forecasting_GrowthModels(1,3,8,2,@forecastOptions,fixedBounds(z));
assert(isequal(aic(:,1),(1:3)') && isequal(isfinite(aic(:,2)),[true;false;true]));
assert(isequal(size(fc),[10 3]) && all(isfinite(fc(:))));
assert(isequal(summary(:,3),[3;3;2;2]));
assert(isequal(scores(scores(:,1)==2 & scores(:,2)==0,10),[20;3]));
assert(all(all(isnan(scores(scores(:,1)==2 & scores(:,2)==1,4:end)))));
w=savedWindow(3,3,2,-1,0);
assert(isequaln(w.forecast_model1,fc) && isequal(isfinite(w.param_rs(:,1)),[true;false;true]));
assert(~w.inferenceDiagnostics.conditionOnFirst && w.inferenceDiagnostics.nInformative==8);
T=readtable(fullfile(w.runPrefix,'inference-status.csv'));
assert(isequal(T.time,(1:3)') && isequal(double(T.forecastEligible),[1;0;1]));
[~,~,replay]=plotForecast_GrowthModels(1,3,8,2,@forecastOptions,w.runPrefix);
assert(isequaln(replay,fc));
figure(400);
[nr,nc]=forecastPanelGrid(3);
ax=subplot(nr,nc,2);
assert(isequal(xlim(ax),[1 10]),'The skipped panel lost its original time axis.');
rt=plotForecast_ReproductionNumber(1,3,8,2,@forecastOptions,@options_Rt_mpox,w.runPrefix);
assert(all(isnan(rt(2,2:end))));
% A trailing skip must never return the preceding valid forecast.
logText=evalc('[~,fc,scores,summary]=Run_Forecasting_GrowthModels(1,2,8,2,@forecastOptions,fixedBounds(z));');
% Window 2 has a valid baseline but no growth forecast. Its baseline score
% belongs in the saved summary only, outside the paired display.
assert(isequal(summary(:,3),[2;2;1;1]));
assert(contains(logText,'Step WIS means use paired windows'));
for lead=1:2
    first=scores(:,1)==1 & scores(:,3)==lead;
    b=scores(first & scores(:,2)==0,12);
    m=scores(first & scores(:,2)==1,12);
    assert(abs(summary(lead+2,12)-m/b)<1e-9*max(1,m/b));
    assert(abs(summary(lead,11)-mean(scores(scores(:,2)==0 & scores(:,3)==lead,12)))<1e-9);
    expected=sprintf('%7d %7d %12.6g %12.6g %14.2f',lead,1,m,b,m/b);
    assert(contains(logText,expected),'The printed WIS comparison must use matching windows.');
end
assert(isequal(size(fc),[10 3]) && all(isnan(fc(:))));
w=savedWindow(2,2,2,-1,0);
assert(isequal(w.timevect2(:),(1:10)') && all(isnan(w.forecast_model12(:))));
[~,~,replay]=plotForecast_GrowthModels(1,2,8,2,@forecastOptions,w.runPrefix);
assert(isequaln(replay,fc));
fprintf('PASS GrowthPredict v1.2.8 inference safeguards and rolling outputs.\n');
end

function out=fixedBounds(z)
out=struct('LB',z,'UB',z);
end

function w=savedWindow(i,last,h,flag,dist)
name=sprintf(['Forecast-growthModel-fixture.txt-flag1-%d-fixI0-1-method-0-dist-%d' ...
    '-tstart-%d-tend-%d-calibrationperiod-*-forecastingperiod-%d.mat'],flag,dist,i,last,h);
files=dir(fullfile('output',name));
assert(numel(files)==1,'Expected exactly one matching output file.');
w=load(fullfile('output',files(1).name));
assert(strcmp(fileread(fullfile(w.runPrefix,'inference-status.csv')), ...
              fileread(fullfile('output','inference-status.csv'))));
end

function writeInput(y)
fid=fopen(fullfile('input','fixture.txt'),'wt');
assert(fid>=0);
guard=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%d %.17g\n',[(0:numel(y)-1)' y(:)]');
end

function varargout=forecastOptions()
global method1
method1=0;
varargout={'fixture','Test','cases',0,2,3,-1,'EXP',1,1,2,8,1,1};
end

function varargout=fitOptions()
global method1
method1=0;
varargout={'fixture','Test','cases',0,2,3,-1,'EXP',1,8,1,1};
end

function varargout=grmOptions()
[varargout{1:nargout}]=forecastOptions();
varargout{7}=2; varargout{8}='GRM';
end

function varargout=countOptions()
[varargout{1:nargout}]=forecastOptions();
varargout{4}=1;
end

function restore(old,oldPath,state,visibility,oldMethod,oldWarnings,work)
global method1
close all
cd(old); path(oldPath); rng(state); method1=oldMethod;
set(0,'DefaultFigureVisible',visibility);
warning(oldWarnings);
if isfolder(work), rmdir(work,'s'); end
end
