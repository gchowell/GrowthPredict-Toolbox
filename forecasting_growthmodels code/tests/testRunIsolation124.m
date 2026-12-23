function testRunIsolation124
%TEST RUN ISOLATION  No optimization or graphics required.
% Run from the code directory with addpath('tests').
base = pwd;
originalPath = path;
sandbox = tempname;
mkdir(sandbox);
restore = onCleanup(@() cleanup(base,originalPath,sandbox)); %#ok<NASGU>
addpath(base);
cd(sandbox);
data = [(0:9)' (1:10)'];
before = rng;
[a,sa] = writeRun(data,1,2);
[b,sb] = writeRun(data,2,2);
after = rng;
assert(isequal(before,after)); % Reserving a run must not perturb the fitting stream.
assert(~strcmp(a,b) && strcmp(growthSelectRun([],data,sa),a));
assert(strcmp(growthSelectRun([],data,sb),b));
[selected,~,plotFields]=growthSelectRun(a,data,sa);
assert(strcmp(selected,a));
% Redrawing must never import a saved request or overwrite a caller's data.
window = load(fullfile(selected,windowName(2)),plotFields{:});
assert(isfield(window,'fit_model1') && isfield(window,'data_all'));
assert(~isfield(window,'i') && ~isfield(window,'data') && ~isfield(window,'getperformance'));
expectError(@() growthSelectRun(b,data,sa),'GrowthPredict:RunMismatch');
other = data;
other(2,2) = 99;
expectError(@() growthSelectRun([],other,sa),'GrowthPredict:InputMismatch');
other = data;
other(9,2) = 99;
assert(strcmp(growthSelectRun([],other,sa),a)); % later revisions do not invalidate calibration
pending = growthBeginRun('fit',data,'series.txt','Test','cases',1,1,0,0,1,2,5,0,10,2,struct(),1,1);
expectError(@() growthSelectRun(pending,data,sa),'GrowthPredict:RunMismatch');
assert(strcmp(growthSelectRun([],data,sa),a));
f1 = growthRtFolder(a,1,1.2,.6,true);
expectError(@() growthRtFolder(a,1,1.21,.6,false),'GrowthPredict:GenerationInterval');
f2 = growthRtFolder(a,1,1.21,.6,true);
assert(~strcmp(f1,f2) && strcmp(growthRtFolder(a,1,1.2,.6,false),f1));
% A foreign window must never load, even when its filename is identical.
name = windowName(2);
copyfile(fullfile(b,name),fullfile(a,name),'f');
expectError(@() growthSelectRun([],data,sa),'GrowthPredict:RunMismatch');
disp('Run isolation, range checks, input validation and generation interval checks passed.');
end

function [runPrefix,settings] = writeRun(data,tstart1,tend1)
flag1=1; fixI0=1; method1=0; dist1=0; windowsize1=5; forecastingperiod=0; M=10; numstartpoints=2;
cadfilename1='series.txt'; caddisease='Test'; datatype='cases'; getperformance=1;
args = {cadfilename1,caddisease,datatype,flag1,fixI0,method1,dist1,tstart1,tend1,windowsize1,forecastingperiod,M,numstartpoints};
settings = growthRunSettings('fit',args{:},1);
runPrefix = growthBeginRun('fit',data,args{:},struct(),1,1);
% Minimal projection of a saved fit workspace for the plot loader.
DT=1; timevect1=[]; timevect2=[]; timevect_all=data(:,1); data_all=data(:,2);
Phatss_model1=[]; fit_model1=[]; forecast_model12=[]; quantilesc=[]; quantilesf=[];
param_r=[]; param_a=[]; param_p=[]; param_K=[];
param_rs=[]; param_as=[]; param_ps=[]; param_Ks=[];
for i=tstart1:tend1
    save(fullfile(runPrefix,windowName(i)),'-mat');
end
growthFinishRun(runPrefix);
end

function name = windowName(i)
name = sprintf('Forecast-growthModel-series.txt-flag1-1-fixI0-1-method-0-dist-0-tstart-%d-tend-2-calibrationperiod-5-forecastingperiod-0.mat',i);
end

function expectError(f,id)
try
    f();
catch err
    assert(strcmp(err.identifier,id),err.message);
    return
end
error('Expected %s.',id);
end

function cleanup(base,originalPath,sandbox)
cd(base);
path(originalPath);
rmdir(sandbox,'s');
end
