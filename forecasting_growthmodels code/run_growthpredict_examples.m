function report = run_growthpredict_examples(mode)
%RUN_GROWTHPREDICT_EXAMPLES Validate or run the bundled teaching examples.
%   R = run_growthpredict_examples('check')    validate inputs without fitting
%   R = run_growthpredict_examples('smoke')    four refits per window for a workflow test
%   R = run_growthpredict_examples('readme')   only the three README runs
%   R = run_growthpredict_examples('all')      every current preset at its own B
%
% Run from the MATLAB code folder. The runners close all figures. The legacy
% Malawi name is excluded because it reuses simulated data. The two full
% modes record the exact three archives for make_readme_figures(false).
if nargin==0, mode='check'; end
mode=validatestring(mode,{'check','smoke','readme','all'});
assert(isfolder('input') && strcmp(which('Run_Fit_GrowthModels'), ...
    fullfile(pwd,'Run_Fit_GrowthModels.m')), ...
    'Run this function from the forecasting_growthmodels code folder.');
global method1
savedMethod=method1;
savedRng=rng;
restore=onCleanup(@() restoreState(savedMethod,savedRng)); %#ok<NASGU>
names={@options_forecast,@options_fit,@options_forecast_mpoxCDC, ...
    @options_forecast_pois,@options_forecast_nb,@options_forecast_cholera, ...
    @options_forecast_mpox,@options_forecast_mpoxChile,@options_forecast_HIV, ...
    @options_forecast_NYC,@options_fit_EXP_cholera,@options_fit_GLM, ...
    @options_fit_GRM,@options_fit_cholera,@options_fit_fluAlaska, ...
    @options_fit_mpox,@options_fit_mpoxCDC,@options_fit_mpoxChile, ...
    @options_fit_simulated,@options_fit_stochasticSIR};
if strcmp(mode,'readme'), names=names(1:3); end
smoke=strcmp(mode,'smoke');
report=cellfun(@(f) inspectExample(f,smoke),names);
fprintf('%d examples, %d windows, %d requested refits.\n',numel(names), ...
    sum([report.windows]),sum([report.windows].*[report.B]));
if strcmp(mode,'check'), return, end
for dep={'fmincon','poissrnd','nbinrnd','smooth'}
    if isempty(which(dep{1}))
        error('GrowthPredict:ExampleDependency','Missing %s. See README installation.',dep{1});
    end
end
if ~isfolder('output'), mkdir('output'); end
[~,tag]=fileparts(tempname);
index=fullfile('output',['examples-' mode '-' tag '.csv']);
fprintf('Batch index: %s\n',index);
for k=1:numel(names)
    p=report(k);
    fprintf('[%d/%d] %s, B = %d per window\n',k,numel(names),p.name,p.B);
    try
        report(k).folder=executeExample(names{k},p,smoke);
        report(k).status='complete';
    catch ex
        report(k).status='failed';
        report(k).message=ex.message;
        fprintf(2,'%s failed: %s\n',p.name,ex.message);
    end
    writetable(struct2table(report(:)),index);
    if k==3 && ~smoke && all(strcmp({report(1:3).status},'complete'))
        readme=report(1:3); %#ok<NASGU>
        save(fullfile('output','readme_runs.mat'),'readme');
    end
end
failed=strcmp({report.status},'failed');
if any(failed)
    error('GrowthPredict:ExampleFailure','Failed: %s. See %s.', ...
        strjoin({report(failed).name},', '),index);
end
fprintf('Completed %d examples. See %s\n',numel(names),index);
end

function p=inspectExample(f,smoke)
global method1
name=func2str(f);
forecast=strncmp(name,'options_forecast',16);
v=cell(1,12+3*forecast);
method1=NaN;
[v{:}]=f();
file=v{1};
if ~endsWith(file,'.txt','IgnoreCase',true), file=[file '.txt']; end
data=load(fullfile('input',file));
if strncmpi(file,'cumulative',10), data(:,2)=[data(1,2);diff(data(:,2))]; end
labels={'EXP','GGM','GLM','GRM','LM','RICH','GOM'};
assert(ismember(v{7},-1:5) && strcmp(labels{v{7}+2},v{8}),name);
assert((method1==0 && ismember(v{4},0:2)) || ...
    (ismember(method1,[1 3 4 5]) && v{4}==method1),name);
if forecast
    assert(v{10}==1,name);
    horizon=v{11}; width=v{12}; first=v{13}; last=v{14}; baseline=v{15};
else
    horizon=0; width=v{10}; first=v{11}; last=v{12}; baseline=1;
end
settings=[v{5} v{6} first last width baseline];
assert(all(isfinite(settings) & settings==fix(settings) & settings>0) && ...
    first<=last && last+width-1<=size(data,1) && baseline<=width,name);
assert(ismember(v{9},[0 1]) && horizon==fix(horizon) && horizon>=forecast,name);
assert(width-v{9}>=get_nparams(method1,v{4},v{7},v{9})+2,name);
growthValidateWindows(data,first,last,width,horizon,method1,v{9},struct());
pending=0;
for i=first:last
    stop=i+width-1;
    eligible=growthInferenceValidity(data(i:stop,2),v{9},v{7},method1,v{4});
    assert(eligible.fitEligible,'%s has no informative cases at row %d.',name,i);
    y=data(stop+1:min(stop+horizon,size(data,1)),2);
    pending=pending+horizon-nnz(isfinite(y));
end
B=v{6};
if smoke, B=4; end
p=struct('name',name,'model',v{8},'flag',v{7},'method',method1,'dist',v{4}, ...
    'fixed',double(v{9}),'first',first,'last',last,'width',width, ...
    'horizon',horizon,'baseline',baseline,'B',B,'starts',v{5}, ...
    'windows',last-first+1,'pending',pending,'seed',1, ...
    'folder','','status','checked','message','');
end

function folder=executeExample(f,p,smoke)
opts=f;
if smoke, opts=@() smallRun(f); end
root=fullfile('output','runs');
before=dir(fullfile(root,'run_*'));
rng(p.seed,'twister');
if p.horizon
    % Explicit baseline for variable-output smoke wrappers.
    extra=struct();
    if smoke, extra.baselineWindow=p.baseline; end
    [a,curves,scores]=Run_Forecasting_GrowthModels([],[],[],[],opts,extra);
    m=scores(scores(:,2)==1,:);
    assert(size(m,1)==p.windows*p.horizon && ...
        nnz(isfinite(m(:,10)))==size(m,1)-p.pending && ...
        nnz(isfinite(m(:,12)))==size(m,1)-p.pending, ...
        'Unexpected scored or pending leads for %s.',p.name);
else
    [a,curves]=Run_Fit_GrowthModels([],[],[],opts);
end
assert(size(a,1)==p.windows && all(isfinite(a(:,2))) && ...
    isequal(size(curves),[p.width+p.horizon p.B]) && all(isfinite(curves(:))), ...
    'Inspect inference-status.csv and the AICc table for %s.',p.name);
after=dir(fullfile(root,'run_*'));
ids=setdiff({after.name},{before.name});
assert(numel(ids)==1,'Expected one new run. Use one MATLAB session per output folder.');
folder=fullfile(root,ids{1});
s=load(fullfile(folder,'run.mat'),'run');
assert(s.run.windowsWithoutInference==0 && s.run.baselineWindow==p.baseline, ...
    'Unexpected inference or baseline in %s.',folder);
if p.horizon
    plotForecast_GrowthModels([],[],[],[],opts,folder);
else
    plotFit_GrowthModels([],[],[],opts,folder);
end
end

function varargout=smallRun(f)
varargout=cell(1,nargout);
[varargout{:}]=f();
varargout{6}=4;
end

function restoreState(savedMethod,savedRng)
global method1
method1=savedMethod;
rng(savedRng);
end
