function report = validateGrowthPredict127()
%VALIDATEGROWTHPREDICT127 Run the native MATLAB validation for release 1.2.7.
% Use a fresh session. Public runners close figures. Integration checks work
% in a temporary folder and never use the caller's input or output folders.
if exist('OCTAVE_VERSION','builtin')
    error('GrowthPredict:NativeValidation','Use MATLAB for the native solver and function-based test suites.');
end
base=fileparts(mfilename('fullpath'));
oldFolder=pwd; oldPath=path; oldRng=rng; visibility=get(groot,'DefaultFigureVisible');
cleanup=onCleanup(@() restoreSession(oldFolder,oldPath,oldRng,visibility)); %#ok<NASGU>
cd(base);
addpath(base,fullfile(base,'tests'));
set(groot,'DefaultFigureVisible','off');
fprintf('GrowthPredict v1.2.7 validation on MATLAB %s\n',version);
assert(strcmp(which('fit_model'),fullfile(base,'fit_model.m')),'Another toolbox shadows fit_model.');
files=dir(fullfile(base,'tests','test_*.m'));
assert(numel(files)==11,'Expected eleven function-based test files.');
suite=matlab.unittest.TestSuite.fromFile(fullfile(base,'tests',files(1).name));
for k=2:numel(files)
    suite=[suite matlab.unittest.TestSuite.fromFile(fullfile(base,'tests',files(k).name))]; %#ok<AGROW>
end
results=run(suite);
% Test teardowns may remove the toolbox from the path.
addpath(base,fullfile(base,'tests'),'-begin');
disp(table(results))
report.functionTests=numel(results);
report.functionPassed=sum([results.Passed]);
checks={@testKBounds,@testGaussianBootstrapVariance,@testConditionalFitAndPartialScores, ...
    @testGrowthForecastRevisions,@testPointForecastAndMCSE,@testOptionsAndStepScores, ...
    @testAICcLabels,@testBenchmarkPointScores,@testIssuedWIS,@testPointForecastMedians, ...
    @testSolverReliability124,@testRunIsolation124,@testRunnerSafety124,@testCountNumerics124, ...
    @testInactiveBounds,@testInferenceValidity127};
report.standaloneTests=numel(checks);
report.standalonePassed=0;
for k=1:numel(checks)
    try
        feval(checks{k});
        report.standalonePassed=report.standalonePassed+1;
        fprintf('PASS %s\n',func2str(checks{k}));
    catch ex
        fprintf(2,'FAIL %s\n%s\n',func2str(checks{k}),getReport(ex,'extended'));
    end
end
report.integrationPassed=false;
try
    checkPublicRunners(base);
    report.integrationPassed=true;
catch ex
    fprintf(2,'FAIL integration\n%s\n',getReport(ex,'extended'));
end
disp(report)
assert(report.functionTests>=73 && report.functionPassed==report.functionTests && ...
       report.standalonePassed==report.standaloneTests && report.integrationPassed, ...
       'GrowthPredict:ValidationFailed','Review failed, missing or incomplete checks above.');
fprintf('PASS GrowthPredict v1.2.7 native MATLAB validation.\n');
end

function checkPublicRunners(base)
work=tempname;
mkdir(work);
cleanup=onCleanup(@() removeWorkspace(base,work)); %#ok<NASGU>
mkdir(fullfile(work,'input'));
copyfile(fullfile(base,'input','Most_Recent_Timeseries_US-CDC.txt'),fullfile(work,'input'));
cd(work);
assert(strcmp(which('Run_Forecasting_GrowthModels'), ...
    fullfile(base,'Run_Forecasting_GrowthModels.m')), ...
    'Integration test resolved a different forecast runner.');
rng(1,'twister');
[~,forecast,byHorizon]=Run_Forecasting_GrowthModels(1,2,20,4,@smallForecast);
assert(isequal(size(forecast),[24 5]) && size(byHorizon,1)==16);
folder=dir(fullfile('output','runs','run_*'));
assert(numel(folder)==1);
original=fullfile('output','runs',folder(1).name);
assert(isfile(fullfile(original,'run.mat')));
manifest=load(fullfile(original,'run.mat'),'run');
assert(strcmp(manifest.run.version,'1.2.7'),'Wrong version recorded in run.mat.');
files=dir(fullfile(original,'Forecast-growthModel-*.mat'));
assert(numel(files)==2);
for k=1:2
    w=load(fullfile(original,files(k).name),'bootAccepted','bootExitflag','forecast_model12', ...
        'fitDiagnostics_model1d','startDiagnostics','startDiagnosticNames');
    d=w.fitDiagnostics_model1d;
    expected=[d.nAttempted d.nConverged d.nNearOptimal d.convergenceRate ...
        d.nearOptimalRate d.agreementTolerance d.attempts d.inferiorAttempts];
    names=['nAttempted,nConverged,nNearOptimal,convergenceRate,' ...
        'nearOptimalRate,agreementTolerance,attempts,inferiorAttempts'];
    assert(strcmp(w.startDiagnosticNames,names) && isequaln(w.startDiagnostics(end,:),expected), ...
        'Saved start diagnostics disagree with the observed fit.');
    assert(all(w.bootAccepted) && isequal(size(w.bootExitflag),[5 2]));
    assert(isequal(size(w.forecast_model12),[24 100]));
end
rng(2,'twister');
Run_Forecasting_GrowthModels(2,2,20,4,@smallForecast);
[~,~,again]=plotForecast_GrowthModels(1,2,20,4,@smallForecast,original);
assert(isequaln(again,forecast),'The archived forecast changed after an overlapping run.');
plotForecast_ReproductionNumber(1,2,20,4,@smallForecast,@options_Rt_mpox,original);
rng(3,'twister');
Run_Fit_GrowthModels(1,2,20,@smallFit);
plotFit_GrowthModels(1,2,20,@smallFit);
values=plotFit_ReproductionNumber(1,2,20,@smallFit,@options_Rt_mpox);
try
    plotRt(1,2,20,@smallFit,@options_Rt_cholera);
    error('GrowthPredict:StaleRt','A generation-interval mismatch went undetected.');
catch ex
    assert(strcmp(ex.identifier,'GrowthPredict:GenerationInterval'),ex.message);
end
plotFit_ReproductionNumber(1,2,20,@smallFit,@options_Rt_cholera);
rt=plotRt(1,2,20,@smallFit,@options_Rt_mpox);
assert(isequal(size(rt),[2 4]) && max(abs(rt(:,2)-values(:,2)))<1e-8);
end

function varargout=smallForecast()
[varargout{1:nargout}]=options_forecast();
varargout{5}=3; varargout{6}=5;
end

function varargout=smallFit()
[varargout{1:nargout}]=options_fit();
varargout{5}=3; varargout{6}=5;
end

function removeWorkspace(base,work)
cd(base);
if isfolder(work), rmdir(work,'s'); end
end

function restoreSession(folder,oldPath,oldRng,visibility)
close all
cd(folder); path(oldPath); rng(oldRng);
set(groot,'DefaultFigureVisible',visibility);
end
