function testSolverReliability124()
%TESTSOLVERRELIABILITY124  Solver, bounds and support checks for GrowthPredict.
% Run in the toolbox code directory after addpath('tests'). MATLAB also
% exercises the per-start fmincon loop. The explicit zero-budget branch needs no optimizer.
global method1 flag1 timevect ydata
old={method1,flag1,timevect,ydata,rng};
cleanup=onCleanup(@()restoreState(old)); %#ok<NASGU>
method1=0;
t=(0:14)';
y=[10*ones(7,1); 12; 17; 21; 26; 31; 40; 47; 59];
emptyBudget=struct('optimOptions',struct('MaxIterations',0));
for model=[-1 3 4]
    seed=initialParams(y,model);
    for shift=[0 3 1e6]
        rng(1,'twister');
        [~,~,~,~,labels,~,fval,flag,d]=fit_model([t+shift y],seed,1,3,1,model,3,emptyBudget);
        assert(isequal(labels(:),shift+(0:17)'));
        assert(flag<=0 && isfinite(fval) && isempty(d.solverTrace));
        assertNoSolves(d);
        assert(d.LB(1)==.001 && d.UB(1)==10 && isnan(d.startAgreement));
    end
end
seed=initialParams(y,3);
badTime=t;
badTime(6:end)=badTime(6:end)+1;
assertError(@()fit_model([badTime y],seed,1,1,1,3,3,emptyBudget),'GrowthPredict:TimeGrid');

method1=1;
y(1)=.01;
box=struct('LB',[.1 1 1 1000 .01 0 0],'UB',[.1 1 1 1000 .01 0 0]);
[~,~,~,~,~,~,~,flag,d]=fit_model([t y],seed,1,1,1,3,0,box);
assert(flag>0 && d.conditionOnFirst && d.nFree==0);
assert(d.startAgreement==1);
assertNoSolves(d);
box.UB(5)=2;
assertError(@()fit_model([t y],seed,1,1,1,3,0,box),'GrowthPredict:InvalidCount');
fprintf('Rate bounds, zero budget, labels, input grid and count conditioning passed.\n');

if exist('OCTAVE_VERSION','builtin') && ~exist('optimoptions','file')
    fprintf('Octave skipped the MATLAB fmincon checks.\n');
    return
end
method1=0;
y(1)=10;
rng(1,'twister');
[P,~,~,forecast,~,~,value,flag,d]=fit_model([t y],seed,1,10,1,3,3,struct());
assert(flag>0 && ~isempty(d.solverTrace));
assert(abs(value-140.867524)<.2);
checkStarts(d,value,method1);
assert(max(abs(forecast(end-2:end)-[67.35142;76.87454;85.47674]))<.5);
rng(1,'twister');
[P2,~,~,forecast2,~,~,value2,flag2]=fit_model([t+3 y],seed,1,10,1,3,3,struct());
assert(flag2>0 && abs(value2-value)<1e-6);
assert(max(abs(P-P2))<1e-6 && max(abs(forecast-forecast2))<1e-6);
fprintf('Multistart flat-start fit and time translation passed.\n');

% One free rate. A lone successful start is not independent confirmation.
% A large negative count objective must never scale the NLL threshold.
for method=[1 3 4 5]
    method1=method;
    a=[.1 1 1 0 y(1) .5 1];
    b=a; b(1)=.5;
    opt=struct('LB',a,'UB',b);
    [~,~,~,~,~,~,v,flag,d]=fit_model([t y],a,1,0,1,-1,0,opt);
    assert(flag>0 && d.nAttempted==1 && d.nConverged==1);
    assert(isnan(d.startAgreement) && d.convergenceRate==1);
    checkStarts(d,v,method);
end

% Stop every local solve through fmincon's public callback. Finite failed
% endpoints must be retained on all three attempts, never counted as fits.
if ~exist('OCTAVE_VERSION','builtin')
    method1=1;
    opt.optimOptions=struct('OutputFcn',@(x,values,state) true);
    rng(2,'twister');
    [~,~,~,~,~,allStarts,v,flag,d]=fit_model([t y],a,1,2,1,-1,0,opt);
    assert(flag<=0 && isfinite(v) && d.attempts==3);
    assert(size(d.startTrace,1)==size(allStarts,1) && all(d.startTrace(:,3)<=0));
    assert(all(isfinite(d.startTrace(:,4))) && d.nAttempted>=2);
    assert(d.nConverged==0 && d.nNearOptimal==0 && d.convergenceRate==0);
    assert(isnan(d.startAgreement) && isnan(d.nearOptimalRate));
end

% Bundled NYC example. Compute agreement independently against the returned
% fit because local optima and exit flags can vary across solver versions.
base=fileparts(fileparts(mfilename('fullpath')));
nyc=load(fullfile(base,'input','curve-covid-nyc-cases.txt'));
x=nyc(22:41,:);
method1=4;
rng(1,'twister');
[~,~,~,~,~,~,v,flag,d]=fit_model(x,initialParams(x(:,2),3),1,10,1,3,4,struct());
assert(flag>0 && d.nAttempted>=10 && v < -1e5);
checkStarts(d,v,method1);
fprintf('Likelihood tolerances, start records, rates and NYC NB2 fit passed.\n');
end

function assertNoSolves(d)
assert(d.nAttempted==0 && d.nConverged==0 && d.nNearOptimal==0);
assert(isnan(d.convergenceRate) && isnan(d.nearOptimalRate));
assert(isempty(d.startObjectives) && isempty(d.startExitflags));
assert(isequal(size(d.startTrace),[0 11]));
end

function checkStarts(d,v,method)
if method==0
    tol=1e-4*max(1,abs(v));
else
    tol=.01+100*eps(max(1,abs(v)));
end
assert(d.finalObjective==v && d.agreementTolerance==tol);
last=d.startTrace(d.startTrace(:,1)==d.attempts,:);
assert(size(last,1)==d.nAttempted && size(last,2)==11);
assert(isequal(last(:,2),(1:d.nAttempted)'));
assert(isequaln(last(:,3),d.startExitflags) && isequaln(last(:,4),d.startObjectives));
assert(isequaln(d.startTrace(:,[1 3]),d.solverTrace(:,[1 3])));
good=last(:,3)>0 & isfinite(last(:,4));
near=good & abs(last(:,4)-v)<=tol;
assert(d.nConverged==nnz(good) && d.nNearOptimal==nnz(near));
assert(d.convergenceRate==nnz(good)/size(last,1));
assert(d.nearOptimalRate==nnz(near)/size(last,1));
if nnz(good)>=2
    assert(d.startAgreement==nnz(near)/nnz(good));
else
    assert(isnan(d.startAgreement));
end
best=min([d.objectiveAtSeed;d.startTrace(:,4)]);
if method==0
    assert(v-best<=1e-4*max(1,abs(best)));
else
    assert(v-best<=.01+100*eps(max(1,abs(best))));
end
end

function restoreState(old)
global method1 flag1 timevect ydata
method1=old{1};
flag1=old{2};
timevect=old{3};
ydata=old{4};
rng(old{5});
end

function assertError(fun,id)
try
    fun();
catch ME
    assert(strcmp(ME.identifier,id),ME.message);
    return
end
error('Expected error %s',id);
end
