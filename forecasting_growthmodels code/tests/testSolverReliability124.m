function testSolverReliability124()
%TESTSOLVERRELIABILITY124  Solver, bounds and support checks for GrowthPredict.
% Run in the toolbox code directory after addpath('tests'). MATLAB also
% exercises MultiStart. The explicit zero-budget branch needs no optimizer.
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
box.UB(5)=2;
assertError(@()fit_model([t y],seed,1,1,1,3,0,box),'GrowthPredict:InvalidCount');
fprintf('Rate bounds, zero budget, labels, input grid and count conditioning passed.\n');

if exist('OCTAVE_VERSION','builtin')
    fprintf('Octave skipped the native MATLAB MultiStart translation check.\n');
    return
end
method1=0;
y(1)=10;
rng(1,'twister');
[P,~,~,forecast,~,~,value,flag,d]=fit_model([t y],seed,1,10,1,3,3,struct());
assert(flag>0 && ~isempty(d.solverTrace));
assert(abs(value-140.867524)<.2);
assert(max(abs(forecast(end-2:end)-[67.35142;76.87454;85.47674]))<.5);
rng(1,'twister');
[P2,~,~,forecast2,~,~,value2,flag2]=fit_model([t+3 y],seed,1,10,1,3,3,struct());
assert(flag2>0 && abs(value2-value)<1e-6);
assert(max(abs(P-P2))<1e-6 && max(abs(forecast-forecast2))<1e-6);
fprintf('Native MultiStart flat-start fit and time translation passed.\n');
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
