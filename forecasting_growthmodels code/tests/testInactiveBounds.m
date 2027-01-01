function testInactiveBounds()
%TESTINACTIVEBOUNDS Check the actual bounds logic without a solver dependency.
% Run in the code folder after addpath('tests'). Compatible with GNU Octave.
global method1 flag1 timevect ydata
saved = {method1,flag1,timevect,ydata,rng,warning('query','GrowthPredict:fit_model:MultiStart')};
cleanup = onCleanup(@() restoreState(saved)); %#ok<NASGU>
% A zero iteration budget evaluates the seed and returns diagnostics only.
warning('off','GrowthPredict:fit_model:MultiStart');
opts = struct('optimOptions',struct('MaxIterations',0));
data = [(0:7)' [4;2;3;5;4;7;6;8]];
names = {'r','p','a','K','I0','alpha','d'};
curves = {1,[1 2],[1 2 4],[1 2 3 4],[1 4],[1 3 4],[1 3]};
methods = [0 1 3 4 5];
noise = {[],[],6,6,[6 7]};
lo = [.2 .99 1 1000 4 .2 1];
rejected = 0;
for flag = -1:5
    for j = 1:numel(methods)
        method1 = methods(j);
        % A user may free I0 even with fixI0 = 1. Inactive slots may be
        % fixed at non-default values without entering the parameter count.
        free = [curves{flag+2} 5 noise{j}];
        hi = lo;
        hi(free) = lo(free)+.01;
        opts.LB = lo; opts.UB = hi;
        [~,~,~,~,~,~,~,exitflag,info] = fit_model(data,lo,1,0,1,flag,0,opts);
        assert(exitflag==0 && ~info.conditionOnFirst);
        assert(info.nFree==numel(free) && isequal(info.freeIndex(:)',free));
        for slot = setdiff(1:7,free)
            opts.UB = hi;
            opts.UB(slot) = lo(slot)+.01;
            checkRejected(data,lo,flag,opts,names(slot));
            rejected = rejected+1;
        end
    end
end
assert(rejected==97);

% EXP ignores a. Its fixed-I0 Gaussian fit estimates only r and variance.
method1 = 0;
y = [4;5;5;7;9;10;4;13;9;20;18;30;29;36;57;48;58];
t = (0:numel(y)-1)';
z = [.3 1 1 0 4 0 0];
opts.LB = [.001 1 1 0 4 0 0];
opts.UB = [2 1 10 0 4 0 0];
checkRejected([t y],z,-1,opts,{'a'});
opts.UB = [2 1 10 0 4 1 2];
checkRejected([t y],z,-1,opts,{'a','alpha','d'});
opts.UB = [2 1 1 0 4 0 0];
% Fit the one-dimensional rate with fminbnd, then use fit_model's actual
% free count and residuals at this rate for the AICc and scale checks.
loss = @(r) growthObjective([r z(2:end)],t,y,-1,0,true);
[r,~,ok] = fminbnd(loss,.001,2,optimset('TolX',1e-8));
assert(ok>0);
z(1) = r;
[~,resid,~,~,~,~,sse,~,info] = fit_model([t y],z,1,0,1,-1,0,opts);
assert(info.conditionOnFirst && info.nFree==1);
[aicc,~,~,k,nEff] = getAICc(0,0,-1,1,sse,numel(y),0,info.nFree);
sd = sqrt(growthGaussianVariance(resid,nEff,info.nFree));
assert(nEff==16 && k==2 && abs(aicc-114.860)<.001 && abs(sd-7.759)<.001);
fprintf('PASS 35 model/method combinations, %d unused ranges. k=%d AICc=%.6f SD=%.6f\n', ...
        rejected,k,aicc,sd);
end

function checkRejected(data,z,flag,opts,names)
try
    fit_model(data,z,1,0,1,flag,0,opts);
catch ex
    assert(strcmp(ex.identifier,'GrowthPredict:fit_model:InactiveBounds'),ex.message);
    assert(~isempty(strfind(ex.message,strjoin(names,', ')))); %#ok<STREMP>
    return
end
error('Expected unused parameters to be rejected.');
end

function restoreState(s)
global method1 flag1 timevect ydata
method1=s{1}; flag1=s{2}; timevect=s{3}; ydata=s{4}; rng(s{5}); warning(s{6});
end
