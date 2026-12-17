function testKBounds()
%TESTKBOUNDS  Plain regression checks for the four models that fit K.
% Run in the MATLAB code folder after addpath('tests').
global method1 flag1 timevect ydata
old = {method1, flag1, timevect, ydata, rng};
cleanup = onCleanup(@() restoreState(old)); %#ok<NASGU>
method1 = 0;
t = (0:16)';
C = 300./(1 + 29*exp(-0.5*t));
y = [C(1); diff(C)];
for model = 1:4
    for fixed = [1 0]
        rng(733 + 10*model + fixed);
        [p,~,~,~,~,starts,fval,flag,d] = fit_model([t y], ...
            initialParams(y,model),fixed,1,1,model,0,struct());
        assert(flag > 0 && isfinite(fval) && p(4) > p(5));
        assert(strcmp(d.kBoundMode,'latent') && d.conditionOnFirst == fixed);
        assert(all(starts(:,4) > starts(:,5)) && all(starts(:,4) <= d.UB(4)+1e-6));
        assert(abs(d.effectiveLB(4) - (p(5)+d.kGap)) < 1e-9);
        assert(d.LB(4) < sum(y) && d.LB(4) > d.LB(5));
        if fixed
            assert(p(5) == y(1));
        else
            assert(d.UB(5) > d.LB(4));
        end
    end
end

% Independent Poisson references from the exact logistic mean increments.
method1 = 1;
series = {[5 4 6 9 10 9 5 3 1 2 1 3 2]', [2 1 2 3 2 1 1 0 1 1 0 1]'};
expected = [57.4265 14.5147];
for i = 1:numel(series)
    y = series{i};
    t = (0:numel(y)-1)';
    for legacy = [true false]
        rng(42);
        opts = struct();
        if legacy, opts.kBoundMode = 'legacy'; end
        [p,~,~,~,~,~,fval,flag,d] = fit_model([t y],initialParams(y,3),1,3,1,3,0,opts);
        assert(flag > 0 && isfinite(fval));
        if legacy
            assert(d.LB(4) == max(20,sum(y)) && abs(p(4)-d.LB(4)) < 0.01);
            oldLoss = fval;
        else
            assert(p(4) < sum(y) && abs(p(4)-expected(i)) < 0.01*expected(i));
            assert(fval < oldLoss);
        end
        fprintf('Series %d, %s, K = %.6f, floor = %.6f\n',i,d.kBoundMode,p(4),d.LB(4));
    end
end

% A fixed K may constrain the free initial state. Reject an empty domain.
bad = struct('LB',[.1 1 1 4 5 0 0],'UB',[1 1 1 5 8 0 0]);
rejected = false;
try
    fit_model([t y],initialParams(y,3),0,1,1,3,0,bad);
catch err
    rejected = strcmp(err.identifier,'GrowthPredict:fit_model:KBounds');
end
assert(rejected);
disp('Saturation bound checks passed.');
end

function restoreState(old)
global method1 flag1 timevect ydata
[method1,flag1,timevect,ydata] = old{1:4};
rng(old{5});
end
