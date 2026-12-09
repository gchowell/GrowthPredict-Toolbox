function testConditionalFitAndPartialScores
% Run from the code directory with addpath('tests'). In Octave load statistics.
t = (0:11)';
z = [.2 1 1 1000 14 1.6 1.3];
y = [14;2;5;7;9;7;12;5;10;11;8;6];
for fixed = [false true]
    rows = (1+fixed):numel(y);
    for method = [1 3 4 5]
        [f,curve] = growthObjective(z,t,y,3,method,fixed);
        mu = curve(rows); obs = y(rows);
        if method == 1
            mass = poisspdf(obs,mu);
        else
            powers = [1 2 z(7)];
            sz = mu.^(2-powers(method-2))/z(6);
            mass = nbinpdf(obs,sz,sz./(mu+sz));
        end
        adj = growthAICcCountAdjustment(method,y,fixed);
        assert(abs(f + adj + sum(log(mass))) < 1e-8);
    end
end
% Extreme permitted shapes must approach the Poisson and small-shape limits.
f = growthObjectiveValue([14;.5;10],[14;4;1],5,1e-4,450,true);
assert(abs(f-(.5-4*log(.5)+log(1e-4)+448*log(10)))<1e-9);
[~,~,penalty,k] = getAICc(0,0,1,1,100,20,0,2);
assert(k==3 && abs(penalty-7.6)<1e-12);
[~,~,penalty,k] = getAICc(0,0,1,1,100,20,0,3);
assert(k==4 && abs(penalty-10.8571428571)<1e-8);

% A fully constrained count model takes the public fit_model path without
% invoking an optimizer. Check its free-coordinate count and final objective.
global method1
savedMethod = method1;
restoreMethod = onCleanup(@() restore(savedMethod));
method1 = 3;
[~,~,~,~,~,~,f,~,diag] = fit_model([t y],z,1,0,1,3,0,struct('LB',z,'UB',z));
assert(diag.nFree==0 && diag.conditionOnFirst);
assert(abs(f-growthObjective(z,t,y,3,3,true))<1e-10);
[~,~,penalty,k] = getAICc(3,3,3,1,f,numel(y),0,diag.nFree);
assert(k==0 && penalty==0);

% Refit the bundled mpox example with the production ODE and conditional NB1
% objective. Use a local simplex initialized near the reviewed solution.
data = load(fullfile(fileparts(fileparts(mfilename('fullpath'))),'input','Most_Recent_Timeseries_US-CDC.txt'));
pack = @(x) [exp(x(1)),1/(1+exp(-x(2))),1,exp(x(3)),data(1,2),exp(x(4)),1];
loss = @(x) growthObjective(pack(x),data(1:20,1),data(1:20,2),1,3,true);
seed = [log(1.53) log(.868/(1-.868)) log(28247) log(16)];
x = fminsearch(loss,seed,optimset('TolX',1e-7,'TolFun',1e-8,'MaxIter',600));
P = pack(x);
assert(abs(P(6)-16.93)<.15);

cal = [(0:9)' (1:10)'];
obs = [cal;10 18;11 NaN;12 30];
curves = repmat([cal(:,2);20;25;27;31],1,12);
[~,wis,~,issued,step] = computeWIS(cal,obs,curves,4);
assert(isequal(issued(:,12),[20;25;27;31]));
assert(abs(wis(1,2)-2)<1e-10 && all(isnan(wis(2:end,2))));
assert(max(abs(step([1 3])-[2;3]))<1e-10 && all(isnan(step([2 4]))));
by = forecastScoresByHorizon(cal,obs,curves,curves,4);
summary = forecastSummaryByHorizon([ones(8,1) by],4);
assert(abs(summary(7,11)-3)<1e-10 && summary(7,3)==0);
fprintf('Conditional likelihood, constrained AICc and partial scores passed. Mpox dispersion %.4f.\n',P(6));
end

function restore(savedMethod)
global method1
method1 = savedMethod;
end
