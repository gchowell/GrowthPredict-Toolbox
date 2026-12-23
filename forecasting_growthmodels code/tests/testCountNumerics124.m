function testCountNumerics124()
%TESTCOUNTNUMERICS124  Run from the code directory after addpath('tests').
% Octave users should first load the statistics package.
saved = rng;
cleanup = onCleanup(@() rng(saved)); %#ok<NASGU>
rng(7);
% Independent 80-digit reference contrasts from the exact log PMF,
% using shape m = mu^(2-d)/alpha. Positive changes favor 100000.
y = repmat([99800;100200],50,1);
mu = 100000*ones(size(y));
cases = [3 1 4.8977144837760156; 4 2 4.8928194305484394; ...
         5 1 4.8977144837760156; 5 2 4.8928194305484394; ...
         5 1.6 4.8976653794475092; 5 5 .41985241672036166];
for j = 1:size(cases,1)
    method = cases(j,1);
    d = cases(j,2);
    loss = @(m) growthObjectiveValue(m,y,method,1e-8,d);
    delta = 2*(loss(mu+70)-loss(mu));
    fprintf('Method %d, power %g, contrast %.10g\n',method,d,delta);
    assert(abs(delta-cases(j,3)) < 5e-6);
end

for method = [1 3 4 5]
    for bad = [-5 1.5 Inf NaN]
        reject(@() growthObjectiveValue([.01 1],[.01 bad],method,1,1,true));
        reject(@() growthAICcCountAdjustment(method,[.01 bad],1));
    end
    assert(growthObjectiveValue([.01 0],[.01 0],method,1,1,true) == 0);
    assert(growthObjectiveValue(0,0,method,1,1) == 0);
    assert(growthObjectiveValue(0,1,method,1,1) == Inf);
    assert(growthAICcCountAdjustment(method,[0 1],1,1,1,false) == 0);
end

growthValidateCounts([-.25 -1 0],0,false);
assert(growthObjectiveValue([1 0],[1 0],0,1,1) == 0);
assert(growthObjectiveValue([1 0],[1 -.25],0,1,1) == .0625);
assert(abs(growthObjectiveValue(1e-10,1,1,1,1) - (1e-10-log(1e-10))) < 1e-12);

mu = [1e-8 .5 255.99 256 256.01 1e5];
y = [0 1 256 254 255 99800];
for alpha = [1e-14 1e-8 .005 1 1e4]
    for method = [3 4]
        result = growthObjectiveValue(mu,y,method,alpha,1);
        assert(result == growthObjectiveValue(mu,y,5,alpha,method-2));
    end
end
poisson = growthObjectiveValue(mu,y,1,1,1);
for d = [.6 1 1.5 2 5]
    assert(abs(growthObjectiveValue(mu,y,5,1e-40,d)-poisson) < 1e-8);
end
for dist = 1:5
    draws = AddErrorStructure([0;1;1],32,dist,1.5,1.3,0);
    assert(all(draws(1,:)==0) && all(draws(3,:)==0) && any(draws(2,:)>0));
end
disp('Count support, zero means and stable negative-binomial checks passed.');
end

function reject(f)
try
    f();
catch err
    assert(strcmp(err.identifier,'GrowthPredict:InvalidCount'));
    assert(~isempty(strfind(err.message,'row 2'))); %#ok<STREMP>
    return
end
error('testCountNumerics124:MissingError','Expected rejection of invalid count.');
end
