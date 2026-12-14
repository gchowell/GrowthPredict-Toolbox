function testGaussianBootstrapVariance()
% Run from the code folder with addpath('tests'). In Octave load statistics.
% The first 17 SF influenza counts match the Python runner regression test.
state = rng;
restore = onCleanup(@() rng(state));
rng(1);
y = [4;5;5;7;9;10;4;13;9;20;18;30;29;36;57;48;58];
n = numel(y);
t = (0:n-1)';
expectedDF = [15 15 16];
expectedSD = [7.75904 5.71879 5.56154];
for i = 1:3
    fixed = (i == 1);
    % Keep the test independent of MATLAB's MultiStart optimizer.
    if fixed
        pack = @(x) [exp(x(1)) 1 1 0 y(1) 0 0];
        x0 = log(.27);
    elseif i == 2
        pack = @(x) [exp(x(1)) 1 1 0 exp(x(2)) 0 0];
        x0 = log([.2 13]);
    else
        % Fix r in advance, leaving only the initial condition free.
        pack = @(x) [.2 1 1 0 exp(x(1)) 0 0];
        x0 = log(13);
    end
    loss = @(x) growthObjective(pack(x),t,y,-1,0,fixed);
    [x,~,flag] = fminsearch(loss,x0,optimset('TolX',1e-7,'TolFun',1e-8,'MaxIter',500));
    assert(flag > 0);
    [sse,curve] = growthObjective(pack(x),t,y,-1,0,fixed);
    nFree = numel(x);
    [aicc,~,penalty,k,nEff] = getAICc(0,0,-1,fixed,sse,n,0,nFree);
    assert(nEff == n-fixed && k == nFree+1);
    assert(abs(penalty - (2*k+2*k*(k+1)/(nEff-k-1))) < 1e-10);
    assert(abs(aicc - (nEff*(log(2*pi*sse/nEff)+1)+penalty)) < 1e-8);
    residuals = curve - y;
    v = growthGaussianVariance(residuals,nEff,nFree);
    expected = sum(residuals(1+fixed:end).^2)/expectedDF(i);
    assert(abs(v-expected) < 1e-10);
    assert(abs(sqrt(v)-expectedSD(i)) < 1e-3);
    draws = AddErrorStructure(cumsum(curve),32,0,sqrt(v),0,fixed);
    assert(all(isfinite(draws(:))));
    if fixed
        assert(all(draws(1,:) == y(1)));
    else
        assert(std(draws(1,:)) > 0);
    end
    fprintf('Gaussian bootstrap: nEff=%d, nFree=%d, df=%d, SD=%.8f, AICc=%.8f\n', ...
        nEff,nFree,expectedDF(i),sqrt(v),aicc);
end
% No fitted curve parameters and exact fits are both valid.
assert(growthGaussianVariance([3;4],2,0) == 12.5);
assert(growthGaussianVariance([0;0],2,1) == 0);
for nFree = [3 4]
    rejected = false;
    try
        growthGaussianVariance([0;1;2],3,nFree);
    catch err
        rejected = strcmp(err.identifier,'GrowthPredict:GaussianDegreesOfFreedom');
    end
    assert(rejected);
end
fprintf('Gaussian bootstrap variance checks passed.\n');
end
