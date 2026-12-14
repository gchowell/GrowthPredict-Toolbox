function testPointForecastAndMCSE()
% Checks of the v1.2.0 alignment with QuantDiffForecast: the point forecast
% scored by MAE and MSE, the Monte Carlo standard errors of the interval
% limits, the guarded SCI and the AICc sample-size rule.
% Run from the code folder with addpath('tests'). In Octave load statistics.
% No table and no optimizer are needed.

% --- Point forecast: issued predictive median, zero where negative -----------
model = [5 6 7; 0 2 4; 5 6 7];             % trajectories without observation noise
predictive = [-3 -1 1; -4 -2 1; 10 12 15]; % trajectories with observation noise
obs = [1 3; 2 1; 3 4];
cal = obs(1,:);
point = growthPointForecast(predictive);
assert(isequal(point,[0;0;12]));
[~,qf] = computeQuantiles(cal,predictive,2);
assert(isequal(point(2:3),qf(:,12)));      % the 0.50 quantile that is issued
[~,~,~,~,~,rmseF,mseF,maeF] = computeforecastperformance(cal,obs,point,predictive,2);
err = obs(2:3,2)-point(2:3);               % [1; -8]
assert(max(abs(maeF(:,2)-[1;4.5]))<1e-12);
assert(max(abs(mseF(:,2)-[1;32.5]))<1e-12);
assert(max(abs(rmseF(:,2)-sqrt([1;32.5])))<1e-12);
assert(max(abs(maeF(:,2)-cumsum(abs(err))./(1:2)'))<1e-12);
% The former convention (median of the model trajectories) gives other errors.
[~,~,~,~,~,~,~,maeOld] = computeforecastperformance(cal,obs,model,predictive,2);
assert(max(abs(maeOld(:,2)-[1;1.5]))<1e-12);

% Scores by horizon use the same point forecast at each step.
y = [3 5 4 6 8 7 9 12 10 13 15 14]';
n = 10; h = 2;
data = [(0:numel(y)-1)' y];
noisy = [repmat(y(1:n),1,5); 10 11 12 13 14; 11 13 15 17 19];
S = forecastScoresByHorizon(data(1:n,:),data,growthPointForecast(noisy),noisy,h,1);
modelRows = S(S(:,1)==1,:);
assert(isequal(modelRows(:,9),abs(y(n+1:n+h)-[12;15])));
assert(max(abs(modelRows(:,3)-cumsum(modelRows(:,9))./(1:h)'))<1e-12);

% --- SCI: NaN unless both limits are positive ---------------------------------
w = growthIntervalLogWidth([0 1 -1 2 1],[1 10 2 2 0]);
assert(isnan(w(1)) && isnan(w(3)) && isnan(w(5)));
assert(abs(w(2)-1)<1e-12 && w(4)==0);
assert(isreal(w));

% --- Monte Carlo standard errors of the interval limits -----------------------
state = rng;
restore = onCleanup(@() rng(state));
rng(7);
M = 400;
P = [randn(M,1) exp(randn(M,1)) ones(M,1) NaN(M,1)];
before = rand(1,3);
rng(7); randn(M,1); randn(M,1);            % same stream position as after P
[lo,hi,sci] = quantileMCSE(P,500);
after = rand(1,3);
assert(isequal(before,after));             % the global stream is not advanced
[lo2,hi2,sci2] = quantileMCSE(P,500);
assert(isequaln([lo;hi;sci],[lo2;hi2;sci2]));  % repeatable
assert(all(isnan([lo(3:4) hi(3:4) sci(3:4)])));% fixed and missing columns
assert(isnan(sci(1)));                     % limits of opposite sign: no log width
assert(sci(2)>0);
% Large-sample value for the 2.5% quantile of a standard normal sample:
% sqrt(p(1-p)/M)/density = sqrt(.025*.975/400)/0.0584 = 0.134. One sample of 400
% gives a value of that order (it depends on the spacing of its tail points).
assert(lo(1)>0.05 && lo(1)<0.35 && hi(1)>0.05 && hi(1)<0.35);
% It exceeds the standard error of the bootstrap mean, the former MCSE column.
assert(lo(1)>2*std(P(:,1))/sqrt(M));
[a,b,c] = quantileMCSE(P(1,:),500);
assert(all(isnan([a b c])));               % one draw: not defined

% --- Columns of the MCSE file ---------------------------------------------------
lo7 = [lo 0.1 0.2 0.3]; hi7 = [hi 0.4 0.5 0.6]; sci7 = [sci 0.7 0.8 0.9]; % seven parameter slots
[v,names] = growthMCSEColumns([3;4],6,[lo7;lo7],[hi7;hi7],[sci7;sci7],[(1:7);(1:7)],M,500);
assert(isequal(size(v),[2 27]) && numel(names)==27);
assert(isequal(names([1 2 3 4 5 26 27]),{'time','r_MCSE_CI_LB','r_MCSE_CI_UB','r_MCSE_SCI','r_SE_bootmean','M_bootstrap','B2_resamples'}));
assert(strcmp(names{22},'alpha_MCSE_CI_LB'));
assert(isequal(v(:,1),[3;4]) && isequal(v(:,5),[1;1]) && isequal(v(:,[26 27]),[M 500;M 500]));
assert(isequaln(v(1,2:4),[lo(1) hi(1) sci(1)]));
assert(isequal(v(2,22:25),[0.2 0.5 0.8 6]));   % alpha, the sixth slot
[v,names] = growthMCSEColumns(1,5,[],[],[],1:7,300,[]); % results saved before v1.2.0
assert(numel(names)==23 && all(isnan(v([2 3 4 23]))) && v(5)==1 && v(22)==300);

% --- AICc: an error with fewer than k + 2 informative observations -------------
% Default GLM fit: k = 4 (three curve parameters and the variance). With a fixed
% first observation seven observations are the minimum.
aicc = getAICc(0,0,1,1,10,7);
assert(isfinite(aicc));
rejected = false;
try
    getAICc(0,0,1,1,10,6);
catch err
    rejected = strcmp(err.identifier,'GrowthPredict:getAICc:tooFewData');
end
assert(rejected);
rejected = false;
try
    getAICc(3,3,1,1,10,6,0,4);             % optimizer count: nFree = 4, nEff = 5
catch err
    rejected = strcmp(err.identifier,'GrowthPredict:getAICc:tooFewData');
end
assert(rejected);

fprintf('Point forecast, MCSE, SCI and AICc sample-size checks passed.\n');
end
