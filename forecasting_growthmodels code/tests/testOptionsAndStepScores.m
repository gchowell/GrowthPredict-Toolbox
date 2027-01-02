function testOptionsAndStepScores()
% Checks of the v1.2.1 clean-up: scores at one step in the summary over
% windows, the window starts of the fit options files, and the options file
% of the simulated series.
% Run from the code folder with addpath('tests'). Works in MATLAB and in GNU
% Octave. No table and no optimizer are needed.

% --- Score at step h alone: the direct value, without rounding error ----------
% One window, model 1, horizons 1 to 3. The interval holds the first held-out
% observation only, so the coverage over steps 1 to h is 100, 50 and 33.3,
% computed as 100*(hits/steps) in computeforecastperformance.m. Differencing
% those running means gives 3*(100*(1/3)) - 2*50 = -1.4e-14 at step 3, which
% was printed as -0.0. Columns: window, model, horizon, MAE, MSE,
% coverage, WIS, WIS of the baseline, relative WIS, then absolute error,
% coverage and WIS at this step.
cover = 100*([1; 1; 1]./[1; 2; 3]);
assert(3*cover(3)-2*cover(2) < 0);              % the rounding error being avoided
ae = [2; 4; 9]; wis = [1.5; 2.5; 6.5];
scores = [ones(3,1) ones(3,1) (1:3)' cumsum(ae)./(1:3)' cumsum(ae.^2)./(1:3)' cover ...
    cumsum(wis)./(1:3)' NaN(3,2) ae [100;0;0] wis];
S = forecastSummaryByHorizon(scores,3);
assert(isequal(S(:,13),[100;0;0]));             % coverage at step h: exactly 0, not -1.4e-14
assert(all(S(:,13)>=0));
assert(isequal(S(:,14),ae) && isequal(S(:,11),wis));
assert(max(abs(S(:,5)-cover))<1e-12 && max(abs(S(:,4)-cumsum(ae)./(1:3)'))<1e-12);

% Two windows: the mean over the windows of the direct values.
second = scores; second(:,1) = 2; second(:,11) = [100;100;0]; second(:,6) = [100;100;200/3];
S2 = forecastSummaryByHorizon([scores;second],3);
assert(isequal(S2(:,3),[2;2;2]) && isequal(S2(:,13),[100;50;0]));

% A table without the direct columns still gives the step scores by differencing.
S3 = forecastSummaryByHorizon(scores(:,1:9),3);
assert(max(abs(S3(:,13)-[100;0;0]))<1e-10 && max(abs(S3(:,14)-ae))<1e-10);
% A later step scored directly while an earlier outcome is missing.
partial = scores; partial(2,[4 5 6 7 10 11 12]) = NaN; partial(3,[4 5 6 7]) = NaN;
S4 = forecastSummaryByHorizon(partial,3);
assert(isnan(S4(2,13)) && S4(3,13)==0 && S4(3,14)==9 && S4(3,11)==6.5);

% --- Every fit options file starts inside its series ---------------------------
names = {'options_fit','options_fit_EXP_cholera','options_fit_GLM','options_fit_GRM', ...
    'options_fit_cholera','options_fit_cholera_malawi','options_fit_fluAlaska','options_fit_mpox', ...
    'options_fit_mpoxCDC','options_fit_mpoxChile','options_fit_simulated','options_fit_stochasticSIR'};
starts = zeros(1,numel(names));
for k = 1:numel(names)
    [file,~,~,~,~,~,~,~,~,window,tstart,tend] = feval(names{k});
    if numel(file)<4 || ~strcmp(file(end-3:end),'.txt')
        file = [file '.txt']; %#ok<AGROW>
    end
    series = load(fullfile('input',file));
    assert(tstart>=1 && tstart<=tend, names{k});
    assert(tend+window-1 <= size(series,1), names{k});  % check the last window too
    starts(k) = tstart;
end
% Until v1.2.0 these three asked for row 37, beyond the last possible window.
assert(isequal(starts([8 9 7]),[1 13 31])); % Richards matches the quick-start rows

% --- The simulated series has its own options file ------------------------------
new = cell(1,12); old = cell(1,12);
[new{:}] = options_fit_simulated();
[old{:}] = options_fit_cholera_malawi();
assert(strcmp(new{1},'simulated') && strcmp(new{2},'simulated'));
assert(strcmp(old{1},'simulated') && strcmp(old{2},'cholera-malawi'));   % as before v1.2.1
assert(isequal(cell2mat(new([4 5 6 7 10 11 12])),[0 20 100 3 20 42 44]) && new{9}==1);
assert(strcmp(new{8},'LM') && strcmp(old{8},'GLM') && strcmp(old{3},'cases'));
assert(isequal(cell2mat(old([4 5 6 7 10 11 12])),[0 20 200 1 7 1 80]) && isequal(double(old{9}),1));
[old{:}] = options_fit_cholera_malawi('ignored','ignored');              % the former two inputs are ignored
assert(strcmp(old{1},'simulated'));
assert(nargout('options_fit_simulated')==12 && nargout('options_fit_cholera_malawi')==12);

% The active example set excludes only the historical Malawi label.
plan=run_growthpredict_examples('check');
assert(numel(plan)==20 && isequal(unique([plan.flag]),-1:5));
assert(isequal([plan(1:3).last],[1 1 6]) && all([plan(1:3).width]==20));
assert(isequal([plan(1:3).B],[100 300 100]));
for k=1:numel(plan)
    p=plan(k);
    assert(p.pending==7*strcmp(p.name,'options_forecast_HIV'));
    assert(p.baseline==1+6*strcmp(p.name,'options_forecast_NYC'));
end

fprintf('Step scores, fit-window and options checks passed.\n');
end
