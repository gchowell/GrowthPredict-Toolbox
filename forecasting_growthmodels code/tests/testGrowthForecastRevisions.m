function testGrowthForecastRevisions()
% Run from the code folder with addpath('tests'); testGrowthForecastRevisions.
rng(23);
for dist=0:5
    % The first observation has the same noise law as an equal later increment.
    fixed=AddErrorStructure([20;40],8,dist,1.5,1.2);
    assert(all(fixed(1,:)==20));
    sampled=AddErrorStructure([20;40],400,dist,1.5,1.2,0);
    assert(all(var(sampled,0,2)>0));
    assert(all(abs(mean(sampled,2)-20)<5*sqrt(var(sampled,0,2)/400)));
    if dist>0
        assert(all(sampled(:)>=0 & sampled(:)==round(sampled(:))));
    end
end

% For known exponential r, the sample total divided by exposure is the exact
% Poisson MLE for the initial state. Check its bootstrap with the actual sampler.
rate=0.002;
times=(0:11)';
exposure=exp(rate*times(end));
estimate=20/exposure;
synthetic=AddErrorStructure(estimate*exp(rate*times),400,1,1,0,0);
interval=quantile(sum(synthetic,1)/exposure,[0.025 0.975]);
assert(interval(1)<15 && interval(2)>25);

% Exact endpoint, plateau, multiple thresholds within one interval, prior cases,
% a threshold just beyond the last count, and an initial level of zero.
checkCrossings([5 3 2],1,0,2);
checkCrossings([5 5 0 0 10 0],1,0,[1 4]);
checkCrossings([2 14],0.5,0,[1/14 3/14 0.5]);
checkCrossings([2 2 5],2,5,4);
checkCrossings([5 3 1.9999],1,0,[]);
checkCrossings([0 0 5],1,0,[]);

% Issue a forecast before any held-out counts arrive, then verify its keys.
codeDir=fileparts(fileparts(mfilename('fullpath')));
mpox=load(fullfile(codeDir,'input','Most_Recent_Timeseries_US-CDC.txt'));
grid=mpox(1:24,1);
med=zeros(24,1);
T=growthForecastTable(grid,mpox(1:20,2),med,med,med,med);
assert(isequal(T.time,grid));
assert(isequal(T.data(1:20),mpox(1:20,2)) && all(isnan(T.data(21:24))));
partial=growthForecastTable(grid',mpox(1:22,2)',med,med,med,med);
assert(isequaln(partial.data,[mpox(1:22,2);NaN;NaN]));
complete=growthForecastTable(grid,mpox(:,2),med,med,med,med);
assert(isequal(complete.data,mpox(1:24,2)));
folder=tempname;
mkdir(folder);
clean=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
truth=fullfile(folder,'truth.csv');
issued=fullfile(folder,'issued.csv');
writeNumericCSV(truth,{'time','data'},mpox(21:24,:));
writeNumericCSV(issued,T.Properties.VariableNames,table2array(T));
scores=benchmarkPointScores(truth,{issued},20);
assert(scores.n_targets==4 && isequal(scores.observed(scores.used),mpox(21:24,2)));
fprintf('GrowthPredict regression checks passed. Poisson bootstrap interval [%.2f, %.2f].\n',interval);
end

function checkCrossings(counts,step,prior,expected)
[rows,initial,~,durations]=getDoublingTimeCurve(counts,step,0,prior);
t=[0;expected(:)];
assert(isequal(size(rows),[numel(t) 2]));
assert(all(abs(rows(:,1)-t)<1e-12));
assert(all(abs(rows(:,2)-initial*2.^(0:numel(t)-1)')<1e-12));
assert(all(abs(durations(:)-diff(t))<1e-12));
end

function writeNumericCSV(path,headers,values)
% Portable serialization for the matching check in MATLAB and Octave.
fid=fopen(path,'w');
clean=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',strjoin(headers,','));
fmt=[repmat('%.17g,',1,size(values,2)-1) '%.17g\n'];
fprintf(fid,fmt,values');
end
