function prefix = growthBeginRun(mode,data,name,disease,datatype,flag,fixed,method,dist,first,last,width,horizon,B,starts,fitopts,baseline,score)
% Reserve a fresh archive before any fitting. A failed run never gets run.mat.
if nargin < 18, score = 1; end
root = fullfile('output','runs');
if ~isfolder(root), mkdir(root); end
[~,suffix] = fileparts(tempname(root));
run.id = ['run_' datestr(now,'yyyymmdd_HHMMSS') '_' suffix];
prefix = [fullfile(root,run.id) filesep];
[ok,msg] = mkdir(prefix);
if ~ok || ~isempty(msg)
    error('GrowthPredict:RunFolder','Could not reserve %s. %s',prefix,msg);
end
run.version = '1.2.4';
run.settings = growthRunSettings(mode,name,disease,datatype,flag,fixed,method,dist,first,last,width,horizon,B,starts,score);
run.input = data;  % Snapshot after differencing cumulative inputs.
run.fitopts = fitopts;
run.baselineWindow = baseline;
run.rngState = rng;
save(fullfile(prefix,'pending.mat'),'run','-mat');
end
