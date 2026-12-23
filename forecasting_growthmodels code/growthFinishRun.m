function growthFinishRun(prefix)
% Publish only after all runner outputs have been saved.
pending = fullfile(prefix,'pending.mat');
S = load(pending,'run');
run = S.run;
run.finished = now;
save(pending,'run','-mat');
movefile(pending,fullfile(prefix,'run.mat'));
growthMirrorOutputs(prefix,'output',{'*.mat','*.csv'});
fprintf('Saved run in %s\n',prefix);
end
