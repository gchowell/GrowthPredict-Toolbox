function growthMirrorOutputs(source,target,patterns)
% Compatibility copies for external scripts. Never read these as a new run.
if isempty(target) || strcmp(source,target), return, end
for j=1:numel(patterns)
    files = dir(fullfile(source,patterns{j}));
    for k=1:numel(files)
        name = files(k).name;
        if ismember(name,{'run.mat','pending.mat','settings.mat'}), continue, end
        tmp = tempname(target);
        copyfile(fullfile(source,name),tmp);
        movefile(tmp,fullfile(target,name),'f');
    end
end
end
