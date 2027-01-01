function growthFinishRun(prefix,inferenceLog)
% Publish only after all runner outputs have been saved.
pending = fullfile(prefix,'pending.mat');
S = load(pending,'run');
run = S.run;
if nargin>=2
    % Keep the status with each immutable run. The flat file is a convenience copy.
    run.inferenceLog=inferenceLog;
    run.windowsWithoutInference=nnz(~[inferenceLog.forecastEligible]);
    rows=array2table((run.settings.tstart1:run.settings.tend1)','VariableNames',{'time'});
    rows.status=reshape({inferenceLog.status},[],1);
    fields=fieldnames(inferenceLog);
    for k=1:numel(fields)
        field=fields{k};
        if strcmp(field,'status'), continue, end
        rows.(field)=double([inferenceLog.(field)]');
    end
    writetable(rows,fullfile(prefix,'inference-status.csv'));
    fprintf('Windows without bootstrap inference: %d/%d (%.1f%%)\n', ...
        run.windowsWithoutInference,numel(inferenceLog),100*run.windowsWithoutInference/numel(inferenceLog));
end
run.finished = now;
save(pending,'run','-mat');
movefile(pending,fullfile(prefix,'run.mat'));
growthMirrorOutputs(prefix,'output',{'*.mat','*.csv'});
fprintf('Saved run in %s\n',prefix);
end
