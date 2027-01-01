function [prefix,mirror,plotFields,skipped] = growthSelectRun(request,data,settings)
% Select one complete archive, then verify *all* requested window identities
% before a plot can write anything. A supplied path selects an exact replay.
root = 'output';
runs = fullfile(root,'runs');
mirror = '';
legacy = false;
if isempty(request)
    if ~isfolder(runs)
        legacy = true;
        prefix = [root filesep];
    else
        folders = dir(fullfile(runs,'run_*'));
        best = -Inf;
        for j=1:numel(folders)
            file = fullfile(runs,folders(j).name,'run.mat');
            if ~isfile(file), continue, end
            S = load(file,'run');
            if isequal(S.run.settings,settings) && strcmp(S.run.id,folders(j).name) && S.run.finished >= best
                run = S.run;
                best = run.finished;
            end
        end
        if ~isfinite(best)
            error('GrowthPredict:RunMismatch','Run the matching analysis first. No completed run matches these settings.');
        end
        prefix = [fullfile(runs,run.id) filesep];
        mirror = root;
    end
else
    prefix = [regexprep(char(request),'[/\\]+$','') filesep];
    file = fullfile(prefix,'run.mat');
    if ~isfile(file)
        error('GrowthPredict:RunMismatch','Run incomplete or path invalid. Provide a completed run directory.');
    end
    S = load(file,'run');
    run = S.run;
    [~,id] = fileparts(regexprep(prefix,'[/\\]+$',''));
    if ~isequal(run.settings,settings) || ~strcmp(run.id,id)
        error('GrowthPredict:RunMismatch','The requested run does not match these settings.');
    end
end
last = settings.tend1 + settings.windowsize1 - 1;
if ~legacy && ~isequaln(run.input(1:last,:),data(1:last,:))
    error('GrowthPredict:InputMismatch','Calibration data changed. Restore the original input or rerun.');
end
% Load only values consumed by the graphics. Never load the saved options,
% random stream, request, window indices or input over the caller's locals.
plotFields = {'DT','timevect1','timevect2','timevect_all','data_all', ...
    'Phatss_model1','fit_model1','forecast_model12','param_r','param_a', ...
    'param_p','param_K','quantilesc','quantilesf'};
if strcmp(settings.mode,'fit')
    plotFields = [plotFields {'param_rs','param_as','param_ps','param_Ks'}];
else
    plotFields = [plotFields {'forecast_model1'}];
    if settings.getperformance && settings.forecastingperiod>0
        plotFields = [plotFields {'MAEFS_model1','MSEFS_model1','PIFS_model1','WISFS_model1'}];
    end
end
skipped = false(1,settings.tend1-settings.tstart1+1);
for i=settings.tstart1:settings.tend1
    file = fullfile(prefix,sprintf(['Forecast-growthModel-%s-flag1-%g-fixI0-%g-method-%g-dist-%g' ...
        '-tstart-%g-tend-%g-calibrationperiod-%g-forecastingperiod-%g.mat'], ...
        settings.input,settings.flag1,settings.fixI0,settings.method1,settings.dist1, ...
        i,settings.tend1,settings.windowsize1,settings.forecastingperiod));
    if ~isfile(file)
        error('GrowthPredict:RunMismatch','Missing window %d. Run the analysis first.',i);
    end
    % Older runs predate the eligibility flag. Keep every metadata check
    % below, even for windows with no publishable trajectories.
    present = who('-file',file);
    needed = plotFields;
    if ismember('inferenceEligible',present)
        V = load(file,'inferenceEligible');
        if ~isscalar(V.inferenceEligible) || ~any(V.inferenceEligible==[0 1])
            error('GrowthPredict:RunMismatch','Invalid eligibility flag in window %d.',i);
        end
        if ~V.inferenceEligible
            skipped(i-settings.tstart1+1) = true;
            needed = {'timevect2','data_all','inferenceStatus'};
        end
    end
    if nargout>=3 && ~all(ismember(needed,present))
        error('GrowthPredict:RunMismatch','Incomplete plot data in window %d.',i);
    end
    fields = {'tstart1','tend1','windowsize1','forecastingperiod','flag1','fixI0','method1','dist1','numstartpoints','M','getperformance'};
    S = load(file,'i','data','cadfilename1','caddisease','datatype','runPrefix',fields{:});
    valid = S.i==i && size(S.data,1)>=last && isequaln(S.data(1:last,:),data(1:last,:)) && ...
        strcmp(S.cadfilename1,settings.input) && strcmp(S.caddisease,settings.disease) && strcmp(S.datatype,settings.datatype);
    for k=1:numel(fields)
        field = fields{k};
        valid = valid && isfield(S,field) && isequal(S.(field),settings.(field));
    end
    if legacy
        valid = valid && ~isfield(S,'runPrefix');
    elseif isfield(S,'runPrefix')
        [~,id] = fileparts(regexprep(S.runPrefix,'[/\\]+$',''));
        valid = valid && strcmp(id,run.id);
    else
        valid = false;
    end
    if ~valid
        error('GrowthPredict:RunMismatch','Window %d is from another run or input.',i);
    end
end
if legacy
    warning('GrowthPredict:LegacyRun','Legacy results lack a run ID. Regenerate to verify run identity.');
end
end
