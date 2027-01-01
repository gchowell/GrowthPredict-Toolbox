function w = growthAnalyzeWindow(raw,i,fixI0,defaultInitial,flag1,method1,dist1, ...
        numstartpoints,M,starts,DT,horizon,fitopts,runPrefix)
%GROWTHANALYZEWINDOW Shared observed fit and refit checks for both runners.
% Use a fresh structure per window. A skipped window cannot inherit any fit,
% draws or scores from the previous origin. Failures of the numerical solver
% retain their original diagnostic archive and still stop the run.
y=raw(:,2);
conditioned=defaultInitial;
if fixI0==1 && ~defaultInitial
    % A full box can free I0 even when the options file requests fixI0.
    if numel(fitopts.LB)~=7 || numel(fitopts.UB)~=7
        error('GrowthPredict:fit_model:SuppliedBounds','Expected seven entries per bound.');
    end
    conditioned=fitopts.LB(5)==y(1) && fitopts.UB(5)==y(1);
end
w.inferenceDiagnostics=growthInferenceValidity(y,conditioned,flag1,method1,dist1);
w.exitflag_model1d=NaN;
w.fval=NaN;
w.P_model1d=NaN(1,7);
w.AICc=NaN; w.part1=NaN; w.part2=NaN; w.numparams=NaN;
w.nEff=w.inferenceDiagnostics.nInformative;
w.requested=0; w.accepted=0; w.retried=0;
w.bootExitflag=NaN(M,2); w.bootFval=NaN(M,2);
w.bootAttempts=zeros(M,2); w.bootAccepted=false(M,1);
w.bootErrors=cell(M,2); w.f_model1_sims=zeros(numel(y),0);
w.timevect2=DT*[raw(:,1);raw(end,1)+(1:horizon)'];
if ~w.inferenceDiagnostics.fitEligible
    return
end

w.data1=raw;
if defaultInitial && y(1)==0
    warning('GrowthPredict:FirstPointZero',['Window %d: the first data point is zero. ' ...
        'Using 0.01 as the fixed starting state. Consider fixI0 = 0 or a later tstart1.'],i);
    w.data1(1,2)=0.01;
end
w.params0=initialParams(w.data1(:,2),flag1);
[w.P_model1d,w.residual_model1,w.fitcurve_model1d,w.forecastcurve_model1, ...
    ~,w.initialguess,w.fval,w.exitflag_model1d,w.fitDiagnostics_model1d]= ...
    fit_model(w.data1,w.params0,fixI0,numstartpoints,DT,flag1,0,fitopts);
fval=w.fval;
exitflag_model1d=w.exitflag_model1d;
fitDiagnostics_model1d=w.fitDiagnostics_model1d;
if ~isfinite(exitflag_model1d) || exitflag_model1d<=0 || ...
        ~all(isfinite([fval;w.P_model1d(:);w.fitcurve_model1d(:);w.forecastcurve_model1(:)]))
    failureFile=fullfile(runPrefix,sprintf('failed-observed-%d.mat',i));
    save(failureFile,'i','fval','exitflag_model1d','fitDiagnostics_model1d','-mat');
    error('GrowthPredict:ObservedFitFailed', ...
        'Window %d: observed fit did not converge. No inference issued. See %s',i,failureFile);
end
conditioned=fitDiagnostics_model1d.conditionOnFirst;
w.nFree=fitDiagnostics_model1d.nFree;
w.nEff=numel(y)-double(conditioned);
w.inferenceDiagnostics=growthInferenceValidity(y,conditioned,flag1,method1,dist1,w.P_model1d,fval);
if w.inferenceDiagnostics.nearZeroShape
    warning('GrowthPredict:NearZeroShape', ...
        'Window %d: Richards a is near zero. Check identifiability before interpreting parameters.',i);
end
if ~w.inferenceDiagnostics.fitEligible
    return
end
w.fvalAdjustAICc=growthAICcCountAdjustment(method1,w.data1(:,2),conditioned);
[w.AICc,w.part1,w.part2,w.numparams,w.nEff]=getAICc(method1,dist1,flag1, ...
    conditioned,fval,numel(y),w.fvalAdjustAICc,w.nFree);
if ~w.inferenceDiagnostics.bootstrapEligible, return, end

w.poissonFallback=false;
w.dist1_boot=dist1;
w.d=1; w.var1=NaN; w.dispInfo=[];
if method1==0
    switch dist1
        case 0
            [w.var1,usable]=growthGaussianVariance(w.fitcurve_model1d-w.data1(:,2),w.nEff,w.nFree);
            if ~usable
                w.inferenceDiagnostics.status='INVALID_RESIDUAL_VARIANCE';
                w.inferenceDiagnostics.bootstrapEligible=false;
                w.inferenceDiagnostics.forecastEligible=false;
                return
            end
            w.factor1=sqrt(w.var1);
        case 1
            w.factor1=1;
        case 2
            [w.factor1,w.dispInfo]=estimatePearsonDispersion(w.data1(:,2), ...
                w.fitcurve_model1d,w.nFree,1,conditioned);
            if ~isfinite(w.factor1)
                warning('GrowthPredict:Dispersion',['Window %d: dispersion cannot be estimated ' ...
                    '(%d usable points for %d curve parameters). Using Poisson noise.'], ...
                    i,w.dispInfo.nUsed,w.nFree);
            end
            if ~isfinite(w.factor1) || w.factor1<=1
                w.poissonFallback=true;
                w.factor1=1;
                w.dist1_boot=1;
            end
        otherwise
            error('GrowthPredict:errorStructure','Least squares requires dist1 = 0, 1 or 2.');
    end
elseif method1==1
    w.dist1_boot=1;
    w.factor1=1;
else
    w.dist1_boot=method1;
    w.factor1=w.P_model1d(6);
    if method1==5, w.d=w.P_model1d(7); end
end

w.requested=M;
[w.fit_model1,w.forecast_model1,w.forecast_model12,w.Phatss_model1,w.bootLB,w.bootUB, ...
    w.f_model1_sims,w.timevect2,w.bootExitflag,w.bootFval,w.bootAttempts,w.bootAccepted,w.bootErrors] = ...
    growthBootstrapWindow(raw(:,1),w.P_model1d,w.fitcurve_model1d,fitDiagnostics_model1d, ...
    M,method1,w.dist1_boot,w.factor1,w.d,DT,flag1,horizon,starts,fitopts);
w.accepted=sum(w.bootAccepted);
w.retried=sum(~isnan(w.bootExitflag(:,2)));
if w.accepted~=M
    failureFile=fullfile(runPrefix,sprintf('failed-bootstrap-%d.mat',i));
    w.i=i; w.M=M; w.effectiveConditionOnFirst=conditioned;
    save(failureFile,'-struct','w','i','M','f_model1_sims','bootExitflag','bootFval','bootAttempts', ...
         'bootAccepted','bootErrors','effectiveConditionOnFirst','-mat');
    error('GrowthPredict:BootstrapIncomplete', ...
        'Window %d: %d of %d refits unresolved after retry. No intervals issued. See %s',i,M-w.accepted,M,failureFile);
end
w.inferenceDiagnostics=growthInferenceValidity(y,conditioned,flag1,method1,dist1, ...
    w.P_model1d,fval,w.f_model1_sims);
end
