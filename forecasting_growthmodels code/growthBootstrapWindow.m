function [fit_model1,forecast_model1,forecast_model12,Phatss_model1,bootLB,bootUB, ...
    f_model1_sims,timevect2,bootExitflag,bootFval,bootAttempts,bootAccepted,bootErrors] = ...
    growthBootstrapWindow(index,P,curve,diagnostics,M,method,dist,factor,d,DT,flag,horizon,starts,fitopts)
%GROWTHBOOTSTRAPWINDOW  Refit the same data on retry. Both runners use this path.
% Columns 1 and 2 of the status arrays are the ordinary fit and its optional
% retry. A NaN exit flag means no call. -Inf records a numerical exception.
% The caller checks bootAccepted before computing or publishing any summary.
conditioned=diagnostics.conditionOnFirst;
fitopts.LB=diagnostics.LB;
fitopts.UB=diagnostics.UB;
n=numel(index);
fit_model1=NaN(n,M);
forecast_model1=NaN(n+horizon,M);
forecast_model12=NaN(n+horizon,20*M);
Phatss_model1=NaN(M,7);
bootLB=NaN(M,7);
bootUB=NaN(M,7);
f_model1_sims=NaN(n,M);
bootExitflag=NaN(M,2);
bootFval=NaN(M,2);
bootAttempts=zeros(M,2);
bootAccepted=false(M,1);
bootErrors=repmat({''},M,2);
timevect2=[];
budgets=[starts max(3,starts)];
retryable={'GrowthPredict:fit_model:MaxAttemptsReached', ...
           'GrowthPredict:growthIncidenceCurve:InvalidTrajectory', ...
           'GrowthPredict:growthObjectiveValue:InvalidObjective', ...
           'GrowthPredict:growthObjectiveValue:ZeroCurve'};
cumfit=cumsum(curve(:));
for j=1:M
    y=AddErrorStructure(cumfit,1,dist,factor,d,conditioned);
    f_model1_sims(:,j)=y;
    seed=P;
    for pass=1:2
        refitOpts=fitopts;
        if pass==2
            % Retain explicit solver settings, including iteration limits.
            if ~isfield(refitOpts,'optimOptions') || isempty(refitOpts.optimOptions)
                refitOpts.optimOptions=struct();
            end
            if ~isfield(refitOpts.optimOptions,'FiniteDifferenceStepSize')
                refitOpts.optimOptions.FiniteDifferenceStepSize=1e-8;
            end
        end
        try
            [z,~,fit,fc,t,~,value,status,info]=fit_model([index(:) y],seed, ...
                double(conditioned),budgets(pass),DT,flag,horizon,refitOpts);
        catch ex
            if ~any(strcmp(ex.identifier,retryable)), rethrow(ex); end
            bootExitflag(j,pass)=-Inf;
            bootErrors{j,pass}=ex.identifier;
            continue
        end
        bootExitflag(j,pass)=status;
        bootFval(j,pass)=value;
        bootAttempts(j,pass)=info.attempts;
        if isfinite(status) && status>0 && all(isfinite([value;z(:);fit(:);fc(:)]))
            bootAccepted(j)=true;
            break
        end
        if isfinite(value) && all(isfinite(z(:))), seed=z; end
    end
    if ~bootAccepted(j), continue, end
    timevect2=t;
    bootLB(j,:)=info.effectiveLB;
    bootUB(j,:)=info.UB;
    fit_model1(:,j)=fit(:);
    forecast_model1(:,j)=fc(:);
    Phatss_model1(j,:)=z;
    if method==0
        noise=factor; power=0;
    else
        noise=z(6); power=z(7);
    end
    forecast_model12(:,20*(j-1)+(1:20))=AddErrorStructure(cumsum(fc(:)),20,dist,noise,power,conditioned);
end
end
