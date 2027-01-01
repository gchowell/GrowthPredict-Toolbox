function   [AICcs,forecast_model1,scoresByHorizon,summaryByHorizon]=Run_Forecasting_GrowthModels(tstart1_pass,tend1_pass,windowsize1_pass,forecastingperiod_pass,options_pass,fitopts_pass)

% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>

% Fitting and forecasting model to epidemic data with quantified uncertainty
% See inference-status.csv for withheld windows. Returned trajectories are
% NaN if the final window is withheld. AICc and output rows keep their indices.
%
% Third and fourth outputs (optional): the forecast scores of the model and of
% the flat baseline (baselineForecast.m) at every horizon, one row per window,
% model and horizon (scoresByHorizon, written to
% performance-forecasting-byHorizon-*.csv; see forecastScoresByHorizon.m), and
% their averages over the windows (summaryByHorizon, written to
% performance-forecasting-summary-*.csv; see forecastSummaryByHorizon.m). The
% averaging window of the baseline is 1, the last observation; for daily data
% with a weekly reporting cycle pass struct('baselineWindow',7) as the last input.

close all

% Outputs, assigned here so that every return path has them.
AICcs=[];
forecast_model1=[];
scoresByHorizon=zeros(0,12);
summaryByHorizon=zeros(0,15);

% <============================================================================>
% <=================== Declare global variables ===============================>
% <============================================================================>

global method1 % Parameter estimation method

% <============================================================================>
% <=================== Load parameter values supplied by user =================>
% <============================================================================>

% Options: pass a function handle (e.g. @options_forecast_mpox) as the last input to use
% an options file other than options_forecast.m; omitted or [] -> @options_forecast.
if exist('options_pass','var')~=1 || isempty(options_pass)
    options_pass=@options_forecast;
end
if ~isa(options_pass,'function_handle')
    error('GrowthPredict:options','options_pass must be a function handle, e.g. @options_forecast.');
end

% A fifteenth optional output sets the averaging window for this dataset.
extraOptions = cell(1,double(nargout(options_pass) >= 15));
[cadfilename1_INP,caddisease_INP,datatype_INP, dist1_INP, numstartpoints_INP,M_INP,flag1_INP,model_name1_INP,fixI0_INP,getperformance_INP,forecastingperiod_INP,windowsize1_INP,tstart1_INP,tend1_INP,extraOptions{:}]=options_pass();

% Results are written to ./output; create it when missing.
if ~exist('./output','dir')
    mkdir('./output');
end
   
% <============================================================================>
% <================================ Datasets properties ==============================>
% <============================================================================>

cadfilename1=cadfilename1_INP;

DT=1;

caddisease=caddisease_INP;

datatype=datatype_INP;

% <=============================================================================>
% <=========================== Parameter estimation ============================>
% <=============================================================================>

%method1=0; % Type of estimation method: 0 = LSQ

d=1;

dist1=dist1_INP; %Define dist1 which is the type of error structure:

% LSQ=0,
% MLE Poisson=1,
% Pearson chi-squard=2,
% MLE (Neg Binomial)=3, with VAR=mean+alpha*mean;
% MLE (Neg Binomial)=4, with VAR=mean+alpha*mean^2;
% MLE (Neg Binomial)=5, with VAR=mean+alpha*mean^d;

numstartpoints=numstartpoints_INP; % Box-wide starts before the seed and its perturbations are added

numstartpoints_boot=1; % Box-wide start points for each bootstrap refit (a jittered copy of the best fit and the best fit itself are always added)

fitopts=struct('logscale',true,'useParallel',false); % optimizer settings, see fit_model.m

% Optional last input: a struct whose fields are added to (or replace) the optimizer
% settings above, e.g. struct('rBounds',[1e-3 50]) to set the interval of r (see fit_model.m).
if exist('fitopts_pass','var')==1 && ~isempty(fitopts_pass)
    if ~isstruct(fitopts_pass)
        error('GrowthPredict:fitopts','fitopts_pass must be a struct, e.g. struct(''rBounds'',[1e-3 50]).');
    end
    fitoptsNames=fieldnames(fitopts_pass);
    for kopt=1:numel(fitoptsNames)
        fitopts.(fitoptsNames{kopt})=fitopts_pass.(fitoptsNames{kopt});
    end
end

% Averaging window of the flat baseline the forecasts are compared with (baselineForecast.m):
% 1 = the last observation. It travels with the optional settings but is not an optimizer
% setting, so it is taken out of fitopts.
baselineWindow=1;
if ~isempty(extraOptions) && ~isempty(extraOptions{1})
    baselineWindow=extraOptions{1};
end
if isfield(fitopts,'baselineWindow')
    if ~isempty(fitopts.baselineWindow)
        baselineWindow=fitopts.baselineWindow;
    end
    fitopts=rmfield(fitopts,'baselineWindow');
end
if ~(isnumeric(baselineWindow) && isscalar(baselineWindow) && isfinite(baselineWindow) && baselineWindow>=1 && baselineWindow==fix(baselineWindow))
    error('GrowthPredict:baselineWindow','fitopts_pass.baselineWindow must be a positive integer.');
end

M=M_INP; % number of bootstrap realizations to characterize parameter uncertainty


% <==============================================================================>
% <============================== Growth model =====================================>
% <==============================================================================>

GGM=0;  % 0 = GGM
GLM=1;  % 1 = GLM
GRM=2;  % 2 = GRM
LM=3;   % 3 = LM
RICH=4; % 4 = Richards

flag1=flag1_INP; % Select the growth model

model_name1=model_name1_INP;

% <==================================================================================>
% <=============================== other parameters=======================================>
% <==================================================================================>

fixI0=fixI0_INP; % 0=Estimate the initial number of cases; 1 = Fix the initial number of cases according to the first data point in the time series


% <==============================================================================>
% <======================== Load epiemic data ========================================>
% <==============================================================================>

% Check if fileName ends with '.txt'
if ~endsWith(cadfilename1, '.txt', 'IgnoreCase', true)
    % Append '.txt' extension if not present
    cadfilename1 = strcat(cadfilename1, '.txt');
end

% Create full file path
fullFilePath = fullfile('./input', cadfilename1);

% Check if the file exists before attempting to load
if exist(fullFilePath, 'file') == 2
    % Load the file
    data = load(fullFilePath);
else
    % Display an error message if the file is not found
    error('File "%s" not found in the specified directory.', fullFilePath);
end


if isempty(data)
    error('The dataset is empty')
end

growthValidateTimeGrid(data);
[~,inputBase]=fileparts(cadfilename1);
if strncmpi(inputBase,'cumulative',10)

    data(:,2)=[data(1,2);diff(data(:,2))]; % Incidence curve

end

% <==============================================================================>
% <========================== Forecasting parameters ===================================>
% <==============================================================================>

getperformance=getperformance_INP; % flag or indicator variable (1/0) to calculate forecasting performance or not

if exist('forecastingperiod_pass','var')==1 & isempty(forecastingperiod_pass)==0

  forecastingperiod=forecastingperiod_pass; %forecast horizon (number of data points ahead)

else
    forecastingperiod=forecastingperiod_INP;

end

% <==================================================================================>
% <========================== Parameters of the rolling window analysis =========================>
% <==================================================================================>

if exist('tstart1_pass','var')==1 & isempty(tstart1_pass)==0

   tstart1=tstart1_pass;

else
    tstart1=tstart1_INP;

end

if exist('tend1_pass','var')==1 & isempty(tend1_pass)==0

    tend1=tend1_pass;
else
    tend1=tend1_INP;

end

if exist('windowsize1_pass','var')==1 & isempty(windowsize1_pass)==0

    windowsize1=windowsize1_pass;
else
    windowsize1=windowsize1_INP;
end



% <==================================================================================>
% ============================ Rolling window analysis=====================================>
% <==================================================================================>

param_rs=[];
param_as=[];
param_ps=[];
param_Ks=[];
param_I0s=[];
param_alphas=[];
param_ds=[];

MCSES=[];
% Monte Carlo standard errors of the reported interval limits and of SCI, from
% mcseResamples resamples of the bootstrap estimates of each window (quantileMCSE.m).
MCSE_LBs=[];
MCSE_UBs=[];
MCSE_SCIs=[];
mcseResamples=500;
SCIs=[];

% diagnostics per rolling window (see the block after the parameter estimates)
param_bootmedians=[];
estimOutsideCIs=[];
fracLBs=[];
fracUBs=[];
startAgreements=[];
startDiagnostics=zeros(0,8);
startDiagnosticNames='nAttempted,nConverged,nNearOptimal,convergenceRate,nearOptimalRate,agreementTolerance,attempts,inferiorAttempts';
bestFitOnBounds=[];

RMSECSS=[];
MSECSS=[];
MAECSS=[];
PICSS=[];
MISCSS=[];
RMSEFSS=[];
MSEFSS=[];
MAEFSS=[];
PIFSS=[];
MISFSS=[];

WISCSS=[];
WISFSS=[];

quantilescs=[];
quantilesfs=[];

if ~isscalar(M) || ~isfinite(M) || M<1 || fix(M)~=M
    error('GrowthPredict:BootstrapSize','B must be a positive integer.');
end
windowArgs=[tstart1 tend1 windowsize1 forecastingperiod];
if any(~isfinite(windowArgs)) || any(fix(windowArgs)~=windowArgs) || ...
        tstart1<1 || tend1<1 || windowsize1<3 || forecastingperiod<0
    error('GrowthPredict:windows','Use positive integer starts, at least three rows and a nonnegative integer horizon.');
end
if (tend1+windowsize1-1) > length(data(:,1))

    tend1= length(data(:,1))-windowsize1+1;
    disp('adjusting tend1');
end

if tstart1>tend1
 disp('incompatible tstart and tend values');
 return
end

AICcs=[];

useDefaultInitial=growthValidateWindows(data,tstart1,tend1,windowsize1,forecastingperiod,method1,fixI0,fitopts);
runPrefix=growthBeginRun('forecast',data,cadfilename1,caddisease,datatype,flag1,fixI0, ...
    method1,dist1,tstart1,tend1,windowsize1,forecastingperiod,M,numstartpoints,fitopts,baselineWindow,getperformance);
bootstrapStatus=zeros(tend1-tstart1+1,7);
requestedBootstrap = M*(tend1-tstart1+1);
attemptedBootstrap = 0;
acceptedBootstrap = 0;
% inferenceLog grows in window order, including withheld forecasts.

for i=tstart1:1:tend1  %rolling window analysis

    if (tend1-tstart1)>10
        close all
    end

    t_window=i:1:i+windowsize1-1;

    %calibration data
    datac=data(t_window,2);
    timevect1=DT*data(t_window,1);

    % calibration and future data
    data_all=data(i:end,2);
    timevect_all=DT*data(i:end,1);

    windowFile=strcat(runPrefix,'Forecast-growthModel-',cadfilename1,'-flag1-',num2str(flag1(1)),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(i),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-forecastingperiod-',num2str(forecastingperiod),'.mat');
    % A fresh window result separates numerical success from statistical validity.
    datalatest=data(i:end,1:2);
    w=growthAnalyzeWindow(data(t_window,1:2),i,fixI0,useDefaultInitial,flag1,method1, ...
        dist1,numstartpoints,M,numstartpoints_boot,DT,forecastingperiod,fitopts,runPrefix);
    inferenceDiagnostics=w.inferenceDiagnostics;
    inferenceStatus=inferenceDiagnostics.status;
    inferenceEligible=inferenceDiagnostics.forecastEligible;
    index=i-tstart1+1;
    inferenceLog(index)=inferenceDiagnostics;
    conditioned=inferenceDiagnostics.conditionOnFirst;
    effectiveConditionOnFirst=conditioned;
    exitflag_model1d=w.exitflag_model1d;
    fval=w.fval; AICc=w.AICc; part1=w.part1; part2=w.part2;
    numparams=w.numparams; nEff=w.nEff;
    AICcs(end+1,1:5)=[i AICc part1 part2 numparams];
    attemptedBootstrap=attemptedBootstrap+w.requested;
    accepted=w.accepted; retried=w.retried;
    acceptedBootstrap=acceptedBootstrap+accepted;
    bootstrapStatus(index,:)=[i exitflag_model1d conditioned w.requested accepted retried w.requested-accepted];
    bootExitflag=w.bootExitflag; bootFval=w.bootFval; bootAttempts=w.bootAttempts;
    bootAccepted=w.bootAccepted; bootErrors=w.bootErrors; f_model1_sims=w.f_model1_sims;
    P_model1d=w.P_model1d;
    if ~inferenceEligible
        warning('GrowthPredict:InferenceUnavailable', ...
            'Window %d: %s. No model intervals or forecast issued.',i,inferenceStatus);
        % Retain fitted points only if the observed model remains estimable.
        if ~inferenceDiagnostics.fitEligible, P_model1d=NaN(1,7); end
        fitDiagnostics_model1d=struct();
        fitcurve_model1d=NaN(windowsize1,1);
        if isfield(w,'fitDiagnostics_model1d')
            fitDiagnostics_model1d=w.fitDiagnostics_model1d;
            if inferenceDiagnostics.fitEligible, fitcurve_model1d=w.fitcurve_model1d; end
        end
        timevect2=[timevect1;timevect1(end)+DT*(1:forecastingperiod)'];
        data1=data(t_window,1:2);
        fit_model1=NaN(windowsize1,M);
        forecast_model1=NaN(numel(timevect2),M);
        forecast_model12=NaN(numel(timevect2),20*M);
        point_model1=NaN(numel(timevect2),1);
        Phatss_model1=NaN(M,7);
        quantilesc=NaN(windowsize1,23);
        quantilesf=NaN(forecastingperiod,23);
        quantilescs=[quantilescs;quantilesc];
        quantilesfs=[quantilesfs;quantilesf];
        param_r=[P_model1d(1) NaN NaN]; param_rs(end+1,1:3)=param_r;
        param_p=[P_model1d(2) NaN NaN]; param_ps(end+1,1:3)=param_p;
        param_a=[P_model1d(3) NaN NaN]; param_as(end+1,1:3)=param_a;
        param_K=[P_model1d(4) NaN NaN]; param_Ks(end+1,1:3)=param_K;
        param_I0=[P_model1d(5) NaN NaN]; param_I0s(end+1,1:3)=param_I0;
        param_alpha=[P_model1d(6) NaN NaN]; param_alphas(end+1,1:3)=param_alpha;
        param_d=[P_model1d(7) NaN NaN]; param_ds(end+1,1:3)=param_d;
        param_bootmedians(end+1,1:7)=NaN; estimOutsideCIs(end+1,1:7)=NaN;
        fracLBs(end+1,1:7)=NaN; fracUBs(end+1,1:7)=NaN;
        bestFitOnBounds(end+1,1:7)=NaN; MCSES(end+1,1:7)=NaN;
        MCSE_LBs(end+1,1:7)=NaN; MCSE_UBs(end+1,1:7)=NaN;
        MCSE_SCIs(end+1,1:7)=NaN; SCIs(end+1,1:7)=NaN;
        startAgreements(end+1,1)=NaN;
        startDiagnostics(end+1,:)=NaN(1,8);
        if isfield(w,'fitDiagnostics_model1d')
            fd=w.fitDiagnostics_model1d;
            startAgreements(end)=fd.startAgreement;
            startDiagnostics(end,:)=[fd.nAttempted fd.nConverged fd.nNearOptimal fd.convergenceRate ...
                fd.nearOptimalRate fd.agreementTolerance fd.attempts fd.inferiorAttempts];
            clear fd
        end
        RMSECSS(end+1,1)=NaN; MSECSS(end+1,1)=NaN; MAECSS(end+1,1)=NaN;
        PICSS(end+1,1)=NaN; MISCSS(end+1,1)=NaN; WISCSS(end+1,1)=NaN;
        if forecastingperiod>0
            RMSEFSS(end+1,1)=NaN; MSEFSS(end+1,1)=NaN; MAEFSS(end+1,1)=NaN;
            PIFSS(end+1,1)=NaN; MISFSS(end+1,1)=NaN; WISFSS(end+1,1)=NaN;
            [scoresByHorizon_model1,baseline_model1,byHorizonColumns]= ...
                forecastScoresByHorizon(data1,datalatest,[],[],forecastingperiod,baselineWindow);
            scoresByHorizon=[scoresByHorizon;[repmat(i,size(scoresByHorizon_model1,1),1) scoresByHorizon_model1]];
        end
        if forecastingperiod==0, baseline_model1=[]; scoresByHorizon_model1=[]; end
        % Save an explicit list so an earlier window's estimates cannot leak.
        save(windowFile,'-mat','i','data','data1','datalatest','data_all','datac','t_window', ...
            'timevect1','timevect2','timevect_all','DT','runPrefix','cadfilename1','caddisease','datatype', ...
            'tstart1','tend1','windowsize1','forecastingperiod','flag1','model_name1','fixI0','method1', ...
            'dist1','numstartpoints','numstartpoints_boot','M','getperformance','effectiveConditionOnFirst', ...
            'AICc','AICcs','part1','part2','numparams','nEff','exitflag_model1d','fval','fitDiagnostics_model1d', ...
            'inferenceEligible','inferenceStatus','inferenceDiagnostics','bootExitflag','bootFval', ...
            'bootAttempts','bootAccepted','bootErrors','f_model1_sims','fit_model1','forecast_model1', ...
            'forecast_model12','point_model1','Phatss_model1','P_model1d','fitcurve_model1d','quantilesc','quantilesf', ...
            'param_r','param_p','param_a','param_K','param_I0','param_alpha','param_d','param_rs','param_ps', ...
            'param_as','param_Ks','param_I0s','param_alphas','param_ds','startDiagnostics','startDiagnosticNames', ...
            'scoresByHorizon','baseline_model1','baselineWindow','scoresByHorizon_model1');
        clear w
        continue
    end

    % Preserve the established MAT field names and the original plotting path.
    data1=w.data1; datac=data1(:,2); I0=datac(1); params0=w.params0;
    residual_model1=w.residual_model1; fitcurve_model1d=w.fitcurve_model1d;
    forecastcurve_model1=w.forecastcurve_model1; timevect2=w.timevect2;
    initialguess=w.initialguess; fitDiagnostics_model1d=w.fitDiagnostics_model1d;
    nFree=w.nFree; fvalAdjustAICc=w.fvalAdjustAICc; poissonFallback=w.poissonFallback;
    factor1=w.factor1; d=w.d; var1=w.var1; dispInfo=w.dispInfo;
    if method1>=3, alpha=P_model1d(6); end
    dist1_boot=w.dist1_boot;
    fit_model1=w.fit_model1; forecast_model1=w.forecast_model1; forecast_model12=w.forecast_model12;
    Phatss_model1=w.Phatss_model1; bootLB=w.bootLB; bootUB=w.bootUB;
    clear w


    % <==================================================================================================>
    % <========== Get forecast performance metrics for the model (if getperformance=1) =====================================>
    % <==================================================================================================>

    if 1

        % Point forecast scored by MAE, MSE and RMSE: the issued predictive median

        % (median of the trajectories with observation noise, zero where negative), as

        % in QuantDiffForecast. forecast_model1, the model trajectories without

        % observation noise, is kept for the model_median column of the trajectory file.

        point_model1=growthPointForecast(forecast_model12);


        [RMSECS_model1 MSECS_model1 MAECS_model1  PICS_model1 MISCS_model1 RMSEFS_model1 MSEFS_model1 MAEFS_model1 PIFS_model1 MISFS_model1]=computeforecastperformance(data1,datalatest,point_model1,forecast_model12,forecastingperiod);

        [WISC_model1,WISFS_model1]=computeWIS(data1,datalatest,forecast_model12,forecastingperiod);

        % store metrics for calibration
        RMSECSS=[RMSECSS;[RMSECS_model1(end,end)]];
        MSECSS=[MSECSS;[MSECS_model1(end,end)]];
        MAECSS=[MAECSS;[MAECS_model1(end,end)]];
        PICSS=[PICSS;[PICS_model1(end,end)]];
        MISCSS=[MISCSS;[MISCS_model1(end,end)]];

        WISCSS=[WISCSS;[WISC_model1(end,end)]];

        % store metrics for short-term forecasts
        if forecastingperiod>0 && isempty(RMSEFS_model1)==0

            RMSEFSS=[RMSEFSS;[RMSEFS_model1(end,end)]];
            MSEFSS=[MSEFSS;[MSEFS_model1(end,end)]];
            MAEFSS=[MAEFSS;[MAEFS_model1(end,end)]];
            PIFSS=[PIFSS;[PIFS_model1(end,end)]];
            MISFSS=[MISFSS;[MISFS_model1(end,end)]];

            WISFSS=[WISFSS;[WISFS_model1(end,end)]];

            % Scores of every horizon, next to those of the flat baseline (model 0), which
            % is built from the observations of this window and scored on the same targets.
            [scoresByHorizon_model1,baseline_model1,byHorizonColumns]=forecastScoresByHorizon(data(t_window,1:2),datalatest,point_model1,forecast_model12,forecastingperiod,baselineWindow);

            scoresByHorizon=[scoresByHorizon;[i+zeros(size(scoresByHorizon_model1,1),1) scoresByHorizon_model1]];

        end

    end

    % <==================================================================================================>
    % <========== Compute quantiles of the calibration and forecasting periods and store ================>
    % <==================================================================================================>

    [quantilesc,quantilesf]=computeQuantiles(data1,forecast_model12,forecastingperiod);

    quantilescs=[quantilescs;quantilesc];

    quantilesfs=[quantilesfs;quantilesf];


    % <========================================================================================>
    % <================================ Parameter estimates =========================================>
    % <========================================================================================>


    % Point estimate = fit to the observed data (P_model1d); the 95% CI is the 2.5-97.5%
    % percentile range of the bootstrap refits. (Before November 2026 the point estimate
    % was the bootstrap median; the medians are kept in param_bootmedians.)
    param_r=[P_model1d(1) quantile(Phatss_model1(:,1),0.025) quantile(Phatss_model1(:,1),0.975)];
    param_p=[P_model1d(2) quantile(Phatss_model1(:,2),0.025) quantile(Phatss_model1(:,2),0.975)];

    param_a=[P_model1d(3) quantile(Phatss_model1(:,3),0.025) quantile(Phatss_model1(:,3),0.975)];
    param_K=[P_model1d(4) quantile(Phatss_model1(:,4),0.025) quantile(Phatss_model1(:,4),0.975)];

    param_I0=[P_model1d(5) quantile(Phatss_model1(:,5),0.025) quantile(Phatss_model1(:,5),0.975)];

    param_alpha=[P_model1d(6) quantile(Phatss_model1(:,6),0.025) quantile(Phatss_model1(:,6),0.975)];

    param_d=[P_model1d(7) quantile(Phatss_model1(:,7),0.025) quantile(Phatss_model1(:,7),0.975)];

    % <========================================================================================>
    % <=========================== Diagnostics of the estimates ===============================>
    % <========================================================================================>

    paramlabels1={'r','p','a','K','I0','alpha','d'};

    % A best fit on a bound means the bound, not the data, determined that estimate.
    bestFitOnBound=fitDiagnostics_model1d.atLB | fitDiagnostics_model1d.atUB;

    if any(bestFitOnBound)
        warning('GrowthPredict:BestFitOnBound',['Window %d: the fitted value of %s is on its parameter bound ' ...
            '(bounds are set in fit_model.m from the data).'],i,strjoin(paramlabels1(bestFitOnBound),', '))
    end

    param_bootmedian=median(Phatss_model1,1);

    % A fitted value outside its own bootstrap interval signals bootstrap bias (often an
    % estimate on a bound or along a ridge), not a coding error: inspect the fit.
    estimOutsideCI=(P_model1d(:)'<quantile(Phatss_model1,0.025,1)) | (P_model1d(:)'>quantile(Phatss_model1,0.975,1));

    if any(estimOutsideCI)
        warning('GrowthPredict:EstimateOutsideCI',['Window %d: the fitted value of %s lies outside its bootstrap 95%% interval. ' ...
            'Inspect the fit before reporting.'],i,strjoin(paramlabels1(estimOutsideCI),', '))
    end

    % Share of bootstrap estimates sitting on the optimizer bounds (NaN for fixed parameters).
    % A large share means the interval is set by the box rather than by the data.
    [fracLB,fracUB]=boundHitFractions(Phatss_model1,bootLB,bootUB);

    boundLimited=(fracLB>0.05) | (fracUB>0.05);

    if any(boundLimited)
        warning('GrowthPredict:BoundLimited',['Window %d: more than 5%% of the bootstrap estimates of %s are on a parameter bound; ' ...
            'the confidence interval is limited by the bounds set in fit_model.'],i,strjoin(paramlabels1(boundLimited),', '))
    end

    if fitDiagnostics_model1d.nConverged==1 && fitDiagnostics_model1d.nAttempted>1
        warning('GrowthPredict:SingleConvergedStart', ...
            'Window %d: just 1 of %d starts converged. Agreement is undefined.',i,fitDiagnostics_model1d.nAttempted)
    end
    if fitDiagnostics_model1d.startAgreement<0.5
        warning('GrowthPredict:StartAgreement',['Window %d: only %.0f%% of the converged optimizer starts reached the best objective value; ' ...
            'the likelihood surface may be multimodal. Consider increasing numstartpoints.'],i,100*fitDiagnostics_model1d.startAgreement)
    end

    param_bootmedians=[param_bootmedians; param_bootmedian];
    estimOutsideCIs=[estimOutsideCIs; double(estimOutsideCI)];
    fracLBs=[fracLBs; fracLB];
    fracUBs=[fracUBs; fracUB];
    startAgreements=[startAgreements; fitDiagnostics_model1d.startAgreement];
    startDiagnostics(end+1,:)=[fitDiagnostics_model1d.nAttempted fitDiagnostics_model1d.nConverged ...
        fitDiagnostics_model1d.nNearOptimal fitDiagnostics_model1d.convergenceRate ...
        fitDiagnostics_model1d.nearOptimalRate fitDiagnostics_model1d.agreementTolerance ...
        fitDiagnostics_model1d.attempts fitDiagnostics_model1d.inferiorAttempts];
    bestFitOnBounds=[bestFitOnBounds; double(bestFitOnBound)];


    % Standard error of the bootstrap MEAN (the only column before v1.2.0, kept


    % for reference): it is not the precision of the reported interval.


    MCSE=std(Phatss_model1,0,1)/sqrt(M);



    % Monte Carlo standard errors of the interval limits and of SCI.


    [MCSE_LB,MCSE_UB,MCSE_SCI]=quantileMCSE(Phatss_model1,mcseResamples);
    % Span of each interval in decades; NaN unless both limits are positive.
    param_LBs=[param_r(2) param_p(2) param_a(2) param_K(2) param_I0(2) param_alpha(2) param_d(2)];
    param_UBs=[param_r(3) param_p(3) param_a(3) param_K(3) param_I0(3) param_alpha(3) param_d(3)];
    SCI=growthIntervalLogWidth(param_LBs,param_UBs);
    param_rs=[param_rs; param_r];
    param_as=[param_as; param_a];
    param_ps=[param_ps; param_p];
    param_Ks=[param_Ks; param_K];
    param_I0s=[param_I0s; param_I0];
    param_alphas=[param_alphas; param_alpha];
    param_ds=[param_ds; param_d];


    MCSES=[MCSES;MCSE];


    MCSE_LBs=[MCSE_LBs;MCSE_LB];


    MCSE_UBs=[MCSE_UBs;MCSE_UB];


    MCSE_SCIs=[MCSE_SCIs;MCSE_SCI];
    SCIs=[SCIs;SCI];

    cad1=strcat('r=',num2str(param_r(end,1),2),' (95% CI:',num2str(param_r(end,2),2),',',num2str(param_r(end,3),2),')');
    cad2=strcat('p=',num2str(param_p(end,1),2),' (95% CI:',num2str(param_p(end,2),2),',',num2str(param_p(end,3),2),')');

    cad3=strcat('a=',num2str(param_a(end,1),2),' (95% CI:',num2str(param_a(end,2),2),',',num2str(param_a(end,3),2),')');
    cad4=strcat('K=',num2str(param_K(end,1),2),' (95% CI:',num2str(param_K(end,2),2),',',num2str(param_K(end,3),2),')');

    cad5=strcat('alpha=',num2str(param_alpha(end,1),2),' (95% CI:',num2str(param_alpha(end,2),2),',',num2str(param_alpha(end,3),2),')');

    cad6=strcat('d=',num2str(param_d(end,1),2),' (95% CI:',num2str(param_d(end,2),2),',',num2str(param_d(end,3),2),')');


    % Plot results

    LB1=quantile(forecast_model12',0.025)';
    LB1=(LB1>=0).*LB1;

    UB1=quantile(forecast_model12',0.975)';
    UB1=(UB1>=0).*UB1;

    median1=median(forecast_model12,2);

    if 1


        % <========================================================================================>
        % <======================= Plot empirical distributions of the parameters ========================>
        % <========================================================================================>

        figure(100+i)
        subplot(2,4,1)
        hist(Phatss_model1(:,1))
        hold on

        line2=[param_r(1,2) 10;param_r(1,3) 10];
        line1=plot(line2(:,1),line2(:,2),'r--');
        set(line1,'LineWidth',2)
        addEstimateLine(param_r(1,1)); % fitted estimate (black dashed line)

        xlabel('r')
        ylabel('Frequency')

        set(gca,'FontSize',GetAdjustedFontSize);
        setParameterTitle('r',param_r(1,1:3)); % two lines, sized to the panel
        set(gcf,'color','white')

        subplot(2,4,2)
        hist(Phatss_model1(:,2))
        hold on

        line2=[param_p(1,2) 10;param_p(1,3) 10];
        line1=plot(line2(:,1),line2(:,2),'r--');
        set(line1,'LineWidth',2)
        addEstimateLine(param_p(1,1)); % fitted estimate (black dashed line)

        xlabel('p')
        ylabel('Frequency')

        set(gca,'FontSize',GetAdjustedFontSize);
        setParameterTitle('p',param_p(1,1:3)); % two lines, sized to the panel
        set(gcf,'color','white')

        subplot(2,4,3)

        hist(Phatss_model1(:,3))
        hold on

        line2=[param_a(1,2) 10;param_a(1,3) 10];
        line1=plot(line2(:,1),line2(:,2),'r--');
        set(line1,'LineWidth',2)
        addEstimateLine(param_a(1,1)); % fitted estimate (black dashed line)

        xlabel('a')
        ylabel('Frequency')

        set(gca,'FontSize',GetAdjustedFontSize);
        setParameterTitle('a',param_a(1,1:3)); % two lines, sized to the panel
        set(gcf,'color','white')

        subplot(2,4,4)
        hist(Phatss_model1(:,4))
        hold on

        line2=[param_K(1,2) 10;param_K(1,3) 10];
        line1=plot(line2(:,1),line2(:,2),'r--');
        set(line1,'LineWidth',2)
        addEstimateLine(param_K(1,1)); % fitted estimate (black dashed line)

        xlabel('K')
        ylabel('Frequency')

        set(gca,'FontSize',GetAdjustedFontSize);
        setParameterTitle('K',param_K(1,1:3)); % two lines, sized to the panel
        set(gcf,'color','white')


        % <========================================================================================>
        % <================================ Plot model fit and forecast ======================================>
        % <========================================================================================>

        subplot(2,4,[5 6 7 8])

        plot(timevect2,forecast_model12,'c')
        hold on

        % plot 95% PI


        line1=plot(timevect2,median1,'r-');
        set(line1,'LineWidth',2)

        hold on
        line1=plot(timevect2,LB1,'r--');
        set(line1,'LineWidth',2)

        line1=plot(timevect2,UB1,'r--');
        set(line1,'LineWidth',2)

        % plot mean model fit

        color1=gray(8);
        line1=plot(timevect1,fit_model1,'color',color1(6,:));
        set(line1,'LineWidth',1)

        line1=plot(timevect2,median1,'r-');
        set(line1,'LineWidth',2)

        % plot the data

        line1=plot(timevect_all,data_all,'bo');
        set(line1,'LineWidth',2)

        line2=[timevect1(end) 0;timevect1(end) max(quantile(forecast_model12',0.975))*1.5];

        if forecastingperiod>0
            line1=plot(line2(:,1),line2(:,2),'k--');
            set(line1,'LineWidth',2)
        end

        axis([timevect1(1) timevect2(end) 0 max(quantile(forecast_model12',0.975))*1.5])

        xlabel('Time')
        ylabel(strcat(caddisease,{' '},datatype))

        set(gca,'FontSize',GetAdjustedFontSize)
        set(gcf,'color','white')

        title(model_name1)
    end


    % <=========================================================================================>
    % <================================ Save short-term forecast results ==================================>
    % <=========================================================================================>

    save(windowFile,'-mat')

end % rolling window analysis

data1 = [timevect1 datac];

% Forecast scores averaged over the windows, by model and horizon (empty without scored forecasts)
[summaryByHorizon,summaryByHorizonColumns]=forecastSummaryByHorizon(scoresByHorizon,forecastingperiod);


%save model parameters from tstart1 to tend1
save(strcat(runPrefix,'parameters-growthModel-',cadfilename1,'-flag1-',num2str(flag1(1)),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-forecastingperiod-',num2str(forecastingperiod),'.mat'), 'param_rs', 'param_as', 'param_ps', 'param_Ks', 'param_I0s', 'param_alphas', 'param_ds', 'param_bootmedians', 'estimOutsideCIs', 'fracLBs', 'fracUBs', 'startAgreements', 'startDiagnostics', 'startDiagnosticNames', 'bestFitOnBounds','-mat')

%save calibration performance metrics from tstart1 to tend1 (AICc, MSE,
%MAE, coverage 95% PI, MIS, WIS)
save(strcat(runPrefix,'performanceCalibration-growthModel-',cadfilename1,'-flag1-',num2str(flag1(1)),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-forecastingperiod-',num2str(forecastingperiod),'.mat'),'AICcs','RMSECSS', 'MSECSS', 'MAECSS', 'PICSS','MISCSS','WISCSS','-mat')

%save quantiles of the model fits from tstart1 to tend1
save(strcat(runPrefix,'QuantilesCalibration-growthModel-',cadfilename1,'-flag1-',num2str(flag1(1)),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-forecastingperiod-',num2str(forecastingperiod),'.mat'),'quantilescs','-mat')

% <=====================================================================================================>
% <============================== Save file with AIC metrics ===========================================>
% <=====================================================================================================>

%[i AICc part1 part2 numparams]];

T = growthAICcTable(AICcs);
writetable(T,strcat(runPrefix,'AICcs-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))


if forecastingperiod>0

    %save forecasting performance metrics from tstart1 to tend1 (AICc, MSE,
    %MAE, coverage 95% PI, MIS, WIS)
    save(strcat(runPrefix,'performanceForecasting-growthModel-',cadfilename1,'-flag1-',num2str(flag1(1)),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-forecastingperiod-',num2str(forecastingperiod),'.mat'),'RMSEFSS', 'MSEFSS', 'MAEFSS', 'PIFSS','MISFSS','WISFSS','-mat')

    %save quantiles of the model forecasts from tstart1 to tend1
    save(strcat(runPrefix,'QuantilesForecastingPerformance-growthModel-',cadfilename1,'-flag1-',num2str(flag1(1)),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-forecastingperiod-',num2str(forecastingperiod),'.mat'),'quantilesfs','-mat')

end


% <=============================================================================================>
% <================= Save csv file with parameters from rolling window analysis ====================================>
% <=============================================================================================>


if method1==3 || method1==4  %save parameter alpha. VAR=mean+alpha*mean; VAR=mean+alpha*mean^2;

    rollparams=[(tstart1:1:tend1)' param_rs(:,1:end) param_ps(:,1:end) param_as(:,1:end) param_Ks(:,1:end) param_I0s(:,1:end) param_alphas(:,1:end)];
    T = array2table(rollparams);
    T.Properties.VariableNames(1:19) = {'time','r estimate','r LB','r UB','p estimate','p LB','p UB','a estimate','a LB','a UB','K0 estimate','K0 LB','K0 UB','I0 estimate','I0 LB','I0 UB','alpha estimate','alpha LB','alpha UB'};
    rollparams=[(tstart1:1:tend1)' SCIs(:,1:6)];
    T3 = array2table(rollparams);
    T3.Properties.VariableNames(1:7) = {'time','r SCI','p SCI','a SCI','K0 SCI','I0 SCI','alpha SCI'};
    

elseif method1==5

    rollparams=[(tstart1:1:tend1)' param_rs(:,1:end) param_ps(:,1:end) param_as(:,1:end) param_Ks(:,1:end) param_I0s(:,1:end) param_alphas(:,1:end) param_ds(:,1:end)];
    T = array2table(rollparams);
    T.Properties.VariableNames(1:22) = {'time','r estimate','r LB','r UB','p estimate','p LB','p UB','a estimate','a LB','a UB','K0 estimate','K0 LB','K0 UB','I0 estimate','I0 LB','I0 UB','alpha estimate','alpha LB','alpha UB','d estimate','d LB','d UB'};
    rollparams=[(tstart1:1:tend1)' SCIs(:,1:7)];
    T3 = array2table(rollparams);
    T3.Properties.VariableNames(1:8) = {'time','r SCI','p SCI','a SCI','K0 SCI','I0 SCI','alpha SCI','d SCI'};

else

    rollparams=[(tstart1:1:tend1)' param_rs(:,1:end) param_ps(:,1:end) param_as(:,1:end) param_Ks(:,1:end) param_I0s(:,1:end)];
    T = array2table(rollparams);
    T.Properties.VariableNames(1:16) = {'time','r estimate','r LB','r UB','p estimate','p LB','p UB','a estimate','a LB','a UB','K0 estimate','K0 LB','K0 UB','I0 estimate','I0 LB','I0 UB'};
    rollparams=[(tstart1:1:tend1)' SCIs(:,1:5)];
    T3 = array2table(rollparams);
    T3.Properties.VariableNames(1:6) = {'time','r SCI','p SCI','a SCI','K0 SCI','I0 SCI'};


end

writetable(T,strcat(runPrefix,'parameters-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

% Monte Carlo standard errors of the interval limits and of SCI, with the standard
% error of the bootstrap mean (see growthMCSEColumns.m for the columns).
[mcseValues,mcseNames]=growthMCSEColumns((tstart1:1:tend1)',5+(method1==3 || method1==4)+2*(method1==5),MCSE_LBs,MCSE_UBs,MCSE_SCIs,MCSES,M,mcseResamples);
mcseValues(:,end-1)=bootstrapStatus(:,4);
mcseValues(~[inferenceLog.bootstrapEligible]',end)=0;
T2 = array2table(mcseValues);
T2.Properties.VariableNames = mcseNames;

writetable(T2,strcat(runPrefix,'MCSES-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

writetable(T3,strcat(runPrefix,'SCIS-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

% <=============================================================================================>
% <============ Save csv file with the diagnostics of the rolling window analysis ==============>
% <=============================================================================================>
% startAgreement is conditional on convergence. The appended rates divide
% by the attempted starts of the last search batch. Preserve columns 1:37.
% boot median: median of the bootstrap refits (the point estimate reported until November 2026).
% frac at LB / UB: share of bootstrap estimates on the lower / upper bound (NaN = parameter fixed).
% outside CI: 1 when the point estimate lies outside its bootstrap 95% CI.
% best fit on bound: 1 when the point estimate sits on its lower or upper bound.

diaglabels1={'r','p','a','K0','I0','alpha','d'};
diagnames1=[{'time','startAgreement'}, ...
    cellfun(@(s) [s ' boot median'],diaglabels1,'UniformOutput',false), ...
    cellfun(@(s) [s ' frac at LB'],diaglabels1,'UniformOutput',false), ...
    cellfun(@(s) [s ' frac at UB'],diaglabels1,'UniformOutput',false), ...
    cellfun(@(s) [s ' outside CI'],diaglabels1,'UniformOutput',false), ...
    cellfun(@(s) [s ' best fit on bound'],diaglabels1,'UniformOutput',false), ...
    strsplit(startDiagnosticNames,',')];

T4 = array2table([(tstart1:1:tend1)' startAgreements param_bootmedians fracLBs fracUBs estimOutsideCIs bestFitOnBounds startDiagnostics]);
T4.Properties.VariableNames = diagnames1;

writetable(T4,strcat(runPrefix,'diagnostics-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))
statusTable=array2table(bootstrapStatus,'VariableNames', ...
    {'time','observed_exitflag','condition_on_first','requested','accepted','retried','unresolved'});
writetable(statusTable,strcat(runPrefix,'bootstrap-status-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))


% <========================================================================================>
% <========================================================================================>
% <========================== Save csv file with calibration performance metrics ============================>
% <========================================================================================>
% <========================================================================================>

performanceC=[(tstart1:1:tend1)' zeros(length(MAECSS(:,1)),1)+windowsize1 MAECSS(:,1)  MSECSS(:,1) PICSS(:,1) WISCSS(:,1)];

T = array2table(performanceC);
T.Properties.VariableNames(1:6) = {'time','calibration_period','MAE','MSE','Coverage 95%PI','WIS'};
writetable(T,strcat(runPrefix,'performance-calibration-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

% <========================================================================================>
% <========================================================================================>
% <========================== Save csv file with forecasting performance metrics ============================>
% <========================================================================================>
% <========================================================================================>

if getperformance && forecastingperiod>0 && isempty(length(MAEFSS))==0

    performanceF=[(tstart1:1:tend1)' zeros(length(MAEFSS(:,1)),1)+forecastingperiod MAEFSS(:,1)  MSEFSS(:,1) PIFSS(:,1) WISFSS(:,1)];

    T = array2table(performanceF);
    T.Properties.VariableNames(1:6) = {'time','Horizon','MAE','MSE','Coverage 95%PI','WIS'};
    writetable(T,strcat(runPrefix,'performance-forecasting-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

end

% <========================================================================================>
% <====== Save csv files with the forecast scores of every horizon and the flat baseline ===>
% <========================================================================================>
% byHorizon: one row per window (time = window start), model (0 = flat baseline, 1 = growth
% model) and horizon. summary: the averages over the windows, by model and horizon.

if getperformance && forecastingperiod>0 && isempty(scoresByHorizon)==0

    T = array2table(scoresByHorizon);
    T.Properties.VariableNames(1:size(scoresByHorizon,2)) = [{'time'} byHorizonColumns];
    T.baseline_window = repmat(min(baselineWindow,windowsize1),height(T),1);
    T = addLeadScoreColumns(T,[scoresByHorizon(:,10) scoresByHorizon(:,10).^2 scoresByHorizon(:,11:12)], ...
        scoresByHorizon(:,[4 5 6 7]));
    writetable(T,strcat(runPrefix,'performance-forecasting-byHorizon-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

    T = array2table(summaryByHorizon);
    T.Properties.VariableNames(1:size(summaryByHorizon,2)) = summaryByHorizonColumns;
    writetable(T,strcat(runPrefix,'performance-forecasting-summary-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

end



%%%%%%


% Define a separator for clarity
separator = '<=============================================================================>';

% Display options_fit.m header
disp(separator);
growthFinishRun(runPrefix,inferenceLog);

disp('**************************** options_forecast.m ***********************************');
disp(separator);

% Display Datasets properties
disp('<================================ Datasets properties ========================>');
disp(separator);

fprintf('cadfilename1: %-30s\t(String) Name of the data file containing time-series data.\n', cadfilename1);
fprintf('caddisease:    %-30s\t(String) Name of the disease or subject related to the time-series data.\n', caddisease);
fprintf('datatype:      %-30s\t(String) Nature of the data (cases, deaths, hospitalizations, etc).\n', datatype);

disp(separator);

% Display Parameter estimation details
disp('<=========================== Parameter estimation ============================>');
disp(separator);

fprintf('method1:        %-20s\t(Method for optimization).\n', num2str(method1));
fprintf('dist1:          %-20s\t(Distribution used in the estimation).\n', num2str(dist1));
fprintf('numstartpoints: %-20s\t(Number of initial guesses for optimization).\n', num2str(numstartpoints));
fprintf('B:              %-20s\t(Number of bootstrap realizations for uncertainty).\n', num2str(M));

disp(separator);

% Display Growth model details
disp('<=========================== Growth model ====================================>');
disp(separator);

fprintf('flag1:       %-20s\t(Integer) Growth model to fit the time-series data.\n', num2str(flag1));
fprintf('model_name1: %-20s\t(String) Name of the model.\n', model_name1);
fprintf('fixI0:       %-20s\t(Boolean) Fix initial value in time-series (true/false).\n', num2str(fixI0));

disp(separator);

% Display Forecasting Parameters
disp('<============================================================================>');
disp('                          Forecasting Parameters                             ');
disp('<============================================================================>');

% Display getperformance
if getperformance
    performance_status = 'Enabled'; % Convert to a descriptive string
else
    performance_status = 'Disabled';
end
disp(['  - Forecasting Performance Metrics: ', performance_status]);

% Display forecastingperiod
disp(['  - Forecast Horizon: ', num2str(forecastingperiod), ' time units ahead']);

disp('<============================================================================>');

% Display Sliding window parameters
disp('<======================= Sliding window parameters ===========================>');
disp(separator);

fprintf('windowsize1: %-20s\t(Integer) Moving window size.\n', num2str(windowsize1));
fprintf('tstart11:    %-20s\t(Integer) Start time point for rolling window analysis.\n', num2str(tstart1));
fprintf('tend1:       %-20s\t(Integer) End time point for rolling window analysis.\n', num2str(tend1));

disp(separator);



% A completed run has resolved all requested datasets.
fprintf('\nRequested bootstrap datasets: %d\n', requestedBootstrap);
fprintf('Accepted bootstrap datasets: %d\n', acceptedBootstrap);
fprintf('Bootstrap datasets not attempted: %d\n', requestedBootstrap - attemptedBootstrap);
fprintf('Unresolved bootstrap datasets: %d\n\n', attemptedBootstrap - acceptedBootstrap);

% The saved summaries include each method's full set of scored windows.
% For the console comparison, match the same windows as the step WIS ratio.
if getperformance && ~isempty(summaryByHorizon)
    summaryModel=summaryByHorizon(summaryByHorizon(:,1)==1,:);
    if ~isempty(summaryModel)
        fprintf('Forecast scores by horizon. Step WIS means use paired windows. Relative WIS below 1 favors the model.\n');
        fprintf('  %7s %7s %12s %12s %14s %14s %16s\n','horizon','pairs','WIS (model)','WIS (base)','relative WIS','relative WIS','coverage 95% PI');
        fprintf('  %7s %7s %12s %12s %14s %14s %16s\n','','step h','at step h','at step h','at step h','steps 1 to h','model step h (%)');
        nPairs=zeros(size(summaryModel,1),1);
        for krow=1:size(summaryModel,1)
            lead=summaryModel(krow,2);
            rows=scoresByHorizon(:,3)==lead & isfinite(scoresByHorizon(:,12));
            modelStep=scoresByHorizon(rows & scoresByHorizon(:,2)==1,[1 12]);
            baseStep=scoresByHorizon(rows & scoresByHorizon(:,2)==0,[1 12]);
            [~,im,ib]=intersect(modelStep(:,1),baseStep(:,1));
            nPairs(krow)=numel(im);
            modelMean=NaN;
            baseMean=NaN;
            if nPairs(krow)>0
                modelMean=mean(modelStep(im,2));
                baseMean=mean(baseStep(ib,2));
            end
            fprintf('  %7d %7d %12.6g %12.6g %14.2f %14.2f %16.1f\n', ...
                lead,nPairs(krow),modelMean,baseMean,summaryModel(krow,12),summaryModel(krow,7),summaryModel(krow,13));
        end
        if ~any(nPairs)
            fprintf('  No paired WIS scores. Individual scores remain in the summary when available.\n');
        elseif any(nPairs<10)
            fprintf('  Some steps have fewer than 10 paired windows. Overlapping windows provide limited evidence of a difference.\n');
        end
        fprintf('\n');
    end
end
