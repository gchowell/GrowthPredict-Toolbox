function [param_doubling,seq_doublingtimes,forecast_model1]=plotForecast_GrowthModels(tstart1_pass,tend1_pass,windowsize1_pass,forecastingperiod_pass,options_pass)

% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>

% Fitting model to epidemic data with quantified uncertainty

close all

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

[cadfilename1_INP,caddisease_INP,datatype_INP, dist1_INP, numstartpoints_INP,M_INP,flag1_INP,model_name1_INP,fixI0_INP,getperformance_INP2,forecastingperiod_INP,windowsize1_INP,tstart1_INP,tend1_INP]=options_pass();

% Results are written to ./output; create it when missing.
if ~exist('./output','dir')
    mkdir('./output');
end


% <============================================================================>
% <================================ Datasets properties ==============================>
% <============================================================================>

cadfilename1=cadfilename1_INP;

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

% % Define dist1 which is the type of error structure:
% switch method1
%
%     case 0
%
%         dist1=0; % Normnal distribution to model error structure
%
%         %dist1=2; % error structure type (Poisson=1; NB=2)
%
%         %factor1=1; % scaling factor for VAR=factor1*mean
%
%
%     case 3
%         dist1=3; % VAR=mean+alpha*mean;
%
%     case 4
%         dist1=4; % VAR=mean+alpha*mean^2;
%
%     case 5
%         dist1=5; % VAR=mean+alpha*mean^d;
%
% end

numstartpoints=numstartpoints_INP; % Number of initial guesses for optimization procedure using MultiStart

M=M_INP; % number of bootstrap realizations to characterize parameter uncertainty

% <==============================================================================>
% <============================== Growth model =====================================>
% <==============================================================================>

GGM=0;  % 0 = GGM
GLM=1;  % 1 = GLM
GRM=2;  % 2 = GRM
LM=3;   % 3 = LM
RICH=4; % 4 = Richards

flag1=flag1_INP; % Sequence of subepidemic growth models considered in epidemic trajectory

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

if length(cadfilename1)>=10 & strcmp('CUMULATIVE',upper(cadfilename1(1:10)))==1

    data(:,2)=[data(1,2);diff(data(:,2))]; % Incidence curve

end

% <==============================================================================>
% <========================== Forecasting parameters ===================================>
% <==============================================================================>

getperformance=getperformance_INP2; % flag or indicator variable (1/0) to calculate forecasting performance or not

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
% <============ Last window start: the same adjustment as in the runners ============>
% <==================================================================================>
% The runners move the last window start back when the series is too short for it and
% name the files they save with the adjusted value (see adjustLastWindowStart.m).

[tend1,tend1Adjusted]=adjustLastWindowStart(tend1,windowsize1,length(data(:,1)));

if tend1Adjusted
    fprintf('adjusting tend1 to %d: the last window of %d observations that fits in the series starts at that row\n',tend1,windowsize1);
end

if tstart1>tend1
    disp('incompatible tstart and tend values')
    param_doubling=[];
    seq_doublingtimes=[];
    forecast_model1=[];
    return
end

% <==================================================================================>
% ============================ Rolling window analysis=====================================>
% <==================================================================================>

param_rs2=[];
param_as2=[];
param_ps2=[];
param_Ks2=[];
param_I0s2=[];
param_alphas2=[];
param_ds2=[];

RMSECSS2=[];
MSECSS2=[];
MAECSS2=[];
PICSS2=[];
MISCSS2=[];
RMSEFSS2=[];
MSEFSS2=[];
MAEFSS2=[];
PIFSS2=[];
MISFSS2=[];

WISCSS2=[];
WISFSS2=[];

quantilescs2=[];
quantilesfs2=[];

% <=========================================================================================>
% <================================ Load short-term forecast results ==================================>
% <=========================================================================================>


% Layout of figure 400, one panel per window (see forecastPanelGrid.m).
[rows,cols]=forecastPanelGrid(length(tstart1:1:tend1));


cc1=1;

for i=tstart1:1:tend1  %rolling window analysis

    if (tend1-tstart1)>10

        % Many windows: close the figures of the previous windows, as before, but
        % keep figure 400, which gets one panel per window. (close all removed it
        % at every window, so it ended with the panel of the last window only.)
        openFigures=findobj(groot,'Type','figure');

        for kFigure=1:numel(openFigures)
            if ~isequal(get(openFigures(kFigure),'Number'),400)
                close(openFigures(kFigure))
            end
        end

    end

    % Resetting the array for quantiles
    combinedQuantiles = [];

    load(strcat('./output/Forecast-growthModel-',cadfilename1,'-flag1-',num2str(flag1(1)),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(i),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-forecastingperiod-',num2str(forecastingperiod),'.mat'))

    getperformance=getperformance_INP2; % flag or indicator variable (1/0) to calculate forecasting performance or not


    % <======================================================================================>
    % <======================= Plot parameter distributions and model fit and forecast ========================>
    % <======================================================================================>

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
    % <================================ Store parameter estimates =========================================>
    % <========================================================================================>

    param_rs2=[param_rs2; param_r];
    param_as2=[param_as2; param_a];
    param_ps2=[param_ps2; param_p];
    param_Ks2=[param_Ks2; param_K];
    param_I0s2=[param_I0s2; param_I0];
    param_alphas2=[param_alphas2; param_alpha];
    param_ds2=[param_ds2; param_d];

    % <========================================================================================>
    % <================================ Plot model fit and forecast ======================================>
    % <========================================================================================>

    subplot(2,4,[5 6 7 8])

    plot(timevect2,forecast_model12,'c')
    hold on

    % plot 95% PI

    LB1=quantile(forecast_model12',0.025)';
    LB1=(LB1>=0).*LB1;

    UB1=quantile(forecast_model12',0.975)';
    UB1=(UB1>=0).*UB1;

    median1=median(forecast_model12,2);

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

    % compute doubling times
    meandoublingtime=[];

    % Doubling times refer to the cumulative count of the series, so the cases
    % reported before the window are added (see getDoublingTimeCurve.m). Without
    % them the count restarts at every window.
    priorCumulative1=sum(max(data(1:i-1,2),0),'omitnan');

    doublingtimess=zeros(30,M)+NaN;

    maxd=1;

    for j=1:M

        [tds,C0data,curve,doublingtimes]=getDoublingTimeCurve(max(fit_model1(:,j),0),DT,0,priorCumulative1);
        
        doublingtimess(1:length(doublingtimes),j)=doublingtimes;

        if maxd<length(doublingtimes)
            maxd=length(doublingtimes);
        end

        meandoublingtime=[meandoublingtime;mean(doublingtimes)];
    end

    doublingtimess=doublingtimess(1:maxd,1:M);

    seq_doublingtimes=[];

    for j=1:maxd

        index1=find(~isnan(doublingtimess(j,:)));

        seq_doublingtimes=[seq_doublingtimes;[j mean(doublingtimess(j,index1)) quantile(doublingtimess(j,index1),0.025) quantile(doublingtimess(j,index1),0.975) length(index1)./M]];

    end

    seq_doublingtimes % [ith doubling, mean, 95%CI LB, 95%CI UB, prob. i_th doubling]

    % Mean doubling times
    dmean=mean(meandoublingtime,'omitnan'); % trajectories without a doubling are left out
    dLB=quantile(meandoublingtime,0.025);
    dUB=quantile(meandoublingtime,0.975);

    param_doubling=[dmean dLB dUB]

    % <=============================================================================================>
    % <============================== Save file with doubling time estimates =======================>
    % <=============================================================================================>

    T = array2table(seq_doublingtimes);
    T.Properties.VariableNames(1:5) = {'i_th doubling','db mean','db 95%CI LB','db 95% CI UB','prob. i_th doubling'};
    writetable(T,strcat('./output/doublingtimes-flag1-',num2str(flag1),'-tstart-',num2str(i),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))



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


    %

    if length(tstart1:1:tend1)>1

        figure(400)

        subplot(rows,cols,cc1)

        plot(timevect2,forecast_model12,'c')
        hold on

        % plot 95% PI

        LB1=quantile(forecast_model12',0.025)';
        LB1=(LB1>=0).*LB1;

        UB1=quantile(forecast_model12',0.975)';
        UB1=(UB1>=0).*UB1;

        median1=median(forecast_model12,2);

        line1=plot(timevect2,median1,'r-');
        set(line1,'LineWidth',2)

        hold on
        line1=plot(timevect2,LB1,'r--');
        set(line1,'LineWidth',2)

        line1=plot(timevect2,UB1,'r--');
        set(line1,'LineWidth',2)

        % plot median model fit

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

        %xlabel('Time')
        %ylabel(strcat(caddisease,{' '},datatype))

        set(gca,'FontSize',16)
        set(gcf,'color','white')

        cc1=cc1+1;
    end

    %


    if getperformance & forecastingperiod>0 & length(data_all)<windowsize1+forecastingperiod

        [length(data_all) windowsize1+forecastingperiod]
        'entro'
        warning('Length of time series data is too short to evaluate the forecasting period indicated in <forecastingperiod>. Consider setting <getperformance> to 0 in options_forecast.m or extending the length of the time series.')

        forecastdata=[[timevect_all(1:end);zeros(windowsize1+forecastingperiod-length(data_all),1)+NaN] [data_all(1:end);zeros(windowsize1+forecastingperiod-length(data_all),1)+NaN] median1 LB1 UB1];

        T = array2table(forecastdata);
        T.Properties.VariableNames(1:5) = {'time','data','median','LB','UB'};
        T = addForecastMedians(T,median(forecast_model1,2),true);
        writetable(T,strcat('./output/Forecast-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(i),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

    else

        if length(data_all)>=windowsize1+forecastingperiod
            forecastdata=[timevect_all(1:length(timevect1)+forecastingperiod) data_all(1:length(timevect1)+forecastingperiod) median1 LB1 UB1];
        else
            forecastdata=[[timevect_all(1:end);zeros(windowsize1+forecastingperiod-length(data_all),1)+NaN] [data_all(1:end);zeros(windowsize1+forecastingperiod-length(data_all),1)+NaN] median1 LB1 UB1];
        end

        T = array2table(forecastdata);
        T.Properties.VariableNames(1:5) = {'time','data','median','LB','UB'};
        T = addForecastMedians(T,median(forecast_model1,2),true);
        writetable(T,strcat('./output/Forecast-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(i),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

    end

    % Save quantiles of the model forecast

    % Label for quantile forecast
    quantNamesRanked = {'Q_0.010', 'Q_0.025', 'Q_0.050', 'Q_0.100', 'Q_0.150', 'Q_0.200', 'Q_0.250', 'Q_0.300', 'Q_0.350', 'Q_0.400', 'Q_0.450', 'Q_0.500', 'Q_0.550', 'Q_0.600', 'Q_0.650', 'Q_0.700', 'Q_0.750', 'Q_0.800', 'Q_0.850', 'Q_0.900', 'Q_0.950', 'Q_0.975', 'Q_0.990'};

    % Creating the combined quantile array and changing to table
    combinedQuantiles = [quantilesc; quantilesf];
    combinedQuantilesTable = array2table(combinedQuantiles, 'VariableNames', quantNamesRanked);

    % Exporting the quantile forecast file
    writetable(combinedQuantilesTable,strcat('./output/quantile-forecast-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(i),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'));



    % <========================================================================================>
    % <========================================================================================>
    %                                  Plots forecasting performance metrics over predicted horizon
    % <========================================================================================>
    % <========================================================================================>

    if 1

        if forecastingperiod>0 & getperformance

            figure(200+i)

            subplot(2,2,1)

            line1=plot(MAEFS_model1(:,1),MAEFS_model1(:,2),'k-o');
            set(line1,'LineWidth',4)
            hold on

            xlabel('Forecasting horizon')
            ylabel('MAE')
            hold on
            set(gca,'FontSize',GetAdjustedFontSize);
            set(gcf,'color','white')

            subplot(2,2,2)

            line1=plot(MSEFS_model1(:,1),MSEFS_model1(:,2),'k-o');
            set(line1,'LineWidth',4)
            hold on

            xlabel('Forecasting horizon')
            ylabel('MSE')
            hold on
            set(gca,'FontSize',GetAdjustedFontSize);
            set(gcf,'color','white')

            subplot(2,2,3)

            line1=plot(PIFS_model1(:,1),PIFS_model1(:,2),'k-o');
            set(line1,'LineWidth',4)
            hold on

            xlabel('Forecasting horizon')
            ylabel('Coverage rate of the 95% PI')
            hold on
            set(gca,'FontSize',GetAdjustedFontSize);
            set(gcf,'color','white')


            subplot(2,2,4)

            line1=plot(WISFS_model1(:,1),WISFS_model1(:,2),'k-o');
            set(line1,'LineWidth',4)
            hold on

            xlabel('Forecasting horizon')
            ylabel('WIS')
            hold on
            set(gca,'FontSize',GetAdjustedFontSize);
            set(gcf,'color','white')
        end

        % <==================================================================================================>
        % <================================ Store performance metrics ==============================================>
        % <==================================================================================================>

        % store metrics for calibration
        RMSECSS2=[RMSECSS2;[RMSECS_model1(end,end)]];
        MSECSS2=[MSECSS2;[MSECS_model1(end,end)]];
        MAECSS2=[MAECSS2;[MAECS_model1(end,end)]];
        PICSS2=[PICSS2;[PICS_model1(end,end)]];
        MISCSS2=[MISCSS2;[MISCS_model1(end,end)]];

        WISCSS2=[WISCSS2;[WISC_model1(end,end)]];

        % store metrics for short-term forecasts
        if forecastingperiod>0 & getperformance

            RMSEFSS2=[RMSEFSS2;[RMSEFS_model1(end,end)]];
            MSEFSS2=[MSEFSS2;[MSEFS_model1(end,end)]];
            MAEFSS2=[MAEFSS2;[MAEFS_model1(end,end)]];
            PIFSS2=[PIFSS2;[PIFS_model1(end,end)]];
            MISFSS2=[MISFSS2;[MISFS_model1(end,end)]];

            WISFSS2=[WISFSS2;[WISFS_model1(end,end)]];

        end

        % <==================================================================================================>
        % <====================== Store quantiles of the calibration and forecasting periods and store ============================>
        % <==================================================================================================>

        quantilescs2=[quantilescs2;quantilesc];

        quantilesfs2=[quantilesfs2;quantilesf];

        % Exporting the quantile forecasts
        quantNamesRanked = {'Q_0.010', 'Q_0.025', 'Q_0.050', 'Q_0.100', 'Q_0.150', 'Q_0.200', 'Q_0.250', 'Q_0.300', 'Q_0.350', 'Q_0.400', 'Q_0.450', 'Q_0.500', 'Q_0.550', 'Q_0.600', 'Q_0.650', 'Q_0.700', 'Q_0.750', 'Q_0.800', 'Q_0.850', 'Q_0.900', 'Q_0.950', 'Q_0.975', 'Q_0.990'};
    
        combinedQuantiles = [quantilesc; quantilesf];
        combinedQuantilesTable = array2table(combinedQuantiles, 'VariableNames', quantNamesRanked);
        
        writetable(combinedQuantilesTable,strcat('./output/quantile-flag1-',num2str(flag1),'-tstart-',num2str(i),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))
    


    end

end  % Rolling window analysis

if length(tstart1:1:tend1)>1

    figure(400)
    for c=1:cols
        subplot(rows,cols,(rows-1)*cols+c)
        xlabel('Time')
    end

    subplot(rows,cols,1)
    ylabel(strcat(caddisease,{' '},datatype))
    
end


% <==================================================================================================>
% <====================== Plot temporal variation of parameters from rolling window analysis ============================>
% <==================================================================================================>

if tend1>tstart1
    figure

    subplot(2,4,[1 2 3 4])

    plot(data(:,1),data(:,2),'ro-')
    xlabel('Time')
    ylabel('Cases')
    set(gca,'FontSize',GetAdjustedFontSize)
    set(gcf,'color','white')


    subplot(2,4,5)

    plot(tstart1:1:tend1,param_rs2(:,1),'ro-')
    hold on
    plot(tstart1:1:tend1,param_rs2(:,2),'b--')
    plot(tstart1:1:tend1,param_rs2(:,3),'b--')

    line1=plot(tstart1:1:tend1,smooth(param_rs2(:,1),5),'k--');
    set(line1,'LineWidth',3)


    ylabel('r')
    set(gca,'FontSize',GetAdjustedFontSize)
    set(gcf,'color','white')
    xlabel('Time')

    subplot(2,4,6)
    plot(tstart1:1:tend1,param_as2(:,1),'ro-')
    hold on
    plot(tstart1:1:tend1,param_as2(:,2),'b--')
    plot(tstart1:1:tend1,param_as2(:,3),'b--')

    line1=plot(tstart1:1:tend1,smooth(param_as2(:,1),5),'k--');
    set(line1,'LineWidth',3)

    ylabel('a')
    set(gca,'FontSize',GetAdjustedFontSize)
    set(gcf,'color','white')
    xlabel('Time')

    subplot(2,4,7)
    plot(tstart1:1:tend1,param_ps2(:,1),'ro-')
    hold on
    plot(tstart1:1:tend1,param_ps2(:,2),'b--')
    plot(tstart1:1:tend1,param_ps2(:,3),'b--')

    line1=plot(tstart1:1:tend1,smooth(param_ps2(:,1),5),'k--');
    set(line1,'LineWidth',3)


    ylabel('p')
    set(gca,'FontSize',GetAdjustedFontSize)
    set(gcf,'color','white')
    xlabel('Time')

    subplot(2,4,8)
    plot(tstart1:1:tend1,param_Ks2(:,1),'ro-')
    hold on
    plot(tstart1:1:tend1,param_Ks2(:,2),'b--')
    plot(tstart1:1:tend1,param_Ks2(:,3),'b--')

    line1=plot(tstart1:1:tend1,smooth(param_Ks2(:,1),5),'k--');
    set(line1,'LineWidth',3)

    ylabel('K')
    set(gca,'FontSize',GetAdjustedFontSize)
    set(gcf,'color','white')
    xlabel('Time')
end

% <=====================================================================================================>
% <============================== Save file with AIC metrics ===========================================>
% <=====================================================================================================>

%[i AICc part1 part2 numparams]];

T = growthAICcTable(AICcs);
writetable(T,strcat('./output/AICcs-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))


% <=============================================================================================>
% <================= Save csv file with parameters from rolling window analysis ====================================>
% <=============================================================================================>
if method1==3 || method1==4  %save parameter alpha. VAR=mean+alpha*mean; VAR=mean+alpha*mean^2;

    rollparams=[(tstart1:1:tend1)' param_rs(:,1:end) param_ps(:,1:end) param_as(:,1:end) param_Ks(:,1:end) param_I0s(:,1:end) param_alphas(:,1:end)];
    T = array2table(rollparams);
    T.Properties.VariableNames(1:19) = {'time','r estimate','r LB','r UB','p estimate','p LB','p UB','a estimate','a LB','a UB','K0 estimate','K0 LB','K0 UB','I0 estimate','I0 LB','I0 UB','alpha estimate','alpha LB','alpha UB'};

    rollparams=[(tstart1:1:tend1)' MCSES(:,1:6)];
    T2 = array2table(rollparams);
    T2.Properties.VariableNames(1:7) = {'time','r MCSE','p MCSE','a MCSE','K0 MCSE','I0 MCSE','alpha MCSE'};

    rollparams=[(tstart1:1:tend1)' SCIs(:,1:6)];
    T3 = array2table(rollparams);
    T3.Properties.VariableNames(1:7) = {'time','r SCI','p SCI','a SCI','K0 SCI','I0 SCI','alpha SCI'};
    

elseif method1==5

    rollparams=[(tstart1:1:tend1)' param_rs(:,1:end) param_ps(:,1:end) param_as(:,1:end) param_Ks(:,1:end) param_I0s(:,1:end) param_alphas(:,1:end) param_ds(:,1:end)];
    T = array2table(rollparams);
    T.Properties.VariableNames(1:22) = {'time','r estimate','r LB','r UB','p estimate','p LB','p UB','a estimate','a LB','a UB','K0 estimate','K0 LB','K0 UB','I0 estimate','I0 LB','I0 UB','alpha estimate','alpha LB','alpha UB','d estimate','d LB','d UB'};

    rollparams=[(tstart1:1:tend1)' MCSES(:,1:7)];
    T2 = array2table(rollparams);
    T2.Properties.VariableNames(1:8) = {'time','r MCSE','p MCSE','a MCSE','K0 MCSE','I0 MCSE','alpha MCSE','d MCSE'};

    rollparams=[(tstart1:1:tend1)' SCIs(:,1:7)];
    T3 = array2table(rollparams);
    T3.Properties.VariableNames(1:8) = {'time','r SCI','p SCI','a SCI','K0 SCI','I0 SCI','alpha SCI','d SCI'};

else

    rollparams=[(tstart1:1:tend1)' param_rs(:,1:end) param_ps(:,1:end) param_as(:,1:end) param_Ks(:,1:end) param_I0s(:,1:end)];
    T = array2table(rollparams);
    T.Properties.VariableNames(1:16) = {'time','r estimate','r LB','r UB','p estimate','p LB','p UB','a estimate','a LB','a UB','K0 estimate','K0 LB','K0 UB','I0 estimate','I0 LB','I0 UB'};

    rollparams=[(tstart1:1:tend1)' MCSES(:,1:5)];
    T2 = array2table(rollparams);
    T2.Properties.VariableNames(1:6) = {'time','r MCSE','p MCSE','a MCSE','K0 MCSE','I0 MCSE'};

    rollparams=[(tstart1:1:tend1)' SCIs(:,1:5)];
    T3 = array2table(rollparams);
    T3.Properties.VariableNames(1:6) = {'time','r SCI','p SCI','a SCI','K0 SCI','I0 SCI'};


end

writetable(T,strcat('./output/parameters-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

writetable(T2,strcat('./output/MCSES-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

writetable(T3,strcat('./output/SCIS-rollingwindow-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))


% <========================================================================================>
% <========================================================================================>
% <========================== Save csv file with calibration performance metrics ============================>
% <========================================================================================>
% <========================================================================================>

performanceC=[(tstart1:1:tend1)' zeros(length(MAECSS2(:,1)),1)+windowsize1 MAECSS2(:,1)  MSECSS2(:,1) PICSS2(:,1) WISCSS2(:,1)];

T = array2table(performanceC);
T.Properties.VariableNames(1:6) = {'time','calibration_period','MAE','MSE','Coverage 95%PI','WIS'};
writetable(T,strcat('./output/performance-calibration-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

% <========================================================================================>
% <========================================================================================>
% <========================== Save csv file with forecasting performance metrics ============================>
% <========================================================================================>
% <========================================================================================>

if getperformance && forecastingperiod>0

    performanceF=[(tstart1:1:tend1)' zeros(length(MAEFSS2(:,1)),1)+forecastingperiod MAEFSS2(:,1)  MSEFSS2(:,1) PIFSS2(:,1) WISFSS2(:,1)];

    T = array2table(performanceF);
    T.Properties.VariableNames(1:6) = {'time','Horizon','MAE','MSE','Coverage 95%PI','WIS'};
    writetable(T,strcat('./output/performance-forecasting-flag1-',num2str(flag1),'-fixI0-',num2str(fixI0),'-method-',num2str(method1),'-dist-',num2str(dist1),'-tstart-',num2str(tstart1),'-tend-',num2str(tend1),'-calibrationperiod-',num2str(windowsize1),'-horizon-',num2str(forecastingperiod),'-',caddisease,'-',datatype,'.csv'))

end

%%%%%%

% Define a separator for clarity
separator = '<=============================================================================>';

% Display options_fit.m header
disp(separator);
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



