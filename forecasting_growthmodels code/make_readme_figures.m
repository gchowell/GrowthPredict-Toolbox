function make_readme_figures(rerun)
%MAKE_README_FIGURES Regenerate seven README images in ../docs/images.
%   make_readme_figures          run only the three required examples
%   make_readme_figures(false)   use the archives recorded by a completed
%                                'readme' or 'all' example batch
% Work in the MATLAB code folder. The toolbox closes all open figures.
if nargin<1 || isempty(rerun), rerun=true; end
if rerun
    readme=run_growthpredict_examples('readme');
else
    index=fullfile('output','readme_runs.mat');
    assert(isfile(index),'Run make_readme_figures once to record all three archives.');
    s=load(index,'readme');
    readme=s.readme;
end
assert(isequal({readme.name},{'options_forecast','options_fit','options_forecast_mpoxCDC'}));
assert(isequal([readme.last],[1 1 6]) && all([readme.first]==1) && ...
    all([readme.width]==20) && isequal([readme.horizon],[4 0 4]));
folders={readme.folder};
expected=load(fullfile('input','Most_Recent_Timeseries_US-CDC.txt'));
for k=1:3
    s=load(fullfile(folders{k},'run.mat'),'run');
    r=s.run;
    assert(r.windowsWithoutInference==0 && r.baselineWindow==1 && ...
        r.settings.M==readme(k).B && r.settings.numstartpoints==readme(k).starts && ...
        isequaln(r.input,expected) && strcmp(r.rngState.Type,'twister') && ...
        isequal(r.rngState.Seed,1) && r.settings.flag1==1 && ...
        r.settings.method1==0 && r.settings.dist1==0 && r.settings.fixI0==1 && ...
        isequal(r.fitopts,struct('logscale',true,'useParallel',false)), ...
        'Archive %s does not match the README. Rerun make_readme_figures.',folders{k});
end

% Do not replace any published plot until all exports have succeeded.
dest=fullfile('..','docs','images');
if ~isfolder(dest), mkdir(dest); end
stage=tempname(dest);
mkdir(stage);
cleanup=onCleanup(@() rmdir(stage,'s')); %#ok<NASGU>
plotForecast_GrowthModels(1,1,20,4,@options_forecast,folders{1});
exportPanel(101,stage,'forecast.png',[12 6.6],15);
exportPanel(201,stage,'forecastPerformance.png',[9 6.5],12);

plotFit_GrowthModels(1,1,20,@options_fit,folders{2});
exportPanel(102,stage,'fit.png',[12 6.6],15);
plotFit_ReproductionNumber(1,1,20,@options_fit,@options_Rt,folders{2});
exportPanel(501,stage,'Rt.png',[9 7],14);

plotForecast_GrowthModels(1,6,20,4,@options_forecast_mpoxCDC,folders{3});
exportPanel(400,stage,'rollingForecasts.png',[12 7],12);
exportPanel(0,stage,'rollingParameters.png',[12 6.6],13);
close all
plotLeadScores(folders{3});
exportPanel(701,stage,'leadScores.png',[12 5.3],12);
close all
files=dir(fullfile(stage,'*.png'));
assert(numel(files)==7,'Seven PNGs are required.');
for k=1:numel(files)
    movefile(fullfile(stage,files(k).name),fullfile(dest,files(k).name),'f');
end
fprintf('Wrote seven verified PNGs to %s\n',dest);
end

function exportPanel(id,stage,name,sizeIn,pointSize)
figs=findobj(groot,'Type','figure','IntegerHandle','on');
numbers=arrayfun(@(f) f.Number,figs);
if id==0
    % Bare figure() creates the rolling summary in the first available slot.
    fig=figs(numbers<100);
else
    fig=figs(numbers==id);
end
assert(isscalar(fig),'Cannot identify the figure for %s.',name);
set(fig,'Units','inches','Color','white');
pos=get(fig,'Position');
set(fig,'Position',[pos(1:2) sizeIn]);
ax=findall(fig,'Type','axes');
assert(~isempty(ax),'Missing axes in %s.',name);
set(ax,'FontSize',pointSize);
if id==201
    for k=1:numel(ax)
        xlabel(ax(k),'Weeks ahead');
        set(ax(k),'XTick',1:4);
        if contains(ax(k).YLabel.String,'Coverage')
            ylabel(ax(k),'95% interval coverage (%)');
            ylim(ax(k),[0 100]);
            set(ax(k),'YTick',0:25:100);
        end
    end
end
drawnow
fitParameterTitles(fig);
drawnow
file=fullfile(stage,name);
if ~isempty(which('exportgraphics'))
    exportgraphics(fig,file,'Resolution',150,'BackgroundColor','white');
else
    set(fig,'PaperUnits','inches','PaperPosition',[0 0 sizeIn],'InvertHardcopy','off');
    print(fig,file,'-dpng','-r150');
end
meta=imfinfo(file);
assert(meta.Width>500 && meta.Height>300,'Unexpected export size for %s.',name);
end

function plotLeadScores(folder)
% Columns 11 and 14 are for the individual step, not the running mean.
files=dir(fullfile(folder,'performance-forecasting-summary-*.csv'));
assert(isscalar(files),'Expected one rolling forecast summary.');
scores=readmatrix(fullfile(folder,files.name),'NumHeaderLines',1);
base=sortrows(scores(scores(:,1)==0,:),2);
model=sortrows(scores(scores(:,1)==1,:),2);
assert(isequal(base(:,2),(1:4)') && isequal(model(:,2),(1:4)') && ...
    all(scores(:,3)==6) && all(all(isfinite(scores(:,[11 14])))), ...
    'Expected four leads at six complete, matched origins.');
fig=figure(701);
set(fig,'Color','w','Units','inches','Position',[.5 .5 12 5.3]);
ink=[.09 .18 .27]; teal=[0 .48 .47]; rust=[.70 .30 .15];
annotation(fig,'textbox',[.045 .85 .92 .12],'String','U.S. mpox forecasts by lead time', ...
    'EdgeColor','none','FontSize',20,'FontWeight','bold','Color',ink);
annotation(fig,'textbox',[.045 .77 .92 .10], ...
    'String','Six overlapping 20-week windows     /     Lower scores are better', ...
    'EdgeColor','none','FontSize',12,'Color',ink);
cols=[11 14];
titles={'Weighted interval score','Mean absolute error (cases)'};
for k=1:2
    ax=axes('Parent',fig,'Position',[.078+.49*(k-1) .235 .39 .465]);
    v=[model(:,cols(k)) base(:,cols(k))];
    hold(ax,'on');
    h1=plot(ax,1:4,v(:,1),'-o','LineWidth',2.5,'Color',teal,'MarkerFaceColor',teal);
    h2=plot(ax,1:4,v(:,2),'--s','LineWidth',2.5,'Color',rust,'MarkerFaceColor',rust);
    top=max(350,1.2*max(v(:)));
    set(ax,'XLim',[.7 4.3],'XTick',1:4,'YLim',[0 top],'YGrid','on', ...
        'Box','off','TickLength',[0 0],'XColor',ink,'YColor',ink);
    title(ax,titles{k},'Color',ink,'FontSize',13);
    xlabel(ax,'Weeks ahead');
    for j=1:4
        side=2*double(v(j,1)>=v(j,2))-1;
        text(ax,j,v(j,1)+side*.065*top,sprintf('%.1f',v(j,1)), ...
            'HorizontalAlignment','center','Color',teal);
        text(ax,j,v(j,2)-side*.065*top,sprintf('%.1f',v(j,2)), ...
            'HorizontalAlignment','center','Color',rust);
    end
    if k==1
        lg=legend(ax,[h1 h2],{'Generalized logistic','Last weekly count'}, ...
            'Orientation','horizontal','Box','off','FontSize',11);
        lg.Units='normalized';
        lg.Position=[.05 .024 .47 .055];
    end
end
annotation(fig,'textbox',[.69 .012 .28 .08],'String','GrowthPredict   /   MATLAB', ...
    'EdgeColor','none','HorizontalAlignment','right','FontSize',10,'Color',ink);
end
