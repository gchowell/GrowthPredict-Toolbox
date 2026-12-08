function [tds,C0data,curve,doublingtimes]=getDoublingTimeCurve(curve,DT,print1,priorCumulative)

% GETDOUBLINGTIMECURVE  Successive doubling times of cumulative incidence.
%
%   [tds,C0data,curve,doublingtimes] = getDoublingTimeCurve(curve,DT,print1)
%   [tds,C0data,curve,doublingtimes] = getDoublingTimeCurve(curve,DT,print1,priorCumulative)
%
% Inputs
%   curve            incidence at successive time points (column)
%   DT               time between points
%   print1           1 to plot the cumulative curve and the doubling times
%   priorCumulative  cases counted before the first point of the curve
%                    (default 0). For a window that starts inside a series,
%                    pass the sum of the observations before the window.
%
% Outputs
%   tds            rows [time, cumulative count] at the start and at each doubling
%   C0data         cumulative count at the first point
%   curve          cumulative curve at unit-spaced output times, [time, count]
%   doublingtimes  time taken by each successive doubling; empty when the
%                  count does not double within the curve
%
% The count that doubles is priorCumulative + cumsum(curve). Without
% priorCumulative the count restarts at the first point of the curve, so a
% window taken from the middle of an epidemic shows short 'doublings' of its
% own running total, even when incidence is falling.

if nargin<4 || isempty(priorCumulative)
    priorCumulative=0;
end

if ~isscalar(priorCumulative) || ~isfinite(priorCumulative) || priorCumulative<0
    error('GrowthPredict:getDoublingTimeCurve:priorCumulative', ...
        'priorCumulative must be a number that is zero or positive.');
end

tds=[];
C0data=[];
doublingtimes=[];

curve=curve(:);

if numel(curve)<=1
    return
end

times=(0:numel(curve)-1)'*DT;
cumulative=priorCumulative+cumsum(curve);
C0data=cumulative(1);
% Keep the unit-spaced cumulative curve used by existing callers.
sampleTimes=(times(1):1:times(end))';
curve=[sampleTimes interp1(times,cumulative,sampleTimes)];

tds=[times(1) C0data];
target=2*C0data;
for k=1:30
    if target<=0 || target>cumulative(end)
        break
    end
    right=find(cumulative>=target,1,'first');
    left=right-1;
    fraction=(target-cumulative(left))/(cumulative(right)-cumulative(left));
    tds(end+1,:)=[times(left)+fraction*(times(right)-times(left)) target];
    target=2*target;
end
doublingtimes=diff(tds(:,1));

if print1
    subplot(1,2,1)
    plot(times,cumulative,'-')
    xlabel('Time')
    ylabel('Cumulative cases')
    subplot(1,2,2)
    plot(tds(:,2),[0;doublingtimes(:)],'ro--')
    ylabel('Doubling time')
    xlabel('Doubling cumulative incidence')
end
end
