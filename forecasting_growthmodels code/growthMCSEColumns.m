function [values,names] = growthMCSEColumns(time,k,MCSE_LBs,MCSE_UBs,MCSE_SCIs,SE_bootmeans,M,B2)
%GROWTHMCSECOLUMNS  Columns of MCSES-rollingwindow-*.csv.
%
%   [values,names] = growthMCSEColumns(time,k,MCSE_LBs,MCSE_UBs,MCSE_SCIs,SE_bootmeans,M,B2)
%
%   time          window-start rows, one per rolling window
%   k             number of parameters written: 5 (r p a K0 I0), 6 (with
%                 alpha, methods 3 and 4) or 7 (with d, method 5)
%   MCSE_LBs, MCSE_UBs, MCSE_SCIs
%                 one row per window, from quantileMCSE.m; [] for results
%                 saved before v1.2.0, which gives NaN columns
%   SE_bootmeans  std/sqrt(M) of the bootstrap estimates (MCSES of the runners)
%   M, B2         bootstrap datasets and resamples
%
%   For every parameter four columns, as in MCSEs-rollingwindow-*.csv of
%   QuantDiffForecast:
%     <p>_MCSE_CI_LB, <p>_MCSE_CI_UB  Monte Carlo SE of the reported 2.5% and
%                                     97.5% limits
%     <p>_MCSE_SCI                    Monte Carlo SE of SCI = log10(UB/LB)
%     <p>_SE_bootmean                 SE of the bootstrap MEAN (the only column
%                                     before v1.2.0, then named '<p> MCSE')
%   followed by M_bootstrap and B2_resamples. NaN marks a fixed parameter.
%
%   The caller builds the table: T2 = array2table(values);
%   T2.Properties.VariableNames = names;

labels = {'r','p','a','K0','I0','alpha','d'};
time = time(:);
n = numel(time);
if isempty(MCSE_LBs),  MCSE_LBs  = NaN(n,7); end
if isempty(MCSE_UBs),  MCSE_UBs  = NaN(n,7); end
if isempty(MCSE_SCIs), MCSE_SCIs = NaN(n,7); end
if isempty(B2), B2 = NaN; end

values = zeros(n,1+4*k+2);
names = cell(1,1+4*k+2);
values(:,1) = time; names{1} = 'time';
for j = 1:k
    c = 1+(j-1)*4;
    values(:,c+1) = MCSE_LBs(:,j);     names{c+1} = [labels{j} '_MCSE_CI_LB'];
    values(:,c+2) = MCSE_UBs(:,j);     names{c+2} = [labels{j} '_MCSE_CI_UB'];
    values(:,c+3) = MCSE_SCIs(:,j);    names{c+3} = [labels{j} '_MCSE_SCI'];
    values(:,c+4) = SE_bootmeans(:,j); names{c+4} = [labels{j} '_SE_bootmean'];
end
values(:,end-1) = M;  names{end-1} = 'M_bootstrap';
values(:,end)   = B2; names{end}   = 'B2_resamples';

end
