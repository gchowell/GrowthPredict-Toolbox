function growthValidateTimeGrid(data)
% Check the raw time index before DT scaling or cumulative differencing.
if ~isnumeric(data) || ~ismatrix(data) || ~isreal(data) || size(data,2)<2 || isempty(data)
    error('GrowthPredict:data','Expected a real matrix of time and incidence.');
end
t=double(data(:,1));
k=find(~isfinite(t),1);
if ~isempty(k)
    error('GrowthPredict:TimeGrid','Time must be finite at row %d.',k);
end
k=find(abs(diff(t)-1)>1e-9,1);
if ~isempty(k)
    error('GrowthPredict:TimeGrid', ...
        ['Expected a strictly increasing unit time index. Rows %d and %d have times %g and %g. ' ...
         'Keep pending targets as rows with NaN outcomes.'],k,k+1,t(k),t(k+1));
end
end
