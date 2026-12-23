function useDefaultInitial = growthValidateWindows(data,first,last,width,horizon,method,fixed,fitopts)
% Validate the union of calibration windows before fitting. Keep source row
% numbers in error messages. Values in the input series are never imputed.
growthValidateTimeGrid(data);
lastCal=last+width-1;
y=data(1:min(size(data,1),lastCal+horizon),2);
k=find(~isfinite(y(first:lastCal)),1);
if ~isempty(k)
    error('GrowthPredict:MissingCalibration','Missing or infinite calibration observation at row %d.',first+k-1);
end
if any(isinf(y(lastCal+1:end)))
    error('GrowthPredict:InvalidTarget','Use NaN for pending outcomes, never infinity.');
end
custom=isfield(fitopts,'LB') && ~isempty(fitopts.LB) && isfield(fitopts,'UB') && ~isempty(fitopts.UB);
useDefaultInitial=fixed==1 && ~custom;
y(1:first-1)=0;
y(isnan(y))=0; % only in the local validation copy
if fixed==1 && y(first)>=0 && (~custom || (numel(fitopts.LB)==7 && numel(fitopts.UB)==7 ...
        && fitopts.LB(5)==y(first) && fitopts.UB(5)==y(first)))
    y(first)=0; % an externally fixed initial state may be noninteger
end
growthValidateCounts(y,method,false);
end
