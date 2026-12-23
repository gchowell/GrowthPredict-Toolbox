function testRunnerSafety124
% Check runner inputs, scoring, successful and unresolved refits.
global method1 flag1 timevect ydata
saved={method1,flag1,timevect,ydata,rng};
cleanup=onCleanup(@() restore(saved)); %#ok<NASGU>
cal=[(0:7)' ones(8,1)];
truth=[cal;8 2;9 NaN;10 4];
draws=repmat([ones(8,1);2;3;4],1,5);
growthValidateWindows(truth,1,1,8,3,1,1,struct());
checkFailure(@() growthValidateWindows(truth,1,3,8,3,1,1,struct()),'GrowthPredict:MissingCalibration');
by=forecastScoresByHorizon(cal,truth,draws,draws,3);
assert(isequaln(by(end-2:end,9),[0;NaN;0]));
gap=truth([1:9 11],:);
checkFailure(@() forecastScoresByHorizon(cal,gap,draws,draws,3),'GrowthPredict:TimeGrid');
checkFailure(@() computeWIS(cal+[1 0],truth,draws,3),'GrowthPredict:TimeGrid');
for v=[2 1 4 NaN Inf]
    bad=truth; bad(4,1)=v;
    checkFailure(@() growthValidateTimeGrid(bad),'GrowthPredict:TimeGrid');
end
c=[10;13;18;28;40;51;56;58;59;60;55];
data=[(0:10)' [c(1);diff(c)]];
for m=[1 3 4 5]
    checkFailure(@() growthValidateWindows(data,1,1,9,2,m,1,struct()),'GrowthPredict:InvalidCount');
    checkFailure(@() growthValidateWindows(data,1,1,11,0,m,1,struct()),'GrowthPredict:InvalidCount');
end
growthValidateWindows(data,1,1,11,0,0,1,struct());

% A fully specified mean has no free coordinates and needs no optimizer.
% The actual refit and noise routines still run.
method1=1; rng(7,'twister');
t=(0:12)'; z=[.5 1 1 60 5 0 0];
mu=growthIncidenceCurve(z,t,3);
diag=struct('conditionOnFirst',true,'LB',z,'UB',z);
[~,fc,noisy,rep,~,~,sim,labels,flags,values,~,ok]= ...
    growthBootstrapWindow(t,z,mu,diag,4,1,1,1,1,1,3,2,1,struct());
assert(all(ok) && all(flags(:,1)>0) && all(isfinite(values(:,1))) && all(isnan(flags(:,2))));
assert(all(sim(1,:)==5) && all(noisy(1,:)==5) && isequal(labels(:),(0:14)'));
assert(isequal(size(fc),[15 4]) && isequal(size(noisy),[15 80]));
assert(isequal(rep,repmat(z,4,1)));
diag.conditionOnFirst=false;
[~,~,~,~,~,~,sim,~,~,~,~,ok]=growthBootstrapWindow(t,z,mu,diag,10,1,1,1,1,1,3,0,1,struct());
assert(all(ok) && all(fix(sim(1,:))==sim(1,:)) && any(sim(1,:)~=5));

% A real free coordinate and a zero iteration budget force both attempts
% to return diagnostics only. There must be no accepted parameter or draw.
diag.conditionOnFirst=true;
diag.LB(1)=.01; diag.UB(1)=2;
opts=struct('optimOptions',struct('MaxIterations',0));
[~,~,noisy,rep,~,~,sim,~,flags,~,~,ok]=growthBootstrapWindow(t,z,mu,diag,2,1,1,1,1,1,3,2,1,opts);
assert(~any(ok) && all(flags(:)<=0) && all(isnan(rep(:))) && all(isnan(noisy(:))));
assert(isequal(size(sim),[numel(t),2]));
disp('Window validation, pending targets, conditioning and bootstrap status checks passed.');
end

function checkFailure(f,id)
try
    f();
catch ex
    assert(strcmp(ex.identifier,id),ex.message);
    return
end
error('Expected %s.',id);
end

function restore(s)
global method1 flag1 timevect ydata
method1=s{1}; flag1=s{2}; timevect=s{3}; ydata=s{4}; rng(s{5});
end
