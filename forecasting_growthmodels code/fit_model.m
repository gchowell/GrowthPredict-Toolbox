% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>

function [P,residual,fitcurve,forecastcurve,timevect2,initialguess,fval,flagg,fitDiagnostics]=fit_model(data1,params0,fixI0,numstartpoints,DT,flagX,forecastingperiod,fitopts)
%FIT_MODEL  Fit one growth model to one calibration window.
%
%   [P,residual,fitcurve,forecastcurve,timevect2,initialguess,fval,flagg,fitDiagnostics] = ...
%       fit_model(data1,params0,fixI0,numstartpoints,DT,flagX,forecastingperiod)
%   [...] = fit_model(..., fitopts)
%
%   P = [r p a K I0 alpha d]. The first eight outputs are as before.
%
%   Optional 8th input FITOPTS, a struct; every field may be omitted:
%     fitopts.logscale      true (default): the optimizer and the random start
%                           points work in log10 of r, K and alpha (the
%                           coordinates that span orders of magnitude).
%     fitopts.useParallel   false (default); true runs the fmincon local
%                           solves on a parallel pool (Parallel Computing
%                           Toolbox), falling back to serial with one warning.
%     fitopts.optimOptions  struct of fmincon option overrides, for example
%                           struct('StepTolerance',1e-8).
%     fitopts.LB, fitopts.UB  1-by-7 bounds that replace the bounds derived
%                           from data1, and make params0 the seed as given.
%                           Set equal bounds for unused model or error
%                           parameters. Custom bounds may still free I0.
%                           The runners pass the bounds of the fit to the
%                           observed data to every bootstrap refit (see below).
%     fitopts.kBoundMode   'latent' (default) keeps K above I0, allowing
%                           noisy totals to exceed K. 'legacy' reproduces
%                           the 1.2.1 floor for the four models with K.
%     fitopts.rBounds       [lower upper], 0 < lower <= upper: replaces the
%                           interval of r derived from data1 (any model) and
%                           switches off the retry with a wider interval. The
%                           runners accept it through their last input, e.g.
%                           Run_Fit_GrowthModels(1,1,20,[],struct('rBounds',[1e-3 50])).
%
%   Optional 9th output FITDIAGNOSTICS includes bounds (atLB, atUB) and
%   one solverTrace row per fmincon start across attempts, in input order.
%   The three columns are attempt, aggregate flag and local exit flag.
%   startTrace records attempt, start index, exit flag, unscaled objective
%   and all seven physical parameters for each endpoint, including failed
%   solves. rescalePass records the separate final-attempt refinement.
%
%   Counts describe the last attempt of the retained search. nAttempted is
%   the number of actual local solves. nConverged counts positive exits
%   with finite objectives. nNearOptimal counts the converged endpoints
%   within agreementTolerance of the final objective after refinement.
%   For likelihoods use an absolute gap of 0.01 in unscaled NLL, allowing
%   for roundoff. For least squares use 1e-4*max(1,abs(final SSE)).
%   convergenceRate and nearOptimalRate divide by nAttempted (NaN if zero).
%   Rejected fits have nNearOptimal=0 and nearOptimalRate=NaN.
%   startAgreement divides nNearOptimal by nConverged. It is NaN for
%   rejected fits or fewer than two converged starts, except that fully
%   fixed fits retain the legacy value 1. numberOfStarts counts generated
%   starts. startObjectives (unscaled) and startExitflags are in start
%   order for this attempt. Neither retries nor polishing inflate counts.
%
%   REVISED November 2026, following fit_model in QuantDiffForecast:
%
%   Optimizer coordinates. fmincon no longer receives z = [r p a K I0 alpha d].
%   It receives only the coordinates that are estimated (UB > LB), each mapped
%   to the unit interval, u = (t - LBt)./(UBt - LBt), with t = z or log10(z)
%   (see fitopts.logscale), and the objective divided by its value at the seed.
%   Reason: the sqp step tolerance is relative to the size of the whole
%   decision vector. With K ~ 1e4-1e9 in that vector, any step shorter than
%   about K*StepTolerance passed the test, so a local run could stop with a
%   positive exit flag after moving r or p by far less than their uncertainty.
%   In unit coordinates the tolerances mean what they say. Bounds, start
%   points, P and fval are all returned in the original units.
%
%   Start points. numstartpoints points cover the box (Latin hypercube when
%   lhsdesign is available, uniform otherwise) in the optimizer's coordinates,
%   so K is explored on the log scale instead of almost always near its upper
%   bound; up to three jittered copies of the seed and the seed itself are added.
%
%   Failed solves. growthObjective returns Inf for a trial that cannot be
%   evaluated; localBound maps it above every valid value (was: 10^10).
%
%   One evaluation. fval, fitcurve and residual come from the same call of
%   growthObjective at the returned P.
%
%   Bounds of bootstrap refits. The upper search limit on K and the range
%   of r are derived from the data. Keep the original physical box for each
%   refit. When I0 is free the K floor depends on the candidate I0. For
%   binding diagnostics, effectiveLB holds this floor at the returned I0.
%   Recomputed for every bootstrap
%   replicate, the r interval is driven by the noise in 7 small counts, and for
%   some replicates it excluded the fitted r altogether (about 4% of replicates
%   of the shipped series curve-GLM...dist1-1-factor1-1, where r was then pinned
%   as low as 0.017 against a fit of 0.17). With fitopts.LB/UB all refits share
%   the box of the observed-data fit, as in QuantDiffForecast, and start from
%   the supplied params0 (the best fit) instead of a re-derived r.
%
%   Binding interval for r (EXP, LM, RICH: p fixed at 1). For the fit to the
%   observed data the slope-derived interval can exclude the right growth rate (1 of 60 simulated GLM series in
%   the tests: r in [4e-5, 0.017] for a true r of 0.18). When the fit ends on that
%   bound it is repeated once with r in [1e-3, 10]/DT. Flat and declining
%   starts use this wide interval initially. See the block after the final
%   evaluation and fitDiagnostics.rBoundsWidened.
%
%   Logistic model with fixI0 = 0: the unused exponent a had bounds [1 10] and
%   was therefore estimated; it is now fixed at 1 like in the fixI0 = 1 case.
%
%   Interval for r when p is estimated (GGM, GLM, GRM). In dC/dt = r*C^p*(...)
%   the unit of r is cases^(1-p)/time. The slope of log incidence has unit 1/time,
%   so [slope/20, 20*slope], and the fallback [1e-3, 10], describe r only when
%   p = 1. A window that starts inside an epidemic has C(0) equal to its first
%   observation and can only level off or decline with a small p, which needs
%   r of the order of the incidence itself. For these three models the interval
%   is now
%
%       r in [1e-4, 10*max(y)] / DT.
%
%   The r ceiling is a numerical search heuristic. Inspect bound hits
%   and use rBounds for a sensitivity analysis when it limits a fit.
%
%   Compared with a Python port of this function (same models, objectives, box,
%   seed and start points; scipy in place of fmincon) on 149 windows of 18
%   bundled series, least squares and Poisson, fixI0 = 1 (894 fits); see
%   docs/validation. tests/test_rInterval.m checks the result in MATLAB. With the former interval r ended on its upper bound in 450 fits and
%   the new interval gave a lower objective in 411 of them (435 of 894 overall,
%   1 higher by 0.2%, 458 equal). In the GGM and GLM fits r never exceeded
%   2.2*max(y). GRM: r still reached the upper bound in 28 of 298 fits, all with
%   a < 0.2, because r and a trade off as a -> 0 (r*(1-(C/K)^a) -> r*a*log(K/C));
%   read r and a of such a fit together. With r free, p reached its lower bound
%   0.01 in 30% of the fits (6% before), mostly GGM on windows that level off or
%   decline, which that model cannot follow; the runners warn about it.
%
%   Gompertz model (GOM). Time is measured from the first observation of the
%   window (see growthIncidenceCurve.m), so r is the growth rate at the start of
%   the window and does not depend on the time label of the first observation.
%   The intervals of r and a still come from initialParams.m (a factor 10 either
%   side of its guesses) and are now divided by DT. In the Python comparison of
%   docs/validation (298 Gompertz fits) r ended on its upper bound in 153 fits
%   before this change, all in windows whose first time label is not zero, and
%   in none after it. A wider interval for a was tried and not adopted: it
%   lowered the objective in 17 fits by letting a go to zero, and made the
%   four-step forecast worse in 15 of them.

global flag1 method1 timevect ydata

if nargin < 8
    fitopts = [];
end

flag1=flagX;

if isempty(method1)
    error('GrowthPredict:fit_model:NoMethod', ...
        'The global method1 is empty. It is set inside the options file (options_fit / options_forecast).');
end

if any(~isfinite(data1(:)))
    error('GrowthPredict:fit_model:InvalidData', ...
        'fit_model received non-finite data (NaN/Inf).');
end

growthValidateTimeGrid(data1);
if ~isnumeric(DT) || ~isreal(DT) || ~isscalar(DT) || ~isfinite(DT) || DT<=0
    error('GrowthPredict:fit_model:DT','DT must be finite and positive.');
end
timevect=data1(:,1)*DT;
% Use the same elapsed time for the early slope, optimization and forecast.
% Preserve the actual time labels for callers.
tvecFit=(data1(:,1)-data1(1,1))*DT;

r=params0(1);
p=params0(2);
a=params0(3);
K=params0(4);
I0=params0(5);
alpha=params0(6);
d=params0(7);

I0=data1(1,2); % initial condition

z(1)=r;
z(2)=p;
z(3)=a;
z(4)=K;
z(5)=I0;
z(6)=alpha;
z(7)=d;


switch method1
    case 0
        LBe=[0 0];
        UBe=[0 0];
    case 1
        LBe=[0 0];
        UBe=[0 0];
    case {3,4}
        % Same interval of alpha as fit_model of QuantDiffForecast (v1.2.0; was
        % [1e-8, 1e3] for method 3 and [1e-8, 1e5] for method 4).
        LBe=[10^-8 1];
        UBe=[10^4 1];
    case 5
        % alpha as above; d in [0.6, 5] as in QuantDiffForecast (was [0.6, 1e3],
        % searched on the linear scale, so almost every box-wide start point had
        % d in the hundreds).
        LBe=[10^-8 0.6];
        UBe=[10^4 5];
    otherwise
        error('GrowthPredict:fit_model:UnsupportedMethod', ...
            'method1 = %g is not supported; use 0, 1, 3, 4 or 5.', method1);

end

w  = min(7, size(data1,1));                    % early window

r0 = params0(1);
rlb = 1e-3/DT; rub = 10/DT;
if w >= 2
    logY = log(max(data1(1:w,2),0.5));
    t = tvecFit(1:w)-mean(tvecFit(1:w));
    slope = (t'*(logY-mean(logY)))/(t'*t);
    % A tiny positive slope on an effectively flat start cannot set rate
    % bounds. Test the dimensionless change across the early window.
    tol = sqrt(eps)*max(1,max(abs(logY)));
    if slope*tvecFit(w)>tol
        r0 = slope;
        rlb = r0/20; rub = r0*20;
    end
end

% Models with a free growth exponent p (GGM, GLM, GRM): r has units of
% cases^(1-p)/time, so an interval taken from the slope of log incidence
% (units 1/time) is only meaningful for p = 1. The interval is taken from the
% scale of the data instead; r0 above is kept as the seed. See the header,
% 'Interval for r when p is estimated'.
if any(flag1 == [0 1 2])
    ymax = max(max(data1(:,2)), 1);
    rlb  = 1e-4/DT;
    rub  = 10*ymax/DT;
end

Cobs = sum(abs(data1(:,2)));
kMode = 'latent';
if isstruct(fitopts) && isfield(fitopts,'kBoundMode')
    kMode = fitopts.kBoundMode;
    if isstring(kMode) && isscalar(kMode), kMode = char(kMode); end
    if ~ischar(kMode) || ~isrow(kMode) || ~any(strcmp(kMode,{'latent','legacy'}))
        error('GrowthPredict:fit_model:KMode','kBoundMode must be ''latent'' or ''legacy''.');
    end
end
saturated = ismember(flag1,[1 2 3 4]);
latent = saturated && strcmp(kMode,'latent');
if latent
    % Intersect the structural constraint with the final I0 box below.
    Klb = 0;
    Kub = min(1e3*max(1,Cobs),1e9);
else
    Klb = max(20,Cobs);
    Kub = max(Klb,min(1e3*Cobs,1e9));
end

if fixI0==1

    switch flag1

         case -1  %EXP
            LB=[rlb  1 1 0 I0 LBe];
            UB=[rub  1 1 0 I0 UBe];

        case 0   %GGM
            LB=[rlb  0.01 1 0 I0 LBe];
            UB=[rub  1 1 0 I0 UBe];

        case 1 % GLM
            LB=[rlb  0.01 1 Klb I0 LBe];
            UB=[rub  1 1 Kub I0 UBe];

        case 2 %GRM
            LB=[rlb  0.01 0 Klb I0 LBe];
            UB=[rub  1 10 Kub I0 UBe];

        case 3 %Logistic
            LB=[rlb  1 1 Klb I0 LBe];
            UB=[rub  1 1 Kub I0 UBe];

        case 4 % Richards
            LB=[rlb  1 0 Klb I0 LBe];
            UB=[rub  1 10 Kub I0 UBe];

        case 5 % Gompertz: r and a are rates, so the bounds are per unit of time
            LB=[max(1e-4, params0(1)/10)/DT  1 max(1e-6, params0(3)/10)/DT 1 I0 LBe];
            UB=[params0(1)*10/DT             1 params0(3)*10/DT            1 I0 UBe];

        otherwise
            error('GrowthPredict:fit_model:UnknownModel', ...
                'flag1 = %g is not a supported growth model (-1 to 5).', flag1);

    end

else

    y1 = data1(1,2);

    I0lb=max(1, 0.2*y1);
    I0ub=5*max(1,y1);
    if saturated && ~latent
        I0ub=min(I0ub, Klb);
    end
    I0lb=min(I0lb, I0ub);        % preserve I0lb <= I0ub

    switch flag1

        case -1
            LB=[rlb 1 1 0 I0lb LBe];
            UB=[rub  1 1 0 I0ub UBe];

        case 0
            LB=[rlb 0.01 1 0 I0lb LBe];
            UB=[rub  1 1 0 I0ub UBe];

        case 1
            LB=[rlb  0.01 1 Klb I0lb LBe];
            UB=[rub 1 1 Kub I0ub UBe];

        case 2
            LB=[rlb  0.01 0 Klb I0lb LBe];
            UB=[rub  1 10 Kub I0ub UBe];

        case 3 % Logistic: the exponent a is not part of the model, keep it fixed at 1
            LB=[rlb  1 1 Klb I0lb LBe];
            UB=[rub  1 1 Kub I0ub UBe];

        case 4
            LB=[rlb  1 0 Klb I0lb LBe];
            UB=[rub  1 10 Kub I0ub UBe];

        case 5 % Gompertz: r and a are rates, so the bounds are per unit of time
            LB=[max(1e-4, params0(1)/10)/DT  1 max(1e-6, params0(3)/10)/DT 1 I0lb LBe];
            UB=[params0(1)*10/DT             1 params0(3)*10/DT            1 I0ub UBe];

        otherwise
            error('GrowthPredict:fit_model:UnknownModel', ...
                'flag1 = %g is not a supported growth model (-1 to 5).', flag1);

    end

end

% Caller-supplied interval for r (fitopts.rBounds): replaces the interval derived
% above, for every model, and switches off the retry with a wider interval.
rBoundsUser = isstruct(fitopts) && isfield(fitopts,'rBounds') && ~isempty(fitopts.rBounds);
if rBoundsUser
    rb = fitopts.rBounds;
    if ~isnumeric(rb) || numel(rb)~=2 || ~all(isfinite(rb)) || rb(1)<=0 || rb(1)>rb(2)
        error('GrowthPredict:fit_model:rBounds', ...
            'fitopts.rBounds must be [lower upper] with 0 < lower <= upper.');
    end
    LB(1) = rb(1);
    UB(1) = rb(2);
end

if flag1 ~= 5
    z(1) = min(max(r0, LB(1)), UB(1));   % informed r guess
else
    z([1 3]) = params0([1 3])/DT;        % Gompertz guesses of initialParams.m are per observation step
end

% Caller-supplied box (bootstrap refits): use it as is and keep params0 as the seed.
boundsSupplied = isstruct(fitopts) && isfield(fitopts,'LB') && isfield(fitopts,'UB') && ...
    ~isempty(fitopts.LB) && ~isempty(fitopts.UB);
if boundsSupplied
    if numel(fitopts.LB)~=numel(z) || numel(fitopts.UB)~=numel(z)
        error('GrowthPredict:fit_model:SuppliedBounds', ...
            'fitopts.LB and fitopts.UB must have %d entries [r p a K I0 alpha d].', numel(z));
    end
    LB=fitopts.LB;
    UB=fitopts.UB;
    z=params0;
end

LB=LB(:)'; UB=UB(:)'; z=z(:)';
nz=numel(z);

if numel(LB)~=nz || numel(UB)~=nz
    error('GrowthPredict:fit_model:Length', ...
        'Length mismatch: numel(z)=%d, numel(LB)=%d, numel(UB)=%d.', nz, numel(LB), numel(UB));
end
if any(LB>UB) || ~all(isfinite(LB)) || ~all(isfinite(UB))
    error('GrowthPredict:fit_model:Bounds', ...
        'The parameter bounds must be finite with LB <= UB (check the data and the initial guesses).');
end

if boundsSupplied
    % Only parameters in the equation or likelihood may be optimized.
    % I0 may be freed by custom bounds even when fixI0 is set.
    names = {'r','p','a','K','I0','alpha','d'};
    active = [true, ismember(flag1,[0 1 2]), ismember(flag1,[2 4 5]), ...
              saturated, true, ismember(method1,[3 4 5]), method1==5];
    unused = ~active & (UB > LB);
    if any(unused)
        error('GrowthPredict:fit_model:InactiveBounds', ...
            'Set LB = UB for unused parameters %s (flag1 = %g, method1 = %g).', ...
            strjoin(names(unused),', '),flag1,method1);
    end
end

% All public bounds are physical. The small numerical separation uses
% the shared I0 box, never the simulated count total.
gap = 0;
km = [];
if latent
    gap = 1e-6*max(1,LB(5));
    LB(4) = max(LB(4),LB(5)+gap);
    UB(5) = min(UB(5),UB(4)-gap);
    if LB(5)<0 || LB(4)>UB(4) || UB(5)<LB(5) || (~boundsSupplied && LB(4)>=UB(4))
        error('GrowthPredict:fit_model:KBounds', ...
            'Infeasible bounds: require 0 <= I0 < K. Check the upper limit on K.');
    end
    if UB(4)>LB(4) && UB(5)>LB(5) && UB(5)+gap>LB(4)
        km = struct('lo',LB(4),'hi',UB(4),'gap',gap);
    end
end

z0 = min(max(z, LB), UB);                % clamp everything into bounds
mid=(LB+UB)/2;
z0(isnan(z0))=mid(isnan(z0));
if ~isempty(km), z0(4) = min(UB(4),max(z0(4),z0(5)+gap)); end

ydata=data1(:,2);

% <============================================================================>
% <================= Optimizer coordinates: free parameters, unit box =========>
% <============================================================================>

useLog      = localFlag(fitopts,'logscale',true);
useParallel = localFlag(fitopts,'useParallel',false);

free  = find(UB > LB);
nFree = numel(free);

tf = false(1,nz);                        % coordinates searched in log10
if useLog
    logCandidates = [1 4 6];             % r, K, alpha
    tf(logCandidates) = (UB(logCandidates) > LB(logCandidates)) & (LB(logCandidates) > 0);
end

LBt = localToT(LB,tf,[]);  UBt = localToT(UB,tf,[]);
if ~isempty(km), LBt(4)=0; UBt(4)=1; end
spanT = UBt-LBt;
toQ   = @(Z) localToQ(Z,tf,free,LBt,spanT,km);          % rows of z -> rows of u
fromQ = @(U) localFromQ(U,tf,free,LBt,spanT,z0,km);     % rows of u -> rows of z

% Objective in original units; no global variables, so it can run on workers.
yFit=ydata; flagFit=flag1; methodFit=method1;
conditionOnFirst = fixI0 == 1 && LB(5) == I0 && UB(5) == I0;
growthValidateCounts(yFit,methodFit,conditionOnFirst);
f  = @(Z) growthObjective(Z,tvecFit,yFit,flagFit,methodFit,conditionOnFirst);
fq = @(U) f(fromQ(U));

f0 = f(z0);
if isfinite(f0) && abs(f0) >= 1
    fscale = abs(f0);
else
    fscale = 1;
end
fqs = @(U) localBound(fq(U)/fscale);     % what fmincon minimizes

% <============================================================================>
% <============================ Start points ==================================>
% <============================================================================>

nStarts = max(0, floor(numstartpoints));
nJit    = min(3, nStarts);
lhsOK   = exist('lhsdesign','file') == 2;

makeStarts = @() localFromT(localMakeStarts(nStarts,nJit,LBt,UBt,localToT(z0,tf,km),free,lhsOK), tf,km);

starts = makeStarts();
initialguess = starts;

persistent parallelUnavailable
maxAttempts=3; % Initial attempt plus at most two retries.
attempt=0;
flagg=-Inf;
fval=Inf;
P=z0;
bestP=[]; bestFval=Inf;
if isfinite(f0), bestP=z0; bestFval=f0; end
inferiorAttempts=0;
startObjectives=zeros(0,1);
startExitflags=zeros(0,1);
startTrace=zeros(0,4+nz);
solverTrace=zeros(0,3);
solverAlgorithm='fixed';
noRefinement=struct('run',false,'scaleBefore',fscale,'scaleAfter',fscale, ...
    'exitflag',NaN,'improved',false,'objective',NaN,'endpoint',NaN(1,nz));
rescale=noRefinement;
skipSolve = false;
if isstruct(fitopts) && isfield(fitopts,'optimOptions') && isstruct(fitopts.optimOptions)
    oo=fitopts.optimOptions;
    skipSolve=(isfield(oo,'MaxIterations') && oo.MaxIterations<=0) || ...
        (isfield(oo,'MaxFunctionEvaluations') && oo.MaxFunctionEvaluations<=0);
end

if nFree==0

    % Nothing to estimate: evaluate the fixed vector once.
    fval=f(z0); flagg=1; bestP=z0; bestFval=fval;

elseif skipSolve
    % No optimization was performed. Never report the seed as converged.
    solverAlgorithm='none';
    flagg=0;
else

    options=optimoptions('fmincon', ...
        'Algorithm','sqp', ...
        'StepTolerance',1e-10, ...
        'FunctionTolerance',1e-10, ...
        'OptimalityTolerance',1e-8, ...
        'FiniteDifferenceType','forward', ...
        'FiniteDifferenceStepSize',1e-6, ...
        'ScaleProblem','none', ...           % scaling is done explicitly above
        'MaxFunctionEvaluations',20000, ...
        'MaxIterations',20000, ...
        'Display','off');

    if isstruct(fitopts) && isfield(fitopts,'optimOptions') && isstruct(fitopts.optimOptions)
        keys=fieldnames(fitopts.optimOptions);
        for j=1:numel(keys)
            options=optimoptions(options,keys{j},fitopts.optimOptions.(keys{j}));
        end
    end

    solverAlgorithm=char(options.Algorithm);
    runParallel=false;
    if useParallel && ~isequal(parallelUnavailable,true)
        try
            gcp;                                           % start or reuse the pool
            runParallel=true;
        catch ME
            parallelUnavailable = true;
            warning('GrowthPredict:fit_model:Parallel', ...
                ['Parallel pool unavailable (%s); running local solves serially for the rest of ' ...
                'this session (clear fit_model to retry).'], ME.message);
        end
    end

    % Retain a separate result for every start. MultiStart's solutions
    % output groups nearby optima and omits unsuccessful local endpoints.
    while (flagg<=0 || ~isfinite(fval)) && attempt<maxAttempts

        attempt=attempt+1;
        rescale=noRefinement;

        if attempt>1
            starts=makeStarts();
            if ~isempty(bestP), starts(end,:)=bestP; end
            initialguess=[initialguess;starts]; %#ok<AGROW>
        end

        [endQ,startObjectives,startExitflags] = localRunStarts( ...
            toQ(starts),fqs,fq,options,runParallel);
        startEndpoints=fromQ(endQ);
        startEndpoints(~all(isfinite(endQ),2),:)=NaN;
        nLocal=numel(startExitflags);
        startTrace=[startTrace; repmat(attempt,nLocal,1) (1:nLocal)' ...
            startExitflags startObjectives startEndpoints]; %#ok<AGROW>
        % Finite failed endpoints can seed retries. Only positive exits
        % with valid objectives can supply an accepted estimate.
        [fv,idx]=min(startObjectives);
        if isfinite(fv) && fv<bestFval
            bestFval=fv;
            bestP=startEndpoints(idx,:);
        end
        okRun=startExitflags>0 & isfinite(startObjectives);
        fval=Inf;
        if any(okRun)
            candidates=startObjectives;
            candidates(~okRun)=Inf;
            [fval,idx]=min(candidates);
            P=startEndpoints(idx,:);
            flagg=1+double(~all(okRun));
        elseif any(startExitflags>=0)
            flagg=0;
        else
            flagg=-8;
        end
        solverTrace=[solverTrace; repmat([attempt flagg],numel(startExitflags),1) startExitflags]; %#ok<AGROW>

        % A local solver can report success on an inferior plateau. Retry
        % from the best finite point before accepting a worse solution.
        if flagg>0 && fval-bestFval>localAgreementTolerance(bestFval,methodFit)
            flagg=0;
            inferiorAttempts=inferiorAttempts+1;
        end

        % If the scale at the seed was off by more than a factor of 100,
        % polish the winning endpoint with its own scale. A materially
        % better failed refinement must be confirmed by a fresh attempt.
        fscaleNew=max(abs(fval),1);
        if flagg>0 && (fscaleNew<1e-2*fscale || fscaleNew>1e2*fscale)
            rescale.run=true;
            rescale.scaleAfter=fscaleNew;
            fqsNew=@(U) localBound(fq(U)/fscaleNew);
            try
                [qc,fc2,flc]=localSolve(toQ(P),fqsNew,fq,options);
                rescale.exitflag=flc;
                rescale.objective=fc2;
                if isfinite(fc2)
                    rescale.endpoint=fromQ(qc);
                    if flc>0 && fc2<fval
                        P=rescale.endpoint; fval=fc2; rescale.improved=true;
                    elseif flc<=0 && fval-fc2>localAgreementTolerance(fc2,methodFit)
                        if fc2<bestFval
                            bestP=rescale.endpoint; bestFval=fc2;
                        end
                        flagg=0;
                        inferiorAttempts=inferiorAttempts+1;
                    end
                end
            catch
                % As before, keep the successful local fit if polishing throws.
            end
        end
    end

end

if flagg>0 && ~isfinite(fval)
    flagg=0;   % a "converged" failed solve is not a solution
end

if flagg<=0
    if ~isempty(bestP)
        warning('GrowthPredict:fit_model:MultiStart', ...
            'Multistart search did not converge cleanly after %d attempts; returning the best finite point for diagnostics (fval = %g).', ...
            attempt,bestFval);
        P=bestP; fval=bestFval;
    else
        error('GrowthPredict:fit_model:MaxAttemptsReached', ...
            ['Fit failed after %d attempts (last exit flag: %g): no start point gave a valid objective value. ' ...
            'Common causes: a first data point equal to zero with fixI0 = 1, or data the model cannot follow.'], ...
            attempt,flagg);
    end
end

% Final evaluation: fval, fitcurve and residual from ONE call at the returned P.
% This call throws if the curve cannot be evaluated.
optimizerFval=fval;
[fval,fitcurve]=growthObjective(P,tvecFit,ydata,flag1,method1,conditionOnFirst);

residual=fitcurve-ydata;

tolB=1e-3;
atLB=false(1,nz); atUB=false(1,nz);
atLB(free)=P(free)<=LB(free)+tolB*abs(LB(free));
atUB(free)=P(free)>=UB(free)-tolB*abs(UB(free));

effectiveLB = LB;
if latent
    effectiveLB(4) = max(LB(4),P(5)+gap);
    if UB(4)>LB(4), atLB(4) = P(4)<=effectiveLB(4)*(1+tolB); end
end

% Escape from a binding data-derived interval for r. The interval [r0/20, 20*r0]
% comes from the slope of log incidence over the first 7 points; with small early
% counts that slope can be far too small and the interval then excludes the
% growth rate the rest of the window supports (the fit ends on the r bound with
% p and K on their bounds as well). When the fit lands on that bound, refit once
% from the current solution with r allowed in [1e-3, 10]/DT (the default interval
% used when there is no growth signal) and keep the result if it is better. The
% widened bounds are returned in fitDiagnostics, so bootstrap refits use them too.
if ~boundsSupplied && ~rBoundsUser && flag1~=5 && (atLB(1) || atUB(1)) && (LB(1)>1e-3/DT || UB(1)<10/DT)

    wideopts=fitopts;
    if ~isstruct(wideopts)
        wideopts=struct();
    end
    wideopts.LB=LB;
    wideopts.UB=UB;
    wideopts.LB(1)=min(LB(1),1e-3/DT);
    wideopts.UB(1)=max(UB(1),10/DT);

    [P2,residual2,fitcurve2,forecastcurve2,timevect22,initialguess2,fval2,flagg2,fitDiagnostics2]= ...
        fit_model(data1,P,fixI0,numstartpoints,DT,flagX,forecastingperiod,wideopts);

    % Widening is part of the same search. An unconfirmed, materially
    % better endpoint invalidates the original boundary fit too.
    unconfirmed=flagg2<=0 && isfinite(fval2) && fval-fval2>localAgreementTolerance(fval2,methodFit);
    if (flagg2>0 && (flagg<=0 || fval2<fval)) || unconfirmed
        warning('GrowthPredict:fit_model:RBoundsWidened', ...
            ['The fit ended on the data-derived bound of r (%g in [%g, %g]); refitted with r in [%g, %g]: ' ...
            'r = %g, objective %g -> %g, exit flag %g.'],P(1),LB(1),UB(1),wideopts.LB(1),wideopts.UB(1),P2(1),fval,fval2,flagg2);
        P=P2; residual=residual2; fitcurve=fitcurve2; forecastcurve=forecastcurve2; timevect2=timevect22;
        initialguess=[initialguess;initialguess2]; fval=fval2; flagg=flagg2;
        fitDiagnostics=fitDiagnostics2;
        fitDiagnostics.rBoundsWidened=true;
        return
    end

    % the wider interval did not help: restore the state of this call
    timevect=data1(:,1)*DT;
    ydata=data1(:,2);

end

if nargout>8
    % Use the returned fit as reference even if polishing improved the
    % endpoint. If the wider search won, its own diagnostics returned above.
    agreementTolerance=localAgreementTolerance(fval,methodFit);
    converged=startExitflags>0 & isfinite(startObjectives);
    nAttempted=numel(startExitflags);
    nConverged=nnz(converged);
    nNearOptimal=0;
    convergenceRate=NaN; nearOptimalRate=NaN; startAgreement=NaN;
    if nAttempted>0
        convergenceRate=nConverged/nAttempted;
        if flagg>0
            nNearOptimal=nnz(converged & abs(startObjectives-fval)<=agreementTolerance);
            nearOptimalRate=nNearOptimal/nAttempted;
        end
    end
    if nFree==0
        startAgreement=1;
    elseif flagg>0 && nConverged>=2
        startAgreement=nNearOptimal/nConverged;
    end
    fitDiagnostics=struct('LB',LB,'UB',UB,'effectiveLB',effectiveLB, ...
        'kBoundMode',kMode,'kGap',gap,'freeIndex',free,'nFree',nFree,'conditionOnFirst',conditionOnFirst, ...
        'logscaleMask',tf,'seed',z0,'objectiveAtSeed',f0,'objectiveScale',rescale.scaleAfter, ...
        'optimizerObjective',optimizerFval,'finalObjective',fval, ...
        'exitflag',flagg,'attempts',attempt,'startAgreement',startAgreement, ...
        'nAttempted',nAttempted,'nConverged',nConverged,'nNearOptimal',nNearOptimal, ...
        'convergenceRate',convergenceRate,'nearOptimalRate',nearOptimalRate, ...
        'agreementTolerance',agreementTolerance,'startObjectives',startObjectives, ...
        'startExitflags',startExitflags,'startTrace',startTrace, ...
        'startTraceColumns','attempt,start,exitflag,objective,r,p,a,K,I0,alpha,d', ...
        'inferiorAttempts',inferiorAttempts,'solverAlgorithm',solverAlgorithm,'solverTrace',solverTrace, ...
        'solverTraceColumns','attempt,multiStartExitFlag,reportedLocalExitFlag', ...
        'numberOfStarts',size(starts,1),'rescalePass',rescale, ...
        'atLB',atLB,'atUB',atUB,'boundTolerance',tolB,'boundsSupplied',boundsSupplied, ...
        'rBoundsWidened',false);
end

if forecastingperiod<1

    forecastcurve=fitcurve;
    timevect2=timevect;

else

    steps=(1:forecastingperiod)*DT;
    timevect2=[timevect' timevect(end)+steps];
    forecastcurve=growthIncidenceCurve(P,[tvecFit' tvecFit(end)+steps],flag1);

end

end % fit_model


% <============================================================================>
% <============================ Local functions ===============================>
% <============================================================================>

function tol=localAgreementTolerance(reference,method)
% Omitted count log-factorials shift the objective but cancel in a gap.
if method==0
    tol=1e-4*max(1,abs(reference));
else
    tol=0.01+100*eps(max(1,abs(reference)));
end
end

function [endQ,values,flags]=localRunStarts(startQ,fqs,fq,options,runParallel)
% Index by input start in both execution modes, independent of finish order.
[n,d]=size(startQ);
endQ=NaN(n,d); values=Inf(n,1); flags=zeros(n,1);
if runParallel
    parfor k=1:n
        [endQ(k,:),values(k),flags(k)]=localSolve(startQ(k,:),fqs,fq,options);
    end
else
    for k=1:n
        [endQ(k,:),values(k),flags(k)]=localSolve(startQ(k,:),fqs,fq,options);
    end
end
end

function [q,value,flag]=localSolve(q0,fqs,fq,options)
% fqs is scaled and bounded. Evaluate the endpoint in the original units
% so an invalid trial's finite penalty cannot count as convergence.
[q,~,flag]=fmincon(fqs,q0,[],[],[],[],zeros(size(q0)),ones(size(q0)),[],options);
value=Inf;
if numel(q)~=numel(q0) || ~isreal(q) || any(~isfinite(q(:)))
    q=NaN(size(q0));
    return
end
q=min(max(q(:)',0),1);
value=fq(q);
end

function val=localFlag(fitopts,name,default)
val=default;
if isstruct(fitopts) && isfield(fitopts,name) && ~isempty(fitopts.(name))
    val=logical(fitopts.(name));
end
end

function starts=localMakeStarts(nBox,nJit,LBt,UBt,t0,free,lhsOK)
% Start points in the optimizer's (possibly log10) coordinates, one per row.
%   nBox points cover the box of the free coordinates,
%   nJit points are jittered copies of the seed (sd = 5% of each range),
%   the seed itself is always the last row.
nz=numel(t0);
nF=numel(free);
span=UBt-LBt;

S1=repmat(t0,nBox,1);
if nBox>0 && nF>0
    if lhsOK
        X=lhsdesign(nBox,nF,'criterion','maximin','iterations',50);
    else
        X=rand(nBox,nF);
    end
    S1(:,free)=repmat(LBt(free),nBox,1)+X.*repmat(span(free),nBox,1);
end

S2=repmat(t0,nJit,1);
if nJit>0 && nF>0
    S2(:,free)=S2(:,free)+0.05*randn(nJit,nF).*repmat(span(free),nJit,1);
    S2=min(max(S2,repmat(LBt,nJit,1)),repmat(UBt,nJit,1));
end

starts=[S1;S2;t0];
starts=unique(starts,'rows','stable');
starts=reshape(starts,[],nz);
end

function [low,high]=localGapLimits(I0,km,useLog)
% Unit coordinate spans the admissible gap K-I0 conditional on this I0.
low = max(km.gap, km.lo-I0);
high = max(low, km.hi-I0);
if useLog, low=log10(low); high=log10(high); end
end

function T=localToT(Z,tf,km)
T=Z;
if any(tf)
    T(:,tf)=log10(max(Z(:,tf),realmin));
end
if ~isempty(km)
    [low,high]=localGapLimits(Z(:,5),km,tf(4));
    width=max(km.gap,Z(:,4)-Z(:,5));
    if tf(4), width=log10(width); end
    span=high-low;
    span(span<=0)=1;
    T(:,4)=min(max((width-low)./span,0),1);
end
end

function Z=localFromT(T,tf,km)
Z=T;
if any(tf)
    Z(:,tf)=10.^T(:,tf);
end
if ~isempty(km)
    [low,high]=localGapLimits(T(:,5),km,tf(4));
    width=low+T(:,4).*(high-low);
    if tf(4), width=10.^width; end
    Z(:,4)=min(max(T(:,5)+width,km.lo),km.hi);
end
end

function U=localToQ(Z,tf,free,LBt,spanT,km)
% Rows of Z (original units) -> rows of U (unit box, free coordinates only).
T=localToT(Z,tf,km);
n=size(T,1);
U=(T(:,free)-repmat(LBt(free),n,1))./repmat(spanT(free),n,1);
U=min(max(U,0),1);
end

function Z=localFromQ(U,tf,free,LBt,spanT,z0,km)
% Rows of U (unit box, free coordinates) -> rows of Z (original units, full
% vector). Fixed coordinates are taken from the seed z0.
nF=numel(free);
if size(U,2)~=nF && size(U,1)==nF
    U=U.';                               % a single point passed as a column
end
n=size(U,1);
U=min(max(U,0),1);
T=repmat(localToT(z0,tf,km),n,1);
T(:,free)=repmat(LBt(free),n,1)+U.*repmat(spanT(free),n,1);
Z=localFromT(T,tf,km);
end

function g=localBound(v)
% Monotone, bounded transform of the scaled objective handed to fmincon.
%   v <= T       : g = v
%   v >  T       : g = T + log1p(v - T)   (continuous, <= T + 710)
%   v not finite : g = T + FAILGAP        (a failed solve)
% A failed trial is therefore worse than every finite objective value.
T=1e6; FAILGAP=1e3;
if ~isfinite(v) || ~isreal(v)
    g=T+FAILGAP;
elseif v>T
    g=T+log1p(v-T);
else
    g=v;
end
end

