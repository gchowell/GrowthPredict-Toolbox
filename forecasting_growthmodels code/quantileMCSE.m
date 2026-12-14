function [mcseLB,mcseUB,mcseSCI] = quantileMCSE(Phatss,B2)
%QUANTILEMCSE  Monte Carlo standard error of the reported bootstrap interval.
%
%   [mcseLB,mcseUB,mcseSCI] = quantileMCSE(Phatss,B2)
%
%   Phatss   M-by-d bootstrap estimates, one column per parameter
%   B2       number of resamples (the runners use 500)
%
%   Resamples the rows of Phatss with replacement B2 times, recomputes the 2.5%
%   and 97.5% quantiles and the log width log10(q97.5/q2.5) of every column,
%   and returns the standard deviation across resamples: the seed-to-seed noise
%   of the interval limits and of SCI. No refits are performed. Columns without
%   spread (fixed parameters) and all-NaN columns give NaN. The log width is
%   NaN where a quantile is not positive, as in growthIntervalLogWidth.m.
%
%   The resampling uses its own random stream, so the global generator, and
%   with it the bootstrap draws of later windows, is not affected.
%
%   Same calculation as quantileMCSE in the runners of QuantDiffForecast. The
%   former MCSE column, std/sqrt(M), is the standard error of the bootstrap
%   MEAN, which is not a reported quantity; it is kept as <p>_SE_bootmean.

[M,d] = size(Phatss);
mcseLB = NaN(1,d); mcseUB = NaN(1,d); mcseSCI = NaN(1,d);
if M<2 || B2<2
    return
end

seed = 20261030;
if exist('OCTAVE_VERSION','builtin')
    % Octave has no RandStream: use the global generator and restore its state.
    previousRng = rng;
    restoreRng = onCleanup(@() rng(previousRng)); %#ok<NASGU>
    rng(seed,'twister');
    idx = randi(M,M,B2);
else
    rs = RandStream('mt19937ar','Seed',seed);
    idx = randi(rs,M,M,B2);
end

for k = 1:d
    x = Phatss(:,k);
    if all(isnan(x)) || max(x)-min(x)==0
        continue                                   % fixed or degenerate
    end
    xr = reshape(x(idx),M,B2);                     % M-by-B2 resampled estimates
    q = quantile(xr,[0.025 0.975],1);              % 2-by-B2
    mcseLB(k) = std(q(1,:),0,2);
    mcseUB(k) = std(q(2,:),0,2);
    ok = q(1,:)>0 & q(2,:)>0;
    if nnz(ok)>=2
        mcseSCI(k) = std(log10(q(2,ok))-log10(q(1,ok)),0,2);
    end
end

end
