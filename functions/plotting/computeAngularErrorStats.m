function stats = computeAngularErrorStats(errorDeg)
%==========================================================================
% computeAngularErrorStats - Toolbox-independent angular-error statistics.
%
% Input:
%   errorDeg - Angular-error samples [deg]
%
% Output fields:
%   meanDeg, rmsDeg, p95Deg, maxDeg, n
%
% The percentile uses linear interpolation on the empirical CDF and does not
% require Statistics and Machine Learning Toolbox.
%==========================================================================

    x = double(errorDeg(:));
    x = x(isfinite(x));
    if isempty(x)
        stats = struct('meanDeg',NaN,'rmsDeg',NaN,'p95Deg',NaN, ...
                       'maxDeg',NaN,'n',0);
        return;
    end

    stats.meanDeg = mean(x);
    stats.rmsDeg = sqrt(mean(x.^2));
    stats.p95Deg = localPercentile(x,95);
    stats.maxDeg = max(x);
    stats.n = numel(x);
end

function q = localPercentile(x,p)
    x = sort(x(:));
    n = numel(x);
    if n == 1
        q = x;
        return;
    end
    u = 1 + (n-1)*(p/100);
    lo = floor(u);
    hi = ceil(u);
    if lo == hi
        q = x(lo);
    else
        a = u-lo;
        q = (1-a)*x(lo) + a*x(hi);
    end
end
