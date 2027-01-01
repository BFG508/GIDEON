function omegaMean = intervalMeanBodyRate(t, q, omegaFirst)
%==========================================================================
% intervalMeanBodyRate - Mean Body angular rate over each sample interval,
%                        as delivered by a rate-integrating gyroscope.
%
% Inputs:
%   t          - Strictly increasing sample times, 1xN                   [s]
%   q          - ECI-to-Body quaternions [qw;qx;qy;qz], 4xN
%   omegaFirst - Rate assigned to the first sample (no preceding interval),
%                3x1; default zeros                                  [rad/s]
%
% Outputs:
%   omegaMean  - omegaMean(:,k) = Log(q(k-1)^-1 * q(k)) / (t(k)-t(k-1)),
%                the constant rate that maps q(k-1) exactly onto q(k)
%                with the right-multiplicative kinematics used by quatint
%                                                                   [rad/s]
%
% Notes:
%   A gyroscope whose white noise has sigma = N/sqrt(dt) reports the
%   interval-averaged rate (angle increment / dt). Feeding the filter this
%   quantity makes the truth consistent with its zero-order-hold propagation.
%==========================================================================

    if nargin < 3 || isempty(omegaFirst), omegaFirst = zeros(3,1); end
    t = t(:).';
    N = numel(t);
    if size(q,1) ~= 4 || size(q,2) ~= N
        error('GIDEON:IntervalRate','q must be 4xnumel(t).');
    end
    omegaMean = zeros(3,N);
    omegaMean(:,1) = omegaFirst(:);
    if N < 2, return; end
    dt = diff(t);
    if any(dt <= 0)
        error('GIDEON:IntervalRate','t must be strictly increasing.');
    end

    % dq = conj(q(k-1)) * q(k), vectorized Hamilton product.
    a = q(:,1:end-1); b = q(:,2:end);
    aw = a(1,:); av = -a(2:4,:);
    bw = b(1,:); bv = b(2:4,:);
    dw = aw.*bw - sum(av.*bv,1);
    dv = aw.*bv + bw.*av + cross(av,bv,1);
    flip = dw < 0;
    dw(flip) = -dw(flip); dv(:,flip) = -dv(:,flip);
    s = vecnorm(dv,2,1);
    scale = 2*ones(1,N-1);
    big = s > 1e-12;
    scale(big) = 2*atan2(s(big),dw(big))./s(big);
    omegaMean(:,2:end) = dv .* (scale ./ dt);
end
