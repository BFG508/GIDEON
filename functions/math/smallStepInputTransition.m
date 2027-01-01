function Gamma = smallStepInputTransition(F, B, dt, order, maxNorm)
%==========================================================================
% smallStepInputTransition - Fast input/consider-state transition integral.
%
% Computes
%   Gamma = integral0^dt exp(F*tau) B d tau
% using the same small-step Taylor strategy as smallStepStateTransition.
% When ||F*dt|| is too large, an exact augmented matrix exponential is used.
%==========================================================================

    if nargin < 4 || isempty(order), order = 6; end
    if nargin < 5 || isempty(maxNorm), maxNorm = 0.05; end
    validateattributes(dt,{'numeric'},{'scalar','real','finite','nonnegative'});
    if size(F,1) ~= size(F,2) || size(F,1) ~= size(B,1)
        error('GIDEON:InputTransition','F and B dimensions are inconsistent.');
    end

    n = size(F,1);
    m = size(B,2);
    if dt == 0
        Gamma = zeros(n,m);
        return;
    end

    A = F * dt;
    if norm(A,1) > maxNorm
        aug = expm([F, B; zeros(m,n+m)] * dt);
        Gamma = aug(1:n,n+1:n+m);
        return;
    end

    % Integral series: B*dt + F*B*dt^2/2! + F^2*B*dt^3/3! + ...
    Gamma = B * dt;
    FpowerB = B;
    coeff = dt;
    for k = 1:order
        FpowerB = F * FpowerB;
        coeff = coeff * dt / (k+1);
        Gamma = Gamma + coeff * FpowerB;
    end
end
