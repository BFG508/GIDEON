function Phi = smallStepStateTransition(F, dt, order, maxNorm)
%==========================================================================
% smallStepStateTransition - Fast, accuracy-controlled state transition.
%
% Computes exp(F*dt). For the millisecond-scale propagation steps used by
% GIDEON, a short Taylor series is substantially faster than MATLAB expm while
% retaining machine-level accuracy. If the scaled matrix is too large, the
% routine automatically falls back to expm, so this optimization never changes
% the mathematical model merely because a user selects a larger integration
% step or more aggressive dynamics.
%
% Inputs:
%   F       - Continuous-time dynamics matrix
%   dt      - Propagation interval [s]
%   order   - Taylor order; default 6
%   maxNorm - Maximum ||F*dt||_1 for series branch; default 0.05
%==========================================================================

    if nargin < 3 || isempty(order), order = 6; end
    if nargin < 4 || isempty(maxNorm), maxNorm = 0.05; end
    validateattributes(dt,{'numeric'},{'scalar','real','finite','nonnegative'});
    validateattributes(order,{'numeric'},{'scalar','integer','>=',2,'<=',16});
    if size(F,1) ~= size(F,2)
        error('GIDEON:StateTransition','F must be square.');
    end

    n = size(F,1);
    if dt == 0
        Phi = eye(n);
        return;
    end

    A = F * dt;
    if norm(A,1) > maxNorm
        Phi = expm(A);
        return;
    end

    Phi = eye(n);
    term = eye(n);
    for k = 1:order
        term = (term * A) / k;
        Phi = Phi + term;
    end
end
