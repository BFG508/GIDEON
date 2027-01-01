function interval = chiSquareInterval(alpha, dof, nAverages)
%==========================================================================
% chiSquareInterval - Compute a two-sided chi-square consistency interval.
%
% Inputs:
%   alpha     - Total probability outside the two-sided interval            [-]
%   dof       - Degrees of freedom of one NEES/NIS statistic                [-]
%   nAverages - Number of independent samples averaged into ANEES/ANIS      [-]
%               Optional; default = 1
%
% Outputs:
%   interval  - Lower and upper consistency limits                         [1x2]
%
% Method:
%   The equivalent chi-square degrees of freedom are dof*nAverages. Bounds
%   are evaluated through gammaincinv and divided by nAverages so the helper
%   does not require Statistics and Machine Learning Toolbox chi2inv.
%==========================================================================

    if nargin < 3, nAverages = 1; end
    nu = dof*nAverages;
    interval = [2*gammaincinv(alpha/2,nu/2), ...
                2*gammaincinv(1-alpha/2,nu/2)] / nAverages;
end
