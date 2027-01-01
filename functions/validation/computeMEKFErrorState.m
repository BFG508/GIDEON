function errorState = computeMEKFErrorState(qEst, stateEst, qTrue, gyroRwTrue, gyroGmTrue, magGmTrue)
%==========================================================================
% computeMEKFErrorState - Assemble the MEKF error state with the sign
%                         convention of the filter covariance.
%
% Inputs:
%   qEst, qTrue - Estimated/true ECI-to-Body quaternions, 4x1
%   stateEst    - MEKF state; elements 4:6, 7:9 and 10:12 are the gyro
%                 random-walk, gyro GM and MAG GM biases
%   gyroRwTrue  - True calibrated gyro RW/turn-on bias, 3x1          [rad/s]
%   gyroGmTrue  - True calibrated gyro GM bias, 3x1                  [rad/s]
%   magGmTrue   - True calibrated MAG GM bias, 3x1                      [nT]
%
% Outputs:
%   errorState  - [attitude; gyro RW; gyro GM; MAG GM], 12x1
%
% Notes:
%   Every block is TRUE minus ESTIMATED. The attitude error q_est^-1*q_true
%   already has that sign, so the bias blocks must match it: mixing signs
%   leaves the marginal NEES unchanged but corrupts every cross-covariance
%   term of the joint NEES.
%==========================================================================

    errorState = [attitudeErrorVector(qEst, qTrue); ...
                  gyroRwTrue(:) - reshape(stateEst(4:6),3,1); ...
                  gyroGmTrue(:) - reshape(stateEst(7:9),3,1); ...
                  magGmTrue(:) - reshape(stateEst(10:12),3,1)];
end
