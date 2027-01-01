function rMAG = computeMAGNoise(MAG)
%==========================================================================
% computeMAGNoise: Computes MAG measurement noise covariance matrix based
%                  on white noise characteristics. Assumes isotropic,
%                  uncorrelated Gaussian noise across sensor axes.
%
% Inputs:
%    MAG   - Magnetometer structure with fields:
%            .sigmaWhite - White noise RMS [nT] (1σ)
%
% Outputs:
%    rMAG - Measurement noise covariance matrix (3x3) [nT²]
%            Diagonal matrix representing isotropic field measurement noise
%
% Method:
%    White noise from sensor datasheet (noise density × √bandwidth)
%    This helper returns white noise only. initializeEKFAttitude adds calibrated
%    quantization and residual dynamic-bias variance separately.
%==========================================================================

    % --- 1. White Noise RMS ---
    sigmaWhite = MAG.sigmaWhite;

    % --- 2. Isotropic Measurement Noise Covariance ---
    rMAG = sigmaWhite^2 * eye(3);

end
