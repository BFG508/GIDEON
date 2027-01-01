function [qEst, DCMEst, triadInfo] = solveTRIADAttitude(meas, nSTR)
%==========================================================================
% solveTRIADAttitude: Solve attitude determination using TRIAD algorithm
%                     for two-vector observations.
%
% Inputs:
%   meas       - Structure array (1 x nSTR) with star tracker measurements:
%                .nStars          - Number of detected stars
%                .rBody           - 3xM unit vectors in body frame
%                .rECIRef        - 3xM reference unit vectors in ECI frame
%                .weights         - Mx1 measurement weights (normalized)
%   nSTR       - Number of active star trackers.
%
% Outputs:
%   qEst      - Optimal attitude quaternion [qw; qx; qy; qz] (4x1).
%   DCMEst    - Direction Cosine Matrix (ECI-to-Body, 3x3).
%   triadInfo - Structure with diagnostic information:
%                .nObs            - Total number of observations
%                .lossWahba       - Wahba loss function value
%                .residuals       - Nx1 angular residuals [rad]
%                .status          - String indicating solution quality
%                .weightPrimary   - Weight of primary observation
%                .weightSecondary - Weight of secondary observation
%
% Method:
%   1. Select a high-quality primary and a quality/geometry-conditioned secondary.
%   2. Construct orthonormal triads in both reference and body frames:
%      - r1 = v1 (primary reference vector, normalized)
%      - r2 = (v1 × v2) / ||v1 × v2|| (perpendicular direction)
%      - r3 = r1 × r2 (completes right-handed triad)
%      - Same construction for body frame: w1, w2, w3
%   3. Compute DCM directly: A = [w1 w2 w3] * [r1 r2 r3]ᵀ
%   4. Extract quaternion from DCM using Shepperd's method.
%
% References:
%   - Black, H. D. (1964).
%     "A Passive System for Determining the Attitude of a Satellite".
%     AIAA journal, 2(7), 1350-1351.
%   - Shuster, M. D., & Oh, S. D. (1981).
%     "Three-Axis Attitude Determination from Vector Observations".
%     Journal of guidance and Control, 4(1), 70-77.
%   - Shuster, M. D. (2007).
%     "The Optimization of TRIAD".
%     The Journal of the Astronautical Sciences, 55(2), 245-257.
%
% Notes:
%   - Requires exactly 2 observations (nObs ≥ 2).
%   - Primary vector preserved exactly; secondary projected orthogonally.
%   - Scalar-first quaternion convention: [qw; qx; qy; qz].
%   - TRIAD is optimal when σ₁ << σ₂ (primary much more accurate).
%   - For equal-weighted observations, QUEST is generally superior.
%   - Observations must be non-collinear (v1 × v2 ≠ 0).
%==========================================================================

    fprintf('\n=== Executing TRIAD Algorithm ===\n');

    % Count total number of observations for validation
    nTotalObs = sum([meas.nStars]);
    fprintf(' Total observations: %d stars\n', nTotalObs);

    % Validate sufficient observations for TRIAD (minimum 2 required)
    if nTotalObs < 2
        error('Insufficient observations (%d < 2). TRIAD requires ≥ 2 stars.', nTotalObs);
    end

    % Pre-allocate arrays (avoids dynamic growth warning)
    rBodyAll   = zeros(3, nTotalObs);
    rECIAll    = zeros(3, nTotalObs);
    weightsAll = zeros(1, nTotalObs);

    % Aggregate measurements from all active star trackers
    idxStart = 1;
    for iSTR = 1:nSTR
        if meas(iSTR).nStars > 0
            idxEnd = idxStart + meas(iSTR).nStars - 1;

            rBodyAll(:, idxStart:idxEnd) = meas(iSTR).rBody;
             rECIAll(:, idxStart:idxEnd) = meas(iSTR).rECIRef;
             weightsAll(idxStart:idxEnd) = meas(iSTR).weights;

            idxStart = idxEnd + 1;
        end
    end

    % Normalize weights to sum to unity
    weightsAll = weightsAll / sum(weightsAll);

    % Select the most accurate primary observation.  Select the secondary
    % by combining measurement quality with geometric conditioning.  A pair
    % of two bright but nearly collinear stars is a poor TRIAD pair.
    [weightPrimary, idxPrimary] = max(weightsAll);
    geomScore = -inf(1,nTotalObs);
    for j = 1:nTotalObs
        if j == idxPrimary, continue; end
        c = max(min(dot(rECIAll(:,idxPrimary),rECIAll(:,j)),1),-1);
        sin2 = max(0,1-c^2);
        geomScore(j) = weightsAll(j)*sin2;
    end
    [~,idxSecondary] = max(geomScore);
    weightSecondary = weightsAll(idxSecondary);

    v1Ref  =  rECIAll(:, idxPrimary);
    v2Ref  =  rECIAll(:, idxSecondary);
    w1Body = rBodyAll(:, idxPrimary);
    w2Body = rBodyAll(:, idxSecondary);

    fprintf(' Primary vector:   weight = %.4f (highest accuracy)\n', weightPrimary);
    fprintf(' Secondary vector: weight = %.4f\n'                   , weightSecondary);

    % Validate non-collinearity (vectors must not be parallel)
    crossRef       = cross(v1Ref, v2Ref);
    crossBody      = cross(w1Body, w2Body);
    crossRefNorm  = norm(crossRef);
    crossBodyNorm = norm(crossBody);

    if crossRefNorm < 1e-6 || crossBodyNorm < 1e-6
        error(['Collinear vectors detected (||v1 × v2|| = %.2e). ', ...
               'TRIAD requires non-parallel observations.'], ...
               min(crossRefNorm, crossBodyNorm));
    end

    % Compute angle between vectors (for diagnostics)
    angleBetween = acosd(max(min(dot(v1Ref, v2Ref), 1), -1));
    fprintf(' Angle between vectors: %.2f deg ', angleBetween);
    if angleBetween > 30 && angleBetween < 150
        fprintf('✓ Good separation\n');
    elseif angleBetween > 15 && angleBetween < 165
        fprintf('○ Acceptable separation\n');
    else
        fprintf('⚠ Poor separation (near-collinear)\n');
    end

    %% ====================================================================
    % CONSTRUCT ORTHONORMAL TRIADS (TRIAD Algorithm Core)
    % =====================================================================
    % Reference frame triad (ECI frame):
    %   r1 = v1 / ||v1||              (primary direction, preserved exactly)
    %   r2 = (v1 × v2) / ||v1 × v2||  (perpendicular to plane of v1 and v2)
    %   r3 = r1 × r2                  (completes right-handed orthonormal triad)

    r1Ref = v1Ref / norm(v1Ref);    % Normalize primary (redundant if already unit)
    r2Ref = crossRef / crossRefNorm; % Perpendicular direction
    r3Ref = cross(r1Ref, r2Ref);    % Complete triad

    % Body frame triad (satellite frame):
    %   w1 = w1Body / ||w1Body||    (primary direction, preserved exactly)
    %   w2 = (w1 × w2) / ||w1 × w2||  (perpendicular to plane of w1 and w2)
    %   w3 = w1 × w2                  (completes right-handed orthonormal triad)

    w1BodyNorm = w1Body / norm(w1Body);         % Normalize primary (redundant if already unit)
    w2BodyNorm = crossBody / crossBodyNorm;      % Perpendicular direction
    w3BodyNorm = cross(w1BodyNorm, w2BodyNorm); % Complete triad

    % Assemble triads as column matrices
    mRef  = [r1Ref, r2Ref, r3Ref];                % Reference triad (3×3)
    mBody = [w1BodyNorm, w2BodyNorm, w3BodyNorm]; % Body triad (3×3)

    %% ====================================================================
    % COMPUTE ATTITUDE MATRIX (Direction Cosine Matrix)
    % =====================================================================
    % DCM transforms reference frame to body frame:
    %   w_i = A * r_i  for i = 1, 2, 3
    % Therefore:
    %   A = [w1 w2 w3] * [r1 r2 r3]ᵀ = mBody * mRefᵀ

    DCMEst = mBody * mRef';

    %% ====================================================================
    % EXTRACT QUATERNION FROM DCM (Shepperd's Method)
    % =====================================================================
    % Use custom DCM-to-quaternion conversion (already available in codebase)
    qEst = dcm2quat(DCMEst);

    fprintf(' Quaternion (est): [%.6f, %.6f, %.6f, %.6f]\n', qEst);

    %% ====================================================================
    % COMPUTE WAHBA LOSS FUNCTION AND RESIDUALS
    % =====================================================================
    % Evaluate fit quality by computing residuals for all observations
    % (not just the two used in TRIAD construction)

    lossWahba = 0;
    residuals = zeros(nTotalObs, 1);

    for i = 1:nTotalObs
        % Residual vector: difference between observed and predicted body vector
        residualVec = rBodyAll(:,i) - DCMEst * rECIAll(:,i);
        lossWahba = lossWahba + weightsAll(i) * norm(residualVec)^2;

        % Angular residual: angle between observed and predicted directions
        cosAngle = dot(rBodyAll(:,i), DCMEst * rECIAll(:,i));
        cosAngle = max(min(cosAngle, 1), -1); % Clamp to [-1, 1] for numerical stability
        residuals(i) = acos(cosAngle);
    end

    % Compute residual statistics in arcsec
    residualMean = rad2deg(mean(residuals)) * 3600;
    residualStd  = rad2deg(std(residuals)) * 3600;
    residualMax  = rad2deg(max(residuals)) * 3600;

    %% ====================================================================
    % AUTOMATIC VALIDATION WITH STATUS INDICATORS
    % =====================================================================
    fprintf('\n--- Solution Quality Assessment ---\n');

    % 1. Wahba loss validation (should be near-zero for good fit)
    if lossWahba < 1e-6
        lossStatus = '✓ Excellent';
        lossComment = '(near-perfect fit)';
    elseif lossWahba < 1e-3
        lossStatus = '✓ Good';
        lossComment = '(low noise)';
    elseif lossWahba < 0.1
        lossStatus = '○ Acceptable';
        lossComment = '(moderate noise/motion blur)';
    elseif lossWahba < 1.0
        lossStatus = '⚠ High';
        lossComment = '(significant noise/misalignment)';
    else
        lossStatus = '❌ Poor';
        lossComment = '(check measurement consistency)';
    end
    fprintf(' Wahba loss:        %.8f    %s %s\n', lossWahba, lossStatus, lossComment);

    % 2. Residual validation (depends on sensor specs and operational conditions)
    fprintf(' Residual (mean):   %.4f arcsec ', residualMean);
    if residualMean < 10
        fprintf('✓ Excellent (better than typical STR)\n');
        overallStatus = 'EXCELLENT';
    elseif residualMean < 30
        fprintf('✓ Good (within high-accuracy STR specs)\n');
        overallStatus = 'GOOD';
    elseif residualMean < 100
        fprintf('○ Acceptable (within standard STR specs)\n');
        overallStatus = 'ACCEPTABLE';
    elseif residualMean < 500
        fprintf('⚠ High (motion blur or moderate noise)\n');
        overallStatus = 'HIGH NOISE';
    else
        fprintf('❌ Poor (check data quality)\n');
        overallStatus = 'POOR';
    end

    fprintf(' Residual (std):    %.4f arcsec ', residualStd);
    if residualStd < residualMean * 0.5
        fprintf('✓ Consistent\n');
    elseif residualStd < residualMean * 1.0
        fprintf('○ Moderate scatter\n');
    else
        fprintf('⚠ High variance (possible outliers)\n');
    end

    fprintf(' Residual (max):    %.4f arcsec ', residualMax);
    if residualMax < residualMean * 3
        fprintf('✓ No outliers\n');
    else
        fprintf('⚠ Potential outlier detected\n');
    end

    % 3. Quaternion norm validation
    qNorm = norm(qEst);
    fprintf(' Quaternion norm:   %.10f  ', qNorm);
    if abs(qNorm - 1.0) < 1e-10
        fprintf('✓ Unit quaternion\n');
    else
        fprintf('⚠ Non-unit (%.2e error)\n', abs(qNorm - 1.0));
    end

    % 4. DCM validation (orthogonality and determinant)
    dcmDet = det(DCMEst);
    dcmOrthoErr = norm(DCMEst * DCMEst' - eye(3), 'fro');

    fprintf(' DCM determinant:   %.10f  ', dcmDet);
    if abs(dcmDet - 1.0) < 1e-10
        fprintf('✓ Valid rotation\n');
    else
        fprintf('⚠ Non-orthogonal (%.2e error)\n', abs(dcmDet - 1.0));
    end

    fprintf(' DCM orthogonality: %.2e      ', dcmOrthoErr);
    if dcmOrthoErr < 1e-10
        fprintf('✓ Orthogonal\n');
    else
        fprintf('⚠ Error (check triad construction)\n');
    end

    % 5. TRIAD-specific validation: Check if unused observations are consistent
    if nTotalObs > 2
        fprintf('\n--- Additional Observations Assessment ---\n');
        unusedIdx = setdiff(1:nTotalObs,[idxPrimary,idxSecondary]);
        residualsUnused    = residuals(unusedIdx);
        residualUnusedMean = rad2deg(mean(residualsUnused)) * 3600;
        fprintf(' Unused obs residual (mean): %.4f arcsec ', residualUnusedMean);
        if residualUnusedMean < 1.5 * residualMean
            fprintf('✓ Consistent with TRIAD solution\n');
        else
            fprintf('⚠ Higher than primary/secondary (consider QUEST)\n');
        end
    end

    %% ====================================================================
    % PACKAGE DIAGNOSTIC INFORMATION
    % =====================================================================

    triadInfo.nObs            = nTotalObs;
    triadInfo.lossWahba       = lossWahba;
    triadInfo.residuals       = residuals;
    triadInfo.residualMean    = residualMean;
    triadInfo.residualStd     = residualStd;
    triadInfo.residualMax     = residualMax;
    triadInfo.weights         = weightsAll;
    triadInfo.status          = overallStatus;
    triadInfo.qNorm           = qNorm;
    triadInfo.dcmDeterminant = dcmDet;
    triadInfo.dcmOrthoErr    = dcmOrthoErr;
    triadInfo.weightPrimary   = weightPrimary;
    triadInfo.weightSecondary = weightSecondary;
    triadInfo.angleBetween    = angleBetween;
    triadInfo.idxPrimary      = idxPrimary;
    triadInfo.idxSecondary    = idxSecondary;
end