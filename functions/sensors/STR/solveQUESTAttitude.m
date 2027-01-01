function [qEst, DCMEst, questInfo] = solveQUESTAttitude(meas, nSTR)
%==========================================================================
% solveQUESTAttitude - Solve Wahba's problem with Shuster's QUEST algorithm.
%
% Inputs:
%   meas      - Star-tracker structure array (1xnSTR):
%               .nStars   - Number of detected stars
%               .rBody    - Measured Body unit vectors, 3xM
%               .rECIRef - Catalog ECI unit vectors, 3xM
%               .weights  - Positive inverse-variance weights, M elements
%   nSTR      - Number of star trackers
%
% Outputs:
%   qEst      - Optimal ECI-to-Body quaternion [qw;qx;qy;qz], qw >= 0
%   DCMEst    - Corresponding ECI-to-Body direction cosine matrix
%   questInfo - Diagnostics: nObs, lambdaMax, iterations, rotationAxis
%               (0 = none, 1..3 = 180 deg reference rotation), lossWahba,
%               residuals [rad], residualMean/Std/Max [arcsec], weights
%
% Method (no eigen-decomposition is performed):
%   1. B = sum(w_i*b_i*r_i'), S = B+B', z = vee(B), sigma = trace(B).
%   2. Newton-Raphson on the characteristic polynomial
%        f(L) = L^4-(a+b)L^2-c*L+(a*b+c*sigma-d)
%      from L0 = sum(w) = 1, an upper bound of the largest root.
%   3. Closed-form quaternion [x; gamma] with
%        alpha = L^2-sigma^2+kappa, beta = L-sigma,
%        gamma = (L+sigma)*alpha-det(S), x = (alpha*I+beta*S+S^2)*z.
%   4. Method of sequential rotations: the reference frame is pre-rotated by
%      180 deg about the axis that maximizes |qw|, which removes the
%      singularity of the Gibbs-vector form at 180 deg rotations.
%
% References:
%   Shuster & Oh, "Three-Axis Attitude Determination from Vector
%   Observations", J. Guidance and Control 4(1), 1981.
%   Markley & Mortari, "How to Estimate Attitude from Vector Observations".
%==========================================================================

    trackers = meas(1:nSTR);
    trackers = trackers([trackers.nStars] > 0);
    nObs = sum([trackers.nStars]);
    if nObs < 2
        error('GIDEON:QUESTObservations', ...
              'QUEST requires at least two observations (%d available).', nObs);
    end
    bodyVec = [trackers.rBody];
    refVec = [trackers.rECIRef];
    weights = cell2mat(arrayfun(@(m) reshape(m.weights,1,[]), trackers, 'UniformOutput', false));
    weights = weights/sum(weights);

    B = (bodyVec.*weights)*refVec';

    % Sequential rotations: pre-rotating the references by 180 deg about axis
    % i multiplies B by diag(+1 at i, -1 elsewhere). trace(B) grows with qw^2,
    % so the largest trace selects the best-conditioned frame.
    flips = [1 1 1; 1 -1 -1; -1 1 -1; -1 -1 1];
    [~, best] = max(flips*diag(B));
    BRot = B.*flips(best,:);

    [qRot, lambdaMax, iterations] = questKernel(BRot);
    qFlip = zeros(4,1); qFlip(best) = 1;
    qEst = quatmultiply(qFlip, qRot);
    if qEst(1) < 0, qEst = -qEst; end
    DCMEst = quat2dcm(qEst);

    predicted = DCMEst*refVec;
    residuals = 2*asin(min(vecnorm(bodyVec-predicted)/2,1)).';
    toArcsec = 3600*180/pi;

    questInfo.nObs = nObs;
    questInfo.lambdaMax = lambdaMax;
    questInfo.iterations = iterations;
    questInfo.rotationAxis = best-1;
    questInfo.lossWahba = 0.5*sum(weights.*sum((bodyVec-predicted).^2,1));
    questInfo.residuals = residuals;
    questInfo.residualMean = mean(residuals)*toArcsec;
    questInfo.residualStd = std(residuals)*toArcsec;
    questInfo.residualMax = max(residuals)*toArcsec;
    questInfo.weights = weights;

    fprintf('\n=== QUEST Solution ===\n');
    fprintf('  Observations: %d | Newton iterations: %d | reference rotation: %d\n', ...
            nObs, iterations, questInfo.rotationAxis);
    fprintf('  Quaternion:   [%.6f, %.6f, %.6f, %.6f]\n', qEst);
    fprintf('  lambda_max:   %.12f | Wahba loss: %.3e\n', lambdaMax, questInfo.lossWahba);
    fprintf('  Residuals:    mean %.3f, std %.3f, max %.3f arcsec\n', ...
            questInfo.residualMean, questInfo.residualStd, questInfo.residualMax);
end

function [q, lambda, iterations] = questKernel(B)
    S = B+B';
    z = [B(2,3)-B(3,2); B(3,1)-B(1,3); B(1,2)-B(2,1)];
    sigma = trace(B);
    kappa = S(1,1)*S(2,2)-S(1,2)^2+S(1,1)*S(3,3)-S(1,3)^2+S(2,2)*S(3,3)-S(2,3)^2;
    delta = det(S);
    Sz = S*z;
    a = sigma^2-kappa;
    b = sigma^2+z'*z;
    c = delta+z'*Sz;
    d = Sz'*Sz;

    lambda = 1;
    maxIterations = 50;
    for iterations = 1:maxIterations
        f = lambda^4-(a+b)*lambda^2-c*lambda+(a*b+c*sigma-d);
        slope = 4*lambda^3-2*(a+b)*lambda-c;
        if slope <= 1e-12
            error('GIDEON:QUESTObservability', ...
                  'Attitude is unobservable: the observation vectors are nearly collinear.');
        end
        step = f/slope;
        lambda = lambda-step;
        if abs(step) < 1e-14, break; end
    end
    if abs(step) > 1e-10
        error('GIDEON:QUESTConvergence','QUEST Newton iteration did not converge.');
    end

    alpha = lambda^2-sigma^2+kappa;
    beta = lambda-sigma;
    gamma = (lambda+sigma)*alpha-delta;
    x = alpha*z+beta*Sz+S*Sz;
    q = [gamma; x];
    q = q/norm(q);
end
