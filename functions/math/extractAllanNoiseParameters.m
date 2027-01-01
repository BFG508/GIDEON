function params = extractAllanNoiseParameters(tau, adev)
%==========================================================================
% extractAllanNoiseParameters - Identify white-noise, bias-instability and
%                               random-walk coefficients from an Allan
%                               deviation curve (IEEE Std 952, Annex C).
%
% Inputs:
%   tau  - Averaging times, strictly increasing                          [s]
%   adev - Allan deviation at each tau                       [signal units]
%
% Outputs:
%   params.N      - White-noise coefficient, sigma(tau) = N/sqrt(tau),
%                   read at tau = 1 s         [signal units * sqrt(s)]
%   params.B      - Bias instability, sigma_min / sqrt(2*ln(2)/pi)
%                   (flicker-noise floor, 0.664 factor)       [signal units]
%   params.K      - Random-walk coefficient, sigma(tau) = K*sqrt(tau/3),
%                   fitted on the +1/2-slope region           [units/sqrt(s)]
%                   NaN when the record is too short to expose that region.
%   params.tauMin - Averaging time of the Allan-deviation minimum          [s]
%
% Notes:
%   The +1/2-slope region is accepted only when the local log-log slope
%   exceeds 0.35 after the minimum; otherwise K is reported as not
%   identifiable instead of being read from a white-noise-dominated point.
%==========================================================================

    tau = tau(:); adev = adev(:);
    if numel(tau) ~= numel(adev) || numel(tau) < 2
        error('GIDEON:AllanInput','tau and adev must be vectors of equal length >= 2.');
    end

    logT = log(tau); logS = log(adev);

    % White noise: sigma(1 s) on the -1/2 slope (extrapolated if needed).
    if tau(1) <= 1 && tau(end) >= 1
        params.N = exp(interp1(logT, logS, 0, 'linear'));
    else
        params.N = adev(1) * sqrt(tau(1));
    end

    % Bias instability: flicker floor, sigma_min = sqrt(2 ln2 / pi) * B.
    [sigmaMin, iMin] = min(adev);
    params.B = sigmaMin / sqrt(2*log(2)/pi);
    params.tauMin = tau(iMin);

    % Random walk: sigma(tau) = K * sqrt(tau/3) on the +1/2-slope region.
    slope = diff(logS) ./ diff(logT);
    rising = find(slope > 0.35) + 1;
    rising = rising(rising > iMin);
    if isempty(rising)
        params.K = NaN;
    else
        params.K = median(adev(rising) .* sqrt(3 ./ tau(rising)));
    end
end
