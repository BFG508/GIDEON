function y = applySensorQuantization(x, step, lowerLimit, upperLimit)
%==========================================================================
% applySensorQuantization - Apply saturation and uniform quantization.
%
% Inputs:
%   x          - Analog measurement
%   step       - Quantization step; <= 0 disables quantization
%   lowerLimit - Lower saturation limit
%   upperLimit - Upper saturation limit
%
% Outputs:
%   y - Saturated and quantized measurement
%==========================================================================

    if nargin < 3 || isempty(lowerLimit), lowerLimit = -inf; end
    if nargin < 4 || isempty(upperLimit), upperLimit = inf; end

    y = min(max(x,lowerLimit),upperLimit);
    if ~isempty(step) && all(step(:) > 0)
        y = round(y./step).*step;
    end
end
