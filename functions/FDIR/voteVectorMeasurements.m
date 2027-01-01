function vote = voteVectorMeasurements(packets, thresholdDeg)
%==========================================================================
% voteVectorMeasurements - Robust redundant-vector vote and angular outlier
%                          rejection using tangent-plane covariance weights.
%==========================================================================

    if nargin<2||isempty(thresholdDeg),thresholdDeg=12;end
    vote=fuseVectorMeasurements(packets,thresholdDeg);
end
