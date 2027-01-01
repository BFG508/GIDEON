function omegaRefBody = computeLVLHReferenceRateBody(qECI2B, rECI, vECI)
%==========================================================================
% computeLVLHReferenceRateBody - LVLH angular velocity expressed in Body.
%==========================================================================
    ref=computeLVLHFrame(rECI,vECI);
    C=quat2dcm(qECI2B(:));
    omegaRefBody=C*ref.dcmECI2LVLH'*ref.omegaLVLHLVLH;
end
