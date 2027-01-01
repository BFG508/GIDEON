function [pred,H] = buildVectorMeasurementModelMEKF(EKF, packet)
%==========================================================================
% buildVectorMeasurementModelMEKF - Predicted 3-vector and full MEKF
%                                    Jacobian for one physical vector packet.
%
% MAG is modeled as a calibrated dimensional field measurement [nT]:
%   z = C(q) bECI + bMagGM + v
% This retains field magnitude and gives three measurement DOF. Other vector
% sensors are unit directions and are subsequently projected to a 2-D tangent
% plane by buildVectorBatchMeasurementMEKF.
%==========================================================================

    ref=packet.metadata.referenceECI(:);
    ref=ref/norm(ref);
    C=quat2dcm(EKF.qNom);
    n=numel(EKF.x);H=zeros(3,n);
    typ=upper(string(packet.type));

    if typ=="MAG" && isfield(EKF,'idx') && isfield(EKF.idx,'magGM')
        if ~isfield(packet.metadata,'referenceMagnitudeNT')
            error('GIDEON:MAGReferenceMagnitude','MAG packet requires referenceMagnitudeNT.');
        end
        Bfield=C*ref*packet.metadata.referenceMagnitudeNT;
        pred=Bfield+EKF.x(EKF.idx.magGM);
        H(:,EKF.idx.theta)=skew3(Bfield);
        H(:,EKF.idx.magGM)=eye(3);
    else
        pred=C*ref;pred=pred/norm(pred);
        H(:,EKF.idx.theta)=skew3(pred);
    end
end
