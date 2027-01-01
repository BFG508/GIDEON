function packets = updateVectorReferencesFromNavigation(packets, rHatECI, epoch, t)
%==========================================================================
% updateVectorReferencesFromNavigation - Replace truth-derived inertial
% vector references by onboard-model references conditioned on navigation.
%
% Sensor generation legitimately uses physical truth. Estimator references
% must not. MAG uses IGRF at the PV-EKF position, Horizon uses estimated
% nadir, and Sun sensors use ephemeris minus estimated spacecraft position.
% Star-catalog inertial directions are navigation independent and unchanged.
%==========================================================================

    if isempty(packets),return;end
    rHat=rHatECI(:);absTime=epoch+seconds(t);
    Bhat=[];sunHat=[];nadirHat=[];
    for i=1:numel(packets)
        p=packets{i};
        if isempty(p)||~p.valid||~isfield(p,'metadata')||~isfield(p.metadata,'referenceECI'),continue;end
        typ=upper(string(p.type));
        p.metadata.referenceECITruth=p.metadata.referenceECI;
        switch typ
            case "MAG"
                if isempty(Bhat),Bhat=simulateGeomagneticField(0,rHat,absTime);end
                if norm(Bhat)>eps
                    p.metadata.referenceECI=Bhat/norm(Bhat);
                    p.metadata.referenceMagnitudeNT=norm(Bhat);
                    p.metadata.referenceSource="PV_EKF_IGRF";
                end
            case "HORIZON"
                if isempty(nadirHat),nadirHat=-rHat/norm(rHat);end
                p.metadata.referenceECI=nadirHat;
                p.metadata.referenceSource="PV_EKF_NADIR";
            case {"CSS","FSS"}
                if isempty(sunHat)
                    s=sunPosition(absTime)-rHat;sunHat=s/norm(s);
                end
                p.metadata.referenceECI=sunHat;
                p.metadata.referenceSource="PV_EKF_SUN_EPHEMERIS";
            otherwise
                % STR catalog references and other inertial references remain.
        end
        packets{i}=p;
    end
end
