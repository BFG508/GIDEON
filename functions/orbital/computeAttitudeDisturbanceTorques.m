function torques = computeAttitudeDisturbanceTorques(q, env, attParams, scParams)
%==========================================================================
% computeAttitudeDisturbanceTorques - Evaluate environmental Body torques
%                                     for the current attitude.
%==========================================================================

    c=gideonConstants();
    muEarth=c.muEarthM3S2;
    C=quat2dcm(q(:));

    sECI=env.sunPosECI(:)-env.rECI(:);
    rotated=C*[env.rECI(:),env.vRelECIMS(:),sECI,env.bECI(:)];
    rBody=rotated(:,1);vRelBody=rotated(:,2);sBody=rotated(:,3);BBodyT=rotated(:,4)*1e-9;
    rNorm=norm(rBody);rDir=rBody/max(rNorm,eps);
    torques.gg=(3*muEarth/max(rNorm^3,eps))*cross(rDir,attParams.I*rDir);

    torques.drag=zeros(3,1);
    if env.rhoKgM3>0
        vn=norm(vRelBody);
        if vn>1e-9
            forceDir=-vRelBody/vn;
            forceMag=0.5*env.rhoKgM3*vn^2*scParams.Cd*scParams.areaDrag;
            torques.drag=cross(scParams.dragCenterOfPressureBodyM(:),forceMag*forceDir);
        end
    end

    torques.srp=zeros(3,1);
    if env.illuminationFraction>0
        sd=norm(sBody);
        if sd>1e-9
            pressure=c.solarPressureNM2*(c.auM/sd)^2;
            force=-env.illuminationFraction*pressure*scParams.Cr*scParams.areaSRP*(sBody/sd);
            torques.srp=cross(scParams.srpCenterOfPressureBodyM(:),force);
        end
    end

    torques.mag=cross(attParams.dipole(:),BBodyT);
    torques.total=torques.gg+torques.drag+torques.srp+torques.mag;
end
