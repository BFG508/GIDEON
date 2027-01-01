function accel = computeOrbitAccelerations(t, rVec, vVec, scParams, epoch)
%==========================================================================
% computeOrbitAccelerations - Evaluate the single authoritative orbital
%                             acceleration model used by truth propagation.
%==========================================================================

    phys = gideonConstants();
    muEarth = phys.muEarthM3S2;
    wEarth  = phys.omegaEarthRadS;
    PSun    = phys.solarPressureNM2;
    AU      = phys.auM;

    rVec=rVec(:); vVec=vVec(:);
    rNorm=norm(rVec);
    aCentral=-muEarth*rVec/rNorm^3;
    aGravity=gravityJ2Acceleration(rVec);
    aJ2=aGravity-aCentral;

    % Keep GIDEON epochs explicitly UTC internally, but strip the TimeZone
    % only at Aerospace Toolbox boundaries to avoid zoned/unzoned datetime
    % incompatibilities on releases whose routines use unzoned reference epochs.
    currentTime=utcDatetimeForToolbox(epoch+seconds(t));
    % ECI (GCRF/J2000) -> mean-of-date -> Earth-fixed via GMST. Nutation
    % (< 20 arcsec) and polar motion are neglected in the density lookup.
    GMST=greenwichSiderealTime(currentTime);
    c=cos(GMST); s=sin(GMST);
    rMOD=precessionMatrixIAU76(currentTime)*rVec;
    rECEF=[c*rMOD(1)+s*rMOD(2);-s*rMOD(1)+c*rMOD(2);rMOD(3)];
    LLA=ecef2lla(rECEF','WGS84');
    alt=LLA(3);
    rho=0;

    % Co-rotating atmosphere. Wind is intentionally omitted from the baseline
    % plant; any future wind model should enter here rather than in sensors.
    vAtm=cross([0;0;wEarth],rVec);
    vRel=vVec-vAtm;
    if alt<=1000e3
        doy=day(currentTime,'dayofyear');
        doySec=hour(currentTime)*3600+minute(currentTime)*60+second(currentTime);
        [~,rhoOut]=atmosnrlmsise00(alt,LLA(1),LLA(2),year(currentTime), ...
            doy,doySec,150,150,4*ones(1,7),'Oxygen');
        rho=max(rhoOut(6),0);
    end
    invBC=(scParams.Cd*scParams.areaDrag)/scParams.mass;
    aDrag=-0.5*rho*invBC*norm(vRel)*vRel;

    rSun=sunPosition(currentTime);
    sVec=rSun-rVec;
    sDist=norm(sVec);
    sHat=sVec/max(sDist,eps);
    eclipse=computeEclipseState(rVec,rSun);
    coeff=(scParams.Cr*scParams.areaSRP/scParams.mass)*PSun*AU^2;
    aSRP=-eclipse.illuminationFraction*(coeff/max(sDist^2,eps))*sHat;

    accel.central=aCentral;
    accel.J2=aJ2;
    accel.gravity=aGravity;
    accel.drag=aDrag;
    accel.srp=aSRP;
    accel.nonGrav=aDrag+aSRP;
    accel.total=aGravity+aDrag+aSRP;
    accel.rhoKgM3=rho;
    accel.vRelECIMS=vRel;
    accel.illuminationFraction=eclipse.illuminationFraction;
end
