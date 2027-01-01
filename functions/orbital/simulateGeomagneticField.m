function bECI = simulateGeomagneticField(t, rECI, epoch)
%==========================================================================
% simulateGeomagneticField - Earth geomagnetic field along an ECI trajectory.
%
% The physical model is unchanged: native IGRF-14, WGS84 geodetic
% conversion and SVD re-orthogonalization of interpolated ECI/ECEF DCMs. Long
% histories use page-vectorized interpolation/SVD/multiplication when MATLAB
% supports those operations, with an automatic scalar fallback. N=1 has a
% dedicated path because online MAG updates call this function frequently.
%==========================================================================

    t=t(:)'; N=numel(t);
    if N==0,bECI=zeros(3,0);return;end
    if size(rECI,1)~=3 || size(rECI,2)~=N
        error('GIDEON:GeomagneticInput','rECI must be 3xN and match t.');
    end

    % Fast exact single-epoch path used by the online navigation filter.
    if N==1
        date=utcDatetimeForToolbox(epoch+seconds(t(1)));
        C=dcmeci2ecef('IAU-2000/2006',date);
        rECEF=C*rECI(:,1);
        LLA=ecef2lla(rECEF','WGS84');
        decYear=decyear(date);
        xyzNED=evaluateIGRF14(LLA(3),LLA(1),LLA(2),decYear);
        bECI=C'*rotateNEDToECEF(xyzNED(:)',LLA(1),LLA(2));
        return;
    end

    dtOriginal=mean(diff(t));
    step=max(1,round(1.0/dtOriginal));
    tDCM=t(1:step:end);
    if tDCM(end)~=t(end),tDCM=[tDCM,t(end)];end

    datesDCM=utcDatetimeForToolbox(epoch+seconds(tDCM'));
    dcmDS=dcmeci2ecef('IAU-2000/2006',datesDCM);
    if isscalar(tDCM)
        DCM=repmat(dcmDS,1,1,N);
    else
        % Interpolate all nine DCM components in one call. reshape preserves
        % the same column-major element order as the former nested loops.
        flatDS=reshape(dcmDS,9,[]).';
        flat=interp1(tDCM(:),flatDS,t(:),'linear');
        DCM=reshape(flat.',3,3,N);
    end

    DCM=orthogonalizeDCMPages(DCM);
    rECEF=pageRotate(DCM,rECI,false);

    LLA=ecef2lla(rECEF','WGS84');
    lat=LLA(:,1); lon=LLA(:,2); altM=LLA(:,3);
    dates=utcDatetimeForToolbox(epoch+seconds(t(:)));
    decYear=decyear(dates);
    xyzNED=evaluateIGRF14(altM,lat,lon,decYear);
    bECEF=rotateNEDToECEF(xyzNED,lat,lon);
    bECI=pageRotate(DCM,bECEF,true);
end

function vECEF=rotateNEDToECEF(vNED,latDeg,lonDeg)
    % Rotate N-by-3 local NED vectors at geodetic latitude/longitude to 3-by-N ECEF.
    north=vNED(:,1); east=vNED(:,2); down=vNED(:,3);
    radial=-sind(latDeg).*north-cosd(latDeg).*down; % component along the meridian in the equatorial plane
    vECEF=[cosd(lonDeg).*radial-sind(lonDeg).*east, ...
           sind(lonDeg).*radial+cosd(lonDeg).*east, ...
           cosd(latDeg).*north-sind(latDeg).*down].';
end

function C=orthogonalizeDCMPages(C)
    N=size(C,3);
    % pagesvd/pagemtimes are available on supported modern MATLAB releases.
    % try/catch keeps the project portable to older releases without changing
    % numerical behaviour.
    try
        [U,~,V]=pagesvd(C);
        Vt=permute(V,[2 1 3]);
        UVt=pagemtimes(U,Vt);
        d=pageDet3(UVt);
        D=zeros(3,3,N); D(1,1,:)=1; D(2,2,:)=1; D(3,3,:)=reshape(d,1,1,N);
        C=pagemtimes(pagemtimes(U,D),Vt);
    catch
        for k=1:N
            A=C(:,:,k); [U,~,V]=svd(A);
            C(:,:,k)=U*diag([1 1 det(U*V')])*V';
        end
    end
end

function d=pageDet3(A)
    d=squeeze( ...
        A(1,1,:).*(A(2,2,:).*A(3,3,:)-A(2,3,:).*A(3,2,:)) ...
       -A(1,2,:).*(A(2,1,:).*A(3,3,:)-A(2,3,:).*A(3,1,:)) ...
       +A(1,3,:).*(A(2,1,:).*A(3,2,:)-A(2,2,:).*A(3,1,:)) );
    d=d(:);
end

function out=pageRotate(C,v,transposeC)
    N=size(v,2);
    try
        vp=reshape(v,3,1,N);
        if transposeC
            Cp=permute(C,[2 1 3]);
        else
            Cp=C;
        end
        out=squeeze(pagemtimes(Cp,vp));
        if N==1,out=reshape(out,3,1);end
    catch
        out=zeros(3,N);
        if transposeC
            for k=1:N,out(:,k)=C(:,:,k)'*v(:,k);end
        else
            for k=1:N,out(:,k)=C(:,:,k)*v(:,k);end
        end
    end
end
