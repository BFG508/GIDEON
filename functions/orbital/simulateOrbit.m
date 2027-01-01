function [rECI, vECI, accelHistory] = simulateOrbit(t, orbitalElements, scParams)
%==========================================================================
% simulateOrbit - Propagate a perturbed ECI orbit using the shared orbital
%                 acceleration model.
%
% Inputs:
%   t               - Requested time vector                                [s]
%   orbitalElements - Keplerian elements from initializeOrbit.m
%   scParams        - Spacecraft physical parameters
%
% Outputs:
%   rECI         - Position history                                      [3xN]
%   vECI         - Velocity history                                      [3xN]
%   accelHistory - Optional acceleration/environment history evaluated at
%                  every requested state using computeOrbitAccelerations.m
%==========================================================================

    muEarth=gideonConstants().muEarthM3S2;
    t=t(:)';
    if isempty(t) || any(diff(t)<0)
        error('GIDEON:OrbitTime','t must be a non-empty, nondecreasing vector.');
    end

    SMA=orbitalElements.SMA;
    ECC=orbitalElements.ECC;
    INC=deg2rad(orbitalElements.INC);
    RAAN=deg2rad(orbitalElements.RAAN);
    AOP=deg2rad(orbitalElements.AOP);
    TA=deg2rad(orbitalElements.TA);
    epoch0=orbitalElements.epoch;

    p=SMA*(1-ECC^2);
    rPQW=(p/(1+ECC*cos(TA)))*[cos(TA);sin(TA);0];
    vPQW=sqrt(muEarth/p)*[-sin(TA);ECC+cos(TA);0];
    rAOP=[cos(AOP),-sin(AOP),0;sin(AOP),cos(AOP),0;0,0,1];
    rINC=[1,0,0;0,cos(INC),-sin(INC);0,sin(INC),cos(INC)];
    rRAAN=[cos(RAAN),-sin(RAAN),0;sin(RAAN),cos(RAAN),0;0,0,1];
    Q=rRAAN*rINC*rAOP;
    r0=Q*rPQW; v0=Q*vPQW;

    if numel(t)<2
        rECI=r0;
        vECI=v0;
    else
        opts=odeset('RelTol',1e-12,'AbsTol',1e-5);
        y0=[r0;v0];
        [~,Yout]=ode113(@(tSim,y)propagatePerturbedOrbit(tSim,y,scParams,epoch0),t,y0,opts);
        rECI=Yout(:,1:3)';
        vECI=Yout(:,4:6)';
    end

    if nargout>=3
        N=numel(t);
        accelHistory.gravity=zeros(3,N);
        accelHistory.central=zeros(3,N);
        accelHistory.J2=zeros(3,N);
        accelHistory.drag=zeros(3,N);
        accelHistory.srp=zeros(3,N);
        accelHistory.nonGrav=zeros(3,N);
        accelHistory.total=zeros(3,N);
        accelHistory.rhoKgM3=zeros(1,N);
        accelHistory.vRelECIMS=zeros(3,N);
        accelHistory.illuminationFraction=zeros(1,N);
        for k=1:N
            a=computeOrbitAccelerations(t(k),rECI(:,k),vECI(:,k),scParams,epoch0);
            names={'gravity','central','J2','drag','srp','nonGrav','total'};
            for j=1:numel(names)
                accelHistory.(names{j})(:,k)=a.(names{j});
            end
            accelHistory.rhoKgM3(k)=a.rhoKgM3;
            accelHistory.vRelECIMS(:,k)=a.vRelECIMS;
            accelHistory.illuminationFraction(k)=a.illuminationFraction;
        end
    end
end
