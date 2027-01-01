function [qTrue, omegaTrue, torques] = simulateAttitude(t, rECI, vECI, bECI, sunPosECI, attParams, scParams, epoch, orbitEnv)
%==========================================================================
% simulateAttitude - Propagate controlled rigid-body truth on a supplied grid.
%
% The same disturbance model and RK4 plant used by the modular closed-loop
% scenario are used here. The ideal standalone truth controller tracks the
% instantaneous LVLH frame using h/r^2 (not the circular-orbit approximation
% h/r^2 from the instantaneous orbital state).
%==========================================================================

    if nargin<9,orbitEnv=[];end
    t=t(:)';N=numel(t);
    if N<1,error('GIDEON:AttitudeTime','t must be non-empty.');end
    if N>1&&any(diff(t)<=0),error('GIDEON:AttitudeTime','t must be strictly increasing.');end
    if size(rECI,2)~=N||size(vECI,2)~=N||size(bECI,2)~=N||size(sunPosECI,2)~=N
        error('GIDEON:AttitudeTruth','Environment histories must share the attitude time grid.');
    end

    qTrue=zeros(4,N);omegaTrue=zeros(3,N);
    names={'gg','drag','srp','mag','ctrl','total'};
    for i=1:numel(names),torques.(names{i})=zeros(3,N);end

    [~,diag0]=computeLVLHPointingCommand([1;0;0;0],zeros(3,1),rECI(:,1),vECI(:,1),struct('Kp',0,'Kd',0));
    qTrue(:,1)=dcm2quat(diag0.dcmECI2LVLH);
    [~,diag0]=computeLVLHPointingCommand(qTrue(:,1),zeros(3,1),rECI(:,1),vECI(:,1),struct('Kp',0,'Kd',0));
    omegaTrue(:,1)=diag0.omegaRefBody;

    gains.Kp=attParams.Kp;gains.Kd=attParams.Kd;
    for k=1:max(N-1,0)
        env=environmentAt(k,t,rECI,vECI,bECI,sunPosECI,scParams,epoch,orbitEnv);
        [tauCtrl,~]=computeLVLHPointingCommand(qTrue(:,k),omegaTrue(:,k),rECI(:,k),vECI(:,k),gains);
        [qNext,wNext,info]=propagateAttitudeStep(qTrue(:,k),omegaTrue(:,k),env,attParams,scParams,tauCtrl,t(k+1)-t(k));
        qTrue(:,k+1)=qNext;omegaTrue(:,k+1)=wNext;
        torques.gg(:,k)=info.disturbance.gg;
        torques.drag(:,k)=info.disturbance.drag;
        torques.srp(:,k)=info.disturbance.srp;
        torques.mag(:,k)=info.disturbance.mag;
        torques.ctrl(:,k)=tauCtrl;
        torques.total(:,k)=info.total;
    end

    env=environmentAt(N,t,rECI,vECI,bECI,sunPosECI,scParams,epoch,orbitEnv);
    d=computeAttitudeDisturbanceTorques(qTrue(:,N),env,attParams,scParams);
    [tauCtrl,~]=computeLVLHPointingCommand(qTrue(:,N),omegaTrue(:,N),rECI(:,N),vECI(:,N),gains);
    torques.gg(:,N)=d.gg;torques.drag(:,N)=d.drag;torques.srp(:,N)=d.srp;
    torques.mag(:,N)=d.mag;torques.ctrl(:,N)=tauCtrl;torques.total(:,N)=d.total+tauCtrl;
end

function env=environmentAt(k,t,r,v,B,sun,scParams,epoch,orbitEnv)
    env.rECI=r(:,k);env.bECI=B(:,k);env.sunPosECI=sun(:,k);
    if ~isempty(orbitEnv)
        env.vRelECIMS=orbitEnv.vRelECIMS(:,k);
        env.rhoKgM3=orbitEnv.rhoKgM3(k);
        env.illuminationFraction=orbitEnv.illuminationFraction(k);
    else
        a=computeOrbitAccelerations(t(k),r(:,k),v(:,k),scParams,epoch);
        env.vRelECIMS=a.vRelECIMS;env.rhoKgM3=a.rhoKgM3;
        env.illuminationFraction=a.illuminationFraction;
    end
end
