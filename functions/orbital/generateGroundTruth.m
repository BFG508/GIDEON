function truth = generateGroundTruth(tOut, epoch, orbitalElements, scParams, attParams, truthRate)
%==========================================================================
% generateGroundTruth - Centralized sensor-independent spacecraft truth.
%
% Orbit/environment are generated on the configured truth grid. Rigid-body
% attitude is integrated on a grid at least as fast as both that truth grid
% and the requested output grid, so physical omega truth is preserved rather
% than reconstructed from interpolated quaternions.
%==========================================================================

    if nargin<6||isempty(truthRate),truthRate=20;end
    validateattributes(truthRate,{'numeric'},{'scalar','positive','finite'});
    fprintf('\n=== Generating Centralized Truth Trajectory ===\n');

    tOut=tOut(:)';
    if isempty(tOut)||any(diff(tOut)<0),error('GIDEON:TruthTime','tOut must be non-empty and nondecreasing.');end
    tEnd=tOut(end);
    tOrbit=regularGrid(tEnd,truthRate);
    fprintf(' Orbit/environment truth grid: %.1f Hz (%d samples)\n',truthRate,numel(tOrbit));

    [rOrbit,vOrbit,orbitAccel]=simulateOrbit(tOrbit,orbitalElements,scParams);
    BOrbit=simulateGeomagneticField(tOrbit,rOrbit,epoch);
    sunOrbit=sunPosition(epoch+seconds(tOrbit));

    % Integrate attitude at the requested output rate when it is faster than
    % the orbital truth grid. This keeps gyro truth dynamically meaningful.
    outRate=truthRate;
    if numel(tOut)>1
        positiveDt=diff(tOut);positiveDt=positiveDt(positiveDt>0);
        if ~isempty(positiveDt),outRate=1/min(positiveDt);end
    end
    attitudeRate=max(truthRate,outRate);
    tAtt=regularGrid(tEnd,attitudeRate);
    fprintf(' Attitude truth grid:          %.1f Hz (%d samples)\n',attitudeRate,numel(tAtt));

    rAtt=interpRows(tOrbit,rOrbit,tAtt);vAtt=interpRows(tOrbit,vOrbit,tAtt);
    BAtt=interpRows(tOrbit,BOrbit,tAtt);sunAtt=interpRows(tOrbit,sunOrbit,tAtt);
    attEnv.rhoKgM3=interpRows(tOrbit,orbitAccel.rhoKgM3,tAtt);
    attEnv.vRelECIMS=interpRows(tOrbit,orbitAccel.vRelECIMS,tAtt);
    attEnv.illuminationFraction=interpRows(tOrbit,orbitAccel.illuminationFraction,tAtt);
    [qAtt,wAtt,torquesAtt]=simulateAttitude(tAtt,rAtt,vAtt,BAtt,sunAtt,attParams,scParams,epoch,attEnv);
    for k=2:size(qAtt,2),if dot(qAtt(:,k),qAtt(:,k-1))<0,qAtt(:,k)=-qAtt(:,k);end,end

    truth.t=tOut;truth.epoch=epoch;truth.truthRate=truthRate;truth.attitudeTruthRate=attitudeRate;
    truth.rECI=interpRows(tOrbit,rOrbit,tOut);
    truth.vECI=interpRows(tOrbit,vOrbit,tOut);
    truth.bECI=interpRows(tOrbit,BOrbit,tOut);
    truth.sunPosECI=interpRows(tOrbit,sunOrbit,tOut);
    truth.aNonGravECI=interpRows(tOrbit,orbitAccel.nonGrav,tOut);
    truth.rhoKgM3=interpRows(tOrbit,orbitAccel.rhoKgM3,tOut);
    truth.vRelECIMS=interpRows(tOrbit,orbitAccel.vRelECIMS,tOut);
    truth.illuminationFraction=interpRows(tOrbit,orbitAccel.illuminationFraction,tOut);
    truth.qTrue=slerpQuaternionHistory(tAtt,qAtt,tOut);
    truth.omegaTrue=interpRows(tAtt,wAtt,tOut);
    truth.omegaMeanInterval=intervalMeanBodyRate(tOut,truth.qTrue,truth.omegaTrue(:,1));
    truth.forceTrueBody=rotateVectorsByQuaternion(truth.qTrue,truth.aNonGravECI,"R2B");
    names=fieldnames(torquesAtt);
    for i=1:numel(names),truth.torques.(names{i})=interpRows(tAtt,torquesAtt.(names{i}),tOut);end
    fprintf('=== Truth Trajectory Complete ===\n');
end

function t=regularGrid(tEnd,rate)
    if tEnd==0,t=0;return;end
    dt=1/rate;t=0:dt:tEnd;
    if t(end)<tEnd-10*eps(max(tEnd,1)),t=[t,tEnd];elseif t(end)>tEnd,t(end)=tEnd;end
    t=unique(t,'stable');
end
function yOut=interpRows(tIn,yIn,tOut)
    if isscalar(tIn),yOut=repmat(yIn(:,1),1,numel(tOut));return;end
    yOut=interp1(tIn(:),yIn.',tOut(:),'pchip').';
end
