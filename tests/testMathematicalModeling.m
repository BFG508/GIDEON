function tests = testMathematicalModeling
%==========================================================================
% testMathematicalModeling - High-value mathematical/modeling regression
%                            tests mirrored by the independent Python audit.
%==========================================================================
    tests=functiontests(localfunctions);
end

function setupOnce(~)
    setupGideon(97531,false);
end

function testProcessNoiseDiscretizationMatchesVanLoan(testCase)
    omega=[0.01;-0.006;0.004];tau=3000;
    magTau=3600;[~,F]=computeSTMAttitude(omega,0,tau,magTau);
    Qc=diag([1e-9*ones(1,3),1e-13*ones(1,3),2e-13*ones(1,3),3e-3*ones(1,3)]);
    for rate=[20 120 240]
        dt=1/rate;
        Qs=discretizeProcessNoise(F,Qc,dt,4);
        Qv=vanLoanQ(F,Qc,dt);
        verifyLessThan(testCase,norm(Qs-Qv,'fro')/max(norm(Qv,'fro'),eps),1e-10);
    end
end

function testSTRPhysicalFOVAndEarthClearance(testCase)
    STR=initializeSTR(2);
    for k=1:2
        fov=computeSTRFieldOfView(STR(k));
        verifyEqual(testCase,fov.xDeg,20,'AbsTol',1e-10);
        verifyEqual(testCase,fov.yDeg,20,'AbsTol',1e-10);
    end

    % In nominal LVLH +Z Body is nadir. At the minimum default random LEO
    % altitude both default STR boresights must clear geometric Earth plus the
    % configured limb exclusion.
    RE=6378137;r=[RE+400e3;0;0];
    q=dcm2quat(computeLVLHFrame(r,[0;7670;0]).dcmECI2LVLH);
    earthBody=quat2dcm(q)*(-r/norm(r));
    earthRadius=asind(RE/norm(r));
    for k=1:2
        bore=STR(k).common.mount.dcmS2B*[0;0;1];
        sep=acosd(max(min(dot(bore,earthBody),1),-1));
        verifyGreaterThan(testCase,sep-earthRadius-STR(k).earthLimbExclusionDeg,0);
    end
end

function testStarEarthOccultationPerRay(testCase)
    RE=6378137;r=[RE+500e3;0;0];earth=-r/norm(r);zenith=-earth;
    dirs=[earth,zenith];
    visible=evaluateStarEarthVisibility(dirs,r,0);
    verifyFalse(testCase,visible(1));
    verifyTrue(testCase,visible(2));
end

function testSTRPinholeCovarianceIsTangentPSD(testCase)
    S=initializeSTR(1);rayS=[0.08;-0.04;1];rayS=rayS/norm(rayS);
    catalog.rECI=S.common.mount.dcmS2B*rayS;catalog.rECI=catalog.rECI/norm(catalog.rECI);
    catalog.magnitude=2;catalog.hipID=1;
    m=generateSTRMeasurements(S,1,catalog,eye(3),zeros(3,1),false);
    assumeGreaterThan(testCase,m.nStars,0);
    R=m.RBody(:,:,1);u=m.rBody(:,1);
    verifyLessThan(testCase,norm(R*u)/max(norm(R,'fro'),eps),1e-8);
    verifyGreaterThanOrEqual(testCase,min(eig((R+R')/2)),-1e-15);
end

function testNativeClockGNSSInvariantToBaseGrid(testCase)
    GNSS=initializeGNSS();T=2;
    t1=0:1/120:T;t2=0:1/240:T;
    [r1,v1,q1,w1]=constantTruth(t1);[r2,v2,q2,w2]=constantTruth(t2);
    rng(1122,'twister');m1=generateGNSSMeasurements(t1,r1,v1,q1,w1,GNSS);
    rng(1122,'twister');m2=generateGNSSMeasurements(t2,r2,v2,q2,w2,GNSS);
    i1=find(m1.valid);i2=find(m2.valid);
    verifyEqual(testCase,t1(i1),t2(i2),'AbsTol',1e-12);
    verifyEqual(testCase,m1.rECI(:,i1),m2.rECI(:,i2),'AbsTol',1e-12);
    verifyEqual(testCase,m1.vECI(:,i1),m2.vECI(:,i2),'AbsTol',1e-12);
end

function testNativeClockMAGInvariantToBaseGrid(testCase)
    MAG=initializeMAG();T=1;
    t1=0:1/120:T;t2=0:1/240:T;
    B1=repmat([20000;-5000;35000],1,numel(t1));B2=repmat(B1(:,1),1,numel(t2));
    rng(3344,'twister');m1=generateMAGMeasurements(t1,B1,MAG);
    rng(3344,'twister');m2=generateMAGMeasurements(t2,B2,MAG);
    i1=find(m1.valid);i2=find(m2.valid);
    verifyEqual(testCase,t1(i1),t2(i2),'AbsTol',1e-12);
    verifyEqual(testCase,m1.BCal(:,i1),m2.BCal(:,i2),'AbsTol',1e-12);
end

function testLVLHRateIsExactHOverR2(testCase)
    r=[6878137;120e3;-40e3];v=[-100;7580;850];
    ref=computeLVLHFrame(r,v);
    expected=norm(cross(r,v))/norm(r)^2;
    verifyEqual(testCase,ref.omegaOrbitalRadS,expected,'RelTol',1e-14);
    verifyLessThan(testCase,norm(ref.dcmECI2LVLH*ref.dcmECI2LVLH'-eye(3),'fro'),1e-12);
end

function testModularControllerDoesNotUseTruthOrbit(testCase)
    src=fileread(fullfile(gideonRoot(),'functions','validation','runModularSensorScenario.m'));
    verifyTrue(testCase,contains(src,'rHat=NavEKF.x(1:3)'));
    verifyTrue(testCase,contains(src,'vHat=NavEKF.x(4:6)'));
    verifyTrue(testCase,contains(src,'computeLVLHPointingCommand(EKF.qNom,omegaHat,rHat,vHat'));
    verifyTrue(testCase,contains(src,'omegaErrBody=omegaHat-omegaRefBody'));
    verifyFalse(testCase,contains(src,'computeLVLHPointingCommand(EKF.qNom,omegaHat,inst.rECI,inst.vECI'));
end

function testSTRCommonFrameCovarianceCreatesCrossBlocks(testCase)
    S=initializeSTR(1);
    c=S.common;
    P=diag(deg2rad([5;5;20]/3600).^2);
    p1=buildMeasurementPacket(c,1,[1;0;0],1e-10*eye(3),"BODY",true,"VALID",1,struct());
    p2=buildMeasurementPacket(c,1,[0;1;0],1e-10*eye(3),"BODY",true,"VALID",1,struct());
    p1.metadata.referenceECI=[1;0;0];p2.metadata.referenceECI=[0;1;0];
    p1.metadata.commonFrameID="STR1@1";p2.metadata.commonFrameID="STR1@1";
    p1.metadata.commonFrameCovBody=P;p2.metadata.commonFrameCovBody=P;
    IMU=initializeIMU();MAG=initializeMAG();A=initializeEKFAttitude(IMU,MAG,S);
    M=buildVectorBatchMeasurementMEKF(A,{p1,p2});
    verifyGreaterThan(testCase,norm(M.R(1:2,3:4),'fro'),0);
    verifyGreaterThanOrEqual(testCase,min(eig((M.R+M.R')/2)),-1e-14);
end

function testModularMAGUsesFullThreeDofFieldVector(testCase)
    IMU=initializeIMU();MAG=initializeMAG();STR=initializeSTR(1);
    A=initializeEKFAttitude(IMU,MAG,STR);
    c=MAG.common;ref=[0.3;-0.4;0.8660254];ref=ref/norm(ref);Bmag=42000;
    meta.referenceECI=ref;meta.referenceMagnitudeNT=Bmag;
    z=quat2dcm(A.qNom)*ref*Bmag;
    p=buildMeasurementPacket(c,0,z,eye(3),"BODY_NT",true,"VALID",1,meta);
    M=buildVectorBatchMeasurementMEKF(A,{p});
    verifyEqual(testCase,M.dof,3);verifySize(testCase,M.H,[3 12]);
    verifyEqual(testCase,M.y,zeros(3,1),'AbsTol',1e-10);
    verifyEqual(testCase,M.H(:,A.idx.magGM),eye(3),'AbsTol',1e-12);
end

function testMAGBiasIsExplicitState(testCase)
    IMU=initializeIMU();MAG=initializeMAG();STR=initializeSTR(1);
    A=initializeEKFAttitude(IMU,MAG,STR);
    verifySize(testCase,A.x,[12 1]);verifyEqual(testCase,A.idx.magGM,10:12);
    A.x(A.idx.magGM)=[4;-2;1];A2=predictEKFAttitude(A,zeros(3,1),1);
    verifyLessThan(testCase,norm(A2.x(A.idx.magGM)),norm(A.x(A.idx.magGM)));
    verifySize(testCase,A.Q,[12 12]);
end

function Qd=vanLoanQ(F,Qc,dt)
    n=size(F,1);E=expm([F,Qc;zeros(n),-F']*dt);Phi=E(1:n,1:n);B=E(1:n,n+1:end);
    Qd=B*Phi';Qd=(Qd+Qd')/2;
end

function [r,v,q,w]=constantTruth(t)
    N=numel(t);r=repmat([7000e3;0;0],1,N);v=repmat([0;7500;0],1,N);
    q=repmat([1;0;0;0],1,N);w=zeros(3,N);
end

function testSmallStepTransitionMatchesExpm(testCase)
    O=zeros(3);I=eye(3);omega=[0.01;-0.006;0.004];
    Fatt=[-skew3(omega),-I,-I,O; ...
          O,O,O,O; ...
          O,O,-I/1000,O; ...
          O,O,O,-I/3600];
    dt=1/120;
    exact=expm(Fatt*dt);
    fast=smallStepStateTransition(Fatt,dt);
    verifyLessThan(testCase,norm(fast-exact,'fro')/norm(exact,'fro'),1e-12);

    r=[7000e3;1300e3;-900e3];GNSS=initializeGNSS();
    [Phi,Fnav]=computeSTMNavigation(r,[1;0;0;0],dt,GNSS,1000);
    exactNav=expm(Fnav*dt);
    verifyLessThan(testCase,norm(Phi-exactNav,'fro')/norm(exactNav,'fro'),1e-12);
end

function testSchmidtBlockTransitionMatchesAugmentedExpm(testCase)
    GNSS=initializeGNSS();dt=1/120;r=[7000e3;1300e3;-900e3];
    [Phi,F]=computeSTMNavigation(r,[1;0;0;0],dt,GNSS,1000);
    B=zeros(18,3);B(4:6,:)=-skew3([0.01;-0.02;0.005]);
    Gamma=smallStepInputTransition(F,B,dt);
    Afast=[Phi,Gamma;zeros(3,18),eye(3)];
    Aexact=expm([F,B;zeros(3,21)]*dt);
    verifyLessThan(testCase,norm(Afast-Aexact,'fro')/norm(Aexact,'fro'),1e-12);
end


function testSharedDiscretizationMatchesLegacyKernels(testCase)
    rng(24680,'twister');
    n=12;F=1e-3*randn(n);F(1:3,4:6)=eye(3);Qc=randn(n);Qc=1e-9*(Qc*Qc');B=1e-2*randn(n,3);dt=1/120;
    Phi0=smallStepStateTransition(F,dt,6,0.05);
    Q0=discretizeProcessNoise(F,Qc,dt,4);
    G0=smallStepInputTransition(F,B,dt,6,0.05);
    [Phi,Qd,G]=discretizeLinearSystemShared(F,Qc,dt,B,6,4,6,0.05);
    verifyLessThan(testCase,norm(Phi-Phi0,'fro')/norm(Phi0,'fro'),1e-14);
    verifyLessThan(testCase,norm(Qd-Q0,'fro')/max(norm(Q0,'fro'),eps),1e-14);
    verifyLessThan(testCase,norm(G-G0,'fro')/max(norm(G0,'fro'),eps),1e-14);
end

function testVectorizedQuaternionRotationMatchesDCM(testCase)
    rng(13579,'twister');N=50;q=randn(4,N);q=q./vecnorm(q);v=randn(3,N);
    r0=zeros(3,N);b0=zeros(3,N);
    for k=1:N
        C=quat2dcm(q(:,k));r0(:,k)=C*v(:,k);b0(:,k)=C'*v(:,k);
    end
    r=rotateVectorsByQuaternion(q,v,"R2B");b=rotateVectorsByQuaternion(q,v,"B2R");
    verifyLessThan(testCase,norm(r-r0,'fro'),1e-13);
    verifyLessThan(testCase,norm(b-b0,'fro'),1e-13);
end

function testRotationVectorRodriguesMatchesExpm(testCase)
    rng(9753,'twister');
    for k=1:25
        phi=1e-3*randn(3,1);
        C=rotationMatrixFromRotationVector(phi);C0=expm(skew3(phi));
        verifyLessThan(testCase,norm(C-C0,'fro'),1e-14);
        verifyLessThan(testCase,norm(C*C'-eye(3),'fro'),1e-13);
    end
end

function testCalibrationInverseCachesAreExact(testCase)
    rng(8642,'twister');IMU=initializeIMU();MAG=initializeMAG();
    verifyEqual(testCase,IMU.gyro.tDeterministicInv,inv(IMU.gyro.tDeterministic),'AbsTol',5e-16);
    verifyEqual(testCase,IMU.accel.tDeterministicInv,inv(IMU.accel.tDeterministic),'AbsTol',5e-16);
    verifyEqual(testCase,MAG.mDeterministicInv,inv(MAG.mDeterministic),'AbsTol',5e-16);
    verifyEqual(testCase,MAG.mIntrinsicInv,inv(MAG.mIntrinsic),'AbsTol',5e-16);
end

function testSPDRightSolveMatchesGenericSolve(testCase)
    rng(112233,'twister');A=randn(18,6);L=randn(6);S=L*L'+eye(6);
    X=solveSPDRight(A,S);X0=A/S;
    verifyLessThan(testCase,norm(X-X0,'fro')/norm(X0,'fro'),1e-13);
    y=randn(6,1);
    verifyEqual(testCase,quadraticFormSPD(y,S),y'*(S\y),'RelTol',1e-13);
end


function testVectorizedSLERPMatchesScalarReference(testCase)
    rng(556677,'twister');
    tIn=sort([0,cumsum(0.03+0.2*rand(1,19))]);
    qIn=randn(4,numel(tIn));qIn=qIn./vecnorm(qIn);
    % Deliberately flip several quaternion representatives to exercise the
    % shortest-arc sign-continuity logic.
    qIn(:,[4 9 15])=-qIn(:,[4 9 15]);
    tq=linspace(tIn(1)-0.1,tIn(end)+0.1,400);
    qFast=slerpQuaternionHistory(tIn,qIn,tq);
    qRef=legacyScalarSLERPReference(tIn,qIn,tq);
    % q and -q encode the same attitude. Align representatives before the
    % numerical comparison.
    signAlign=sign(sum(qFast.*qRef,1));signAlign(signAlign==0)=1;
    qRef=qRef.*signAlign;
    verifyLessThan(testCase,norm(qFast-qRef,'fro'),2e-12);
    verifyLessThan(testCase,max(abs(vecnorm(qFast)-1)),2e-14);
end

function testCachedWheelAllocatorMatchesLegacyPseudoInverse(testCase)
    rng(778899,'twister');RW=initializeReactionWheels();
    for k=1:100
        tau=5e-3*randn(3,1);
        fast=allocateReactionWheelTorque(tau,RW);
        ref=-pinv(RW.axesBody)*tau;
        ref=max(min(ref,RW.maxTorqueNm),-RW.maxTorqueNm);
        verifyLessThan(testCase,norm(fast-ref),2e-15);
    end
end

function testCachedInertiaInverseMatchesBackslash(testCase)
    rng(990011,'twister');cfg=createDefaultGideonConfig(42);
    [~,att]=initializeSpacecraft(cfg.spacecraft);
    for k=1:100
        rhs=1e-3*randn(3,1);
        verifyLessThan(testCase,norm(att.IInv*rhs-att.I\rhs),2e-15);
    end
end

function qOut=legacyScalarSLERPReference(tIn,qIn,tOut)
    tIn=tIn(:)';tOut=tOut(:)';
    qIn=qIn./vecnorm(qIn);
    for k=2:size(qIn,2)
        if dot(qIn(:,k-1),qIn(:,k))<0,qIn(:,k)=-qIn(:,k);end
    end
    qOut=zeros(4,numel(tOut));
    for k=1:numel(tOut)
        tk=tOut(k);
        if tk<=tIn(1),qOut(:,k)=qIn(:,1);continue;end
        if tk>=tIn(end),qOut(:,k)=qIn(:,end);continue;end
        i=find(tIn<=tk,1,'last');
        if i>=numel(tIn),i=numel(tIn)-1;end
        a=(tk-tIn(i))/(tIn(i+1)-tIn(i));
        q0=qIn(:,i);q1=qIn(:,i+1);c=dot(q0,q1);
        if c<0,q1=-q1;c=-c;end
        c=max(min(c,1),-1);
        if c>1-1e-10
            q=(1-a)*q0+a*q1;
        else
            th=acos(c);s=sin(th);
            q=(sin((1-a)*th)/s)*q0+(sin(a*th)/s)*q1;
        end
        qOut(:,k)=q/norm(q);
    end
end
