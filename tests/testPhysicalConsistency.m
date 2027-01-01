function tests = testPhysicalConsistency
%==========================================================================
% testPhysicalConsistency - Physics/estimation regression tests for defects
%                           found during the 2026 repository audit.
%==========================================================================
    tests=functiontests(localfunctions);
end

function setupOnce(~)
    setupGideon(2468,false);
end

function testLVLHPDIsRestoring(testCase)
    r=[7000e3;0;0];v=[0;7500;0];
    z=-r/norm(r);y=-cross(r,v);y=y/norm(y);x=cross(y,z);x=x/norm(x);
    qRef=dcm2quat([x';y';z']);
    gains.Kp=0.5;gains.Kd=2.0;
    phi=[2;-1;0.5]*1e-3;
    q=quatmultiply(qRef,smallAng2quat(phi));
    [~,diag0]=computeLVLHPointingCommand(q,zeros(3,1),r,v,gains);
    tau=computeLVLHPointingCommand(q,diag0.omegaRefBody,r,v,gains);
    verifyLessThan(testCase,dot(phi,tau),0, ...
        'The proportional LVLH torque must oppose a small attitude error.');
end

function testRealizedActuatorTorqueChangesTruthRate(testCase)
    q=[1;0;0;0];omega=zeros(3,1);dt=0.1;
    sc=defaultSpacecraftConfig();
    [scParams,attParams]=initializeSpacecraft(sc);
    attParams.dipole=zeros(3,1);
    scParams.dragCenterOfPressureBodyM=zeros(3,1);
    scParams.srpCenterOfPressureBodyM=zeros(3,1);
    env.rECI=[1e12;0;0];env.bECI=zeros(3,1);env.sunPosECI=[1e12;1e11;0];
    env.vRelECIMS=zeros(3,1);env.rhoKgM3=0;env.illuminationFraction=0;
    tau=[1e-3;0;0];
    [~,w1]=propagateAttitudeStep(q,omega,env,attParams,scParams,tau,dt);
    verifyGreaterThan(testCase,w1(1),0);
    verifyLessThan(testCase,abs(w1(2))+abs(w1(3)),1e-12);
end

function testFDIRPersistenceAdvancesOncePerEpoch(testCase)
    a=defaultAOCSConfig();F=initializeFDIR(a);
    for k=1:10
        [F,d]=updateFDIR(F,"STR1",5,1e6,2,true);
    end
    key=matlab.lang.makeValidName('STR1');
    verifyEqual(testCase,F.sensors.(key).badCount,1);
    verifyEqual(testCase,d.state,"VALID");
    verifyTrue(testCase,d.sameEpochIgnored);
end

function testFilterDimensionsAndGMBiasStates(testCase)
    IMU=initializeIMU();MAG=initializeMAG();STR=initializeSTR(2);GNSS=initializeGNSS();
    A=initializeEKFAttitude(IMU,MAG,STR);
    N=initializeEKFNavigation(IMU,GNSS);
    verifySize(testCase,A.x,[12 1]);verifySize(testCase,A.P,[12 12]);
    verifySize(testCase,N.x,[18 1]);verifySize(testCase,N.P,[18 18]);
    A.x(7:9)=ones(3,1);A.x(10:12)=ones(3,1);A2=predictEKFAttitude(A,zeros(3,1),1);
    verifyLessThan(testCase,norm(A2.x(7:9)),norm(A.x(7:9)));
    verifyLessThan(testCase,norm(A2.x(10:12)),norm(A.x(10:12)));
end

function testSLERPMidpointAndRateConsistency(testCase)
    t0=[0 2];t=[0 1 2];
    q0=[1;0;0;0];q2=[cos(pi/4);0;0;sin(pi/4)];
    q=slerpQuaternionHistory(t0,[q0 q2],t);
    qExpected=[cos(pi/8);0;0;sin(pi/8)];
    verifyLessThan(testCase,norm(attitudeErrorVector(q(:,2),qExpected)),1e-10);
    verifyEqual(testCase,vecnorm(q),ones(1,3),'AbsTol',1e-12);
    w=intervalMeanBodyRate(t,q);
    verifyEqual(testCase,w(3,2),pi/4,'AbsTol',1e-10);
end

function testGravityJacobianIncludesJ2(testCase)
    r=[7000e3;1300e3;-900e3];
    G=computeGravityJacobian(r);
    h=10;
    Gn=zeros(3);
    for j=1:3
        d=zeros(3,1);d(j)=h;
        Gn(:,j)=(gravityJ2Acceleration(r+d)-gravityJ2Acceleration(r-d))/(2*h);
    end
    verifyLessThan(testCase,norm(G-Gn,'fro')/max(norm(Gn,'fro'),eps),1e-6);

    mu=3.986004418e14;rn=norm(r);
    Gcentral=mu/rn^5*(3*(r*r')-rn^2*eye(3));
    verifyGreaterThan(testCase,norm(G-Gcentral,'fro'),1e-12, ...
        'At a generic non-equatorial state the J2 contribution must be present.');
end

function testSingleSampleOrbitShape(testCase)
    epoch=datetime(2026,1,1,0,0,0,'TimeZone','UTC');
    oe=initializeOrbit(epoch,defaultOrbitConfig());
    [sc,~]=initializeSpacecraft(defaultSpacecraftConfig());
    [r,v]=simulateOrbit(0,oe,sc);
    verifySize(testCase,r,[3 1]);verifySize(testCase,v,[3 1]);
end

function testVectorVotingRejectsAngularOutlier(testCase)
    c1=initializeSensorCommon("CSS","CSS",1,zeros(3,1),eye(3));
    c2=initializeSensorCommon("FSS","FSS",1,zeros(3,1),eye(3));
    c3=initializeSensorCommon("BAD","FSS",1,zeros(3,1),eye(3));
    R=1e-6*(eye(3)-[1;0;0]*[1;0;0]')+1e-12*diag([1 0 0]);
    p1=buildMeasurementPacket(c1,0,[1;0;0],R,"BODY",true,"VALID",1,struct());
    p2=buildMeasurementPacket(c2,0,[1;1e-3;0],R,"BODY",true,"VALID",1,struct());
    p3=buildMeasurementPacket(c3,0,[0;1;0],R,"BODY",true,"VALID",1,struct());
    vote=voteVectorMeasurements({p1,p2,p3},10);
    verifyTrue(testCase,vote.valid);
    verifyTrue(testCase,ismember("BAD",vote.rejected));
    verifyLessThan(testCase,computeAngularSeparation(vote.value,[1;0;0]),1);
end

function testSTRRateLimitIsEnforced(testCase)
    assumeTrue(testCase,exist('angle2dcm','file')~=0);
    STR=initializeSTR(1);STR.maxAngularRate=0.1;
    catalog.rECI=[0;0;1];catalog.magnitude=0;catalog.hipID=1;
    m=generateSTRMeasurements(STR,1,catalog,eye(3),deg2rad([0;0;1]),false);
    verifyEqual(testCase,m.nStars,0);
end

function testModularRunnerUsesNativeGyroIntervalAndClosedLoop(testCase)
    root=gideonRoot();
    s=fileread(fullfile(root,'functions','validation','runModularSensorScenario.m'));
    verifyTrue(testCase,contains(s,'dtGyro=gyroPacket.time-lastGyroTime'));
    verifyTrue(testCase,contains(s,'propagateAttitudeStep'));
    verifyTrue(testCase,contains(s,'actuatorTorque=rwTorque+mtqTorque'));
    verifyFalse(testCase,contains(s,'predictEKFAttitude(EKF,lastGyro,dt)'));
end

function testAccelerometerTruthUsesSharedForceModel(testCase)
    root=gideonRoot();
    s=fileread(fullfile(root,'functions','orbital','generateGroundTruth.m'));
    verifyTrue(testCase,contains(s,'aNonGravECI'));
    verifyFalse(testCase,contains(s,'gradient('));
    orbit=fileread(fullfile(root,'functions','orbital','propagatePerturbedOrbit.m'));
    verifyTrue(testCase,contains(orbit,'computeOrbitAccelerations'));
end

function testIMUSingleAssemblyContract(testCase)
    IMU=initializeIMU();
    verifyWarningFree(testCase,@()validateIMUAssemblyConfig(IMU));
    IMU.gyro.common.enabled=false;
    verifyError(testCase,@()validateIMUAssemblyConfig(IMU),'GIDEON:IMUAssembly');
end

function testSTRFailureRuntimeUsesNestedCells(testCase)
    root=gideonRoot();
    s=fileread(fullfile(root,'functions','sensors','STR','sampleSTRMeasurement.m'));
    verifyTrue(testCase,contains(s,"runtime.failure{ii}=cell(1,0)"));
    verifyTrue(testCase,contains(s,"runtime.failure{i}{key}=struct()"));
end
