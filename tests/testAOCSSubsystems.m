function tests = testAOCSSubsystems
%==========================================================================
% testAOCSSubsystems - Define regression tests for FDIR, AOCS modes,
%                      actuators, power management, and Sensor Manager.
%
% Inputs:
%   None
%
% Outputs:
%   tests - MATLAB function-based test suite
%==========================================================================

    tests=functiontests(localfunctions);
end

function setupOnce(~)
    setupGideon(4321);
end

function testFDIRIsolationAndRecovery(testCase)
    a=defaultAOCSConfig();F=initializeFDIR(a);
    for k=1:a.fdir.isolationCount
        [F,d]=updateFDIR(F,"TEST",k,100,3,true);
    end
    verifyEqual(testCase,d.state,"ISOLATED");
    verifyFalse(testCase,d.useMeasurement);
    for k=1:a.fdir.recoveryCount
        [F,d]=updateFDIR(F,"TEST",100+k,0.1,3,true);
    end
    verifyEqual(testCase,d.state,"VALID");
    verifyTrue(testCase,d.useMeasurement);
end

function testAOCSModeFallback(testCase)
    a=defaultAOCSConfig();m=initializeAOCSModeManager(a);
    health=struct('IMU',true,'MAG',true,'GNSS',true,'STR',false,'CSS',true,'FSS',false,'HORIZON',false);
    epsState.SOC=0.8;
    m=updateAOCSMode(m,1,health,epsState);
    verifyEqual(testCase,m.mode,"DEGRADED");
    epsState.SOC=0.1;
    m=updateAOCSMode(m,2,health,epsState);
    verifyEqual(testCase,m.mode,"SAFE");
end

function testReactionWheelDimensions(testCase)
    RW=initializeReactionWheels();
    cmd=allocateReactionWheelTorque([1e-3;-2e-3;5e-4],RW);
    verifySize(testCase,cmd,[4 1]);
    [state,torque,telemetry]=updateReactionWheels(RW,[],cmd,0.1);
    verifySize(testCase,state.omegaRadS,[4 1]);
    verifySize(testCase,torque,[3 1]);
    verifyGreaterThan(testCase,telemetry.powerW,0);
end

function testMagnetorquerTorque(testCase)
    MTQ=initializeMagnetorquers();
    [state,tau,~]=updateMagnetorquers(MTQ,[],[0.1;0;0],[0;3e-5;0],0.1);
    verifySize(testCase,state.dipoleAm2,[3 1]);
    verifySize(testCase,tau,[3 1]);
    verifyEqual(testCase,dot(tau,[0;3e-5;0]),0,'AbsTol',1e-14);
end

function testSimpleEPS(testCase)
    E=initializeSimpleEPS();
    [s,~]=updateSimpleEPS(E,[],100,50,60);
    verifyGreaterThan(testCase,s.SOC,E.initialSOC);
    [s2,~]=updateSimpleEPS(E,s,0,100,60);
    verifyLessThan(testCase,s2.SOC,s.SOC);
end

function testSensorManagerNativeClocks(testCase)
    assumeTrue(testCase,exist('angle2dcm','file')~=0);
    sensors=defaultSensorConfig(defaultSpacecraftConfig());
    M=initializeSensorManager(sensors,[]);
    names=cellfun(@(x)char(x.type),M.entries,'UniformOutput',false);
    verifyEqual(testCase,sort(string(names)),sort(["CSS","FSS","GNSS","HORIZON","IMU","MAG","STR","STR"]));
    imu=M.entries{find(strcmp(names,'IMU'),1)};
    gnss=M.entries{find(strcmp(names,'GNSS'),1)};
    strIdx=find(strcmp(names,'STR'));
    verifyEqual(testCase,numel(strIdx),2);
    verifyEqual(testCase,M.entries{strIdx(1)}.common.name,"STR1");
    verifyEqual(testCase,M.entries{strIdx(2)}.common.name,"STR2");
    verifyEqual(testCase,imu.common.dt,1/120,'AbsTol',1e-12);
    verifyEqual(testCase,gnss.common.dt,1,'AbsTol',1e-12);
end
