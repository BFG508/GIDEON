function tests = testSensorArchitecture
%==========================================================================
% testSensorArchitecture - Define unit/regression tests for the unified sensor
%                          interface, degradation, geometry, and new sensors.
%
% Inputs:
%   None
%
% Outputs:
%   tests - MATLAB function-based test suite
%
% Coverage:
%   - Common mounting-frame convention
%   - Linear temporal degradation channels
%   - Sunlight/umbra eclipse geometry
%   - CSS vector reconstruction
%   - FSS vector generation and degree-based quantization
%   - Horizon Sensor geometry
%   - Legacy IMU/MAG/GNSS/STR migration to the .common interface
%==========================================================================

    tests=functiontests(localfunctions);
end

function setupOnce(~)
    setupGideon(1234);
end

function testBoresightMountingConvention(testCase)
    b=[1;2;3];b=b/norm(b);
    C=dcmFromBoresight(b,17);
    verifyEqual(testCase,C*b,[0;0;1],'AbsTol',1e-12);
    verifyLessThan(testCase,norm(C*C'-eye(3),'fro'),1e-12);
end

function testLinearDegradation(testCase)
    c=initializeSensorCommon("TEST","GENERIC",1,zeros(3,1),eye(3));
    c.degradation.enabled=true;
    c.degradation.model="linear";
    c.degradation.lifeReference=100;
    c.degradation.endOfLife.sensitivity=0.8;
    c.degradation.endOfLife.noiseMultiplier=2;
    p=computeSensorDegradation(c,50,struct());
    verifyEqual(testCase,p.progress,0.5,'AbsTol',1e-12);
    verifyEqual(testCase,p.sensitivity,0.9,'AbsTol',1e-12);
    verifyEqual(testCase,p.noiseMultiplier,1.5,'AbsTol',1e-12);
end

function testEclipseGeometry(testCase)
    AU=149597870700;
    eSun=computeEclipseState([7000e3;0;0],[AU;0;0]);
    eUmbra=computeEclipseState([-7000e3;0;0],[AU;0;0]);
    verifyEqual(testCase,eSun.state,"SUNLIGHT");
    verifyEqual(testCase,eSun.illuminationFraction,1,'AbsTol',1e-12);
    verifyEqual(testCase,eUmbra.state,"UMBRA");
    verifyEqual(testCase,eUmbra.illuminationFraction,0,'AbsTol',1e-12);
end

function testCSSReconstruction(testCase)
    CSS=initializeCSS();
    % This test isolates deterministic cosine-law reconstruction. The default
    % physical accuracy floor is validated elsewhere and must not be sampled
    % when checking the noise-free inverse geometry to machine precision.
    CSS.reconstruction.baseAccuracyDeg=0;
    s=[1;1;1]/sqrt(3);
    n=numel(CSS.heads);
    currents=zeros(n,1);valid=false(n,1);
    perf=repmat(computeSensorDegradation(CSS.heads(1).common,0,struct()),n,1);
    for k=1:n
        h=CSS.heads(k);
        normal=h.common.mount.dcmS2B*[0;0;1];
        cosine=max(dot(normal,s),0);
        gain=h.responsivityAW*h.solarIrradianceWM2*h.areaM2;
        currents(k)=h.darkCurrentA+h.biasA+gain*cosine;
        valid(k)=cosine>0;
        perf(k)=computeSensorDegradation(h.common,0,struct());
    end
    est=estimateSunVectorFromCSS(CSS,currents,valid,perf);
    verifyTrue(testCase,est.valid);
    verifyLessThan(testCase,computeAngularSeparation(est.sunVectorBody,s),1e-8);
end

function testFSSMeasurement(testCase)
    FSS=initializeFSS();FSS.common.enabled=true;
    FSS.accuracyCrossDeg=0;FSS.accuracyAlongDeg=0;
    FSS.biasAlphaDeg=0;FSS.biasBetaDeg=0;FSS.rateNoiseCoeffDegPerDegS=0;
    truth.qTrue=[1;0;0;0];truth.rECI=[7000e3;0;0];truth.sunPosECI=truth.rECI+[1e11;0;0];truth.omegaTrue=zeros(3,1);
    env.illuminationFraction=1;env.powerGate=struct();
    [p,~]=generateFSSMeasurement(FSS,0,truth,env,struct());
    verifyTrue(testCase,p.valid);
    verifyLessThan(testCase,computeAngularSeparation(p.value,[1;0;0]),0.01);
end

function testHorizonMeasurement(testCase)
    H=initializeHorizonSensor();H.common.enabled=true;
    H.common.mount.dcmB2S=dcmFromBoresight([-1;0;0],0);H.common.mount.dcmS2B=H.common.mount.dcmB2S';
    H.accuracyDeg=0;H.biasTangentDeg=[0;0];H.moonExclusionDeg=0;
    truth.qTrue=[1;0;0;0];truth.rECI=[7000e3;0;0];truth.sunPosECI=[0;1e11;0];truth.omegaTrue=zeros(3,1);truth.epoch=datetime(2026,1,1,'TimeZone','UTC');
    env.powerGate=struct();
    [p,~]=generateHorizonMeasurement(H,0,truth,env,struct());
    verifyTrue(testCase,p.valid);
    verifyLessThan(testCase,computeAngularSeparation(p.value,[-1;0;0]),1e-8);
end

function testLegacySensorsExposeCommonInterface(testCase)
    assumeTrue(testCase,exist('angle2dcm','file')~=0);
    IMU=initializeIMU();MAG=initializeMAG();GNSS=initializeGNSS();STR=initializeSTR(2);
    verifyTrue(testCase,isfield(IMU,'common')&&isfield(IMU.gyro,'common')&&isfield(IMU.accel,'common'));
    verifyTrue(testCase,isfield(MAG,'common'));
    verifyTrue(testCase,isfield(GNSS,'common'));
    verifyTrue(testCase,all(arrayfun(@(x)isfield(x,'common'),STR)));
end
function testCommonMountingIsRuntimeSourceOfTruth(testCase)
    assumeTrue(testCase,exist('angle2dcm','file')~=0);
    GNSS=initializeGNSS();
    GNSS=setSensorMounting(GNSS,[2;0;0],eye(3));
    truth.rECI=[7000e3;0;0];truth.vECI=zeros(3,1);truth.qTrue=[1;0;0;0];truth.omegaTrue=zeros(3,1);
    env.powerGate=struct();
    [packets,~]=sampleGNSSMeasurement(GNSS,0,truth,env,struct(),GNSS.common.dt);
    verifyEqual(testCase,packets{1}.metadata.leverArmBodyM,[2;0;0],'AbsTol',0);
end

function testIndependentSTRRegistration(testCase)
    assumeTrue(testCase,exist('angle2dcm','file')~=0);
    sensors=defaultSensorConfig(defaultSpacecraftConfig());
    sensors.STR(2).common.rate=0.5;
    sensors.STR(2).common.dt=2;
    sensors.STR(2).common.enabled=false;
    M=initializeSensorManager(sensors,[]);
    idx=find(cellfun(@(x)x.type=="STR",M.entries));
    verifyEqual(testCase,numel(idx),2);
    verifyEqual(testCase,M.entries{idx(1)}.common.dt,1/sensors.STR(1).common.rate,'AbsTol',1e-12);
    verifyEqual(testCase,M.entries{idx(2)}.common.dt,2,'AbsTol',1e-12);
    verifyFalse(testCase,M.entries{idx(2)}.common.enabled);
end

function testStuckMeasurementMarksHardwareUnhealthy(testCase)
%==========================================================================
% testStuckMeasurementMarksHardwareUnhealthy - Verify that a stuck-output
%                                               fault is treated as a hardware
%                                               health failure even when the
%                                               frozen sample is numerically
%                                               marked valid.
%==========================================================================

    health.instances.MAG1 = true;
    health.familyMap.MAG1 = "MAG";
    health.minimumHealthy.MAG = 1;
    health.MAG = true;

    common = initializeSensorCommon("MAG1","MAG",1,zeros(3,1),eye(3));
    packet = buildMeasurementPacket(common,10,[1;0;0],eye(3),"BODY",true,"STUCK",0,struct());
    health = updateSensorHealth(health,{packet},[]);

    verifyFalse(testCase,health.instances.MAG1);
    verifyFalse(testCase,health.MAG);
end


function testNominalMeasurementRNGIsIndependentPerPhysicalSensor(testCase)
% Enabling an earlier sensor must not shift a later sensor's nominal noise.
    spacecraft=defaultSpacecraftConfig();
    sensorsA=defaultSensorConfig(spacecraft);

    % Keep MAG active in both cases. Toggle only the earlier IMU entry; all
    % other sensors are disabled so the comparison isolates scheduler/RNG use.
    sensorsA.IMU.common.enabled=false;
    sensorsA.IMU.gyro.common.enabled=false;
    sensorsA.IMU.accel.common.enabled=false;
    sensorsA.MAG.common.enabled=true;
    sensorsA.GNSS.common.enabled=false;
    for k=1:numel(sensorsA.STR),sensorsA.STR(k).common.enabled=false;end
    sensorsA.CSS.common.enabled=false;
    sensorsA.FSS.common.enabled=false;
    sensorsA.Horizon.common.enabled=false;

    sensorsB=sensorsA;
    sensorsB.IMU.common.enabled=true;
    sensorsB.IMU.gyro.common.enabled=true;
    sensorsB.IMU.accel.common.enabled=true;

    seed=24681357;
    managerA=initializeSensorManager(sensorsA,[],seed);
    managerB=initializeSensorManager(sensorsB,[],seed);

    truth.qTrue=[1;0;0;0];
    truth.omegaTrue=zeros(3,1);
    truth.forceTrueBody=zeros(3,1);
    truth.bECI=[22000;-3500;41000];
    env=struct();

    [managerA,pA]=updateSensors(managerA,0,truth,env);
    [managerB,pB]=updateSensors(managerB,0,truth,env);
    magA=getSensorPacket(pA,"MAG","");
    magB=getSensorPacket(pB,"MAG","");
    verifyNotEmpty(testCase,magA);verifyNotEmpty(testCase,magB);
    verifyEqual(testCase,magA.value,magB.value,'AbsTol',0);
    verifyEqual(testCase,magA.R,magB.R,'AbsTol',0);

    % Advance to one native MAG period and require the realization to remain
    % identical even though IMU has consumed many draws in managerB.
    t=sensorsA.MAG.common.dt;
    [~,pA2]=updateSensors(managerA,t,truth,env);
    [~,pB2]=updateSensors(managerB,t,truth,env);
    magA2=getSensorPacket(pA2,"MAG","");
    magB2=getSensorPacket(pB2,"MAG","");
    verifyNotEmpty(testCase,magA2);verifyNotEmpty(testCase,magB2);
    verifyEqual(testCase,magA2.value,magB2.value,'AbsTol',0);
end

