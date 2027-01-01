function tests = testCoreMath
%==========================================================================
% testCoreMath - Define deterministic unit/regression tests for core GIDEON
%                mathematical and physical helper functions.
%
% Inputs:
%   None
%
% Outputs:
%   tests - MATLAB function-based test suite
%
% Coverage:
%   - Native multirate sensor-sampling masks
%   - Right-multiplicative quaternion error convention
%   - MEKF covariance reset symmetry/positive definiteness
%   - Greenwich sidereal time at J2000.0
%   - Hipparcos proper-motion propagation
%   - Geometry-dependent star-tracker Fisher bound
%   - Vectorized central-gravity + J2 acceleration
%   - UTC datetime compatibility at Aerospace Toolbox boundaries
%   - Portable IGRF-13/14 generation selection for post-2025 epochs
%==========================================================================

    tests = functiontests(localfunctions);
end

function setupOnce(~)
    setupGideon(1234);
end

function testSensorSampleMask(testCase)
    t=0:1/120:2;
    mask=sensorSampleMask(t,1.0);
    verifyEqual(testCase,find(mask),[1 121 241]);
end

function testQuaternionRightError(testCase)
    qEst=[1;0;0;0];
    d=[1;-2;0.5]*1e-4;
    qTrue=quatmultiply(qEst,smallAng2quat(d));
    got=attitudeErrorVector(qEst,qTrue);
    verifyEqual(testCase,got,d,'AbsTol',1e-8);
end

function testMEKFResetPreservesSPD(testCase)
    A=randn(12); P=A*A'+eye(12);
    Pr=resetMEKFCovariance(P,[0.01;-0.02;0.005]);
    verifyLessThan(testCase,norm(Pr-Pr','fro'),1e-10);
    verifyGreaterThan(testCase,min(eig(Pr)),0);
end

function testGMSTJ2000(testCase)
    assumeTrue(testCase,exist('juliandate','file')~=0 || exist('juliandate','builtin')~=0);
    d=datetime(2000,1,1,12,0,0,'TimeZone','UTC');
    theta=rad2deg(greenwichSiderealTime(d));
    verifyEqual(testCase,theta,280.46061837,'AbsTol',1e-7);
end


function testUTCDatetimeToolboxBoundary(testCase)
    zoned=datetime(2026,1,1,0,0,0,'TimeZone','UTC');
    toolboxTime=utcDatetimeForToolbox(zoned);
    verifyTrue(testCase,isempty(toolboxTime.TimeZone));
    verifyEqual(testCase,[year(toolboxTime),month(toolboxTime),day(toolboxTime), ...
                          hour(toolboxTime),minute(toolboxTime),second(toolboxTime)], ...
                         [2026,1,1,0,0,0]);

    if exist('decyear','file')~=0 || exist('decyear','builtin')~=0
        dec=decyear(toolboxTime);
        verifyEqual(testCase,dec,2026,'AbsTol',1e-12);
    end

    if exist('dcmeci2ecef','file')~=0 || exist('dcmeci2ecef','builtin')~=0
        C=dcmeci2ecef('IAU-2000/2006',toolboxTime);
        verifySize(testCase,C,[3 3]);
    end
end

function testIGRF14MatchesToolboxDefinitiveEpochs(testCase)
    % DGRF 2010/2015 are identical in IGRF-13 and IGRF-14.
    assumeTrue(testCase,exist('igrfmagm','file')~=0);
    lat=[0;45;-60;89;-23];lon=[0;120;-75;10;179];alt=[0;400e3;550e3;800e3;500e3];
    for epochYear=[2010 2012.5 2015]
        years=epochYear*ones(5,1);
        verifyEqual(testCase,evaluateIGRF14(alt,lat,lon,years), ...
            igrfmagm(alt,lat,lon,years,'13'),'AbsTol',0.1);
    end
end

function testIGRF14VectorizationAndSecularVariation(testCase)
    years=[2020;2025;2026;2030];
    field=evaluateIGRF14(500e3*ones(4,1),10*ones(4,1),20*ones(4,1),years);
    for k=1:4
        verifyEqual(testCase,field(k,:),evaluateIGRF14(500e3,10,20,years(k)),'AbsTol',1e-9);
    end
    % Predictive epochs are linear in time after 2025.
    verifyEqual(testCase,field(4,:)-field(2,:),5*(field(3,:)-field(2,:)),'AbsTol',1e-6);
    verifyError(testCase,@()evaluateIGRF14(0,0,0,2030.1),'GIDEON:IGRFDateRange');
end

function testGeomagneticFieldRotationMatchesAerospaceDCM(testCase)
    epoch=datetime(2026,1,1,0,0,0,'TimeZone','UTC'); t=[0 900 1800];
    r=[6.9e6 -2e6 1e5;1e5 5e6 -3e6;1e6 4.3e6 -6.2e6];
    history=simulateGeomagneticField(t,r,epoch);
    for k=1:3
        date=utcDatetimeForToolbox(epoch+seconds(t(k)));
        C=dcmeci2ecef('IAU-2000/2006',date); lla=ecef2lla((C*r(:,k))','WGS84');
        ned=evaluateIGRF14(lla(3),lla(1),lla(2),decyear(date));
        expected=C'*dcmecef2ned(lla(1),lla(2))'*ned(:);
        verifyEqual(testCase,simulateGeomagneticField(t(k),r(:,k),epoch),expected,'AbsTol',1e-6);
        verifyEqual(testCase,history(:,k),expected,'AbsTol',1e-3);
    end
end

function testHipparcosProperMotion(testCase)
    c.RA=10; c.DEC=20; c.pmRA=1000; c.pmDEC=500; c.rECI=[1;0;0];
    t=datetime(2026,1,1,12,0,0,'TimeZone','UTC');
    cp=propagateHipparcosCatalog(c,t);
    verifyGreaterThan(testCase,cp.raEpoch,c.RA);
    verifyGreaterThan(testCase,cp.decEpoch,c.DEC);
    verifyEqual(testCase,norm(cp.rECI),1,'AbsTol',1e-12);
end

function testFisherBoundUsesGeometry(testCase)
    m.nStars=3;
    m.rBody=[1 0 0;0 1 0;0 0 1];
    m.rECIRef=m.rBody;
    m.sigmaAngleRad=[1;1;1]*1e-4;
    m.weights=ones(3,1)/3;
    info=computeAttitudeCRLB(m,1);
    verifyTrue(testCase,info.fullRank);
    verifyEqual(testCase,info.cov,0.5e-8*eye(3),'RelTol',1e-10);
end

function testGravityJ2Shape(testCase)
    r=[7000e3 7100e3;0 1e3;0 2e3];
    a=gravityJ2Acceleration(r);
    verifySize(testCase,a,[3 2]);
    verifyLessThan(testCase,a(1,1),0);
end

function testQUESTMatchesDavenportOptimum(testCase)
    % Independent reference: dominant eigenvector of Davenport's K matrix.
    stream=RandStream('mt19937ar','Seed',7);
    angles=[0 0.3 2 pi-1e-7 pi pi pi];
    axesList=[randn(stream,3,4),eye(3)];
    for k=1:numel(angles)
        axisUnit=axesList(:,k)/norm(axesList(:,k));
        qTrue=[cos(angles(k)/2);sin(angles(k)/2)*axisUnit];
        for noiseRad=[0 1e-4]
            ref=normc3(randn(stream,3,8));
            body=normc3(quat2dcm(qTrue)*ref+noiseRad*randn(stream,3,8));
            weights=0.5+rand(stream,1,8);
            [~,qEst,~,info]=evalc('solveQUESTAttitude(questInput(body,ref,weights),1)');
            [qRef,lambdaRef]=davenportReference(body,ref,weights);
            verifyLessThan(testCase,norm(attitudeErrorVector(qEst,qRef)),1e-9);
            verifyEqual(testCase,info.lambdaMax,lambdaRef,'AbsTol',1e-12);
            verifyEqual(testCase,info.lambdaMax,1-info.lossWahba,'AbsTol',1e-12);
        end
    end
end

function testQUESTRejectsUnobservableGeometry(testCase)
    v=[1;0;0];
    verifyError(testCase,@()solveQUESTAttitude(questInput([v v],[v v],[1 1]),1), ...
        'GIDEON:QUESTObservability');
    verifyError(testCase,@()solveQUESTAttitude(questInput(v,v,1),1), ...
        'GIDEON:QUESTObservations');
end

function testPrecessionMatchesIAU2006(testCase)
    assumeTrue(testCase,exist('dcmeci2ecef','file')~=0);
    date=datetime(2026,1,1,0,0,0);
    theta=greenwichSiderealTime(date);c=cos(theta);s=sin(theta);
    C=[c s 0;-s c 0;0 0 1]*precessionMatrixIAU76(date);
    delta=C*dcmeci2ecef('IAU-2000/2006',date)';
    angleArcsec=acos(min((trace(delta)-1)/2,1))*180/pi*3600;
    verifyLessThan(testCase,angleArcsec,25); % neglected nutation, not 0.36 deg
end

function testMEKFErrorStateMatchesMeasurementModel(testCase)
    % A MAG innovation must equal H*error for the joint attitude/bias error.
    dTheta=[1;-2;1.5]*1e-6;biasTrue=[3;-1;2];
    q0=[0.8;0.2;-0.4;0.4];q0=q0/norm(q0);
    qTrue=quatmultiply(q0,smallAng2quat(dTheta));
    field=[20000;-15000;30000];
    err=computeMEKFErrorState(q0,zeros(12,1),qTrue,zeros(3,1),zeros(3,1),biasTrue);
    predicted=quat2dcm(q0)*field;
    innovation=quat2dcm(qTrue)*field+biasTrue-predicted;
    verifyEqual(testCase,innovation,skew3(predicted)*err(1:3)+err(10:12),'AbsTol',1e-6);
end

function testAllanIdentificationRecoversKnownNoise(testCase)
    % Exact white + flicker-free random-walk Allan curve.
    tau=logspace(-2,4,60);N=2e-3;K=5e-6;
    p=extractAllanNoiseParameters(tau,sqrt(N^2./tau+K^2*tau/3));
    verifyEqual(testCase,p.N,N,'RelTol',0.01);
    verifyEqual(testCase,p.K,K,'RelTol',0.02);
    p=extractAllanNoiseParameters(tau,N./sqrt(tau));
    verifyTrue(testCase,isnan(p.K));
end

function meas=questInput(body,ref,weights)
    meas=struct('nStars',size(body,2),'rBody',body,'rECIRef',ref,'weights',weights);
end

function v=normc3(v)
    v=v./vecnorm(v);
end

function [q,lambda]=davenportReference(body,ref,weights)
    B=(body.*(weights/sum(weights)))*ref';
    z=[B(2,3)-B(3,2);B(3,1)-B(1,3);B(1,2)-B(2,1)];
    [V,L]=eig([B+B'-trace(B)*eye(3),z;z',trace(B)],'vector');
    [lambda,i]=max(L);q=V([4 1 2 3],i);
end
