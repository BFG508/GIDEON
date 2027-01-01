function manager = initializeSensorManager(sensorConfig, catalog, measurementSeed)
%==========================================================================
% initializeSensorManager - Register sensors under one native-rate scheduler.
%
% Each physical sensor owns an independent nominal-measurement RNG stream.
% Enabling, disabling, or adding another sensor therefore cannot shift the
% stochastic realization of an existing sensor. Failure RNGs remain isolated
% separately by applySensorFailures.
%==========================================================================

    if nargin < 2, catalog=[]; end
    if nargin < 3 || isempty(measurementSeed), measurementSeed=100042; end
    validateSensorConfig(sensorConfig.IMU);
    validateSensorConfig(struct('common',sensorConfig.IMU.gyro.common));
    validateSensorConfig(struct('common',sensorConfig.IMU.accel.common));
    validateIMUAssemblyConfig(sensorConfig.IMU);
    validateSensorConfig(sensorConfig.MAG);
    validateSensorConfig(sensorConfig.GNSS);
    for k=1:numel(sensorConfig.STR),validateSensorConfig(sensorConfig.STR(k));end
    validateSensorConfig(sensorConfig.CSS);
    for k=1:numel(sensorConfig.CSS.heads),validateSensorConfig(sensorConfig.CSS.heads(k));end
    validateSensorConfig(sensorConfig.FSS);
    validateSensorConfig(sensorConfig.Horizon);
    manager.catalog=catalog;
    manager.entries={};
    manager.packetCount=0;
    manager.measurementSeed=measurementSeed;

    manager=addEntry(manager,"IMU",sensorConfig.IMU,sensorConfig.IMU.common,measurementSeed);
    manager=addEntry(manager,"MAG",sensorConfig.MAG,sensorConfig.MAG.common,measurementSeed);
    manager=addEntry(manager,"GNSS",sensorConfig.GNSS,sensorConfig.GNSS.common,measurementSeed);
    for k=1:numel(sensorConfig.STR)
        manager=addEntry(manager,"STR",sensorConfig.STR(k),sensorConfig.STR(k).common,measurementSeed);
    end
    manager=addEntry(manager,"CSS",sensorConfig.CSS,sensorConfig.CSS.common,measurementSeed);
    manager=addEntry(manager,"FSS",sensorConfig.FSS,sensorConfig.FSS.common,measurementSeed);
    manager=addEntry(manager,"HORIZON",sensorConfig.Horizon,sensorConfig.Horizon.common,measurementSeed);
end

function manager=addEntry(manager,type,config,common,measurementSeed)
    validateattributes(common.dt,{'numeric'},{'scalar','positive'});
    e.type=string(type);
    e.config=config;
    e.common=common;
    e.nextSampleTime=0;
    e.lastSampleTime=NaN;
    e.runtime=struct();
    e.sampleCount=0;

    seed=deriveSensorSeed(measurementSeed,string(common.name),string(type));
    if exist('RandStream','class')~=0
        e.measurementStream=RandStream('mt19937ar','Seed',double(seed),'NormalTransform','Ziggurat');
    else
        outer=rng;rng(seed,'twister');e.measurementRngState=rng;rng(outer);
    end
    e.measurementSeed=seed;
    manager.entries{end+1}=e;
end

function seed=deriveSensorSeed(masterSeed,name,type)
    % Stable FNV-1a-like 32-bit hash, independent of MATLAB string hashing.
    bytes=uint8(char(type+"|"+name));
    h=uint32(2166136261);
    for k=1:numel(bytes)
        h=bitxor(h,uint32(bytes(k)));
        h=uint32(mod(uint64(h)*uint64(16777619),uint64(2^32)));
    end
    seed=double(mod(uint64(abs(floor(double(masterSeed))))+uint64(h),uint64(2^32-1)));
    if seed==0,seed=1;end
end
