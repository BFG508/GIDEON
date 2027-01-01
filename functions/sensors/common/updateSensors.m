function [manager, packets] = updateSensors(manager, t, truth, env)
%==========================================================================
% updateSensors - Native-clock sensor scheduler with sensor-local RNG streams.
%
% Modern MATLAB uses persistent RandStream handles, avoiding serialization of
% the full global RNG state at every sensor sample. A legacy rng-state fallback
% is retained. The Mersenne-Twister algorithm and per-sensor seeds are unchanged.
%==========================================================================
    packets={};
    tol=1e-9*max(1,abs(t));
    for i=1:numel(manager.entries)
        e=manager.entries{i};
        if t+tol<e.nextSampleTime,continue;end

        if isnan(e.lastSampleTime),dt=e.common.dt;else,dt=max(t-e.lastSampleTime,eps);end
        groupKey=matlab.lang.makeValidName(char(e.common.name));groupPowered=true;
        if isfield(env,'powerGate')&&isfield(env.powerGate,groupKey),groupPowered=env.powerGate.(groupKey);end
        if ~e.common.enabled||~groupPowered
            e.lastSampleTime=t;e.sampleCount=e.sampleCount+1;
            while e.nextSampleTime<=t+tol,e.nextSampleTime=e.nextSampleTime+e.common.dt;end
            manager.entries{i}=e;continue;
        end

        useStream=isfield(e,'measurementStream')&&isa(e.measurementStream,'RandStream');
        if useStream
            outerStream=RandStream.getGlobalStream;
            RandStream.setGlobalStream(e.measurementStream);
            cleanup=onCleanup(@()RandStream.setGlobalStream(outerStream));
        else
            outerRng=rng;rng(e.measurementRngState);
            cleanup=onCleanup(@()rng(outerRng));
        end
        try
            switch upper(e.type)
                case "IMU"
                    [localPackets,e.runtime]=sampleIMUMeasurement(e.config,t,truth,env,e.runtime,dt);
                case "MAG"
                    [p,e.runtime]=sampleMAGMeasurement(e.config,t,truth,env,e.runtime,dt);localPackets={p};
                case "GNSS"
                    [localPackets,e.runtime]=sampleGNSSMeasurement(e.config,t,truth,env,e.runtime,dt);
                case "STR"
                    if isempty(manager.catalog),localPackets={};else,[localPackets,e.runtime]=sampleSTRMeasurement(e.config,t,truth,env,manager.catalog,e.runtime);end
                case "CSS"
                    [p,e.runtime]=generateCSSMeasurement(e.config,t,truth,env,e.runtime);localPackets={p};
                case "FSS"
                    [p,e.runtime]=generateFSSMeasurement(e.config,t,truth,env,e.runtime);localPackets={p};
                case "HORIZON"
                    [p,e.runtime]=generateHorizonMeasurement(e.config,t,truth,env,e.runtime);localPackets={p};
                otherwise
                    error('GIDEON:SensorManager','Unsupported sensor type: %s',e.type);
            end
            if ~useStream,e.measurementRngState=rng;end
        catch ME
            if ~useStream,e.measurementRngState=rng;end
            clear cleanup
            rethrow(ME);
        end
        clear cleanup

        packets=[packets,localPackets]; %#ok<AGROW>
        e.lastSampleTime=t;e.sampleCount=e.sampleCount+1;
        while e.nextSampleTime<=t+tol,e.nextSampleTime=e.nextSampleTime+e.common.dt;end
        manager.entries{i}=e;
    end
    manager.packetCount=manager.packetCount+numel(packets);
end
