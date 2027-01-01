function validateIMUAssemblyConfig(IMU)
%==========================================================================
% validateIMUAssemblyConfig - Enforce the single-assembly IMU contract.
%
% GIDEON schedules and powers gyro + accelerometer as one physical IMU. The
% child .common structures exist only for channel-specific packet identity,
% degradation and failure injection. They may not independently change enable
% state, native timing or mounting because that would contradict the single
% Sensor Manager entry and the parent power gate.
%==========================================================================

    parent=IMU.common;
    names={'gyro','accel'};
    for k=1:numel(names)
        c=IMU.(names{k}).common;
        if logical(c.enabled)~=logical(parent.enabled)
            error('GIDEON:IMUAssembly', ...
                'IMU.%s.common.enabled must match IMU.common.enabled. Use channel failure configuration for independent channel faults.',names{k});
        end
        if abs(c.rate-parent.rate)>1e-12*max(1,parent.rate) || ...
           abs(c.dt-parent.dt)>1e-12*max(1,parent.dt)
            error('GIDEON:IMUAssembly', ...
                'IMU.%s timing must match the parent IMU scheduler.',names{k});
        end
        if norm(c.mount.dcmB2S-parent.mount.dcmB2S,'fro')>1e-12 || ...
           norm(c.mount.positionBodyM-parent.mount.positionBodyM)>1e-12
            error('GIDEON:IMUAssembly', ...
                'IMU.%s mounting must match IMU.common mounting.',names{k});
        end
        if abs(c.powerW)>eps
            error('GIDEON:IMUAssembly', ...
                'IMU.%s.common.powerW must be zero; IMU power is accounted at IMU.common.',names{k});
        end
    end
end
