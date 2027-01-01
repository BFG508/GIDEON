function validateSensorConfig(sensor)
%==========================================================================
% validateSensorConfig - Validate the common interface of a sensor model.
%
% Inputs:
%   sensor - Sensor configuration containing a .common field
%
% Outputs:
%   None
%
% Method:
%   Verifies required common fields, native timing, mounting dimensions, and
%   legal configuration ranges. Invalid configurations raise explicit errors
%   before a simulation starts.
%==========================================================================

    if ~isstruct(sensor) || ~isfield(sensor,'common')
        error('GIDEON:SensorConfig','Sensor configuration requires a .common field.');
    end

    c = sensor.common;
    required = {'name','type','enabled','rate','dt','mount','degradation','failure'};
    for k = 1:numel(required)
        if ~isfield(c,required{k})
            error('GIDEON:SensorConfig','Missing common sensor field: %s',required{k});
        end
    end

    validateattributes(c.rate,{'numeric'},{'scalar','positive','finite'});
    validateattributes(c.dt,{'numeric'},{'scalar','positive','finite'});
    if abs(c.dt-1/c.rate) > 1e-10*max(1,c.dt)
        error('GIDEON:SensorTiming','%s common.rate and common.dt are inconsistent.',c.name);
    end
    if ~isscalar(c.enabled)
        error('GIDEON:SensorConfig','%s common.enabled must be scalar.',c.name);
    end
    validateattributes(c.mount.positionBodyM,{'numeric'},{'size',[3,1],'finite'});
    validateattributes(c.mount.dcmB2S,{'numeric'},{'size',[3,3],'finite'});
    if ~isfield(c.mount,'dcmS2B')
        error('GIDEON:SensorMount','%s mounting requires dcmS2B.',c.name);
    end
    validateattributes(c.mount.dcmS2B,{'numeric'},{'size',[3,3],'finite'});

    orthogonalityError = norm(c.mount.dcmB2S*c.mount.dcmB2S.'-eye(3),'fro');
    inverseError = norm(c.mount.dcmS2B-c.mount.dcmB2S.','fro');
    if orthogonalityError > 1e-8 || inverseError > 1e-10 || det(c.mount.dcmB2S) < 0
        error('GIDEON:SensorMount','%s mounting DCM is not a proper, self-consistent rotation.',c.name);
    end
end
