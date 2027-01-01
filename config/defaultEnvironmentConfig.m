function environment = defaultEnvironmentConfig()
%==========================================================================
% defaultEnvironmentConfig - Define environmental aging and eclipse settings
%                            used by modular sensor simulations.
%
% Outputs:
%   environment - Environment configuration structure
%==========================================================================

    environment.radiation.doseRateKradPerYear = 2.0;
    environment.thermal.cyclesPerOrbit = 1;
    environment.power.enabled = true;
end
