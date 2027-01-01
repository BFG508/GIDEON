function spacecraft = defaultSpacecraftConfig()
%==========================================================================
% defaultSpacecraftConfig - Define the complete physical spacecraft plant.
%
% Outputs:
%   spacecraft - Geometry, mass properties, disturbance parameters,
%                reference axes, keep-out cones, and truth-controller data.
%==========================================================================

    spacecraft.bodyDimensionsM = [0.8; 0.8; 1.0];
    spacecraft.massKg = 100.0;
    % Assumed deployed inertia (with appendages), hence larger than the
    % 13.7/13.7/10.7 kg m^2 of a homogeneous 100 kg box of these dimensions.
    spacecraft.inertiaKgm2 = diag([20, 25, 30]);

    spacecraft.aero.Cd = 2.0;
    spacecraft.aero.areaM2 = 1.0;
    spacecraft.aero.centerOfPressureBodyM = [0.05; 0; 0];

    spacecraft.srp.Cr = 1.5;
    spacecraft.srp.areaM2 = 1.2;
    spacecraft.srp.centerOfPressureBodyM = [0; 0.10; 0];

    spacecraft.residualMagneticDipoleAm2 = [0.02; -0.015; 0.05];

    spacecraft.referenceAxis.sunBody = [1;0;0];
    spacecraft.referenceAxis.nadirBody = [0;0;1];

    % Controller used only by the standalone centralized truth generator.
    % The modular scenario closes the loop through the configured RW/MTQ
    % actuators and does not use an ideal truth-side control torque.
    spacecraft.truthController.Kp = 0.5;
    spacecraft.truthController.Kd = 2.0;
    spacecraft.truthController.mode = 'LVLH';

    spacecraft.keepOutCones = struct( ...
        'axisBody',{[0;0;-1]}, ...
        'halfAngleDeg',{18}, ...
        'name',{"Antenna/deck obstruction"});
end
