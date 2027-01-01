function [qNext, omegaNext, torqueInfo] = propagateAttitudeStep(q, omega, env, attParams, scParams, actuatorTorqueBody, dt)
%==========================================================================
% propagateAttitudeStep - Advance the rigid-body attitude by one base-rate
%                         step using realized actuator and disturbance torque.
%
% Inputs:
%   q,omega             - Current ECI->Body attitude and Body rate
%   env                 - Instantaneous orbit/environment fields
%   attParams,scParams  - Plant parameters
%   actuatorTorqueBody  - Realized RW + MTQ Body torque                  [N m]
%   dt                  - Integration interval                              [s]
%==========================================================================

    actuatorTorqueBody=actuatorTorqueBody(:);
    [k1q,k1w,t1]=derivative(q,omega,env,attParams,scParams,actuatorTorqueBody);
    q2=normalizeQ(q+0.5*dt*k1q); w2=omega+0.5*dt*k1w;
    [k2q,k2w]=derivative(q2,w2,env,attParams,scParams,actuatorTorqueBody);
    q3=normalizeQ(q+0.5*dt*k2q); w3=omega+0.5*dt*k2w;
    [k3q,k3w]=derivative(q3,w3,env,attParams,scParams,actuatorTorqueBody);
    q4=normalizeQ(q+dt*k3q); w4=omega+dt*k3w;
    [k4q,k4w]=derivative(q4,w4,env,attParams,scParams,actuatorTorqueBody);

    qNext=normalizeQ(q+(dt/6)*(k1q+2*k2q+2*k3q+k4q));
    omegaNext=omega+(dt/6)*(k1w+2*k2w+2*k3w+k4w);
    torqueInfo=t1;
    torqueInfo.actuator=actuatorTorqueBody;
    torqueInfo.total=t1.disturbance.total+actuatorTorqueBody;
end

function [qDot,wDot,info]=derivative(q,w,env,attParams,scParams,actuatorTorque)
    d=computeAttitudeDisturbanceTorques(q,env,attParams,scParams);
    total=d.total+actuatorTorque;
    qDot=0.5*skewMatrix(w)*q(:);
    rhs=total-cross(w(:),attParams.I*w(:));
    if isfield(attParams,'IInv'),wDot=attParams.IInv*rhs;else,wDot=attParams.I\rhs;end
    if nargout>2
        info.disturbance=d;
        info.actuator=actuatorTorque;
        info.total=total;
    end
end

function q=normalizeQ(q)
    q=q(:)/norm(q);
end
