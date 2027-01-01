function C = rotationMatrixFromRotationVector(phi)
%==========================================================================
% rotationMatrixFromRotationVector - exp(skew(phi)) via Rodrigues formula.
%
% Algebraically identical to expm(skew3(phi)) for a 3-D rotation vector, with
% stable small-angle series for sin(theta)/theta and (1-cos(theta))/theta^2.
%==========================================================================
    phi=phi(:);
    if numel(phi)~=3,error('GIDEON:RotationVector','phi must be a 3-vector.');end
    theta2=dot(phi,phi); K=skew3(phi);
    if theta2<1e-12
        % Terms are retained well beyond double precision for tracker jitter.
        a=1-theta2/6+theta2^2/120;
        b=0.5-theta2/24+theta2^2/720;
    else
        theta=sqrt(theta2);
        a=sin(theta)/theta;
        b=(1-cos(theta))/theta2;
    end
    C=eye(3)+a*K+b*(K*K);
end
