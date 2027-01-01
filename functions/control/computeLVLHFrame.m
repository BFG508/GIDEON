function ref = computeLVLHFrame(rECI, vECI)
%==========================================================================
% computeLVLHFrame - Construct GIDEON's LVLH frame and exact instantaneous
%                    orbital angular rate from r and v.
%
% Convention:
%   +Z_LVLH = nadir = -r_hat
%   +Y_LVLH = -h_hat
%   +X_LVLH completes the right-handed frame (approximately along-track)
%==========================================================================
    r=rECI(:);v=vECI(:);rn=norm(r);h=cross(r,v);hn=norm(h);
    if rn<=eps||hn<=eps,error('GIDEON:LVLH','r and r x v must be non-zero.');end
    z=-r/rn;y=-h/hn;x=cross(y,z);x=x/norm(x);
    ref.dcmECI2LVLH=[x';y';z'];
    ref.omegaOrbitalRadS=hn/rn^2;
    ref.omegaLVLHLVLH=[0;-ref.omegaOrbitalRadS;0];
end
