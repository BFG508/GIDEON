function vectorOut = rotateVectorsByQuaternion(q,vectorIn,direction)
%==========================================================================
% rotateVectorsByQuaternion - Vectorized quaternion/vector rotation.
%
% Inputs:
%   q         - Scalar-first quaternion history, 4xN or 4x1
%   vectorIn  - Vector history, 3xN or 3x1
%   direction - "R2B" (default): vBody = C(q)*vReference
%               "B2R":           vReference = C(q)'*vBody
%
% This is algebraically identical to quat2dcm(q(:,k))*v(:,k) but avoids
% constructing a 3x3 DCM for every sample in long histories.
%==========================================================================
    if nargin<3||isempty(direction),direction="R2B";end
    if size(q,1)~=4 || size(vectorIn,1)~=3
        error('GIDEON:QuaternionVectorRotation','q must be 4xN and vectorIn 3xN.');
    end
    nq=size(q,2); nv=size(vectorIn,2); N=max(nq,nv);
    if nq~=1 && nq~=N,error('GIDEON:QuaternionVectorRotation','Quaternion history length mismatch.');end
    if nv~=1 && nv~=N,error('GIDEON:QuaternionVectorRotation','Vector history length mismatch.');end
    if nq==1 && N>1,q=repmat(q,1,N);end
    if nv==1 && N>1,vectorIn=repmat(vectorIn,1,N);end

    w=q(1,:); x=q(2,:); y=q(3,:); z=q(4,:);
    vx=vectorIn(1,:); vy=vectorIn(2,:); vz=vectorIn(3,:);
    c11=1-2*(y.^2+z.^2); c22=1-2*(x.^2+z.^2); c33=1-2*(x.^2+y.^2);
    c12=2*(x.*y+z.*w); c13=2*(x.*z-y.*w);
    c21=2*(x.*y-z.*w); c23=2*(y.*z+x.*w);
    c31=2*(x.*z+y.*w); c32=2*(y.*z-x.*w);

    if upper(string(direction))=="R2B"
        vectorOut=[c11.*vx+c12.*vy+c13.*vz; ...
                   c21.*vx+c22.*vy+c23.*vz; ...
                   c31.*vx+c32.*vy+c33.*vz];
    elseif upper(string(direction))=="B2R"
        vectorOut=[c11.*vx+c21.*vy+c31.*vz; ...
                   c12.*vx+c22.*vy+c32.*vz; ...
                   c13.*vx+c23.*vy+c33.*vz];
    else
        error('GIDEON:QuaternionVectorRotation','direction must be "R2B" or "B2R".');
    end
end
