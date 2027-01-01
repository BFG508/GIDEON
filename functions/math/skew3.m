function S = skew3(v)
%==========================================================================
% skew3 - Return the 3x3 cross-product matrix [v]x such that [v]x*w=v x w.
%==========================================================================
    v=v(:);
    if numel(v)~=3,error('GIDEON:skew3','Input must contain three elements.');end
    S=[0,-v(3),v(2);v(3),0,-v(1);-v(2),v(1),0];
end
