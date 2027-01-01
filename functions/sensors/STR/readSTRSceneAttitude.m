function qTrue = readSTRSceneAttitude(fileName)
%==========================================================================
% readSTRSceneAttitude - Read the true attitude of an exported star field.
%
% Inputs:
%   fileName - Text file written by exportSTRTestVectors.m
%
% Outputs:
%   qTrue - ECI-to-Body quaternion [qw;qx;qy;qz]
%==========================================================================

    token=regexp(fileread(fileName),'quaternion: ([^\r\n]+)','tokens','once');
    if isempty(token)
        error('GIDEON:STRSceneFile','%s has no true attitude.',fileName);
    end
    qTrue=sscanf(token{1},'%f');
    qTrue=qTrue/norm(qTrue);
end
