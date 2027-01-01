function rootDir = gideonRoot()
%==========================================================================
% gideonRoot - Return the absolute root directory of the GIDEON repository.
%
% Inputs:
%   None
%
% Outputs:
%   rootDir - Absolute path to the repository root                         [char]
%
% Method:
%   The location of this function is obtained with mfilename('fullpath').
%   The root is then recovered by walking upward from functions/math/.
%
% Notes:
%   This helper makes data, documentation, figure, and test paths independent
%   of the MATLAB current working directory.
%==========================================================================

    thisFile = mfilename('fullpath');
    rootDir = fileparts(fileparts(fileparts(thisFile)));
end
