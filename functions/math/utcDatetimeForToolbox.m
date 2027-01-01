function dtToolbox = utcDatetimeForToolbox(dt)
%==========================================================================
% utcDatetimeForToolbox: Convert datetime values to UTC clock values without
%                        an attached TimeZone for toolbox compatibility.
%
% Inputs:
%   dt        - MATLAB datetime scalar or array. Zoned and unzoned inputs are
%               accepted; unzoned values are interpreted as UTC by GIDEON.
%
% Outputs:
%   dtToolbox - Datetime array containing the same UTC clock values with an
%               empty TimeZone property.
%
% Method:
%   1. If the input is unzoned, assign UTC without changing its clock fields.
%   2. If the input is zoned, convert the represented instant to UTC.
%   3. Remove the TimeZone label while retaining the resulting UTC clock time.
%
% Notes:
%   Some MATLAB Aerospace Toolbox routines internally combine the supplied
%   datetime with unzoned reference epochs. MATLAB does not permit arithmetic
%   or comparison between zoned and unzoned datetime arrays and raises
%   MATLAB:datetime:IncompatibleTZ. This helper preserves GIDEON's explicit
%   UTC convention while providing toolbox-compatible datetime values only at
%   the external-function boundary.
%==========================================================================

    if ~isdatetime(dt)
        error('GIDEON:InvalidDatetime', 'Input must be a MATLAB datetime array.');
    end

    dtToolbox = dt;

    dtToolbox.TimeZone = 'UTC';

    dtToolbox.TimeZone = '';
end
