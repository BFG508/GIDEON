function [mCmd, state] = computeBdotCommand(BBodyT, state, dt, gain, maxDipoleAm2)
%==========================================================================
% computeBdotCommand - Compute a saturated B-dot magnetorquer command for
%                      detumbling/safe mode.
%
% Inputs:
%   BBodyT       - Current Body-frame magnetic field                      [T]
%   state         - Previous B-dot state
%   dt            - Elapsed time                                           [s]
%   gain          - B-dot feedback gain
%   maxDipoleAm2 - Maximum commanded dipole magnitude                    [A m^2]
%
% Outputs:
%   mCmd  - Commanded magnetic dipole in Body frame                       [A m^2]
%   state - Updated previous-field state
%==========================================================================

    if nargin<2||isempty(state),state=struct();end
    if ~isfield(state,'BPrev'),state.BPrev=BBodyT(:);end
    dB=(BBodyT(:)-state.BPrev)/max(dt,eps);
    mCmd=-gain*dB;
    n=norm(mCmd); if n>maxDipoleAm2,mCmd=mCmd*(maxDipoleAm2/n);end
    state.BPrev=BBodyT(:);
end
