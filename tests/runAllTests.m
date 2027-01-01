function results = runAllTests()
%==========================================================================
% runAllTests - Execute the complete GIDEON MATLAB regression-test suite.
%
% Inputs:
%   None
%
% Outputs:
%   results - MATLAB unit-test result array
%
% Method:
%   Initializes deterministic project paths/random state, discovers all
%   tests below tests/, executes them with runtests, displays the result
%   table, and asserts that the complete suite succeeds.
%==========================================================================

    cfg=setupGideon(1234);
    preflightGideon(cfg.root,true);
    results=runtests(fullfile(gideonRoot(),'tests'),'IncludeSubfolders',true);
    disp(results);
    assertSuccess(results);
end
