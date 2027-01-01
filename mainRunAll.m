function summary = mainRunAll(mode)
%==========================================================================
% mainRunAll - Execute all GIDEON main scripts and report PASS/FAIL status.
%
% Inputs:
%   mode - Regression scope; optional:
%          "full"  : execute every main*.m file except mainRunAll.m (default)
%          "quick" : execute all mains except long Monte Carlo entry points
%
% Outputs:
%   summary - Table containing main name, execution status, elapsed time, and
%             diagnostic error message for every discovered entry point
%
% Purpose:
%   Provides a single regression entry point for validating the complete
%   repository after code/configuration changes. Existing main scripts are
%   intentionally executed without modifying their standalone behavior.
%
% Method:
%   1. Preflight all MATLAB files for parser/syntax defects
%   2. Discover main*.m files dynamically at repository root
%   3. Apply deterministic execution order for readable regression output
%   4. Execute each script in the MATLAB base workspace through evalin
%   5. Isolate the controller function from child scripts containing clear
%   6. Capture exceptions and execution time without stopping subsequent mains
%   7. Print a final PASS/FAIL/SKIP summary and raise one aggregate error if
%      any executed main fails
%
% Notes:
%   - mainRunAll() is equivalent to mainRunAll("full").
%   - mainRunAll("quick") skips the long Monte Carlo entry points and runs
%     compact smoke-test durations for the remaining mains.
%   - mainRunAll("full") and standalone mains retain their scientific/default
%     durations. Quick mode also exports lower-DPI PNGs to reduce I/O time.
%   - The final table is also assigned to gideonMainRegressionSummary in
%     the base workspace so failure details remain available if an aggregate
%     regression error is raised.
%==========================================================================

    if nargin < 1 || isempty(mode), mode = "full"; end
    mode = lower(string(mode));
    if ~ismember(mode,["full","quick"])
        error('GIDEON:MainRunMode','mode must be "full" or "quick".');
    end

    % Persist the regression profile outside the base workspace. Child mains
    % intentionally call clear/clearvars, so root appdata is the robust way to
    % expose quick/full execution policy without changing standalone behavior.
    hadPreviousMode=isappdata(groot,'GIDEONRunMode');
    if hadPreviousMode,previousMode=getappdata(groot,'GIDEONRunMode');else,previousMode=[];end
    setappdata(groot,'GIDEONRunMode',char(mode));
    runModeCleanup=onCleanup(@()restoreRunMode(hadPreviousMode,previousMode));

    cfg = setupGideon(42);

    % Fail fast on parser/syntax defects before spending minutes in a long
    % regression or Monte Carlo campaign. Ordinary Code Analyzer warnings do
    % not block execution.
    preflightGideon(cfg.root,true);

    files = dir(fullfile(cfg.root,'main*.m'));
    names = erase(string({files.name}),'.m');
    names(names=="mainRunAll") = [];

    preferredOrder = [ ...
        "mainIMU", "mainMAG", "mainGNSS", "mainCSS", "mainFSS", "mainHSNS", ...
        "mainQUEST", "mainTRIAD", "mainSTRHDL", "mainEKFAttitude", "mainEKFNavigation", ...
        "mainSensorArchitectureDemo", "mainMonteCarloConsistency", ...
        "mainSensorResilienceMonteCarlo"];

    ordered = preferredOrder(ismember(preferredOrder,names));
    remaining = sort(names(~ismember(names,ordered)));
    names = [ordered, remaining];

    longMains = ["mainMonteCarloConsistency","mainSensorResilienceMonteCarlo"];
    n = numel(names);
    status = strings(n,1);
    elapsedS = zeros(n,1);
    message = strings(n,1);

    fprintf('\n============================================================\n');
    fprintf(' GIDEON MAIN REGRESSION - %s MODE\n',upper(mode));
    fprintf('============================================================\n');

    for k = 1:n
        name = names(k);
        if mode=="quick" && ismember(name,longMains)
            status(k) = "SKIP";
            message(k) = "Skipped in quick mode";
            fprintf('\n[%02d/%02d] %-32s SKIP\n',k,n,name);
            continue;
        end

        scriptPath = char(fullfile(cfg.root,name+".m"));
        escapedPath = strrep(scriptPath,'''','''''');
        command = sprintf('run(''%s'');',escapedPath);

        fprintf('\n[%02d/%02d] Running %s ...\n',k,n,name);
        evalin('base','clearvars;');
        timer = tic;
        try
            evalin('base',command);
            elapsedS(k) = toc(timer);
            status(k) = "PASS";
            fprintf('[%02d/%02d] %-32s PASS (%.2f s)\n',k,n,name,elapsedS(k));
        catch ME
            elapsedS(k) = toc(timer);
            status(k) = "FAIL";
            message(k) = string(ME.identifier)+": "+string(ME.message);
            fprintf(2,'[%02d/%02d] %-32s FAIL (%.2f s)\n',k,n,name,elapsedS(k));
            fprintf(2,'         %s\n',message(k));
        end
        evalin('base','clearvars;');
        close all force;
    end

    summary = table(names(:),status,elapsedS,message, ...
                    'VariableNames',{'Main','Status','ElapsedS','Message'});

    fprintf('\n============================================================\n');
    fprintf(' GIDEON MAIN REGRESSION SUMMARY\n');
    fprintf('============================================================\n');
    disp(summary);
    fprintf(' PASS: %d | FAIL: %d | SKIP: %d\n', ...
            nnz(status=="PASS"),nnz(status=="FAIL"),nnz(status=="SKIP"));

    assignin('base','gideonMainRegressionSummary',summary);

    failed = status=="FAIL";
    if any(failed)
        error('GIDEON:MainRegressionFailed', ...
              '%d main script(s) failed. Inspect the returned/printed summary.',nnz(failed));
    end
end

function restoreRunMode(hadPreviousMode,previousMode)
    if hadPreviousMode
        setappdata(groot,'GIDEONRunMode',previousMode);
    elseif isappdata(groot,'GIDEONRunMode')
        rmappdata(groot,'GIDEONRunMode');
    end
end
