function report = preflightGideon(rootDir, verbose)
%==========================================================================
% preflightGideon - Detect MATLAB parse/syntax failures before long runs.
%
% Inputs:
%   rootDir - Repository root; optional, default = gideonRoot()
%   verbose - Print summary; optional, default = true
%
% Outputs:
%   report - Table with files that failed function parsing or emitted a
%            syntax-like Code Analyzer diagnostic
%
% Notes:
%   Code Analyzer style/performance warnings are intentionally ignored. The
%   gate only stops the campaign for parser-level defects, so long Monte Carlo
%   simulations are not started with a broken .m file elsewhere in the repo.
%==========================================================================

    if nargin < 1 || isempty(rootDir), rootDir = gideonRoot(); end
    if nargin < 2 || isempty(verbose), verbose = true; end

    files = [dir(fullfile(rootDir,'*.m')); dir(fullfile(rootDir,'**','*.m'))];
    [~,idx] = unique(fullfile({files.folder},{files.name}),'stable');
    files = files(idx);

    failedFile = strings(0,1);
    failedLine = zeros(0,1);
    failedMessage = strings(0,1);

    syntaxTerms = ["parse error","invalid expression","unterminated","not terminated properly", ...
                   "unbalanced","unexpected matlab expression", ...
                   "illegal use","invalid use of operator"];

    for k = 1:numel(files)
        path = fullfile(files(k).folder,files(k).name);
        text = fileread(path);

        % Function files can be forced through the MATLAB parser cheaply by
        % asking for their arity. This does not execute the function body.
        token = regexp(text, ...
            '^\s*function\s+(?:\[[^\]]+\]|\w+)\s*=\s*(\w+)(?:\s*\(|\s*$)|^\s*function\s+(\w+)(?:\s*\(|\s*$)', ...
            'tokens','once','lineanchors');
        if ~isempty(token)
            fn = token{find(~cellfun(@isempty,token),1)};
            try
                nargin(fn);
            catch ME
                failedFile(end+1,1) = string(path); %#ok<AGROW>
                failedLine(end+1,1) = 0; %#ok<AGROW>
                failedMessage(end+1,1) = string(ME.identifier)+": "+string(ME.message); %#ok<AGROW>
                continue;
            end
        end

        % checkcode also parses scripts. Ignore ordinary analyzer advice and
        % only promote messages that clearly indicate a syntax/parser defect.
        try
            messages = checkcode(path,'-id');
            for m = 1:numel(messages)
                msg = lower(string(messages(m).message));
                if any(contains(msg,syntaxTerms))
                    failedFile(end+1,1) = string(path); %#ok<AGROW>
                    if isfield(messages,'line'), failedLine(end+1,1)=messages(m).line; else, failedLine(end+1,1)=0; end %#ok<AGROW>
                    failedMessage(end+1,1) = string(messages(m).message); %#ok<AGROW>
                end
            end
        catch ME
            % A parser failure from Code Analyzer itself is also fatal.
            id = string(ME.identifier);
            msg = lower(string(ME.message));
            if startsWith(id,"MATLAB:m_") || any(contains(msg,syntaxTerms))
                failedFile(end+1,1) = string(path); %#ok<AGROW>
                failedLine(end+1,1) = 0; %#ok<AGROW>
                failedMessage(end+1,1) = id+": "+string(ME.message); %#ok<AGROW>
            end
        end
    end

    report = table(failedFile,failedLine,failedMessage, ...
                   'VariableNames',{'File','Line','Message'});

    if verbose
        fprintf('\n=== GIDEON preflight ===\n');
        fprintf(' MATLAB files checked: %d\n',numel(files));
        fprintf(' Parser/syntax failures: %d\n',height(report));
    end

    if ~isempty(report)
        disp(report);
        error('GIDEON:PreflightFailed', ...
              '%d parser/syntax issue(s) detected before simulation start.',height(report));
    end
end
