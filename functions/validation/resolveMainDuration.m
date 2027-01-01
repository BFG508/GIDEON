function durationS = resolveMainDuration(fullDurationS, quickDurationS)
%==========================================================================
% resolveMainDuration - Select standalone/full or regression/quick duration.
%
% mainRunAll("quick") stores its execution profile in root appdata so child
% scripts may retain their normal standalone duration while using a compact
% smoke-test duration during repository regression. This avoids changing the
% scientific standalone cases merely to make CI/smoke testing practical.
%==========================================================================

    durationS = fullDurationS;
    if isappdata(groot,'GIDEONRunMode')
        mode = lower(string(getappdata(groot,'GIDEONRunMode')));
        if mode == "quick"
            durationS = quickDurationS;
        end
    end
end
