function report = saveFigure(figHandle, figDir, figName, exportOptions, rasterDPI)
%==========================================================================
% saveFigure - Save a MATLAB figure in all configured output formats.
%
% Inputs:
%   figHandle     - Handle to MATLAB figure object to be saved
%   figDir        - Target directory path
%   figName       - Base filename without extension
%   exportOptions - Optional plotting/export override struct, extension list,
%                   or scalar DPI for backward compatibility
%   rasterDPI     - Optional DPI when exportOptions is an extension list
%
% Outputs:
%   report - Per-format export status. Existing no-output calls remain valid.
%
% Reliability design:
%   - Every format is written to a same-directory temporary file first.
%   - The final file is replaced only after the temporary export is complete
%     and non-empty, so a failed .fig write cannot corrupt the last good file.
%   - Formats are isolated from each other. If .fig fails, PNG/SVG are still
%     attempted. The call fails only when every requested format fails.
%   - Native .fig export retries through hgsave when savefig itself fails.
%
% Raster precision:
%   PNG/JPG/TIFF retain the configured DPI (300 dpi by default). Vector and
%   MATLAB-native formats are not rasterized.
%==========================================================================

    exportConfig = figureExportConfig();

    if nargin >= 4 && ~isempty(exportOptions)
        if (ischar(exportOptions) || isstring(exportOptions) || iscellstr(exportOptions)) ...
                && nargin >= 5 && ~isempty(rasterDPI)
            override.formats = exportOptions;
            override.dpi = rasterDPI;
            exportConfig = mergeExportConfig(exportConfig, override);
        else
            exportConfig = mergeExportConfig(exportConfig, exportOptions);
        end
    elseif nargin >= 5 && ~isempty(rasterDPI)
        exportConfig = mergeExportConfig(exportConfig, rasterDPI);
    end

    if ~exist(figDir, 'dir')
        mkdir(figDir);
    end

    baseName = char(figName);
    nFormats = numel(exportConfig.formats);
    report = repmat(struct('format',"",'file',"",'success',false,'message',""),nFormats,1);

    nSuccess = 0;
    for k = 1:nFormats
        extension = exportConfig.formats(k);
        outputFile = fullfile(figDir, [baseName, char(extension)]);
        report(k).format = string(extension);
        report(k).file = string(outputFile);
        try
            atomicExport(figHandle, outputFile, extension, exportConfig.dpi, figDir);
            report(k).success = true;
            nSuccess = nSuccess + 1;
            fprintf('  Saved: %s\n', outputFile);
        catch ME
            report(k).message = string(ME.identifier) + ": " + string(ME.message);
            warning('GIDEON:FigureExportFailed', ...
                    'Could not save %s (%s). Remaining formats will still be attempted.', ...
                    outputFile, ME.message);
        end
    end

    if nSuccess == 0
        messages = strjoin([report.message], ' | ');
        error('GIDEON:AllFigureExportsFailed', ...
              'All figure exports failed for %s. %s', baseName, char(messages));
    elseif nSuccess < nFormats
        warning('GIDEON:PartialFigureExport', ...
                'Saved %d/%d requested formats for %s.', nSuccess, nFormats, baseName);
    end
end

function atomicExport(figHandle, outputFile, extension, dpi, figDir)
%ATOMICEXPORT Export to a temporary file and atomically replace destination.

    extensionChar = char(extension);
    tempFile = [tempname(figDir), extensionChar];
    cleanup = onCleanup(@()deleteIfPresent(tempFile));

    try
        exportSingleFormat(figHandle, tempFile, extension, dpi);
    catch firstError
        if strcmp(extensionChar,'.fig') && exist('hgsave','file') == 2
            deleteIfPresent(tempFile);
            try
                hgsave(figHandle, tempFile);
            catch
                rethrow(firstError);
            end
        else
            rethrow(firstError);
        end
    end

    info = dir(tempFile);
    if isempty(info) || info.bytes <= 0
        error('GIDEON:EmptyFigureExport', ...
              'Figure exporter produced an empty file: %s', tempFile);
    end

    % Force-replace in one same-directory move. The previous completed file
    % is left untouched if the move itself fails.
    [ok,msg] = movefile(tempFile,outputFile,'f');
    if ~ok
        error('GIDEON:FigureMoveFailed', ...
              'Could not move completed export to %s: %s', outputFile, msg);
    end
end

function deleteIfPresent(path)
    if exist(path,'file') == 2
        try
            delete(path);
        catch
            % Best-effort cleanup only.
        end
    end
end

function config = mergeExportConfig(baseConfig, override)
%MERGEEXPORTCONFIG Apply a local override without changing global settings.

    config = baseConfig;
    if isstruct(override)
        if isfield(override, 'formats') && ~isempty(override.formats)
            temp = figureExportConfig(override);
            config.formats = temp.formats;
            figureExportConfig(baseConfig);
        end
        if isfield(override, 'dpi') && ~isempty(override.dpi)
            temp = figureExportConfig(struct('dpi', override.dpi));
            config.dpi = temp.dpi;
            figureExportConfig(baseConfig);
        end
    elseif isnumeric(override) && isscalar(override)
        temp = figureExportConfig(override);
        config.dpi = temp.dpi;
        figureExportConfig(baseConfig);
    elseif ischar(override) || isstring(override) || iscellstr(override)
        temp = figureExportConfig(struct('formats', override));
        config.formats = temp.formats;
        figureExportConfig(baseConfig);
    else
        error('GIDEON:InvalidFigureExportOverride', ...
              'Invalid local figure-export override passed to saveFigure.');
    end
end

function exportSingleFormat(figHandle, outputFile, extension, dpi)
%EXPORTSINGLEFORMAT Export one figure using the requested file extension.

    extensionChar = char(extension);
    switch extensionChar
        case '.fig'
            savefig(figHandle, outputFile);
        case '.png'
            print(figHandle, outputFile, '-dpng', sprintf('-r%d', dpi));
        case {'.jpg', '.jpeg'}
            print(figHandle, outputFile, '-djpeg', sprintf('-r%d', dpi));
        case {'.tif', '.tiff'}
            print(figHandle, outputFile, '-dtiff', sprintf('-r%d', dpi));
        case '.svg'
            print(figHandle, outputFile, '-dsvg', '-vector');
        case '.pdf'
            print(figHandle, outputFile, '-dpdf', '-vector');
        case '.eps'
            print(figHandle, outputFile, '-depsc', '-vector');
        otherwise
            error('GIDEON:UnsupportedFigureFormat', ...
                  'Unsupported figure format: %s.', extensionChar);
    end
end
