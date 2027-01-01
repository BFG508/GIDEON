function config = figureExportConfig(newConfig)
%==========================================================================
% figureExportConfig: Get or set the active global figure-export settings.
%
% Inputs:
%   newConfig - Optional plotting/export structure. Supported fields:
%       .formats - String/cell array of requested file extensions
%                  Example: [".fig", ".png", ".jpg", ".svg"]
%       .dpi     - Raster export resolution                              [dpi]
%       .visible - Whether MATLAB figure windows are shown               [logical]
%
% Outputs:
%   config    - Active normalized figure-export configuration containing:
%       .formats - Normalized lowercase extension string array
%       .dpi     - Positive scalar raster export resolution              [dpi]
%       .visible - Normalized logical visibility flag
%
% Method:
%   The configuration is stored persistently so every plotting routine that
%   calls saveFigure uses the same export settings without requiring changes
%   to legacy plotting-function signatures.
%
% Notes:
%   Supported extensions are .fig, .png, .jpg, .jpeg, .svg, .pdf, .eps,
%   .tif, and .tiff. Raster DPI applies to .png, .jpg/.jpeg, and .tif/.tiff.
%==========================================================================

    persistent activeConfig

    if isempty(activeConfig)
        activeConfig.formats = ".png";
        activeConfig.dpi = 300;
        activeConfig.visible = false;
    end

    if nargin >= 1 && ~isempty(newConfig)
        activeConfig = normalizeFigureExportConfig(newConfig, activeConfig);
    end

    config = activeConfig;
end

function config = normalizeFigureExportConfig(inputConfig, baseConfig)
%NORMALIZEFIGUREEXPORTCONFIG Validate and normalize figure-export settings.

    config = baseConfig;

    if isstruct(inputConfig)
        if isfield(inputConfig, 'formats') && ~isempty(inputConfig.formats)
            config.formats = normalizeFormats(inputConfig.formats);
        end

        if isfield(inputConfig, 'dpi') && ~isempty(inputConfig.dpi)
            config.dpi = validateDPI(inputConfig.dpi);
        end

        if isfield(inputConfig, 'visible') && ~isempty(inputConfig.visible)
            config.visible = validateVisibility(inputConfig.visible);
        end
    elseif isnumeric(inputConfig) && isscalar(inputConfig)
        config.dpi = validateDPI(inputConfig);
    elseif ischar(inputConfig) || isstring(inputConfig) || iscellstr(inputConfig)
        config.formats = normalizeFormats(inputConfig);
    else
        error('GIDEON:InvalidFigureExportConfig', ...
              ['Figure export configuration must be a struct, a scalar DPI, ', ...
               'or a char/string/cell array of file extensions.']);
    end
end

function visible = validateVisibility(value)
%VALIDATEVISIBILITY Normalize a scalar logical/numeric visibility flag.

    if islogical(value) && isscalar(value)
        visible = value;
    elseif isnumeric(value) && isscalar(value) && isfinite(value) && ismember(value,[0 1])
        visible = logical(value);
    else
        error('GIDEON:InvalidFigureVisibility', ...
              'Figure visibility must be a scalar logical or 0/1 value.');
    end
end

function formats = normalizeFormats(rawFormats)
%NORMALIZEFORMATS Convert extension inputs to a validated string array.

    if ischar(rawFormats)
        formats = string({rawFormats});
    elseif iscell(rawFormats)
        formats = string(rawFormats);
    else
        formats = string(rawFormats);
    end

    formats = formats(:).';
    formats = lower(strtrim(formats));
    formats = formats(formats ~= "");

    if isempty(formats)
        error('GIDEON:EmptyFigureFormats', ...
              'At least one figure export format must be configured.');
    end

    for k = 1:numel(formats)
        if ~startsWith(formats(k), ".")
            formats(k) = "." + formats(k);
        end
    end

    formats = unique(formats, 'stable');
    supported = [".fig", ".png", ".jpg", ".jpeg", ".svg", ...
                 ".pdf", ".eps", ".tif", ".tiff"];

    unsupported = formats(~ismember(formats, supported));
    if ~isempty(unsupported)
        error('GIDEON:UnsupportedFigureFormat', ...
              'Unsupported figure format(s): %s. Supported formats: %s.', ...
              char(strjoin(unsupported, ', ')), char(strjoin(supported, ', ')));
    end
end

function dpi = validateDPI(value)
%VALIDATEDPI Validate a positive finite raster-resolution value.

    if ~(isnumeric(value) && isscalar(value) && isfinite(value) && value > 0)
        error('GIDEON:InvalidFigureDPI', ...
              'Figure raster DPI must be a positive finite scalar.');
    end
    dpi = round(double(value));
end
