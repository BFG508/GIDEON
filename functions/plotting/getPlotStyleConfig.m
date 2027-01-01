function plotCfg = getPlotStyleConfig(rasterDPI)
%==========================================================================
% getPlotStyleConfig: Return standardized figure-style settings used across
%                     GIDEON plotting functions.
%
% Inputs:
%   rasterDPI - Desired raster export resolution                              [dpi]
%               Optional; default = 300
%
% Outputs:
%   plotCfg - Structure containing standardized plotting configuration:
%       .rasterDPI              - Raster export resolution                 [dpi]
%       .figureColor            - Standard figure background color
%       .figurePosition         - Default figure position and size      [px]
%       .titleFontSize          - Main title font size
%       .subtitleFontSize       - Secondary title font size
%       .labelFontSize          - Axis-label font size
%       .axisFontSize           - Axis-tick font size
%       .legendFontSize         - Legend font size
%       .mainLineWidth          - Standard primary line width
%       .secondaryLineWidth     - Standard secondary line width
%       .referenceLineWidth     - Standard dashed/reference line width
%       .tileSpacing            - tiledlayout tile-spacing setting
%       .padding                - tiledlayout padding setting
%
% Notes:
%   This helper keeps new plotting functions visually aligned with the
%   original project figures and centralizes export-quality settings.
%==========================================================================

    if nargin < 1 || isempty(rasterDPI)
        rasterDPI = 300;
    end

    plotCfg.rasterDPI = rasterDPI;
    plotCfg.figureColor = 'w';
    plotCfg.figurePosition = [100, 100, 1000, 800];
    plotCfg.titleFontSize = 14;
    plotCfg.subtitleFontSize = 12;
    plotCfg.labelFontSize = 10;
    plotCfg.axisFontSize = 9;
    plotCfg.legendFontSize = 10;
    plotCfg.mainLineWidth = 1.2;
    plotCfg.secondaryLineWidth = 1.0;
    plotCfg.referenceLineWidth = 1.1;
    plotCfg.tileSpacing = 'compact';
    plotCfg.padding = 'compact';
end
