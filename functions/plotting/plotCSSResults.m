function fig = plotCSSResults(t, results, CSS, saveFlag, rasterDPI)
%==========================================================================
% plotCSSResults: Generate standardized CSS diagnostic figures using the
%                 same visual conventions as the original GIDEON outputs.
%
% Inputs:
%   t        - Time vector                                               [s]
%   results  - CSS results structure containing:
%              .currentsA        - Head photocurrents                   [A]
%              .validHeads        - Head validity mask                    [-]
%              .sunVectorTrue     - True Body-frame Sun vector            [-]
%              .sunVectorMeas     - CSS reconstructed Body Sun vector     [-]
%              .quality           - CSS solution quality                  [-]
%              .valid             - CSS solution validity                 [-]
%              .illumination      - Sun illumination fraction             [-]
%              .angularErrorDeg   - CSS angular error                   [deg]
%   CSS      - CSS parameter structure
%   saveFlag - Optional logical; if true, save all figures. Default: false
%   rasterDPI   - Optional raster export resolution                           [dpi]
%
% Outputs:
%   fig      - Figure-handle array
%
% Plots generated:
%   1) Per-head photocurrents and illumination fraction
%   2) True vs reconstructed Body-frame Sun-vector components
%   3) Angular error, valid-head count, quality, and availability
%   4) Body-frame Sun-vector component error and error norm
%   5) Head statistics, availability, and angular-error model summary
%==========================================================================

    if nargin < 4 || isempty(saveFlag)
        saveFlag = false;
    end
    if nargin < 5 || isempty(rasterDPI)
        rasterDPI = 300;
    end

    plotCfg = getPlotStyleConfig(rasterDPI);
    t = t(:).';
    tMin = t/60;
    nHeads = size(results.currentsA,1);
    fig = gobjects(5,1);

    if saveFlag
        saveDir = fullfile(gideonRoot(), 'figures', 'CSS');
        if ~exist(saveDir, 'dir'), mkdir(saveDir); end
        fprintf('\n--- Saving CSS figures ---\n');
    end

    headNames = string(arrayfun(@(h) h.common.name, CSS.heads, 'UniformOutput', false));
    vecErr = results.sunVectorMeas - results.sunVectorTrue;
    vecErrNorm = vecnorm(vecErr,2,1);
    dutyCycle = 100*mean(results.validHeads, 2, 'omitnan');
    meanCurrentmA = 1e3*mean(results.currentsA, 2, 'omitnan');

    %% --------------------------------------------------------------------
    % 1. HEAD PHOTOCURRENTS AND ILLUMINATION
    % ---------------------------------------------------------------------
    fig(1) = figure('Name','CSS - Head Photocurrents', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(2,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    plot(ax1, tMin, 1e3*results.currentsA, 'LineWidth', plotCfg.secondaryLineWidth);
    ylabel(ax1, 'Current [mA]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax1, 'CSS Head Photocurrents', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax1, 'FontSize', plotCfg.axisFontSize); grid(ax1,'on'); xlim(ax1,[tMin(1), tMin(end)]);

    ax2 = nexttile;
    plot(ax2, tMin, results.illumination, 'k-', 'LineWidth', plotCfg.mainLineWidth);
    xlabel(ax2, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylabel(ax2, 'Illumination [-]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax2, 'Solar Illumination Fraction', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    ylim(ax2, [-0.05, 1.05]);
    set(ax2, 'FontSize', plotCfg.axisFontSize); grid(ax2,'on'); xlim(ax2,[tMin(1), tMin(end)]);

    title(tl, 'CSS Photodiode Response', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    lgd = legend(ax1, headNames, 'Orientation','horizontal', 'FontSize', plotCfg.legendFontSize);
    lgd.Layout.Tile = 'north';
    if saveFlag, saveFigure(fig(1), saveDir, 'cssFig1HeadCurrents', rasterDPI); end

    %% --------------------------------------------------------------------
    % 2. TRUE VS RECONSTRUCTED SUN VECTOR
    % ---------------------------------------------------------------------
    fig(2) = figure('Name','CSS - Sun Vector', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(3,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);
    axisLabels = {'x','y','z'};
    for i = 1:3
        ax = nexttile;
        hold(ax,'on');
        plot(ax, tMin, results.sunVectorTrue(i,:), 'k-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Truth');
        plot(ax, tMin, results.sunVectorMeas(i,:), 'b--', 'LineWidth', plotCfg.secondaryLineWidth, 'DisplayName', 'CSS');
        ylabel(ax, sprintf('s_%s [-]', axisLabels{i}), 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
        set(ax, 'FontSize', plotCfg.axisFontSize); grid(ax,'on'); xlim(ax,[tMin(1), tMin(end)]);
    end
    xlabel(tl, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(tl, 'Body-Frame Sun Vector: Truth vs. CSS Reconstruction', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    lgd = legend(nexttile(1), 'Orientation','horizontal', 'FontSize', plotCfg.legendFontSize);
    lgd.Layout.Tile = 'north';
    if saveFlag, saveFigure(fig(2), saveDir, 'cssFig2SunVector', rasterDPI); end

    %% --------------------------------------------------------------------
    % 3. ANGULAR ERROR, AVAILABILITY, AND QUALITY
    % ---------------------------------------------------------------------
    fig(3) = figure('Name','CSS - Accuracy and Availability', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(3,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    plot(ax1, tMin, results.angularErrorDeg, 'b-', 'LineWidth', plotCfg.secondaryLineWidth);
    ylabel(ax1, 'Error [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax1, 'CSS Sun-Vector Angular Error', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax1, 'FontSize', plotCfg.axisFontSize); grid(ax1,'on'); xlim(ax1,[tMin(1), tMin(end)]);

    ax2 = nexttile;
    plot(ax2, tMin, sum(results.validHeads,1), 'k-', 'LineWidth', plotCfg.mainLineWidth);
    ylabel(ax2, 'Valid heads [-]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax2, 'Available CSS Heads', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    ylim(ax2, [-0.2, nHeads+0.2]);
    set(ax2, 'FontSize', plotCfg.axisFontSize); grid(ax2,'on'); xlim(ax2,[tMin(1), tMin(end)]);

    ax3 = nexttile;
    hold(ax3,'on');
    plot(ax3, tMin, results.quality, 'b-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Quality');
    plot(ax3, tMin, double(results.valid), 'k--', 'LineWidth', plotCfg.referenceLineWidth, 'DisplayName', 'Valid solution');
    xlabel(ax3, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylabel(ax3, 'Metric [-]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax3, 'Measurement Quality and Availability', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    ylim(ax3, [-0.05,1.05]);
    set(ax3, 'FontSize', plotCfg.axisFontSize); grid(ax3,'on'); xlim(ax3,[tMin(1), tMin(end)]);
    legend(ax3, 'Location','northoutside','Orientation','horizontal','FontSize',plotCfg.legendFontSize);

    title(tl, 'CSS Accuracy and Solution Availability', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(3), saveDir, 'cssFig3AccuracyQuality', rasterDPI); end

    %% --------------------------------------------------------------------
    % 4. VECTOR COMPONENT ERROR
    % ---------------------------------------------------------------------
    fig(4) = figure('Name','CSS - Sun Vector Error', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(4,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);
    for i = 1:3
        ax = nexttile;
        plot(ax, tMin, vecErr(i,:), 'b-', 'LineWidth', plotCfg.secondaryLineWidth);
        ylabel(ax, ['\Delta s_' axisLabels{i} ' [-]'], 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
        set(ax, 'FontSize', plotCfg.axisFontSize); grid(ax,'on'); xlim(ax,[tMin(1), tMin(end)]);
    end
    ax4 = nexttile;
    plot(ax4, tMin, vecErrNorm, 'k-', 'LineWidth', plotCfg.mainLineWidth);
    xlabel(ax4, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylabel(ax4, '||\Delta s|| [-]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    set(ax4, 'FontSize', plotCfg.axisFontSize); grid(ax4,'on'); xlim(ax4,[tMin(1), tMin(end)]);
    title(tl, 'Body-Frame Sun Vector Error', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(4), saveDir, 'cssFig4SunVectorError', rasterDPI); end

    %% --------------------------------------------------------------------
    % 5. SENSOR SUMMARY STATISTICS
    % ---------------------------------------------------------------------
    fig(5) = figure('Name','CSS - Summary', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', [120, 100, 1050, 720]);
    tl = tiledlayout(2,2,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    bar(ax1, dutyCycle, 'FaceColor', [0.2, 0.45, 0.8]);
    ylabel(ax1, 'Duty cycle [%]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax1, 'Valid-Measurement Duty Cycle', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax1, 'XTick', 1:nHeads, 'XTickLabel', headNames, 'FontSize', plotCfg.axisFontSize);
    xtickangle(ax1, 20); grid(ax1,'on'); ylim(ax1,[0,100]);

    ax2 = nexttile;
    bar(ax2, meanCurrentmA, 'FaceColor', [0.15, 0.6, 0.4]);
    ylabel(ax2, 'Mean current [mA]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax2, 'Average Photocurrent by Head', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax2, 'XTick', 1:nHeads, 'XTickLabel', headNames, 'FontSize', plotCfg.axisFontSize);
    xtickangle(ax2, 20); grid(ax2,'on');

    ax3 = nexttile;
    errStats = computeAngularErrorStats(results.angularErrorDeg);
    errMetrics = [errStats.meanDeg, errStats.rmsDeg, errStats.p95Deg];
    bar(ax3, errMetrics, 'FaceColor', [0.55, 0.35, 0.75]); hold(ax3,'on');
    configuredFloorRms = sqrt(2)*CSS.reconstruction.baseAccuracyDeg;
    yline(ax3, configuredFloorRms, 'k--', 'Configured floor RMS', ...
          'LineWidth', plotCfg.referenceLineWidth, 'LabelHorizontalAlignment','left');
    set(ax3, 'XTick',1:3,'XTickLabel',{'Mean','RMS','P95'},'FontSize',plotCfg.axisFontSize);
    ylabel(ax3, 'Angular error [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax3, 'Angular-Error Statistics', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    grid(ax3,'on');

    ax4 = nexttile;
    availability = [100*mean(results.valid), 100*mean(results.quality>0.5), 100*mean(results.illumination>1e-4)];
    bar(ax4, availability, 'FaceColor', [0.85, 0.5, 0.2]);
    set(ax4,'XTick',1:3,'XTickLabel',{'Valid','Q > 0.5','Illuminated'},'FontSize',plotCfg.axisFontSize);
    ylabel(ax4, 'Availability [%]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax4, 'Solution Availability', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    ylim(ax4,[0,100]); grid(ax4,'on');

    title(tl, 'CSS Summary Statistics', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(5), saveDir, 'cssFig5HeadSummary', rasterDPI); end
end
