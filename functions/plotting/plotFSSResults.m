function fig = plotFSSResults(t, results, FSS, saveFlag, rasterDPI)
%==========================================================================
% plotFSSResults: Generate standardized FSS diagnostic figures aligned with
%                 the original GIDEON plotting style.
%
% Inputs:
%   t        - Time vector                                               [s]
%   results  - FSS results structure containing:
%              .alphaDeg          - Measured alpha channel             [deg]
%              .betaDeg           - Measured beta channel              [deg]
%              .sunVectorTrue     - True Body-frame Sun vector            [-]
%              .sunVectorMeas     - FSS measured Body-frame Sun vector    [-]
%              .quality           - Measurement quality                   [-]
%              .valid             - Measurement validity                  [-]
%              .illumination      - Sun illumination fraction             [-]
%              .angularRateDegS   - Body-rate magnitude                [deg/s]
%              .angularErrorDeg   - FSS angular error                  [deg]
%   FSS      - FSS parameter structure
%   saveFlag - Optional logical; if true, save all figures. Default: false
%   rasterDPI   - Optional raster export resolution                           [dpi]
%
% Outputs:
%   fig      - Figure-handle array
%
% Plots generated:
%   1) Alpha/beta channels and optical availability
%   2) True vs measured Body-frame Sun-vector components
%   3) Angular error, quality, and body-rate constraint
%   4) Body-frame Sun-vector component error and error norm
%   5) Channel, angular-error, availability, and dynamic-margin summary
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
    fig = gobjects(5,1);

    if saveFlag
        saveDir = fullfile(gideonRoot(), 'figures', 'FSS');
        if ~exist(saveDir, 'dir'), mkdir(saveDir); end
        fprintf('\n--- Saving FSS figures ---\n');
    end

    vecErr = results.sunVectorMeas - results.sunVectorTrue;
    vecErrNorm = vecnorm(vecErr,2,1);
    alphaValid = results.alphaDeg(isfinite(results.alphaDeg));
    betaValid = results.betaDeg(isfinite(results.betaDeg));

    %% --------------------------------------------------------------------
    % 1. ANGULAR CHANNELS AND AVAILABILITY
    % ---------------------------------------------------------------------
    fig(1) = figure('Name','FSS - Angular Channels', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(3,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    plot(ax1, tMin, results.alphaDeg, 'r-', 'LineWidth', plotCfg.mainLineWidth);
    ylabel(ax1, '\alpha [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax1, 'FSS Cross-Axis Angle', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax1, 'FontSize', plotCfg.axisFontSize); grid(ax1,'on'); xlim(ax1,[tMin(1), tMin(end)]);

    ax2 = nexttile;
    plot(ax2, tMin, results.betaDeg, 'b-', 'LineWidth', plotCfg.mainLineWidth);
    ylabel(ax2, '\beta [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax2, 'FSS Along-Axis Angle', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax2, 'FontSize', plotCfg.axisFontSize); grid(ax2,'on'); xlim(ax2,[tMin(1), tMin(end)]);

    ax3 = nexttile;
    hold(ax3,'on');
    plot(ax3, tMin, results.illumination, 'k-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Illumination');
    plot(ax3, tMin, double(results.valid), 'b--', 'LineWidth', plotCfg.referenceLineWidth, 'DisplayName', 'Valid measurement');
    xlabel(ax3, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylabel(ax3, 'Metric [-]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax3, 'Optical Availability', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    ylim(ax3,[-0.05,1.05]);
    set(ax3, 'FontSize', plotCfg.axisFontSize); grid(ax3,'on'); xlim(ax3,[tMin(1), tMin(end)]);
    legend(ax3,'Location','northoutside','Orientation','horizontal','FontSize',plotCfg.legendFontSize);

    title(tl, 'FSS Angular Measurements and Availability', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(1), saveDir, 'fssFig1AnglesAvailability', rasterDPI); end

    %% --------------------------------------------------------------------
    % 2. TRUE VS MEASURED SUN VECTOR
    % ---------------------------------------------------------------------
    fig(2) = figure('Name','FSS - Sun Vector', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(3,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);
    axisLabels = {'x','y','z'};
    for i = 1:3
        ax = nexttile;
        hold(ax,'on');
        plot(ax, tMin, results.sunVectorTrue(i,:), 'k-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Truth');
        plot(ax, tMin, results.sunVectorMeas(i,:), 'b--', 'LineWidth', plotCfg.secondaryLineWidth, 'DisplayName', 'FSS');
        ylabel(ax, sprintf('s_%s [-]', axisLabels{i}), 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
        set(ax, 'FontSize', plotCfg.axisFontSize); grid(ax,'on'); xlim(ax,[tMin(1), tMin(end)]);
    end
    xlabel(tl, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(tl, 'Body-Frame Sun Vector: Truth vs. FSS', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    lgd = legend(nexttile(1), 'Orientation','horizontal', 'FontSize', plotCfg.legendFontSize);
    lgd.Layout.Tile = 'north';
    if saveFlag, saveFigure(fig(2), saveDir, 'fssFig2SunVector', rasterDPI); end

    %% --------------------------------------------------------------------
    % 3. ACCURACY, QUALITY, AND RATE LIMIT
    % ---------------------------------------------------------------------
    fig(3) = figure('Name','FSS - Accuracy and Quality', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(3,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    plot(ax1, tMin, results.angularErrorDeg, 'b-', 'LineWidth', plotCfg.secondaryLineWidth);
    ylabel(ax1, 'Error [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax1, 'FSS Sun-Vector Angular Error', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax1, 'FontSize', plotCfg.axisFontSize); grid(ax1,'on'); xlim(ax1,[tMin(1), tMin(end)]);

    ax2 = nexttile;
    plot(ax2, tMin, results.quality, 'k-', 'LineWidth', plotCfg.mainLineWidth);
    ylabel(ax2, 'Quality [-]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax2, 'FSS Measurement Quality', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    ylim(ax2,[-0.05,1.05]);
    set(ax2, 'FontSize', plotCfg.axisFontSize); grid(ax2,'on'); xlim(ax2,[tMin(1), tMin(end)]);

    ax3 = nexttile;
    hold(ax3,'on');
    plot(ax3, tMin, results.angularRateDegS, 'b-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Body rate');
    yline(ax3, FSS.maxAngularRateDegS, 'k--', 'LineWidth', plotCfg.referenceLineWidth, 'DisplayName', 'Rate limit');
    xlabel(ax3, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylabel(ax3, 'Rate [deg/s]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax3, 'Angular-Rate Constraint', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax3, 'FontSize', plotCfg.axisFontSize); grid(ax3,'on'); xlim(ax3,[tMin(1), tMin(end)]);
    legend(ax3, 'Location','northoutside','Orientation','horizontal','FontSize',plotCfg.legendFontSize);

    title(tl, 'FSS Accuracy and Dynamic Constraint', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(3), saveDir, 'fssFig3AccuracyQuality', rasterDPI); end

    %% --------------------------------------------------------------------
    % 4. VECTOR COMPONENT ERROR
    % ---------------------------------------------------------------------
    fig(4) = figure('Name','FSS - Sun Vector Error', 'Color', plotCfg.figureColor, ...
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
    if saveFlag, saveFigure(fig(4), saveDir, 'fssFig4SunVectorError', rasterDPI); end

    %% --------------------------------------------------------------------
    % 5. SUMMARY STATISTICS
    % ---------------------------------------------------------------------
    fig(5) = figure('Name','FSS - Summary', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', [120, 100, 1050, 720]);
    tl = tiledlayout(2,2,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    metrics = [mean(abs(alphaValid),'omitnan'), mean(abs(betaValid),'omitnan')];
    bar(ax1, metrics, 'FaceColor', [0.2, 0.45, 0.8]);
    set(ax1, 'XTick', 1:2, 'XTickLabel', {'|\alpha| mean','|\beta| mean'}, 'FontSize', plotCfg.axisFontSize);
    ylabel(ax1, 'Off-boresight angle [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax1, 'Mean Optical Angles', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    grid(ax1,'on');

    ax2 = nexttile;
    errStats = computeAngularErrorStats(results.angularErrorDeg);
    errMetrics = [errStats.meanDeg, errStats.rmsDeg, errStats.p95Deg];
    bar(ax2, errMetrics, 'FaceColor', [0.55, 0.35, 0.75]); hold(ax2,'on');
    angleStep = FSS.fovDeg/max(2^FSS.quantizationBits-1,1);
    qSigma = angleStep/sqrt(12);
    staticNominalRms = sqrt(FSS.accuracyCrossDeg^2 + FSS.accuracyAlongDeg^2 + 2*qSigma^2);
    yline(ax2, staticNominalRms, 'k--', 'Static nominal RMS', ...
          'LineWidth', plotCfg.referenceLineWidth, 'LabelHorizontalAlignment','left');
    set(ax2,'XTick',1:3,'XTickLabel',{'Mean','RMS','P95'},'FontSize',plotCfg.axisFontSize);
    ylabel(ax2, 'Angular error [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax2, 'Angular-Error Statistics', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    grid(ax2,'on');

    ax3 = nexttile;
    availability = [100*mean(results.valid), 100*mean(results.illumination>0), 100*mean(results.quality>0.5)];
    bar(ax3, availability, 'FaceColor', [0.15, 0.6, 0.4]);
    set(ax3, 'XTick', 1:3, 'XTickLabel', {'Valid','Illuminated','Q > 0.5'}, 'FontSize', plotCfg.axisFontSize);
    ylabel(ax3, 'Availability [%]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax3, 'Availability Summary', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    ylim(ax3,[0,100]); grid(ax3,'on');

    ax4 = nexttile;
    maxRateObserved = max(results.angularRateDegS,[],'omitnan');
    rateMetrics = [maxRateObserved, FSS.maxAngularRateDegS, FSS.maxAngularRateDegS-maxRateObserved];
    bar(ax4, rateMetrics, 'FaceColor', [0.85, 0.5, 0.2]);
    set(ax4,'XTick',1:3,'XTickLabel',{'Max observed','Limit','Margin'},'FontSize',plotCfg.axisFontSize);
    ylabel(ax4, 'Angular rate [deg/s]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax4, 'Dynamic Rate Margin', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    grid(ax4,'on');

    title(tl, 'FSS Summary Statistics', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(5), saveDir, 'fssFig5SummaryStatistics', rasterDPI); end
end
