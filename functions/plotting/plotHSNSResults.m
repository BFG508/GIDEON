function fig = plotHSNSResults(t, results, Horizon, saveFlag, rasterDPI)
%==========================================================================
% plotHSNSResults: Generate standardized Earth/Horizon Sensor diagnostic
%                  figures consistent with the original GIDEON style.
%
% Inputs:
%   t        - Time vector                                               [s]
%   results  - HSNS results structure containing:
%              .nadirVectorTrue    - True Body-frame nadir vector          [-]
%              .nadirVectorMeas    - Measured Body-frame nadir vector      [-]
%              .quality            - Measurement quality                   [-]
%              .valid              - Measurement validity                  [-]
%              .altitudeKm         - Orbital altitude                    [km]
%              .sunSepDeg          - Sun angular separation              [deg]
%              .moonSepDeg         - Moon angular separation             [deg]
%              .angularErrorDeg    - HSNS angular error                  [deg]
%   Horizon  - Horizon-sensor parameter structure
%   saveFlag - Optional logical; if true, save all figures. Default: false
%   rasterDPI   - Optional raster export resolution                           [dpi]
%
% Outputs:
%   fig      - Figure-handle array
%
% Plots generated:
%   1) True vs measured Body-frame nadir-vector components
%   2) Angular error, quality/availability, and altitude
%   3) Sun/Moon intrusion geometry relative to exclusion limits
%   4) Body-frame nadir-vector component error and error norm
%   5) Dimensionally separated availability, error, margins, and altitude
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
        saveDir = fullfile(gideonRoot(), 'figures', 'HSNS');
        if ~exist(saveDir, 'dir'), mkdir(saveDir); end
        fprintf('\n--- Saving HSNS figures ---\n');
    end

    vecErr = results.nadirVectorMeas - results.nadirVectorTrue;
    vecErrNorm = vecnorm(vecErr,2,1);
    sunMargin = results.sunSepDeg - Horizon.sunExclusionDeg;
    moonMargin = results.moonSepDeg - Horizon.moonExclusionDeg;

    %% --------------------------------------------------------------------
    % 1. TRUE VS MEASURED NADIR VECTOR
    % ---------------------------------------------------------------------
    fig(1) = figure('Name','HSNS - Nadir Vector', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(3,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);
    axisLabels = {'x','y','z'};
    for i = 1:3
        ax = nexttile;
        hold(ax,'on');
        plot(ax, tMin, results.nadirVectorTrue(i,:), 'k-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Truth');
        plot(ax, tMin, results.nadirVectorMeas(i,:), 'b--', 'LineWidth', plotCfg.secondaryLineWidth, 'DisplayName', 'HSNS');
        ylabel(ax, sprintf('n_%s [-]', axisLabels{i}), 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
        set(ax, 'FontSize', plotCfg.axisFontSize); grid(ax,'on'); xlim(ax,[tMin(1), tMin(end)]);
    end
    xlabel(tl, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(tl, 'Body-Frame Nadir Vector: Truth vs. HSNS', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    lgd = legend(nexttile(1), 'Orientation','horizontal', 'FontSize', plotCfg.legendFontSize);
    lgd.Layout.Tile = 'north';
    if saveFlag, saveFigure(fig(1), saveDir, 'hsnsFig1NadirVector', rasterDPI); end

    %% --------------------------------------------------------------------
    % 2. ACCURACY, QUALITY, AND ALTITUDE
    % ---------------------------------------------------------------------
    fig(2) = figure('Name','HSNS - Accuracy and Quality', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(3,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    plot(ax1, tMin, results.angularErrorDeg, 'b-', 'LineWidth', plotCfg.secondaryLineWidth);
    ylabel(ax1, 'Error [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax1, 'HSNS Nadir-Vector Angular Error', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax1, 'FontSize', plotCfg.axisFontSize); grid(ax1,'on'); xlim(ax1,[tMin(1), tMin(end)]);

    ax2 = nexttile;
    hold(ax2,'on');
    plot(ax2, tMin, results.quality, 'b-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Quality');
    plot(ax2, tMin, double(results.valid), 'k--', 'LineWidth', plotCfg.referenceLineWidth, 'DisplayName', 'Valid measurement');
    ylabel(ax2, 'Metric [-]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax2, 'Measurement Quality and Availability', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    ylim(ax2,[-0.05,1.05]);
    set(ax2, 'FontSize', plotCfg.axisFontSize); grid(ax2,'on'); xlim(ax2,[tMin(1), tMin(end)]);
    legend(ax2,'Location','northoutside','Orientation','horizontal','FontSize',plotCfg.legendFontSize);

    ax3 = nexttile;
    plot(ax3, tMin, results.altitudeKm, 'k-', 'LineWidth', plotCfg.mainLineWidth);
    xlabel(ax3, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylabel(ax3, 'Altitude [km]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax3, 'Orbital Altitude', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax3, 'FontSize', plotCfg.axisFontSize); grid(ax3,'on'); xlim(ax3,[tMin(1), tMin(end)]);

    title(tl, 'HSNS Accuracy, Availability, and Geometry', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(2), saveDir, 'hsnsFig2AccuracyQuality', rasterDPI); end

    %% --------------------------------------------------------------------
    % 3. BRIGHT-BODY INTRUSION GEOMETRY
    % ---------------------------------------------------------------------
    fig(3) = figure('Name','HSNS - Bright-Body Geometry', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', [150, 150, 950, 650]);
    tl = tiledlayout(2,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    hold(ax1,'on');
    plot(ax1, tMin, results.sunSepDeg, 'r-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Sun separation');
    yline(ax1, Horizon.sunExclusionDeg, 'r--', 'LineWidth', plotCfg.referenceLineWidth, 'DisplayName', 'Sun exclusion');
    ylabel(ax1, 'Angle [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax1, 'Sun Intrusion Geometry', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax1, 'FontSize', plotCfg.axisFontSize); grid(ax1,'on'); xlim(ax1,[tMin(1), tMin(end)]);

    ax2 = nexttile;
    hold(ax2,'on');
    plot(ax2, tMin, results.moonSepDeg, 'b-', 'LineWidth', plotCfg.mainLineWidth, 'DisplayName', 'Moon separation');
    yline(ax2, Horizon.moonExclusionDeg, 'b--', 'LineWidth', plotCfg.referenceLineWidth, 'DisplayName', 'Moon exclusion');
    xlabel(ax2, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylabel(ax2, 'Angle [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    title(ax2, 'Moon Intrusion Geometry', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');
    set(ax2, 'FontSize', plotCfg.axisFontSize); grid(ax2,'on'); xlim(ax2,[tMin(1), tMin(end)]);

    title(tl, 'HSNS Bright-Body Intrusion Geometry', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    lgd = legend(ax1, 'Orientation','horizontal', 'FontSize', plotCfg.legendFontSize);
    lgd.Layout.Tile = 'north';
    if saveFlag, saveFigure(fig(3), saveDir, 'hsnsFig3IntrusionGeometry', rasterDPI); end

    %% --------------------------------------------------------------------
    % 4. NADIR VECTOR ERROR
    % ---------------------------------------------------------------------
    fig(4) = figure('Name','HSNS - Nadir Vector Error', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', plotCfg.figurePosition);
    tl = tiledlayout(4,1,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);
    for i = 1:3
        ax = nexttile;
        plot(ax, tMin, vecErr(i,:), 'b-', 'LineWidth', plotCfg.secondaryLineWidth);
        ylabel(ax, ['\Delta n_' axisLabels{i} ' [-]'], 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
        set(ax, 'FontSize', plotCfg.axisFontSize); grid(ax,'on'); xlim(ax,[tMin(1), tMin(end)]);
    end
    ax4 = nexttile;
    plot(ax4, tMin, vecErrNorm, 'k-', 'LineWidth', plotCfg.mainLineWidth);
    xlabel(ax4, 'Time [min]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylabel(ax4, '||\Delta n|| [-]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    set(ax4, 'FontSize', plotCfg.axisFontSize); grid(ax4,'on'); xlim(ax4,[tMin(1), tMin(end)]);
    title(tl, 'Body-Frame Nadir Vector Error', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(4), saveDir, 'hsnsFig4NadirVectorError', rasterDPI); end

    %% --------------------------------------------------------------------
    % 5. SUMMARY METRICS -- KEEP PHYSICAL UNITS ON SEPARATE AXES
    % ---------------------------------------------------------------------
    fig(5) = figure('Name','HSNS - Summary', 'Color', plotCfg.figureColor, ...
                    'NumberTitle', 'off', 'Position', [120, 100, 1050, 720]);
    tl = tiledlayout(2,2,'TileSpacing',plotCfg.tileSpacing,'Padding',plotCfg.padding);

    ax1 = nexttile;
    availability = [100*mean(results.valid), 100*mean(results.quality>0.5)];
    bar(ax1, availability, 'FaceColor', [0.2, 0.45, 0.8]);
    set(ax1, 'XTick', 1:2, 'XTickLabel', {'Valid','Q > 0.5'}, 'FontSize', plotCfg.axisFontSize);
    ylabel(ax1, 'Availability [%]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    ylim(ax1,[0,100]); grid(ax1,'on');
    title(ax1, 'Measurement Availability', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');

    ax2 = nexttile;
    errStats = computeAngularErrorStats(results.angularErrorDeg);
    errMetrics = [errStats.meanDeg, errStats.rmsDeg, errStats.p95Deg];
    bar(ax2, errMetrics, 'FaceColor', [0.55, 0.35, 0.75]); hold(ax2,'on');
    altM = 1e3*results.altitudeKm;
    altitudeFactor = 1 + Horizon.altitudeNoiseSensitivity* ...
        abs(altM-Horizon.referenceAltitudeM)/max(Horizon.referenceAltitudeM,eps);
    sigmaEff = Horizon.accuracyDeg*altitudeFactor;
    modelRms = sqrt(mean(2*sigmaEff.^2,'omitnan'));
    yline(ax2, modelRms, 'k--', 'Altitude-model RMS', ...
          'LineWidth', plotCfg.referenceLineWidth, 'LabelHorizontalAlignment','left');
    set(ax2,'XTick',1:3,'XTickLabel',{'Mean','RMS','P95'},'FontSize',plotCfg.axisFontSize);
    ylabel(ax2, 'Angular error [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    grid(ax2,'on');
    title(ax2, 'Angular-Error Statistics', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');

    ax3 = nexttile;
    margins = [min(sunMargin,[],'omitnan'), min(moonMargin,[],'omitnan')];
    bar(ax3, margins, 'FaceColor', [0.15, 0.6, 0.4]);
    set(ax3, 'XTick', 1:2, 'XTickLabel', {'Min Sun margin','Min Moon margin'}, 'FontSize', plotCfg.axisFontSize);
    ylabel(ax3, 'Exclusion margin [deg]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    grid(ax3,'on');
    title(ax3, 'Bright-Body Exclusion Margins', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');

    ax4 = nexttile;
    altitudeStats = [min(results.altitudeKm,[],'omitnan'), mean(results.altitudeKm,'omitnan'), max(results.altitudeKm,[],'omitnan')];
    bar(ax4, altitudeStats, 'FaceColor', [0.85, 0.5, 0.2]);
    set(ax4,'XTick',1:3,'XTickLabel',{'Min','Mean','Max'},'FontSize',plotCfg.axisFontSize);
    ylabel(ax4, 'Altitude [km]', 'FontSize', plotCfg.labelFontSize, 'FontWeight', 'bold');
    grid(ax4,'on');
    title(ax4, 'Orbital Altitude Statistics', 'FontSize', plotCfg.subtitleFontSize, 'FontWeight', 'bold');

    title(tl, 'HSNS Summary Statistics', 'FontSize', plotCfg.titleFontSize, 'FontWeight', 'bold');
    if saveFlag, saveFigure(fig(5), saveDir, 'hsnsFig5SummaryStatistics', rasterDPI); end
end
