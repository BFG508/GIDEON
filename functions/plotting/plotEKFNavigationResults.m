function plotEKFNavigationResults(t,truth,rEst,vEst,biasEst,rGMEst,vGMEst, ...
                            PDiagHist,NEES,imuMeas,gnssMeas,qAttEst,saveFlag)
%==========================================================================
% plotEKFNavigationResults - Generate 18-state navigation-EKF validation plots.
%
% Inputs:
%   t         - Simulation time vector                                      [s]
%   truth     - Centralized truth structure
%   rEst      - Estimated center-of-mass position history                   [3xN]
%   vEst      - Estimated center-of-mass velocity history                   [3xN]
%   biasEst   - Estimated calibrated accelerometer-bias history             [3xN]
%   rGMEst    - Estimated GNSS correlated position-error history            [3xN]
%   vGMEst    - Estimated GNSS correlated velocity-error history            [3xN]
%   PDiagHist - Stored covariance diagonal history                         [18xN]
%   NEES      - Full 18-state navigation NEES history                       [1xN]
%   imuMeas   - IMU measurement/truth-error structure
%   gnssMeas  - GNSS measurement structure including Gauss-Markov truth
%   qAttEst   - Estimated attitude history used by the navigation filter    [4xN]
%   saveFlag  - Save generated figures when true
%
% Outputs:
%   None. Figures are displayed and optionally written to figures/EKF/Navigation.
%
% Method:
%   Produces position, velocity, accelerometer-bias, correlated-GNSS-error,
%   covariance, full-state NEES, and WGS84 ground-track diagnostics.
%==========================================================================

%plotEKFNavigationResults Full 18-state navigation-EKF validation diagnostics.
% The bias error uses static+dynamic calibrated truth, GM estimates are
% compared with their simulated truth, and NEES contains all 18 states.

    if nargin < 13, saveFlag=false; end
    root=gideonRoot();
    figDir=fullfile(root,'figures','EKF','Navigation');
    if saveFlag && ~exist(figDir,'dir'), mkdir(figDir); end
    th=t/3600;
    rErr=rEst-truth.rECI;
    vErr=vEst-truth.vECI;
    bErr=biasEst-imuMeas.accel.biasTotalCalibrated;
    sig=sqrt(max(PDiagHist,0));
    axesNames={'X','Y','Z'};

    f=figure('Name','Navigation position error','Color','w');
    for i=1:3
        subplot(3,1,i); hold on; grid on;
        plot(th,rErr(i,:),'LineWidth',1); plot(th,3*sig(i,:),'--'); plot(th,-3*sig(i,:),'--');
        ylabel([axesNames{i} ' [m]']); if i==1,title('CG position error with 3\sigma bounds');end
        if i==3,xlabel('Time [h]');end
    end
    if saveFlag,saveFigure(f,figDir,'pvekfFig1PositionError');end

    f=figure('Name','Navigation velocity error','Color','w');
    for i=1:3
        subplot(3,1,i); hold on; grid on;
        plot(th,vErr(i,:),'LineWidth',1); plot(th,3*sig(3+i,:),'--'); plot(th,-3*sig(3+i,:),'--');
        ylabel([axesNames{i} ' [m/s]']); if i==1,title('CG velocity error with 3\sigma bounds');end
        if i==3,xlabel('Time [h]');end
    end
    if saveFlag,saveFigure(f,figDir,'pvekfFig2VelocityError');end

    g0=gideonConstants().g0MS2;
    bErrUg=bErr/(g0*1e-6);
    sigBUg=sqrt(max(PDiagHist(7:9,:)+PDiagHist(10:12,:),0))/(g0*1e-6);
    f=figure('Name','Accelerometer bias error','Color','w');
    for i=1:3
        subplot(3,1,i); hold on; grid on;
        plot(th,bErrUg(i,:),'LineWidth',1); plot(th,3*sigBUg(i,:),'--'); plot(th,-3*sigBUg(i,:),'--');
        ylabel([axesNames{i} ' [\mug]']); if i==1,title('Total calibrated accelerometer-bias error');end
        if i==3,xlabel('Time [h]');end
    end
    if saveFlag,saveFigure(f,figDir,'pvekfFig3AccelBiasError');end

    f=figure('Name','Navigation uncertainty','Color','w');
    subplot(3,1,1); semilogy(th,max(sig(1:3,:)',eps),'LineWidth',1);grid on;ylabel('\sigma_r [m]');legend(axesNames);
    title('PV-EKF covariance evolution');
    subplot(3,1,2); semilogy(th,max(sig(4:6,:)',eps),'LineWidth',1);grid on;ylabel('\sigma_v [m/s]');legend(axesNames);
    subplot(3,1,3); semilogy(th,max(sigBUg',eps),'LineWidth',1);grid on;ylabel('\sigma_b [\mug]');xlabel('Time [h]');legend(axesNames);
    if saveFlag,saveFigure(f,figDir,'pvekfFig4UncertaintyEvolution');end

    dof=18;
    low=2*gammaincinv(0.025,dof/2); high=2*gammaincinv(0.975,dof/2);
    win=max(1,round(60/mean(diff(t)))); smoothNEES=movmean(NEES,win,'omitnan');
    f=figure('Name','Full navigation NEES','Color','w');hold on;grid on;
    plot(th,NEES,'LineWidth',0.25);plot(th,smoothNEES,'LineWidth',1.4);
    yline(dof,'--','Expected');yline(low,':','95% lower');yline(high,':','95% upper');
    xlabel('Time [h]');ylabel('NEES');title('Full 18-state NEES — single-run diagnostic');
    legend('Instantaneous','60 s moving mean','Expected','95% lower','95% upper','Location','best');
    if saveFlag,saveFigure(f,figDir,'pvekfFig5NeesConsistency');end

    % Correct ECI -> ECEF -> geodetic ground track (not ECI longitude).
    [latTrue,lonTrue,~]=eci2llaHistory(truth.rECI,t,truth.epoch);
    [latEst,lonEst,~]=eci2llaHistory(rEst,t,truth.epoch);
    f=figure('Name','Orbit and ground track','Color','w');
    subplot(1,2,1);plot3(truth.rECI(1,:)/1e3,truth.rECI(2,:)/1e3,truth.rECI(3,:)/1e3,'LineWidth',1);hold on;
    plot3(rEst(1,:)/1e3,rEst(2,:)/1e3,rEst(3,:)/1e3,'--','LineWidth',1);axis equal;grid on;
    xlabel('X ECI [km]');ylabel('Y ECI [km]');zlabel('Z ECI [km]');legend('Truth','Estimate');title('ECI orbit');
    subplot(1,2,2);plot(lonTrue,latTrue,'LineWidth',1);hold on;plot(lonEst,latEst,'--','LineWidth',1);grid on;
    xlim([-180 180]);ylim([-90 90]);xlabel('Longitude [deg]');ylabel('Latitude [deg]');legend('Truth','Estimate');title('Earth-fixed ground track');
    if saveFlag,saveFigure(f,figDir,'pvekfFig6Orbit');end

    % Summary also reports the actual loose-coupled attitude input error.
    attErr=zeros(3,numel(t));
    for k=1:numel(t),attErr(:,k)=attitudeErrorVector(qAttEst(:,k),truth.qTrue(:,k));end
    rms=[sqrt(mean(rErr.^2,2));sqrt(mean(vErr.^2,2));sqrt(mean(bErrUg.^2,2)); ...
         rad2deg(sqrt(mean(attErr.^2,2)))*3600];
    f=figure('Name','Navigation error statistics','Color','w');
    subplot(2,2,1);bar(rms(1:3));grid on;set(gca,'XTickLabel',axesNames);ylabel('m');title('Position RMS');
    subplot(2,2,2);bar(rms(4:6));grid on;set(gca,'XTickLabel',axesNames);ylabel('m/s');title('Velocity RMS');
    subplot(2,2,3);bar(rms(7:9));grid on;set(gca,'XTickLabel',axesNames);ylabel('\mug');title('Bias RMS');
    subplot(2,2,4);bar(rms(10:12));grid on;set(gca,'XTickLabel',axesNames);ylabel('arcsec');title('Attitude-input RMS');
    if saveFlag,saveFigure(f,figDir,'pvekfFig7ErrorStatistics');end

    f=figure('Name','GNSS Gauss-Markov states','Color','w');
    subplot(2,1,1);hold on;grid on;
    plot(th,gnssMeas.posBiasDyn','LineWidth',1);plot(th,rGMEst','--','LineWidth',1);
    ylabel('Position GM [m]');title('GNSS correlated-error states: truth (solid) vs estimate (dashed)');
    subplot(2,1,2);hold on;grid on;
    plot(th,gnssMeas.velBiasDyn','LineWidth',1);plot(th,vGMEst','--','LineWidth',1);
    ylabel('Velocity GM [m/s]');xlabel('Time [h]');
    if saveFlag,saveFigure(f,figDir,'pvekfFig8GmEstimates');end

    fprintf('\n--- PV-EKF validation summary ---\n');
    fprintf('Full-state mean NEES: %.3f (expected %.1f for 18 DOF)\n',mean(NEES,'omitnan'),dof);
    validNEES=isfinite(NEES);
    fprintf('Instantaneous NEES inside nominal 95%% interval: %.1f%%\n', ...
        100*mean(NEES(validNEES)>=low & NEES(validNEES)<=high));
    fprintf('Formal consistency claims require Monte Carlo ANEES/ANIS; this plot is a single-run diagnostic.\n');
end
