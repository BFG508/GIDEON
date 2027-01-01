function plotEKFAttitudeResults(t, truth, qEst, biasEst, PDiagHist, NEES, imuMeas, saveFlag)
%==========================================================================
% plotEKFAttitudeResults - Generate attitude-MEKF validation and consistency plots.
%
% Inputs:
%   t         - Simulation time vector                                      [s]
%   truth     - Centralized truth structure from generateGroundTruth.m
%   qEst      - Estimated ECI-to-Body quaternion history                    [4xN]
%   biasEst   - Estimated calibrated gyroscope-bias history                 [3xN]
%   PDiagHist - Stored covariance diagonal history                         [12xN]
%   NEES      - 9-state attitude/gyro core NEES history                              [1xN]
%   imuMeas   - IMU measurement/truth-error structure
%   saveFlag  - Save generated figures when true
%
% Outputs:
%   None. Figures are displayed and optionally written to figures/EKF/Attitude.
%
% Method:
%   Plots the right-multiplicative attitude-error rotation vector, total
%   calibrated gyroscope-bias error, covariance evolution, and full-state
%   NEES consistency statistics using the matching state ordering.
%==========================================================================

    if nargin < 8, saveFlag = false; end
    root = gideonRoot();
    figDir = fullfile(root,'figures','EKF','Attitude');
    if saveFlag && ~exist(figDir,'dir'), mkdir(figDir); end
    th = t/3600;
    N = numel(t);

    attErr = zeros(3,N);
    for k=1:N
        attErr(:,k)=attitudeErrorVector(qEst(:,k),truth.qTrue(:,k));
    end
    attErrArcsec = rad2deg(attErr)*3600;
    sigmaAttArcsec = rad2deg(sqrt(max(PDiagHist(1:3,:),0)))*3600;

    trueBias = imuMeas.gyro.biasTotalCalibrated;
    biasErrDegHr = rad2deg(biasEst-trueBias)*3600;
    sigmaBiasDegHr = rad2deg(sqrt(max(PDiagHist(4:6,:)+PDiagHist(7:9,:),0)))*3600;

    labels={'X / roll','Y / pitch','Z / yaw'};

    f=figure('Name','MEKF attitude error','Color','w');
    for i=1:3
        subplot(3,1,i); hold on; grid on;
        plot(th,attErrArcsec(i,:),'LineWidth',1);
        plot(th,3*sigmaAttArcsec(i,:),'--','LineWidth',1);
        plot(th,-3*sigmaAttArcsec(i,:),'--','LineWidth',1);
        ylabel([labels{i} ' [arcsec]']);
        if i==1, title('Right-multiplicative attitude error with 3\sigma bounds'); end
        if i==3, xlabel('Time [h]'); end
    end
    if saveFlag, saveFigure(f,figDir,'mekfFig1AttitudeError'); end

    f=figure('Name','MEKF attitude error norm','Color','w');
    plot(th,vecnorm(attErrArcsec),'LineWidth',1.2); grid on;
    xlabel('Time [h]'); ylabel('||\delta\theta|| [arcsec]');
    title('Attitude error rotation-vector norm');
    if saveFlag, saveFigure(f,figDir,'mekfFig2AttitudeNorm'); end

    f=figure('Name','MEKF gyro bias error','Color','w');
    for i=1:3
        subplot(3,1,i); hold on; grid on;
        plot(th,biasErrDegHr(i,:),'LineWidth',1);
        plot(th,3*sigmaBiasDegHr(i,:),'--','LineWidth',1);
        plot(th,-3*sigmaBiasDegHr(i,:),'--','LineWidth',1);
        ylabel([labels{i} ' [deg/h]']);
        if i==1, title('Gyroscope total-bias estimation error with 3\sigma bounds'); end
        if i==3, xlabel('Time [h]'); end
    end
    if saveFlag, saveFigure(f,figDir,'mekfFig3GyroBiasError'); end

    f=figure('Name','MEKF covariance','Color','w');
    subplot(2,1,1); semilogy(th,max(sigmaAttArcsec',eps),'LineWidth',1); grid on;
    ylabel('1\sigma attitude [arcsec]'); legend(labels,'Location','best');
    title('MEKF covariance evolution');
    subplot(2,1,2); semilogy(th,max(sigmaBiasDegHr',eps),'LineWidth',1); grid on;
    ylabel('1\sigma bias [deg/h]'); xlabel('Time [h]'); legend(labels,'Location','best');
    if saveFlag, saveFigure(f,figDir,'mekfFig4UncertaintyEvolution'); end

    dof=9;
    low=2*gammaincinv(0.025,dof/2);
    high=2*gammaincinv(0.975,dof/2);
    win=max(1,round(60/mean(diff(t))));
    neesSmooth=movmean(NEES,win,'omitnan');
    f=figure('Name','MEKF full-state NEES','Color','w'); hold on; grid on;
    plot(th,NEES,'LineWidth',0.3);
    plot(th,neesSmooth,'LineWidth',1.4);
    yline(dof,'--','Expected value'); yline(low,':','95% lower'); yline(high,':','95% upper');
    xlabel('Time [h]'); ylabel('NEES');
    title('9-state attitude/gyro core NEES — single-run diagnostic');
    legend('Instantaneous','60 s moving mean','Expected','95% lower','95% upper','Location','best');
    if saveFlag, saveFigure(f,figDir,'mekfFig5NeesConsistency'); end

    f=figure('Name','Quaternion components','Color','w');
    for i=1:4
        subplot(4,1,i); hold on; grid on;
        plot(th,truth.qTrue(i,:),'LineWidth',1);
        plot(th,qEst(i,:),'--','LineWidth',1);
        ylabel(sprintf('q_%d',i-1));
        if i==1, title('True vs estimated quaternion'); legend('Truth','Estimate'); end
        if i==4, xlabel('Time [h]'); end
    end
    if saveFlag, saveFigure(f,figDir,'mekfFig6QuaternionComponents'); end

    f=figure('Name','Angular velocity','Color','w');
    plot(th,rad2deg(truth.omegaTrue') ,'LineWidth',1); grid on;
    xlabel('Time [h]'); ylabel('Body rate [deg/s]'); legend(labels,'Location','best');
    title('True body angular velocity');
    if saveFlag, saveFigure(f,figDir,'mekfFig7AngularVelocity'); end

    rmsAtt=sqrt(mean(attErrArcsec.^2,2));
    rmsBias=sqrt(mean(biasErrDegHr.^2,2));
    f=figure('Name','MEKF error statistics','Color','w');
    subplot(2,1,1); bar(rmsAtt); grid on; set(gca,'XTickLabel',labels); ylabel('RMS [arcsec]'); title('Attitude RMS');
    subplot(2,1,2); bar(rmsBias); grid on; set(gca,'XTickLabel',labels); ylabel('RMS [deg/h]'); title('Total gyro-bias RMS');
    if saveFlag, saveFigure(f,figDir,'mekfFig8ErrorStatistics'); end

    fprintf('\n--- MEKF validation summary ---\n');
    fprintf('Core-state mean NEES: %.3f (expected %.1f for 9 DOF)\n',mean(NEES,'omitnan'),dof);
    validNEES=isfinite(NEES);
    fprintf('Instantaneous NEES inside nominal 95%% interval: %.1f%%\n', ...
        100*mean(NEES(validNEES)>=low & NEES(validNEES)<=high));
    fprintf('Note: formal consistency claims require Monte Carlo ANEES/ANIS, not one trajectory.\n');
end
