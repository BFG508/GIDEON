function [nis,dof,innovation,S] = computeVectorBatchNIS(EKF, packets)
% computeVectorBatchNIS - Joint NIS using the same batch/correlation model
%                         as updateVectorMeasurementBatchMEKF.
    model=buildVectorBatchMeasurementMEKF(EKF,packets);
    dof=model.dof;nis=NaN;innovation=model.y;S=[];
    if dof==0,return;end
    S=model.H*EKF.P*model.H'+model.R;S=(S+S')/2;
    nis=quadraticFormSPD(innovation,S);
end
