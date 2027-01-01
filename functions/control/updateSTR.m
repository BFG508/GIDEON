function EKF = updateSTR(EKF, strMeas, nSTR)
%==========================================================================
% updateSTR - Joint star-tracker update for the 12-state MEKF.
%
% Independent centroid/smear covariance is retained per star. Tracker-level
% frame jitter is common to every star in one exposure, so full cross-star
% covariance blocks are included for each tracker before the Kalman update.
%==========================================================================

    allCat=[];allBody=[];allR={};trackerOf=[];trackerP=cell(1,nSTR);
    for iSTR=1:nSTR
        if iscell(strMeas),m=strMeas{iSTR};else,m=strMeas(iSTR);end
        if isempty(m)||~isfield(m,'nStars')||m.nStars<=0,continue;end
        if isfield(m,'commonFrameCovBody'),trackerP{iSTR}=m.commonFrameCovBody;end
        for j=1:m.nStars
            allCat(:,end+1)=m.rECIRef(:,j); %#ok<AGROW>
            allBody(:,end+1)=m.rBody(:,j); %#ok<AGROW>
            trackerOf(end+1)=iSTR; %#ok<AGROW>
            if isfield(m,'RBody')&&~isempty(m.RBody)
                allR{end+1}=m.RBody(:,:,j); %#ok<AGROW>
            elseif isfield(m,'sigmaAngleRad')&&~isempty(m.sigmaAngleRad)
                u=m.rBody(:,j);sig=max(m.sigmaAngleRad(j),1e-12);
                allR{end+1}=sig^2*(eye(3)-u*u.')+1e-18*(u*u.'); %#ok<AGROW>
            else
                sig=sqrt(max(EKF.rSTR(1,1),eps));u=m.rBody(:,j);
                allR{end+1}=sig^2*(eye(3)-u*u.')+1e-18*(u*u.'); %#ok<AGROW>
            end
        end
    end

    nStars=size(allCat,2);if nStars<1,return;end
    y=zeros(2*nStars,1);H=zeros(2*nStars,numel(EKF.x));R=zeros(2*nStars);
    Tcell=cell(1,nStars);predCell=cell(1,nStars);Cnom=quat2dcm(EKF.qNom);
    for i=1:nStars
        pred=Cnom*allCat(:,i);pred=pred/norm(pred);z=allBody(:,i);z=z/norm(z);
        T=tangentBasis(pred);idx=(2*i-1):(2*i);
        y(idx)=T'*(z-pred);
        H3=zeros(3,numel(EKF.x));H3(:,EKF.idx.theta)=skew3(pred);
        H(idx,:)=T'*H3;
        R(idx,idx)=symmetricPSD(T'*allR{i}*T);
        Tcell{i}=T;predCell{i}=pred;
    end

    for tr=1:nSTR
        members=find(trackerOf==tr);
        if isempty(members)||isempty(trackerP{tr}),continue;end
        P=trackerP{tr};P=(P+P')/2;
        for a=1:numel(members)
            ia=members(a);ra=(2*ia-1):(2*ia);
            Ja=Tcell{ia}'*(-skew3(predCell{ia}));
            for b=1:numel(members)
                ib=members(b);rb=(2*ib-1):(2*ib);
                Jb=Tcell{ib}'*(-skew3(predCell{ib}));
                R(ra,rb)=R(ra,rb)+Ja*P*Jb';
            end
        end
    end
    R=symmetricPSD(R);

    S=H*EKF.P*H'+R;S=(S+S')/2;
    K=solveSPDRight(EKF.P*H',S);EKF.x=EKF.x+K*y;
    I=eye(size(EKF.P));IKH=I-K*H;
    EKF.P=IKH*EKF.P*IKH'+K*R*K';EKF.P=symmetricPSD(EKF.P);
    deltaTheta=EKF.x(EKF.idx.theta);
    EKF.qNom=quatmultiply(EKF.qNom,smallAng2quat(deltaTheta));EKF.qNom=EKF.qNom/norm(EKF.qNom);
    EKF.P=resetMEKFCovariance(EKF.P,deltaTheta);EKF.x(EKF.idx.theta)=0;
end

function T=tangentBasis(u)
    u=u/norm(u);reference=[1;0;0];if abs(dot(reference,u))>0.9,reference=[0;1;0];end
    t1=cross(u,reference);t1=t1/norm(t1);t2=cross(u,t1);t2=t2/norm(t2);T=[t1,t2];
end
