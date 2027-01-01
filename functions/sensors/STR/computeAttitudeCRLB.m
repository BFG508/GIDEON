function info = computeAttitudeCRLB(meas, nSTR, selectedGlobalIdx)
%==========================================================================
% computeAttitudeCRLB - Fisher-information attitude lower bound using the
%                       complete multi-star covariance model.
%
% Independent centroid/smear covariance is represented per star. When a
% tracker exposes commonFrameCovBody, its frame-jitter uncertainty is added
% as cross-star covariance blocks before Fisher information is computed.
% This prevents a CRLB from claiming unbounded 1/sqrt(N) improvement beneath
% a correlated tracker-level attitude floor.
%==========================================================================
    if nargin<3,selectedGlobalIdx=[];end
    bAll=[];RAll={};trackerOf=[];trackerP=cell(1,nSTR);
    for iSTR=1:nSTR
        if meas(iSTR).nStars<=0,continue;end
        if isfield(meas(iSTR),'commonFrameCovBody'),trackerP{iSTR}=meas(iSTR).commonFrameCovBody;end
        for j=1:meas(iSTR).nStars
            b=meas(iSTR).rBody(:,j);b=b/norm(b);
            bAll(:,end+1)=b;trackerOf(end+1)=iSTR; %#ok<AGROW>
            if isfield(meas(iSTR),'RBody')&&~isempty(meas(iSTR).RBody)
                RAll{end+1}=meas(iSTR).RBody(:,:,j); %#ok<AGROW>
            elseif isfield(meas(iSTR),'sigmaAngleRad')&&~isempty(meas(iSTR).sigmaAngleRad)
                sig=max(meas(iSTR).sigmaAngleRad(j),1e-12);
                RAll{end+1}=sig^2*(eye(3)-b*b.')+1e-18*(b*b.'); %#ok<AGROW>
            else
                error('computeAttitudeCRLB: per-star covariance is required.');
            end
        end
    end
    nObs=size(bAll,2);if isempty(selectedGlobalIdx),selectedGlobalIdx=1:nObs;end
    if any(selectedGlobalIdx<1)||any(selectedGlobalIdx>nObs),error('computeAttitudeCRLB: selected index out of range.');end
    selectedGlobalIdx=selectedGlobalIdx(:)';m=numel(selectedGlobalIdx);
    if m==0
        info=packageResult(zeros(3),zeros(3),0,false);return;
    end

    H=zeros(2*m,3);R=zeros(2*m);Tcell=cell(1,m);bSel=zeros(3,m);trSel=zeros(1,m);
    for a=1:m
        idx=selectedGlobalIdx(a);b=bAll(:,idx);T=tangentBasis(b);rows=(2*a-1):(2*a);
        H(rows,:)=T'*skew3(b);R(rows,rows)=symmetricPSD(T'*RAll{idx}*T);
        Tcell{a}=T;bSel(:,a)=b;trSel(a)=trackerOf(idx);
    end
    for tr=1:nSTR
        members=find(trSel==tr);if isempty(members)||isempty(trackerP{tr}),continue;end
        P=trackerP{tr};P=(P+P')/2;
        for aa=1:numel(members)
            a=members(aa);ra=(2*a-1):(2*a);Ja=Tcell{a}'*(-skew3(bSel(:,a)));
            for bb=1:numel(members)
                b=members(bb);rb=(2*b-1):(2*b);Jb=Tcell{b}'*(-skew3(bSel(:,b)));
                R(ra,rb)=R(ra,rb)+Ja*P*Jb';
            end
        end
    end
    R=symmetricPSD(R);
    F=H'*(R\H);F=(F+F')/2;
    fullRank=rank(F,1e-12*max(1,norm(F,2)))>=3;
    if fullRank,covBound=inv(F);else,covBound=pinv(F);end
    covBound=(covBound+covBound')/2;
    info=packageResult(covBound,F,m,fullRank);
end

function info=packageResult(covBound,F,nObs,fullRank)
    info.cov=covBound;info.sigmaAxisRad=sqrt(max(diag(covBound),0));
    info.sigmaEquivalentRad=sqrt(max(trace(covBound)/3,0));
    info.sigmaAxisArcsec=rad2deg(info.sigmaAxisRad)*3600;
    info.sigmaEquivalentArcsec=rad2deg(info.sigmaEquivalentRad)*3600;
    info.nObs=nObs;info.fullRank=fullRank;info.fisher=F;
end

function T=tangentBasis(u)
    reference=[1;0;0];if abs(dot(reference,u))>0.9,reference=[0;1;0];end
    t1=cross(u,reference);t1=t1/norm(t1);t2=cross(u,t1);t2=t2/norm(t2);T=[t1,t2];
end
