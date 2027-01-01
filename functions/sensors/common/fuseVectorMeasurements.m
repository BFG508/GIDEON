function fused = fuseVectorMeasurements(packets, maxSeparationDeg)
%==========================================================================
% fuseVectorMeasurements - Robust directional fusion in the tangent plane.
%
% Covariance weights use the two observable tangent-plane DOF of a unit
% vector, rather than treating the constrained radial component as a third
% independent measurement.
%==========================================================================

    if nargin<2||isempty(maxSeparationDeg),maxSeparationDeg=10;end
    valid={};
    for k=1:numel(packets)
        p=packets{k};
        if ~isempty(p)&&p.valid&&isnumeric(p.value)&&numel(p.value)==3&&norm(p.value)>eps
            valid{end+1}=p; %#ok<AGROW>
        end
    end
    fused=emptyResult();
    if isempty(valid),return;end

    % Pairwise-medoid initialization avoids privileging the first packet.
    n=numel(valid);cost=zeros(n,1);
    for i=1:n
        ui=unit(valid{i}.value);
        for j=1:n
            cost(i)=cost(i)+max(valid{j}.quality,eps)*computeAngularSeparation(ui,valid{j}.value);
        end
    end
    [~,idx]=min(cost);reference=unit(valid{idx}.value);
    accepted=false(1,n);
    for k=1:n,accepted(k)=computeAngularSeparation(reference,valid{k}.value)<=maxSeparationDeg;end
    if ~any(accepted),return;end

    u=reference;
    for iter=1:3
        accum=zeros(3,1);sumW=0;
        for k=1:n
            if ~accepted(k),continue;end
            p=valid{k};v=unit(p.value);sigma2=directionVariance(p.R,u);
            w=max(p.quality,eps)/max(sigma2,eps);
            accum=accum+w*v;sumW=sumW+w;
        end
        if norm(accum)<=eps,return;end
        u=unit(accum);
    end

    sumW=0;qualities=[];
    for k=1:n
        p=valid{k};
        if accepted(k)
            sigma2=directionVariance(p.R,u);
            sumW=sumW+max(p.quality,eps)/max(sigma2,eps);
            fused.accepted(end+1,1)=string(p.sensor);
            qualities(end+1)=p.quality; %#ok<AGROW>
        else
            fused.rejected(end+1,1)=string(p.sensor);
        end
    end
    tangentVar=1/max(sumW,eps);
    fused.value=u;
    fused.R=tangentVar*(eye(3)-u*u')+1e-15*(u*u');
    fused.quality=mean(qualities);
    fused.valid=true;
    fused.accepted=unique(fused.accepted,'stable');
    fused.rejected=unique(fused.rejected,'stable');
end

function r=emptyResult()
    r.valid=false;r.value=nan(3,1);r.R=nan(3);r.accepted=strings(0,1);r.rejected=strings(0,1);r.quality=0;
end
function u=unit(v),u=v(:)/norm(v);end
function s2=directionVariance(R,u)
    if ~isnumeric(R)||~isequal(size(R),[3,3])||any(~isfinite(R(:))),s2=1;return;end
    P=eye(3)-u*u';
    s2=max(trace(P*((R+R')/2)*P)/2,eps);
end
