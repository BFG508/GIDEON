function qOut = slerpQuaternionHistory(tIn, qIn, tOut)
%==========================================================================
% slerpQuaternionHistory - Vectorized shortest-arc quaternion SLERP.
%
% The interpolation equations and linear-near-zero-angle threshold are the
% same as the former scalar loop. Interval lookup and interpolation are batched
% so long 120-Hz histories do not perform one growing find() search per sample.
%==========================================================================
    tIn=tIn(:)';tOut=tOut(:)';
    if size(qIn,1)~=4||size(qIn,2)~=numel(tIn),error('GIDEON:SLERP','qIn must be 4xnumel(tIn).');end
    if isscalar(tIn),qOut=repmat(qIn(:,1)/norm(qIn(:,1)),1,numel(tOut));return;end
    if any(diff(tIn)<=0),error('GIDEON:SLERP','tIn must be strictly increasing.');end

    qContinuous=qIn./vecnorm(qIn);
    rawDots=sum(qContinuous(:,2:end).*qContinuous(:,1:end-1),1);
    relation=ones(1,numel(tIn)-1);relation(rawDots<0)=-1;
    signs=[1,cumprod(relation)];
    qContinuous=qContinuous.*signs;

    M=numel(tOut);qOut=zeros(4,M);
    low=tOut<=tIn(1);high=tOut>=tIn(end);mid=~(low|high);
    if any(low),qOut(:,low)=repmat(qContinuous(:,1),1,nnz(low));end
    if any(high),qOut(:,high)=repmat(qContinuous(:,end),1,nnz(high));end
    if ~any(mid),return;end

    tq=tOut(mid);
    % Previous-neighbour indices reproduce k=find(tIn<=tq,1,'last').
    k=interp1(tIn,1:numel(tIn),tq,'previous');
    k=min(max(round(k),1),numel(tIn)-1);
    dt=tIn(k+1)-tIn(k);u=(tq-tIn(k))./dt;
    q0=qContinuous(:,k);q1=qContinuous(:,k+1);
    c=sum(q0.*q1,1);c=max(min(c,1),-1);
    neg=c<0;
    if any(neg),q1(:,neg)=-q1(:,neg);c(neg)=-c(neg);end

    q=zeros(4,numel(tq));linear=c>1-1e-10;
    if any(linear)
        ul=u(linear);q(:,linear)=q0(:,linear).*(1-ul)+q1(:,linear).*ul;
    end
    spherical=~linear;
    if any(spherical)
        us=u(spherical);theta=acos(c(spherical));den=sin(theta);
        a=sin((1-us).*theta)./den;b=sin(us.*theta)./den;
        q(:,spherical)=q0(:,spherical).*a+q1(:,spherical).*b;
    end
    q=q./vecnorm(q);qOut(:,mid)=q;
end
