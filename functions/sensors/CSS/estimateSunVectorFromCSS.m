function estimate = estimateSunVectorFromCSS(CSS, currentsA, validHeads, perfHeads)
%==========================================================================
% estimateSunVectorFromCSS - Reconstruct Body-frame Sun direction from a
%                            multi-head cosine sensor array.
%
% The covariance is derived from the weighted photocurrent inverse problem,
% propagated through unit-vector normalization, and augmented by a stated
% model-error floor. Rank-deficient two-head geometries remain usable but are
% assigned a large uncertainty in the unobserved raw-vector direction.
%==========================================================================

    n=numel(CSS.heads);A=zeros(n,3);b=zeros(n,1);w=zeros(n,1);used=false(n,1);
    for k=1:n
        if ~validHeads(k)||~isfinite(currentsA(k)),continue;end
        h=CSS.heads(k);
        normal=h.common.mount.dcmS2B*[0;0;1];
        gain=h.responsivityAW*h.solarIrradianceWM2*h.areaM2*max(perfHeads(k).sensitivity,eps);
        signal=currentsA(k)-h.darkCurrentA-h.biasA*perfHeads(k).biasMultiplier;
        if signal<=CSS.reconstruction.minSignalA||gain<=eps,continue;end
        A(k,:)=normal(:)';b(k)=signal/gain;
        sigma=max(h.noiseSigmaA*perfHeads(k).noiseMultiplier/gain,eps);
        w(k)=1/sigma^2;used(k)=true;
    end

    estimate.valid=nnz(used)>=CSS.reconstruction.minHeads;
    estimate.sunVectorBody=nan(3,1);estimate.R=nan(3);estimate.quality=0;estimate.usedHeads=find(used);
    estimate.rank=0;estimate.condition=inf;
    if ~estimate.valid,return;end

    Au=A(used,:);bu=b(used);Wu=diag(w(used));
    info=Au'*Wu*Au;rhs=Au'*Wu*bu;
    estimate.rank=rank(info,1e-12*max(norm(info,2),1));
    sRaw=pinv(info)*rhs;
    nr=norm(sRaw);if nr<=eps,estimate.valid=false;return;end
    s=sRaw/nr;

    CovRaw=pinv(info);
    if estimate.rank<3
        [V,D]=eig((info+info')/2);
        d=real(diag(D));threshold=1e-10*max(max(d),1);
        nullV=V(:,d<threshold);
        if ~isempty(nullV)
            sigNull=deg2rad(CSS.reconstruction.rankDeficientSigmaDeg);
            CovRaw=CovRaw+(nr*sigNull)^2*(nullV*nullV');
        end
    end
    J=(eye(3)-s*s')/nr;
    R=J*CovRaw*J';

    % The reconstruction/model floor is part of the physical measurement
    % model, not merely an inflated covariance. Draw the corresponding
    % tangent-plane error so ensemble truth and reported R are consistent.
    sigmaFloor=deg2rad(CSS.reconstruction.baseAccuracyDeg);
    s=perturbUnitVector(s,zeros(2,1),sigmaFloor);
    T=eye(3)-s*s';
    R=T*R*T'+sigmaFloor^2*T;
    R=(R+R')/2+1e-15*(s*s');

    ev=eig((info+info')/2);positive=ev(ev>max(ev)*1e-12);
    if isempty(positive),condInfo=inf;else,condInfo=max(positive)/min(positive);end
    estimate.condition=condInfo;
    geomQuality=1/(1+log10(max(condInfo,1)));
    estimate.sunVectorBody=s;estimate.R=R;
    estimate.quality=min(1,mean([perfHeads(used).quality])*nnz(used)/3*geomQuality);
end
