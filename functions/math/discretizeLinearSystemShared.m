function [Phi,Qd,Gamma] = discretizeLinearSystemShared(F,Qc,dt,B,phiOrder,qOrder,gammaOrder,maxNorm)
%==========================================================================
% discretizeLinearSystemShared - Shared high-rate discretization kernel.
%
% Computes Phi, Qd and optional Gamma from one common set of powers of F.
% The normal GIDEON hot path (orders 6/4/6) is explicitly unrolled to avoid
% per-sample cell/factorial bookkeeping while evaluating the SAME truncated
% series. Other orders retain the generic implementation. Phi/Gamma preserve
% the exact expm fallback when ||F*dt||_1 exceeds maxNorm.
%==========================================================================
    if nargin<4||isempty(B),B=zeros(size(F,1),0);end
    if nargin<5||isempty(phiOrder),phiOrder=6;end
    if nargin<6||isempty(qOrder),qOrder=4;end
    if nargin<7||isempty(gammaOrder),gammaOrder=6;end
    if nargin<8||isempty(maxNorm),maxNorm=0.05;end
    validateattributes(dt,{'numeric'},{'scalar','real','finite','nonnegative'});
    n=size(F,1);
    if size(F,2)~=n||~isequal(size(Qc),[n n])||size(B,1)~=n
        error('GIDEON:SharedDiscretization','F, Qc and B dimensions are inconsistent.');
    end
    if dt==0,Phi=eye(n);Qd=zeros(n);Gamma=zeros(n,size(B,2));return;end

    A=F*dt; smallStep=norm(A,1)<=maxNorm;
    if smallStep && phiOrder==6 && qOrder==4 && gammaOrder==6
        [Phi,Qd,Gamma]=defaultHighRateSeries(F,Qc,dt,B);
        return;
    end

    maxOrder=max([phiOrder,qOrder,gammaOrder+1]);
    Fpow=cell(maxOrder+1,1);fact=ones(maxOrder+1,1);
    Fpow{1}=eye(n);
    for k=1:maxOrder,Fpow{k+1}=Fpow{k}*F;fact(k+1)=fact(k)*k;end

    if smallStep
        Phi=eye(n);dtPower=1;
        for k=1:phiOrder,dtPower=dtPower*dt;Phi=Phi+(dtPower/fact(k+1))*Fpow{k+1};end
    else
        Phi=expm(A);
    end

    Qd=zeros(n);dtPow=ones(2*qOrder+2,1);
    for k=2:numel(dtPow),dtPow(k)=dtPow(k-1)*dt;end
    left=cell(qOrder+1,1);
    for i=0:qOrder,left{i+1}=Fpow{i+1}*Qc;end
    for i=0:qOrder
        for j=0:(qOrder-i)
            coeff=dtPow(i+j+2)/(fact(i+1)*fact(j+1)*(i+j+1));
            Qd=Qd+coeff*(left{i+1}*Fpow{j+1}');
        end
    end
    Qd=repairProcessCovariance(Qd);

    m=size(B,2);
    if m==0
        Gamma=zeros(n,0);
    elseif smallStep
        Gamma=zeros(n,m);dtPower=dt;
        for k=0:gammaOrder,Gamma=Gamma+(dtPower/fact(k+2))*(Fpow{k+1}*B);dtPower=dtPower*dt;end
    else
        aug=expm([F,B;zeros(m,n+m)]*dt);Gamma=aug(1:n,n+1:n+m);
    end
end

function [Phi,Qd,Gamma]=defaultHighRateSeries(F,Qc,dt,B)
    n=size(F,1);I=eye(n);
    F2=F*F;F3=F2*F;F4=F3*F;F5=F4*F;F6=F5*F;
    d2=dt*dt;d3=d2*dt;d4=d3*dt;d5=d4*dt;d6=d5*dt;d7=d6*dt;
    Phi=I+dt*F+(d2/2)*F2+(d3/6)*F3+(d4/24)*F4+(d5/120)*F5+(d6/720)*F6;

    FQ=F*Qc;F2Q=F2*Qc;F3Q=F3*Qc;F4Q=F4*Qc;
    Qd=dt*Qc ...
       +(d2/2)*(FQ+Qc*F') ...
       +d3*((F2Q+Qc*F2')/6+(FQ*F')/3) ...
       +d4*((F3Q+Qc*F3')/24+(F2Q*F'+FQ*F2')/8) ...
       +d5*((F4Q+Qc*F4')/120+(F3Q*F'+FQ*F3')/30+(F2Q*F2')/20);
    Qd=repairProcessCovariance(Qd);

    if isempty(B)
        Gamma=zeros(n,0);
    else
        Gamma=dt*B+(d2/2)*(F*B)+(d3/6)*(F2*B)+(d4/24)*(F3*B) ...
             +(d5/120)*(F4*B)+(d6/720)*(F5*B)+(d7/5040)*(F6*B);
    end
end

function Qd=repairProcessCovariance(Qd)
    n=size(Qd,1);Qd=(Qd+Qd')/2;
    scale=max(norm(Qd,'fro'),realmin);
    [~,cholFlag]=chol(Qd+(1e-12*scale)*eye(n));
    if cholFlag~=0
        [V,D]=eig(Qd);d=real(diag(D));
        if min(d)<-1e-12*scale
            error('GIDEON:ProcessNoisePSD','Discrete process covariance is materially indefinite (min eigenvalue %.3e).',min(d));
        end
        d=max(d,0);Qd=real(V*diag(d)*V');Qd=(Qd+Qd')/2;
    end
end
