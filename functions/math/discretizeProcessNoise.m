function Qd = discretizeProcessNoise(F, Qc, dt, order)
%==========================================================================
% discretizeProcessNoise - Discretize continuous white-process covariance.
%
% Inputs:
%   F     - Continuous-time error dynamics matrix                         [NxN]
%   Qc    - Continuous-time state-driving noise PSD                       [NxN]
%   dt    - Propagation interval                                            [s]
%   order - Total polynomial order of the matrix-exponential integral;
%           default = 4
%
% Outputs:
%   Qd - Discrete process covariance                                      [NxN]
%
% Method:
%   Evaluates the truncated series of
%       integral0^dt exp(F*tau) Qc exp(F'*tau) d tau
%   while retaining every term whose total power i+j <= order.  For the
%   millisecond-scale propagation steps used by GIDEON this is effectively
%   indistinguishable from the Van-Loan exponential, but avoids a 2N x 2N
%   matrix exponential at every filter step.  Bias-to-attitude/velocity and
%   position-velocity cross-covariances are therefore represented instead of
%   using the common Qc*dt approximation.
%==========================================================================

    if nargin < 4 || isempty(order), order = 4; end
    validateattributes(dt,{'numeric'},{'scalar','real','finite','nonnegative'});
    validateattributes(order,{'numeric'},{'scalar','integer','>=',0,'<=',8});
    if size(F,1)~=size(F,2) || ~isequal(size(Qc),size(F))
        error('GIDEON:ProcessNoise','F and Qc must be square matrices of equal size.');
    end
    if dt==0
        Qd=zeros(size(Qc));
        return;
    end

    n=size(F,1);
    Fpow=cell(order+1,1);
    FTpow=cell(order+1,1);
    fact=zeros(order+1,1);
    Fpow{1}=eye(n); FTpow{1}=eye(n); fact(1)=1;
    for k=1:order
        Fpow{k+1}=Fpow{k}*F;
        FTpow{k+1}=FTpow{k}*F';
        fact(k+1)=fact(k)*k;
    end

    Qd=zeros(n);
    for i=0:order
        for j=0:(order-i)
            coeff=dt^(i+j+1)/(fact(i+1)*fact(j+1)*(i+j+1));
            Qd=Qd+coeff*(Fpow{i+1}*Qc*FTpow{j+1});
        end
    end
    Qd=(Qd+Qd')/2;

    % Qd is mathematically PSD. Avoid a full eigendecomposition at every
    % high-rate filter step when a machine-scale diagonal probe confirms that
    % the matrix is numerically PSD. Only suspicious cases pay for eig().
    scale=max(norm(Qd,'fro'),realmin);
    probe=Qd+(1e-12*scale)*eye(n);
    [~,cholFlag]=chol(probe);
    if cholFlag~=0
        [V,D]=eig(Qd);
        d=real(diag(D));
        if min(d)<-1e-12*scale
            error('GIDEON:ProcessNoisePSD', ...
                  'Discrete process covariance is materially indefinite (min eigenvalue %.3e).',min(d));
        end
        d=max(d,0);
        Qd=real(V*diag(d)*V');
        Qd=(Qd+Qd')/2;
    end
end
