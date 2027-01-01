function report = benchmarkPerformanceKernels(nRepeats)
%==========================================================================
% benchmarkPerformanceKernels - Compare optimized kernels with legacy-equivalent
%                               MATLAB formulations on the current machine.
%
% This is an optional diagnostic; it is not part of mainRunAll. It reports
% speedups without changing project configuration or scientific durations.
%==========================================================================
    if nargin<1||isempty(nRepeats),nRepeats=200;end
    setupGideon(42,false);
    rng(42,'twister');

    n=18;dt=1/120;F=1e-3*randn(n);F(1:3,4:6)=eye(3);
    Qc=randn(n);Qc=1e-9*(Qc*Qc');B=1e-2*randn(n,3);
    legacy=@()legacyDiscretization(F,Qc,B,dt,nRepeats);
    shared=@()sharedDiscretization(F,Qc,B,dt,nRepeats);
    tLegacy=timeit(legacy);tShared=timeit(shared);

    N=20000;q=randn(4,N);q=q./vecnorm(q);v=randn(3,N);
    loopRotate=@()legacyRotate(q,v);
    vectorRotate=@()rotateVectorsByQuaternion(q,v,"R2B");
    tLoop=timeit(loopRotate);tVector=timeit(vectorRotate);

    report=table(["Discretization";"Quaternion rotation"], ...
                 [tLegacy;tLoop],[tShared;tVector],[tLegacy/tShared;tLoop/tVector], ...
                 'VariableNames',{'Kernel','LegacyS','OptimizedS','Speedup'});
    disp(report);
end

function out=legacyDiscretization(F,Qc,B,dt,n)
    out=0;
    for k=1:n
        P=smallStepStateTransition(F,dt,6,0.05);
        Q=discretizeProcessNoise(F,Qc,dt,4);
        G=smallStepInputTransition(F,B,dt,6,0.05);
        out=out+P(1)+Q(1)+G(1);
    end
end

function out=sharedDiscretization(F,Qc,B,dt,n)
    out=0;
    for k=1:n
        [P,Q,G]=discretizeLinearSystemShared(F,Qc,dt,B,6,4,6,0.05);
        out=out+P(1)+Q(1)+G(1);
    end
end

function out=legacyRotate(q,v)
    N=size(q,2);out=zeros(3,N);
    for k=1:N,out(:,k)=quat2dcm(q(:,k))*v(:,k);end
end
