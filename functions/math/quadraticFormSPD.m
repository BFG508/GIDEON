function value = quadraticFormSPD(x,S)
% quadraticFormSPD - Evaluate x'*(S\x) with an SPD Cholesky fast path.
    x=x(:); S=(S+S')/2;
    [L,p]=chol(S,'lower');
    if p==0
        y=L\x; value=y'*y;
    else
        value=x'*(S\x);
    end
end
