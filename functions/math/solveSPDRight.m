function X = solveSPDRight(A,S)
% solveSPDRight - Compute A/S using Cholesky when S is SPD, with fallback.
    S=(S+S')/2;
    [L,p]=chol(S,'lower');
    if p==0
        X=(L'\(L\A'))';
    else
        X=A/S;
    end
end
