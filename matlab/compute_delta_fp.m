function Delta_FP = compute_delta_fp(p)
% compute_delta_fp  Analytic full-pooling threshold from FL(1,1)=0.
%
%   Delta_FP = compute_delta_fp(p)
%
%   At (alphaH, alphaL) = (1,1), the IR-L condition FL >= 0 becomes linear
%   in Delta = muH - muL.  Solve FL(1,1) = 0 for Delta.

    nH = p.nH;  nL = p.nL;
    gamma = p.gamma;
    s2H = p.s2H;  s2L = p.s2L;

    % FL(1,1) from eq:FL-expanded-new:
    % A = nL*(1-nL)*s2L
    % B = 2*(1-nL)*(nH - nL)*s2L
    % C = (4*nL*nH - 2*nH - nH^2)*s2L - s2H*nH
    % D = 2*nH^2*s2L
    %
    % FL(1,1) = (gamma/2)*[A + B + C + D] - nH*Delta*(nL + nH)

    A = nL * (1 - nL) * s2L;
    B = 2 * (1 - nL) * (nH - nL) * s2L;
    C = (4*nL*nH - 2*nH - nH^2) * s2L  -  s2H * nH;
    D = 2 * nH^2 * s2L;

    % FL(1,1) = (gamma/2)*K - nH*Delta*(nH+nL) = 0
    % => Delta = (gamma/2)*K / (nH*(nH+nL))
    K = A + B + C + D;
    Delta_FP = (gamma/2) * K / (nH * (nH + nL));
end
