function [c3, c2, c1, c0] = cubic_coeffs(p)
% cubic_coeffs  Coefficients of G(alpha) from eq:cubic-coeffs.
%   Delta = p.muH - p.muL
    Delta = p.muH - p.muL;
    nH = p.nH;  nL = p.nL;
    gamma = p.gamma;
    s2H = p.s2H;  s2L = p.s2L;

    c3 = nL * gamma * s2L * (nL - 1);
    c2 = gamma * s2L * (nL - 1) * (2*nH - nL);
    c1 = nH * (nH*gamma*s2L + nL*Delta - 2*nL*gamma*s2L + gamma*s2H + gamma*s2L);
    c0 = nH^2 * (Delta - gamma * s2L);
end
