function val = fl_polynomial(alphaH, alphaL, p)
% fl_polynomial  Evaluate FL(alphaH, alphaL) from eq:FL-expanded-new.
%   Shared by find_frontier_alphaL and preflight.

    nH = p.nH;  nL = p.nL;
    gamma = p.gamma;
    s2H = p.s2H;  s2L = p.s2L;
    Delta = p.muH - p.muL;

    A = nL * (1 - nL) * s2L;
    B = 2 * (1 - nL) * (nH*alphaH - nL) * s2L;
    C = (4*nL*nH - 2*nH - nH^2*alphaH) * s2L * alphaH  -  s2H * nH * alphaH^2;
    D = 2 * nH^2 * s2L * alphaH^2;

    c3 = (gamma / 2) * A;
    c2 = (gamma / 2) * B;
    c1 = (gamma / 2) * C  -  nH * alphaH * Delta * nL;
    c0 = (gamma / 2) * D  -  nH^2 * alphaH^2 * Delta;

    val = polyval([c3, c2, c1, c0], alphaL);
end
