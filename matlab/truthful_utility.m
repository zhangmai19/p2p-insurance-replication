function [UH, UL] = truthful_utility(alphaH, alphaL, p)
% truthful_utility  Utility at symmetric profile (alphaH, alphaL).
%
%   [UH, UL] = truthful_utility(alphaH, alphaL, p)
%
%   All n_H type-H participants contribute alphaH, all n_L type-L
%   contribute alphaL.  Returns the utility of one type-H and one type-L
%   participant under the independent-risk benchmark.
%
%   p : struct with fields nH, nL, muH, muL, s2H, s2L, gamma

    nH = p.nH;  nL  = p.nL;
    muH = p.muH; muL = p.muL;
    s2H = p.s2H; s2L = p.s2L;
    gamma = p.gamma;

    T = nH*alphaH + nL*alphaL;

    if T == 0
        UH = autarky_utility('H', p);
        UL = autarky_utility('L', p);
        return;
    end

    P = nH*alphaH*muH + nL*alphaL*muL;
    V = nH*alphaH^2*s2H + nL*alphaL^2*s2L;

    UH = participant_util(alphaH, muH, s2H, T, P, V, gamma);
    UL = participant_util(alphaL, muL, s2L, T, P, V, gamma);
end

function U = participant_util(a, mu_k, s2_k, T, P, V, gamma)
% Post-sharing utility for a participant contributing rate a.
%   mean_post = (1-a)*mu_k + a*P/T
%   var_post  = (1-a)^2*s2_k + a^2*V/T^2 + 2*a^2*(1-a)*s2_k/T
%   U = -mean_post - (gamma/2)*var_post

    mean_post = (1 - a) * mu_k  +  a * P / T;
    var_post  = (1 - a)^2 * s2_k  ...
              + a^2 * V / T^2  ...
              + 2 * a^2 * (1 - a) * s2_k / T;
    U = -mean_post - (gamma / 2) * var_post;
end
