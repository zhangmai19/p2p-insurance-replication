function U_dev = deviation_utility(a_dev, alphaH, alphaL, k_type, p)
% deviation_utility  Utility when ONE type-k participant deviates to a_dev.
%
%   U_dev = deviation_utility(a_dev, alphaH, alphaL, k_type, p)
%
%   One participant of type k_type ('H' or 'L') changes her rate to a_dev.
%   All other n-1 participants stay at (alphaH, alphaL).  Returns the
%   utility of the deviating participant only.
%
%   Post-sharing loss: L_i = (1-a)X_i + a/T' * Σ_j α_j X_j
%   T' = T - α_k + a_dev   (total adjusted)
%   P' = P - α_k·μ_k + a_dev·μ_k
%   V' = V - α_k²·σ_k² + a_dev²·σ_k²
%
%   The cross-term coefficient in the variance formula is 2.

    nH = p.nH;  nL  = p.nL;
    muH = p.muH; muL = p.muL;
    s2H = p.s2H; s2L = p.s2L;
    gamma = p.gamma;

    T = nH*alphaH + nL*alphaL;
    if T == 0
        U_dev = autarky_utility(k_type, p);
        return;
    end

    P = nH*alphaH*muH + nL*alphaL*muL;
    V = nH*alphaH^2*s2H + nL*alphaL^2*s2L;

    if strcmp(k_type, 'H')
        Tp = T - alphaH + a_dev;
        Pp = P - alphaH*muH + a_dev*muH;
        Vp = V - alphaH^2*s2H + a_dev^2*s2H;
        U_dev = participant_util(a_dev, muH, s2H, Tp, Pp, Vp, gamma);
    else  % 'L'
        Tp = T - alphaL + a_dev;
        Pp = P - alphaL*muL + a_dev*muL;
        Vp = V - alphaL^2*s2L + a_dev^2*s2L;
        U_dev = participant_util(a_dev, muL, s2L, Tp, Pp, Vp, gamma);
    end
end

function U = participant_util(a, mu_k, s2_k, T, P, V, gamma)
    T_guard = max(T, 1e-300);
    mean_post = (1 - a) * mu_k  +  a * P / T_guard;
    var_post  = (1 - a)^2 * s2_k  ...
              + a^2 * V / T_guard^2  ...
              + 2 * a^2 * (1 - a) * s2_k / T_guard;
    U = -mean_post - (gamma / 2) * var_post;
end
