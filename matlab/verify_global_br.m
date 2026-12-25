function ok = verify_global_br(alpha_candidate, p)
% verify_global_br  Check Lemma 5.5: is alpha_candidate a strict global BR
%                   to the symmetric profile (1, alpha_candidate)?
%
%   ok = verify_global_br(alpha_candidate, p)
%
%   For a low-risk participant facing alpha_H=1, alpha_L=alpha_candidate,
%   maximizes U_L(a | 1, alpha_candidate) over a ∈ [0,1] and checks whether
%   alpha_candidate achieves the maximum (within tolerance) and is strictly
%   better than both endpoints.
%
%   Method: dense grid → fminbnd refinement → compare with candidate.

    alphaH = 1;
    alphaL = alpha_candidate;

    % --- Dense grid search ---
    N = 2001;
    a_grid = linspace(0, 1, N);
    U_vals = zeros(size(a_grid));
    for i = 1:N
        U_vals(i) = deviation_utility(a_grid(i), alphaH, alphaL, 'L', p);
    end

    [U_max_grid, idx_max] = max(U_vals);
    a_best_grid = a_grid(idx_max);

    % --- Local refinement ---
    a_best = fminbnd(@(a) -deviation_utility(a, alphaH, alphaL, 'L', p), ...
                     max(0, a_best_grid - 0.01), min(1, a_best_grid + 0.01), ...
                     optimset('Display', 'off', 'TolX', 1e-10));
    U_max = deviation_utility(a_best, alphaH, alphaL, 'L', p);

    % Candidate utility
    U_candidate = deviation_utility(alpha_candidate, alphaH, alphaL, 'L', p);

    % Endpoint utilities
    U0 = deviation_utility(0, alphaH, alphaL, 'L', p);
    U1 = deviation_utility(1, alphaH, alphaL, 'L', p);

    % Scale-aware tolerance
    scale = max(1, max(abs([U_max, U_candidate, U0, U1])));
    tol = 1e-10 * scale;

    % Candidate must be at least as good as the found optimum
    % AND strictly better than both endpoints
    ok = (U_candidate >= U_max - tol)  ...
      && (U_candidate > U0 + tol)      ...
      && (U_candidate > U1 + tol);
end
