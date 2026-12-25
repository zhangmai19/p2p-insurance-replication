function [alphaL_ne, is_interior, n_roots, active_rates] = find_ne(p)
% find_ne  Active pure ex post Nash rates under independent risks.
% Type counts are public, and the rates are symmetric within type.
%
%   The first output is the largest verified interior rate, or zero when
%   low-risk exclusion is the only active equilibrium. n_roots counts
%   verified interior roots. active_rates lists those roots and includes
%   zero whenever it is a best response to the profile (1, 0).
%   Reporting the largest root specifies a comparison branch.

    [c3, c2, c1, c0] = cubic_coeffs(p);
    r = roots([c3, c2, c1, c0]);

    % Keep real roots strictly inside the unit interval.
    tol_imag = 1e-10;
    tol_interval = 1e-12;
    r = real(r(abs(imag(r)) < tol_imag));
    r = sort(r(r > tol_interval & r < 1 - tol_interval));

    % Verify the low-risk best response at each interior candidate.
    verified = false(size(r));
    for i = 1:length(r)
        verified(i) = verify_global_br(r(i), p);
    end
    active_rates = r(verified);
    n_roots = length(active_rates);
    if n_roots > 1
        fprintf('  [find_ne] Multiple interior equilibria: %s\n', ...
                mat2str(active_rates, 6));
    end

    % The boundary argument in Proposition 5.4 gives a global best
    % response at zero when Delta >= gamma * sigma_L^2, equivalently c0 >= 0.
    if c0 >= 0
        active_rates = [0; active_rates(:)];
    end
    if isempty(active_rates)
        error('find_ne: no active equilibrium passed the root checks.');
    end

    alphaL_ne = active_rates(end);
    is_interior = alphaL_ne > 0;
end
