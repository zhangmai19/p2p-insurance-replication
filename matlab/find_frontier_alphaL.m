function alphaL = find_frontier_alphaL(alphaH, p)
% find_frontier_alphaL  Largest feasible alphaL in (0, alphaH] on the IR-L frontier.
%
%   alphaL = find_frontier_alphaL(alphaH, p)
%
%   For fixed alphaH, returns the point on the upper IR-L frontier:
%   1. If diagonal is feasible (FL(alphaH, alphaH) >= 0), return alphaH.
%      This is the cone upper boundary — planner-relevant for vertical monotonicity.
%   2. Otherwise, solve FL(alphaH, alphaL)=0 via the cubic polynomial and
%      return the largest real root in (0, alphaH].
%   3. Returns NaN if neither exists.
%
%   The diagonal feasibility check prevents returning
%   a lower IR crossing when the diagonal point is feasible but has slack FL>0.

    % --- Diagonal feasibility check ---
    FL_diag = fl_polynomial(alphaH, alphaH, p);
    if FL_diag >= -p.tol
        alphaL = alphaH;
        return;
    end

    % --- Polynomial roots ---
    coeffs = fl_coeffs_alphaL(alphaH, p);
    r = roots(coeffs);

    % Filter: real, in (0, alphaH)
    tol_imag = 1e-12;
    r = r(abs(imag(r)) < tol_imag);
    r = real(r);
    r = r(r > 1e-12 & r < alphaH - 1e-12);  % exclude alphaH itself (already checked)

    if isempty(r)
        alphaL = NaN;
        return;
    end

    r = sort(r);
    alphaL = r(end);  % largest root = upper IR-L frontier

    % Residual safety net
    FL_val = fl_polynomial(alphaH, alphaL, p);
    if abs(FL_val) > p.tol * max(1, abs(coeffs(end)))
        try
            bracket_lo = max(1e-12, alphaL - 0.01);
            bracket_hi = min(alphaH - 1e-12, alphaL + 0.01);
            if bracket_lo < bracket_hi
                f_scalar = @(aL) fl_polynomial(alphaH, aL, p);
                if sign(f_scalar(bracket_lo)) ~= sign(f_scalar(bracket_hi))
                    alphaL = fzero(f_scalar, [bracket_lo, bracket_hi], ...
                        optimset('Display', 'off', 'TolX', 1e-10));
                end
            end
        catch
            % Keep polynomial root
        end
    end
end

% =========================================================================
function c = fl_coeffs_alphaL(alphaH, p)
% fl_coeffs_alphaL  FL cubic coefficients in alphaL (given alphaH).
%   Returns [c3, c2, c1, c0] so FL = c3*aL^3 + c2*aL^2 + c1*aL + c0.
%   Single source of truth — used by both roots() and fl_polynomial.

    nH = p.nH;  nL = p.nL;
    gamma = p.gamma;
    s2H = p.s2H;  s2L = p.s2L;
    Delta = p.muH - p.muL;

    A = nL * (1 - nL) * s2L;
    B = 2 * (1 - nL) * (nH*alphaH - nL) * s2L;
    C = (4*nL*nH - 2*nH - nH^2*alphaH) * s2L * alphaH  -  s2H * nH * alphaH^2;
    D = 2 * nH^2 * s2L * alphaH^2;

    c = zeros(1, 4);
    c(1) = (gamma / 2) * A;
    c(2) = (gamma / 2) * B;
    c(3) = (gamma / 2) * C  -  nH * alphaH * Delta * nL;
    c(4) = (gamma / 2) * D  -  nH^2 * alphaH^2 * Delta;
end

