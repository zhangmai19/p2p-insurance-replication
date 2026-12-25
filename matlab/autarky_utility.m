function U0 = autarky_utility(k_type, p)
% autarky_utility  Utility under autarky (no risk sharing).
%   U0 = autarky_utility(k_type, p)
%   k_type: 'H' or 'L'

    if strcmp(k_type, 'H')
        U0 = -p.muH - (p.gamma/2)*p.s2H;
    else
        U0 = -p.muL - (p.gamma/2)*p.s2L;
    end
end
