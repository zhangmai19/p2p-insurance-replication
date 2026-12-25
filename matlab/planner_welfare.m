function W = planner_welfare(alphaH, alphaL, p)
% planner_welfare  Type-neutral planner welfare.
%   W = nH*omegaH*UH + nL*omegaL*UL
    [UH, UL] = truthful_utility(alphaH, alphaL, p);
    W = p.nH * p.omegaH * UH  +  p.nL * p.omegaL * UL;
end
