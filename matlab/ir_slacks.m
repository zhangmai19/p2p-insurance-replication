function [slack_H, slack_L] = ir_slacks(alphaH, alphaL, p)
% ir_slacks  Individual rationality slacks.
%   slack >= 0 means the participant weakly prefers joining to autarky.
    [UH, UL] = truthful_utility(alphaH, alphaL, p);
    slack_H = UH - autarky_utility('H', p);
    slack_L = UL - autarky_utility('L', p);
end
