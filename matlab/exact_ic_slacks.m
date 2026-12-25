function [slack_H, slack_L] = exact_ic_slacks(alphaH, alphaL, p)
% exact_ic_slacks  Exact incentive compatibility slacks.
%
%   slack_H = U_H(alphaH | profile) - U_H(alphaL | profile)   [IC-H]
%   slack_L = U_L(alphaL | profile) - U_L(alphaH | profile)   [IC-L]
%
%   Non-negative slack means truth-telling is weakly preferred.
%   Uses unilateral deviation (ONE participant deviates, others stay).
%   At equal rates (alphaH == alphaL), both slacks are identically zero.

    % IC-H: H participant compares truthful rate vs. pretending to be L
    UH_truth  = deviation_utility(alphaH, alphaH, alphaL, 'H', p);
    UH_deviate = deviation_utility(alphaL, alphaH, alphaL, 'H', p);
    slack_H = UH_truth - UH_deviate;

    % IC-L: L participant compares truthful rate vs. pretending to be H
    UL_truth  = deviation_utility(alphaL, alphaH, alphaL, 'L', p);
    UL_deviate = deviation_utility(alphaH, alphaH, alphaL, 'L', p);
    slack_L = UL_truth - UL_deviate;
end
