function [tauLR, tauRL, logTauLR, logTauRL, localDxLR, localDxRL, ...
    nGridLR, nGridRL, barrierLR, barrierRL, xL, xs, xR] = ...
    compute_mvfp_mfpt_point_from_F(F, par, x, xMin, xMax, domainGridN)
tauLR = nan;
tauRL = nan;
logTauLR = nan;
logTauRL = nan;
localDxLR = nan;
localDxRL = nan;
nGridLR = 0;
nGridRL = 0;
barrierLR = nan;
barrierRL = nan;
xL = nan;
xs = nan;
xR = nan;

% Evaluate at the stationary points of the continuous potential.
[ok, xLk, xsk, xRk] = extrema_from_F(F, par);
if ~ok
    return;
end
xL = xLk;
xs = xsk;
xR = xRk;

if xsk <= xMin || xsk >= xMax
    return;
end

[tauLR, logTauLR, localDxLR, nGridLR] = ...
    mfpt_logquad_average_to_saddle(xMin, xsk, par, F, domainGridN, 'right');
[tauRL, logTauRL, localDxRL, nGridRL] = ...
    mfpt_logquad_average_to_saddle(xsk, xMax, par, F, domainGridN, 'left');

U = effective_potential_from_F([xLk xsk xRk], par, F);
UL = U(1); US = U(2); UR = U(3);
barrierLR = US - UL;
barrierRL = US - UR;
end

%% ============================================================
