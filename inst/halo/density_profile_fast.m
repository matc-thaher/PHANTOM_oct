function [totRho, totRhoM, radius, radius_cell, rad1M] = density_profile_fast(psi, N, Lbox)
% Same outputs and shell definition as density_profile.m.
% Shell s (s = 1 ... N/2-1) holds voxels that satisfy
%   (i)  Chebyshev distance to the peak <= s   (the cube of half-width s)
%   (ii) 3(s-1)^2 <= d^2 <= 3 s^2              (rad1(s) <= d <= rad1(s+1), rad1(s+1) = sqrt(3) s)
% with d the minimum-image (periodic) distance to the density maximum.
% For s = 1 the lower edge is 0.002, as in the original.

% Peak density and position (same helper functions as the original)
[rho, maxRho1] = maxdensty(psi);
[x0Pos, y0Pos, z0Pos, ~] = findpstn_dnsty(rho, maxRho1);

nShell = N/2;
%rho1   = abs(psi).^2;                         % computed once

% Periodic offsets from the peak along each axis
ax  = (1:N)';
dxv = abs(ax - x0Pos); dxv = min(dxv, N - dxv);
dyv = abs(ax - y0Pos); dyv = min(dyv, N - dyv);
dzv = abs(ax - z0Pos); dzv = min(dzv, N - dzv);

[DX, DY, DZ] = ndgrid(dxv, dyv, dzv);
d2 = DX.^2 + DY.^2 + DZ.^2;                   % exact integers
cheb = max(max(DX, DY), DZ);
clear DX DY DZ

d2 = d2(:); cheb = cheb(:); val = rho(:);

% Smallest s with 3 s^2 >= d2, and largest s with 3 (s-1)^2 <= d2
sMin = ceil(sqrt(d2/3));
sMin(3*sMin.^2 < d2) = sMin(3*sMin.^2 < d2) + 1;
sMin(sMin > 0 & 3*(sMin-1).^2 >= d2) = sMin(sMin > 0 & 3*(sMin-1).^2 >= d2) - 1;
sMax = floor(sqrt(d2/3)) + 1;
sMax(3*(sMax-1).^2 > d2) = sMax(3*(sMax-1).^2 > d2) - 1;
%sMax(3*sMax.^2 <= d2 - 0) = sMax(3*sMax.^2 <= d2) + 0;   % no change, kept for clarity

sumRho = zeros(nShell-1, 1);
cnt    = zeros(nShell-1, 1);
for k = 0:1                                   % a voxel can sit on two shell edges at most
    s  = sMin + k;
    ok = s <= sMax & s >= 1 & s <= nShell-1 & cheb <= s;
    ok = ok & ~(s == 1 & d2 == 0);            % lower edge 0.002 excludes the centre voxel
    sumRho = sumRho + accumarray(s(ok), val(ok), [nShell-1, 1]);
    cnt    = cnt    + accumarray(s(ok), 1,       [nShell-1, 1]);
end

% Assemble outputs
totRho = zeros(1, nShell);
totRho(1)     = maxRho1;
totRho(2:end) = (sumRho ./ cnt).';            % NaN for an empty shell, as mean([]) in the original

rad1 = [0.002, sqrt(3)*(1:nShell-1)];         % rad1(s) as in the original
shellVol = (4/3)*pi*(rad1(2:end).^3 - rad1(1:end-1).^3);

mass = zeros(1, nShell);
mass(1)     = totRho(1)*(4/3)*pi;
mass(2:end) = totRho(2:end).*shellVol;

totRhoM = zeros(1, nShell);
totRhoM(1)     = mass(1)/((4/3)*pi);
totRhoM(2:end) = mass(2:end)./shellVol;       % equals totRho, kept to match the original

% Physical radius
radius_cell = (1:nShell)';
rad1M  = radius_cell .* ((Lbox/2)/radius_cell(end));   % Mpc
radius = 1000 .* rad1M;                                % kpc
end