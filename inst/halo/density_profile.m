function [totRho, totRhoM, radius, radius_cell, rad1M] = density_profile(psi, N, Lbox)

% [rad1, radius, totRho, totRhoM] = density_profile(psi, N, Lbox)
% this code defines density profile from the given wavefunction psi. N
% repesents the resolution or total cell units in one axes, and Lbox is the
% length in one axes in physical units of the box. Output: radius_cell is the
% radius in cell units, rad1M is the radius in the physical units, more 
% specifically in Mpc, radius is the radius in the physical unit, more
% specifically in kpc, totRho is the density at a specific cell unit in
% solarmass/cellunits^3, totRhoM is the mass of that specific cell unit
% radius in solarmass.
% Mohammad Abu Thaher Chowdhury, 2023, RPI
% finding maximum density
[rho,maxRho1] = maxdensty(psi);

% finding postion of the maximum density
[x0Pos, y0Pos, z0Pos,~] = findpstn_dnsty(rho, maxRho1);

% shifting the positions
xt = 1:length(psi(:,1,1)); yt = xt; zt = xt;
x0 = circshift(xt,length(xt)/2-x0Pos);
y0 = circshift(yt,length(yt)/2-y0Pos);
z0 = circshift(zt, length(zt)/2 - z0Pos);
%psi_plummer = circshift(psi_plummer,[(length(xt)/2-SolCentrPos(1,1)) (length(yt)/2-SolCentrPos(1,2)) (length(zt)/2-SolCentrPos(1,3))]);

% from here next work will start. Primary Idea: I will determine the index
% of maximum position and reducing 1 , 2, 3 periodically to get he box and
% the values from it to determine the rho and mass.
%The values at the center
r = zeros(1,length(rho(:,1,1))/2); r(1) = 0.1;
totRho = zeros(1,length(rho(:,1,1))/2); totRho(1) = maxRho1;
mass = zeros(1,length(rho(:,1,1))/2); mass(1) = totRho(1) * 4/3 * pi *(1)^3;
%totRhoVol = zeros(1,length(rho(:,1,1))/2); totRhoVol(1) = totRho(1)/(2*r(1))^3;
totRhoM = zeros(1,length(rho(:,1,1))/2); totRhoM(1) = mass(1)/((4/3)*pi*(1)^3);

% approximating a spherical value around the maximum
for s = 1:(length(rho(:,1,1))/2)-1 %1:length(rho(:,1,1))/2-1
    r(s+1) = s;                                  % radius of the sphere
    x0Posi1 = length(rho(:,1,1))/2 + r(s+1); x0Posi2 = length(rho(:,1,1))/2-r(s+1);
    y0Posi1 = length(rho(:,1,1))/2 + r(s+1); y0Posi2 = length(rho(:,1,1))/2-r(s+1);
    z0Posi1 = length(rho(:,1,1))/2 + r(s+1); z0Posi2 = length(rho(:,1,1))/2-r(s+1);

    % Collecting all points in a cube of r 
    g = [];
    g = dnstypstn(x0Posi1, x0Posi2, y0Posi1, y0Posi2, z0Posi1, z0Posi2, x0, y0, z0);
    
    rad = zeros(1,length(g(:,1)));
    for k = 1:length(g(:,1))
            if abs(g(k,1)-x0Pos)>r(s+1) && abs(g(k,2)-y0Pos)>r(s+1) && abs(g(k,3)-z0Pos)>r(s+1)
                rad(k) = sqrt(((N+g(k,1))-x0Pos)^2+((N+g(k,2))-y0Pos)^2+((N+g(k,3))-z0Pos)^2);
            elseif abs(g(k,1)-x0Pos)>r(s+1) && abs(g(k,2)-y0Pos)>r(s+1)
                rad(k) = sqrt(((N+g(k,1))-x0Pos)^2+((N+g(k,2))-y0Pos)^2+(g(k,3)-z0Pos)^2);
            elseif abs(g(k,1)-x0Pos)>r(s+1) && abs(g(k,3)-z0Pos)>r(s+1)
                rad(k) = sqrt(((N+g(k,1))-x0Pos)^2+(g(k,2)-y0Pos)^2+((N+g(k,3))-z0Pos)^2);
            elseif abs(g(k,2)-y0Pos)>r(s+1) && abs(g(k,3)-z0Pos)>r(s+1)
                rad(k) = sqrt((g(k,1)-x0Pos)^2+((N+g(k,2))-y0Pos)^2+((N+g(k,3))-z0Pos)^2);
            elseif abs(g(k,1)-x0Pos)>r(s+1)
                rad(k) = sqrt(((N+g(k,1))-x0Pos)^2+(g(k,2)-y0Pos)^2+(g(k,3)-z0Pos)^2);
            elseif abs(g(k,2)-y0Pos)>r(s+1)
                rad(k) = sqrt((g(k,1)-x0Pos)^2+((N+g(k,2))-y0Pos)^2+(g(k,3)-z0Pos)^2);
            elseif abs(g(k,3)-z0Pos)>r(s+1)
                rad(k) = sqrt((g(k,1)-x0Pos)^2+(g(k,2)-y0Pos)^2+((N+g(k,3))-z0Pos)^2);
            else
                rad(k) = sqrt((g(k,1)-x0Pos)^2+(g(k,2)-y0Pos)^2+(g(k,3)-z0Pos)^2);
            end
        
    end
    rad1(1) = 0.002;
    if abs(x0(x0Posi1)-x0Pos)>r(s+1) && abs(y0(y0Posi1)-y0Pos)>r(s+1) && abs(z0(z0Posi1)-z0Pos)>r(s+1)
        rad1(s+1) = sqrt(((N+x0(x0Posi1))-x0Pos)^2+((N+y0(y0Posi1))-y0Pos)^2+((N+z0(z0Posi1))-z0Pos)^2);
    elseif abs(x0(x0Posi1)-x0Pos)>r(s+1) && abs(y0(y0Posi1)-y0Pos)>r(s+1)
        rad1(s+1) = sqrt(((N+x0(x0Posi1))-x0Pos)^2+((N+y0(y0Posi1))-y0Pos)^2+(z0(z0Posi1)-z0Pos)^2);
    elseif abs(x0(x0Posi1)-x0Pos)>r(s+1) && abs(z0(z0Posi1)-z0Pos)>r(s+1)
        rad1(s+1) = sqrt(((N+x0(x0Posi1))-x0Pos)^2+(y0(y0Posi1)-y0Pos)^2+((N+z0(z0Posi1))-z0Pos)^2);
    elseif abs(y0(y0Posi1)-y0Pos)>r(s+1) && abs(z0(z0Posi1)-z0Pos)>r(s+1)
        rad1(s+1) = sqrt((x0(x0Posi1)-x0Pos)^2+((N+y0(y0Posi1))-y0Pos)^2+((N+z0(z0Posi1))-z0Pos)^2);
    elseif abs(x0(x0Posi1)-x0Pos)>r(s+1)
        rad1(s+1) = sqrt(((N+x0(x0Posi1))-x0Pos)^2+(y0(y0Posi1)-y0Pos)^2+(z0(z0Posi1)-z0Pos)^2);
    elseif abs(y0(y0Posi1)-y0Pos)>r(s+1)
        rad1(s+1) = sqrt((x0(x0Posi1)-x0Pos)^2+((N+y0(y0Posi1))-y0Pos)^2+(z0(z0Posi1)-z0Pos)^2);
    elseif abs(z0(z0Posi1)-z0Pos)>r(s+1)
        rad1(s+1) = sqrt((x0(x0Posi1)-x0Pos)^2+(y0(y0Posi1)-y0Pos)^2+((N+z0(z0Posi1))-z0Pos)^2);
    else
        rad1(s+1) = sqrt((x0(x0Posi1)-x0Pos)^2+(y0(y0Posi1)-y0Pos)^2+(z0(z0Posi1)-z0Pos)^2);
    end
    

    % if rad1(s+1)-rad1(s)>3 || rad1(s+1)-rad1(s) < 0
    %     h = rad1(3)-rad1(2);
    %     rad1(s) = rad1(s+1) - h;
    % end
    sRadN = find(rad<rad1(s));
    lRadN = find(rad>rad1(s+1));
    if ~isempty(sRadN)
        g(sRadN,:) = 0;
    end
    if ~isempty(lRadN)
        g(lRadN,:) = 0;
    end
    cgi = find(g(:,1)==0);
    g(cgi,:) = [];

    
    x1 = g(:,1); y1 = g(:,2); z1 = g(:,3);

    estRho = zeros(1,length(x1));
    for i = 1:length(x1)
        rho1 = abs(psi(:,:,:)).^2;
        estRho(i) = rho1(x1(i),y1(i),z1(i));
    end

    totRho(s+1) = mean(estRho(:));
    mass(s+1) = totRho(s+1) * (4/3) * pi*((rad1(s+1))^3-(rad1(s))^3);
    %totRhoVol(s+1) = totRho(s+1)/(2*(rad1(s+1)-rad1(s)))^3;
    totRhoM(s+1) = mass(s+1)/((4/3) * pi*((rad1(s+1))^3-(rad1(s))^3));
    %ck =  (4/3) * pi*((rad1(s+1))^3-(rad1(s))^3)/((4/3) * pi*((rad1(s+1))^3-(rad1(s))^3))
end

% calculating the appropriate radius according to the unit
if rad1(2) < 1
    rad1(1) = 1;
    rad1(2:end,1) = rad1(2:end,1)+1;
else
    rad1(1) = 1;
end

radius_cell = (1:N/2)';

    %long way, using delx to calculate radius of the box
        % delx  = Lbox/N;                      % total length, L = N*delx
        % rad1t = delx*(N/2);
    %short way
    rad1e = Lbox/2;
    rad1f = rad1e/radius_cell(end);
    rad1M = radius_cell(:).*rad1f;
    radius = 1000.*rad1M;
end