function [rho,maxRho] = maxdensty(psi)

% MAXRHO = MAXDENSTY(PSI)
% here, psi represents the wavefunction from the simulation. This function
% will first determine the density using psi. Then, it will find the
% maximum density from the data

% Mohammad Abu Thaher Chowdhury, RPI, 09/12/23

% density of the snap
% rho = abs(psi(:,:, end/2+1)).^2;            % for the specific z plane
rho = abs(psi(:,:, :)).^2;                    % for the whole data
% finding maximum for this specific z plane
% maxRho = max(max(rho));                       % for the specific z plane
maxRho = max(max(max(rho)));                  % for the whole data

% Alternative way of finding maximum density
% % finding maximum in the rho
% for i = 1:length(rho(:,1,1))
%     for j = 1:length(rho(:,1,1))
%         maxRho1(:,i,j) = max(rho(:,i, j));
%     end
% end
% maxRho2 = max(maxRho1);
% maxRho = max(maxRho2);% this two steps can be done by one line using max(max(maxRho))
% % maxRho1 = max(max(maxRho));
% % alternative approach for finding minimum
% maxRho1 = max(max(max(rho)));
end