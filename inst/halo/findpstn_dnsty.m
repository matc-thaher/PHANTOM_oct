function [x,y,z,SolCentrPos] = findpstn_dnsty(rho, maxRho)

% [X, Y, Z,SolCentrPos] = FINDPSTN(RHO)
% rho is the maximum density of the snap in the specific plane or whole 
% data. X, Y , and Z is the position of this maximum density in the snap
% at x, y and z axies. SolCentrPos is the one variable with 1*3 dimensions
% that will reduce the variable number and can put things in one variable.
% If someone needs the x, y, z value individually they can use the first
% three variable and if one needs all of them, then it is good to use
% SolCentrPos.

% Mohammad Abu Thaher Chowdhury, RPI, 09/12/23

% determining the position of the maximum. It has only 'x' and 'y'
% direction as 'z' is fixed.
% [x, ~] = find(rho==maxRho);
% [~,y] = find(rho(x,:)==maxRho);
% z = length(rho)/2+1;                        % for a specific z plane

% % alternative way to find the position of the maximum density
% [x, ~, ~] = find(rho==maxRho);            % determine the position in x axis
% % determine the position in z axis
% for i = 1:length(rho(:,1,1))
%     [~,~,g1] = find(rho(x,:,i)==maxRho);
%     if g1>0
%         break
%     end
% end
% z = i;
% [~,y,~] = find(rho(x,:,z)==maxRho);

[x,y,z] = ind2sub(size(rho),find(rho==maxRho));

SolCentrPos = [x,y,z];
end