function [x,y,z] = findpstn_ptntl(V, minPtntl)

% [X, Y, Z] = FINDPSTN_PTNTL(V, minPtntl)
% minPtntl is the minimum potential of the snap in the specific plane or 
% whole data. V is the potential of the snap. 
% X, Y , and Z is the position of this minimum potential in the snap
% at x, y and z axies.

% Mohammad Abu Thaher Chowdhury, RPI, 09/18/23

% determining the position of the maximum. It has only 'x' and 'y'
% direction as 'z' is fixed.
% [x, ~] = find(rho==maxRho);
% [~,y] = find(rho(x,:)==maxRho);
% z = length(rho)/2+1;                        % for a specific z plane

% alternative way to find the position of the maximum density
[x, ~, ~] = find(V==minPtntl);

for i = 1:length(V(:,1,1))
    [~,~,g1] = find(V(x,:,i)==minPtntl);
    if g1>0
        break
    end
end
z = i;

[~,y,~] = find(V(x,:,z)==minPtntl);
 
end