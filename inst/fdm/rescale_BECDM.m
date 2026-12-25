function out = rescale_BECDM(scaling, factor, varargin)
% RESCALE_BECDM  Scaling symmetries of the Schroedinger-Poisson system,
% Mocz et al. (2017, BECDM I), Eqs. 16-19.
%
%   out = rescale_BECDM('lambda', 26, 'x', x, 'rho', rho, 'M', M)
%   out = rescale_BECDM('alpha', 2, 'psi', psi, 't', t, 'Inverse', true)
%
% scaling : 'lambda' (Eqs. 16, 17) or 'alpha' (Eqs. 18, 19)
% factor  : positive scalar
% Properties (name, value pairs; any subset):
%   'x' position   't' time   'V' potential   'psi' wavefunction
%   'rho' density  'v' velocity (derived, v = x/t)
%   'M' mass       'E' energy 'L' angular momentum
% Option:
%   'Inverse' false (default) : hatted quantity -> quantity, as written in the paper
%                               (q = factor^p * qhat)
%             true            : quantity -> hatted quantity (qhat = factor^(-p) * q)
%
% Returns a struct with one field per requested property. If a single
% property is requested, the rescaled array is returned directly.

props = {'x','t','V','psi','rho','v','M','E','L'};
switch lower(scaling)
    case 'lambda'            %  x     t    V   psi  rho   v   M   E   L
        p = [ -1   -2    2    2    4    1   1   3   1];
    case 'alpha'
        p = [  0    1   -2   -1   -2   -1  -2  -4  -3];
    otherwise
        error('scaling must be ''lambda'' or ''alpha''.');
end
validateattributes(factor, {'numeric'}, {'scalar','positive','finite'});

inverse = false;
keep = true(size(varargin));
for i = 1:2:numel(varargin)-1
    if strcmpi(varargin{i}, 'Inverse')
        inverse = logical(varargin{i+1});
        keep(i:i+1) = false;
    end
end
args = varargin(keep);
if isempty(args) || mod(numel(args), 2) ~= 0
    error('Provide property/value pairs, e.g. ''rho'', rho.');
end

sgn = 1 - 2*inverse;
out = struct();
for i = 1:2:numel(args)
    name = args{i};
    idx  = find(strcmp(name, props), 1);
    if isempty(idx)
        error('Unknown property "%s". Valid: %s.', name, strjoin(props, ', '));
    end
    out.(name) = factor.^(sgn*p(idx)) .* args{i+1};
end

if numel(args) == 2
    out = out.(args{1});
end
end