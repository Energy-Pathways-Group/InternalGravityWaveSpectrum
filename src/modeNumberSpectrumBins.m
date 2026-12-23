function [weights, density] = modeNumberSpectrumBins(K, omega, f, options)
% Integrate the non-hydrostatic mode-number spectrum over radial bins.
%
% At fixed mode, $$\theta=\arccos(|f|/\omega)=\arctan(K L_K^j)$$.
% Changing variables includes the Jacobian $$1/C_\omega^j$$ once.
% For $$m_k=1$$ the integral is the difference in angle at the bin edges.
% Interpolate the angle in log K on each dispersion branch.
%
% - Topic: Assign spectral energy
% - Parameter K: Increasing radial wavenumbers in radians per meter.
% - Parameter omega: Positive angular frequencies, one row per mode.
% - Parameter f: Coriolis frequency in radians per second.
% - Parameter options.jStar: Vertical mode roll-off.
% - Parameter options.slopeJ: Vertical exponent.
% - Parameter options.slopeK: Horizontal exponent.
% - Parameter options.bandEdges: Optional partition of the full radial interval.
% - Returns weights: Unit-sum energies indexed by mode, bin and band.
% - Returns density: Corresponding unit-integral density evaluated as S(K,j).

arguments
    K double {mustBeVector,mustBePositive,mustBeFinite,mustBeReal}
    omega (:,:) double {mustBeReal,mustBeFinite,mustBePositive}
    f (1,1) double {mustBeReal,mustBeFinite,mustBeNonzero}
    options.jStar (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 3
    options.slopeJ (1,1) double {mustBeReal,mustBeFinite} = 1
    options.slopeK (1,1) double {mustBeReal,mustBeFinite} = 1
    options.bandEdges double {mustBeVector,mustBeReal,mustBeFinite} = K([1,numel(K)])
end

K = K(:).';
bands = options.bandEdges(:).';
if numel(K) < 2 || any(diff(K) <= 0) || isempty(omega) || size(omega,2) ~= numel(K)
    error('IGWS:InvalidGrid','Supply at least two increasing K values and one frequency column per K.');
end
if any(omega <= abs(f),'all') || any(diff(omega,1,2) <= 0,'all')
    error('IGWS:InvalidDispersion','Each mode must have increasing frequencies above abs(f).');
end
if any(diff(bands) <= 0) || bands(1) ~= K(1) || bands(end) ~= K(end)
    error('IGWS:InvalidBandEdges','Increasing band edges must span the retained K interval.');
end

nModes = size(omega,1);
modal = (1 + ((1:nModes).'/options.jStar).^2).^(-options.slopeJ);
anglePP = pchip(log(K),acos(abs(f)./omega));
edges = [K(1),sqrt(K(1:end-1).*K(2:end)),K(end)];
power = 2*(options.slopeK-1);
weights = zeros(nModes,numel(K),numel(bands)-1);
for b = 1:numel(bands)-1
    % Intersect each bin with the band before integrating.
    active = edges(1:end-1) < bands(b+1) & edges(2:end) > bands(b);
    inside = edges(edges > bands(b) & edges < bands(b+1));
    theta = ppval(anglePP,log([bands(b),inside,bands(b+1)]));
    if power == 0
        mass = diff(theta,1,2);
    else
        mass = arrayfun(@(a,z) integral(@(x) cos(x).^power,a,z,'RelTol',1e-10,'AbsTol',0), ...
            theta(:,1:end-1),theta(:,2:end));
    end
    weights(:,active,b) = modal.*mass;
end
total = sum(weights,'all');
if ~isfinite(total) || total <= 0 || any(weights < 0,'all')
    error('IGWS:InvalidEnergy','Check the spectral exponents and dispersion grid.');
end
weights = weights/total;

if nargout > 1
    density = @(k,j) evaluateDensity(k,j,K,anglePP,modal/total,power);
end
end

function values = evaluateDensity(k,j,K,anglePP,modal,power)
% Evaluate the requested (k,j) pairs, with zero density outside the grid.
% Expand a row of wavenumbers and a column of modes to their common grid.
k = k + zeros(size(j));
values = zeros(size(k));
j = j + values;
keep = k >= K(1) & k <= K(end);
if ~any(keep,'all'), return; end
% Evaluate the interpolating polynomial and its log K derivative together.
% The coefficient rows for a single interval are ordered by vertical mode.
query = k(keep);
modes = j(keep);
x = log(query(:));
interval = discretize(x,anglePP.breaks);
dx = x - reshape(anglePP.breaks(interval),[],1);
coefficients = anglePP.coefs((interval-1)*numel(modal)+modes(:),:);
theta = coefficients(:,1);
derivative = zeros(size(theta));
for n = 2:anglePP.order
    derivative = derivative.*dx + theta;
    theta = theta.*dx + coefficients(:,n);
end
values(keep) = modal(modes(:)).*cos(theta).^power.*derivative./query(:);
end
