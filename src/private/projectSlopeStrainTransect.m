function [slope, strain] = projectSlopeStrainTransect(radial, edges, k, nDepths)
% Project radial displacement and strain densities using K = k*cosh(t).
% Each quadrature interval stays inside one continuous piece of the density.
nodes = [-0.9602898564975363; -0.7966664774136267; -0.5255324099163290; ...
    -0.1834346424956498; 0.1834346424956498; 0.5255324099163290; ...
     0.7966664774136267; 0.9602898564975363];
weights = [0.1012285362903763; 0.2223810344533745; 0.3137066458778873; ...
    0.3626837833783620; 0.3626837833783620; 0.3137066458778873; ...
    0.2223810344533745; 0.1012285362903763];
edges = unique(edges(:).');
slope = zeros(nDepths, numel(k));
strain = slope;

for i = find(k < edges(end))
    ki = k(i);
    t = acosh([max(ki, edges(1)), edges(edges > max(ki, edges(1)))] / ki);
    t = unique([t, linspace(t(1), t(end), max(2, ceil(t(end)-t(1))+1))]);
    halfWidth = diff(t) / 2;
    center = t(1:end-1) + halfWidth;
    K = ki * cosh(center + nodes * halfWidth);
    quadratureWeights = weights * halfWidth;
    [displacementDensity, strainDensity] = radial(K(:).');
    slope(:, i) = (2*ki^2/pi) * (displacementDensity * quadratureWeights(:));
    strain(:, i) = (2/pi) * (strainDensity * quadratureWeights(:));
end
end
