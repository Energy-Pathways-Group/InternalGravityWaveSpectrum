function [N, zGrid, integralN, maximumN] = slopeStrainStratification(N2, D)
% Sample the positive buoyancy frequency and integrate from the bottom.
N = @(z) evaluateN(N2, z);
zGrid = linspace(-D, 0, 8193).';
NGrid = N(zGrid);
integralN = cumtrapz(zGrid, NGrid);
maximumN = max(NGrid);
end

function N = evaluateN(N2, z)
values = N2(z);
if isscalar(values)
    values = repmat(values, size(z));
elseif numel(values) == numel(z)
    values = reshape(values, size(z));
else
    error('SlopeStrain:InvalidStratification', 'N2 must return one value per depth.');
end
if ~isreal(values) || any(~isfinite(values(:)) | values(:) <= 0)
    error('SlopeStrain:InvalidStratification', 'N2 must be positive and finite throughout the column.');
end
N = sqrt(values);
end
