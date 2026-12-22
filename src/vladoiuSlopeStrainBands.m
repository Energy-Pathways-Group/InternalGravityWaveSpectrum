function bands = vladoiuSlopeStrainBands(physical, stretched)
%VLADOIUSLOPESTRAINBANDS Marginal spectra in the bands of Figs. 8 and 10.
% The input is the physical output of either slope/strain calculator on
% the 48 m depth window.
% Horizontal output is per unit angular k; vertical output is per unit
% angular kz. Row 1 of the input represents the separate depth mean.
% Pass the joint stretched output as a second input to integrate the same
% horizontal bands on the stretched grid m, retaining its zero bin.

[k, kIndices] = unique(physical.k(:).', 'stable');
kz = physical.kz(:);
kzCpm = kz/(2*pi);
resolved = kzCpm > 0 & kzCpm <= 1/2 + eps(1/2);
depthMean = kz == 0;
verticalMasks = [depthMean | resolved, depthMean, resolved, ...
    resolved & kzCpm <= 1/10, resolved & kzCpm > 1/10];

if nargin == 1
    vertical = physical;
    verticalRows = resolved;
    verticalScale = 1/physical.deltaKz;
    bands.vertical.kz = kz(resolved).';
else
    vertical = stretched;
    verticalRows = true(size(stretched.m));
    verticalScale = 1;
    bands.vertical.m = stretched.m(:).';
end
[kVertical, verticalKIndices] = unique(vertical.k(:).', 'stable');

% TCTD3 resolves horizontal wavelengths from 50 m to 5 km. Its total
% vertical spectrum is over that interval, as are the three sub-bands.
limits = 2*pi*[1/5000, 1/50; 1/200, 1/50; 1/1000, 1/200; 1/5000, 1/1000];
lowerLimit = min(limits(:,1));
upperLimit = max(limits(:,2));
if any(diff(kVertical) <= 0) || kVertical(1) > lowerLimit+4*eps(lowerLimit) || ...
        kVertical(end) < upperLimit-4*eps(upperLimit)
    error('SlopeStrain:IncompleteTransectGrid', ...
        'The increasing transect grid must cover wavelengths from 50 m to 5 km.');
end

bands.horizontal.k = k;
bands.horizontal.labels = {'\lambda_z > 2 m', '\lambda_z > 48 m', ...
    '2 < \lambda_z < 48 m', '10 < \lambda_z < 48 m', '2 < \lambda_z < 10 m'};
bands.vertical.labels = {'50 m < \lambda_x < 5 km', '50 < \lambda_x < 200 m', ...
    '200 m < \lambda_x < 1 km', '1 < \lambda_x < 5 km'};
for quantity = {'slope', 'strain'}
    name = quantity{1};
    density = physical.(name)(:,kIndices);
    bands.horizontal.(name) = double(verticalMasks).'*density;
    verticalDensity = verticalScale*vertical.(name)(verticalRows,verticalKIndices);
    integrated = zeros(size(limits,1), size(verticalDensity,1));
    for i = 1:size(limits,1)
        lo = max(limits(i,1), kVertical(1));
        hi = min(limits(i,2), kVertical(end));
        integrationK = [lo, kVertical(kVertical > lo & kVertical < hi), hi];
        bandDensity = interp1(kVertical, verticalDensity.', integrationK).';
        integrated(i,:) = trapz(integrationK, bandDensity, 2).';
    end
    bands.vertical.(name) = integrated;
end
end
