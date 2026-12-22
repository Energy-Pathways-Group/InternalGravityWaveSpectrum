function window = slopeStrainPhysicalWindow(z, D, k)
% Fourier bins on a uniform physical-depth window with a single sine taper.
z = z(:);
dz = diff(z);
if numel(z) < 4 || any(~isfinite(z) | z < -D | z > 0) || ...
        any(dz <= 0) || any(abs(dz-dz(1)) > 1e-8*dz(1))
    error('SlopeStrain:InvalidPhysicalWindow', ...
        'physicalZ must contain at least four uniformly spaced, increasing depths in [-D,0].');
end
n = numel(z);
taper = sin(pi*(1:n).'/(n+1));
taper = taper/sqrt(mean(taper.^2));
deltaKz = 2*pi/(n*dz(1));
window = struct('z', z, 'k', k(:).', 'kz', (0:floor(n/2)).'*deltaKz, ...
    'deltaKz', deltaKz, 'binPower', @(profile) physicalBinPower(profile, taper));
end

function power = physicalBinPower(profile, taper)
n = numel(taper);
depthMean = mean(profile, 1);
amplitude = fft((profile-depthMean).*taper, [], 1)/n;
power = 2*abs(amplitude(1:floor(n/2)+1,:)).^2;
if mod(n,2) == 0
    power(end,:) = power(end,:)/2; % the Nyquist bin has no negative partner
end
% As in Vladoiu et al., analyze the untapered depth mean separately from
% the nonzero physical wavenumbers of the tapered, demeaned profile.
power(1,:) = abs(depthMean).^2;
end
