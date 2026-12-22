function binned = binHorizontalSpectrum(spectrum, edges)
% Average horizontal spectral densities over wavenumber bins.
% The input spectrum and bin edges use angular wavenumber (rad/m).
% Each bin stores its integrated variance divided by its linear width.
k = spectrum.k(:).';
edges = edges(:).';
validateattributes(edges, {'double'}, {'finite', 'positive', 'increasing'});
if numel(edges) < 2 || edges(1) < k(1) || edges(end) > k(end)
    error('SlopeStrain:InvalidHorizontalBins', 'Bin edges must lie within the spectrum grid.');
end

binned = struct('k', sqrt(edges(1:end-1).*edges(2:end)), ...
    'edges', edges, 'labels', {spectrum.labels});
for quantity = {'slope', 'strain'}
    name = quantity{1};
    density = spectrum.(name);
    averages = zeros(size(density, 1), numel(edges)-1);
    for i = 1:numel(edges)-1
        lo = edges(i);
        hi = edges(i+1);
        integrationK = [lo, k(k > lo & k < hi), hi];
        binDensity = interp1(k, density.', integrationK).';
        averages(:, i) = trapz(integrationK, binDensity, 2)/(hi-lo);
    end
    binned.(name) = averages;
end
end
