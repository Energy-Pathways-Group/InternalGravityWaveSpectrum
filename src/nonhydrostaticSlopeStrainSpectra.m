function spectra = nonhydrostaticSlopeStrainSpectra(igw, z, options)
%NONHYDROSTATICSLOPESTRAINSPECTRA Diagnostics for an assigned wave spectrum.
% spectra = nonhydrostaticSlopeStrainSpectra(igw,z) uses the energy already
% assigned to each horizontal bin and vertical mode in igw. It does not
% change the object, assign energy, or renormalize the retained wave field.
%
% radial and towed have one row per requested depth and one column per K
% or k. The transect grid defaults to the model's radial grid. The vertical
% result uses the stretched coordinate and contains the column-integrated
% densities Lxi*E_<N*eta_x^2> and Lxi*E_<eta_z^2/N>, including the cosine
% zero bin. All densities are per unit angular wavenumber [rad/m].
% Set b for the stretched column length, nMax for the highest Fourier
% harmonic, and nXiIntervals to refine integration of the projections.
% Set physicalZ to a uniform depth window and optionally physicalK to its
% transect grid. physical.slope and physical.strain are power per rad/m
% in k and per discrete kz bin (rows). The zero row is the depth mean.
% Set stretchedK to a transect grid for joint stretched slope and strain.
% Its matrices are densities per angular m (rows) and k (columns), with
% the same column integration and weights as the vertical result.

arguments
    igw (1,1) InternalGravityWaveSpectrum
    z double {mustBeVector,mustBeNonempty,mustBeFinite,mustBeReal}
    options.k double {mustBeFinite,mustBePositive} = []
    options.physicalZ double {mustBeFinite,mustBeReal} = []
    options.physicalK double {mustBeFinite,mustBePositive} = []
    options.stretchedK double {mustBeFinite,mustBePositive} = []
    options.b (1,1) double {mustBeFinite,mustBePositive} = 1300
    options.nMax (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
    options.nXiIntervals (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
end

binEnergy = igw.TE;
if isempty(binEnergy)
    error('SlopeStrain:UnassignedEnergy', 'Call assignEnergySpectrum before computing diagnostics.');
end
if ~isequal(size(binEnergy), [igw.nModes, igw.nK]) || ~isreal(binEnergy) || ...
        any(~isfinite(binEnergy(:)) | binEnergy(:) < 0)
    error('SlopeStrain:InvalidBinEnergy', 'Assigned energy must be finite and nonnegative on the mode and K grid.');
end
z = z(:);
if any(z < -igw.Lz | z > 0)
    error('SlopeStrain:DepthOutOfRange', 'Depths must be between -D and 0.');
end
K = igw.KRadialLog(:).';
k = options.k(:).';
if isempty(k), k = K; end
edges = [K(1), sqrt(K(1:end-1).*K(2:end)), K(end)];
deltaK = igw.dKLog();

[N, zGrid, integralN] = slopeStrainStratification(igw.N2, igw.Lz);
Lxi = integralN(end);
nMax = options.nMax;
if nMax == 0, nMax = 2*igw.nModes; end
nIntervals = options.nXiIntervals;
if nIntervals == 0, nIntervals = max(1024, 8*max(nMax, igw.nModes)); end
if nIntervals < 4*max(nMax, igw.nModes)
    error('SlopeStrain:UnderresolvedProjection', ...
        'nXiIntervals must be at least four times the larger of nMax and the number of modes.');
end
n = 0:nMax;
deltaM = pi/options.b;
xiFraction = linspace(0, 1, nIntervals+1).';
zXi = interp1(integralN/Lxi, zGrid, xiFraction, 'pchip');
sqrtN = sqrt(N(zXi));

% Trapezoidal weights for d(xi)/b. Keep the unpaired cosine zero bin.
trapezoid = ones(nIntervals+1, 1)/nIntervals;
trapezoid([1, end]) = trapezoid([1, end])/2;
sinBasis = (sin(pi*xiFraction*n).*trapezoid).';
cosBasis = (cos(pi*xiFraction*n).*trapezoid).';
projectionScale = (2 - (n == 0))*Lxi/deltaM;

physicalZ = [];
if ~isempty(options.physicalZ)
    physicalK = options.physicalK;
    if isempty(physicalK), physicalK = k; end
    window = slopeStrainPhysicalWindow(options.physicalZ, igw.Lz, physicalK);
    physicalZ = window.z;
    physicalEta = zeros(numel(window.kz), igw.nK);
    physicalStrain = physicalEta;
end

% Native output nodes can coincide with zeros of a retained mode. Evaluate
% the same kConstant rigid-lid modes on the union of the requested grids.
[zOut, ~, zIndices] = unique([z; zXi; physicalZ]);
radialIndices = zIndices(1:numel(z));
verticalIndices = zIndices(numel(z)+(1:numel(zXi)));
physicalIndices = zIndices(numel(z)+numel(zXi)+1:end);
etaDensity = zeros(numel(z), igw.nK);
strainDensity = etaDensity;
verticalSlope = zeros(size(n));
verticalStrain = verticalSlope;
stretchedK = options.stretchedK(:).';
if ~isempty(stretchedK)
    stretchedEta = zeros(numel(n), igw.nK);
    stretchedStrain = stretchedEta;
end
activeBins = find(any(binEnergy > 0, 1));
if ~isempty(activeBins)
    solver = InternalModesWKBSpectral(N2=igw.N2, zIn=[-igw.Lz; 0], zOut=zOut, ...
        latitude=igw.latitude, nModes=igw.nModes);
    solver.upperBoundary = UpperBoundary.rigidLid;
    solver.normalization = Normalization.kConstant;
    refinedSolver = [];

    for a = activeBins(:).'
        modeSolver = solver;
        if ~isempty(igw.nEVPAtK) && igw.nEVPAtK(a) ~= solver.nEVP
            if isempty(refinedSolver) || refinedSolver.nEVP ~= igw.nEVPAtK(a)
                refinedSolver = InternalModesWKBSpectral(N2=igw.N2, zIn=[-igw.Lz; 0], zOut=zOut, ...
                    latitude=igw.latitude, nModes=igw.nModes, nEVP=igw.nEVPAtK(a));
                refinedSolver.upperBoundary = UpperBoundary.rigidLid;
                refinedSolver.normalization = Normalization.kConstant;
            end
            modeSolver = refinedSolver;
        end
        [F, G, h, omega] = modeSolver.ModesAtWavenumber(K(a));
        h = h(:);
        omega = omega(:);
        assignedH = igw.h(:, a);
        assignedOmega = igw.omega(:, a);
        if any(~isfinite(h) | h <= 0 | ~isfinite(omega) | omega <= 0) || ...
                any(abs(h - assignedH) > 1e-6*abs(assignedH)) || ...
                any(abs(omega - assignedOmega) > 1e-6*abs(assignedOmega))
            error('SlopeStrain:ModeMismatch', ...
                'Re-evaluated modes do not match the assigned eigendepths and frequencies at K bin %d.', a);
        end

        % (1-f^2/omega^2)/g = h*K^2/omega^2 by dispersion. Use the
        % latter to avoid cancellation near the inertial frequency.
        etaWeight = binEnergy(:, a).*h.*(K(a)./omega).^2;
        Gz = F./h.';

        % Equations (15d-e) use energy density per radial bin width.
        etaDensity(:, a) = abs(G(radialIndices, :)).^2*(etaWeight/deltaK(a));
        strainDensity(:, a) = abs(Gz(radialIndices, :)).^2*(etaWeight/deltaK(a));

        if ~isempty(physicalZ)
            % Modal powers add, so project each profile before summing.
            physicalEta(:, a) = window.binPower(G(physicalIndices, :))*(etaWeight/deltaK(a));
            physicalStrain(:, a) = window.binPower(Gz(physicalIndices, :))*(etaWeight/deltaK(a));
        end

        % Equations (18) and (19d-e) use integrated bin energy. Square
        % each projection before adding the powers of uncorrelated modes.
        projectedG = sinBasis*(sqrtN.*G(verticalIndices, :));
        projectedGz = cosBasis*(Gz(verticalIndices, :)./sqrtN);
        etaPower = projectionScale.'.*(abs(projectedG).^2*etaWeight);
        strainPower = projectionScale.'.*(abs(projectedGz).^2*etaWeight);
        verticalSlope = verticalSlope + etaPower.'*K(a)^2/2;
        verticalStrain = verticalStrain + strainPower.';
        if ~isempty(stretchedK)
            stretchedEta(:,a) = etaPower/deltaK(a);
            stretchedStrain(:,a) = strainPower/deltaK(a);
        end
    end
end

spectra.radial = struct('K', K, 'z', z, 'slope', etaDensity.*(K.^2/2), 'strain', strainDensity);
[slope, strain] = projectSlopeStrainTransect(@radialInBins, edges, k, numel(z));
spectra.towed = struct('k', k, 'z', z, 'slope', slope, 'strain', strain);
spectra.vertical = struct('m', n*deltaM, 'deltaM', deltaM, 'Lxi', Lxi, ...
    'slope', verticalSlope, 'strain', verticalStrain);

if ~isempty(stretchedK)
    [slope, strain] = projectSlopeStrainTransect(@stretchedRadialInBins, edges, stretchedK, numel(n));
    spectra.stretched = struct('k', stretchedK, 'm', spectra.vertical.m, 'deltaM', deltaM, ...
        'slope', slope, 'strain', strain);
end

if ~isempty(physicalZ)
    [slope, strain] = projectSlopeStrainTransect(@physicalRadialInBins, edges, window.k, numel(window.kz));
    spectra.physical = struct('z', window.z, 'k', window.k, 'kz', window.kz, ...
        'deltaKz', window.deltaKz, 'slope', slope, 'strain', strain);
end

    function [eta, strainAtK] = radialInBins(Kq)
        [eta, strainAtK] = selectBins(Kq, etaDensity, strainDensity);
    end

    function [eta, strainAtK] = physicalRadialInBins(Kq)
        [eta, strainAtK] = selectBins(Kq, physicalEta, physicalStrain);
    end

    function [eta, strainAtK] = stretchedRadialInBins(Kq)
        [eta, strainAtK] = selectBins(Kq, stretchedEta, stretchedStrain);
    end

    function [eta, strainAtK] = selectBins(Kq, etaBins, strainBins)
        bins = discretize(Kq, edges);
        valid = ~isnan(bins);
        eta = zeros(size(etaBins, 1), numel(Kq));
        strainAtK = eta;
        eta(:, valid) = etaBins(:, bins(valid));
        strainAtK(:, valid) = strainBins(:, bins(valid));
    end
end
