% Sensitivity of the exponential-stratification example in Figs. 3--5.
% Run from the repository root with GLOceanKit and its dependencies on the path.
% Solve modes once on a superset of the manuscript's K grid, at the two
% depths shown in Fig. 4. Every case uses the same normalized energy level.
addpath('src')
outputDirectory = fullfile('data', 'paperCutoffSensitivity');
if ~isfolder(outputDirectory), mkdir(outputDirectory); end
modalFile = fullfile(outputDirectory, 'exponentialModes.mat');

% The settings in example.mlx and the Energy distribution subsection.
latitude = 33;
D = 4000;
b = 1300;
N0 = 3*2*pi/3600;
N2 = @(z) N0^2*exp(2*z/b);
depths = [300, 2000];
zOut = -fliplr(depths).';
f = 2*7.2921e-5*sind(latitude);
g = 9.80665;
E0 = 6.3e-5*b^3*(5.2e-3)^2;
jStar = 3;
maxModes = 256;
nEVP = 768;

% Match the original 256-bin grid, including its half-sized first K.
baseK = 2*pi./logspace(6, 2, 256);
baseK(1) = baseK(1)/2;
shortK = 2*pi/500;
longK = 2*pi/50;
extensionK = baseK(end)*10.^(4/255*(1:ceil(log10(longK/baseK(end))/(4/255))));
extensionK = [extensionK(extensionK < longK), longK];
wideK = [baseK, extensionK];
allK = unique([wideK, shortK]);
settings = struct('latitude', latitude, 'D', D, 'b', b, 'N0', N0, ...
    'E0', E0, 'depths', depths, 'f', f, 'g', g, 'jStar', jStar, ...
    'maxModes', maxModes, 'nEVP', nEVP, 'allK', allK, 'baseK', baseK);

if isfile(modalFile)
    saved = load(modalFile, 'settings', 'modes');
    assert(isequaln(saved.settings, settings), 'Saved modes have different parameters.');
    modes = saved.modes;
    fprintf('Loaded %d computed wavenumbers from %s.\n', sum(modes.completed), modalFile);
else
    modes = struct('F', zeros(numel(depths), maxModes, numel(allK)), ...
        'G', zeros(numel(depths), maxModes, numel(allK)), ...
        'h', zeros(maxModes, numel(allK)), 'omega', zeros(maxModes, numel(allK)), ...
        'completed', false(size(allK)));
end

if ~all(modes.completed)
    solver = InternalModesSpectral(N2=N2, zIn=[-D;0], zOut=zOut, ...
        latitude=latitude, nModes=maxModes, nEVP=nEVP);
    solver.upperBoundary = UpperBoundary.rigidLid;
    solver.normalization = Normalization.kConstant;

    % Compare all retained modes at representative K with a more highly
    % resolved eigenproblem. Use squared structures to disregard phase signs.
    fineSolver = InternalModesSpectral(N2=N2, zIn=[-D;0], zOut=zOut, ...
        latitude=latitude, nModes=maxModes, nEVP=1024);
    fineSolver.upperBoundary = UpperBoundary.rigidLid;
    fineSolver.normalization = Normalization.kConstant;
    checkK = 2*pi./[2000e3, 100e3, 5000, 1000, 500, 100, 50];
    resolutionCheck = zeros(numel(checkK), 4);
    for i = 1:numel(checkK)
        [F,G,h,~] = solver.ModesAtWavenumber(checkK(i));
        [Ffine,Gfine,hfine,~] = fineSolver.ModesAtWavenumber(checkK(i));
        resolutionCheck(i,:) = [checkK(i), max(abs(h(:)./hfine(:)-1)), ...
            max(abs(F(:).^2-Ffine(:).^2))/max(Ffine(:).^2), ...
            max(abs(G(:).^2-Gfine(:).^2))/max(Gfine(:).^2)];
    end
    fprintf('Maximum 768 vs 1024 point differences: h %.3g, F^2 %.3g, G^2 %.3g.\n', ...
        max(resolutionCheck(:,2)), max(resolutionCheck(:,3)), max(resolutionCheck(:,4)));
    assert(all(resolutionCheck(:,2:4) < 1e-3, 'all'), ...
        'Vertical numerical resolution check failed.');
    save(fullfile(outputDirectory, 'resolutionCheck.mat'), 'resolutionCheck')

    for i = find(~modes.completed(:)).'
        [F,G,h,omega] = solver.ModesAtWavenumber(allK(i));
        assert(all(isfinite([F(:);G(:);h(:);omega(:)])) && all(h(:)>0));
        modes.F(:,:,i) = flipud(F);
        modes.G(:,:,i) = flipud(G);
        modes.h(:,i) = h(:);
        modes.omega(:,i) = omega(:);
        modes.completed(i) = true;
        if mod(i, 20)==0 || i==numel(allK)
            save(modalFile, 'settings', 'modes', '-v7.3')
            fprintf('Saved %d/%d radial wavenumbers.\n', sum(modes.completed), numel(allK));
        end
    end
end

caseNames = {'Reference','Cutoff 500 m','Cutoff 50 m','64 modes','256 modes'};
caseGrids = {baseK, [baseK(baseK<shortK), shortK], wideK, baseK, baseK};
caseModes = [128, 128, 128, 64, 256];
values = zeros(numel(caseNames)+1, numel(depths), 3);
highFrequencyVKE = zeros(numel(caseNames), numel(depths));
% Use the 50 m extension for the horizontal wavelength bands of Vladoiu et al.
bandWavelengthEdges = [2000e3, 5000, 1000, 200, 50];
bandKEdges = 2*pi./bandWavelengthEdges;
for i = 1:numel(caseNames)
    if i == 3
        [values(i,:,:), highFrequencyVKE(i,:), bandValuesNH] = nhCase(modes, allK, ...
            caseGrids{i}, caseModes(i), N2(-depths), f, g, E0, jStar, bandKEdges);
    else
        [values(i,:,:), highFrequencyVKE(i,:)] = nhCase(modes, allK, ...
            caseGrids{i}, caseModes(i), N2(-depths), f, g, E0, jStar);
    end
end

% Compare classical GM on the nominally identical (K,j) domain. Its
% mean-square WKB structures match the canonical reference in the paper.
% Evaluate the formal hydrostatic extrapolation over the full (K,j) domain.
values(end,:,:) = gmCase(baseK, 128, N2(-depths), b, N0, f, E0, jStar);
[~, bandValuesGM] = gmCase(wideK, 128, N2(-depths), b, N0, f, E0, jStar, bandKEdges);
caseNames = [caseNames, {'GM same K,j'}];
minimumWavelength = [100;500;50;100;100;100];
jMax = [caseModes,128].';
reference = values(1,:,:);
percentChange = 100*(values./reference-1);

% Values in cm^2/s^2, as in Fig. 3. Rows are experiments.
summary = table(caseNames(:), minimumWavelength, jMax, ...
    1e4*values(:,1,1), 1e4*values(:,1,2), 1e4*values(:,1,3), ...
    1e4*values(:,2,1), 1e4*values(:,2,2), 1e4*values(:,2,3), ...
    percentChange(:,1,1), percentChange(:,1,2), percentChange(:,1,3), ...
    percentChange(:,2,1), percentChange(:,2,2), percentChange(:,2,3), ...
    'VariableNames', {'Case','LambdaMin_m','jMax','HKE_300','VKE_300','PE_300', ...
    'HKE_2000','VKE_2000','PE_2000','HKE_300_pct','VKE_300_pct','PE_300_pct', ...
    'HKE_2000_pct','VKE_2000_pct','PE_2000_pct'});
disp(summary)
writetable(summary, fullfile(outputDirectory, 'sensitivity.csv'))

% Fraction of each component at each depth, normalized over the full domain.
bandValues = cat(4, bandValuesNH, bandValuesGM);
bandPercent = 100*bandValues./sum(bandValues,1);
assert(all(abs(sum(bandPercent,1)-100)<1e-10,'all'));
assert(all(abs(sum(bandValuesNH,1)-values(3,:,:))<1e-10,'all'));
nBands = numel(bandWavelengthEdges)-1;
modelNames = {'Nonhydrostatic';'GM'};
bandModels = repelem(modelNames,nBands);
bandMin = repmat(bandWavelengthEdges(2:end).',numel(modelNames),1);
bandMax = repmat(bandWavelengthEdges(1:end-1).',numel(modelNames),1);
bandEnergy = reshape(permute(1e4*bandValues,[1,4,2,3]),[],numel(depths),3);
bandFractions = reshape(permute(bandPercent,[1,4,2,3]),[],numel(depths),3);
bandSummary = table(bandModels,bandMin,bandMax, ...
    bandEnergy(:,1,1),bandEnergy(:,1,2),bandEnergy(:,1,3), ...
    bandEnergy(:,2,1),bandEnergy(:,2,2),bandEnergy(:,2,3), ...
    bandFractions(:,1,1),bandFractions(:,1,2),bandFractions(:,1,3), ...
    bandFractions(:,2,1),bandFractions(:,2,2),bandFractions(:,2,3), ...
    'VariableNames',{'Model','LambdaMin_m','LambdaMax_m','HKE_300','VKE_300','PE_300', ...
    'HKE_2000','VKE_2000','PE_2000','HKE_300_pct','VKE_300_pct','PE_300_pct', ...
    'HKE_2000_pct','VKE_2000_pct','PE_2000_pct'});
disp(bandSummary)
writetable(bandSummary,fullfile(outputDirectory,'horizontalBandContributions.csv'))
save(fullfile(outputDirectory, 'results.mat'), 'settings','summary','values', ...
    'percentChange','highFrequencyVKE','caseNames','bandWavelengthEdges','bandValues', ...
    'bandPercent','bandSummary','modelNames')
fprintf('Computed cutoff sensitivity and saved the results to %s.\n', outputDirectory);

function [values, highFrequencyVKE, bandValues] = nhCase(modes, allK, K, jMax, N2, f, g, E0, jStar, bandKEdges)
    if nargin < 10
        bandKEdges = [K(1), K(end)];
    end
    [exists, indices] = ismember(K, allK);
    assert(all(exists));
    h = modes.h(1:jMax, indices);
    omega = modes.omega(1:jMax, indices);
    F = modes.F(:,1:jMax,indices);
    G = modes.G(:,1:jMax,indices);

    % Same spectral shape and linear interpolation in (j,K) as generalSpectrum.
    Lr2 = griddedInterpolant({1:jMax,K}, g*h/f^2, 'linear', 'nearest');
    radius2 = @(k,j) Lr2(j*ones(size(k)),k);
    S = @(k,j) sqrt(radius2(k,j))./((1+k.^2.*radius2(k,j)).* ...
        (1+radius2(k,jStar)./radius2(k,j)));
    edges = [K(1), sqrt(K(1:end-1).*K(2:end)), K(end)];
    nBands = numel(bandKEdges)-1;
    energyPerBand = zeros(jMax,numel(K),nBands);
    for b = 1:nBands
        % Split bins that straddle a band boundary at the actual boundary.
        lower = max(edges(1:end-1),bandKEdges(b));
        upper = min(edges(2:end),bandKEdges(b+1));
        for i = find(upper>lower)
            for j = 1:jMax
                energyPerBand(j,i,b) = integral(@(k) S(k,j), lower(i), upper(i), ...
                    'RelTol',1e-8,'AbsTol',1e-12);
            end
        end
    end
    energyPerBand = E0*energyPerBand/sum(energyPerBand,'all');
    energy = sum(energyPerBand,3);
    assert(abs(sum(energy,'all')-E0)<1e-10*E0);

    % Evaluate the same energy coefficients as assignEnergySpectrum.
    shape = [1,jMax,numel(K)];
    HKEperEnergy = abs(F).^2.*reshape(0.5./h.*(1+f^2./omega.^2),shape);
    VKEperEnergy = abs(G).^2.*reshape(0.5*h.*K.^2,shape);
    PEperEnergy = abs(G).^2.*reshape(0.5*h.*K.^2./omega.^2,shape).*N2(:);
    bandValues = zeros(nBands,numel(N2),3);
    for b = 1:nBands
        weights = reshape(energyPerBand(:,:,b),shape);
        bandValues(b,:,:) = reshape([sum(HKEperEnergy.*weights,[2,3]), ...
            sum(VKEperEnergy.*weights,[2,3]),sum(PEperEnergy.*weights,[2,3])],1,numel(N2),3);
    end
    values = sum(bandValues,1);
    VKE = VKEperEnergy.*reshape(energy,shape);
    highFrequencyVKE = zeros(1,numel(N2));
    for d = 1:numel(N2)
        mask = omega >= 0.5*sqrt(N2(d));
        highFrequencyVKE(d) = sum(squeeze(VKE(d,:,:)).*mask,'all');
    end
end

function [values, bandValues] = gmCase(K,jMax,N2,b,N0,f,E0,jStar,bandKEdges)
    if nargin < 9
        bandKEdges = [K(1), K(end)];
    end
    % GM B(omega)H(j) transformed with the hydrostatic dispersion relation.
    % The Jacobian gives L/(1+(KL)^2); integrated factors have closed forms.
    j = 1:jMax;
    L = b*N0./(pi*f*j);
    H = (j.^2+jStar^2).^(-5/4);
    x1 = bandKEdges(1:end-1).'*L;
    x2 = bandKEdges(2:end).'*L;
    I0 = atan(x2)-atan(x1);
    I1 = 0.5*(I0+x2./(1+x2.^2)-x1./(1+x1.^2));
    Iw = f^2*(x2-x1-I0);
    normFactor = E0/sum(H.*I0,'all');
    N = sqrt(N2(:)).';
    bandValues(:,:,1) = 0.5*normFactor*sum(H.*(I0+I1),2)*N/(b*N0);
    bandValues(:,:,2) = 0.5*normFactor*sum(H.*Iw,2)./(b*N0*N);
    bandValues(:,:,3) = 0.5*normFactor*sum(H.*(I0-I1),2)*N/(b*N0);
    values = sum(bandValues,1);
end
