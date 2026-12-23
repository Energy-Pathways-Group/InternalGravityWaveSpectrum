%% Vertical Mode Atlas stratification near the Vladoiu et al. survey
% Requires the mode solver and its dependencies. The default data source is
% VerticalModeAtlas. For restricted runs, restrictedRadialOptions.profile
% can instead supply z, N2, latitude and longitude for the survey cell.
% From the repository root, run the text script explicitly:
%   addpath('src'); eval(fileread('src/Example/example.m'));
% Set useHybridStratification = true for the digitized EM-APEX/atlas profile.
% MATLAB's run() gives precedence to the co-located example.mlx.
% Set atlasFile before running to use a different atlas NetCDF path.
% Run exampleRestrictedRadial.m for a cached comparison on a custom radial grid.

if ~exist('restrictedRadialRun', 'var')
    restrictedRadialRun = false;
end

if restrictedRadialRun && exist('restrictedRadialOptions','var') && isfield(restrictedRadialOptions,'profile')
    surveyProfile = restrictedRadialOptions.profile;
    latitude = surveyProfile.latitude;
    longitude = surveyProfile.longitude;
    atlasN2 = surveyProfile.N2;
    atlasZ = surveyProfile.z;
else
    if ~exist('atlasFile', 'var')
        atlasFile = fullfile('..', '..', 'EnergyVariability', 'VerticalModeAtlas', 'VerticalModeAtlas-01.nc');
    end
    atlas = VerticalModeAtlas(atlasFile);
    targetLatitude = 33 + 10/60;
    targetLongitude = -(126 + 25/60);
    [~, latitudeIndex] = min(abs(atlas.latitude-targetLatitude));
    [~, longitudeIndex] = min(abs(mod(atlas.longitude-targetLongitude+180, 360)-180));
    latitude = atlas.latitude(latitudeIndex);
    atlasLongitude = atlas.longitude(longitudeIndex);
    longitude = mod(atlasLongitude+180, 360)-180;
    [atlasN2, atlasZ] = atlas.N2(latitude, atlasLongitude);
end
D = -min(atlasZ);
atlasN2AtZ = @(z) interp1(atlasZ, atlasN2, z, 'linear', 'extrap');
N2 = atlasN2AtZ;
stratificationName = 'Vertical Mode Atlas';
maxProfileN2 = max(atlasN2);
profileZoomDepth = 200;
if ~exist('useHybridStratification', 'var')
    useHybridStratification = false;
end
if useHybridStratification
    % Visible green EM-APEX means digitized on the log N^2 axis of
    % Vladoiu et al. (2022), Fig. 3d. Occluded markers are left out.
    observedProfile = readtable(fullfile('src', 'Example', 'vladoiuFig3dEMAPEX.csv'));
    observedDepth = observedProfile.depth_m;
    observedN2 = observedProfile.N2_s_minus_2;
    transitionDepth = [200, 300];
    % Interpolate log(N^2) with a shape-preserving cubic and hold the
    % endpoint values outside the observed depth range.
    observedLogN2 = pchip(observedDepth, log(observedN2));
    clampedDepth = @(z) min(max(-z, observedDepth(1)), observedDepth(end));
    floatN2 = @(z) exp(ppval(observedLogN2, clampedDepth(z)));
    % Smoothstep weights transition to the atlas between 200 and 300 m.
    blend = @(z) min(max((-z-transitionDepth(1))/diff(transitionDepth), 0), 1);
    atlasWeight = @(z) blend(z).^2.*(3-2*blend(z));
    N2 = @(z) (1-atlasWeight(z)).*floatN2(z) + atlasWeight(z).*atlasN2AtZ(z);
    stratificationName = 'EM-APEX + Vertical Mode Atlas';
    maxProfileN2 = max(maxProfileN2, max(observedN2));
    profileZoomDepth = 350;
end

physicalDepthLimits = [69, 117];
stratificationFigure = figure('Color', 'w', 'Name', stratificationName, ...
    'NumberTitle', 'off', 'Units', 'pixels', 'Position', [100, 100, 730, 490]);
profileLayout = tiledlayout(stratificationFigure, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(profileLayout, sprintf('%s at %.2f°N, %.2f°W', stratificationName, latitude, abs(longitude)));
profileDepths = {linspace(0, D, 1500), linspace(0, profileZoomDepth, 801)};
profileTitles = {'Full water column', sprintf('Upper %g m', profileZoomDepth)};
buoyancyFrequency = @(depth) sqrt(N2(-depth))*86400/(2*pi);
frequencyLimit = 1.08*sqrt(maxProfileN2)*86400/(2*pi);
for iProfile = 1:numel(profileDepths)
    profileAxis = nexttile(profileLayout);
    profileDepth = profileDepths{iProfile};
    hold(profileAxis, 'on')
    if iProfile == 2
        windowPatch = patch(profileAxis, [0 frequencyLimit frequencyLimit 0], ...
            physicalDepthLimits([1 1 2 2]), [0.82 0.89 0.96], 'EdgeColor', 'none');
    end
    profileLine = plot(profileAxis, buoyancyFrequency(profileDepth), profileDepth, ...
        'LineWidth', 1.6, 'Color', [0.10 0.29 0.48]);
    if iProfile == 2 && useHybridStratification
        atlasLine = plot(profileAxis, sqrt(atlasN2AtZ(-profileDepth))*86400/(2*pi), profileDepth, ...
            '--', 'LineWidth', 1.4, 'Color', [0.4 0.4 0.4]);
        floatPoints = plot(profileAxis, sqrt(observedN2)*86400/(2*pi), observedDepth, ...
            '.', 'MarkerSize', 9, 'Color', [0.0 0.45 0.25]);
        profileLegend = legend(profileAxis, [profileLine, atlasLine, floatPoints, windowPatch], ...
            {'Hybrid profile', 'Atlas climatology', 'Digitized EM-APEX', '69–117 m spectral window'}, ...
            'Orientation', 'horizontal', 'NumColumns', 2);
        profileLegend.Layout.Tile = 'south';
    elseif iProfile == 2
        legend(profileAxis, windowPatch, '69–117 m spectral window', ...
            'Location', 'southeast', 'AutoUpdate', 'off')
    end
    set(profileAxis, 'YDir', 'reverse', 'Box', 'on', 'Layer', 'top', ...
        'FontName', 'Times New Roman', 'FontSize', 12);
    xlim(profileAxis, [0 frequencyLimit])
    ylim(profileAxis, [0 profileDepth(end)])
    grid(profileAxis, 'on')
    xlabel(profileAxis, 'Buoyancy frequency N (cycles/day)')
    ylabel(profileAxis, 'Depth (m)')
    title(profileAxis, profileTitles{iProfile})
end

%% Hydrostatic GM and nonhydrostatic slope and strain spectra
b = 1300;
N0 = 3*2*pi/3600; % GM reference parameter, independent of the atlas surface value
% Use the same mode-number dependence in the two spectra.
jStar = 3;
slopeJ = 1;
depths = [-300; -2000];
nModes = 200;
nK = 256;
requestedK = [];
gmBinsPerDecade = 0;
if restrictedRadialRun
    if ~exist('restrictedRadialOptions', 'var')
        restrictedRadialOptions = struct('nModes', 128, 'nK', 300, ...
            'wavelengthLimits', [10, 100e3], 'displayWavelengthLimits', [50, 100e3], ...
            'gmBinsPerDecade', 10);
    end
    nModes = restrictedRadialOptions.nModes;
    nK = restrictedRadialOptions.nK;
    radialWavelengthLimits = restrictedRadialOptions.wavelengthLimits;
    displayWavelengthLimits = radialWavelengthLimits;
    if isfield(restrictedRadialOptions, 'displayWavelengthLimits')
        displayWavelengthLimits = restrictedRadialOptions.displayWavelengthLimits;
    end
    if isfield(restrictedRadialOptions, 'gmBinsPerDecade')
        gmBinsPerDecade = restrictedRadialOptions.gmBinsPerDecade;
        validateattributes(gmBinsPerDecade, {'numeric'}, {'scalar', 'integer', 'nonnegative'});
    end
    requestedK = 2*pi*logspace(log10(1/radialWavelengthLimits(2)), ...
        log10(1/radialWavelengthLimits(1)), nK);
    runName = sprintf('slopeStrainHorizontalComparisonAtlasTwoBands_K%gkm_%gm_nK%d_nJ%d', ...
        radialWavelengthLimits(2)/1000, radialWavelengthLimits(1), nK, nModes);
    if useHybridStratification
        runName = strrep(runName, 'Atlas', 'Hybrid');
    end
    modeDirectory = fullfile('data', 'WKB', runName);
    % Reuse the mode solve, but keep the earlier GM exponent's spectra separate.
    cacheDirectory = fullfile(modeDirectory, 'modeNumber', sprintf('GM_mj%g', slopeJ));
    if ~isfolder(cacheDirectory), mkdir(cacheDirectory); end
    modelFile = fullfile(modeDirectory, 'model.mat');
    spectraFile = fullfile(cacheDirectory, 'spectra.mat');
    runInfo = struct('KRadial', requestedK, 'nModes', nModes, 'nK', nK, ...
        'latitude', latitude, 'longitude', longitude, 'D', D, ...
        'atlasZ', atlasZ, 'N2', N2(atlasZ), 'physicalDepthLimits', physicalDepthLimits, ...
        'b', b, 'N0', N0, 'spectralParameters', [jStar, slopeJ, 1, 1]);
end

if restrictedRadialRun && isfile(spectraFile)
    cached = load(spectraFile, 'runInfo', 'gm', 'nh', 'K');
    assert(isequaln(cached.runInfo, runInfo), 'Cached spectra use different parameters.');
    gm = cached.gm;
    nh = cached.nh;
    K = cached.K;
    fprintf('Loaded spectra from %s\n', spectraFile);
else
    if restrictedRadialRun && isfile(modelFile)
        cached = load(modelFile, 'igw', 'runInfo');
        assert(isequaln(cached.runInfo, runInfo), 'Cached model uses different parameters.');
        igw = cached.igw;
        clear cached
    else
        fprintf('Solving modes for %d radial wavenumbers and %d vertical modes.\n', nK, nModes);
        igw = InternalGravityWaveSpectrum(N2, D, nModes=nModes, nK=nK, ...
            latitude=latitude, KRadial=requestedK);
        if restrictedRadialRun
            save(modelFile, 'igw', 'runInfo', '-v7.3')
            fprintf('Saved modes to %s\n', modelFile);
        end
    end

    % A saved model may still contain the previous radius-weighted energies.
    [~,binEnergy] = igw.generalSpectrum(j_star=jStar, slope_j=slopeJ, slope_k=1, A=1);
    igw.assignEnergySpectrum(binEnergy);
    assert(abs(sum(igw.TE,'all')/igw.E-1) < 1e-12,'Energy normalization failed.');
    K = igw.KRadialLog;
    k = logspace(log10(K(1)/10), log10(K(end)), numel(K));
    omegaMax = sqrt(igw.N2max);
%%
% Vladoiu et al. (2022), Figs. 8 and 10. Forty-eight 1 m cells within
% 69-117 m yield positive physical kz from 1/48 to 1/2 cpm. The point
% spectrum at 100 m is separate from the banded window spectra.
% The paired comparisons use the paper's k_x bands in stretched or physical depth.
    physicalZ = (-physicalDepthLimits(2)+0.5:-physicalDepthLimits(1)-0.5).';
    pointDepth = -100;
    shortestPaperWavelength = 50;
    if restrictedRadialRun
        shortestPaperWavelength = min(shortestPaperWavelength, radialWavelengthLimits(1));
    end
    nPaperK = 1+ceil(319*log10(250e3/shortestPaperWavelength)/log10(250e3/50));
    paperK = unique(2*pi*[logspace(log10(1/250e3), log10(1/shortestPaperWavelength), nPaperK), ...
        1./[250e3, 5000, 1000, 200, 50]]);
    if restrictedRadialRun
        paperK = unique([paperK, requestedK([1, end])]);
    end
    evaluationDepths = [depths; pointDepth];
    fprintf('Calculating GM and nonhydrostatic slope and strain spectra.\n');
    gm = gmSlopeStrainSpectra(N2, D, igw.f0, K, evaluationDepths, igw.E, ...
        k=k, b=b, N0=N0, jStar=jStar, slopeJ=slopeJ, jMax=igw.nModes, omegaMax=omegaMax, ...
        physicalZ=physicalZ, physicalK=paperK, stretchedK=paperK);
    nh = nonhydrostaticSlopeStrainSpectra(igw, evaluationDepths, k=k, b=b, ...
        physicalZ=physicalZ, physicalK=paperK, stretchedK=paperK);
    if restrictedRadialRun
        save(spectraFile, 'gm', 'nh', 'K', 'runInfo', '-v7.3')
        fprintf('Saved spectra to %s\n', spectraFile);
    end
end
paperSpectra = {vladoiuSlopeStrainBands(gm.physical, gm.stretched), ...
    vladoiuSlopeStrainBands(nh.physical, nh.stretched)};

if gmBinsPerDecade > 0
    gmHorizontal = paperSpectra{1}.horizontal;
    gmLimits = gmHorizontal.k([1, end]);
    nBins = ceil(gmBinsPerDecade*log10(gmLimits(2)/gmLimits(1)));
    gmBinEdges = logspace(log10(gmLimits(1)), log10(gmLimits(2)), nBins+1);
    gmBinEdges([1, end]) = gmLimits;
    gmBinnedHorizontal = binHorizontalSpectrum(gmHorizontal, gmBinEdges);
    binnedFigureName = sprintf('%s_GMBinned%dperDecade', runName, gmBinsPerDecade);
    save(fullfile(cacheDirectory, [binnedFigureName, '.mat']), ...
        'gmBinnedHorizontal', 'gmBinsPerDecade')
end

%% Paper-style figures with wavenumber below and wavelength above
physicalPaperSpectra = {vladoiuSlopeStrainBands(gm.physical), ...
    vladoiuSlopeStrainBands(nh.physical)};
domains = {'towed', 'vertical'};
axisNames = {'k', 'm'};
axisLabels = {'$k_x\; (\mathrm{cpm})$', '$k_z\; (\mathrm{cpm},\;\mathrm{stretched})$'};
quantities = {'slope', 'strain'};
figureNames = {'Slope spectra', 'Strain spectra', ...
    'Slope in Vladoiu Fig. 8 bands', 'Strain in Vladoiu Fig. 10 bands', ...
    'Horizontal slope and vertical strain versus horizontal wavenumber', ...
    'Vladoiu Fig. 8 comparison: slope in physical depth', ...
    'Vladoiu Fig. 10 comparison: strain in physical depth'};
horizontalStackIndex = 2*numel(quantities)+1;
panelLabels = {'(a)', '(b)'};
horizontalPanelLabels = {'(a) Horizontal slope', '(b) Vertical strain'};
horizontalPanelLabelX = [0.975, 0.025];
horizontalPanelLabelAlignments = {'right', 'left'};
horizontalPanelFontSize = 12;
horizontalReferenceFontSize = 12;
if restrictedRadialRun
    horizontalPanelFontSize = 16;
    horizontalReferenceFontSize = 18;
end
horizontalYExponents = [-7, 1; -4, 4];
horizontalReferenceExponents = {3/4, [-2, -4/3]};
horizontalReferenceLabels = {{'$k_x^{3/4}$'}, {'$k_x^{-2}$', '$k_x^{-4/3}$'}};
% Show both nonhydrostatic reference slopes over wavelengths of 1 km to 100 m.
horizontalReferenceK = {[1e-3, 1e-2], [2e-4, 1.7e-3; 1e-3, 1e-2]};
horizontalReferenceLevels = {0.18, [2.15, 176]};
horizontalReferenceLabelAlignments = {{'bottom'}, {'top', 'bottom'}};
horizontalReferenceLabelOffsets = {0.16, [-0.22, 0.16]}; % vertical offsets in log10 units
powerLabels = { ...
    '$\Phi_{\eta_x^2}\; (\mathrm{cpm}^{-1})$', ...
    '$\Phi_{\int N^2\eta_x^2\,\mathrm{d}z}\; (\mathrm{m\,s}^{-2}\,\mathrm{cpm}^{-1})$'; ...
    '$\Phi_{\eta_z^2}\; (\mathrm{cpm}^{-1})$', ...
    '$\Phi_{\int\eta_z^2\,\mathrm{d}z}\; (\mathrm{m}\,\mathrm{cpm}^{-1})$' ...
};
paperPowerLabels = {'$\Phi[\eta_x]\; (\mathrm{cpm}^{-1})$', ...
    '$\Phi[\eta_z]\; (\mathrm{cpm}^{-1})$'};
sideBySidePositions = [0.085 0.13 0.488 0.76; 0.645 0.13 0.325 0.76];
% Each plot box follows the proportions of the axes in the reference image.
referencePlotSize = [619, 426];
stackedPanelWidth = 628;
stackedPanelHeight = stackedPanelWidth*referencePlotSize(2)/referencePlotSize(1);
stackedPanelLeft = 111;
stackedPanelBottom = 155;
stackedPanelGap = 39;
stackedFigureSize = [790, 1143];
stackedStyleScale = 0.80;
stackedFigureScale = 0.90*stackedStyleScale;
stackedPositions = [stackedPanelLeft, stackedPanelBottom+stackedPanelHeight+stackedPanelGap, ...
    stackedPanelWidth, stackedPanelHeight; ...
    stackedPanelLeft, stackedPanelBottom, stackedPanelWidth, stackedPanelHeight];
stackedPositions = stackedPositions./[stackedFigureSize, stackedFigureSize];
models = {gm, nh};
modelNames = {'GM', 'Nonhydrostatic'};
modelColors = [0.34, 0.45, 0.24; 0.11, 0.11, 0.11];
depthStyles = {'-', '--'};
maxWavelengthTicks = [8, 6];
spectrumFigures = gobjects(1, numel(quantities));
comparisonFigures = gobjects(1, numel(quantities));
physicalComparisonFigures = gobjects(1, numel(quantities));
horizontalBandColors = [0.12 0.12 0.12; 0.00 0.50 0.20; 0.81 0.14 0.15; 0.01 0.35 0.62; 0.22 0.66 0.83];
verticalBandColors = [0.12 0.12 0.12; 0.68 0.48 0.02; 0.95 0.51 0.10; 0.81 0.14 0.15];
paperModelStyles = {'--', '-'};
stretchedBandLegendLocations = {'south', 'northwest'};

figureIndices = 1:numel(figureNames);
if restrictedRadialRun, figureIndices = horizontalStackIndex; end
for iFigure = figureIndices
    isPaperComparison = iFigure > numel(quantities);
    isHorizontalStack = iFigure == horizontalStackIndex;
    isPhysicalComparison = iFigure > horizontalStackIndex;
    figureQuantity = mod(iFigure-1, numel(quantities))+1;
    figureSpectra = paperSpectra;
    spectrumLineWidths = [1.6, 1.6];
    if isPhysicalComparison
        figureQuantity = iFigure-horizontalStackIndex;
        figureSpectra = physicalPaperSpectra;
    end
    if isHorizontalStack
        displaySize = round(stackedFigureScale*stackedFigureSize*min(1, 1000/stackedFigureSize(2)));
        figurePosition = [100, 80, displaySize];
        spectrumLineWidths = stackedStyleScale*[2.4, 3.3];
        panelPositions = stackedPositions;
        panelDomains = [1, 1];
        panelQuantities = 1:numel(quantities);
        horizontalAxes = gobjects(1, numel(panelDomains));
    else
        figurePosition = [100, 100, 1160, 470];
        panelPositions = sideBySidePositions;
        panelDomains = 1:numel(domains);
        panelQuantities = repmat(figureQuantity, size(panelDomains));
    end
    fig = figure('Color', 'w', 'Name', figureNames{iFigure}, 'NumberTitle', 'off', ...
        'Units', 'pixels', 'Position', figurePosition);
    if isHorizontalStack
        horizontalComparisonFigure = fig;
        paperSize = stackedFigureScale*stackedFigureSize/100;
        set(fig, 'PaperUnits', 'inches', 'PaperSize', paperSize, ...
            'PaperPositionMode', 'manual', 'PaperPosition', [0, 0, paperSize]);
    elseif isPhysicalComparison
        physicalComparisonFigures(figureQuantity) = fig;
    elseif isPaperComparison
        comparisonFigures(figureQuantity) = fig;
    else
        spectrumFigures(figureQuantity) = fig;
    end
    for iPanel = 1:numel(panelDomains)
        col = panelDomains(iPanel);
        iQuantity = panelQuantities(iPanel);
        quantity = quantities{iQuantity};
        panelPosition = panelPositions(iPanel,:);
        ax = axes('Parent', fig);
        set(ax, 'Units', 'normalized', 'Position', panelPosition, ...
            'PositionConstraint', 'innerposition', 'Tag', 'WavenumberAxis', ...
            'XScale', 'log', 'YScale', 'log', 'Box', 'on', 'Layer', 'top', ...
            'TickDir', 'in', 'FontName', 'Times New Roman', 'FontSize', 12, ...
            'XGrid', 'on', 'YGrid', 'on', 'XMinorGrid', 'on', 'YMinorGrid', 'on', 'GridLineStyle', ':');
        hold(ax, 'on')
        domain = domains{col};
        axisName = axisNames{col};
        if isPaperComparison
            if col == 1
                bandField = 'horizontal';
                paperAxis = 'k';
                bandColors = horizontalBandColors;
            else
                bandField = 'vertical';
                paperAxis = 'm';
                if isPhysicalComparison, paperAxis = 'kz'; end
                bandColors = verticalBandColors;
            end
            for modelIndex = 1:numel(models)
                spectrum = figureSpectra{modelIndex}.(bandField);
                if isHorizontalStack && modelIndex == 1 && gmBinsPerDecade > 0
                    spectrum = gmBinnedHorizontal;
                end
                wavenumber = spectrum.(paperAxis)/(2*pi);
                bandsToPlot = 1:numel(spectrum.labels);
                if isHorizontalStack
                    bandsToPlot = [2, 4]; % >48 m and 10–48 m for both models
                end
                for band = bandsToPlot
                    power = 2*pi*spectrum.(quantity)(band,:);
                    power(wavenumber <= 0 | ~isfinite(power) | power <= 0) = NaN;
                    curve = plot(ax, wavenumber, power, 'Color', bandColors(band,:), ...
                        'LineStyle', paperModelStyles{modelIndex}, 'LineWidth', spectrumLineWidths(modelIndex), ...
                        'DisplayName', spectrum.labels{band});
                    if modelIndex == 1, curve.HandleVisibility = 'off'; end
                end
                if col == 1 && ~isHorizontalStack
                    pointSpectrum = models{modelIndex}.towed;
                    wavenumber = pointSpectrum.k/(2*pi);
                    power = 2*pi*pointSpectrum.(quantity)(end,:);
                    power(~isfinite(power) | power <= 0) = NaN;
                    curve = plot(ax, wavenumber, power, 'Color', [0.46 0.46 0.46], ...
                        'LineStyle', paperModelStyles{modelIndex}, 'LineWidth', 1, ...
                        'DisplayName', '100 m (all scales)');
                    if modelIndex == 2, curve.HandleVisibility = 'off'; end
                end
            end
            for modelIndex = 1:numel(models)
                modelLegendLine = plot(ax, NaN, NaN, 'Color', [0.2 0.2 0.2], ...
                    'LineStyle', paperModelStyles{modelIndex}, 'DisplayName', modelNames{modelIndex});
                if isHorizontalStack
                    modelLegendLine.LineWidth = spectrumLineWidths(modelIndex);
                end
            end
            if col == 1
                xlim(ax, [1/250e3, 1/50])
                if isHorizontalStack && restrictedRadialRun
                    xlim(ax, 1./fliplr(displayWavelengthLimits))
                end
                xlabel(ax, axisLabels{1}, 'Interpreter', 'latex')
                ylabel(ax, paperPowerLabels{iQuantity}, 'Interpreter', 'latex')
            elseif isPhysicalComparison
                xlim(ax, [1/48, 1/2])
                xlabel(ax, '$k_z\; (\mathrm{cpm},\;\mathrm{physical})$', 'Interpreter', 'latex')
                ylabel(ax, paperPowerLabels{iQuantity}, 'Interpreter', 'latex')
            else
                xlabel(ax, '$m\; (\mathrm{cpm},\;\mathrm{stretched})$', 'Interpreter', 'latex')
                ylabel(ax, powerLabels{iQuantity,2}, 'Interpreter', 'latex')
            end
        else
            nDepths = 1;
            if col == 1, nDepths = numel(depths); end
            for d = 1:nDepths
                for modelIndex = 1:numel(models)
                    spectrum = models{modelIndex}.(domain);
                    % Convert both the axis and density to preserve variance.
                    wavenumber = spectrum.(axisName)/(2*pi);
                    power = 2*pi*spectrum.(quantity)(d,:);
                    valid = wavenumber > 0 & isfinite(power) & power > 0;
                    label = modelNames{modelIndex};
                    if col == 1
                        label = sprintf('%s, %g m', label, abs(depths(d)));
                    end
                    plot(ax, wavenumber(valid), power(valid), 'Color', modelColors(modelIndex,:), ...
                        'LineStyle', depthStyles{d}, 'DisplayName', label, 'LineWidth', 1.6)
                end
            end
            xlabel(ax, axisLabels{col}, 'Interpreter', 'latex')
            ylabel(ax, powerLabels{iQuantity,col}, 'Interpreter', 'latex')
        end
        if isHorizontalStack
            horizontalAxes(iPanel) = ax;
            ax.LineWidth = 0.85*stackedStyleScale;
            ax.FontSize = 18.5*stackedStyleScale;
            ax.XLabel.FontSize = 21*stackedStyleScale;
            ax.YLabel.FontSize = 21*stackedStyleScale;
            if restrictedRadialRun
                kLimits = 1./fliplr(displayWavelengthLimits);
                decades = ceil(log10(kLimits(1))-1e-12):floor(log10(kLimits(2))+1e-12);
                ticks = min(max(10.^decades, kLimits(1)), kLimits(2));
                xticks(ax, ticks)
            else
                xticks(ax, 10.^(-5:-2))
            end
            yExponents = horizontalYExponents(iQuantity,:);
            ylim(ax, 10.^yExponents)
            yticks(ax, 10.^(yExponents(1):2:yExponents(2)))
            referenceLevels = horizontalReferenceLevels{iQuantity};
            referenceExponents = horizontalReferenceExponents{iQuantity};
            referenceLabels = horizontalReferenceLabels{iQuantity};
            referenceRanges = horizontalReferenceK{iQuantity};
            labelAlignments = horizontalReferenceLabelAlignments{iQuantity};
            labelOffsets = horizontalReferenceLabelOffsets{iQuantity};
            for iReference = 1:numel(referenceExponents)
                referenceK = referenceRanges(iReference,:);
                referencePower = referenceLevels(iReference)*(referenceK/referenceK(1)).^referenceExponents(iReference);
                referenceLine = plot(ax, referenceK, referencePower, ...
                    'k:', 'LineWidth', 1.6*stackedStyleScale, 'HandleVisibility', 'off');
                uistack(referenceLine, 'bottom')
                labelK = sqrt(prod(referenceK));
                labelPower = sqrt(prod(referencePower))*10^labelOffsets(iReference);
                text(ax, labelK, labelPower, referenceLabels{iReference}, ...
                    'Interpreter', 'latex', 'FontSize', horizontalReferenceFontSize*stackedStyleScale, 'Color', 'k', ...
                    'HorizontalAlignment', 'center', 'VerticalAlignment', labelAlignments{iReference}, ...
                    'Margin', 3*stackedStyleScale)
            end
            text(ax, horizontalPanelLabelX(iPanel), 0.05, horizontalPanelLabels{iPanel}, ...
                'Units', 'normalized', 'HorizontalAlignment', horizontalPanelLabelAlignments{iPanel}, ...
                'VerticalAlignment', 'bottom', 'FontName', 'Helvetica', 'FontWeight', 'bold', ...
                'FontSize', horizontalPanelFontSize*stackedStyleScale)
            if iPanel == 1
                ax.XTickLabel = {};
                xlabel(ax, '')
                sharedLegend = legend(ax, 'Orientation', 'horizontal', 'NumColumns', 4, ...
                    'Color', 'w', 'FontSize', 16*stackedStyleScale, 'Units', 'normalized');
                sharedLegend.ItemTokenSize(1) = 0.85*sharedLegend.ItemTokenSize(1);
                legendPosition = sharedLegend.Position;
                legendPosition(1) = panelPosition(1) + (panelPosition(3)-legendPosition(3))/2;
                legendPosition(2) = 0.006;
                sharedLegend.Position = legendPosition;
            else
                continue
            end
        else
            text(ax, 0.045, 0.075, panelLabels{iPanel}, 'Units', 'normalized', ...
                'FontName', 'Helvetica', 'FontWeight', 'bold', 'FontSize', 17)
            if col == 1
                legendLocation = 'southeast';
            elseif isPaperComparison && ~isPhysicalComparison
                legendLocation = stretchedBandLegendLocations{iQuantity};
            else
                legendLocation = 'northeast';
            end
            legend(ax, 'Location', legendLocation, 'Color', 'w', 'FontSize', 11)
        end

        % Place wavelength labels at the corresponding 1/lambda positions.
        kLimits = xlim(ax);
        lambdaLimits = 1./fliplr(kLimits);
        decades = floor(log10(lambdaLimits(1))):ceil(log10(lambdaLimits(2)));
        wavelengths = sort(reshape([1; 2; 5].*10.^decades, 1, []), 'descend');
        wavelengths = wavelengths(wavelengths >= lambdaLimits(1) & wavelengths <= lambdaLimits(2));
        if isHorizontalStack
            if restrictedRadialRun
                wavelengths = unique([displayWavelengthLimits(2), 20e3, 5e3, 1e3, 300, ...
                    displayWavelengthLimits(1)], 'sorted');
                wavelengths = fliplr(wavelengths(wavelengths >= lambdaLimits(1)*(1-1e-12) ...
                    & wavelengths <= lambdaLimits(2)*(1+1e-12)));
            else
                wavelengths = [200e3, 50e3, 10e3, 2e3, 500, 50];
            end
        elseif numel(wavelengths) > maxWavelengthTicks(col)
            keep = round(linspace(1, numel(wavelengths), maxWavelengthTicks(col)));
            wavelengths = wavelengths(keep);
        end
        wavelengthLabels = compose('%g m', wavelengths);
        isKm = wavelengths >= 1000;
        wavelengthLabels(isKm) = compose('%g km', wavelengths(isKm)/1000);
        wavelengthAx = axes('Parent', fig);
        set(wavelengthAx, 'Units', 'normalized', 'Position', panelPosition, ...
            'PositionConstraint', 'innerposition', 'Tag', 'WavelengthAxis', ...
            'Color', 'none', 'XScale', 'log', 'XLim', kLimits, 'XAxisLocation', 'top', ...
            'XTick', 1./wavelengths, 'XTickLabel', wavelengthLabels, 'XTickLabelRotation', 0, ...
            'YColor', 'none', ...
            'YTick', [], 'Box', 'off', 'TickDir', 'in', 'FontName', 'Times New Roman', 'FontSize', 11, ...
            'HitTest', 'off', 'PickableParts', 'none');
        disableDefaultInteractivity(wavelengthAx)
        if isHorizontalStack
            wavelengthAx.LineWidth = 0.85*stackedStyleScale;
            wavelengthAx.FontSize = 17.5*stackedStyleScale;
            xlabel(wavelengthAx, 'Horizontal wavelength', 'FontSize', 20*stackedStyleScale)
        else
            linkaxes([ax, wavelengthAx], 'x')
        end
    end
    if isHorizontalStack
        linkaxes([horizontalAxes, wavelengthAx], 'x')
        profileSuffix = 'Atlas';
        if useHybridStratification, profileSuffix = 'Hybrid'; end
        outputName = ['slopeStrainHorizontalComparison', profileSuffix, 'TwoBands.png'];
        if restrictedRadialRun
            figureRunName = runName;
            if gmBinsPerDecade > 0, figureRunName = binnedFigureName; end
            outputName = [figureRunName, '.png'];
            savefig(fig, fullfile(cacheDirectory, [figureRunName, '.fig']))
        end
        print(fig, fullfile('img', outputName), '-dpng', '-r600')
    end
end
