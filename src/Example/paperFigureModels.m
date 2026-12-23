function models = paperFigureModels(siteIndices, options)
% Recompute and cache the three models used for the manuscript figures.
% Run from the repository root. Each site is saved independently.
% Supply profiles=[northeastPacific,agulhas] with z and N2 columns and
% model latitude and longitude to run without VerticalModeAtlas.

arguments
    siteIndices (1,:) double {mustBeInteger,mustBeInRange(siteIndices,1,3)} = 1:3
    options.atlasFile (1,1) string = fullfile('..','..','EnergyVariability','VerticalModeAtlas','VerticalModeAtlas-01.nc')
    options.profiles struct = struct([])
end

addpath('src')
if isempty(options.profiles)
    atlas = VerticalModeAtlas(options.atlasFile);
else
    assert(numel(options.profiles)==2,'Supply the Northeast Pacific and Agulhas profiles in that order.')
end
latitudes = [33, 50, -39];
longitudes = [NaN, -130, 10.5];
siteNames = {'exponential','NE_Pacific','Agulhas'};
b = 1300;
N0 = 3*2*pi/3600;
N2functions = {@(z) N0^2.*exp(2*z/b), [], []};
depths = [4000, NaN, NaN];
for s = 2:3
    if isempty(options.profiles)
        [profileN2, profileZ] = atlas.N2(latitudes(s),longitudes(s));
    else
        profile = options.profiles(s-1);
        assert(profile.latitude==latitudes(s) && profile.longitude==longitudes(s), ...
            'Profile coordinates do not match the requested station %s.',siteNames{s})
        profileN2 = profile.N2;
        profileZ = profile.z;
    end
    N2functions{s} = @(z) interp1(profileZ,profileN2,z,'linear','extrap');
    depths(s) = -min(profileZ);
end

nModes = 128;
nK = 256;
KRadial = 2*pi./logspace(6,2,nK);
KRadial(1) = KRadial(1)/2;
cacheDirectory = fullfile('data','WKB','paperFigures45_K2000km_100m_nK256_nJ128');
if ~isfolder(cacheDirectory), mkdir(cacheDirectory); end

models = cell(1,3);
for s = siteIndices
    N2 = N2functions{s};
    zCheck = linspace(-depths(s),0,1001);
    runInfo = struct('nModes',nModes,'KRadial',KRadial,'latitude',latitudes(s), ...
        'longitude',longitudes(s),'depth',depths(s),'N2',N2(zCheck));
    modelFile = fullfile(cacheDirectory,[siteNames{s},'_model.mat']);
    if isfile(modelFile)
        cached = load(modelFile,'igw','runInfo');
        assert(isequaln(cached.runInfo,runInfo),'Cached model has different settings.');
        igw = cached.igw;
        fprintf('Loaded %s model from %s.\n',siteNames{s},modelFile);
    else
        fprintf('Solving %s: %d vertical modes, %d radial wavenumbers, depth %.0f m.\n', ...
            siteNames{s},nModes,nK,depths(s));
        timer = tic;
        igw = InternalGravityWaveSpectrum(N2,depths(s),latitude=latitudes(s), ...
            nModes=nModes,nK=nK,KRadial=KRadial);
        save(modelFile,'igw','runInfo','-v7.3')
        fprintf('Saved %s model after %.1f minutes.\n',siteNames{s},toc(timer)/60);
    end
    % Share the mode solves with the original figures, never their energies.
    [~,binEnergy] = igw.generalSpectrum(j_star=3,slope_j=1,slope_k=1,A=1);
    igw.assignEnergySpectrum(binEnergy);
    assert(abs(sum(igw.TE,'all')/igw.E-1)<1e-12,'Energy normalization failed.');
    models{s} = igw;
end
end
