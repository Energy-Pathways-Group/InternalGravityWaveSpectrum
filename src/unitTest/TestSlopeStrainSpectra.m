function tests = TestSlopeStrainSpectra
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
D = 1000;
N = 5e-3;
igw = InternalGravityWaveSpectrum(@(z) N^2+zeros(size(z)), D, ...
    nModes=4, nK=6, latitude=33);
evalc('igw.assignEnergySpectrum(@(K,j) ones(size(K)).*(j==4));');
testCase.TestData.constantModel = igw;
testCase.TestData.constantN = N;
end

function testGMEquations(testCase)
verifyGMEquations(testCase,5/4);
end

function testManuscriptGMEquations(testCase)
verifyGMEquations(testCase,1,"slopeJ",1);
end

function verifyGMEquations(testCase,exponent,varargin)
D = 900;
N = 6e-3;
f = 1e-4;
omegaMax = 2.5e-3;
j = 1:4;
E0 = 0.8;
K = [1e-4, 2e-3, 0.6];
out = gmSlopeStrainSpectra(@(~) N^2, D, -f, K, [-100, -400], E0, ...
    varargin{:}, b=D, N0=N, jMax=numel(j), omegaMax=omegaMax);

c = N*D./(j*pi);
H = (j.^2+9).^(-exponent);
H = H/sum(H);
B0 = 1/acos(f/omegaMax);
omega = sqrt(f^2+c(:).^2.*K.^2);
B = B0*f./(omega.*sqrt(omega.^2-f^2));
S = H(:).*B.*(c(:).^2.*K./omega).*(omega <= omegaMax);
factor = S.*(1-f^2./omega.^2);
radialSlope = E0/(D*N^2)*sum(factor, 1).*K.^2/2;
radialStrain = E0/D*sum(factor./c(:).^2, 1);
verifyEqual(testCase, out.radial.slope, repmat(radialSlope, 2, 1), 'RelTol', 1e-9);
verifyEqual(testCase, out.radial.strain, repmat(radialStrain, 2, 1), 'RelTol', 1e-9);

% Closed forms from (12b-c), independent of the implementation's quadrature.
gap = sqrt(omegaMax^2-f^2);
etaMoment = 1/2-B0*f*gap/(2*omegaMax^2);
wMoment = B0*f*gap-f^2;
binPower = E0*H;
verifyEqual(testCase, out.vertical.m, (0:numel(j))*pi/D, 'AbsTol', 1e-15);
verifyEqual(testCase, out.vertical.slope*out.vertical.deltaM, ...
    [0, binPower.*(wMoment-f^2*etaMoment)./(2*c.^2)], 'RelTol', 1e-9);
verifyEqual(testCase, out.vertical.strain*out.vertical.deltaM, ...
    [0, binPower.*etaMoment./c.^2], 'RelTol', 1e-9);
end

function testGMTransectPreservesVariance(testCase)
D = 1000;
N = 5e-3;
f = 8e-5;
omegaMax = 4*f;
upperK = sqrt(omegaMax^2-f^2)/(N*D/pi);
K = linspace(1e-7*upperK, upperK, 601);
out = gmSlopeStrainSpectra(@(~) N^2, D, f, K, -500, 1, ...
    jMax=1, omegaMax=omegaMax, b=D, N0=N, stretchedK=K);
verifyEqual(testCase, trapz(out.towed.k, out.towed.slope), ...
    trapz(out.radial.K, out.radial.slope), 'RelTol', 1e-3);
verifyEqual(testCase, trapz(out.towed.k, out.towed.strain), ...
    trapz(out.radial.K, out.radial.strain), 'RelTol', 1e-3);
verifyEqual(testCase, out.towed.slope(end), 0, 'AbsTol', 1e-14);
verifyEqual(testCase, out.stretched.m, out.vertical.m);
verifyEqual(testCase, trapz(K, out.stretched.slope, 2).', out.vertical.slope, 'RelTol', 1e-3);
verifyEqual(testCase, trapz(K, out.stretched.strain, 2).', out.vertical.strain, 'RelTol', 1e-3);
end

function testConstantNNonhydrostatic(testCase)
igw = testCase.TestData.constantModel;
N = testCase.TestData.constantN;
D = igw.Lz;
z = -D*[0.87; 0.72];
K = igw.KRadialLog;
edges = [K(1), sqrt(K(1:end-1).*K(2:end)), K(end)];
kCheck = [K(1)/2, edges(3), K(end), 2*K(end)];
kVariance = linspace(1e-7*K(1), K(end), 2401);
k = [kCheck, kVariance];
TE = igw.TE;
out = nonhydrostaticSlopeStrainSpectra(igw, z, k=k, b=D, nMax=8, nXiIntervals=256, stretchedK=k);
verifyEqual(testCase, igw.TE, TE);

% The exact constant-N mode has mPhysical = j*pi/D even nonhydrostatically.
j = 4;
mPhysical = j*pi/D;
omega2 = igw.f0^2+(N^2-igw.f0^2)*K.^2./(K.^2+mPhysical^2);
binDisplacement = TE(j,:).*K.^2./(omega2.*(K.^2+mPhysical^2));
phase = mPhysical*(z+D);
eta = 2/D*sin(phase).^2*(binDisplacement./diff(edges));
strain = 2*mPhysical^2/D*cos(phase).^2*(binDisplacement./diff(edges));
verifyEqual(testCase, out.radial.slope, eta.*K.^2/2, 'RelTol', 1e-6);
verifyEqual(testCase, out.radial.strain, strain, 'RelTol', 1e-6);

% Exact projection of a constant density inside each radial bin.
lowerEdges = edges(1:end-1);
bin = j+1; % the first output index is the zero harmonic
displacementDensity = binDisplacement./diff(edges);
for i = 1:numel(kCheck)
    keep = edges(2:end) > k(i);
    upper = edges(find(keep)+1);
    lower = max(lowerEdges(keep), k(i));
    weight = (2/pi)*(acosh(upper/k(i))-acosh(lower/k(i)));
    verifyEqual(testCase, out.towed.slope(:,i), k(i)^2*eta(:,keep)*weight.', ...
        'RelTol', 1e-6, 'AbsTol', 1e-14);
    verifyEqual(testCase, out.towed.strain(:,i), strain(:,keep)*weight.', ...
        'RelTol', 1e-6, 'AbsTol', 1e-14);
    expectedDisplacement = displacementDensity(keep)*weight.'/out.stretched.deltaM;
    verifyEqual(testCase, out.stretched.slope(bin,i), N^2*k(i)^2*expectedDisplacement, ...
        'RelTol', 1e-6, 'AbsTol', 1e-14);
    verifyEqual(testCase, out.stretched.strain(bin,i), mPhysical^2*expectedDisplacement, ...
        'RelTol', 1e-6, 'AbsTol', 1e-14);
end

% Preserve horizontal variance on the complete K and k bands. For the
% radial slope use the K^2 moment of the constant displacement PSD per bin.
varianceIndices = numel(kCheck)+(1:numel(kVariance));
radialSlopeVariance = eta*(diff(edges.^3).'/6);
radialStrainVariance = strain*diff(edges).';
verifyEqual(testCase, trapz(kVariance, out.towed.slope(:,varianceIndices), 2), ...
    radialSlopeVariance, 'RelTol', 3e-3);
verifyEqual(testCase, trapz(kVariance, out.towed.strain(:,varianceIndices), 2), ...
    radialStrainVariance, 'RelTol', 3e-3);

slopePower = sum(binDisplacement.*K.^2/2)*N^2;
strainPower = sum(binDisplacement)*mPhysical^2;
verifyEqual(testCase, out.vertical.slope(bin)*out.vertical.deltaM, slopePower, 'RelTol', 1e-6);
verifyEqual(testCase, out.vertical.strain(bin)*out.vertical.deltaM, strainPower, 'RelTol', 1e-6);
verifyLessThan(testCase, sum(out.vertical.slope([1:bin-1, bin+1:end]))*out.vertical.deltaM, 1e-8*slopePower);
verifyLessThan(testCase, sum(out.vertical.strain([1:bin-1, bin+1:end]))*out.vertical.deltaM, 1e-8*strainPower);
verifyEqual(testCase, out.stretched.m, out.vertical.m);
stretchedSlopeVariance = N^2*displacementDensity*(diff(edges.^3).'/6);
verifyEqual(testCase, trapz(kVariance, out.stretched.slope(bin,varianceIndices)), ...
    stretchedSlopeVariance/out.stretched.deltaM, 'RelTol', 3e-3);
verifyEqual(testCase, trapz(kVariance, out.stretched.strain(bin,varianceIndices)), ...
    out.vertical.strain(bin), 'RelTol', 3e-3);

% Long-wave dispersion reduces to the hydrostatic result when f^2 << N^2.
nhC2 = (igw.omega(j,1)^2-igw.f0^2)/K(1)^2;
verifyEqual(testCase, nhC2, N^2/mPhysical^2, 'RelTol', 1e-3);
end

function testVariableNProjectionConverges(testCase)
D = 1200;
N2 = @(z) 5e-3^2*exp(2*z/800);
igw = InternalGravityWaveSpectrum(N2, D, nModes=3, nK=4, latitude=33);
evalc('igw.assignEnergySpectrum(@(K,j) ones(size(K)).*(j==1));');
coarse = nonhydrostaticSlopeStrainSpectra(igw, -500, nMax=10, nXiIntervals=128);
fine = nonhydrostaticSlopeStrainSpectra(igw, -500, nMax=80, nXiIntervals=1024);

% Integrate the physical derivative variances on a separate depth grid.
z = linspace(-D, 0, 1001).';
solver = InternalModesSpectral(N2=N2, zIn=[-D; 0], zOut=z, ...
    latitude=igw.latitude, nModes=igw.nModes);
directSlope = 0;
directStrain = 0;
for a = 1:igw.nK
    K = igw.KRadialLog(a);
    [F, G, h, omega] = solver.ModesAtWavenumber(K);
    w = igw.TE(1,a)*h(1)*(K/omega(1))^2;
    directSlope = directSlope + w*K^2/2*trapz(z, N2(z).*G(:,1).^2);
    directStrain = directStrain + w*trapz(z, (F(:,1)/h(1)).^2);
end
coarsePower = coarse.vertical.deltaM*[sum(coarse.vertical.slope), sum(coarse.vertical.strain)];
finePower = fine.vertical.deltaM*[sum(fine.vertical.slope), sum(fine.vertical.strain)];
expectedPower = [directSlope, directStrain];
verifyEqual(testCase, finePower, expectedPower, 'RelTol', 1e-2);
verifyLessThan(testCase, norm((finePower-expectedPower)./expectedPower), ...
    norm((coarsePower-expectedPower)./expectedPower));
verifyGreaterThan(testCase, sum(fine.vertical.slope(3:end)), 1e-5*sum(fine.vertical.slope));
end

function testRequiresAssignedEnergy(testCase)
igw = testCase.TestData.constantModel;
energy = igw.TE;
restore = onCleanup(@() restoreAssignedEnergy(igw, energy)); %#ok<NASGU>
igw.TE = [];
verifyError(testCase, @() nonhydrostaticSlopeStrainSpectra(igw, -100), ...
    'SlopeStrain:UnassignedEnergy');
end

function testPhysicalDepthWindow(testCase)
igw = testCase.TestData.constantModel;
N = testCase.TestData.constantN;
D = igw.Lz;
z = -100;
windowZ = (-116.5:-69.5).';
K = igw.KRadialLog;
k = K(2:4);
nh = nonhydrostaticSlopeStrainSpectra(igw, z, k=k, b=D, ...
    physicalZ=windowZ, physicalK=k);
gm = gmSlopeStrainSpectra(@(~) N^2, D, igw.f0, K, z, 1, ...
    b=D, N0=N, jMax=1, k=k, physicalZ=windowZ, physicalK=k);

% In constant stratification the exact mode shapes are independent of K.
% Compute the one-sided powers with a DFT matrix on the physical grid.
sample = (0:47).';
taper = sqrt(2*48/49)*sin(pi*(sample+1)/49);
basis = exp(-2i*pi*(0:24).'*sample.'/48)/48;
fold = [1; 2*ones(23,1); 1];
models = {nh, gm};
modeNumber = [4, 1];
pointPhase = modeNumber(1)*pi*(z+D)/D;
pointShapeSquare = [sin(pointPhase)^2, cos(pointPhase)^2; 0.5, 0.5];
for model = 1:numel(models)
    spectrum = models{model};
    verifyEqual(testCase, spectrum.physical.kz/(2*pi), (0:24).'/48, 'AbsTol', 1e-15);
    % GM point spectra are phase-averaged, while NH uses the local mode.
    phase = modeNumber(model)*pi*(windowZ+D)/D;
    profiles = [sin(phase), cos(phase)];
    means = mean(profiles, 1);
    expected = fold.*abs(basis*((profiles-means).*taper)).^2;
    expected(1,:) = abs(means).^2;
    verifyEqual(testCase, spectrum.physical.slope, ...
        expected(:,1)/pointShapeSquare(model,1)*spectrum.towed.slope, 'RelTol', 1e-6, 'AbsTol', 1e-14);
    verifyEqual(testCase, spectrum.physical.strain, ...
        expected(:,2)/pointShapeSquare(model,2)*spectrum.towed.strain, 'RelTol', 1e-6, 'AbsTol', 1e-14);
end
end

function testVladoiuBandsPartitionBothAxes(testCase)
physical.k = 2*pi./[5000, 1600, 800, 90, 50];
physical.k(1) = physical.k(1)+eps(physical.k(1));
physical.k(end) = physical.k(end)-eps(physical.k(end));
physical.deltaKz = 2*pi/48;
physical.kz = (0:24).'*physical.deltaKz;
physical.slope = (1:25).'*ones(size(physical.k));
physical.strain = 2*physical.slope;
bands = vladoiuSlopeStrainBands(physical);
verifyEqual(testCase, bands.horizontal.slope(:,1), ...
    [sum(1:25); 1; sum(2:25); sum(2:5); sum(6:25)]);
verifyEqual(testCase, bands.horizontal.strain, 2*bands.horizontal.slope);

horizontalWidth = 2*pi*(1/50-1/5000);
expected = horizontalWidth*(2:25)/physical.deltaKz;
verifyEqual(testCase, bands.vertical.slope(1,:), expected, 'RelTol', 1e-12);
verifyEqual(testCase, bands.vertical.slope(1,:), sum(bands.vertical.slope(2:4,:),1), 'RelTol', 1e-12);
verifyEqual(testCase, bands.vertical.strain, 2*bands.vertical.slope, 'RelTol', 1e-12);

% A separate transect grid and the density per unit m are used directly.
stretched.k = 2*pi./[8000, 250, 40];
stretched.m = (0:3)*pi/1300;
stretched.slope = (1:4).'*(1+stretched.k);
stretched.strain = 2*stretched.slope;
stretchedBands = vladoiuSlopeStrainBands(physical, stretched);
verifyEqual(testCase, stretchedBands.horizontal, bands.horizontal);
verifyEqual(testCase, stretchedBands.vertical.m, stretched.m);
lo = 2*pi/5000;
hi = 2*pi/50;
expected = ((hi-lo)+(hi^2-lo^2)/2)*(1:4);
verifyEqual(testCase, stretchedBands.vertical.slope(1,:), expected, 'RelTol', 1e-12);
verifyEqual(testCase, stretchedBands.vertical.slope(1,:), ...
    sum(stretchedBands.vertical.slope(2:4,:),1), 'RelTol', 1e-12);
verifyEqual(testCase, stretchedBands.vertical.strain, 2*stretchedBands.vertical.slope, 'RelTol', 1e-12);
end

function restoreAssignedEnergy(igw, energy)
igw.TE = energy;
end
