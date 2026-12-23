function tests = TestModeNumberSpectrumBins
tests = functiontests(localfunctions);
end

function testConstantNModeTotals(testCase)
N = 5e-3;
f = -8e-5;
K = logspace(-5, -1, 41);
j = (1:6).';
m = j*pi/4000;
omega = sqrt((f^2*m.^2 + N^2*K.^2)./(m.^2 + K.^2));
weights = modeNumberSpectrumBins(K, omega, f);

% With constant N, K L_K is known independently at both spectral limits.
limits = K([1,end]);
KL = sqrt(N^2-f^2)/abs(f)*limits./sqrt(m.^2 + limits.^2);
expected = diff(atan(KL), 1, 2)./(1 + (j/3).^2);
verifySize(testCase, weights, size(omega));
verifyGreaterThan(testCase, min(weights, [], 'all'), 0);
verifyEqual(testCase, sum(weights, 2), expected/sum(expected), 'AbsTol', 1e-12);
end

function testBandsSplitBinsAndPreserveTotal(testCase)
% An angle linear in log K makes the partial-bin integrals exact.
K = 1e-4*[1, 4, 16, 64];
f = 1e-4;
omega = f./cos(0.1 + 0.2*log(K/K(1)));
edges = K(1)*[1, 1.5, 3, 20, 64];
split = modeNumberSpectrumBins(K.', omega, f, bandEdges=edges);
whole = modeNumberSpectrumBins(K, omega, f);
verifySize(testCase, split, [1, numel(K), numel(edges)-1]);
verifyEqual(testCase, sum(split, 3), whole, 'AbsTol', 1e-12);
verifyEqual(testCase, sum(split, 'all'), 1, 'AbsTol', 1e-12);
verifyEqual(testCase, squeeze(sum(split, 2)), diff(log(edges(:)))/log(64), 'AbsTol', 1e-12);
verifyEqual(testCase, whole, diff(log([1, 2, 8, 32, 64]))/log(64), 'AbsTol', 1e-12);
end

function testGeneralizedExponents(testCase)
K = [1e-5, 4e-5, 3e-4, 1e-3];
f = 1e-4;
j = (1:3).';
theta = 0.1 + 0.2*log(K/K(1))./j;
omega = f./cos(theta);
weights = modeNumberSpectrumBins(K, omega, f, jStar=2, slopeJ=5/4, slopeK=2);

% For m_k = 2 the integrand in angle is cos(theta)^2.
edges = [theta(:,1), (theta(:,1:end-1) + theta(:,2:end))/2, theta(:,end)];
expected = diff(edges/2 + sin(2*edges)/4, 1, 2)./(1 + (j/2).^2).^(5/4);
verifyEqual(testCase, weights, expected/sum(expected, 'all'), 'AbsTol', 1e-10);
end

function testDensityConsistentWithBinEnergies(testCase)
K = logspace(-5,-1,15);
f = 7e-5;
m = (1:4).'*pi/3000;
omega = sqrt((f^2*m.^2 + (6e-3)^2*K.^2)./(m.^2 + K.^2));
[weights,S] = modeNumberSpectrumBins(K,omega,f,slopeK=1.25);
verifySize(testCase,S(K,(1:4).'),size(weights));
verifyEqual(testCase,S(K,2),S(K.',2).','AbsTol',1e-11);
verifyEqual(testCase,S([0,2*K(end)],3),[0 0]);
edges = [K(1),sqrt(K(1:end-1).*K(2:end)),K(end)];
for j = 1:4
    for a = [1 6 15]
        mass = integral(@(k) S(k,j),edges(a),edges(a+1),'Waypoints',K(a),'AbsTol',1e-12);
        verifyEqual(testCase,mass,weights(j,a),'AbsTol',1e-10);
    end
end
end

function testNativeAndDensityAssignment(testCase)
model = InternalGravityWaveSpectrum(@(z) 25e-6+zeros(size(z)),1000,nModes=4,nK=8);
[S,energy] = model.generalSpectrum();
verifyEqual(testCase,model.Lr2(model.KRadialLog,1),model.g*model.h(1,:)/model.f0^2,'RelTol',1e-12);
model.assignEnergySpectrum();
verifyEqual(testCase,model.TE,energy);
verifyEqual(testCase,model.TEPSD.*model.dKLog(),energy,'AbsTol',1e-13);
verifyEqual(testCase,sum(energy,'all'),model.E,'AbsTol',1e-12);
model.assignEnergySpectrum(S);
verifyEqual(testCase,model.TE,energy,'AbsTol',1e-8);
verifyEqual(testCase,model.TEPSD.*model.dKLog(),model.TE,'AbsTol',1e-13);
end

function testRadiusQueryPreservesAssignedSpectrum(testCase)
model = InternalGravityWaveSpectrum(@(z) 25e-6+zeros(size(z)),1000,nModes=4,nK=8);
model.assignEnergySpectrum();
energy = model.TE;
density = model.TEPSD;
[~,radiusEnergy] = model.generalSpectrum(formulation="radius");
verifyEqual(testCase,sum(radiusEnergy,'all'),model.E,'RelTol',1e-5);
verifyGreaterThan(testCase,norm(radiusEnergy-energy),1e-4);
verifyEqual(testCase,model.TE,energy);
verifyEqual(testCase,model.TEPSD,density);
end
