function spectra = gmSlopeStrainSpectra(N2, D, f, K, z, E0, options)
%GMSLOPESTRAINSPECTRA One-sided hydrostatic GM slope and strain spectra.
% spectra = gmSlopeStrainSpectra(N2,D,f,K,z,E0,jMax=32,omegaMax=...)
% N2 is a function of depth [s^-2], D is positive [m], f is angular [rad/s],
% K is the radial evaluation grid [rad/m], and z contains depths in [-D,0].
% E0 is the prescribed column energy per unit reference density [m^3/s^2].
% The common frequency band is abs(f) < omega < omegaMax. The upper limit
% defaults to max(N). b, N0 and jStar are the GM reference parameters.
% The modal weights are proportional to (j^2 + jStar^2)^(-slopeJ).
% The default is 5/4 for compatibility. The manuscript uses slopeJ=1.
%
% radial and towed have one row per requested depth and one column per K
% or k. Set k to a separate positive transect grid; it defaults to K.
% The vertical result uses the stretched coordinate and contains the
% column-integrated densities Lxi*E_<N*eta_x^2> and Lxi*E_<eta_z^2/N>.
% All densities are per unit angular wavenumber. Slope is one component.
% Set physicalZ to a uniform depth window and optionally physicalK to its
% transect grid. physical.slope and physical.strain are power per rad/m
% in k and per discrete kz bin (rows). The zero row is the depth mean.
% Set stretchedK to a transect grid for joint stretched slope and strain.
% Its matrices are densities per angular m (rows) and k (columns), with
% the same column integration and weights as the vertical result.

arguments
    N2 (1,1) function_handle
    D (1,1) double {mustBeFinite,mustBePositive}
    f (1,1) double {mustBeFinite,mustBeReal}
    K double {mustBeVector,mustBeNonempty,mustBeFinite,mustBePositive}
    z double {mustBeVector,mustBeNonempty,mustBeFinite,mustBeReal}
    E0 (1,1) double {mustBeFinite,mustBeNonnegative}
    options.k double {mustBeFinite,mustBePositive} = []
    options.physicalZ double {mustBeFinite,mustBeReal} = []
    options.physicalK double {mustBeFinite,mustBePositive} = []
    options.stretchedK double {mustBeFinite,mustBePositive} = []
    options.jMax (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 32
    options.omegaMax (1,1) double {mustBePositive} = Inf
    options.b (1,1) double {mustBeFinite,mustBePositive} = 1300
    options.N0 (1,1) double {mustBeFinite,mustBePositive} = 3*2*pi/3600
    options.jStar (1,1) double {mustBeFinite,mustBePositive} = 3
    options.slopeJ (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 5/4
end

z = z(:);
K = K(:).';
k = options.k(:).';
if isempty(k), k = K; end
if any(z < -D | z > 0)
    error('SlopeStrain:DepthOutOfRange', 'Depths must be between -D and 0.');
end
[N, zGrid, integralN, maximumN] = slopeStrainStratification(N2, D);
Nlocal = N(z);
Lxi = integralN(end);
f = abs(f);
omegaMax = options.omegaMax;
if isinf(omegaMax), omegaMax = maximumN; end
if f == 0 || omegaMax <= f
    error('SlopeStrain:InvalidFrequencyBand', 'GM requires 0 < abs(f) < omegaMax.');
end

b = options.b;
j = 1:options.jMax;
deltaM = pi/b;
m = j*deltaM;
c = Lxi ./ (j*pi);
H = (j.^2 + options.jStar^2).^(-options.slopeJ);
H = H/sum(H);
thetaMax = acos(f/omegaMax);
B0 = 1/thetaMax;
rossbyLength = c/f;
upperK = sqrt((omegaMax-f)*(omegaMax+f)) ./ c;

% Equations (4) and (5d-e). Keep the frequency support of each mode.
[displacement, strain] = radialAtK(K);
spectra.radial = struct('K', K, 'z', z, 'slope', displacement.*(K.^2/2), 'strain', strain);
rolloffK = 1./rossbyLength;
edges = [0, upperK, rolloffK(rolloffK < max(upperK))];
[slope, strain] = projectSlopeStrainTransect(@radialAtK, edges, k, numel(z));
spectra.towed = struct('k', k, 'z', z, 'slope', slope, 'strain', strain);

if ~isempty(options.physicalZ)
    physicalK = options.physicalK;
    if isempty(physicalK), physicalK = k; end
    window = slopeStrainPhysicalWindow(options.physicalZ, D, physicalK);
    Nwindow = N(window.z);
    phase = interp1(zGrid, integralN, window.z, 'pchip')./c;
    % Leading hydrostatic WKB displacement and its derivative, divided by
    % sqrt(g) to include the displacement polarization normalization.
    displacementPower = window.binPower(sqrt(2./(Lxi*Nwindow)).*sin(phase));
    strainPower = window.binPower(sqrt(2*Nwindow/Lxi).*cos(phase)./c);
    [slope, strain] = projectSlopeStrainTransect(@physicalRadialAtK, edges, window.k, numel(window.kz));
    spectra.physical = struct('z', window.z, 'k', window.k, 'kz', window.kz, ...
        'deltaKz', window.deltaKz, 'slope', slope, 'strain', strain);
end

% B(omega) d(omega) = B0 d(theta), omega = abs(f)/cos(theta).
% Integrate the weighted factors in (12d-e) before dividing by deltaM.
displacementMoment = B0*integral(@(theta) sin(theta).^2, 0, thetaMax, 'AbsTol', 0);
slopeMoment = B0*f^2*integral(@(theta) sin(theta).^2.*tan(theta).^2, ...
    0, thetaMax, 'AbsTol', 0);
modalDensity = E0*H/deltaM;
spectra.vertical = struct('m', [0, m], 'deltaM', deltaM, 'Lxi', Lxi, ...
    'slope', [0, modalDensity.*slopeMoment./(2*c.^2)], ...
    'strain', [0, modalDensity.*displacementMoment./c.^2]);

if ~isempty(options.stretchedK)
    stretchedK = options.stretchedK(:).';
    [slope, strain] = projectSlopeStrainTransect(@stretchedRadialAtK, edges, stretchedK, numel(j));
    zeroMode = zeros(1, numel(stretchedK));
    spectra.stretched = struct('k', stretchedK, 'm', spectra.vertical.m, 'deltaM', deltaM, ...
        'slope', [zeroMode; slope], 'strain', [zeroMode; strain]);
end

    function displacementWeight = weightAtK(Kq)
        x2 = (rossbyLength(:).*Kq).^2;
        density = (B0*H(:).*rossbyLength(:))./(1+x2);
        displacementWeight = density.*(x2./(1+x2)).*(Kq <= upperK(:));
    end

    function [etaDensity, strainDensity] = radialAtK(Kq)
        displacementWeight = weightAtK(Kq);
        etaDensity = (E0./(b*options.N0*Nlocal))*sum(displacementWeight, 1);
        strainDensity = (E0*Nlocal/(b*options.N0))*sum(displacementWeight./c(:).^2, 1);
    end

    function [etaDensity, strainDensity] = physicalRadialAtK(Kq)
        weight = E0*weightAtK(Kq);
        etaDensity = displacementPower*weight;
        strainDensity = strainPower*weight;
    end

    function [etaDensity, strainDensity] = stretchedRadialAtK(Kq)
        % Weighted WKB displacement occupies one Fourier bin per mode.
        etaDensity = (E0/deltaM)*weightAtK(Kq);
        strainDensity = etaDensity./c(:).^2;
    end
end
