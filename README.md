# InternalGravityWaveSpectrum

`InternalGravityWaveSpectrum` is a MATLAB toolbox for computing non-hydrostatic ocean internal gravity wave vertical modes and assigning wave energy from a prescribed spectrum `S(K,j)`.

## Overview

This repository provides a numerical implementation for constructing internal-wave spectral model. Given buoyancy frequency squared `N2(z)`, total depth, latitude, and a spectral function `S(K,j)`, the toolbox computes the vertical modes and the associated horizontal kinetic energy (`HKE`), vertical kinetic energy (`VKE`), and potential energy (`PE`) as functions of horizontal wavenumber, vertical mode, and depth.

The main class, `InternalGravityWaveSpectrum`, first computes the non-hydrostatic vertical modes `F(z)` and `G(z)`. The vertical-mode calculation is performed through `GLOceanKit`, which uses stretched vertical coordinates and Chebyshev-polynomial quadrature to resolve sharp vertical structure such as pycnoclines and turning-depth behavior. The quadrature points define the effective vertical grid used by the toolbox.

After the modes are computed, the class builds energy coefficients for each energy component. A user-prescribed spectrum `S(K,j)` is then normalized and integrated over horizontal-wavenumber bands and vertical modes. Multiplying the band energy by the modal energy coefficients gives `HKE`, `VKE`, and `PE` on the native `(z,K,j)` grid.

## Dependencies

Core use requires:

- MATLAB.
- This repository's `src/` directory on the MATLAB path.
- `GLOceanKit`: <https://github.com/Energy-Pathways-Group/GLOceanKit>

The examples in `src/Example/example.mlx` also use:

- `VerticalModeAtlas`: <https://github.com/JeffreyEarly/vertical-mode-atlas>

`VerticalModeAtlas` is optional. It is needed only when reading profiles directly from the global atlas. The manuscript workflows can use the four stratifications archived in the companion figure repository. You can also supply your own `N2(z)` function handle to the model.

## Installation

Clone this repository, add its source directory to your MATLAB path, and add `GLOceanKit` to your MATLAB path:

```matlab
addpath("src")
addpath(genpath("path/to/GLOceanKit"))
```

If you want to run `src/Example/example.mlx`, also add `VerticalModeAtlas` and make the atlas NetCDF file available in the path used by the example.

The local `data/` and `old/` directories are not part of the GitHub repository workflow and are not required for normal use.

## Quick Start

This minimal example uses an idealized exponential stratification and does not require `VerticalModeAtlas`.

```matlab
latExp = 33;                % Latitude [degrees]
LzExp  = 4000;              % Ocean depth [m]

L_gm = 1300;                % E-folding scale depth [m]
N0   = 3 * 2*pi / 3600;     % Surface buoyancy frequency [rad/s]

% Buoyancy frequency squared N^2(z), with z < 0 below the surface
N2funcExp = @(z) (N0.^2) .* exp(2*z/L_gm);

nModes = 128;
nK     = 256;

igwExp = InternalGravityWaveSpectrum( ...
    N2funcExp, LzExp, ...
    nModes=nModes, nK=nK, latitude=latExp);

[~,binEnergy] = igwExp.generalSpectrum( ...
    j_star=3, ...
    slope_j=1, ...
    slope_k=1, ...
    A=1);

igwExp.assignEnergySpectrum(binEnergy);

zvect = linspace(-LzExp, 0, 1000);

HKE = igwExp.verticalVariance('HKE', 'zVector', zvect);
VKE = igwExp.verticalVariance('VKE', 'zVector', zvect);
PE  = igwExp.verticalVariance('PE',  'zVector', zvect);

figure
plot(HKE*1e4, zvect, VKE*1e4, zvect, PE*1e4, zvect)
xlabel('Variance [cm^2 s^{-2}]')
ylabel('Depth [m]')
legend('HKE', 'VKE', 'PE')
grid on
```

## Example Workflow

The live script `src/Example/example.mlx` demonstrates the workflow used for comparing three stratification profiles:

- idealized exponential stratification,
- Northeast Pacific, using `N2(z)` from `VerticalModeAtlas`,
- Agulhas region, using `N2(z)` from `VerticalModeAtlas`.

The example initializes one `InternalGravityWaveSpectrum` object per stratification, applies the same generalized spectrum to each case, assigns energy to the model, and compares how stratification changes the resulting energy distributions.

The main diagnostics used in the example are:

```matlab
verticalVariance('HKE', 'zVector', zvect)
verticalVariance('VKE', 'zVector', zvect)
verticalVariance('PE',  'zVector', zvect)

energyAtHorizontalWavenumber(z, 'HKE')
energyAtHorizontalWavenumber(z, 'VKE')
energyAtHorizontalWavenumber(z, 'PE')

energyAtFrequencies(z, 'HKE', omegaVector=omegaVector)
energyAtFrequencies(z, 'VKE', omegaVector=omegaVector)
energyAtFrequencies(z, 'PE',  omegaVector=omegaVector)
```

Rendered figures from this workflow are included in `img/`.

### Slope and strain spectra

`gmSlopeStrainSpectra` computes the hydrostatic GM reference. Pass `slopeJ=1`
to use the manuscript's modal weights proportional to $1/(j^2 + j_\ast^2)$.
Omitting `slopeJ` retains the previous exponent of 5/4.
`nonhydrostaticSlopeStrainSpectra` reads the energy bins of an
`InternalGravityWaveSpectrum` object after `assignEnergySpectrum`. Both return
one-component slope and vertical strain spectra on radial, transect, and
stretched vertical wavenumber axes in rad/m. They also support projections onto
physical vertical-wavenumber bands in a selected depth window.

To run the side-by-side example from the repository root, load GLOceanKit
on the path, then evaluate the text script explicitly. MATLAB's `run` gives
precedence to the existing live script with the same name.

```matlab
addpath('src')
eval(fileread('src/Example/example.m'))
```

To specify the horizontal grid, pass an increasing vector of `nK` angular
wavenumbers in rad/m as the `KRadial` constructor option. The default grid
continues to be determined from the stratification.

### Manuscript figure workflows

The revised manuscript figures are available in the companion repository
[NonHydrostaticInternalWaves](https://github.com/leticiafabre/NonHydrostaticInternalWaves).
To reproduce Figures 3–6 from the archived stratifications, add the internal
mode solver and Chebfun to the MATLAB path and run these commands from the
toolbox root.

```matlab
addpath('path/to/NonHydrostaticInternalWaves/src')
reproduceRevisedSpectra(pwd)
```

The launcher passes the Northeast Pacific and Agulhas profiles to
`paperFigureModels` through the `profiles` option and the survey profile
through `restrictedRadialOptions.profile`. Each profile supplies model
`latitude` and `longitude` in degrees, `z` in metres increasing from the
bottom to zero, and `N2` in s⁻² at the same depths.

To read the original NetCDF file directly instead, add VerticalModeAtlas
to the MATLAB path and run the following commands for Figures 4 and 5.

```matlab
addpath('src','src/Example')
atlasFile = "path/to/VerticalModeAtlas-01.nc";
models = paperFigureModels(atlasFile=atlasFile);
paperFigures45(models);
```

Both models use a modal exponent of 1 and a roll-off mode of 3 in Figures 3–6.
The frequency and horizontal-wavenumber spectra use 128 vertical modes and
256 radial wavenumbers spanning 2000 km to 100 m. The models and exported
figures are cached under `data/`. The `modeNumber/` subdirectories keep the
revised spectra separate from earlier results. The companion repository's
`reproduceRevisedSpectra` runs Figures 3–6 together.

For the two-band towed slope and strain comparison with Vladoiu et al. (2022),
run `exampleRestrictedRadial.m`. Its defaults use 128 vertical modes and 300
radial wavenumbers spanning 100 km to 10 m, display wavelengths from 100 km
to 50 m, and average GM spectra in ten horizontal bins per decade.
The comparison stores spectra under `modeNumber/GM_mj1/` to keep them
separate from results computed with the earlier GM exponent.
The optional `atlasFile` variable above also applies to this script.
`paperCutoffSensitivity.m` reproduces the spectral-support sensitivity analysis.

## Spectral Functions

The default `generalSpectrum` uses vertical mode number and includes the non-hydrostatic Jacobian when integrating energy over each horizontal wavenumber bin. Its second output can be assigned directly.

```matlab
[S,binEnergy] = igw.generalSpectrum(j_star=3, slope_j=1, slope_k=1, A=1);
igw.assignEnergySpectrum(binEnergy);
```

The first output is the density `S(K,j)`. To reproduce the original deformation-radius weighting, pass `formulation="radius"` to `generalSpectrum`. You can also pass a custom density to `assignEnergySpectrum`, which integrates it over each wavenumber bin.

Available spectrum tools include:

- `generalSpectrum`: tunable spectrum with vertical-mode and horizontal-wavenumber slopes.
- `gmSpectrum`: Garrett-Munk type internal-wave spectrum.
- `frequencyLocalizedSpectrum`: spectrum localized around a target frequency and vertical mode.
- `tidalSpectrum`: M2 tidal wrapper around `frequencyLocalizedSpectrum`.
- `fSpectrum`: near-inertial wrapper centered at the Coriolis frequency `f0`.
- `fM2Spectrum`: wrapper centered at `f0 + omega_M2`.

You can list the named spectrum constructors from MATLAB:

```matlab
igw.listAvailableSpectra();
```

## Random Realizations

The deterministic spectrum gives the expected total energy in each `(K,j)` band. The method `randomRealization` produces a stochastic realization by treating the internal-wave field as an ensemble of independent linear waves with zero-mean Gaussian amplitudes.

Each band energy is distributed among the independent waves in that band. The summed squared amplitude then follows a chi-squared statistic, so the random realization preserves the expected band energy while allowing finite-sample variability.

## Coordinate Conventions and Limitations

- Depth is negative below the surface: `z < 0`, with `z = 0` at the surface.
- Latitude must be away from the equator; the constructor rejects latitudes within about 5 degrees of the equator.
- Very high latitudes are also rejected by the constructor.
- Horizontal wavenumber `K` is radial and log-spaced.
- Frequencies satisfy approximately `f0 < omega < sqrt(N2max)`.
- Energy components are requested with `'HKE'`, `'VKE'`, `'PE'`, or `'TE'`.
- Some diagnostics currently assume scalar vertical-position queries.

## Examples and Figures

Examples are available in:

- `src/Example/example.mlx`
- `src/Example/QuadraturePoints.mlx`

Figures in `img/` show example outputs, including vertical-structure comparisons, horizontal-wavenumber spectra, frequency spectra, radius-of-deformation diagnostics, and quadrature-point diagnostics.

## Testing Status

`src/unitTest/TestSlopeStrainSpectra.m` tests the GM and non-hydrostatic slope
and strain diagnostics. Run it with `runtests` after configuring the toolbox
and its dependencies. Other tests in `src/unitTest/` may require updates for
the current API.

## References

For the numerical vertical-mode calculation, see Early (2020) and Jeffrey et al. (2021).

## Author

Developed by Leticia Fabre-Lima, Jeffrey Early and Miles Sundermeyer for research on internal gravity wave spectra.
