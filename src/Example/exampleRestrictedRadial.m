% Reproduce the two-band Atlas comparison with 300 radial wavenumbers
% spanning 100 km to 10 m and 128 vertical modes by default, with displayed
% wavelengths of 100 km to 50 m. Run from the repo root.
% To reuse another saved run, set restrictedRadialOptions to a struct with
% nModes, nK and wavelengthLimits = [shortest, longest] in meters.
% displayWavelengthLimits optionally sets a smaller plotted range in meters.
% gmBinsPerDecade = 10 averages GM in horizontal bins; use 0 for raw spectra.
% The model and spectra are cached under data/ for subsequent figure edits.
addpath('src')
restrictedRadialRun = true;
useHybridStratification = false;
eval(fileread('src/Example/example.m'));
clear restrictedRadialRun
