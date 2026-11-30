clear
close all
clc


addpath(genpath(pwd));


% Scripts to create comparison plots.  This script loads regression files,
% rather than running computations, since running the scenarios takes a
% long time.
%
% Modes:
%   A: Pure N-Body formulation with Newtonian mechanics
%   B: Defined planet remains at the origin, with select third-body gravity
%      perturbations, using DE440 ephemeris
%   C: Full solar system simulation with DE440 ephemeris

%% MODE A TO MODE C

% Compare the SSB-centric full solar system simulation for mode A and mode
% C, using the SSB reference frame.
scn1 = load('.\Regression\Scn1A-SSB-FullSol.mat');
scn2 = load('.\Regression\Scn1C-SSB-FullSol.mat');
[~, ~, sl] = comparisonPlotNbdyEph(scn1.simOut, scn2.simOut, 'SSB');
set(sl, 'String', ['Full Solar System (8 Planets) Simulation, Using SSB ', ...
    'as the Reference Frame for Both Simulations', 10, sl.String, 10, ...
    'Planets: Mercury ~65 m (no relativity in N-body); Moon ~10 m (no Earth oblateness/tides); outer planets: round-off', 10, ...
    'Spacecraft ECI ~4 m: mode C-SSB spacecraft is Newtonian, but Earth follows DE440 (relativity, asteroids)']);

% Compare the ECI-centric full solar system simulation for mode A and mode
% C, using the ECI reference frame.
% Note: mode C ECI subtracts Earth's Newtonian acceleration from the same
% bodies the spacecraft feels (not the DE440 analytical Earth acceleration).
% The DE440 value includes relativity/asteroids that the spacecraft model
% lacks, which previously produced ~4 m of spacecraft delta here over 48 h.
% With the Newtonian formulation, the spacecraft ECI delta is ~1 mm. Planet
% deltas are unaffected (mode A integrated planets vs. DE440).
scn1 = load('.\Regression\Scn1A-ECI-FullSol.mat');
scn2 = load('.\Regression\Scn1C-ECI-FullSol.mat');
[~, ~, sl] = comparisonPlotNbdyEph(scn1.simOut, scn2.simOut, 'ECI');
set(sl, 'String', ['Full Solar System (8 Planets) Simulation, ', ...
    'Using ECI as the Reference Frame', 10, sl.String, 10, ...
    'Planet deltas include mode A''s ~2.8 m Earth error (shared by all ECI positions)', 10, ...
    'Spacecraft agrees to ~1 mm: DE440 sim uses the same Newtonian Earth acceleration as N-Body Sim']);


%% MODE A TO MODE B COMPARISONS

% Compare the mode A (pure N-body) simulations, in the SSB frame, to the
% mode B simulations (which here, are Earth-centric with selected
% perturbing bodies).
scn1 = load('.\Regression\Scn1A-SSB.mat');
scn2 = load('.\Regression\Scn1B-ECI.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + Sun, Earth, Moon', 10, ...
    'N-Body Propagation (SSB Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Differences are caused by floating point error due to large position values ', ...
    'in SSB frame compared to ECI frame']);

scn1 = load('.\Regression\Scn1A-SSB-VenJup.mat');
scn2 = load('.\Regression\Scn1B-ECI-VenJup.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + Sun, Venus, Earth, Moon, Jupiter', 10, ...
    'N-Body Propagation (SSB Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Differences are caused by floating point error due to large position values ', ...
    'in SSB frame compared to ECI frame']);

scn1 = load('.\Regression\Scn1A-SSB-FullSol.mat');
scn2 = load('.\Regression\Scn1B-ECI-FullSol.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'N-Body Propagation (SSB Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Differences are caused by floating point error due to large position values ', ...
    'in SSB frame compared to ECI frame']);

% Same as above, now using the ECI frame for both sims
scn1 = load('.\Regression\Scn1A-ECI.mat');
scn2 = load('.\Regression\Scn1B-ECI.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + Sun, Earth, Moon', 10, ...
    'N-Body Propagation (ECI Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Same spacecraft equations; mode A integrates the planets, mode B uses DE440.', 10, ...
    'mm-level deltas come from mode A''s planet drift (mainly the Moon) acting on the spacecraft']);

scn1 = load('.\Regression\Scn1A-ECI-VenJup.mat');
scn2 = load('.\Regression\Scn1B-ECI-VenJup.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + Sun, Venus, Earth, Moon, Jupiter', 10, ...
    'N-Body Propagation (ECI Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Same spacecraft equations; mode A integrates the planets, mode B uses DE440.', 10, ...
    'mm-level deltas come from mode A''s planet drift (mainly the Moon) acting on the spacecraft']);

scn1 = load('.\Regression\Scn1A-ECI-FullSol.mat');
scn2 = load('.\Regression\Scn1B-ECI-FullSol.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'N-Body Propagation (ECI Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Same spacecraft equations; mode A integrates the planets, mode B uses DE440.', 10, ...
    'mm-level deltas come from mode A''s planet drift (mainly the Moon) acting on the spacecraft']);


%% MODE B TO MODE C COMPARISON

% Compares mode B (STK mode) to mode C (full solar system acceleration
% model).  Spacecraft only, since mode B does not compute Earth position
% wrt. solar system barycenter.

scn1 = load('.\Regression\Scn1B-ECI-FullSol.mat');
scn2 = load('.\Regression\Scn1C-SSB-FullSol.mat');
[~, tl] = comparisonPlotSpacecraft(scn2.simOut, scn1.simOut, 'ECI');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'Third Body Gravity Formulation (ECI Reference Frame) ', ...
    'vs. DE440 Ephemeris Propagation (SSB Reference Frame): ', 10, ...
    '~4 m difference is physical: the spacecraft is Newtonian, but Earth follows DE440, which includes', 10, ...
    'relativity and asteroids (~1.8e-10 m/s^2) the spacecraft does not feel']);

% Note: with mode C ECI using Earth's Newtonian acceleration from the same
% bodies as the spacecraft, modes B and C ECI solve identical equations of
% motion; the ~0.1 mm residual is floating-point round-off. Previously, mode
% C ECI used DE440's analytical Earth acceleration (which includes
% relativity/asteroids the spacecraft does not feel), giving a ~4 m delta.
scn1 = load('.\Regression\Scn1B-ECI-FullSol.mat');
scn2 = load('.\Regression\Scn1C-ECI-FullSol.mat');
[~, tl] = comparisonPlotSpacecraft(scn2.simOut, scn1.simOut, 'ECI');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'Third Body Gravity Formulation (ECI Reference Frame) ', ...
    'vs. DE440 Ephemeris Propagation (ECI Reference Frame): ', 10, ...
    'Identical equations of motion (same Newtonian direct and indirect terms);', 10, ...
    '~0.1 mm residual is floating-point round-off']);



%% MODE A REFERENCE FRAME COMPARISONS

% Compare pure N-Body simulations using Sun, Earth, Moon, and Spacecraft,
% using SSB and ECI reference frames
scn1 = load('.\Regression\Scn1A-SSB.mat');
scn2 = load('.\Regression\Scn1A-ECI.mat');
[~, tl] = comparisonPlotRefFrame(scn1.simOut, scn2.simOut, 'SSB', 'ECI', 'ECI', 'A');
subtitle(tl, ['Spacecraft + Sun, Earth, Moon', 10, ...
    'N-Body Propagation Comparison, SSB vs. ECI Reference Frames. ', 10, ...
    'Differences are due to numerical error from large SSB position values']);

% Compare pure N-Body simulations using Sun, Venus, Earth, Moon, Jupiter, 
% and Spacecraft, using SSB and ECI reference frames
scn1 = load('.\Regression\Scn1A-SSB-VenJup.mat');
scn2 = load('.\Regression\Scn1A-ECI-VenJup.mat');
[~, tl] = comparisonPlotRefFrame(scn1.simOut, scn2.simOut, 'SSB', 'ECI', 'ECI', 'A');
subtitle(tl, ['Spacecraft + Sun, Venus, Earth, Moon, Jupiter', 10, ...
    'N-Body Propagation Comparison, SSB vs. ECI Reference Frames. ', 10, ...
    'Differences are due to numerical error from large SSB position values']);

% Compare pure N-Body simulations using Spacecraft and all planets, using 
% SSB and ECI reference frames
scn1 = load('.\Regression\Scn1A-SSB-FullSol.mat');
scn2 = load('.\Regression\Scn1A-ECI-FullSol.mat');
[~, tl] = comparisonPlotRefFrame(scn1.simOut, scn2.simOut, 'SSB', 'ECI', 'ECI', 'A');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'N-Body Propagation Comparison, SSB vs. ECI Reference Frames. ', 10, ...
    'Differences are due to numerical error from large SSB position values']);


%% MODE C REFERENCE FRAME COMPARISONS

% Compare full solar system simulations using SSB and ECI reference frames
scn1 = load('.\Regression\Scn1C-SSB-FullSol.mat');
scn2 = load('.\Regression\Scn1C-ECI-FullSol.mat');
[~, tl] = comparisonPlotRefFrame(scn1.simOut, scn2.simOut, 'SSB', 'ECI', 'ECI', 'C');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'DE440 Propagation Comparison, SSB vs. ECI Reference Frames. ', 10, ...
    'Planets: round-off only (both runs read the same DE440 positions)', 10, ...
    'Spacecraft ~4 m: C-SSB Earth follows DE440 (incl. relativity/asteroids) but the spacecraft is Newtonian;', 10, ...
    'C-ECI uses Newtonian acceleration for both, so the extra Earth acceleration cancels']);