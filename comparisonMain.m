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
    'as the Reference Frame for Both Simulations', 10, sl.String]);

% Compare the SSB-centric full solar system simulation for mode A and mode
% C, using the ECI reference frame.
scn1 = load('.\Regression\Scn1A-ECI-FullSol.mat');
scn2 = load('.\Regression\Scn1C-ECI-FullSol.mat');
[~, ~, sl] = comparisonPlotNbdyEph(scn1.simOut, scn2.simOut, 'ECI');
set(sl, 'String', ['Full Solar System (8 Planets) Simulation, ', ...
    'Using ECI as the Reference Frame', 10, sl.String, 10, ...
    'Deltas are smaller than SSB due to better numerical precision with ', ...
    'smaller ECI frame position values']);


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
    'Differences are due to floating point error due to large position values ', ...
    'in SSB frame compared to ECI frame']);

scn1 = load('.\Regression\Scn1A-SSB-VenJup.mat');
scn2 = load('.\Regression\Scn1B-ECI-VenJup.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + Sun, Venus, Earth, Moon, Jupiter', 10, ...
    'N-Body Propagation (SSB Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Differences are due to floating point error due to large position values ', ...
    'in SSB frame compared to ECI frame']);

scn1 = load('.\Regression\Scn1A-SSB-FullSol.mat');
scn2 = load('.\Regression\Scn1B-ECI-FullSol.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'N-Body Propagation (SSB Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Differences are due to floating point error due to large position values ', ...
    'in SSB frame compared to ECI frame']);

scn1 = load('.\Regression\Scn1A-ECI.mat');
scn2 = load('.\Regression\Scn1B-ECI.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + Sun, Earth, Moon', 10, ...
    'N-Body Propagation (ECI Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Differences are very minor, as expected (due to large planet position values), ', ...
    'as these two simulations should in theory be equivalent']);

scn1 = load('.\Regression\Scn1A-ECI-VenJup.mat');
scn2 = load('.\Regression\Scn1B-ECI-VenJup.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + Sun, Venus, Earth, Moon, Jupiter', 10, ...
    'N-Body Propagation (ECI Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Differences are very minor, as expected (due to large planet position values), ', ...
    'as these two simulations should in theory be equivalent']);

scn1 = load('.\Regression\Scn1A-ECI-FullSol.mat');
scn2 = load('.\Regression\Scn1B-ECI-FullSol.mat');
[~, tl] = comparisonPlotSpacecraft(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'N-Body Propagation (ECI Reference Frame) vs. ', ...
    'Third Body Gravity Formulation (ECI Reference Frame): ', 10, ...
    'Differences are very minor, as expected (due to large planet position values), ', ...
    'as these two simulations should in theory be equivalent']);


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
    'Differences are due to numerical error associated with large ', ...
    'SSB Position values']);

scn1 = load('.\Regression\Scn1B-ECI-FullSol.mat');
scn2 = load('.\Regression\Scn1C-ECI-FullSol.mat');
[~, tl] = comparisonPlotSpacecraft(scn2.simOut, scn1.simOut, 'ECI');
subtitle(tl, ['Spacecraft + All 8 Planets + Moon', 10, ...
    'Third Body Gravity Formulation (ECI Reference Frame) ', ...
    'vs. DE440 Ephemeris Propagation (ECI Reference Frame): ', 10, ...
    'Differences should be very minor, as both simulations are in ECI']);



%% MODE A REFERENCE FRAME COMPARISONS

% Compare pure N-Body simulations using Sun, Earth, Moon, and Spacecraft,
% using SSB and ECI reference frames
scn1 = load('.\Regression\Scn1A-SSB.mat');
scn2 = load('.\Regression\Scn1A-ECI.mat');
[~, tl] = comparisonPlotRefFrame(scn1.simOut, scn2.simOut, 'SSB', 'ECI', 'ECI', 'A');
subtitle(tl, ['Spacecraft + Sun, Earth, Moon', 10, ...
    'N-Body Propagation Comparison, SSB vs. ECI Reference Frames. ', 10, ...
    'Differences are due to numerical error from large SSB position values']);

% Compare pure N-Body simulations using Sun, Earth, Moon, and Spacecraft,
% using SSB and ECI reference frames
scn1 = load('.\Regression\Scn1A-SSB-VenJup.mat');
scn2 = load('.\Regression\Scn1A-ECI-VenJup.mat');
[~, tl] = comparisonPlotRefFrame(scn1.simOut, scn2.simOut, 'SSB', 'ECI', 'ECI', 'A');
subtitle(tl, ['Spacecraft + Sun, Venus, Earth, Moon, Jupiter', 10, ...
    'N-Body Propagation Comparison, SSB vs. ECI Reference Frames. ', 10, ...
    'Differences are due to numerical error from large SSB position values']);

% Compare pure N-Body simulations using Sun, Earth, Moon, and Spacecraft,
% using SSB and ECI reference frames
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
    'Differences are due to numerical error from large SSB position values']);