clear
close all
clc


addpath(genpath(pwd));


% Scripts to create comparison plots for scenario 2 runs.  This script 
% loads regression files, rather than running computations, since running 
% the scenarios takes a long time.
%
% Modes:
%   A: Pure N-Body formulation with Newtonian mechanics (not used here)
%   B: Defined planet remains at the origin, with select third-body gravity
%      perturbations, using DE440 ephemeris
%   C: Full solar system simulation with DE440 ephemeris


%% LOAD SCENARIOS

% Load scenarios
scn1 = load('.\Regression\Scn2B-ECI-FullSol.mat');
scn2 = load('.\Regression\Scn2C-ECI-FullSol.mat');
scn3 = load('.\Regression\Scn2C-SSB-FullSol.mat');
scn4 = load('.\Regression\Scn2C-SSB-FullSol-Lumped.mat');
scn5 = load('.\Regression\Scn2C-AUTO-FullSol.mat');
scn6 = load('.\Regression\Scn2C-AUTO-FullSol-Lumped.mat');

% Scenario 1 is run in mode B, so the output variables are CBI for
% spacecraft.  We must convert to ECI for the plotting functions to work.
scn1.simOut.spacecraft.posECI = scn1.simOut.spacecraft.posCBI;
scn1.simOut.spacecraft.velECI = scn1.simOut.spacecraft.velCBI;


%% COMPARISON 1

% Compare the mode B simulation (which here, is Earth-centric with 
% selected perturbing bodies) to the DE440 simulation, simulated in ECI
% throughout.  These are identical equations of motion, but produce
% ever-so-slightly different results due to numerical roundoff.
[~, tl] = comparisonPlotSpacecraft2(scn1.simOut, scn2.simOut, 'ECI');
subtitle(tl, ['Spacecraft + Full Solar System, ', ...
    'Third Body Gravity Formulation (ECI Reference Frame) vs. ', ...
    'DE440 Ephemeris Propagation', 10, ...
    'Identical equations of motion (Newtonian direct and indirect terms); differences are floating-point', 10, ...
    'round-off from a different order of operations, magnified ~1000x by the Earth flyby']);


%% COMPARISON 2

% Compare the mode B simulation (which here, is Earth-centric with 
% selected perturbing bodies) to the DE440 simulation in SSB.  These are
% slightly different physics models: in mode B, we use the third body
% formulation (Newtonian Earth acceleration), versus mode C SSB (DE440
% analytical Earth acceleration, due to the use of the SSB reference
% frame).
[~, tl] = comparisonPlotSpacecraft2(scn1.simOut, scn3.simOut, 'ECI');
subtitle(tl, ['Mode B (ECI, Newtonian Earth acceleration) vs. Mode C (SSB, Earth follows DE440)', 10, ...
    'Physical difference: DE440 Earth includes relativity/asteroids (~1.8e-10 m/s^2) the spacecraft does not feel;', 10, ...
    '~3.7 km by perigee, then magnified by the Earth flyby (~5,000 km at end)']);


%% COMPARISON 3

% This comparison compares mode C in the SSB frame, with and without 
% lumping.  THe main goal of this comparison is to show the effects of 
% lumping. 
[~, tl] = comparisonPlotSpacecraft2(scn3.simOut, scn4.simOut, 'SSB');
subtitle(tl, ['Mode C (SSB), Earth-Moon lumped beyond 40/45 million km vs. always separate', 10, ...
    'Lumping error builds until the switch to separate bodies at day 16.7 (~7 cm); identical physics after,', 10, ...
    'so the offset is only carried forward and magnified by the Earth flyby (~1 m at perigee, ~550 m at end)']);


%% COMPARISON 4

% This comparison shows the effect of frame switching.  Both scenarios run
% in mode C, with no lumping in either, but frame switching occurs with
% scenario 5.
[~, tl] = comparisonPlotSpacecraft2(scn3.simOut, scn5.simOut, 'SSB');
subtitle(tl, ['Mode C AUTO (frame switching) vs. Mode C SSB, no lumping', 10, ...
    'Identical (zero difference) until Earth SOI entry at day 63.5; inside the Earth/Moon SOIs, AUTO uses', 10, ...
    'Newtonian central-body accelerations instead of DE440 Earth motion (~1.8e-10 m/s^2 force-model change), magnified by the flyby']);


%% COMPARISON 5

% This comparison shows the effect of frame switching and lumped vs. 
% separate body switching.  Both scenarios run in mode C, but frame 
% switching occurs with scenario 6.  The scenarios are identical until 63.5
% days, including the lumped-->separate switch, because the force models
% are identical during this time.
[~, tl] = comparisonPlotSpacecraft2(scn4.simOut, scn6.simOut, 'SSB');
subtitle(tl, ['Mode C AUTO vs. Mode C SSB, both with Earth-Moon lumping beyond 40/45 million km', 10, ...
    'Identical (zero difference) until Earth SOI entry at day 63.5, including the lumping switch at day 16.7;', 10, ...
    'afterward, same force-model change as the unlumped comparison (Newtonian central body inside the SOIs)']);


%% COMPARISON 6

% This comparison shows the effect of lumped switching using the AUTO frame
% for both scenarios.
[~, tl] = comparisonPlotSpacecraft2(scn5.simOut, scn6.simOut, 'SSB');
subtitle(tl, ['Mode C AUTO, Earth-Moon lumped beyond 40/45 million km vs. always separate', 10, ...
    'Lumping error builds until the switch to separate bodies at day 16.7 (~7 cm), matching the Mode C SSB lumping comparison;', 10, ...
    'identical physics afterward, so the offset is only carried forward and magnified by the Earth flyby']);


%% COMPARISON 7

% This scenario compares pure physics mode (mode B propagation) to pure
% OrbitX game mode (AUTO frame with lumping).
[~, tl] = comparisonPlotSpacecraft2(scn1.simOut, scn6.simOut, 'ECI');
subtitle(tl, ['Mode C AUTO with lumping (game mode) vs. Mode B ECI (physics reference)', 10, ...
    'Dominated by the SSB leg, where the spacecraft is Newtonian but Earth follows DE440 (~3.1 km by Earth SOI entry); inside the', 10, ...
    'Earth SOI both use Newtonian Earth accelerations; lumping adds ~1 m; differences magnified by the flyby']);