clear
close all
clc


% Run all regression scenarios


addpath('Ephemeris');
addpath('Scenarios');
addpath('Regression');
addpath('Utils');



%% INPUTS

% Scenario to use, 1 or 2.  1 is a closed Earth orbit, and 2 is a
% hyperbolic Earth flyby.
scn = [repmat(loadScenario(1), 11, 1) ; repmat(loadScenario(2), 3, 1) ; 
    loadScenario(2, [40e9 45e9]) ; loadScenario(2) ; loadScenario(2, [40e9 45e9])];

% Central body: 'SSB' = Solar System Barycenter, 'Sun', 'Moon', 'Earth', or
% 'Auto'
centralBody = {'SSB', 'SSB', 'SSB', 'ECI', 'ECI', 'ECI', 'ECI', 'ECI', 'ECI', 'SSB', 'ECI', ...
    'ECI', 'ECI', 'SSB', 'SSB', 'AUTO', 'AUTO'};

% Bodies for the simulation
ephNames = ...
    {...
        {'Sun', 'Earth', 'Moon'}
        {'Sun', 'Venus', 'Earth', 'Moon', 'Jupiter'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Earth', 'Moon'}
        {'Sun', 'Venus', 'Earth', 'Moon', 'Jupiter'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Earth', 'Moon'}
        {'Sun', 'Venus', 'Earth', 'Moon', 'Jupiter'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
        {'Sun', 'Mercury', 'Venus', 'Earth', 'Moon', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Pluto'}
    };

% Mode ('A' = Pure N-Body, 'B' = DE440 Ephemeris, Select 3rd Bodies, 
% 'C' = DE440 Ephemeris Full Solar System Simulation)
modes = {'A', 'A', 'A', 'A', 'A', 'A', 'B', 'B', 'B', 'C', 'C', 'B', 'C', 'C', 'C', 'C', 'C'};

% Downsample factors (to match to regression)
downsampleFactors = [10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 50, 50, 50, 50, 50, 50];

% Regression files
regressionFiles = ...
    {...
        'Scn1A-SSB.mat', 'Scn1A-SSB-VenJup.mat', 'Scn1A-SSB-FullSol.mat', ...
        'Scn1A-ECI.mat', 'Scn1A-ECI-VenJup.mat', 'Scn1A-ECI-FullSol.mat', ...
        'Scn1B-ECI.mat', 'Scn1B-ECI-VenJup.mat', 'Scn1B-ECI-FullSol.mat', ...
        'Scn1C-SSB-FullSol.mat', 'Scn1C-ECI-FullSol.mat', ...
        'Scn2B-ECI-FullSol.mat', 'Scn2C-ECI-FullSol.mat', 'Scn2C-SSB-FullSol.mat', ...
        'Scn2C-SSB-FullSol-Lumped.mat', 'Scn2C-AUTO-FullSol.mat', 'Scn2C-AUTO-FullSol-Lumped.mat'
    };



%% LOAD SOLAR SYSTEM

% Load DE440 solution
load("Ephemeris\DE440t.mat", "eph");

% Update Earth and Moon mu parameters using EGM-2008 and GGGRX-1200 gravity
% model values
eph.mu.Earth = 398600.4415;
eph.mu.Moon = 4902.8001224453;
eph.mu.EarthMoonBarycenter = eph.mu.Earth + eph.mu.Moon;



%% RUN SIMULATION

simOut = cell(1, numel(scn));

tic;

parfor i = 1 : numel(scn)

    if strcmp(modes{i}, 'A')
        if strcmp(centralBody{i}, 'SSB')
            simOut{i} = runSimModeA_SSB(scn(i), eph, ephNames{i}, downsampleFactors(i));
        elseif strcmp(centralBody{i}, 'ECI')
            simOut{i} = runSimModeA_ECI(scn(i), eph, ephNames{i}, downsampleFactors(i));
        end

    elseif strcmp(modes{i}, 'B')
        simOut{i} = runSimModeB(scn(i), eph, ephNames{i}, 'Earth', downsampleFactors(i));

    elseif strcmp(modes{i}, 'C')
        if strcmp(centralBody{i}, 'SSB')
            simOut{i} = runSimModeC_SSB(scn(i), eph, ephNames{i}, downsampleFactors(i));
        elseif strcmp(centralBody{i}, 'ECI')
            simOut{i} = runSimModeC_ECI(scn(i), eph, ephNames{i}, downsampleFactors(i));
        elseif strcmp(centralBody{i}, 'AUTO')
            simOut{i} = runSimModeC_AUTO(scn(i), eph, ephNames{i}, downsampleFactors(i));
        end

    end
    
    chk = load(regressionFiles{i});
    if isequal(chk.simOut, simOut{i})
        fprintf([regressionFiles{i}, ' case passed!\n'])
    else
        warning(['Error: Regression for scenario ', num2str(i), ' failed']);
    end
end

toc;
