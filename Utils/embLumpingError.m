clear
close all
clc

% Earth-Moon "lumping" error map.
%
% Computes the acceleration error from replacing separate Earth and Moon
% point masses with a single point mass at the Earth-Moon barycenter (EMB)
% using the DE440 EMB gravitational parameter:
%
%   separate: -muE*(r - rE)/|r - rE|^3 - muM*(r - rM)/|r - rM|^3
%   lumped:   -muEMB*r/|r|^3
%
% r is the spacecraft position relative to the EMB.  The error is evaluated
% on a grid of azimuth/elevation (ICRF-aligned, i.e. right ascension /
% declination about the EMB) and distance, and maximized over one year of
% DE440 Moon positions (every 6 hours).  The Sun is omitted because its
% acceleration is identical in both models and cancels in the difference.
%
% Run from the repository root.

addpath(genpath(pwd));


%% INPUTS

% Acceleration error thresholds to report [m/s^2]
thresholds = [1e-10, 1e-11, 1e-12, 1e-13, 1e-14];

% Direction grid [deg]
azDeg = 0 : 5 : 355;
elDeg = -90 : 5 : 90;

% Distance grid from EMB [km]
distKm = logspace(log10(5e5), log10(5e8), 40);

% Moon sampling: one year, every 6 hours [s]
tSec = 0 : 6*3600 : 365.25*86400;


%% LOAD EPHEMERIS

load(fullfile('Ephemeris', 'DE440t.mat'), 'eph');

if ephHdr.numCoeff(idxTime) == 0
    error('calcEphem: ephemeris has no TT - TDB series (item 15); load DE440t.mat');
end

% Use the DE440 values (not the EGM2008 / GRAIL overrides), so that
% muE + muM equals muEMB exactly and only the mass placement differs.
muE   = 1e9 * eph.mu.Earth;                 % m^3/s^2
muM   = 1e9 * eph.mu.Moon;
muEMB = 1e9 * eph.mu.EarthMoonBarycenter;
EMRAT = eph.ephHdr.EMRAT;

fprintf('(muE + muM - muEMB) / muEMB = %.3e\n', (muE + muM - muEMB) / muEMB);

% Epoch: scenario 1 start time, converted UTC -> TT (as in the run scripts)
scn = loadScenario(1);
jd0 = juliandate(datetime(scn.utc0) + seconds(69.184));


%% MOON AND EARTH POSITIONS RELATIVE TO THE EMB

nT = numel(tSec);
moonGeo = zeros(nT, 3);                     % Moon relative to Earth [m]

for k = 1 : nT
    sol = calcEphem(eph, jd0, tSec(k));
    moonGeo(k,:) = sol.Moon.pos * 1e3;
end

rE = -moonGeo / (1 + EMRAT);                % Earth relative to EMB [m]
rM =  moonGeo * EMRAT / (1 + EMRAT);        % Moon relative to EMB [m]

moonDist = vecnorm(moonGeo, 2, 2) / 1e3;
fprintf('Moon distance range: %.0f - %.0f km\n', min(moonDist), max(moonDist));


%% UNIT VECTORS FOR EACH AZ/EL GRID POINT

[AZ, EL] = meshgrid(deg2rad(azDeg), deg2rad(elDeg));     % nEl x nAz
U = [cos(EL(:)).*cos(AZ(:)), cos(EL(:)).*sin(AZ(:)), sin(EL(:))];   % N x 3
nDir = size(U, 1);


%% ERROR MAP

% maxErr(i,j): largest |a_separate - a_lumped| over all Moon samples,
% at distance i and direction j [m/s^2]
maxErr = zeros(numel(distKm), nDir);

tic;
for i = 1 : numel(distKm)

    % Spacecraft positions at this distance, one row per direction (N x 3, m)
    rSc = U * distKm(i) * 1e3;

    % Lumped gravity: a single point mass at the EMB (independent of time)
    aLumped = -muEMB * rSc ./ vecnorm(rSc, 2, 2).^3;

    for k = 1 : nT

        % Spacecraft position relative to Earth and Moon at Moon sample k
        rScEarth = rSc - rE(k,:);
        rScMoon  = rSc - rM(k,:);

        % Separate gravity: Earth and Moon point masses
        aSeparate = -muE * rScEarth ./ vecnorm(rScEarth, 2, 2).^3 ...
                    -muM * rScMoon  ./ vecnorm(rScMoon,  2, 2).^3;

        % Keep the largest error seen so far for each direction
        err = vecnorm(aSeparate - aLumped, 2, 2).';     % 1 x N
        maxErr(i,:) = max(maxErr(i,:), err);
    end
end
fprintf('Error map computed in %.1f s\n\n', toc);

worstErr = max(maxErr, [], 2);              % worst direction
bestErr  = min(maxErr, [], 2);              % best direction (worst phase)


%% PRINT RESULTS

fprintf('%12s %14s %14s\n', 'Dist (km)', 'Worst (m/s^2)', 'Best (m/s^2)');
for i = 1 : numel(distKm)
    fprintf('%12.3g %14.2e %14.2e\n', distKm(i), worstErr(i), bestErr(i));
end

% Power-law slope beyond 3 million km (expect about -4)
sel = distKm > 3e6;
p = polyfit(log(distKm(sel)), log(worstErr(sel).'), 1);
fprintf('\nPower-law slope (r > 3e6 km): %.3f\n\n', p(1));

% Distance beyond which the worst-case error is below each threshold
% (log-log interpolation on the worst-case curve)
thrDist = zeros(size(thresholds));
for m = 1 : numel(thresholds)
    thrDist(m) = exp(interp1(log(flipud(worstErr)), log(fliplr(distKm)).', ...
        log(thresholds(m))));
    fprintf('Threshold %.0e m/s^2: worst case below it for r >= %.3e km\n', ...
        thresholds(m), thrDist(m));
end


%% PLOTS

figure
set(gcf, 'Color', 'w')
set(gcf, 'Position', [200 300 1400 550]);
tl = tiledlayout(1, 2);
title(tl, 'Earth-Moon Lumping Error: Separate Bodies vs. EMB Point Mass', ...
    'FontWeight', 'Bold', 'FontSize', 16);
subtitle(tl, ['Max over one year of DE440 Moon positions (6 h sampling); ', ...
    'Sun omitted (identical in both models)']);

% Error vs distance
nexttile;
loglog(distKm, worstErr, 'LineWidth', 1.5);
hold on
grid on
loglog(distKm, bestErr, 'LineWidth', 1.5);
for m = 1 : numel(thresholds)
    yline(thresholds(m), '--', sprintf('%.0e m/s^2', thresholds(m)), ...
        'Color', [0.5 0.5 0.5], 'LabelHorizontalAlignment', 'left');
end
xline(9.25e5, ':r', 'Earth SOI', 'LineWidth', 1.2);
xlabel('Distance from Earth-Moon barycenter (km)')
ylabel('|a_{separate} - a_{lumped}| (m/s^2)')
title('Lumping Error vs. Distance')
legend('Worst direction', 'Best direction', 'Location', 'SouthWest');

% Error vs direction at the distance closest to the 1e-12 threshold
[~, iMap] = min(abs(distKm - thrDist(thresholds == 1e-12)));
nexttile;
imagesc(azDeg, elDeg, log10(reshape(maxErr(iMap,:), size(AZ))));
set(gca, 'YDir', 'normal');
cb = colorbar;
cb.Label.String = 'log_{10} max error (m/s^2)';
xlabel('Azimuth / Right Ascension (deg, ICRF)')
ylabel('Elevation / Declination (deg)')
title(sprintf('Max Error vs. Direction at %.3g km', distKm(iMap)))
