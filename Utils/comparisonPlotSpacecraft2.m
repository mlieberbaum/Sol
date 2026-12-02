function [fh, tl] = comparisonPlotSpacecraft2(scn1, scn2, frame)

    % Compares simulation results of spacecraft position and velocity
    % between two simulations, in the specified frame.  Copy of
    % comparisonPlotSpacecraft.m, specifically designed for scenario 2
    % plots.

    floorValPos = 1e-10;
    floorValVel = 1e-18;

    % Check time alignment
    assert(isequal(scn1.t, scn2.t), 'Simulation time vectors must match');
    

    % Initialize the figure and tiled layout
    fh = figure;
    set(gcf, 'Color', 'w')
    set(gcf, 'Position', [580 770 1250 490]);
    tl = tiledlayout(1, 2);
    title(tl, ['Spacecraft Trajectory Simulation Comparison: ', frame, ' Frame'], ...
        'FontWeight', 'Bold', 'FontSize', 16);


    % Spacecraft position delta.
    nexttile;
    hold on
    grid on
    if strcmp(frame, 'SSB')
        h = plot(scn1.t ./ 86400, vecnorm(scn1.spacecraft.posSSB - scn2.spacecraft.posSSB));
    elseif strcmp(frame, 'ECI')
        h = plot(scn1.t ./ 86400, vecnorm(scn1.spacecraft.posECI - scn2.spacecraft.posECI));
    end
    yline(floorValPos, ':', 'Identical (zero difference)', 'LabelHorizontalAlignment', 'left', 'LineWidth', 2);
    h.YData(h.YData == 0) = floorValPos;
    xlabel('Time (days)')
    ylabel('m')
    title('Spacecraft Position Delta')
    legend(frame, 'Location', 'Best');
    set(gca, 'yscale', 'log')


    % Spacecraft velocity delta.
    nexttile;
    hold on
    grid on
    if strcmp(frame, 'SSB')
        h = plot(scn1.t ./ 86400, vecnorm(scn1.spacecraft.velSSB - scn2.spacecraft.velSSB));
    elseif strcmp(frame, 'ECI')
        h = plot(scn1.t ./ 86400, vecnorm(scn1.spacecraft.velECI - scn2.spacecraft.velECI));
    end
    yline(floorValVel, ':', 'Identical (zero difference)', 'LabelHorizontalAlignment', 'left', 'LineWidth', 2);
    h.YData(h.YData == 0) = floorValVel;
    xlabel('Time (days)')
    ylabel('m/s')
    title('Spacecraft Velocity Delta')
    legend(frame, 'Location', 'Best');
    set(gca, 'yscale', 'log')

end