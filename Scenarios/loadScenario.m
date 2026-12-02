function scn = loadScenario(scnId, lumpedGravThresh)

    if nargin == 1
        scn.lumpedGravThresh = [0 0];
    else
        scn.lumpedGravThresh = lumpedGravThresh;
    end

    % Spacecraft initial state (ECI frame)
    if scnId == 1

        % Initial sim time
        scn.utc0 = [2025 3 16 12 0 0];

        % Spacecraft initial state
        scn.r0ECI = [ 6958.375530
                      4083.806800
                      2257.587178 ] * 1e3;
        scn.v0ECI = [ -5.05758990
                       6.05637810
                       4.63305774] * 1e3;

        % Simulation time parameters
        scn.dt = 1.0;
        scn.tf = 172800;

    elseif scnId == 2

        % Initial sim time (UTC)
        scn.utc0 = [2025 3 9 21 44 31];

        % Spacecraft initial state (ECI frame), 50 million km from the EMB
        scn.r0ECI = [ 10303265.895819
                      48072120.265565
                       9124259.626262 ] * 1e3;
        scn.v0ECI = [ -2.592548238
                      -5.120164377
                      -1.144822816 ] * 1e3;

        % Simulation time parameters
        scn.dt = 10.0;
        scn.tf = 9812090;

    else

        error('scnId must be 1 or 2');

    end

end