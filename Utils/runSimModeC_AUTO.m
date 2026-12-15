function simOut = runSimModeC_AUTO(scn, eph, ephNames, downsampleFactor)


    %% SIM TIME PARAMETERS

    % Sim time vector
    simOut.t = 0 : scn.dt : scn.tf;
    npts = numel(simOut.t);

    % Epoch data
    simOut.utc = datevec(datetime(scn.utc0) + seconds(simOut.t)).';
    simOut.TT = datevec(datetime(simOut.utc.') + seconds(69.184)).';
    simOut.JDTT = juliandate(datetime(simOut.TT.')).';


    %% SPHERE OF INFLUENCE RADII

    % For this demonstration, we just care about Earth and moon
    rSoiEarth = 925000000;
    rSoiMoon = 66100000;

    % Hysteresis: switch inward at the SOI radius, outward at this factor
    % times the SOI radius
    soiExitFactor = 1.1;

    % Frame names; simOut.frame logs the index into this list
    % (1 = SSB, 2 = ECI, 3 = MCI)
    frameNames = {'SSB', 'ECI', 'MCI'};


    %% PREALLOCATE OUTPUT ARRAYS

    % Spacecraft
    simOut.spacecraft.posSSB = zeros(3, npts);
    simOut.spacecraft.velSSB = zeros(3, npts);
    simOut.spacecraft.posECI = zeros(3, npts);
    simOut.spacecraft.velECI = zeros(3, npts);
    simOut.spacecraft.posMCI = zeros(3, npts);
    simOut.spacecraft.velMCI = zeros(3, npts);

    % Propagation frame and lumped gravity flag at each time step
    simOut.frame = zeros(1, npts);
    simOut.lumped = zeros(1, npts);

    for idx = 1 : numel(ephNames)
        simOut.(ephNames{idx}).posSSB = zeros(3, npts);
        simOut.(ephNames{idx}).velSSB = zeros(3, npts);
    end

    simOut.Moon.posECI = zeros(3, npts);
    simOut.Moon.velECI = zeros(3, npts);
    simOut.EarthMoonBarycenter.posSSB = zeros(3, npts);
    simOut.EarthMoonBarycenter.velSSB = zeros(3, npts);

    % Logging of raw state vector used for propagation
    simOut.xk = zeros(6, npts);



    %% INITIAL CONDITIONS

    % Planets
    jd0 = splitJulianDateTT(simOut.TT(:,1));
    sol = calcEphem(eph, jd0);

    for idx = 1 : numel(ephNames)
        simOut.(ephNames{idx}).posSSB(:,1) = sol.(ephNames{idx}).pos.' * 1e3;
        simOut.(ephNames{idx}).velSSB(:,1) = sol.(ephNames{idx}).vel.' * 1e3;
    end

    simOut.EarthMoonBarycenter.posSSB(:,1) = sol.EarthMoonBarycenter.pos.' * 1e3;
    simOut.EarthMoonBarycenter.velSSB(:,1) = sol.EarthMoonBarycenter.vel.' * 1e3;

    % calcEphem returns the moon relative to the Earth
    simOut.Moon.posECI(:,1) = simOut.Moon.posSSB(:,1);
    simOut.Moon.velECI(:,1) = simOut.Moon.velSSB(:,1);
    simOut.Moon.posSSB(:,1) = simOut.Moon.posSSB(:,1) + simOut.Earth.posSSB(:,1);
    simOut.Moon.velSSB(:,1) = simOut.Moon.velSSB(:,1) + simOut.Earth.velSSB(:,1);

    % Spacecraft initial conditions are given in ECI, so we must compute
    % the origin of the ECI frame in SSB.
    simOut.spacecraft.posSSB(:,1) = sol.Earth.pos.' * 1e3 + scn.r0ECI;
    simOut.spacecraft.velSSB(:,1) = sol.Earth.vel.' * 1e3 + scn.v0ECI;
    simOut.spacecraft.posECI(:,1) = scn.r0ECI;
    simOut.spacecraft.velECI(:,1) = scn.v0ECI;
    simOut.spacecraft.posMCI(:,1) = scn.r0ECI - sol.Moon.pos.' * 1e3;
    simOut.spacecraft.velMCI(:,1) = scn.v0ECI - sol.Moon.vel.' * 1e3;


    %% PROPAGATION FRAME SETUP

    % Determine the reference frame we'll be propagating in based on
    % distance from bodies.  At startup, go directly to the deepest SOI
    % containing the spacecraft.
    if norm(simOut.spacecraft.posMCI(:,1)) <= rSoiMoon
        frame = 'MCI';
    elseif norm(simOut.spacecraft.posECI(:,1)) <= rSoiEarth
        frame = 'ECI';
    else
        frame = 'SSB';
    end

    % Running spacecraft state, expressed in the current propagation frame.
    % This is carried from step to step (not rebuilt from the logged SSB
    % arrays), so the state is never routed through large SSB coordinates
    % while propagating relative to Earth or Moon.
    switch frame
        case 'SSB'
            xk = [simOut.spacecraft.posSSB(:,1) ; simOut.spacecraft.velSSB(:,1)];
        case 'ECI'
            xk = [simOut.spacecraft.posECI(:,1) ; simOut.spacecraft.velECI(:,1)];
        case 'MCI'
            xk = [simOut.spacecraft.posMCI(:,1) ; simOut.spacecraft.velMCI(:,1)];
    end

    simOut.frame(1) = find(strcmp(frame, frameNames));
    simOut.xk(:,1) = xk;



    %% LUMPED GRAVITY SETUP

    % Lumped and separated eph names
    idxEphEarthMoon = sort([find(ismember(ephNames, 'Earth')), find(ismember(ephNames, 'Moon'))]);

    if numel(idxEphEarthMoon) ~= 2
        error('This demonstration requires both Earth and Moon');
    end

    ephNamesSeparate = ephNames;
    ephNamesLumped = ephNames;
    ephNamesLumped(idxEphEarthMoon(2)) = [];
    ephNamesLumped{idxEphEarthMoon(1)} = 'EarthMoonBarycenter';


    %% INITIAL LUMPED GRAVITY STATE

    % Lumped gravity is only used outside the planet's SOI (SSB frame) and
    % beyond the first element of the switching boundary vector
    useLumped = false;

    if strcmp(frame, 'SSB') && any(scn.lumpedGravThresh > 0)

        posRelEarthMoonBarycenter = norm(simOut.spacecraft.posSSB(:,1) - simOut.EarthMoonBarycenter.posSSB(:,1));

        if posRelEarthMoonBarycenter > scn.lumpedGravThresh(1)
            useLumped = true;
        end

    end

    simOut.lumped(1) = useLumped;


    %% RUN SIMULATION

    for idx = 1 : npts-1

        % Propagate state
        tk = simOut.t(idx);
        h = scn.dt;

        % Ephemeris states at t_k (m, m/s): Earth relative to SSB, Moon
        % relative to Earth.  The Moon's geocentric state is used directly
        % (not Moon_SSB - Earth_SSB) to avoid cancellation error.
        xEarth = [simOut.Earth.posSSB(:,idx) ; simOut.Earth.velSSB(:,idx)];
        xMoon  = [simOut.Moon.posECI(:,idx)  ; simOut.Moon.velECI(:,idx)];

        % Distances to Earth and Moon, computed from the current-frame state
        switch frame
            case 'SSB'
                posRelEarth = norm(xk(1:3) - xEarth(1:3));
                posRelMoon  = norm(xk(1:3) - xEarth(1:3) - xMoon(1:3));
            case 'ECI'
                posRelEarth = norm(xk(1:3));
                posRelMoon  = norm(xk(1:3) - xMoon(1:3));
            case 'MCI'
                posRelEarth = norm(xk(1:3) + xMoon(1:3));
                posRelMoon  = norm(xk(1:3));
        end


        % Propagation frame logic: switch reference frames inwards when
        % crossing the SOI threshold.  Switch reference frames outwards
        % when crossing soiExitFactor x the SOI threshold.  The code below
        % is simplified for Earth, Moon, and Sun.  Full C++ simulation will
        % have more general logic.  The state transformation is applied at
        % the start of the step, so all four RK4 stages use one frame.
        switch frame
            case 'SSB'
                if posRelEarth <= rSoiEarth
                    frame = 'ECI';
                    xk = xk - xEarth;
                end
            case 'ECI'
                if posRelMoon <= rSoiMoon
                    frame = 'MCI';
                    xk = xk - xMoon;
                elseif posRelEarth > soiExitFactor * rSoiEarth
                    frame = 'SSB';
                    xk = xk + xEarth;
                end
            case 'MCI'
                if posRelMoon > soiExitFactor * rSoiMoon
                    frame = 'ECI';
                    xk = xk + xMoon;
                end
        end


        % Lumped gravity logic: only runs if the lumped gravity threshold
        % in the scenario structure is greater than zero, and only while
        % propagating in the SSB frame (the initial state is set before
        % the loop).  If outside the threshold (useLumped = true), require
        % distance to the Earth-Moon barycenter to fall below the first
        % element of the switching boundary vector to turn off useLumped.
        % If inside the threshold (useLumped = false), require distance
        % from the Earth-Moon barycenter to exceed the second element of
        % the switching boundary vector to turn useLumped on.  This
        % applies a hysteresis band.
        if strcmp(frame, 'SSB') && any(scn.lumpedGravThresh > 0)

            posRelEarthMoonBarycenter = norm(xk(1:3) - simOut.EarthMoonBarycenter.posSSB(:,idx));

            if useLumped == true  % Currently using lumped gravity (far away)
                if posRelEarthMoonBarycenter <= scn.lumpedGravThresh(1)
                    useLumped = false;  % Turn on separate bodies
                end
            elseif useLumped == false  % Currently using separate body gravity (close)
                if posRelEarthMoonBarycenter > scn.lumpedGravThresh(2)
                    useLumped = true;   % Turn off separate bodies
                end
            end

        end

        % Inside a planet's SOI, its system is always separate (never
        % lumped).  For a planet whose lumped gravity threshold lies
        % inside its SOI (e.g. Neptune/Triton), this turns lumping off in
        % the same step that the frame switches to the planet.
        if ~strcmp(frame, 'SSB')
            useLumped = false;
        end

        if useLumped == false
            curEphNames = ephNamesSeparate;
        else
            curEphNames = ephNamesLumped;
        end


        % Propagation
        if strcmp(frame, 'SSB')
            k1 = calcDerivEphSSB(eph, jd0, xk,            curEphNames, tk);
            k2 = calcDerivEphSSB(eph, jd0, xk + (h/2)*k1, curEphNames, tk + h/2);
            k3 = calcDerivEphSSB(eph, jd0, xk + (h/2)*k2, curEphNames, tk + h/2);
            k4 = calcDerivEphSSB(eph, jd0, xk + h*k3,     curEphNames, tk + h);
        elseif strcmp(frame, 'ECI')
            k1 = calcDerivCentralBody(eph, jd0, xk,            ephNames, tk,       'Earth');
            k2 = calcDerivCentralBody(eph, jd0, xk + (h/2)*k1, ephNames, tk + h/2, 'Earth');
            k3 = calcDerivCentralBody(eph, jd0, xk + (h/2)*k2, ephNames, tk + h/2, 'Earth');
            k4 = calcDerivCentralBody(eph, jd0, xk + h*k3,     ephNames, tk + h,   'Earth');
        elseif strcmp(frame, 'MCI')
            k1 = calcDerivCentralBody(eph, jd0, xk,            ephNames, tk,       'Moon');
            k2 = calcDerivCentralBody(eph, jd0, xk + (h/2)*k1, ephNames, tk + h/2, 'Moon');
            k3 = calcDerivCentralBody(eph, jd0, xk + (h/2)*k2, ephNames, tk + h/2, 'Moon');
            k4 = calcDerivCentralBody(eph, jd0, xk + h*k3,     ephNames, tk + h,   'Moon');
        end

        xkp1 = xk + (h/6)*(k1 + 2*k2 + 2*k3 + k4);


        % Solar system state at step k+1
        solkp1 = calcEphem(eph, jd0, simOut.t(idx+1));

        % Log solar system body position in SSB
        for idxEph = 1 : numel(ephNames)
            simOut.(ephNames{idxEph}).posSSB(:,idx+1) = 1e3 * solkp1.(ephNames{idxEph}).pos.';
            simOut.(ephNames{idxEph}).velSSB(:,idx+1) = 1e3 * solkp1.(ephNames{idxEph}).vel.';
        end

        simOut.EarthMoonBarycenter.posSSB(:,idx+1) = 1e3 * solkp1.EarthMoonBarycenter.pos.';
        simOut.EarthMoonBarycenter.velSSB(:,idx+1) = 1e3 * solkp1.EarthMoonBarycenter.vel.';

        % Moon's position is returned relative to Earth, so must add
        % Earth's position to get moon in SSB.
        simOut.Moon.posECI(:,idx+1) = simOut.Moon.posSSB(:,idx+1);
        simOut.Moon.velECI(:,idx+1) = simOut.Moon.velSSB(:,idx+1);
        simOut.Moon.posSSB(:,idx+1) = simOut.Moon.posSSB(:,idx+1) + simOut.Earth.posSSB(:,idx+1);
        simOut.Moon.velSSB(:,idx+1) = simOut.Moon.velSSB(:,idx+1) + simOut.Earth.velSSB(:,idx+1);


        % Log spacecraft state in all three frames.  Conversions follow the
        % body hierarchy (SSB <-> Earth via Earth's SSB state, Earth <->
        % Moon via the Moon's geocentric state).
        xEarthKp1 = [simOut.Earth.posSSB(:,idx+1) ; simOut.Earth.velSSB(:,idx+1)];
        xMoonKp1  = [simOut.Moon.posECI(:,idx+1)  ; simOut.Moon.velECI(:,idx+1)];

        switch frame
            case 'SSB'
                xSSB = xkp1;
                xECI = xkp1 - xEarthKp1;
                xMCI = xECI - xMoonKp1;
            case 'ECI'
                xECI = xkp1;
                xSSB = xkp1 + xEarthKp1;
                xMCI = xkp1 - xMoonKp1;
            case 'MCI'
                xMCI = xkp1;
                xECI = xkp1 + xMoonKp1;
                xSSB = xECI + xEarthKp1;
        end

        simOut.spacecraft.posSSB(:,idx+1) = xSSB(1:3);
        simOut.spacecraft.velSSB(:,idx+1) = xSSB(4:6);
        simOut.spacecraft.posECI(:,idx+1) = xECI(1:3);
        simOut.spacecraft.velECI(:,idx+1) = xECI(4:6);
        simOut.spacecraft.posMCI(:,idx+1) = xMCI(1:3);
        simOut.spacecraft.velMCI(:,idx+1) = xMCI(4:6);

        simOut.frame(idx+1) = find(strcmp(frame, frameNames));
        simOut.lumped(idx+1) = useLumped;
        simOut.xk(:,idx+1) = xkp1;


        % Carry the state forward in the current frame
        xk = xkp1;

    end



    %% DOWNSAMPLE OUTPUT

    simOut = downsampleData(simOut, downsampleFactor);


end