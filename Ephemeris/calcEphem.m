function data = calcEphem(eph, jdTT, tSec, doLibration)
    
    % Computes position (km), velocity (km/s), and acceleration (km/s^2)
    % using the ephemeris data at a TT Julian date.  Positions are
    % evaluated at the corresponding TDB time; velocities and
    % accelerations are converted to per-TT-second rates, consistent
    % with the TT-based propagators.
    % jdTT is the fixed epoch (TT); tSec is optional elapsed time in TT
    % seconds.  The time is converted to TDB with the ephemeris' own
    % TT - TDB series (DE440t item 15) before anything is evaluated, and
    % the offset is returned in data.TTminusTDB (s).
    % doLibration is optional (default false); if true, the lunar libration
    % angles are also computed and returned in data.MoonLibration.
    if nargin < 3
        tSec = 0;
    end
    if nargin < 4
        doLibration = false;
    end
    
    if isscalar(jdTT)
        jdDay = floor(jdTT);
        jdFraction = jdTT - jdDay;
    else
        jdDay = jdTT(1);
        jdFraction = jdTT(2);
    end
    
    % Add elapsed TT seconds while keeping the fractional day small.
    elapsedDays = floor(tSec / 86400);
    elapsedSeconds = tSec - elapsedDays * 86400;
    tDays = jdFraction + elapsedSeconds / 86400;
    
    dayCarry = floor(tDays);
    jdTT = jdDay + elapsedDays + dayCarry;
    tDays = tDays - dayCarry;

    ephHdr = eph.ephHdr;
    ephData = eph.ephData;


    % Data structure strings
    fields = {'Mercury', 'Venus', 'EarthMoonBarycenter', 'Mars', 'Jupiter', ...
        'Saturn', 'Uranus', 'Neptune', 'Pluto', 'Moon', 'Sun', 'Earth'};

    data = struct();

    for idx = 1:numel(fields)
        data.(fields{idx}).pos = nan(1,3);
        data.(fields{idx}).vel = nan(1,3);
        data.(fields{idx}).acc = nan(1,3);
    end
    
    
    %% TT TO TDB CONVERSION

    % DE440t item 15 is TT - TDB at the geocenter (s): one component, with
    % TDB as its argument.  It is evaluated here at the TT time instead;
    % the series changes by ~3e-10 s/s, so the resulting error is ~5e-13 s.
    [block, daysIntoBlock] = findEphBlock(ephData, jdTT, tDays);

    idxTime = 15;
    
    if numel(ephHdr.numCoeff) < idxTime || ...
       numel(ephHdr.numSubInt) < idxTime || ...
       ephHdr.numCoeff(idxTime) <= 0 || ...
       ephHdr.numSubInt(idxTime) <= 0
        error('calcEphem: ephemeris has no TT - TDB series (item 15); load DE440t.mat');
    end

    nSubInt = ephHdr.numSubInt(idxTime);
    subIntLen = ephHdr.daysPerBlock / nSubInt;
    subInt = floor(daysIntoBlock / subIntLen);

    % One component, so the stride is numCoeff (not 3*numCoeff)
    idxStart = subInt * ephHdr.numCoeff(idxTime) + ephHdr.startNum(idxTime);
    coeff = block.blockData(idxStart : idxStart + ephHdr.numCoeff(idxTime) - 1).';

    subIntTime = daysIntoBlock - subInt * subIntLen;
    tdbNorm = subIntTime / subIntLen * 2.0 - 1.0;

    [data.TTminusTDB, ttMinusTdbRate, ttMinusTdbCurvature] = ...
        chebyPoly(tdbNorm, coeff, nSubInt, ephHdr.daysPerBlock);
    
    dTDBdTT = 1 - ttMinusTdbRate;
    d2TDBdTT2 = -ttMinusTdbCurvature;

    % Elapsed time in TDB.  The offset is applied to the seconds, not to the
    % Julian date, which could not hold a 1.7 ms change at full precision.
    % Convert the split TT epoch to split TDB.
    tDays = tDays - data.TTminusTDB / 86400;
    
    dayCarry = floor(tDays);
    jdTT = jdTT + dayCarry;
    tDays = tDays - dayCarry;


    %% BLOCK DETERMINATION

    % Recompute the position within the block in TDB.  Only within ~1.7 ms
    % of a block boundary can TDB fall in the neighbouring block, in which
    % case the block is found again.
    daysIntoBlock = (jdTT - block.blockDates(1)) + tDays;
    if daysIntoBlock < 0 || daysIntoBlock >= block.blockDates(2) - block.blockDates(1)
        [block, daysIntoBlock] = findEphBlock(ephData, jdTT, tDays);
    end


    %% EPHEMERIS COMPUTATION
    
    % Compute each ephemeris data point
    for idx = 1:11

        % Get number of subintervals
        nSubInt = ephHdr.numSubInt(idx);

        % Determine which subinterval we're on
        subIntLen = ephHdr.daysPerBlock / nSubInt;
        subInt = floor(daysIntoBlock / subIntLen);

        % Pull X, Y, and Z coefficients
        idxStart = subInt * ephHdr.numCoeff(idx) * 3 + ephHdr.startNum(idx);
        coeff = block.blockData(idxStart : idxStart + 3*ephHdr.numCoeff(idx) - 1).';
        coeff = reshape(coeff, ephHdr.numCoeff(idx), 3).';

        % Normalize Time
        subIntTime = daysIntoBlock - subInt * subIntLen;
        tdbNorm = subIntTime / subIntLen * 2.0 - 1.0;

        % Compute position, velocity, and analytical acceleration
        for idx2 = 1:3
            [data.(fields{idx}).pos(idx2), data.(fields{idx}).vel(idx2), ...
             data.(fields{idx}).acc(idx2)] = ...
                chebyPoly(tdbNorm, coeff(idx2,:), nSubInt, ephHdr.daysPerBlock);
        end

    end


    %% EARTH & MOON CALCULATIONS

    % Earth state relative to SSB; Moon remains relative to Earth
    data.Earth.pos = data.EarthMoonBarycenter.pos - data.Moon.pos / (1 + ephHdr.EMRAT);
    data.Earth.vel = data.EarthMoonBarycenter.vel - data.Moon.vel / (1 + ephHdr.EMRAT);
    data.Earth.acc = data.EarthMoonBarycenter.acc - data.Moon.acc / (1 + ephHdr.EMRAT);


    %% TIME-RATE CONVERSION

    % The ephemeris gives rates per TDB second; the propagators step in TT
    % seconds.  With TDB = TT - f(TT):
    %   v_TT = v_TDB * dTDB/dTT                              (~1e-10 relative, ~5e-6 m/s at Earth)
    %   a_TT = a_TDB * (dTDB/dTT)^2 + v_TDB * d2TDB/dTT2     (second term ~2e-12 m/s^2)
    % The acceleration uses the unscaled velocity, so it is converted first.
    for idx = 1:numel(fields)
        body = fields{idx};
        data.(body).acc = data.(body).acc * dTDBdTT^2 + ...
                         data.(body).vel * d2TDBdTT2;
        data.(body).vel = data.(body).vel * dTDBdTT;
    end


    %% LUNAR LIBRATIONS

    % Only computed when requested (doLibration = true), so propagation runs
    % are unaffected in both results and run time.
    if doLibration
        % DE440 item 13: Euler angles of the lunar mantle (rad), defining a
        % 3-1-3 rotation from ICRF to the lunar principal-axis (PA) frame:
        %
        %   R_ICRF2PA = Rz(psi) * Rx(theta) * Rz(phi),   v_PA = R_ICRF2PA * v_ICRF
        %
        % Rates and accelerations come from the same Chebyshev derivatives used
        % for the planets.  Item 12 (nutations) has only two components and is
        % not evaluated.  These outputs are not used by any propagator, so they
        % do not affect any simulation result.
        %
        % Note: lunar maps/textures are usually in the Mean Earth (ME) frame,
        % which differs from the PA frame by a small fixed rotation (~1 arcmin)
        % published with DE440.
        idxLib = 13;

        nSubInt = ephHdr.numSubInt(idxLib);
        subIntLen = ephHdr.daysPerBlock / nSubInt;
        subInt = floor(daysIntoBlock / subIntLen);

        idxStart = subInt * ephHdr.numCoeff(idxLib) * 3 + ephHdr.startNum(idxLib);
        coeff = block.blockData(idxStart : idxStart + 3*ephHdr.numCoeff(idxLib) - 1).';
        coeff = reshape(coeff, ephHdr.numCoeff(idxLib), 3).';

        subIntTime = daysIntoBlock - subInt * subIntLen;
        tdbNorm = subIntTime / subIntLen * 2.0 - 1.0;

        data.MoonLibration.angles = nan(1,3);   % [phi theta psi] (rad)
        data.MoonLibration.rates  = nan(1,3);   % (rad/s)
        data.MoonLibration.accel  = nan(1,3);   % (rad/s^2)

        for idx2 = 1:3
            [data.MoonLibration.angles(idx2), data.MoonLibration.rates(idx2), ...
             data.MoonLibration.accel(idx2)] = ...
                chebyPoly(tdbNorm, coeff(idx2,:), nSubInt, ephHdr.daysPerBlock);
        end

        % Rotation matrix from ICRF to the lunar PA frame
        phi   = data.MoonLibration.angles(1);
        theta = data.MoonLibration.angles(2);
        psi   = data.MoonLibration.angles(3);

        Rz = @(a) [ cos(a)  sin(a)  0
                   -sin(a)  cos(a)  0
                    0       0       1 ];
        Rx = @(a) [ 1  0       0
                    0  cos(a)  sin(a)
                    0 -sin(a)  cos(a) ];

        data.MoonLibration.R_ICRF2PA = Rz(psi) * Rx(theta) * Rz(phi);

        % Time conversion for libration rates and accelerations
        data.MoonLibration.accel = data.MoonLibration.accel * dTDBdTT^2 + ...
                                   data.MoonLibration.rates * d2TDBdTT2;
        data.MoonLibration.rates = data.MoonLibration.rates * dTDBdTT;

    end

end


function [block, daysIntoBlock] = findEphBlock(ephData, jd, tDays)

    % Finds the ephemeris block containing jd + tDays and the time into it (days)
    for idxFile = 1:numel(ephData)
        for idxBlk = 1:numel(ephData(idxFile).blocks)
            dates = ephData(idxFile).blocks(idxBlk).blockDates;
            daysIntoBlock = (jd - dates(1)) + tDays;
            if daysIntoBlock >= 0 && daysIntoBlock < dates(2) - dates(1)
                block = ephData(idxFile).blocks(idxBlk);
                return
            end
        end
    end

    error('calcEphem: requested time is outside the ephemeris range');

end