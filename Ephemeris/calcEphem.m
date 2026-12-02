function data = calcEphem(eph, jdTDB, tSec, doLibration)
    
    % Computes position (km), velocity (km/s), and acceleration (km/s^2)
    % using the ephemeris data and TDB Julian date.
    % jdTDB is the fixed epoch; tSec is optional elapsed time in seconds.
    % doLibration is optional (default false); if true, the lunar libration
    % angles are also computed and returned in data.MoonLibration.
    if nargin < 3
        tSec = 0;
    end
    if nargin < 4
        doLibration = false;
    end
    tDays = tSec / 86400;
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
    
    
    %% BLOCK DETERMINATION

    % Determine the file and block for this MJD
    for idxFile = 1:numel(ephData)
        found = false;

        for idxBlk = 1:numel(ephData(idxFile).blocks)
            dates = ephData(idxFile).blocks(idxBlk).blockDates;
            daysIntoBlock = (jdTDB - dates(1)) + tDays;
            if daysIntoBlock >= 0 && daysIntoBlock < dates(2) - dates(1)
                found = true;
                break;
            end
        end

        if found == true
            break;
        end
    end

    % For readability...
    block = ephData(idxFile).blocks(idxBlk);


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

    end


end