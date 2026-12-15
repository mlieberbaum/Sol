function jdTT = splitJulianDateTT(tt)

    % tt is [year month day hour minute second] in TT.
    jdNoon = juliandate(datetime(tt(1), tt(2), tt(3), 12, 0, 0));

    secondsFromNoon = (tt(4) - 12) * 3600 + tt(5) * 60 + tt(6);
    fraction = secondsFromNoon / 86400;

    dayCarry = floor(fraction);
    jdTT = [jdNoon + dayCarry, fraction - dayCarry];
end