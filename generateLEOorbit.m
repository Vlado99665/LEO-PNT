function [sats, numPlanes] = generateLEOorbit(totalSats, altitude_km)
    numPlanes    = 12; % количество орбитальных плоскостей
    satsPerPlane = totalSats / numPlanes;
    inclination  = 55; %градусы
    R_earth      = 6378.137;
    a            = R_earth + altitude_km; %большая полуось
    sats         = Satellite.empty(totalSats,0);
    id = 1;
    for p = 1:numPlanes
        Omega = (p-1)*360/numPlanes;
        for s = 1:satsPerPlane
            M0 = (s-1)*360/satsPerPlane + (p-1)*360/totalSats;
            sats(id) = Satellite(id, p, s, a, inclination, Omega, M0);
            id = id + 1;
        end
    end
end