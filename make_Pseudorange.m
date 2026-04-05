function rho = make_Pseudorange(userPos, satPos, satClockBias, userClockBias)
    rho = norm(satPos - userPos) + (userClockBias - satClockBias);
end