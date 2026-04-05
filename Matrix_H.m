function H = Matrix_H(userPos, satPos)
    H = [];
    for i = 1:size(satPos,1)
        dx = satPos(i,1) - userPos(1);
        dy = satPos(i,2) - userPos(2);
        dz = satPos(i,3) - userPos(3);
        r = sqrt(dx^2 + dy^2 + dz^2);
        if r < 1e-6, continue; end
        H = [H; [-dx/r, -dy/r, -dz/r, 1]];
    end
end