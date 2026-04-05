function x_est = solveNavigation(satPos, rho)
% в качестве начального приближения - координаты спутников (усредненные)
% если нули брать - неопределенность возникает
     x = [mean(satPos(:,1));
          mean(satPos(:,2));
          mean(satPos(:,3));
          0];

    for iter = 1:15
        H = [];
        y = [];

        for i = 1:size(satPos,1)
            dx = satPos(i,1) - x(1);
            dy = satPos(i,2) - x(2);
            dz = satPos(i,3) - x(3);

            r = sqrt(dx^2 + dy^2 + dz^2);
            if r < 1e-6, continue; end

            H = [H; [-dx/r, -dy/r, -dz/r, 1]];
            y = [y; rho(i) - (r + x(4))];
        end
        if size(H,1) < 4
            x_est = NaN(4,1);
            return;
        end
        dx_vec = (H'*H) \ (H'*y);
        x = x + dx_vec;
        if norm(dx_vec(1:3)) < 1e-6   % метры
            break;
        end
    end
    x_est = x;
end