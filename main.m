clear; 
clc; 
close all;

%%  Начальные параметры
totalSats    = 300;
altitude     = 500; %% км
R_earth      = 6378.137; %% км
mu           = 398600.4418;
omegaEarth   = 7.2921159e-5; 
c            = 299792.458; 

T_orbit      = 2*pi * sqrt((R_earth + altitude)^3 / mu);

%% НАП + перевод в ECEF
lat = 55.7558;
lon = 37.6173;
h   = 0;
userECEF = [(R_earth + h)*cosd(lat)*cosd(lon); ...
            (R_earth + h)*cosd(lat)*sind(lon); ...
            (R_earth + h)*sind(lat)];

userClockBias = 0; % пока идельная ШВ

%% Логи для графиков
timeLog       = [];
errorLog      = [];     % ошибка координат
errXLog       = [];
errYLog       = [];
errZLog       = [];
gdopLog       = [];
visLog        = [];
clockBiasLog  = [];    
clockDriftLog = [];    

%%  3D модель
fig = figure('Color','w','Position',[80 80 1300 900]);
ax = axes(fig); hold on; axis equal; grid on;
xlabel('X (км)'); ylabel('Y (км)'); zlabel('Z (км)');
view(-37, 35);
title('LEO PNT Constellation Animation (60 минут)');

%%  Земля 
[X,Y,Z] = sphere(200);
earth = surface(R_earth*X, R_earth*Y, R_earth*Z);
if exist('earth.jpg','file')
    img = imread('earth.jpg');
    img = flipud(img);
    set(earth,'FaceColor','texturemap','CData',img,'EdgeColor','none');
else
    set(earth,'FaceColor',[0.1 0.3 0.7],'EdgeColor','none');
end

%% Группировка + орбиты 
[sats, ~] = generateLEOorbit(totalSats, altitude);
colors = lines(12);

satHandles   = gobjects(totalSats,1);   % маркеры спутников
orbitHandles = gobjects(totalSats,1);   % линии орбит

numOrbitPoints = 200;

for i = 1:totalSats
    t_orbit = linspace(0, T_orbit, numOrbitPoints);
    orbitECI = zeros(3, numOrbitPoints);
    for k = 1:numOrbitPoints
        [posECI, ~] = sats(i).computePosition(t_orbit(k));
        orbitECI(:,k) = posECI;
    end
    orbitHandles(i) = plot3(orbitECI(1,:), orbitECI(2,:), orbitECI(3,:), ...
        'Color', [0.45 0.45 0.45], 'LineWidth', 0.75);
    
    [pos0, ~] = sats(i).computePosition(0);
    satHandles(i) = plot3(pos0(1), pos0(2), pos0(3), 'o', ...
        'MarkerSize', 7, ...
        'MarkerFaceColor', colors(sats(i).PlaneID,:), ...
        'MarkerEdgeColor', 'k');
end

%% НАП
plot3(userECEF(1), userECEF(2), userECEF(3), 'r^', ...
      'MarkerSize', 14, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'LineWidth', 1.5); %% "rr" - будет красная звезда

axis([-8000 8000 -8000 8000 -8000 8000]);

%%  МОДЕЛИРОВАНИЕ 
t = 0;
dt = T_orbit / 400;
totalTime = 60 * 60;  
elevation_mask = 0; %% угол маски

while t < totalTime && ishandle(fig)
    
    % Из ECI в ECEF
    theta = omegaEarth * t;
    Rz = [cos(theta) -sin(theta) 0; 
        sin(theta) cos(theta) 0; 
        0 0 1];
    
    visibleSats = [];
    rho = [];
    visibleIndices = [];
    
    for i = 1:totalSats
        sats(i).updatePosition(t);
        sats(i).updateClock(dt);
        satECEF = Rz' * sats(i).PosECI;
        
        set(satHandles(i), 'XData', satECEF(1), 'YData', satECEF(2), 'ZData', satECEF(3));
        
        % Проверка видимости (как из способов)
        vec_from_user = satECEF - userECEF;
        dist = norm(vec_from_user);
        
        if dist > 1e-3
            up = userECEF / norm(userECEF); % локальная вертикаль
            los = vec_from_user / dist; % направление на спутник
    
            sin_el = dot(los, up); % синус угла возвышения
            el = asind(sin_el); % угол возвышения
    
            if el > elevation_mask
                visibleSats = [visibleSats; satECEF'];
                rho = [rho; make_Pseudorange(userECEF, satECEF, ...
                sats(i).clockBias, userClockBias)];
                visibleIndices = [visibleIndices; i];
            end
        end
    end
    
    timeLog(end+1) = t;
    visLog(end+1)  = size(visibleSats,1);
    
    % Решение навигационной задачи
    if size(visibleSats,1) >= 4
        x_est = solveNavigation(visibleSats, rho);
        pos_est = x_est(1:3);
        
        % Ошибки в метрах
        errorLog(end+1) = norm(pos_est - userECEF) * 1000;
        errXLog(end+1) = (pos_est(1) - userECEF(1)) * 1000;
        errYLog(end+1) = (pos_est(2) - userECEF(2)) * 1000;
        errZLog(end+1) = (pos_est(3) - userECEF(3)) * 1000;
        
        % Геометрический фактор
        H = Matrix_H(pos_est, visibleSats);
        gdopLog(end+1) = sqrt(trace(inv(H'*H)));
        
        % Средние значения часов
        clockBiasLog(end+1)  = mean([sats(visibleIndices).clockBias]); %усреднение по показаниям вижимых спутников
        clockDriftLog(end+1) = mean([sats(visibleIndices).clockDrift]);
    else
        % Мало видимых спутников
        errorLog(end+1) = NaN; errXLog(end+1)=NaN; errYLog(end+1)=NaN; errZLog(end+1)=NaN;
        gdopLog(end+1) = NaN;
        clockBiasLog(end+1) = NaN; 
        clockDriftLog(end+1) = NaN;
    end
    
    title(sprintf('t = %.1f мин', t/60)); 
    drawnow limitrate; %нечто нужное для анимации
    t = t + dt;
end

disp('Моделирование завершено');

%%  ГРАФИКИ 
valid = ~isnan(errorLog);
t_min = timeLog(valid)/60;

% Ошибки позиционирования
figure('Color','w','Position',[100 80 1250 920],'Name','Ошибки позиционирования');
subplot(4,1,1); plot(t_min, errorLog(valid), 'LineWidth',2.2,'Color',[0.85 0.33 0.1]); grid on; box on;
ylabel('Ошибка, м'); title('3D ошибка позиционирования');

subplot(4,1,2); plot(t_min, errXLog(valid), 'LineWidth',1.8,'Color',[0 0.45 0.74]); grid on; box on;
ylabel('\Delta X, м'); title('Ошибка по оси X');

subplot(4,1,3); plot(t_min, errYLog(valid), 'LineWidth',1.8,'Color',[0 0.62 0.45]); grid on; box on;
ylabel('\Delta Y, м'); title('Ошибка по оси Y');

subplot(4,1,4); plot(t_min, errZLog(valid), 'LineWidth',1.8,'Color',[0.85 0.55 0]); grid on; box on;
ylabel('\Delta Z, м'); xlabel('Время, минуты'); title('Ошибка по оси Z');

% БШВ
figure('Color','w','Position',[380 150 1100 720]);
subplot(2,1,1); plot(t_min, clockBiasLog(valid)/c, 'LineWidth',2.0,'Color',[0.49 0.18 0.56]);
grid on; box on; ylabel('Смещение, с'); title('Среднее смещение БШВ'); %разделил на c

subplot(2,1,2); plot(t_min, clockDriftLog(valid)/c, 'LineWidth',2.0,'Color',[0.93 0.69 0.13]);
grid on; box on; ylabel('Дрейф'); xlabel('Время, минуты'); title('Дрейф БШВ'); %разделил на c

% GDOP и видимые спутники
figure('Color','w','Position',[420 200 1150 750]);
subplot(2,1,1); plot(t_min, gdopLog(valid),'b-','LineWidth',2.3); grid on; box on;
ylabel('GDOP'); title('Геометрический фактор GDOP');

subplot(2,1,2); plot(t_min, visLog(valid),'r-','LineWidth',2.3); grid on; box on;
ylabel('Количество видимых спутников'); xlabel('Время, минуты');
title('Количество видимых спутников )');
