classdef Satellite < handle
    properties
        ID, PlaneID %% №орбиты
        SlotInPlane %% № спутника на орбите
        a, i, Omega, M0
        PosECI = [0;0;0]
        clockBias   
        clockDrift
    end
    methods
        function obj = Satellite(id, plane, slot, a, i, Omega, M0)
            obj.ID = id;
            obj.PlaneID = plane; 
            obj.SlotInPlane = slot;
            obj.a = a; obj.i = i; obj.Omega = Omega; obj.M0 = M0;
            c = 299792.458;
            obj.clockBias  = c * (1e-7 * randn);   % !!!км
            obj.clockDrift = c * (1e-10 * randn);   % !!!км/с
        end
        
        function [pos, vel] = computePosition(obj, t)
            mu = 398600.4418;
            n = sqrt(mu / obj.a^3);
            M = obj.M0*pi/180 + n*t;
            r = obj.a * [cos(M); sin(M); 0];
            % Матрица поворота вокруг оси Z
            Rz = [cosd(obj.Omega) -sind(obj.Omega) 0; ...
                  sind(obj.Omega)  cosd(obj.Omega) 0; ...
                  0                0               1]; 
            % Матрица поворота вокруг оси X 
            Rx = [1 0 0; ...
                  0 cosd(obj.i) -sind(obj.i); ...
                  0 sind(obj.i)  cosd(obj.i)];
            pos = Rz * Rx * r; %ECI!!!!!!!!!
            v = sqrt(mu/obj.a) * [-sin(M); cos(M); 0];
            vel = Rz * Rx * v;
        end
        
        function updatePosition(obj, t)
            [pos,~] = obj.computePosition(t);
            obj.PosECI = pos;
        end
        
        function updateClock(obj, dt)
            c = 299792.458;
            sigma_bias  = c * 4e-9;
            sigma_drift = c * 1.5e-11;
            obj.clockBias  = obj.clockBias  + obj.clockDrift*dt + sigma_bias *randn;
            obj.clockDrift = obj.clockDrift + sigma_drift*randn;
        end
    end
end