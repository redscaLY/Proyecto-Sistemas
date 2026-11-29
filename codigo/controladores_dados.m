function C = controladores_dados()
%CONTROLADORES_DADOS  Los cuatro controladores del proyecto (iguales para todos los grupos).
%   C(k).nombre, C(k).Kp [V/rad], C(k).Ki [V/(rad s)], C(k).Kd [V s/rad]
%   Estructura: u = Kp e + Ki int(e) - Kd s/(1+s/100) theta   (derivada sobre la medicion)
C = struct('nombre', {'C1: P', 'C2: PI', 'C3: PID conservador', 'C4: PID agresivo'}, ...
           'Kp', {30, 15, 60, 150}, 'Ki', {0, 20, 40, 80}, 'Kd', {0, 0, 4, 12});
end
