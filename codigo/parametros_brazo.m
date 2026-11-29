function P = parametros_brazo(mp)
% PARAMETROS_BRAZO  Parametros del modelo no lineal del brazo, GRUPO 18
% (referidos al eje de salida), con los valores identificados en el Hito 2
% (resultados_G18.m).
%   P = parametros_brazo()      % planta identificada
%   P = parametros_brazo(mp)    % mismo modelo con otra masa de punta [kg]
%                               % (p. ej. S4: 1.5*mp). J se corrige en (mp-mp_id)*l^2.

% --- Datos exactos ---
P.L   = 2.0e-3;     % [H]
P.N   = 20;         % relacion del reductor
P.eta = 0.85;       % eficiencia
P.mb  = 0.10;       % [kg]  barra
P.l   = 0.25;       % [m]
P.g   = 9.81;       % [m/s^2]
P.tau = 12e-3;      % [s] retardo del bus (grupo 18)
P.theta0 = 45*pi/180;% [rad] angulo de operacion (grupo 18)
P.ws  = 0.01;       % [rad/s] ancho de la tanh que suaviza Coulomb

% --- Parametros identificados (Hito 2, resultados_G18.m) ---
mp_id = 0.448549916583;      % [kg]      masa puntual en la punta
P.R   = 1.71579751252;       % [Ohm]     resistencia de armadura
P.K   = 0.0217947688226;     % [V s/rad] constante del motor (Kt = Ke)
J_id  = 0.0323143309424;     % [kg m^2]  inercia total equivalente (eje de salida)
P.b   = 0.00834345033155;    % [N m s/rad] friccion viscosa equivalente
P.tau_c = 0.0473284374819;   % [N m]     friccion de Coulomb equivalente

% --- Masa de la punta y parametros que dependen de ella ---
if nargin < 1, mp = mp_id; end
P.mp    = mp;
P.J     = J_id + (mp - mp_id)*P.l^2;              % [kg m^2]
P.tau_m = (P.mb/2 + mp)*P.g*P.l;                  % [N m]  par gravitatorio maximo

% --- Equilibrio en theta0 (reposo) ---
P.ibar = P.tau_m*sin(P.theta0)/(P.eta*P.N*P.K);   % [A]
P.ubar = P.R*P.ibar;                              % [V]

% --- Condiciones iniciales por defecto: reposo colgando ---
P.x0 = [0; 0; 0];   % [theta; omega; i]
P.u0 = 0;           % salida inicial del retardo [V]
end
