function m = metricas_escalon(o, r0, r1, t0, t1, Vmax)
%METRICAS_ESCALON  Definicion OFICIAL de las metricas del testbench. MT-7001 II-2026.
%   m = metricas_escalon(o, r0, r1, t0, t1, Vmax)
%   o: struct con o.t [s], o.theta [rad], o.u [V] (cualquier paso de simulacion
%      <= 1 ms); escalon de referencia r0 -> r1 [rad] en t0; ventana [t0, t1).
%   m.OS  sobreimpulso [%] respecto al tamano del escalon |r1 - r0|
%   m.ts  tiempo de establecimiento [s]: ultimo ingreso a la banda +-2 % de |r1 - r0|
%         (Inf si al final de la ventana sigue fuera de la banda)
%   m.ess error final [deg]: |r1 - promedio de theta en el ultimo 0.5 s|
%   m.sat porcentaje del tiempo con |u| >= Vmax
%   m.TV  variacion total de u, muestreada cada 1 ms, por segundo [V/s]
sel = o.t >= t0 & o.t < t1; tt = o.t(sel) - t0; y = o.theta(sel); Us = o.u(sel);
st = r1 - r0;
m.OS = max(0, max(sign(st)*(y - r1)))/abs(st)*100;
band = 0.02*abs(st);
out = find(abs(y - r1) > band);
if isempty(out), m.ts = 0;
elseif out(end) == numel(y), m.ts = inf;
else, m.ts = tt(out(end)+1);
end
m.ess = rad2deg(abs(r1 - mean(y(tt > tt(end) - 0.5))));
m.sat = mean(abs(Us) >= Vmax - 1e-3)*100;
k = floor(tt/1e-3 + 1e-9); idx = [true; diff(k(:)) > 0];   % una muestra por ms
Uk = Us(idx); m.TV = sum(abs(diff(Uk)))/tt(end);
end
