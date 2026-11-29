function [u, st] = pid_discreto(r, y, st, c)
%PID_DISCRETO  Controlador del proyecto, EXACTAMENTE como lo ejecuta el testbench.
%   MT-7001 II-2026. Se llama una vez por periodo de muestreo Ts = 1 ms.
%
%   u = Kp*e + Ki*int(e) - D(y),   e = r - y
%   D(s) = Kd*s/(1 + s/Nf), Nf = 100 rad/s, aplicado a la MEDICION y
%          (no al error), discretizado con Euler hacia atras.
%   Saturacion |u| <= 12 V. Anti-windup por integracion condicional:
%   el integrador se congela si la salida esta saturada y el error
%   empuja en el mismo sentido de la saturacion.
%
%   c.Kp, c.Ki, c.Kd >= 0   (Ki = 0 o Kd = 0 eliminan ese termino)
%   st: estado interno; inicializar con st = struct('I',0,'D',0,'yp',NaN)
%   r, y en rad; u en V.
Ts = 1e-3; Nf = 100; Vmax = 12;
e = r - y;
if isnan(st.yp), st.yp = y; end
if c.Kd ~= 0
    st.D = (st.D - c.Kd*Nf*(y - st.yp))/(1 + Nf*Ts);
end
st.yp = y;
u  = c.Kp*e + st.D + c.Ki*st.I;
us = min(max(u, -Vmax), Vmax);
if c.Ki ~= 0
    if ~(us ~= u && sign(e) == sign(u))
        st.I = st.I + e*Ts;
    end
end
u = us;
end
