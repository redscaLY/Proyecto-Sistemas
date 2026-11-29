function validacion_hito2b()
% VALIDACION_HITO2B  Hito 2 b): validacion del modelo y lineal vs no lineal.
% Ejecuta (o carga, si ya existen) las corridas del banco del grupo 18, las guarda
% SIN modificar en datos/exp_NN.mat y compara con el modelo.
% Requisitos: banco_G18.p, modelo_brazo.slx (crear_modelo_brazo), parametros_brazo.m.
% Las corridas existentes NO se vuelven a ejecutar: asi los archivos entregados
% son siempre los mismos que se citan en el informe.
% Estructura: Hito_2/codigo (este script, .m y modelo_brazo.slx) y Hito_2/datos (corridas).
carpeta_codigo = fileparts(mfilename('fullpath'));
carpeta_datos  = fullfile(carpeta_codigo, '..', 'datos');
addpath(carpeta_codigo);                         % para que MATLAB vea el .slx y los .m
if ~exist(carpeta_datos, 'dir'), mkdir(carpeta_datos); end
P = parametros_brazo();

%% ---------- 1) Validacion: corridas de tipos distintos, NO usadas para identificar ----------
% Amplitudes por debajo de ~5.6 V (= tau_m*R/(eta*N*K)): el brazo se detiene
% en lugar de dar vueltas completas. Numeracion 51-55 para no chocar con las de identificacion.
val = { fullfile(carpeta_datos,'exp_51.mat'), struct('tipo','escalon',  'A',3.5, 'T',8);
        fullfile(carpeta_datos,'exp_52.mat'), struct('tipo','pulsos',   'A',5, 'ancho',0.25, 'periodo',1.5, 'T',10);
        fullfile(carpeta_datos,'exp_53.mat'), struct('tipo','rampa',    'pendiente',0.4, 'T',12);
        fullfile(carpeta_datos,'exp_54.mat'), struct('tipo','escalera', 'niveles',[2 4 1 3 5 0], 'duracion',3);
        fullfile(carpeta_datos,'exp_55.mat'), struct('tipo','escalon',  'A',-3, 'T',8) };
for k = 1:size(val,1)
    correr_o_cargar(val{k,1}, val{k,2});
    validar_corrida(val{k,1}, P);
end

%% ---------- 2) Lineal vs no lineal alrededor de theta0 ----------
% Escalera [ub ub ub+delta]: 5 s por nivel; el escalon ocurre en t = 0.5 + 2*5 = 10.5 s.
% delta = 2 V ya superaria el voltaje maximo de equilibrio (~5.6 V): el brazo daria vueltas.
deltas = [0.25 0.5 1 1.5];              % [V]
ub = P.ubar;  dur = 5;
t  = (0:1e-3:0.5+3*dur)';
t_step = 0.5 + 2*dur;
fprintf('\nLineal vs no lineal, theta0 = %.1f deg, ubar = %.3f V\n', P.theta0*180/pi, ub);
for k = 1:numel(deltas)
    dl = deltas(k);
    % 2a) solo modelos
    u = zeros(size(t));  u(t>=0.5) = ub;  u(t>=t_step) = ub + dl;
    r = comparar_escalon(P, t, u, [], t_step, dl);
    fprintf('  delta = %4.2f V | amplitud NL = %6.2f deg | ajuste lineal vs NL = %6.2f %%\n', ...
            dl, r.amp*180/pi, r.fit_lin_nl);
    % 2b) contra el banco
    archivo = fullfile(carpeta_datos, sprintf('exp_%d.mat', 60+k));
    e = struct('tipo','escalera', 'niveles',[ub ub ub+dl], 'duracion',dur);
    d = correr_o_cargar(archivo, e);
    r = comparar_escalon(P, d.t, d.u, d.theta, t_step, dl);
    fprintf('     banco (%s): ajuste NL vs medicion = %5.1f %% | lineal vs medicion = %5.1f %%\n', ...
            archivo, r.fit_nl_m, r.fit_lin_m);
end
end

% =====================================================================
function d = correr_o_cargar(archivo, e)
% Si la corrida ya existe la carga; si no, la ejecuta en el banco y la guarda completa.
if exist(archivo, 'file')
    S = load(archivo);  d = S.datos;
else
    datos = banco_G18(e);                 % corrida de lazo abierto
    save(archivo, 'datos');               % guardar SIEMPRE la corrida completa, sin editar
    d = datos;
    fprintf('Corrida guardada: %s (%s)\n', archivo, e.tipo);
end
end

% =====================================================================
function validar_corrida(archivo, P)
S = load(archivo); d = S.datos;
out = simular(P, d.t, d.u);                 % mismo voltaje comandado de la corrida
th  = remuestrear(out.theta_sim, d.t);
ic  = remuestrear(out.i_sim,     d.t);
q   = 2*pi/4096;  thq = round(th/q)*q;      % cuantizacion del encoder
fit = @(y,yh) 100*(1 - norm(y-yh)/norm(y-mean(y)));
i_f = movmean(d.i, 21);                     % la corriente medida es ruidosa (~10 mA)
fprintf('%s: ajuste theta = %.2f %% | ajuste i (filtrada) = %.2f %% | error max theta = %.3f deg\n', ...
        archivo, fit(d.theta,thq), fit(i_f,ic), max(abs(d.theta-th))*180/pi);

figure('Name', archivo);
subplot(3,1,1); plot(d.t, d.u); ylabel('u [V]'); grid on; title(archivo, 'Interpreter','none');
subplot(3,1,2); plot(d.t, d.theta*180/pi, d.t, th*180/pi, '--'); grid on;
ylabel('\theta [deg]'); legend('medido','modelo NL');
subplot(3,1,3); plot(d.t, d.i, d.t, ic, '--'); grid on;
ylabel('i [A]'); xlabel('t [s]'); legend('medido','modelo NL');
end

% =====================================================================
function r = comparar_escalon(P, t, u, theta_med, t_step, dl)
% Compara, para un escalon pequeno dl en t_step, la respuesta incremental
% del modelo no lineal, del lineal (linealizado en el angulo alcanzado) y de la medicion.
out   = simular(P, t, u);
th_nl = remuestrear(out.theta_sim, t);
kpre  = t >= t_step-0.5 & t < t_step;                     % ventana de reposo previo
kw    = t >= t_step & t <= min(t(end), t_step+5);         % ventana del escalon
tw    = t(kw) - t_step;
th_pre = mean(th_nl(kpre));                               % angulo de operacion alcanzado
dnl   = th_nl(kw) - th_pre;

sys = lineal(P, th_pre);  sys.InputDelay = P.tau;         % retardo exacto en el lineal
dlin = step(dl*sys, tw);

fit = @(y,yh) 100*(1 - norm(y-yh)/norm(y-mean(y)));
r.amp = max(abs(dnl));
r.fit_lin_nl = fit(dnl, dlin);
r.fit_nl_m = NaN;  r.fit_lin_m = NaN;
figure('Name', sprintf('escalon %.2f V', dl)); hold on; grid on;
if ~isempty(theta_med)
    dm = theta_med(kw) - mean(theta_med(kpre));
    r.fit_nl_m  = fit(dm, dnl);
    r.fit_lin_m = fit(dm, dlin);
    plot(tw, dm*180/pi);
end
plot(tw, dnl*180/pi, '--', tw, dlin*180/pi, ':');
xlabel('t - t_{escalon} [s]'); ylabel('\Delta\theta [deg]');
if isempty(theta_med), legend('NL','lineal'); else, legend('medido','NL','lineal'); end
title(sprintf('\\Delta u = %.2f V', dl));
end

% =====================================================================
function sys = lineal(P, th_op)
A = [0, 1, 0;
    -P.tau_m*cos(th_op)/P.J, -P.b/P.J, P.eta*P.N*P.K/P.J;
     0, -P.K*P.N/P.L, -P.R/P.L];
B = [0; 0; 1/P.L];
sys = ss(A, B, [1 0 0], 0);
end

function out = simular(P, t, u)
assignin('base','P',P);  assignin('base','u_in',[t(:) u(:)]);
if ~bdIsLoaded('modelo_brazo'), load_system('modelo_brazo'); end
out = sim('modelo_brazo','StopTime',num2str(t(end)));
end

function y = remuestrear(ts, t)
[tt, k] = unique(ts.Time);                  % evita tiempos repetidos del solver
y = interp1(tt, ts.Data(k), t);
end
