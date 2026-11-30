function salida = polos_respuesta()
% Uso: salida = polos_respuesta();
% Para ver la tabla: salida.tabla;

p = resultados_G18();
L = 0.002; N = 20; eta = 0.85;
mb = 0.1; l = 0.25; g = 9.81;
theta0 = pi/4; tau = 0.012; Nf = 100;

Gamma = (mb/2 + p.mp)*g*l;
kg = Gamma*cos(theta0);

% Funcion de transferencia de la planta y retardo de Pade.
s = tf('s');
G = tf(eta*N*p.K, [p.J*L, p.J*p.R + L*p.b, ...
    L*kg + p.R*p.b + eta*N^2*p.K^2, p.R*kg]);
Gd = G*(1 - tau*s/2)/(1 + tau*s/2);

% Ganancias de C1, C2, C3 y C4.
ganancias = [30 0 0; 15 20 0; 60 40 4; 150 80 12];
nombres = {'C1 (P)', 'C2 (PI)', 'C3 (PID)', 'C4 (PID)'};

zetaMin = NaN(4,1);
OS_polos = NaN(4,1); ts_polos = NaN(4,1);
OS_lineal = NaN(4,1); ts_lineal = NaN(4,1);
estable = false(4,1);
polos = cell(4,1);
T = cell(4,1);

for k = 1:4
    Kp = ganancias(k,1); Ki = ganancias(k,2); Kd = ganancias(k,3);
    Ce = Kp;                      % P + I actuan sobre el error.
    if Ki ~= 0, Ce = Ce + Ki/s; end
    Cy = 0;                       % D filtrada sobre la medicion.
    if Kd ~= 0, Cy = Kd*s/(1 + s/Nf); end

    % El lazo y la respuesta de referencia NO tienen igual numerador.
    H = feedback(Gd*(Ce + Cy),1);
    T{k} = minreal(Ce*feedback(Gd,Ce + Cy),1e-8);
    polos{k} = pole(H);
    zetaMin(k) = min(-real(polos{k})./abs(polos{k}));
    estable(k) = all(real(polos{k}) < 0);

    if estable(k)
        % Aproximacion de segundo orden: par complejo menos rapido.
        pares = polos{k}(imag(polos{k}) > 1e-6);
        if ~isempty(pares)
            [~,id] = max(real(pares));
            pc = pares(id);
            z = -real(pc)/abs(pc);
            OS_polos(k) = 100*exp(-pi*z/sqrt(1-z^2));
            ts_polos(k) = 4/(-real(pc));
        end
        % Comprobacion con la transferencia lineal completa.
        info = stepinfo(T{k});
        OS_lineal(k) = info.Overshoot;
        ts_lineal(k) = info.SettlingTime;
    end

    fprintf('\n%s: zeta_min = %.5f, estable = %d\n', ...
            nombres{k},zetaMin(k),estable(k));
    disp(polos{k});
end

salida.tabla = table(nombres.',estable,zetaMin,OS_polos,ts_polos, ...
    OS_lineal,ts_lineal,'VariableNames', ...
    {'Controlador','Estable','Zeta_min','OS_polos_pct', ...
     'ts_polos_s','OS_lineal_pct','ts_lineal_s'});
salida.polos = polos;
disp(salida.tabla);

% Error estacionario: referencia, gravedad y par perturbador.
G0 = dcgain(G);
ueq = p.R*Gamma*sin(theta0)/(eta*N*p.K);
err_ref_10 = 10/(1 + 30*G0);
err_par_04 = (0.4/(kg + 30*eta*N*p.K/p.R))*180/pi;
f = @(th) 30*(theta0-th) - p.R*Gamma*sin(th)/(eta*N*p.K);
thetaP = fzero(f,[0 theta0]);
err_gravedad = (theta0-thetaP)*180/pi;

fprintf('\nC1: error por escalon incremental de 10 grados = %.3f grados\n',err_ref_10);
fprintf('C1: desviacion por par constante de 0.4 Nm = %.3f grados\n',err_par_04);
fprintf('C1: error por gravedad con referencia de 45 grados = %.3f grados\n',err_gravedad);
fprintf('Voltaje necesario para sostener 45 grados = %.4f V\n',ueq);
fprintf('C2 y C3: error estacionario nulo ante entradas constantes (si no saturan).\n');
fprintf('C4: inestable; no tiene error estacionario definido.\n');

% Guardar los resultados que respaldan los polos, el amortiguamiento,
% las respuestas lineales y el analisis del error estacionario.
salida.ganancias = ganancias;
salida.parametros_identificados = p;
salida.configuracion = struct('L',L,'N',N,'eta',eta,'mb',mb, ...
    'l',l,'g',g,'theta0',theta0,'tau',tau,'Nf',Nf);
salida.G = G;
salida.Gd = Gd;
salida.transferencias_cerradas = T;
salida.error_C1 = struct('G0_rad_V',G0,'u_equilibrio_V',ueq, ...
    'error_referencia_10deg',err_ref_10, ...
    'error_par_04Nm_deg',err_par_04, ...
    'theta_equilibrio_rad',thetaP, ...
    'error_gravedad_deg',err_gravedad);

% Las series de la figura lineal se guardan con su vector de tiempo.
t = (0:0.005:20).';
salida.t_lineal_s = t;
salida.theta_lineal = cell(4,1);
for k = 1:4
    if estable(k)
        salida.theta_lineal{k} = step(T{k},t);
    end
end

dirOut = fullfile(fileparts(mfilename('fullpath')),'resultados_c_G18');
if ~exist(dirOut,'dir'), mkdir(dirOut); end
archivoMAT = fullfile(dirOut,'polos_respuesta_G18.mat');
save(archivoMAT,'salida');
fprintf('Polos, respuestas lineales y errores guardados en: %s\n',archivoMAT);

% Figura 1: polos cercanos al eje imaginario (zoom).
figure;
for k = 1:4
    subplot(2,2,k);
    plot(real(polos{k}),imag(polos{k}),'x','LineWidth',1.5,'MarkerSize',8);
    hold on;
    plot([0 0],[-80 80],'--','LineWidth',1.5);
    xlim([-30 10]); ylim([-80 80]); grid on;
    xlabel('Parte real [1/s]'); ylabel('Parte imaginaria [rad/s]');
    title(nombres{k},'Interpreter','none');
end

% Figura 2: escalon lineal de referencia, solo lazos estables.
figure; hold on;
for k = 1:3
    plot(t,salida.theta_lineal{k},'LineWidth',1.5, ...
        'DisplayName',nombres{k});
end
grid on; xlabel('Tiempo [s]'); ylabel('Delta theta / Delta referencia');
title('Respuesta lineal a un escalon de referencia','Interpreter','none');
legend('Location','best');

% NOTA: las formulas de segundo orden no son confiables para C2 y C3:
% otros polos y ceros afectan el transitorio. S1-S4 requieren modelo no lineal.
end
