function salida = simular_no_lineal()
% controladores_dados.m y metricas_escalon.m.
% No utiliza las corridas de identificacion ni el banco_G18.p.

if exist('metricas_escalon','file') ~= 2
    error('Falta metricas_escalon.m.');
end
if exist('pid_discreto','file') ~= 2 || exist('controladores_dados','file') ~= 2
    error('Faltan pid_discreto.m y/o controladores_dados.m oficiales.');
end

p = resultados_G18();
par = struct('L',0.002,'N',20,'eta',0.85,'mb',0.1, ...
    'l',0.25,'g',9.81,'tau',0.012,'Ts',0.001,'Nf',100, ...
    'Usat',12,'ws',0.01,'enc',2*pi/4096);

C = controladores_dados();
assert(numel(C)==4, 'Se esperan exactamente cuatro controladores.');
K = [[C.Kp].',[C.Ki].',[C.Kd].'];
nomC = {C.nombre};

% Cada fila corresponde a un controlador; cada columna a un escenario.
puntajes = zeros(4,4);
salidas = cell(4,4);
medidas = cell(4,4);
fallo = false(4,4);

for k = 1:4
    for esc = 1:4
        o = simularEscenario(p,par,C(k),esc);
        salidas{k,esc} = o;

        if esc == 3
            m = metricasS3(o,pi/4);
            puntajes(k,esc) = calificarS3(m);
            fallo(k,esc) = m.dev > 10 || abs(m.ess) > 5;
        else
            [r0,r1,tf] = referenciaEscenario(esc);
            m = metricas_escalon(o,r0,r1,4,tf,par.Usat);
            puntajes(k,esc) = calificarEscalon(m,esc);
            fallo(k,esc) = abs(m.ess) > 5 || m.sat > 50;
        end

        if fallo(k,esc), puntajes(k,esc) = 0; end
        medidas{k,esc} = m;
        fprintf('%s / S%d: %2d puntos%s\n',nomC{k},esc, ...
            puntajes(k,esc),sufijoFallo(fallo(k,esc)));
    end
end

total = sum(puntajes,2);
tabla = table(nomC.',puntajes(:,1),puntajes(:,2),puntajes(:,3), ...
    puntajes(:,4),total, ...
    'VariableNames',{'Controlador','S1','S2','S3','S4','Total'});
disp(tabla);

% Desempate: elige primero el de mayor puntaje; se reportan empates.
mejores = find(total == max(total));
elegido = mejores(1);
if numel(mejores)>1
    warning('Hay un empate entre %s. Revise antes de enviar la eleccion.', ...
        mat2str(mejores.'));
end

% Zeta_min: misma definicion oficial usada en inciso b).
zeta = calcularZetas(p,par,K);
pred = struct('S1_OS',medidas{elegido,1}.OS, ...
              'S1_ts',medidas{elegido,1}.ts, ...
              'S1_ess',abs(medidas{elegido,1}.ess), ...
              'S3_dev',medidas{elegido,3}.dev);

% Una tabla con todas las metricas facilita documentar el informe.
ctrl = cell(16,1); escenario = zeros(16,1);
OS = NaN(16,1); ts = OS; ess = OS; sat = OS; TV = OS;
dev = OS; trec = OS; puntos = zeros(16,1); fallido = false(16,1);
for k = 1:4
    for esc = 1:4
        j = (k-1)*4+esc;
        ctrl{j} = nomC{k}; escenario(j) = esc;
        m = medidas{k,esc};
        if esc==3
            dev(j)=m.dev; trec(j)=m.trec; ess(j)=m.ess;
        else
            OS(j)=m.OS; ts(j)=m.ts; ess(j)=m.ess;
            sat(j)=m.sat; TV(j)=m.TV;
        end
        puntos(j)=puntajes(k,esc); fallido(j)=fallo(k,esc);
    end
end
tablaMetricas = table(ctrl,escenario,OS,ts,ess,sat,TV,dev,trec, ...
    puntos,fallido,'VariableNames',{'Controlador','Escenario', ...
    'OS_pct','ts_s','ess_deg','sat_pct','TV_V_s','dev_deg', ...
    'trec_s','Puntos','Fallido'});

fprintf('\nELECCION SUGERIDA: C%d (%d/65 puntos)\n',elegido,total(elegido));
fprintf('zeta = [%.6f %.6f %.6f %.6f]\n',zeta);
fprintf('Prediccion: S1 OS=%.4g%%, ts=%.4g s, ess=%.4g deg; S3 dev=%.4g deg\n', ...
    pred.S1_OS,pred.S1_ts,pred.S1_ess,pred.S3_dev);

salida = struct('tabla',tabla,'puntajes',puntajes,'metricas',{medidas}, ...
    'corridas',{salidas},'fallo',fallo,'eleccion',elegido, ...
    'zeta',zeta,'prediccion',pred,'tabla_metricas',tablaMetricas, ...
    'parametros_identificados',p,'configuracion',par, ...
    'ganancias',K,'nombres_controladores',{nomC});

dirOut = fullfile(fileparts(mfilename('fullpath')),'resultados_c_G18');
if ~exist(dirOut,'dir'), mkdir(dirOut); end
% El MAT permite respaldar cada cifra del informe sin recalcular los casos.
% salida.corridas{k,esc}: tiempo, estados, referencia y voltajes de Ck/Sesc.
% salida.metricas{k,esc}: metricas oficiales de esa misma corrida.
% Se guardan tambien las tablas y los parametros como variables directas
% para facilitar su inspeccion con load('simulaciones_G18.mat').
archivoMAT = fullfile(dirOut,'simulaciones_G18.mat');
save(archivoMAT,'salida','tabla','tablaMetricas','puntajes', ...
    'zeta','pred','p','par','K','nomC');
fprintf('Resultados de las 16 simulaciones guardados en: %s\n',archivoMAT);
writetable(tabla,fullfile(dirOut,'puntajes_G18.csv'));
writetable(tablaMetricas,fullfile(dirOut,'metricas_G18.csv'));


% La plantilla oficial requiere solo numeros. No sobrescribir sin permiso.
archivo = fullfile(fileparts(mfilename('fullpath')),'controlador_G18.m');
if exist(archivo,'file')
    warning('Ya existe controlador_G18.m; NO se sobrescribio.');
elseif numel(mejores)>1
    warning('No se genero controlador_G18.m porque hay empate en puntajes.');
elseif all(isfinite([zeta, pred.S1_OS, pred.S1_ts, ...
                         pred.S1_ess, pred.S3_dev]))
    escribirControlador(archivo,elegido,zeta,pred);
    fprintf('Generado: %s\n',archivo);
else
    warning('Predicciones no finitas: revise las corridas antes de crear controlador_G18.m.');
end

% Las figuras se generan al final: un error grafico no impide guardar el MAT.
graficarS4(salidas,nomC);
fprintf('Simulaciones realizadas con el PID digital y las metricas oficiales.\n');
end

function o = simularEscenario(p,c,gan,esc)
% Modelo no lineal, encoder, pid_discreto.m oficial y retardo de bus.
[r0,r1,tf] = referenciaEscenario(esc);
t = (0:round(tf/c.Ts)).'*c.Ts;
n = numel(t); nd = round(c.tau/c.Ts);
theta = zeros(n,1); omega = zeros(n,1); corriente = zeros(n,1);
u = zeros(n,1); ua = zeros(n,1); r = zeros(n,1);

mp = p.mp;
if esc==4, mp = 1.5*mp; end
J0 = p.J-(c.mb/3+p.mp)*c.l^2;
J = J0+(c.mb/3+mp)*c.l^2;
Gamma = (c.mb/2+mp)*c.g*c.l;
assert(J>0, 'La inercia total debe ser positiva.');

st = struct('I',0,'D',0,'yp',NaN);

for k = 1:n
    if t(k)<4, r(k)=r0; else, r(k)=r1; end

    % Medida del encoder: el testbench usa 4096 cuentas/revolucion.
    y = round(theta(k)/c.enc)*c.enc;
    [u(k),st] = pid_discreto(r(k),y,st,gan);

    if k>nd, ua(k)=u(k-nd); end  % 12 muestras de retardo exacto.
    if k==n, break; end

    d = 0;
    if esc==3 && t(k)>=4 && t(k)<6, d=0.4; end
    x = [theta(k);omega(k);corriente(k)];
    h = c.Ts/2;  % Dos subpasos RK4, h=0.5 ms.
    for j=1:2
        f1=dinamica(x,ua(k),d,J,Gamma,p,c);
        f2=dinamica(x+h*f1/2,ua(k),d,J,Gamma,p,c);
        f3=dinamica(x+h*f2/2,ua(k),d,J,Gamma,p,c);
        f4=dinamica(x+h*f3,ua(k),d,J,Gamma,p,c);
        x=x+h*(f1+2*f2+2*f3+f4)/6;
    end
    if any(~isfinite(x)) || max(abs(x))>1e7
        error('Divergencia numerica en %s/S%d, t=%.3f.',gan.nombre,esc,t(k));
    end
    theta(k+1)=x(1); omega(k+1)=x(2); corriente(k+1)=x(3);
end

o = struct('t',t,'theta',round(theta/c.enc)*c.enc,'u',u, ...
    'theta_real',theta,'omega',omega,'i',corriente, ...
    'u_aplicada',ua,'r',r);
end

function dx = dinamica(x,u,d,J,Gamma,p,c)
dx = [x(2); ...
    (c.eta*c.N*p.K*x(3)-p.b*x(2) ...
     -p.tc*tanh(x(2)/c.ws)-Gamma*sin(x(1))+d)/J; ...
    (u-p.R*x(3)-c.N*p.K*x(2))/c.L];
end

function [r0,r1,tf] = referenciaEscenario(esc)
th0 = pi/4;
switch esc
    case {1,4}, r0=th0-10*pi/180; r1=th0; tf=8;
    case 2, r0=th0; r1=th0+30*pi/180; tf=9;
    case 3, r0=th0; r1=th0; tf=6;
    otherwise, error('Escenario no reconocido.');
end
end

function m = metricasS3(o,theta0)
ix = o.t>=4 & o.t<6;
desv = abs(o.theta(ix)-theta0)*180/pi;
m.dev = max(desv);
m.ess = abs(theta0-mean(o.theta(o.t>=5.5 & o.t<6)))*180/pi;
idx = find(desv>1);
twin = o.t(ix);
if isempty(idx)
    m.trec = 0;
elseif idx(end)==numel(twin)
    m.trec = Inf;
else
    m.trec = twin(idx(end)+1)-4;
end
end

function puntos = calificarEscalon(m,esc)
switch esc
    case 1
        puntos = puntuar(m.OS,[2 5 10]) + ...
            puntuar(m.ts,[0.5 1 2]) + ...
            puntuar(abs(m.ess),[0.1 0.3 1]) + ...
            puntuar(m.TV,[30 60 120]);
    case 2
        puntos = puntuar(m.OS,[2 5 10]) + ...
            puntuar(m.ts,[0.6 1.2 2.5]) + ...
            puntuar(abs(m.ess),[0.1 0.3 1]) + ...
            puntuar(m.sat,[5 10 20]);
    case 4
        puntos = puntuar(m.OS,[5 10 20]) + ...
            puntuar(m.ts,[1 2 3]) + ...
            puntuar(abs(m.ess),[0.1 0.3 1]);
end
end

function puntos = calificarS3(m)
puntos = puntuar(m.dev,[1.5 2.5 4]) + ...
         puntuar(m.trec,[0.5 1 2]);
end

function puntos = puntuar(v,limites)
if ~isfinite(v), puntos=0;
elseif v<=limites(1), puntos=5;
elseif v<=limites(2), puntos=3;
elseif v<=limites(3), puntos=1;
else, puntos=0;
end
end

function zeta = calcularZetas(p,c,ganancias)
s=tf('s');
Gamma=(c.mb/2+p.mp)*c.g*c.l;
kg=Gamma*cos(pi/4);
G=tf(c.eta*c.N*p.K,[p.J*c.L, p.J*p.R+c.L*p.b, ...
    c.L*kg+p.R*p.b+c.eta*c.N^2*p.K^2, p.R*kg]);
Gd=G*(1-c.tau*s/2)/(1+c.tau*s/2);
zeta=zeros(1,4);
for k=1:4
    kp=ganancias(k,1); ki=ganancias(k,2); kd=ganancias(k,3);
    Ce=kp; if ki~=0, Ce=Ce+ki/s; end
    Cy=0; if kd~=0, Cy=kd*s/(1+s/c.Nf); end
    pk=pole(feedback(Gd*(Ce+Cy),1));
    zeta(k)=min(-real(pk)./abs(pk));
end
end

function graficarS4(salidas,nomC)
% C4 primero, C3 al final
orden = [4 1 2 3];
%% FIGURA 1: ANGULO
figure('Name','S4: Angulo');
hold on;
ref = salidas{3,4};
% Referencia primero, para que no tape las curvas
hRef = plot(ref.t,ref.r*180/pi,'--', ...
    'LineWidth',1.5);
hTheta = gobjects(1,4);
for j = 1:4

    k = orden(j);
    o = salidas{k,4};

    hTheta(j) = plot(o.t,o.theta*180/pi, ...
        'LineWidth',1.5);

end

grid on;
xlabel('Tiempo [s]');
ylabel('Angulo [grados]');
title('S4: masa +50%','Interpreter','none');

xlim([0 8]);

legend([hTheta hRef], ...
    [nomC(orden),{'Referencia'}], ...
    'Location','best');


%% FIGURA 2: VOLTAJE

figure('Name','S4: Voltaje');
hold on;

% Limites de saturacion
plot([0 8],[12 12],':', ...
    'LineWidth',1.5,'HandleVisibility','off');

plot([0 8],[-12 -12],':', ...
    'LineWidth',1.5,'HandleVisibility','off');

hU = gobjects(1,4);

for j = 1:4

    k = orden(j);
    o = salidas{k,4};

    hU(j) = plot(o.t,o.u, ...
        'LineWidth',1.5);
end

grid on;
xlabel('Tiempo [s]');
ylabel('Voltaje comandado [V]');
title('S4: masa +50%','Interpreter','none');

xlim([0 8]);
ylim([-13 13]);
legend(hU,nomC(orden),'Location','best');
end

function s = sufijoFallo(esFallo)
if esFallo, s=' (escenario fallido)'; else, s=''; end
end

function escribirControlador(archivo,elegido,zeta,pred)
f=fopen(archivo,'w');
assert(f~=-1,'No se pudo crear controlador_G18.m.');
try
    fprintf(f,'function c = controlador_G18()\n');
    fprintf(f,'c.eleccion = %d;\n',elegido);
    fprintf(f,'c.zeta = [%.12g %.12g %.12g %.12g];\n',zeta);
    fprintf(f,'c.prediccion.S1_OS = %.12g;\n',pred.S1_OS);
    fprintf(f,'c.prediccion.S1_ts = %.12g;\n',pred.S1_ts);
    fprintf(f,'c.prediccion.S1_ess = %.12g;\n',pred.S1_ess);
    fprintf(f,'c.prediccion.S3_dev = %.12g;\n',pred.S3_dev);
    fprintf(f,'end\n');
catch ME
    fclose(f);
    rethrow(ME);
end
fclose(f);
end
