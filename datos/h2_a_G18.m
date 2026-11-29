function salida = h2_a_G18(accion)
%H2_A_G18  Identificacion y graficas del Hito 2(a), SOLO MATLAB.
% USO:
%   h2_a_G18('identificar')   % Reutiliza las 30 corridas ya adquiridas.
%   h2_a_G18('adquirir')      % OPCIONAL: obtiene corridas desde banco_G18.p.
% Los 30 MAT estan en ../datos/identificación/ respecto a codigo/.
% La salida oficial se escribe en resultados_G18.m, campos R,K,J,b,tc,mp.
if nargin<1 || isempty(accion), accion='identificar'; end
switch lower(char(accion))
    case 'adquirir'
        adquirir_corridas_G18();
        salida=[];
    case 'identificar'
        salida=identificar_corridas_G18();
    otherwise
        error('Accion desconocida. Use ''adquirir'' o ''identificar''.');
end
end

function salida = identificar_corridas_G18()
% Usa el banco a diferentes amplitudes y ajusta los parametros con 3 repeticiones.
%
% Si faltan archivos .mat, ejecute antes h2_a_G18('adquirir').
%
% NO emplea datos sinteticos ni Python. Solo archivos .mat del banco G18.
% Fase 1: estimadores fisicos R, K, b, tc en regimen.
% Fase 2: J0 (sin carga) y mp (con carga) por trayectorias no lineales.
% Fase 3: refinamiento simultaneo de los seis parametros.
% Fase 4: dispersion entre corridas/amplitudes, correlaciones y archivos.
% lsqnonlin se usa si existe; si no, fminsearch de MATLAB base.

raiz=fileparts(mfilename('fullpath'));
carpeta=fullfile(raiz,'..','datos','identificación');
assert(isfolder(carpeta), ...
    'Falta la carpeta datos/identificación junto a codigo/.');
archivos=dir(fullfile(carpeta,'*.mat'));
assert(numel(archivos)>=20, ...
    'Se necesitan las corridas adicionales, no solo los 3 ensayos del Hito 1.');

% Leer y verificar las corridas originales del banco, sin modificarlas.
pruebas=struct([]);
ids=[];
for k=1:numel(archivos)
    carga=load(fullfile(carpeta,archivos(k).name));
    assert(isfield(carga,'datos'), 'Archivo MAT sin estructura datos.');
    d=carga.datos;
    assert(isfield(d,'exp') && isfield(d,'firma') && isfield(d,'id'));
    assert(d.grupo==18, 'Hay una corrida de un grupo diferente.');
    assert(numel(d.t)==numel(d.i) && numel(d.t)==numel(d.theta));
    assert(all(isfinite(d.i(:))) && all(isfinite(d.theta(:))));
    assert(all(diff(d.t(:))>0),'Vector de tiempos invalido.');
    assert(abs(d.exp.A)<=3.0+1e-8,'Amplitud inesperada: revisar plan.');
    ids(end+1)=double(d.id); %#ok<AGROW>
    d.archivo=archivos(k).name;
    if isempty(pruebas), pruebas=d; else, pruebas(end+1)=d; end %#ok<AGROW>
end
assert(numel(unique(ids))==numel(ids),'ID del banco repetido: revisar archivos.');

% Comprobar diversidad de ensayos y agrupar repeticiones de igual amplitud.
tipos=cell(1,numel(pruebas));
for k=1:numel(pruebas), tipos{k}=char(pruebas(k).exp.tipo); end
assert(sum(strcmp(tipos,'rotor_bloqueado'))>=4);
assert(sum(strcmp(tipos,'sin_carga'))>=10);
assert(sum(strcmp(tipos,'escalon'))>=6);
grupos=agrupar_corridas(pruebas);

fprintf('\nIdentificacion G18 en MATLAB: %d corridas autenticas, %d condiciones.\n', ...
        numel(pruebas),numel(grupos));
for k=1:numel(grupos)
    fprintf('  %-17s %5.1f V: %d repeticiones\n', ...
        grupos(k).exp.tipo,grupos(k).exp.A,grupos(k).n);
    assert(grupos(k).n>=2,'Cada condicion requiere >=2 repeticiones.');
end

% ---- 1. R: solo rotor bloqueado, t>=0.6s (>75 L/R nominales).
R_i=[];
for k=1:numel(pruebas)
    d=pruebas(k);
    if ~strcmp(d.exp.tipo,'rotor_bloqueado'),continue;end
    ventana=d.t>=0.6 & d.t<=d.t(end)-0.05;
    corriente=mean(d.i(ventana));
    assert(abs(corriente)>0.1,'Corriente demasiado baja para identificar R.');
    R_i(end+1)=d.exp.A/corriente; %#ok<AGROW>
end
R=mean(R_i); sR=std(R_i,0);

% ---- 2. K: fcem de SIN CARGA a distintas velocidades.
K_i=[]; velocidades=[]; corrientes=[]; amplitudes=[];
for k=1:numel(pruebas)
    d=pruebas(k);
    if ~strcmp(d.exp.tipo,'sin_carga'),continue;end
    tramo=d.t>max(0.90,d.t(end)-0.45) & d.t<d.t(end)-0.05;
    assert(nnz(tramo)>80,'Corrida demasiado corta para medir regimen.');
    recta=polyfit(d.t(tramo),d.theta(tramo),1);
    omega=recta(1);
    if abs(omega)<=0.20
        warning('%s: velocidad pequena; se excluye del regimen.',d.archivo);
        continue
    end
    i_ss=mean(d.i(tramo));
    K_est=(d.exp.A-R*i_ss)/(20*omega);
    if K_est<=0 || ~isfinite(K_est)
        error('K no fisico en %s: revisar estacionariedad.',d.archivo);
    end
    K_i(end+1)=K_est; %#ok<AGROW>
    velocidades(end+1)=omega; %#ok<AGROW>
    corrientes(end+1)=i_ss; %#ok<AGROW>
    amplitudes(end+1)=d.exp.A; %#ok<AGROW>
end
assert(numel(K_i)>=9,'Insuficientes velocidades distintas sin carga.');
assert(any(velocidades>0.2) && any(velocidades<-.2), ...
    'Se necesitan velocidades POSITIVAS y NEGATIVAS para la friccion.');
assert(numel(unique(round(abs(velocidades)*10)/10))>=3, ...
    'Se necesitan >=3 magnitudes de velocidad para separar b y tc.');
K=median(K_i); sK=std(K_i,0);

% ---- 3. Fricciones: regresion y = b*omega + tc*sign(omega).
X=[velocidades(:),sign(velocidades(:))];
y=0.85*20*K*corrientes(:);
assert(rank(X)==2 && cond(X)<1e4,'Fricciones no identificables; variar A.');
beta=X\y;
assert(all(beta>0), ...
    'Regresion de friccion negativa: revisar amplitudes/regimen.');
b=beta(1); tc=beta(2);
sigma2=sum((y-X*beta).^2)/max(length(y)-2,1);
cov_f=sigma2*pinv(X'*X);
sb=sqrt(max(cov_f(1,1),0));
stc=sqrt(max(cov_f(2,2),0));

% ---- 4. J0: transitorios SIN CARGA, sin derivar el encoder.
base=struct('R',R,'K',K,'J0',0.002,'b',b,'tc',tc,'mp',0.5);
J0_i=[];
for k=1:numel(grupos)
    if ~strcmp(grupos(k).exp.tipo,'sin_carga'),continue;end
    r=grupos(k);
    obj=@(z) costo_condicion(cambiar(base,'J0',z),r);
    z=fminbnd(obj,0.0005,0.01,optimset('TolX',1e-6,'Display','off'));
    J0_i(end+1)=z; %#ok<AGROW>
end
assert(numel(J0_i)>=3,'Se requieren multiples amplitudes sin carga.');
J0=median(J0_i); sJ0=std(J0_i,0);
base.J0=J0;

% ---- 5. Masa mp: ajuste DINAMICO con gravedad + inercia dependiente de mp.
% Un equilibrio estatico aislado puede estar sesgado por friccion seca.
mp_i=[];
for k=1:numel(grupos)
    if ~strcmp(grupos(k).exp.tipo,'escalon'),continue;end
    r=grupos(k);
    obj=@(z) costo_condicion(cambiar(base,'mp',z),r);
    z=fminbnd(obj,0.1,0.9,optimset('TolX',1e-5,'Display','off'));
    mp_i(end+1)=z; %#ok<AGROW>
end
assert(numel(mp_i)>=3,'Se requieren multiples amplitudes con carga.');
mp=median(mp_i); smp=std(mp_i,0);
base.mp=mp;

fprintf('\nEstimadores preliminares: R=%.6g K=%.6g J0=%.6g b=%.6g tc=%.6g mp=%.6g\n', ...
        R,K,J0,b,tc,mp);

% ---- 6. Refinamiento conjunto de TODOS los parametros.
% Tres semillas y limites fisicos; evita depender de un solo inicio.
param0=[R K J0 b tc mp];
lim_inf=[0.8 0.005 0.0001 0.00001 0.00001 0.1];
lim_sup=[4.0 0.060 0.0200 0.20000 0.30000 0.9];
factores=[1 1 1 1 1 1; 1 1 1 0.8 1.2 1; 1 1 1.1 1.2 0.8 1.05];
soluciones=[]; costes=[]; estados=[];
for ini=1:size(factores,1)
    semilla=acotar(param0.*factores(ini,:),lim_inf,lim_sup);
    fprintf('Ajuste conjunto, inicio %d/%d ...\n',ini,size(factores,1));
    if exist('lsqnonlin','file')==2
        opts=optimset('Display','off','MaxIter',80, ...
                      'MaxFunEvals',450,'TolX',1e-7,'TolFun',1e-6);
        [v,costo,~,estado]=lsqnonlin(@(v) residuos(v,grupos), ...
            semilla,lim_inf,lim_sup,opts);
    else
        % Sin Optimization Toolbox: fminsearch sobre variables acotadas.
        q0=log((semilla-lim_inf)./(lim_sup-semilla));
        fun=@(q) sum(residuos(desacotar(q,lim_inf,lim_sup),grupos).^2);
        opts=optimset('Display','off','MaxIter',1000, ...
                      'MaxFunEvals',2000,'TolX',1e-4,'TolFun',1e-3);
        [q,costo,estado]=fminsearch(fun,q0,opts);
        v=desacotar(q,lim_inf,lim_sup);
    end
    soluciones(ini,:)=v; %#ok<AGROW>
    costes(ini)=costo; %#ok<AGROW>
    estados(ini)=estado; %#ok<AGROW>
    if estado<=0
        warning('Inicio %d: optimizador termino sin convergencia confirmada.',ini);
    end
    fprintf('  costo de ajuste: %.7g; estado: %d\n',costo,estado);
end
convergentes=find(estados>0);
if ~isempty(convergentes)
    [~,pos]=min(costes(convergentes)); optimo=convergentes(pos);
else
    error(['NINGUN inicio confirmo convergencia. No se modificara ', ...
           'resultados_G18.m; revise el diseno y el ajuste.']);
end
v=soluciones(optimo,:);
proporcion=(v-lim_inf)./(lim_sup-lim_inf);
if any(proporcion<1e-3 | proporcion>1-1e-3)
    warning('Uno o mas parametros estan cerca de una cota: revisar identificabilidad.');
end
p=struct('R',v(1),'K',v(2),'J0',v(3),'b',v(4),'tc',v(5),'mp',v(6));
p.J=p.J0+(0.1/3+p.mp)*0.25^2;

% ---- 7. Incertidumbre condicional local (adicional a dispersion experimental).
res0=residuos(v,grupos);
D=zeros(numel(res0),numel(v));
for j=1:numel(v)
    h=1e-4*max(abs(v(j)),1e-5);
    arriba=v; abajo=v; arriba(j)=v(j)+h; abajo(j)=v(j)-h;
    D(:,j)=(residuos(arriba,grupos)-residuos(abajo,grupos))/(2*h);
end
varianza=sum(res0.^2)/max(numel(res0)-numel(v),1);
cov_local=varianza*pinv(D'*D);
s_local=sqrt(max(diag(cov_local)',0));
condicion=cond(D);
fprintf('Condicion Jacobiano local: %.3g (grande => parametros correlacionados).\n',condicion);
if condicion>1e5
    warning('Identificacion mal condicionada. Revisar velocidades, amplitudes y tiempos.');
end

% Dispersión entre ensayos originales de cada familia/amplitud.
% Para b,tc: regresion de multiples velocidades; para J0 y mp:
% variacion entre ajustes de distintas amplitudes (no IC absoluto).
s_experimental=[sR sK sJ0 sb stc smp];
s_reporte=max(s_experimental,s_local);
gradJ=[0 0 1 0 0 0.25^2];
sJlocal=sqrt(max(gradJ*cov_local*gradJ',0));
sJemp=sqrt(sJ0^2+(0.25^2*smp)^2);
sJ=max(sJlocal,sJemp);

tabla=table({'R';'K';'J0';'b';'tc';'mp';'J_total'}, ...
    [v(:);p.J],[s_reporte(:);sJ], ...
    {'Ohm';'V s/rad';'kg m^2';'N m s/rad';'N m';'kg';'kg m^2'}, ...
    'VariableNames',{'Parametro','Estimado','Dispersion_o_SE_aproximada','Unidad'});
fprintf('\nRESULTADOS: disp. conservadora = max(dispersion de corridas, SE local).\n');
disp(tabla);
fprintf('Comparacion de nominales: R %+.1f %%, K %+.1f %%, J0 %+.1f %%\n', ...
    100*(p.R/2-1),100*(p.K/0.025-1),100*(p.J0/0.002-1));
fprintf('b motor nominal reflejado = %.5f N*m*s/rad; b incluye otras perdidas.\n',0.008);
fprintf('mp en rango de ficha [0.1,0.9] kg; tc sin nominal de ficha.\n');

% ---- 8. Guardar evidencia y archivo de respuesta oficial.
dir_out=fullfile(raiz,'resultados');
if ~exist(dir_out,'dir'),mkdir(dir_out);end
writetable(tabla,fullfile(dir_out,'identificacion_MATLAB_G18.csv'));
save(fullfile(dir_out,'identificacion_MATLAB_G18.mat'), ...
     'p','tabla','pruebas','grupos','s_experimental','s_local', ...
     'cov_local','condicion','soluciones','costes','estados','R_i','K_i','J0_i','mp_i', ...
     'velocidades','corrientes','amplitudes');

% Nombre/estructura EXACTOS de plantilla_resultados_GXX.m.
escribir_resultados(fullfile(raiz,'resultados_G18.m'),p);
graficar_ajustes(grupos,p,dir_out);
graficar_friccion(velocidades,corrientes,p,dir_out);

salida=struct('p',p,'tabla',tabla,'costes',costes, ...
    'dispersion_entre_corridas',s_experimental, ...
    'error_local_condicional',s_local);
fprintf('\nGenerado resultados_G18.m con los seis campos oficiales.\n');
fprintf('No usar como VALIDACION las mismas corridas incluidas aqui.\n');
end

% =====================================================================
function grupos=agrupar_corridas(pruebas)
grupos=struct([]);
for j=1:numel(pruebas)
    d=pruebas(j); pos=0;
    for k=1:numel(grupos)
        if strcmp(grupos(k).exp.tipo,d.exp.tipo) && ...
                abs(grupos(k).exp.A-d.exp.A)<1e-10
            pos=k;break
        end
    end
    if pos==0
        nuevo=struct('t',double(d.t(:)), 'i',double(d.i(:)), ...
            'theta',double(d.theta(:)), 'exp',d.exp,'n',1);
        if isempty(grupos),grupos=nuevo;else,grupos(end+1)=nuevo;end %#ok<AGROW>
    else
        assert(numel(grupos(pos).t)==numel(d.t) && ...
            max(abs(grupos(pos).t-double(d.t(:))))<1e-8, ...
            'No se pueden promediar tiempos de corridas diferentes.');
        grupos(pos).i=grupos(pos).i+double(d.i(:));
        grupos(pos).theta=grupos(pos).theta+double(d.theta(:));
        grupos(pos).n=grupos(pos).n+1;
    end
end
for j=1:numel(grupos)
    grupos(j).i=grupos(j).i/grupos(j).n;
    grupos(j).theta=grupos(j).theta/grupos(j).n;
end
end

function p=cambiar(p,campo,valor)
p.(campo)=valor;
end

function v=acotar(v,cota_inf,cota_sup)
v=max(cota_inf+1e-6*(cota_sup-cota_inf), ...
      min(cota_sup-1e-6*(cota_sup-cota_inf),v));
end

function v=desacotar(q,cota_inf,cota_sup)
v=cota_inf+(cota_sup-cota_inf)./(1+exp(-q));
end

function valor=costo_condicion(p,r)
res=resid_condicion(p,r);
valor=sum(res.^2);
end

function res=resid_condicion(p,r)
% Muestras a 10 ms (banco registra a 1 ms) y amplitud de ruido/modelo.
indices=find(r.t>=0.52);
indices=indices(1:10:end);
[th,ii]=modelo_G18(p,r,indices);
escala=sqrt(150/numel(indices));
res=escala*(ii-r.i(indices))/0.020;
if ~strcmp(r.exp.tipo,'rotor_bloqueado')
    res=[res;escala*(th-r.theta(indices))/0.005];
end
end

function res=residuos(v,grupos)
p=struct('R',v(1),'K',v(2),'J0',v(3), ...
    'b',v(4),'tc',v(5),'mp',v(6));
res=[];
for k=1:numel(grupos)
    res=[res;resid_condicion(p,grupos(k))]; %#ok<AGROW>
end
end

function escribir_resultados(ruta,p)
fid=fopen(ruta,'w');
assert(fid>0,'No se pudo crear resultados_G18.m.');
limpieza=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'function p = resultados_G18()\n');
fprintf(fid,'%%RESULTADOS_G18 Parametros identificados - Hito 2. MT-7001 II-2026.\n');
fprintf(fid,'%%   Solo numeros, en SI. Mecanica referida al EJE DE SALIDA.\n');
fprintf(fid,'%%   L, eta y retardo son exactos; no se reportan.\n');
fprintf(fid,'p.R   = %.12g;  %% resistencia de armadura [Ohm]\n',p.R);
fprintf(fid,'p.K   = %.12g;  %% constante de motor [V s/rad]\n',p.K);
fprintf(fid,'p.J   = %.12g;  %% inercia total equivalente [kg m^2]\n',p.J);
fprintf(fid,'p.b   = %.12g;  %% friccion viscosa equivalente [N m s/rad]\n',p.b);
fprintf(fid,'p.tc  = %.12g;  %% friccion de Coulomb equivalente [N m]\n',p.tc);
fprintf(fid,'p.mp  = %.12g;  %% masa puntual en la punta [kg]\n',p.mp);
fprintf(fid,'end\n');
end

function graficar_ajustes(grupos,p,dir_out)
% Tres condiciones representativas, dentro de la muestra de identificacion.
tipos={'rotor_bloqueado','sin_carga','escalon'};
fig=figure('Name','Identificacion H2(a): datos vs modelo');
for j=1:3
    ids=find(arrayfun(@(x) strcmp(x.exp.tipo,tipos{j}),grupos));
    % Elegir amplitud intermedia, evitando seleccionar siempre un extremo.
    a=arrayfun(@(k) abs(grupos(k).exp.A),ids);
    [~,ind]=min(abs(a-median(a)));
    r=grupos(ids(ind));
    [th,ii]=modelo_G18(p,r);
    subplot(3,2,2*j-1);
    plot(r.t,r.i,'-','LineWidth',1.7);hold on;
    plot(r.t,ii,'--','LineWidth',1.7);
    xlabel('Tiempo [s]');ylabel('Corriente [A]');grid on;
    title(sprintf('%s: %+g V',r.exp.tipo,r.exp.A));
    legend('Banco (promedio)','Modelo','Location','best');
    subplot(3,2,2*j);
    plot(r.t,r.theta,'-','LineWidth',1.7);hold on;
    plot(r.t,th,'--','LineWidth',1.7);
    xlabel('Tiempo [s]');ylabel('Angulo [rad]');grid on;
    title(sprintf('%s: %+g V',strrep(r.exp.tipo,'_',' '),r.exp.A), ...
        'Interpreter','none');
    legend('Banco (promedio)','Modelo','Location','best');
end
saveas(fig,fullfile(dir_out,'ajuste_MATLAB_G18.png'));
end

function graficar_friccion(velocidades,corrientes,p,dir_out)
% Evidencia fundamental de la realimentacion del Hito 1:
% varias magnitudes y ambos signos separan el par viscosa y Coulomb.
w=velocidades(:);
torque=0.85*20*p.K*corrientes(:);
neg=linspace(min(w),-1e-6,160);
pos=linspace(1e-6,max(w),160);

fig=figure('Name','Identificacion de friccion viscosa y Coulomb');
plot(w,torque,'o','LineWidth',1.7,'MarkerSize',7);hold on;
plot(neg,p.b*neg-p.tc,'--','LineWidth',1.8);
plot(pos,p.b*pos+p.tc,'--','LineWidth',1.8);
grid on;
xlabel('Velocidad estacionaria [rad/s]');
ylabel('Par equivalente eta*N*K*i [N m]');
title(sprintf('b = %.6g N m s/rad, tau_c = %.6g N m',p.b,p.tc), ...
    'Interpreter','none');
legend('Corridas medidas','Ajuste, velocidad negativa', ...
       'Ajuste, velocidad positiva','Location','best');
saveas(fig,fullfile(dir_out,'regresion_friccion_G18.png'));
end

function adquirir_corridas_G18()
% Se puede ejecutar repetidamente: NO sobreescribe datos del banco.
raiz=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(raiz,'banco_G18.p')), ...
    'Coloque banco_G18.p en esta misma carpeta antes de adquirir.');
addpath(raiz);
dir_datos=fullfile(raiz,'..','datos','identificación');
if ~exist(dir_datos,'dir'),mkdir(dir_datos);end

plan={};
for A=[2,3]
    for repeticion=1:3
        plan{end+1}=struct('tipo','rotor_bloqueado','A',A,'T',2.0); %#ok<AGROW>
    end
end
for A=[-2.5,-1.5,1.0,1.5,2.5]
    for repeticion=1:3
        plan{end+1}=struct('tipo','sin_carga','A',A,'T',1.5); %#ok<AGROW>
    end
end
for A=[1.0,1.5,2.5]
    for repeticion=1:3
        plan{end+1}=struct('tipo','escalon','A',A,'T',3.0); %#ok<AGROW>
    end
end

fprintf('Plan de identificacion: %d corridas.\n',numel(plan));
for k=1:numel(plan)
    e=plan{k};
    if e.A<0,signo='menos';else,signo='mas';end
    amplitud=strrep(sprintf('%.1f',abs(e.A)),'.','p');
    indice=sum(cellfun(@(q)strcmp(q.tipo,e.tipo) && q.A==e.A,plan(1:k)));
    nombre=sprintf('ident_%s_%s%sV_r%02d.mat', ...
        e.tipo,signo,amplitud,indice);
    ruta=fullfile(dir_datos,nombre);
    if isfile(ruta)
        fprintf('%2d/%2d: ya existe, se conserva %s\n',k,numel(plan),nombre);
        continue
    end
    fprintf('%2d/%2d: %s, A=%+.1f V, T=%.1f s ... ', ...
        k,numel(plan),e.tipo,e.A,e.T);
    datos=banco_G18(e);
    assert(isfield(datos,'id') && isfield(datos,'firma'), ...
        'La corrida no contiene los identificadores del banco.');
    assert(all(isfinite(datos.i(:))) && all(isfinite(datos.theta(:))), ...
        'Mediciones no finitas: se detiene la adquisicion.');
    if strcmp(e.tipo,'escalon') && max(abs(datos.theta(:)))>=pi/2
        warning('Se observaron angulos >=90 grados: revisar esta condicion.');
    end
    save(ruta,'datos');
    fprintf('ID=%d firma=%s\n',datos.id,char(datos.firma));
end
fprintf('Adquisicion finalizada. Reserve OTROS ensayos para validacion.\n');
end

function [theta_calc,i_calc]=modelo_G18(p,ensayo,indices)
% Modelo fisico x=[theta,omega,i]'; salida del reductor, retardo 12 ms.
if nargin<3 || isempty(indices)
    indices=1:numel(ensayo.t);
end
t=double(ensayo.t(indices));t=t(:);
theta_calc=zeros(size(t));i_calc=zeros(size(t));
t0=0.5+0.012;
A=double(ensayo.exp.A);
assert(abs(A)<=12 && all(diff(t)>0),'Entrada o tiempos invalidos.');
act=t>t0;
if ~any(act),return;end

tipo=char(ensayo.exp.tipo);
L=0.002;N=20;eta=0.85;mb=0.1;l=0.25;g=9.81;
omega_s=0.01;
if strcmp(tipo,'rotor_bloqueado')
    i_calc(act)=A/p.R*(1-exp(-p.R*(t(act)-t0)/L));
    return
elseif strcmp(tipo,'sin_carga')
    J=p.J0;Gamma=0;
elseif strcmp(tipo,'escalon')
    J=p.J0+(mb/3+p.mp)*l^2;
    Gamma=(mb/2+p.mp)*g*l;
else
    error('Solo se admiten rotor_bloqueado, sin_carga y escalon.');
end
assert(J>0 && p.R>0,'Parametros fisicos invalidos.');

ecuaciones=@(~,x)[x(2);
    (eta*N*p.K*x(3)-p.b*x(2)- ...
     p.tc*tanh(x(2)/omega_s)-Gamma*sin(x(1)))/J;
    (A-p.R*x(3)-N*p.K*x(2))/L];
opciones=odeset('RelTol',2e-7,'AbsTol',1e-9);
[~,x]=ode15s(ecuaciones,[t0;t(act)],[0;0;0],opciones);
theta_calc(act)=x(2:end,1);
i_calc(act)=x(2:end,3);
end
