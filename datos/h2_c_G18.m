function h2_c_G18()
% Inciso c: ejecutar en MATLAB. No requiere banco ni Simulink para el benchmark.
% El reposo previo al escalon es exactamente cero; se integra el tramo activo.
root=fileparts(mfilename('fullpath')); addpath(root);
out=fullfile(root,'..','resultados'); if ~exist(out,'dir'), mkdir(out); end
P=parametros_brazo(); T=5; t0=.5+P.tau; D=T-t0; U=min(12,max(-12,2));
A=[0 1 0;-P.tau_m*cos(P.theta0)/P.J -P.b/P.J P.eta*P.N*P.K/P.J;0 -P.N*P.K/P.L -P.R/P.L];
As=A; As(2,2)=As(2,2)-P.tau_c/(P.J*P.ws); poles=eig(A); ps=eig(As);
rho=max(abs(poles))/min(abs(poles)); disp(A); disp(poles); fprintf('Rigidez: %.8f; suave: %.8f\n',rho,max(abs(ps))/min(abs(ps)));
F=@(~,x) [x(2);(P.eta*P.N*P.K*x(3)-P.b*x(2)-P.tau_c*tanh(x(2)/P.ws)-P.tau_m*sin(x(1)))/P.J;(U-P.R*x(3)-P.N*P.K*x(2))/P.L];
Jac=@(~,x) [0 1 0;-P.tau_m*cos(x(1))/P.J -(P.b+P.tau_c/P.ws*(1-tanh(x(2)/P.ws)^2))/P.J P.eta*P.N*P.K/P.J;0 -P.N*P.K/P.L -P.R/P.L];
opt=odeset('RelTol',1e-7,'AbsTol',1e-9); opts=odeset(opt,'Jacobian',Jac);
ref=ode15s(F,[0 D],P.x0,odeset(opts,'RelTol',1e-12,'AbsTol',1e-14));
ref2=ode15s(F,[0 D],P.x0,odeset(opts,'RelTol',1e-11,'AbsTol',1e-13));
t=linspace(0,D,44881); y=deval(ref,t)'; y2=deval(ref2,t)';
fprintf('Convergencia referencia, max [deg,rad/s,A]: '); disp(max(abs((y-y2).*[180/pi 1 1]),[],1));
methods={@ode45,@ode15s}; names={'ode45','ode15s'}; options={opt,opts}; results=zeros(2,6); S=cell(2,1); raw=zeros(7,2);
for k=1:2
    solver=methods{k}; oo=options{k}; solver(F,[0 D],P.x0,oo); % calentamiento
    for j=1:7
        tic; sol=solver(F,[0 D],P.x0,oo); raw(j,k)=toc;
        assert(abs(sol.x(end)-D)<1e-10,'Integracion incompleta');
        n(j)=numel(sol.x)-1; %#ok<AGROW>
    end
    S{k}=sol; results(k,:)=[median(raw(:,k)),median(n),err(deval(sol,t)',y)];
end
writetable(array2table(results,'VariableNames',{'mediana_s','pasos','RMSE_theta_deg','max_theta_deg','RMSE_i_A','max_i_A'},'RowNames',names),fullfile(out,'comparacion_MATLAB.csv'),'WriteRowNames',true);
writematrix(raw,fullfile(out,'tiempos_MATLAB.csv'));
f=figure('Color','w'); tiledlayout(2,1); nexttile; hold on; plot(t+t0,y(:,1)*180/pi,'k-');
for k=1:2, plot(S{k}.x+t0,S{k}.y(1,:)*180/pi,'.','MarkerSize',4); end
xlim([0 T]); ylabel('Angulo [deg]'); grid on; legend('Referencia','ode45','ode15s'); nexttile; hold on; plot(t+t0,y(:,3),'k-');
for k=1:2, plot(S{k}.x+t0,S{k}.y(3,:),'.','MarkerSize',4); end
xlim([0 T]); ylabel('Corriente [A]'); xlabel('Tiempo [s]'); grid on; exportgraphics(f,fullfile(out,'comparacion_MATLAB.pdf'),'ContentType','vector');
% Barrido uniforme de paso nominal (ultimo paso acortado); entrada exacta en t0.
limits=[.1 .2 .02 .05]; hs=(.025:.025:3.5)*1e-3; tabledata=[]; best=nan(1,2);
for m=1:2
 for h=hs
    z=h*poles; if m==1, amp=max(abs(1+z)); else, amp=max(abs(1+z+z.^2/2+z.^3/6+z.^4/24)); end
    [tf,xf,ok]=fixed(F,h,D,P.x0,m);
    e=inf(1,4); if ok, e=err(interp1(tf,xf,t,'linear'),y); end
    pass=ok && amp<1 && all(e<=limits); if pass, best(m)=h*1e3; end
    tabledata(end+1,:)=[m,h*1e3,amp,ok,e,pass]; %#ok<AGROW>
 end
end
writetable(array2table(tabledata,'VariableNames',{'metodo_1Euler_2RK4','h_ms','radio_estabilidad','finito','RMSE_theta_deg','max_theta_deg','RMSE_i_A','max_i_A','cumple'}),fullfile(out,'barrido_MATLAB.csv'));
f=figure('Color','w'); hold on;
for m=1:2, r=tabledata(tabledata(:,1)==m,:); q=max(r(:,5:8)./limits,[],2); q(~isfinite(q))=NaN; semilogy(r(:,2),q); end
yline(1,'k--'); set(gca,'YScale','log'); ylim([.01 1e4]); xlabel('Paso [ms]'); ylabel('Max. error / umbral'); grid on; legend('Euler','RK4','Umbral'); exportgraphics(f,fullfile(out,'barrido_MATLAB.pdf'),'ContentType','vector');
% Tabla y texto para insertar automaticamente en informe; nunca inventa tiempos.
fid=fopen(fullfile(out,'comparacion_MATLAB.tex'),'w'); assert(fid>0);
fprintf(fid,'\\begin{center}\\small\\begin{tabular}{lrrr}\\toprule\nSolver & $t$ [s] & Pasos & RMSE $i$ [A] \\\\ \\midrule\n');
for k=1:2, fprintf(fid,'%s & %.4g & %d & %.3g \\\\ \n',names{k},results(k,1),results(k,2),results(k,5)); end
fprintf(fid,'\\bottomrule\\end{tabular}\\end{center}\n');
fprintf(fid,'En MATLAB (%s), con siete repeticiones y mediana, ode45 requiri\\''o %d pasos y ode15s %d. ',version('-release'),results(1,2),results(2,2));
fprintf(fid,'La raz\\''on de tiempos $t_{45}/t_{15s}$ fue %.3g. ',results(1,1)/results(2,1));
if results(2,1)<results(1,1), fprintf(fid,'Se observ\\''o menor costo de ode15s. '); else, fprintf(fid,'En esta prueba ode45 fue m\\''as r\\''apido; ode15s conserva la ventaja de estabilidad para modos r\\''igidos. '); end
fprintf(fid,'El RMSE angular fue %.3g y %.3g grados, respectivamente. El barrido MATLAB dio %.3g ms (Euler) y %.3g ms (RK4).\n',results(1,3),results(2,3),best(1),best(2)); fclose(fid);
file=fopen(fullfile(out,'entorno_MATLAB.txt'),'w'); fprintf(file,'%s\n%s\n',version,computer); fclose(file);
disp(results); fprintf('Maximos del barrido: Euler %.3f ms, RK4 %.3f ms\n',best); fprintf('Archivos: %s\n',out);
end
function e=err(x,y)
d=(x-y).*[180/pi 1 1]; e=[sqrt(mean(d(:,1).^2)) max(abs(d(:,1))) sqrt(mean(d(:,3).^2)) max(abs(d(:,3)))];
end
function [t,x,ok]=fixed(F,h,D,x0,m)
n=ceil(D/h); t=min((0:n)'*h,D); x=zeros(n+1,3); x(1,:)=x0'; ok=true;
for j=1:n
 dt=t(j+1)-t(j); a=x(j,:)'; k1=F(0,a);
 if m==1, v=a+dt*k1; else, k2=F(0,a+dt*k1/2); k3=F(0,a+dt*k2/2); k4=F(0,a+dt*k3); v=a+dt*(k1+2*k2+2*k3+k4)/6; end
 x(j+1,:)=v'; if any(~isfinite(v)) || max(abs(v))>1e6, ok=false; return; end
end
end
