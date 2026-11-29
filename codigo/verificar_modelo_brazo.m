function verificar_modelo_brazo()
% VERIFICAR_MODELO_BRAZO  Compara modelo_brazo.slx con una integracion directa (ode15s).
% Sirve para comprobar que el diagrama de Simulink implementa las mismas ecuaciones.

P = parametros_brazo();
T = 5;
t = (0:1e-3:T)';
u = 2*(t >= 0.5);                         % escalon de 2 V a partir de 0.5 s
assignin('base','P',P);  assignin('base','u_in',[t u]);

% --- Simulink ---
if ~bdIsLoaded('modelo_brazo'), load_system('modelo_brazo'); end
out = sim('modelo_brazo','StopTime',num2str(T));
ths = out.theta_sim;

% --- Referencia: ecuaciones escritas a mano (el retardo se aplica a la entrada conocida) ---
sat = @(v) min(max(v,-12),12);
uef = @(tt) sat(interp1(t,u,tt-P.tau,'linear',0));
f = @(tt,x) [ x(2);
   (P.eta*P.N*P.K*x(3) - P.b*x(2) - P.tau_c*tanh(x(2)/P.ws) - P.tau_m*sin(x(1)))/P.J;
   (uef(tt) - P.R*x(3) - P.K*P.N*x(2))/P.L ];
opt = odeset('RelTol',1e-6,'AbsTol',1e-9,'MaxStep',1e-3);
[tr,xr] = ode15s(f,[0 T],P.x0,opt);

thr = interp1(tr,xr(:,1),ths.Time);
err = max(abs(thr - ths.Data))*180/pi;
fit = 100*(1 - norm(ths.Data-thr)/norm(ths.Data-mean(ths.Data)));
fprintf('Error maximo Simulink vs ode15s: %.4g deg   (ajuste %.2f %%)\n', err, fit);

figure; plot(ths.Time, ths.Data*180/pi, tr, xr(:,1)*180/pi, '--');
xlabel('t [s]'); ylabel('\theta [deg]'); legend('Simulink','ode15s directo'); grid on;
end
