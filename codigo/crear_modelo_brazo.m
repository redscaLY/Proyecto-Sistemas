function crear_modelo_brazo(solver, paso)
% CREAR_MODELO_BRAZO  Construye modelo_brazo.slx (modelo no lineal del brazo).
%
%   crear_modelo_brazo                 % ode15s, paso variable
%   crear_modelo_brazo('ode45')        % otro solver de paso variable
%   crear_modelo_brazo('ode4', 1e-4)   % RK4 de paso fijo h = 0.1 ms
%
% Requiere en el workspace base (antes de simular):
%   P     = parametros_brazo(grupo, mp)   (struct con R,L,K,N,eta,J,b,tau_c,tau_m,ws,tau,x0,u0)
%   u_in  = [t u]                         (voltaje comandado, para From Workspace)
% Salidas (To Workspace, timeseries): theta_sim, omega_sim, i_sim, uef_sim.

if nargin < 1, solver = 'ode15s'; end
mdl = 'modelo_brazo';
if bdIsLoaded(mdl), close_system(mdl, 0); end
new_system(mdl); open_system(mdl);

% ---------------- Entrada, retardo del bus y saturacion del driver ----------------
add(mdl,'u_in',   'Sources/From Workspace',          [30 95 100 125], ...
    'VariableName','u_in','Interpolate','on','OutputAfterFinalValue','Holding final value');
add(mdl,'Retardo','Continuous/Transport Delay',      [140 95 210 125], ...
    'DelayTime','P.tau','InitialOutput','P.u0','BufferSize','4096');
add(mdl,'Driver', 'Discontinuities/Saturation',      [250 95 310 125], ...
    'UpperLimit','12','LowerLimit','-12');

% ---------------- Circuito de armadura:  L di/dt = u_ef - R i - K N w ----------------
add(mdl,'Sum_V',  'Math Operations/Sum',             [360 95 390 125], 'IconShape','round','Inputs','+--');
add(mdl,'invL',   'Math Operations/Gain',            [430 95 480 125], 'Gain','1/P.L');
add(mdl,'Int_i',  'Continuous/Integrator',           [520 95 560 125], 'InitialCondition','P.x0(3)');
add(mdl,'R_gain', 'Math Operations/Gain',            [420 190 470 220], 'Gain','P.R',      'Orientation','left');
add(mdl,'KN_gain','Math Operations/Gain',            [300 250 360 280], 'Gain','P.K*P.N',  'Orientation','left');

% ---------------- Mecanica:  J dw/dt = eta N K i - b w - tau_c tanh(w/ws) - tau_m sin(th) ----------------
add(mdl,'eta_N_K','Math Operations/Gain',            [610 95 670 125], 'Gain','P.eta*P.N*P.K');
add(mdl,'Sum_T',  'Math Operations/Sum',             [720 90 750 135], 'IconShape','round','Inputs','+---');
add(mdl,'invJ',   'Math Operations/Gain',            [790 95 840 125], 'Gain','1/P.J');
add(mdl,'Int_w',  'Continuous/Integrator',           [880 95 920 125], 'InitialCondition','P.x0(2)');
add(mdl,'Int_th', 'Continuous/Integrator',           [980 95 1020 125],'InitialCondition','P.x0(1)');

% Fricción viscosa
add(mdl,'b_gain', 'Math Operations/Gain',            [760 190 810 220], 'Gain','P.b',      'Orientation','left');
% Friccion de Coulomb suavizada
add(mdl,'ws_inv', 'Math Operations/Gain',            [800 250 850 280], 'Gain','1/P.ws',   'Orientation','left');
add(mdl,'tanh_c', 'Math Operations/Trigonometric Function', [720 250 770 280], 'Operator','tanh', 'Orientation','left');
add(mdl,'tau_c',  'Math Operations/Gain',            [640 250 690 280], 'Gain','P.tau_c',  'Orientation','left');
% Gravedad
add(mdl,'sin_th', 'Math Operations/Trigonometric Function', [900 330 950 360], 'Operator','sin', 'Orientation','left');
add(mdl,'tau_m',  'Math Operations/Gain',            [800 330 850 360], 'Gain','P.tau_m',  'Orientation','left');

% ---------------- Salidas ----------------
add(mdl,'theta_sim','Sinks/To Workspace', [1090 60 1160 80],  'VariableName','theta_sim','SaveFormat','Timeseries');
add(mdl,'omega_sim','Sinks/To Workspace', [1000 150 1070 170],'VariableName','omega_sim','SaveFormat','Timeseries');
add(mdl,'i_sim',    'Sinks/To Workspace', [600 40 670 60],    'VariableName','i_sim',    'SaveFormat','Timeseries');
add(mdl,'uef_sim',  'Sinks/To Workspace', [340 40 410 60],    'VariableName','uef_sim',  'SaveFormat','Timeseries');

% ---------------- Conexiones ----------------
c = @(a,b) add_line(mdl, a, b, 'autorouting','on');
c('u_in/1','Retardo/1');   c('Retardo/1','Driver/1');   c('Driver/1','Sum_V/1');
c('Driver/1','uef_sim/1');
c('Sum_V/1','invL/1');     c('invL/1','Int_i/1');
c('Int_i/1','R_gain/1');   c('R_gain/1','Sum_V/2');
c('Int_i/1','eta_N_K/1');  c('Int_i/1','i_sim/1');
c('eta_N_K/1','Sum_T/1');
c('Sum_T/1','invJ/1');     c('invJ/1','Int_w/1');
c('Int_w/1','Int_th/1');
c('Int_w/1','KN_gain/1');  c('KN_gain/1','Sum_V/3');
c('Int_w/1','b_gain/1');   c('b_gain/1','Sum_T/2');
c('Int_w/1','ws_inv/1');   c('ws_inv/1','tanh_c/1'); c('tanh_c/1','tau_c/1'); c('tau_c/1','Sum_T/3');
c('Int_w/1','omega_sim/1');
c('Int_th/1','sin_th/1');  c('sin_th/1','tau_m/1');  c('tau_m/1','Sum_T/4');
c('Int_th/1','theta_sim/1');

% ---------------- Configuracion del solver ----------------
if nargin >= 2
    set_param(mdl,'SolverType','Fixed-step','Solver',solver,'FixedStep',num2str(paso));
else
    set_param(mdl,'SolverType','Variable-step','Solver',solver, ...
              'RelTol','1e-6','AbsTol','1e-9','MaxStep','1e-3');
end
set_param(mdl,'StopTime','10');
save_system(mdl);
fprintf('Modelo %s.slx creado (solver %s).\n', mdl, solver);
end

function add(mdl, name, tipo, pos, varargin)
    add_block(['simulink/' tipo], [mdl '/' name], 'Position', pos, varargin{:});
end
