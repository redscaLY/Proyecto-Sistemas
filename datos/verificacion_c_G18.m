function verificacion_c_G18()
% Verifica el modelo principal (inciso b), con entrada interpolada linealmente.
root=fileparts(mfilename('fullpath')); addpath(root);
if ~bdIsLoaded('modelo_brazo'), load_system(fullfile(root,'modelo_brazo.slx')); end
set_param('modelo_brazo','SolverType','Variable-step','Solver','ode15s', ...
 'RelTol','1e-6','AbsTol','1e-9','MaxStep','1e-3');
verificar_modelo_brazo();
set(gcf,'Color','w');
out=fullfile(root,'..','resultados'); if ~exist(out,'dir'), mkdir(out); end
exportgraphics(gcf,fullfile(out,'verificacion_simulink_G18.pdf'),'ContentType','vector');
end
