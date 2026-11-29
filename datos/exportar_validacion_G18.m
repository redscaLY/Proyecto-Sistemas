function exportar_validacion_G18()
% Ejecutar desde codigo/. Guarda consola y figuras de la validacion existente.
root=fileparts(mfilename('fullpath')); addpath(root);
out=fullfile(root,'..','resultados','validacion'); if ~exist(out,'dir'), mkdir(out); end
antes=findall(groot,'Type','figure');
diary(fullfile(out,'validacion_consola.txt')); limpieza=onCleanup(@() diary('off'));
validacion_hito2b();
figs=setdiff(findall(groot,'Type','figure'),antes);
for k=1:numel(figs)
 set(figs(k),'Color','w');
 nombre=regexprep(get(figs(k),'Name'),'[^a-zA-Z0-9_-]','_');
 if isempty(nombre), nombre='figura'; end
 exportgraphics(figs(k),fullfile(out,sprintf('%02d_%s.pdf',k,nombre)),'ContentType','vector');
end
end
