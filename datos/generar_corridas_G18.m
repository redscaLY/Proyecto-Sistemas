raiz = fileparts(mfilename('fullpath'));
carpeta = fullfile(raiz,'..','datos','identificación');
if ~isfolder(carpeta), mkdir(carpeta); end

% variar magnitud y signo de velocidad para separar b y tc.
plan = {};
for A = [2,3]
    for rep = 1:3
        plan{end+1} = struct('tipo','rotor_bloqueado','A',A,'T',2.0);
    end
end
for A = [-2.5,-1.5,1.0,1.5,2.5]
    for rep = 1:3
        plan{end+1} = struct('tipo','sin_carga','A',A,'T',1.5);
    end
end
for A = [1.0,1.5,2.5]
    for rep = 1:3
        plan{end+1} = struct('tipo','escalon','A',A,'T',3.0);
    end
end

total = numel(plan);
assert(total == 30, 'El plan no contiene exactamente 30 corridas.');
ids = zeros(total,1);
firmas = cell(total,1);
filas = cell(total,1);

fprintf('Hito 2(a), Grupo 18: %d corridas.\n',total);
for k = 1:total
    e = plan{k};
    if e.A < 0, signo = 'menos'; else, signo = 'mas'; end
    magnitud = strrep(sprintf('%.1f',abs(e.A)),'.','p');
    repeticion = sum(cellfun(@(q)strcmp(q.tipo,e.tipo) && q.A==e.A,plan(1:k)));

    nombre = sprintf('ident_%s_%s%sV_r%02d.mat', ...
        e.tipo,signo,magnitud,repeticion);
    ruta = fullfile(carpeta,nombre);

    if isfile(ruta)
        s = load(ruta,'datos');
        assert(isfield(s,'datos'), 'Archivo sin estructura datos: %s',ruta);
        datos = s.datos;
        origen = 'ya existente';
    else
        assert(isfile(fullfile(raiz,'banco_G18.p')), ...
            'Falta banco_G18.p junto a generar_corridas_G18.m.');
        addpath(raiz);
        datos = banco_G18(e);
        origen = 'nueva';
    end

    % Validacion de datos antes de guardar o agregar al registro.
    assert(isfield(datos,'id') && isfield(datos,'firma') && ...
        isfield(datos,'exp') && isfield(datos,'grupo'), ...
        'Metadatos incompletos en %s.',nombre);
    assert(datos.grupo == 18, 'Corrida de otro grupo: %s.',nombre);
    assert(strcmp(char(datos.exp.tipo),e.tipo) && ...
        abs(double(datos.exp.A)-e.A)<1e-12 && ...
        abs(double(datos.exp.T)-e.T)<1e-12, ...
        'La corrida %s no coincide con el experimento planeado.',nombre);
    assert(all(isfinite(datos.i(:))) && all(isfinite(datos.theta(:))), ...
        'Mediciones invalidas en %s.',nombre);

    if ~isfile(ruta)
        save(ruta,'datos');
    end
    if strcmp(e.tipo,'escalon') && max(abs(datos.theta(:)))>=pi/2
        warning('%s alcanza 90 grados o mas: revisar el ensayo.',nombre);
    end

    ids(k) = double(datos.id);
    firmas{k} = char(datos.firma);
    filas{k} = sprintf('%02d\t%s\t%s\t%+.1f\t%.1f\t%d\t%d\t%s', ...
        k,nombre,e.tipo,e.A,e.T,repeticion,ids(k),firmas{k});

    fprintf('%2d/%2d %-17s %+4.1f V: ID=%d, firma=%s (%s)\n', ...
        k,total,e.tipo,e.A,ids(k),firmas{k},origen);
end

assert(numel(unique(ids))==total, ...
    'Hay ID repetidos: revise los archivos antes de entregar.');
assert(numel(unique(firmas))==total, ...
    'Hay firmas repetidas: revise los archivos antes de entregar.');

archivo_txt = fullfile(carpeta,'identificadores_G18.txt');
fid = fopen(archivo_txt,'w');
assert(fid>0,'No se pudo escribir identificadores_G18.txt.');
limpieza = onCleanup(@() fclose(fid)); 
fprintf(fid,'MT-7001 | Grupo 18 | Hito 2(a) | Identificadores del banco\n');
fprintf(fid,'Numero de corridas: %d\n',total);
fprintf(fid,'N\tArchivo MAT\tTipo\tA [V]\tT [s]\tRep\tID\tFirma\n');
for k = 1:total
    fprintf(fid,'%s\n',filas{k});
end

fprintf('\nSe conservaron los 30 MAT y se creo:\n%s\n',archivo_txt);
