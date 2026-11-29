function res = analisis_estabilidad()
% ANALISIS_ESTABILIDAD  Entrega final, inciso a): estabilidad en lazo cerrado de C1-C4.
%   - Modelo lineal en theta0 + retardo por Pade de 1er orden (Anexo A.3-A.4).
%   - Ecuacion caracteristica 1 + Gd (Ce + Cy) = 0 como polinomio en s.
%   - Arreglo de Routh-Hurwitz y conclusion de estabilidad para cada controlador.
%   - Rango de Kp de C1 con y sin retardo, y margen del valor dado (Kp = 30).
% Requiere: parametros_brazo.m y controladores_dados.m. No usa toolboxes (la parte
% simbolica del arreglo de C1 se ejecuta solo si hay Symbolic Math Toolbox).

P  = parametros_brazo();
Cd = controladores_dados();
Nf = 100;                                         % polo del filtro derivativo [rad/s]

%% ---------- Modelo lineal G(s) en theta0 ----------
A  = [ 0, 1, 0;
      -P.tau_m*cos(P.theta0)/P.J, -P.b/P.J, P.eta*P.N*P.K/P.J;
       0, -P.K*P.N/P.L, -P.R/P.L ];
B  = [0; 0; 1/P.L];   Cm = [1 0 0];
dg = poly(A);                                     % denominador monico de G(s)
ng = Cm*A^2*B;                                    % numerador (grado relativo 3: C*B = C*A*B = 0)
fprintf('G(s) = %.6g / [s^3 + %.6g s^2 + %.6g s + %.6g]   (theta0 = %.1f deg)\n', ...
        ng, dg(2), dg(3), dg(4), P.theta0*180/pi);
fprintf('Polos de G: %s\n\n', mat2str(eig(A).', 6));

% Retardo por Pade de primer orden: (1 - tau s/2)/(1 + tau s/2)
Np = [-P.tau/2, 1];   Dp = [P.tau/2, 1];

%% ---------- Routh-Hurwitz de C1-C4 ----------
res.C = struct();
for k = 1:numel(Cd)
    [Ne, ~, Nc, Dc, extra] = estructura_controlador(Cd(k).Kp, Cd(k).Ki, Cd(k).Kd, Nf);
    % 1 + Gd (Ce+Cy) = 0  ->  dg*Dp*Dc + ng*Np*Nc = 0
    p = padd(conv(conv(dg, Dp), Dc), ng*conv(Np, Nc));
    % Lazo cerrado referencia -> theta:  T = ng*Np*Ne*extra / p
    numT = ng*conv(conv(Np, Ne), extra);

    [R, cambios, info] = routh(p);
    polos   = roots(p);
    n_rhp   = sum(real(polos) > 1e-9);
    zeta    = min(-real(polos)./abs(polos));
    estable = (cambios == 0) && ~info.marginal;

    fprintf('=== %s  (Kp=%g, Ki=%g, Kd=%g) ===\n', Cd(k).nombre, Cd(k).Kp, Cd(k).Ki, Cd(k).Kd);
    fprintf('Polinomio caracteristico (orden %d), coeficientes de s^%d a s^0:\n  %s\n', ...
            numel(p)-1, numel(p)-1, sprintf('%.6g  ', p));
    fprintf('Numerador de T(s) = Theta/R:\n  %s\n', sprintf('%.6g  ', numT));
    imprimir_routh(R);
    fprintf('Cambios de signo en la 1a columna: %d', cambios);
    if info.marginal, fprintf('  (fila de ceros: raices sobre el eje imaginario o simetricas)'); end
    fprintf('\n');
    if estable, concl = 'ESTABLE'; else, concl = 'INESTABLE / marginal'; end
    fprintf('Conclusion (Routh): %s | polos con Re>0 por roots(): %d | zeta_min = %.4f\n\n', ...
            concl, n_rhp, zeta);

    res.C(k).nombre = Cd(k).nombre;   res.C(k).p = p;      res.C(k).numT = numT;
    res.C(k).routh  = R;              res.C(k).cambios = cambios;
    res.C(k).estable = estable;       res.C(k).polos = polos;   res.C(k).zeta_min = zeta;
end

%% ---------- Rango de Kp de C1 (solo accion proporcional) ----------
% Ecuacion caracteristica: D(s) + Kp*N(s) = 0
[int_sin, crit_sin] = rango_kp(dg, ng);                         % sin retardo
[int_pad, crit_pad] = rango_kp(conv(dg, Dp), ng*Np);            % con retardo (Pade)

% Forma cerrada sin retardo (Routh de orden 3): -a0/ng < Kp < (a2*a1 - a0)/ng
Kmin_cf = -dg(4)/ng;   Kmax_cf = (dg(2)*dg(3) - dg(4))/ng;
Kp1 = Cd(1).Kp;

fprintf('=== Rango de Kp de C1 ===\n');
fprintf('Sin retardo : '); imprimir_intervalos(int_sin);
fprintf('   (forma cerrada: %.4f < Kp < %.4f)\n', Kmin_cf, Kmax_cf);
fprintf('Con retardo (Pade, tau = %.1f ms): ', P.tau*1e3); imprimir_intervalos(int_pad);
Kmax_sin = max(int_sin(:,2));   Kmax_pad = max(int_pad(:,2));
fprintf('Kp dado = %g\n', Kp1);
fprintf('  Margen de ganancia sin retardo : Kmax/Kp = %.3f (%.2f dB)\n', Kmax_sin/Kp1, 20*log10(Kmax_sin/Kp1));
fprintf('  Margen de ganancia con retardo : Kmax/Kp = %.3f (%.2f dB)\n', Kmax_pad/Kp1, 20*log10(Kmax_pad/Kp1));
fprintf('  El retardo reduce el Kp maximo en un %.1f %%.\n\n', 100*(1 - Kmax_pad/Kmax_sin));
res.kp.sin_retardo = int_sin;   res.kp.con_retardo = int_pad;
res.kp.criticos_sin = crit_sin; res.kp.criticos_pade = crit_pad;
res.kp.margen_sin = Kmax_sin/Kp1;   res.kp.margen_pade = Kmax_pad/Kp1;

%% ---------- (Opcional) Arreglo de Routh de C1 con Kp simbolico ----------
if license('test', 'symbolic_toolbox')
    try
        syms Kp real
        pc = sym(conv(dg, Dp), 'd') + Kp*sym([0 0 0 ng*Np], 'd');
        Rs = routh_simbolico(pc);
        fprintf('Primera columna del arreglo de Routh de C1 (con retardo, Kp simbolico):\n');
        for i = 1:size(Rs,1)
            fprintf('  s^%d : %s\n', size(Rs,1)-i, char(vpa(Rs(i,1), 5)));
        end
        res.routh_simbolico = Rs;
    catch err
        fprintf('(Routh simbolico omitido: %s)\n', err.message);
    end
end
end

% =====================================================================
function [Ne, De, Nc, Dc, extra] = estructura_controlador(Kp, Ki, Kd, Nf)
% Ce = Ne/De = Kp + Ki/s ;  Cy = Kd*Nf*s/(s+Nf)
% Ce + Cy = Nc/Dc  (denominador comun).  'extra' = Dc/De (= s+Nf si hay derivada).
if Ki ~= 0, De = [1 0];  Ne = [Kp Ki]; else, De = 1;  Ne = Kp; end
if Kd ~= 0
    Dc    = conv(De, [1 Nf]);
    Nc    = padd(conv(Ne, [1 Nf]), conv([Kd*Nf 0], De));
    extra = [1 Nf];
else
    Dc = De;  Nc = Ne;  extra = 1;
end
end

function c = padd(a, b)
% Suma de polinomios (coeficientes en potencias descendentes) de distinto grado.
n = max(numel(a), numel(b));
c = [zeros(1, n-numel(a)), a] + [zeros(1, n-numel(b)), b];
end

% =====================================================================
function [R, cambios, info] = routh(p)
% Arreglo de Routh numerico con los dos casos especiales:
%  - cero en la 1a columna  -> se reemplaza por un epsilon pequeno;
%  - fila completa de ceros -> se usa la derivada del polinomio auxiliar.
p = p(:).';   p = p(find(p ~= 0, 1):end);
if p(1) < 0, p = -p; end
n = numel(p) - 1;   m = ceil((n+1)/2);
R = zeros(n+1, m);
a = p(1:2:end);   b = p(2:2:end);
R(1, 1:numel(a)) = a;   R(2, 1:numel(b)) = b;
info.marginal = false;
for i = 3:n+1
    if all(abs(R(i-1,:)) <= 1e-9*max(abs(R(i-2,:))))        % fila de ceros
        info.marginal = true;
        pw = (n-i+3) - 2*(0:m-1);                            % potencias de la fila i-2
        R(i-1,:) = R(i-2,:).*pw.*(pw > 0);                   % derivada del auxiliar
    elseif abs(R(i-1,1)) <= 1e-9*max(abs(R(i-1,:)))          % cero en la 1a columna
        R(i-1,1) = 1e-6*max(abs(R(i-1,:)));
    end
    for j = 1:m-1
        R(i,j) = (R(i-1,1)*R(i-2,j+1) - R(i-2,1)*R(i-1,j+1))/R(i-1,1);
    end
end
s = sign(R(:,1));
cambios = sum(s(1:end-1).*s(2:end) < 0);
end

function R = routh_simbolico(pc)
% Arreglo de Routh simbolico (sin casos especiales: valido para Kp generico).
n = numel(pc) - 1;   m = ceil((n+1)/2);
R = sym(zeros(n+1, m));
a = pc(1:2:end);   b = pc(2:2:end);
R(1, 1:numel(a)) = a;   R(2, 1:numel(b)) = b;
for i = 3:n+1
    for j = 1:m-1
        R(i,j) = simplify((R(i-1,1)*R(i-2,j+1) - R(i-2,1)*R(i-1,j+1))/R(i-1,1));
    end
end
end

function imprimir_routh(R)
n = size(R,1) - 1;
fprintf('Arreglo de Routh:\n');
for i = 1:size(R,1)
    fprintf('  s^%d |', n-i+1);  fprintf(' %14.6g', R(i,:));  fprintf('\n');
end
end

% =====================================================================
function [ints, Kc] = rango_kp(D, N)
% Intervalos de Kp (real) con estabilidad para p(s) = D(s) + Kp*N(s).
% Los cambios de estabilidad ocurren solo donde hay una raiz en s = j*w (incluye w = 0):
%   D(jw) + K N(jw) = 0  ->  K = -D(jw)/N(jw) real  <=>  Im[ D(jw) N(-jw) ] = 0.
Nm = N .* (-1).^((numel(N)-1):-1:0);                  % coeficientes de N(-s)
Q  = conv(D, Nm);                                     % Q(s) = D(s) N(-s)
d  = numel(Q) - 1;
pw = zeros(1, d+1);                                   % Im Q(jw) como polinomio en w
for k = 1:2:d
    pw(d-k+1) = Q(d-k+1)*(-1)^((k-1)/2);
end
w  = roots(pw(find(pw ~= 0, 1):end));
w  = [0; w(abs(imag(w)) <= 1e-6*max(1,abs(w)) & real(w) >= 0)];
Kc = zeros(size(w));
for i = 1:numel(w)
    s = 1j*w(i);
    Kc(i) = -real(polyval(Q, s))/abs(polyval(N, s))^2;
end
Kc = unique(round(real(Kc), 8));                      % criticos ordenados
pts = [Kc(1)-1; (Kc(1:end-1) + Kc(2:end))/2; Kc(end) + max(1, abs(Kc(end)))];
est = false(size(pts));
for i = 1:numel(pts)
    [~, cam, info] = routh(padd(D, pts(i)*N));
    est(i) = (cam == 0) && ~info.marginal;
end
lim = [-Inf; Kc; Inf];                                % interval i = (lim(i), lim(i+1))
ints = zeros(0, 2);
for i = 1:numel(est)
    if est(i)
        if ~isempty(ints) && ints(end,2) == lim(i), ints(end,2) = lim(i+1);
        else, ints(end+1,:) = [lim(i), lim(i+1)]; end %#ok<AGROW>
    end
end
end

function imprimir_intervalos(ints)
if isempty(ints), fprintf('sin intervalo estable\n'); return; end
for i = 1:size(ints,1)
    fprintf('%.4f < Kp < %.4f%s', ints(i,1), ints(i,2), repmat('; ', 1, i < size(ints,1)));
end
fprintf('\n');
end
