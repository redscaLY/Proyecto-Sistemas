clear;
close all;

exp = struct('tipo','rotor_bloqueado', 'A',2, 'T',1.5);

datos = banco_G18(exp);

save('datos/exp_2.mat','datos');

figure;
subplot(2,1,1); plot(datos.t, datos.u, 'LineWidth',3); ylabel('u [V]');
grid on;
subplot(2,1,2); plot(datos.t, datos.i, 'LineWidth',3); ylabel('i [A]'); xlabel('t [s]');
grid on;

%%%%%%

S = load('datos\exp_2.mat');
d = S.datos;

idx = d.t >= 1 & d.t <= 1.5;

i_ss = mean(d.i(idx));
R_est = 2 / i_ss;

fprintf('Corriente estacionaria: %.4f A\n',i_ss);
fprintf('Resistencia estimada: %.4f Ohm\n',R_est);