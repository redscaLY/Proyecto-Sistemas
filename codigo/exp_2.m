clear;
close all;

exp = struct('tipo','sin_carga', 'A',2, 'T',1.5);

datos = banco_G18(exp);

save('datos/exp_2.mat','datos');

figure;
subplot(2,1,1); plot(datos.t, datos.theta*180/pi, 'LineWidth',3); ylabel('\theta [deg]');
grid on;
subplot(2,1,2); plot(datos.t, datos.i, 'LineWidth',3); ylabel('i [A]'); xlabel('t [s]');
grid on;

%%%%%

S = load('datos\exp_2.mat');
d = S.datos;

idx = d.t >= 1 & d.t <= 1.5;

i_ss = mean(d.i(idx));

fprintf('Corriente estacionaria: %.4f A\n',i_ss);