clear;
close all;

exp = struct('tipo','escalon', 'A',2, 'T',2);

datos = banco_G18(exp);

save('datos/exp_4.mat','datos');

figure;
subplot(2,1,1); plot(datos.t, datos.theta*180/pi, 'LineWidth',3); ylabel('\theta [deg]');
subplot(2,1,2); plot(datos.t, datos.i, 'LineWidth',3); ylabel('i [A]'); xlabel('t [s]');
grid on;

%%%%%

S = load('datos\exp_4.mat');
d = S.datos;

idx = d.t >= 1.6 & d.t <= 2;

i_ss = mean(d.i(idx));

fprintf('Corriente estacionaria: %.4f A\n',i_ss);