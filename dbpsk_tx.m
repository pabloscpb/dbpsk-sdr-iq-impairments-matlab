% Transmisor BPSK - Ejercicio SDR
clear all; close all; clc;

% Parametros
Db = 1187.5;          % Tasa de simbolo
fe = 570*10^3;        % Frecuencia de muestreo
fp = 57*10^3;         % Portadora
Te = 1/fe;            
MuestrasPorSimbolo = round(fe/Db); 

% Carga de datos
try
    load 'dataBITS.mat'
    bits_c = reshape(data_bits', 1, []); 
catch
    % Si falla, generamos aleatorios
    bits_c = randi([0 1], 1, 104*10); 
end

% Codificacion diferencial
len_c = length(bits_c);
bits_cd = zeros(1, len_c);
bits_cd(1) = bits_c(1);
for i = 2:len_c
    bits_cd(i) = xor(bits_cd(i-1), bits_c(i));
end

% Mapeo de simbolos (+1, -1)
simbolos = 2*bits_cd - 1; 

% Generacion de pulsos cuadrados (banda base)
x_baseband = rectpulse(simbolos, MuestrasPorSimbolo);

% Modulacion paso banda
t = (0:length(x_baseband)-1) * Te;
portadora_I = cos(2*pi*fp*t);
x_tx = x_baseband .* portadora_I; 

% Guardar variables para el receptor
save('datos_tx.mat', 'x_tx', 'bits_c', 't', 'fe', 'fp', 'MuestrasPorSimbolo', 'simbolos');

disp('Transmision lista.');