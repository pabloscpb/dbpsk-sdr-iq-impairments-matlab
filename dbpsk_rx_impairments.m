% Receptor SDR con simulacion de defectos I/Q y canal
clear all; close all; clc;

try
    load('datos_tx.mat'); 
catch
    error('Ejecutar primero el transmisor');
end

% --- Parametros de simulacion ---
SNR_dB = 15;          % Relacion señal a ruido
Jitter_Fase_Max = 120; % Ruido de fase variable (grados)
Alpha = 0.4;          % Desbalance de amplitud (Ideal = 1)
Phi_Error_Deg = 40;   % Error de cuadratura (Ideal = 0)

% --- Canal ---

% Ruido AWGN
Ps = mean(x_tx.^2);
Pn = Ps / (10^(SNR_dB/10));
ruido = sqrt(Pn) * randn(size(x_tx));
x_rx_ruidosa = x_tx + ruido;

% Jitter (ruido de fase temporal)
frecuencia_jitter = 50; 
fase_variable = (Jitter_Fase_Max * pi/180) * sin(2*pi*frecuencia_jitter*t);
x_rx_final = x_rx_ruidosa; 

% --- Demodulacion IQ ---
Phase_Total = fase_variable; 

% Rama I 
LO_I = cos(2*pi*fp*t + Phase_Total);
I_mix = x_rx_final .* LO_I;

% Rama Q (Aplicacion de defectos Alpha y Phi)
Phi_Rad_Static = Phi_Error_Deg * pi/180;
LO_Q = -Alpha * sin(2*pi*fp*t + Phase_Total + Phi_Rad_Static);
Q_mix = x_rx_final .* LO_Q;

% --- Filtrado y Muestreo ---
[b, a] = butter(5, fp/(fe/2)); % Filtro paso bajo
I_filt = filter(b, a, I_mix) * 2;
Q_filt = filter(b, a, Q_mix) * 2;

% Muestreo en el centro del simbolo
idx_muestreo = round(MuestrasPorSimbolo/2) : MuestrasPorSimbolo : length(I_filt);
I_sym = I_filt(idx_muestreo);
Q_sym = Q_filt(idx_muestreo);
r_complex = I_sym + 1j*Q_sym;

% --- Recuperacion de bits ---
bits_recuperados_cd = real(r_complex) > 0;

% Decodificacion diferencial
len_out = length(bits_recuperados_cd);
bits_finales = zeros(1, len_out);
bits_finales(1) = bits_recuperados_cd(1); 

for i = 2:len_out
    bits_finales(i) = xor(bits_recuperados_cd(i), bits_recuperados_cd(i-1));
end

% Calculo de BER
n_bits_comp = min(length(bits_c), length(bits_finales));
num_errores = sum(bits_c(1:n_bits_comp) ~= bits_finales(1:n_bits_comp));
BER = num_errores / n_bits_comp;

% --- Graficas ---

% Señales temporales
figure(1);
subplot(2,1,1); plot(t(1:2000)*1000, x_tx(1:2000), 'b'); 
title('TX Limpia'); grid on;
subplot(2,1,2); plot(t(1:2000)*1000, x_rx_final(1:2000), 'r'); 
title(['RX con Ruido (SNR=' num2str(SNR_dB) 'dB)']); xlabel('ms'); grid on;

% Constelaciones
figure(2);
subplot(1,3,1); 
hold on;
% Ejes ideales (Cruz negra)
xline(0, '--k'); yline(0, '--k');
% Eje Q real distorsionado (Línea roja discontinua para mostrar el error de fase)
x_vals = -1.5:0.1:1.5;
plot(x_vals, x_vals * tan(Phi_Error_Deg*pi/180), 'r--'); 
legend('Símbolos RX', 'Ejes Ideales', 'Desviación Q');
hold off;
scatter(real(simbolos), imag(simbolos), 50, 'b', 'filled'); 
title('TX Ideal'); axis square; grid on;
subplot(1,3,2); scatter(real(r_complex)/Alpha, imag(r_complex), 10, 'g', 'filled'); 
title('Solo Ruido'); axis square; grid on;
subplot(1,3,3); scatter(I_sym, Q_sym, 10, 'r', 'filled'); 
title(['RX Real (Alpha=' num2str(Alpha) ', Phi=' num2str(Phi_Error_Deg) ')']); 
xlabel('I'); ylabel('Q'); axis square; grid on;
line([-2 2], [0 0], 'Color', 'k', 'LineStyle', '--');
line([0 0], [-2 2], 'Color', 'k', 'LineStyle', '--');

% Analisis de fase
figure(3);
subplot(2,1,1); plot(t(1:5000)*1000, fase_variable(1:5000)*180/pi, 'm'); 
title('Jitter'); grid on; ylabel('Grados');
subplot(2,1,2); histogram(angle(r_complex)*180/pi, 50); 
title('Histograma Fase');

% Diagrama de Ojo
figure(4);
ojo_len = MuestrasPorSimbolo*2;
hold on;
for k = 1:200
    inicio = (k-1)*MuestrasPorSimbolo + 1;
    fin = inicio + ojo_len - 1;
    if fin < length(I_filt), plot(I_filt(inicio:fin), 'b', 'Color', [0 0 1 0.1]); end
end
title('Diagrama de Ojo (Rama I)'); grid on; hold off;

% --- Resultados y mensaje ---
disp(['Errores: ' num2str(num_errores)]);
disp(['BER: ' num2str(BER*100) ' %']);

% Reconstruccion del mensaje
n_bits_mensaje = 104; 
if length(bits_finales) >= n_bits_mensaje
    bits_limpios = bits_finales(1:n_bits_mensaje);
    mensaje_visual = reshape(bits_limpios, [26, 4])';
    
    figure(5);
    imagesc(1 - mensaje_visual); 
    colormap(gray); axis equal; axis off;
    title(['Mensaje (BER: ' num2str(BER) ')']);
    box on; set(gca, 'XColor', 'k', 'YColor', 'k', 'LineWidth', 2);
else
    disp('No hay suficientes bits para el mensaje.');
end