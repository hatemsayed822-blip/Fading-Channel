clear; clc; close all
fc = 3.5e9; v = 60; N = 64;
fm = v/3.6*fc/3e8;
fs = 20*fm;  T = 20;                       % sampling >> fm

h = rayleigh_sos(fc, v, fs, T, N);
r = abs(h);

disp(['fm = ' num2str(fm) ' Hz'])
disp(['Mean power = ' num2str(mean(abs(h).^2))])   % should be ~1

figure; plot((0:length(h)-1)/fs, 20*log10(r));
xlabel('Time (s)'); ylabel('Envelope (dB)'); grid on
title('Rayleigh envelope, 60 km/h')