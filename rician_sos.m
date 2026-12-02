function [h, fm] = rician_sos(fc, v_kmh, fs, T, N, K_dB)
% K_dB: Rician K-factor in dB (use -Inf for pure Rayleigh)
K = 10^(K_dB/10);
[hr, fm] = rayleigh_sos(fc, v_kmh, fs, T, N);

t     = (0:round(T*fs)-1).'/fs;
f_los = fm*cos(2*pi*rand);                 % Doppler of the LOS path
los   = exp(1j*(2*pi*f_los*t + 2*pi*rand));

h = sqrt(K/(K+1))*los + sqrt(1/(K+1))*hr;  % total power = 1
end