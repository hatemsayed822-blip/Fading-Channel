function [h, fm] = rayleigh_sos(fc, v_kmh, fs, T, N)
% fc: carrier (Hz), v_kmh: speed, fs: sampling rate (Hz)
% T: duration (s), N: number of paths (>=32)
c  = 3e8;
v  = v_kmh/3.6;
fm = v*fc/c;                       % max Doppler
t  = (0:round(T*fs)-1).'/fs;       % column time vector, exactly round(T*fs) samples

alpha = 2*pi*rand(N,1);            % random arrival angles
phi   = 2*pi*rand(N,1);            % random phases
fn    = fm*cos(alpha);             % Doppler of each path

h = (exp(1j*(2*pi*t*fn.' + phi.')) * ones(N,1)) / sqrt(N);
end