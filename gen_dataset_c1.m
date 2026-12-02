clear; clc; close all
root    = fileparts(fileparts(mfilename('fullpath')));
datadir = fullfile(root, 'ai_extension');
rng(3);

fc = 3.5e9; v = 60; N = 64;
fm = v/3.6*fc/3e8;
fs = 5*fm;                          % sample spacing = 1/(5 fm)
Wmax = 1000;  nPer = 2000;          % windows per class
nWin = 2*nPer;
T = Wmax/fs;

isLOS = [false(nPer,1); true(nPer,1)];
K_dB  = [nan(nPer,1); 15*rand(nPer,1)];      % LOS: K ~ U[0,15] dB
R     = zeros(nWin, Wmax, 'single');

tic
for i = 1:nWin
    if isLOS(i)
        h = rician_sos(fc, v, fs, T, N, K_dB(i));
    else
        h = rayleigh_sos(fc, v, fs, T, N);
    end
    R(i,:) = single(abs(h));
end
toc

p = randperm(nWin);                 % shuffle
R = R(p,:);  isLOS = isLOS(p);  K_dB = K_dB(p);

save(fullfile(datadir, 'dataset_c1.mat'), 'R', 'isLOS', 'K_dB', 'fs', 'fm', 'Wmax', '-v7.3');
fprintf('Dataset: %d windows x %d samples, fm = %.1f Hz, fs = %.1f Hz\n', nWin, Wmax, fm, fs);