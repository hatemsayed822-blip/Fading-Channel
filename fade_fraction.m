function frac = fade_fraction(chan, K_dB, L, fc, v, nblk)
% Fraction of time the L-branch combined power sum|h|^2/L is below -10 dB
% (relative to its mean). Samples spaced 1/fm apart (about independent).
N = 64; M = 2e4; cnt = 0;
fm = v/3.6*fc/3e8; fs = fm; T = M/fs;
for b = 1:nblk
    G = zeros(M,1);
    for l = 1:L
        if strcmp(chan,'rayleigh')
            h = rayleigh_sos(fc, v, fs, T, N);
        else
            h = rician_sos(fc, v, fs, T, N, K_dB);
        end
        G = G + abs(h).^2;
    end
    cnt = cnt + sum(G/L < 0.1);
end
frac = cnt/(nblk*M);
end