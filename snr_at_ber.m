function g = snr_at_ber(chan, K_dB, L, target)
% Eb/N0 (dB, per branch) needed to reach the target BER (from theory).
grid = 0:0.05:35;
p  = ber_theory(chan, K_dB, L, grid);
ok = p > 1e-8;                              % ignore numerical-noise region
g  = interp1(log10(p(ok)), grid(ok), log10(target));
end