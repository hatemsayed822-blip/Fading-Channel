function K_dB = moment_K(R)
% Moment-based Rician K estimate (in dB) for each row (window) of R.
m2 = mean(R.^2, 2);
m4 = mean(R.^4, 2);
d  = max(2*m2.^2 - m4, 0);          % negative -> no LOS evidence
s2 = sqrt(d);
K  = s2 ./ max(m2 - s2, eps);
K_dB = 10*log10(max(K, 1e-3));      % clamp at -30 dB
end