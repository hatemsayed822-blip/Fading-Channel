clear; clc; close all

fc = 3.5e9; v = 60; N = 64;
fm = v/3.6*fc/3e8;
fs = 20*fm;  T = 50;                 % longer T = smoother histogram

h = rayleigh_sos(fc, v, fs, T, N);
r = abs(h);

% ---- theory ----
rr    = linspace(0, 3.5, 300);
pdf_t = 2*rr.*exp(-rr.^2);
cdf_t = 1 - exp(-rr.^2);

% ---- (1) PDF comparison ----
figure;
histogram(r, 60, 'Normalization', 'pdf'); hold on
plot(rr, pdf_t, 'r', 'LineWidth', 2);
xlabel('Envelope r'); ylabel('f(r)'); grid on
legend('Simulated', 'Rayleigh theory');
title('Envelope PDF, fc = 3.5 GHz, v = 60 km/h');
saveas(gcf, fullfile('results','val_rayleigh_pdf.png'));

% ---- (2) CDF comparison (fade probability) ----
[cdf_s, rs] = ecdf(r);
figure;
semilogy(20*log10(rs+eps), cdf_s, 'b', 'LineWidth', 1.5); hold on
semilogy(20*log10(rr+eps), cdf_t, 'r--', 'LineWidth', 1.5);
xlabel('Envelope level (dB rel. RMS)'); ylabel('P(r \leq level)');
xlim([-40 10]); ylim([1e-4 1]); grid on
legend('Simulated', 'Theory');
title('CDF: probability of fade');
saveas(gcf, fullfile('results','val_rayleigh_cdf.png'));

% ---- numbers ----
fprintf('Mean power      : %.4f (theory 1)\n', mean(r.^2));
fprintf('Mean envelope   : %.4f (theory %.4f)\n', mean(r), sqrt(pi)/2);
fprintf('P(fade > 10 dB) : %.4f (theory %.4f)\n', mean(r.^2 < 0.1), 1-exp(-0.1));