clear; clc; close all

root   = fileparts(fileparts(mfilename('fullpath')));
outdir = fullfile(root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

fc = 3.5e9; N = 64;
speeds = [3 60 120];                 % km/h
rho_dB = -30:1:5;                    % thresholds relative to RMS
rho    = 10.^(rho_dB/20);

% ---- theory (normalised by fm) ----
LCR_t = sqrt(2*pi)*rho.*exp(-rho.^2);                    % N_R / fm
AFD_t = (exp(rho.^2)-1) ./ (sqrt(2*pi)*rho);             % tau * fm

fig = figure('Position', [100 100 900 420]);
markers = {'o','s','^'};

for s = 1:numel(speeds)
    v  = speeds(s);
    fm = v/3.6*fc/3e8;
    fs = 100*fm;
T  = 1500/fm;                      % fine sampling for crossing detection                    % ~3000 Doppler periods -> good statistics
    h  = rayleigh_sos(fc, v, fs, T, N);
    r  = abs(h);
    r_rms = sqrt(mean(r.^2));

    LCR_s = zeros(size(rho));  AFD_s = zeros(size(rho));
    for k = 1:numel(rho)
        thr   = rho(k)*r_rms;
        below = r < thr;
        ncross = sum(below(1:end-1) & ~below(2:end));    % upward crossings
        LCR_s(k) = ncross / T;                            % crossings per second
        AFD_s(k) = (sum(below)/fs) / max(ncross,1);       % seconds
    end

    subplot(1,2,1); semilogy(rho_dB, LCR_s/fm, markers{s}); hold on
    subplot(1,2,2); semilogy(rho_dB, AFD_s*fm, markers{s}); hold on

    k10 = find(rho_dB == -10);
    fprintf('v=%3d km/h | fm=%6.1f Hz | at -10 dB: LCR sim=%.2f /s (theory %.2f) | AFD sim=%.2f ms (theory %.2f)\n', ...
        v, fm, LCR_s(k10), LCR_t(k10)*fm, AFD_s(k10)*1e3, AFD_t(k10)/fm*1e3);
end

subplot(1,2,1); semilogy(rho_dB, LCR_t, 'k-', 'LineWidth', 1.5);
grid on; xlabel('\rho (dB rel. RMS)'); ylabel('N_R / f_m');
title('Level crossing rate'); ylim([1e-3 2]);
legend('3 km/h','60 km/h','120 km/h','Theory','Location','southeast');

subplot(1,2,2); semilogy(rho_dB, AFD_t, 'k-', 'LineWidth', 1.5);
grid on; xlabel('\rho (dB rel. RMS)'); ylabel('\bar{\tau} \cdot f_m');
title('Average fade duration'); ylim([1e-3 10]);
legend('3 km/h','60 km/h','120 km/h','Theory','Location','northwest');

png_file = fullfile(outdir, 'val_rayleigh_lcr_afd.png');
saveas(fig, png_file);
savefig(fig, fullfile(outdir, 'val_rayleigh_lcr_afd.fig'));
fprintf('Saved: %s\n', png_file);