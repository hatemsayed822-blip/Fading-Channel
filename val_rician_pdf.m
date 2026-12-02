clear; clc; close all

% ---- output folder (absolute path, works from any Current Folder) ----
root   = fileparts(fileparts(mfilename('fullpath')));   % project root
outdir = fullfile(root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

% ---- parameters ----
fc = 3.5e9; v = 60; N = 64;
fm = v/3.6*fc/3e8;
fs = 20*fm;  T = 50;
K_list = [3 10];                      % dB

rr = linspace(0, 2.5, 400);
fig = figure; hold on
colors = lines(numel(K_list));

for i = 1:numel(K_list)
    K = 10^(K_list(i)/10);
    h = rician_sos(fc, v, fs, T, N, K_list(i));
    r = abs(h);

    histogram(r, 60, 'Normalization', 'pdf', ...
        'FaceColor', colors(i,:), 'FaceAlpha', 0.35, 'EdgeColor', 'none');
    pdf_t = 2*(K+1)*rr.*exp(-K-(K+1)*rr.^2).*besseli(0, 2*rr*sqrt(K*(K+1)));
    plot(rr, pdf_t, 'Color', colors(i,:), 'LineWidth', 2);

    fprintf('K = %2d dB | mean power = %.4f | P(fade > 10 dB) = %.4f\n', ...
        K_list(i), mean(r.^2), mean(r.^2 < 0.1));
end

xlabel('Envelope r'); ylabel('f(r)'); grid on
title('Rician envelope PDF: histogram vs theory');
legend('K=3 dB sim','K=3 dB theory','K=10 dB sim','K=10 dB theory');

% ---- save results ----
png_file = fullfile(outdir, 'val_rician_pdf.png');
fig_file = fullfile(outdir, 'val_rician_pdf.fig');
saveas(fig, png_file);
savefig(fig, fig_file);
fprintf('Saved: %s\n', png_file);