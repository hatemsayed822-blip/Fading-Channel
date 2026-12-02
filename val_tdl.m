clear; clc; close all

root   = fileparts(fileparts(mfilename('fullpath')));
outdir = fullfile(root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

% ---- parameters ----
fc = 3.5e9; v = 60; N = 64;
Ts = 100e-9;  L = 12;  tau_d = 300e-9;      % 12 taps, 100 ns apart
fm = v/3.6*fc/3e8;
fs = 20*fm;  T = 1;

[h, tau, P] = tdl_channel(fc, v, fs, T, N, Ts, L, tau_d);

% ---- delay spread & coherence bandwidth ----
tau_mean = sum(P.*tau);
tau_rms  = sqrt(sum(P.*tau.^2) - tau_mean^2);
Bc50 = 1/(5*tau_rms);
Bc90 = 1/(50*tau_rms);

% ---- H(f,t) ----
f = linspace(-5e6, 5e6, 256).';
E = exp(-1j*2*pi*f*tau);                    % (256 x L)
H = E * h.';                                % (256 x time)
t = (0:size(h,1)-1)/fs;

% ---- figure 1: PDP + time-frequency image ----
fig1 = figure('Position', [100 100 1000 420]);
subplot(1,2,1);
stem(tau*1e9, 10*log10(P), 'filled'); grid on
xlabel('Delay (ns)'); ylabel('Power (dB)'); title('Exponential PDP');

subplot(1,2,2);
idx = t <= 0.1;
imagesc(t(idx)*1e3, f/1e6, 20*log10(abs(H(:,idx))));
axis xy; colorbar; caxis([-30 10]);
xlabel('Time (ms)'); ylabel('Frequency offset (MHz)');
title('|H(f,t)| (dB)');
saveas(fig1, fullfile(outdir, 'val_tdl_pdp_Hft.png'));
savefig(fig1, fullfile(outdir, 'val_tdl_pdp_Hft.fig'));

% ---- figure 2: frequency correlation vs theory ----
df = f(2) - f(1);
D  = 60;                                     % up to ~2.3 MHz
Rs = zeros(D+1,1);
for d = 0:D
    Rs(d+1) = mean(mean(H(1:end-d,:) .* conj(H(1+d:end,:)), 1));
end
Rs = abs(Rs)/abs(Rs(1));
dfv = (0:D)*df;
Rt  = abs(P * exp(-1j*2*pi*tau.'*dfv));      % theory for the discrete PDP

fig2 = figure;
plot(dfv/1e6, Rs, 'b', 'LineWidth', 1.5); hold on
plot(dfv/1e6, Rt, 'r--', 'LineWidth', 1.5);
plot([0 dfv(end)/1e6], [0.5 0.5], ':k');
plot([Bc50 Bc50]/1e6, [0 1], ':k');
grid on; xlabel('\Delta f (MHz)'); ylabel('|R_H(\Delta f)|');
legend('Simulated','Theory','0.5 level','B_c = 1/(5\tau_{rms})');
title('Frequency correlation function');
saveas(fig2, fullfile(outdir, 'val_tdl_freq_corr.png'));
savefig(fig2, fullfile(outdir, 'val_tdl_freq_corr.fig'));

% ---- numbers ----
fprintf('Mean excess delay : %.1f ns\n', tau_mean*1e9);
fprintf('RMS delay spread  : %.1f ns\n', tau_rms*1e9);
fprintf('Bc (0.5)          : %.3f MHz\n', Bc50/1e6);
fprintf('Bc (0.9)          : %.1f kHz\n', Bc90/1e3);
fprintf('Mean power of H   : %.4f (theory 1)\n', mean(abs(H(:)).^2));
fprintf('Saved to: %s\n', outdir);