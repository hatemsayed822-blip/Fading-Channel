clear; clc; close all

root   = fileparts(fileparts(mfilename('fullpath')));
outdir = fullfile(root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

fc = 3.5e9; N = 64; M = 200;          % M = number of realizations
speeds = [3 60 120];                  % km/h

fig = figure('Position', [100 100 900 700]);
for s = 1:numel(speeds)
    v  = speeds(s);
    fm = v/3.6*fc/3e8;
    fs = 20*fm;
    T  = 200/fm;                      % 200 Doppler periods per run
    L  = round(T*fs);
    maxlag = round(3*fs/fm);          % up to tau = 3/fm
    tau = (0:maxlag).'/fs;

    R = zeros(maxlag+1, 1);
    for m = 1:M
        h = rayleigh_sos(fc, v, fs, T, N);
        X = fft(h, 2*L);
        r = ifft(abs(X).^2);
        r = r(1:maxlag+1) ./ (L - (0:maxlag).');   % unbiased estimate
        R = R + real(r);
    end
    R = R/M;
    R = R/R(1);                       % normalise: R(0) = 1

    R_theory = besselj(0, 2*pi*fm*tau);
    err = max(abs(R - R_theory));

    subplot(3,1,s);
    plot(tau*1e3, R, 'b', 'LineWidth', 1.5); hold on
    plot(tau*1e3, R_theory, 'r--', 'LineWidth', 1.5);
    grid on; xlabel('\tau (ms)'); ylabel('R(\tau)');
    title(sprintf('v = %d km/h, f_m = %.1f Hz', v, fm));
    legend('Simulated', 'J_0(2\pi f_m \tau)');

    fprintf('v = %3d km/h | fm = %6.1f Hz | max |error| = %.4f | Tc ~ %.2f ms\n', ...
        v, fm, err, 0.423/fm*1e3);
end

png_file = fullfile(outdir, 'val_rayleigh_acf.png');
saveas(fig, png_file);
savefig(fig, fullfile(outdir, 'val_rayleigh_acf.fig'));
fprintf('Saved: %s\n', png_file);