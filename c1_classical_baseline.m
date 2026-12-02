clear; clc; close all
root    = fileparts(fileparts(mfilename('fullpath')));
datadir = fullfile(root, 'ai_extension');
outdir  = fullfile(root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

S = load(fullfile(datadir, 'dataset_c1.mat'));
R = double(S.R); isLOS = S.isLOS; K_dB = S.K_dB; fm = S.fm; fs = S.fs;
nWin = size(R,1);
ntr  = floor(nWin/2);
tr = 1:ntr;  te = ntr+1:nWin;                 % 50% train / 50% test

Ws = [50 100 200 500 1000];
thr_list = -10:0.25:15;                       % candidate thresholds (dB)
acc_te = zeros(size(Ws));  rmse = zeros(size(Ws));  thr_best = zeros(size(Ws));

fprintf('%6s %12s | %9s | %9s | %10s\n', 'W', 'duration', 'thr (dB)', 'acc test', 'RMSE K(dB)');
for i = 1:numel(Ws)
    W = Ws(i);
    Kh = moment_K(R(:,1:W));

    acc_tr = arrayfun(@(t) mean((Kh(tr) > t) == isLOS(tr)), thr_list);
    [~, j] = max(acc_tr);  thr_best(i) = thr_list(j);      % tuned on train only

    acc_te(i) = mean((Kh(te) > thr_best(i)) == isLOS(te));
    m = te(isLOS(te));
    rmse(i) = sqrt(mean((Kh(m) - K_dB(m)).^2));

    fprintf('%6d %9.1f/fm | %9.2f | %9.3f | %10.2f\n', ...
        W, W*fm/fs, thr_best(i), acc_te(i), rmse(i));
end

fig = figure('Position', [100 100 900 380]);
subplot(1,2,1); semilogx(Ws, acc_te*100, '-o', 'LineWidth', 1.5); grid on
xlabel('Window length W (samples)'); ylabel('LOS/NLOS accuracy (%)');
title('Moment-based detector'); ylim([50 100]);
subplot(1,2,2); semilogx(Ws, rmse, '-o', 'LineWidth', 1.5); grid on
xlabel('Window length W (samples)'); ylabel('RMSE of K (dB), LOS windows');
title('Moment-based K estimator');
saveas(fig, fullfile(outdir, 'c1_classical_baseline.png'));
savefig(fig, fullfile(outdir, 'c1_classical_baseline.fig'));
save(fullfile(outdir, 'c1_classical.mat'), 'Ws', 'acc_te', 'rmse', 'thr_best');