clear; clc; close all
root   = fileparts(fileparts(mfilename('fullpath')));
outdir = fullfile(root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end
rng(2);

fc = 3.5e9; v = 60; nsym = 1e6;
EbN0  = 0:2:30;
chans = { 'rayleigh',0,'Rayleigh'; 'rician',3,'Rician K=3 dB'; 'rician',10,'Rician K=10 dB' };
Ls    = [1 2 4];
colors = lines(3);
g_awgn = snr_at_ber('awgn', 0, 1, 1e-3);

BER_sim = zeros(3, 3, numel(EbN0));
Tab     = zeros(3, 3, 3);           % (channel, L, [req penalty fadefrac])

fig = figure('Position', [100 100 1300 430]);
for c = 1:3
    subplot(1,3,c); hold on
    hA = plot(EbN0, ber_theory('awgn',0,1,EbN0), 'k--', 'LineWidth', 1.2);
    hT = gobjects(1,3);
    for i = 1:3
        L  = Ls(i);
        bs = ber_link('BPSK', chans{c,1}, chans{c,2}, L, EbN0, nsym, fc, v);
        bt = ber_theory(chans{c,1}, chans{c,2}, L, EbN0);
        BER_sim(c,i,:) = bs;
        plot(EbN0, bs, 'o', 'Color', colors(i,:));
        hT(i) = plot(EbN0, bt, '-', 'Color', colors(i,:), 'LineWidth', 1.3);

        Tab(c,i,1) = snr_at_ber(chans{c,1}, chans{c,2}, L, 1e-3);
        Tab(c,i,2) = Tab(c,i,1) - g_awgn;
        Tab(c,i,3) = fade_fraction(chans{c,1}, chans{c,2}, L, fc, v, 50);
    end
    set(gca, 'YScale', 'log'); grid on; ylim([1e-5 1]); xlim([0 30]);
    xlabel('E_b/N_0 per branch (dB)'); ylabel('BER');
    title([chans{c,3} ', BPSK (markers: sim, lines: theory)']);
    legend([hA hT], {'AWGN','L=1','L=2','L=4'}, 'Location', 'southwest');
end
saveas(fig, fullfile(outdir, 'ber_mrc.png'));
savefig(fig, fullfile(outdir, 'ber_mrc.fig'));
save(fullfile(outdir, 'ber_mrc.mat'), 'EbN0', 'BER_sim', 'Tab', 'chans', 'Ls', 'g_awgn');

% ---- penalty table ----
fprintf('\nAWGN reference at BER=1e-3: %.2f dB\n\n', g_awgn);
fprintf('%-15s %2s | %10s | %10s | %14s | %14s\n', ...
    'Channel','L','Eb/N0 (dB)','Penalty(dB)','Fade<-10dB sim','Rayleigh theory');
for c = 1:3
    for i = 1:3
        th = '-';
        if c == 1, th = sprintf('%.4f', gammainc(0.1*Ls(i), Ls(i))); end
        fprintf('%-15s %2d | %10.2f | %10.2f | %14.4f | %14s\n', ...
            chans{c,3}, Ls(i), Tab(c,i,1), Tab(c,i,2), Tab(c,i,3), th);
    end
end
fprintf('\nSaved to: %s\n', outdir);