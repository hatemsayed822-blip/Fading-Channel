clear; clc; close all
root   = fileparts(fileparts(mfilename('fullpath')));
outdir = fullfile(root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end
rng(1);

fc = 3.5e9; v = 60; nsym = 1e6;
EbN0  = 0:2:30;
cases = { 'awgn',0,'AWGN'; 'rayleigh',0,'Rayleigh'; ...
          'rician',3,'Rician K=3 dB'; 'rician',10,'Rician K=10 dB' };
mods  = {'BPSK','QPSK'};
colors = lines(4);
BER_sim = zeros(2, 4, numel(EbN0));

fig = figure('Position', [100 100 1050 430]);
for m = 1:2
    subplot(1,2,m); hold on
    hT = gobjects(1,4);
    for c = 1:4
        bs = ber_link(mods{m}, cases{c,1}, cases{c,2}, 1, EbN0, nsym, fc, v);
        bt = ber_theory(cases{c,1}, cases{c,2}, 1, EbN0);
        BER_sim(m,c,:) = bs;
        plot(EbN0, bs, 'o', 'Color', colors(c,:));
        hT(c) = plot(EbN0, bt, '-', 'Color', colors(c,:), 'LineWidth', 1.3);
        if c >= 2
            k = find(EbN0 == 20);
            fprintf('%s | %-15s | 20 dB: sim = %.2e, theory = %.2e\n', ...
                mods{m}, cases{c,3}, bs(k), bt(k));
        end
    end
    set(gca, 'YScale', 'log'); grid on; ylim([1e-5 1]);
    xlabel('E_b/N_0 per branch (dB)'); ylabel('BER');
    title([mods{m} ' (markers: simulation, lines: theory)']);
    legend(hT, cases(:,3), 'Location', 'southwest');
end

saveas(fig, fullfile(outdir, 'ber_single_branch.png'));
savefig(fig, fullfile(outdir, 'ber_single_branch.fig'));
save(fullfile(outdir, 'ber_single.mat'), 'EbN0', 'BER_sim', 'cases');
fprintf('Saved to: %s\n', outdir);