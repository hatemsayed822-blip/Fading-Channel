clear; clc; close all
root    = fileparts(fileparts(mfilename('fullpath')));
datadir = fullfile(root, 'ai_extension');
outdir  = fullfile(root, 'results');
if ~exist(outdir, 'dir'), mkdir(outdir); end

S = load(fullfile(datadir, 'dataset_c1.mat'));
R = double(S.R); isLOS = S.isLOS; K_dB = S.K_dB;
C = load(fullfile(outdir, 'c1_classical.mat'));      % baseline results
Ws = C.Ws;

nWin = size(R,1);
ntr  = floor(nWin/2);
tr = 1:ntr;  te = ntr+1:nWin;                        % same split as baseline
has_stats = license('test','statistics_toolbox') && ~isempty(which('fitcensemble'));
fprintf('Using boosted trees: %d (0 = linear fallback)\n\n', has_stats);

names = {'mean','std','skew','kurt','AmountFading','p10 dB','p90','min dB','acf1','cross rate','moment K'};
acc_ml = zeros(size(Ws));  rmse_ml = zeros(size(Ws));

for i = 1:numel(Ws)
    W  = Ws(i);
    F  = c1_features(R(:,1:W));
    mu = mean(F(tr,:));  sg = std(F(tr,:)) + eps;
    Fz = (F - mu) ./ sg;
    trL = tr(isLOS(tr));

    if has_stats
        t   = templateTree('MaxNumSplits', 8);
        clf = fitcensemble(Fz(tr,:), isLOS(tr), 'Method','LogitBoost', ...
              'NumLearningCycles',150, 'LearnRate',0.1, 'Learners',t);
        pred = logical(predict(clf, Fz(te,:)));
        reg = fitrensemble(Fz(trL,:), K_dB(trL), 'Method','LSBoost', ...
              'NumLearningCycles',200, 'LearnRate',0.1, 'Learners',t);
        Khat = predict(reg, Fz(te,:));
        if W == 100
            imp = predictorImportance(clf);
            [~, o] = sort(imp, 'descend');
            fprintf('Feature importance at W=100:\n');
            for q = 1:numel(o), fprintf('  %-13s %.3f\n', names{o(q)}, imp(o(q))); end
            fprintf('\n');
        end
    else                                              % no toolbox: linear models
        A    = [Fz ones(nWin,1)];
        wc   = A(tr,:) \ (2*double(isLOS(tr)) - 1);
        pred = (A(te,:)*wc) > 0;
        wr   = A(trL,:) \ K_dB(trL);
        Khat = A(te,:)*wr;
    end

    acc_ml(i) = mean(pred == isLOS(te));
    m = isLOS(te);
    rmse_ml(i) = sqrt(mean((Khat(m) - K_dB(te(m))).^2));
end

fprintf('%6s | %17s | %17s\n', 'W', 'Accuracy (cl / ML)', 'RMSE dB (cl / ML)');
for i = 1:numel(Ws)
    fprintf('%6d | %7.3f / %7.3f | %7.2f / %7.2f\n', ...
        Ws(i), C.acc_te(i), acc_ml(i), C.rmse(i), rmse_ml(i));
end

fig = figure('Position', [100 100 950 400]);
subplot(1,2,1);
semilogx(Ws, C.acc_te*100, '-o', Ws, acc_ml*100, '-s', 'LineWidth', 1.5); grid on
xlabel('Window length W (samples)'); ylabel('LOS/NLOS accuracy (%)');
legend('Moment-based','Boosted trees + moment K','Location','southeast');
title('LOS/NLOS detection');
subplot(1,2,2);
semilogx(Ws, C.rmse, '-o', Ws, rmse_ml, '-s', 'LineWidth', 1.5); grid on
xlabel('Window length W (samples)'); ylabel('RMSE of K (dB), LOS windows');
legend('Moment-based','Boosted trees + moment K','Location','northeast');
title('K-factor estimation');
saveas(fig, fullfile(outdir, 'c1_ml_vs_classical.png'));
savefig(fig, fullfile(outdir, 'c1_ml_vs_classical.fig'));
save(fullfile(outdir, 'c1_ml.mat'), 'Ws', 'acc_ml', 'rmse_ml');