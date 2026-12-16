% S14_BAND_COMPARISON  Offline classification with different pass bands (revision R1, Reviewer 2
% comment 2: justification of the 4-14 Hz band). Same pipeline and folds as s02 (epochs -0.2..1.0 s,
% amplitude rejection, CCA spatial filter, shrinkage LDA, stratified 5-fold CV, rng(1)); only the
% filter applied to each epoch changes:
%   "4-14 Hz"   FIR band-pass, order 64 (pipeline of the paper / online system)
%   "0.5-15 Hz" FIR low-pass at 15 Hz, order 64 + baseline correction (-0.2..0 s); 0.5 Hz = amplifier HP
%   "0.5-8 Hz"  FIR low-pass at 8 Hz, order 64 + baseline correction
%   "1-14 Hz"   4th-order Butterworth band-pass (zero-phase) + baseline correction
% Outputs: balanced accuracy and AUC (pooled out-of-fold LDA scores) per participant, posture and band;
% Wilcoxon signed-rank test of each band vs 4-14 Hz (both postures averaged).
% Output: output/band_comparison.csv

cfg = config();
f = classification();
nFolds = 5; nFilters = 3; decim = 4; fs = cfg.fs;
bands = ["4-14 Hz" "0.5-15 Hz" "0.5-8 Hz" "1-14 Hz"];
F414 = designfilt("bandpassfir", FilterOrder=64, CutoffFrequency1=4, CutoffFrequency2=14, SampleRate=fs);
F15 = designfilt("lowpassfir", FilterOrder=64, CutoffFrequency=15, SampleRate=fs);
F8 = designfilt("lowpassfir", FilterOrder=64, CutoffFrequency=8, SampleRate=fs);
[bB, aB] = butter(4, [1 14]/(fs/2));

rows = {};
for sub = cfg.allSubs
    chans = 1:8;
    if ismember(sub, cfg.badOzSubs), chans = 1:7; end
    for posture = cfg.postures
        rec = loadRecording(cfg, sub, posture, "training");
        [epochs0, labels] = extractEpochs(rec, 0.2, 1.0, chans);
        badAmp = f.reject(epochs0, fs);
        epochs0 = epochs0(:, :, ~badAmp); labels = labels(~badAmp);
        t = (0:size(epochs0, 1) - 1) / fs - 0.2; first = find(t >= 0, 1);
        for bi = 1:numel(bands)
            E = epochs0;
            for k = 1:size(E, 3)
                switch bands(bi)
                    case "4-14 Hz",   E(:, :, k) = filtfilt(F414, E(:, :, k));
                    case "0.5-15 Hz", E(:, :, k) = filtfilt(F15, E(:, :, k));
                    case "0.5-8 Hz",  E(:, :, k) = filtfilt(F8, E(:, :, k));
                    case "1-14 Hz",   E(:, :, k) = filtfilt(bB, aB, E(:, :, k));
                end
            end
            if bands(bi) ~= "4-14 Hz", E = E - mean(E(t < 0, :, :), 1); end
            X = E(first:decim:first + floor(0.8*fs) - 1, :, :);
            rng(1); cvp = cvpartition(labels, KFold=nFolds);
            accT = zeros(nFolds, 1); accN = accT; sc = zeros(numel(labels), 1);
            for k = 1:nFolds
                tr = training(cvp, k); te = test(cvp, k);
                W = f.ccaFilter(X(:, :, tr & labels), nFilters);
                [w, b] = f.shrinkLDA(f.features(X(:, :, tr), W), labels(tr));
                s = f.features(X(:, :, te), W) * w - b; sc(te) = s;
                accT(k) = mean(s(labels(te)) > 0); accN(k) = mean(s(~labels(te)) <= 0);
            end
            [~, ~, ~, auc] = perfcurve(labels, sc, true);
            rows(end+1, :) = {sub, posture, bands(bi), (mean(accT) + mean(accN))/2, auc}; %#ok<SAGROW>
        end
        fprintf("%s %s done\n", sub, posture);
    end
end
T = cell2table(rows, VariableNames=["Participant" "Posture" "Band" "BalancedAccuracy" "AUC"]);
writetable(T, fullfile(cfg.outputDir, "band_comparison.csv"));
ref = T(T.Band == "4-14 Hz", :);
fprintf("\nBand        BA (SIT)  BA (SUP)  AUC (SIT) AUC (SUP)  dBA vs 4-14 (pp)  p     dAUC   p\n");
for bi = 1:numel(bands)
    x = T(T.Band == bands(bi), :);
    ba = @(P) x.BalancedAccuracy(x.Posture == P); au = @(P) x.AUC(x.Posture == P);
    d = (x.BalancedAccuracy - ref.BalancedAccuracy); da = x.AUC - ref.AUC;
    dS = mean(reshape(d, 2, []), 1)'; daS = mean(reshape(da, 2, []), 1)';   % per participant (SIT,SUP)
    p1 = NaN; p2 = NaN; if bi > 1, p1 = signrank(dS); p2 = signrank(daS); end
    fprintf("%-10s  %.3f     %.3f     %.3f     %.3f      %+5.1f           %.3f %+.3f %.3f\n", bands(bi), ...
        mean(ba("SIT")), mean(ba("SUP")), mean(au("SIT")), mean(au("SUP")), 100*mean(dS), p1, mean(daS), p2);
end
