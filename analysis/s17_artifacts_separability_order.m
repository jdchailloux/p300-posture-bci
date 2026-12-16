% S17_ARTIFACTS_SEPARABILITY_ORDER  Revision R1: R1.7/R3.4 (artifact levels by posture), R3.2 (AUC and d'),
% R1.8 (posture order).
% Part A (per participant x posture, offline training recordings, n = 10):
%   * AmpRejPct   - epochs rejected by the amplitude criterion of the BCI pipeline (%)
%   * HighBetaPct - epochs whose P(20-40 Hz)/P(4-40 Hz) > 0.5 in any electrode (the omitted criterion, %)
%   * HF_dB       - power of the continuous EEG in 20-40 Hz during stimulation (Welch, 4 s Hann, 50%), mean of
%                   the channels, in dB re 1 uV^2/Hz (EMG surrogate); also posterior (PO7, PO8, Oz) and Fz
%   * BlinkRate   - blink surrogate: deflections > 70 uV at Fz (0.5-6 Hz zero-phase band-pass, peaks
%                   at least 0.3 s apart) per minute of stimulation
%   * BA, AUC, dprime - within-posture 5-fold CV (same pipeline and folds as s02); d' = (mT - mNT) /
%                   sqrt((vT + vNT)/2) of the out-of-fold LDA scores
%   * BA_noHB     - the same CV after also excluding the high-beta epochs (i.e., applying the omitted
%                   criterion) -> sensitivity of the classification to EMG-contaminated epochs
% Part B: posture order (participants.csv) - SIT-SUP difference by order group and first- vs. second-block
%   comparison, for offline BA and online accuracy / detection time (descriptive; groups of 6 and 4).
% Output: output/artifacts_separability.csv, output/order_effects.csv; summary printed.

cfg = config();
f = classification();
warning('off', 'signal:findpeaks:largeMinPeakHeight'); warning('off', 'stats:cvpartition:KFoldMissingGrp');
nFolds = 5; nFilters = 3; decim = 4;
bpf = designfilt("bandpassfir", FilterOrder=64, CutoffFrequency1=4, CutoffFrequency2=14, SampleRate=cfg.fs);
[bB, aB] = butter(2, [0.5 6] / (cfg.fs/2));
post = find(ismember(cfg.channels, ["PO7" "PO8" "Oz"]));

rows = {};
for sub = cfg.allSubs
    chans = 1:8;
    if ismember(sub, cfg.badOzSubs), chans = 1:7; end
    for posture = cfg.postures
        rec = loadRecording(cfg, sub, posture, "training");
        % --- continuous EEG during stimulation (marker 101-109 ... 200)
        mk = rec.marker; st = find(mk >= 101 & mk <= 109); sp = find(mk == 200);
        hf = []; nBl = 0; dur = 0;
        for r = 1:numel(st)
            e = sp(find(sp > st(r), 1));
            x = rec.eeg(st(r):e, :);
            x = x - mean(x);
            [pxx, fr] = pwelch(x, hann(4*cfg.fs), 2*cfg.fs, 4*cfg.fs, cfg.fs);
            hf(end+1, :) = mean(pxx(fr >= 20 & fr <= 40, :)); %#ok<AGROW>
            fz = filtfilt(bB, aB, x(:, 1));
            [~, lk] = findpeaks(abs(fz), MinPeakHeight=70, MinPeakDistance=round(0.3*cfg.fs));
            nBl = nBl + numel(lk); dur = dur + size(x, 1) / cfg.fs;
        end
        hfm = mean(hf(:, chans), 1);   % sub-02: Oz (failed) excluded
        pc = intersect(post, chans);
        % --- epochs, rejection indices
        [ep, lab] = extractEpochs(rec, 0.2, 1.0, chans);
        [badAmp, highBeta] = f.reject(ep, cfg.fs);
        keep = ~badAmp;
        epk = ep(:, :, keep); labk = lab(keep); hbk = highBeta(keep);
        for k = 1:size(epk, 3), epk(:, :, k) = filtfilt(bpf, epk(:, :, k)); end
        t = (0:size(epk, 1) - 1) / cfg.fs - 0.2; first = find(t >= 0, 1);
        X = epk(first:decim:first + floor(0.8*cfg.fs) - 1, :, :);
        [ba, auc, dp] = cvScores(f, X, labk, nFolds, nFilters);
        [baHB, ~, ~] = cvScores(f, X(:, :, ~hbk), labk(~hbk), nFolds, nFilters);
        rows(end+1, :) = {sub, posture, 100*mean(badAmp), 100*mean(highBeta), ...
            10*log10(mean(hfm)), 10*log10(mean(hfm(ismember(chans, pc)))), 10*log10(hfm(1)), 60*nBl/dur, ...
            ba, auc, dp, baHB, 100*mean(hbk)}; %#ok<SAGROW>
        fprintf("%s %s  HB %.1f%%  HF %.1f dB  blinks %.1f/min  BA %.3f  AUC %.3f  d' %.2f  BA_noHB %.3f\n", ...
            sub, posture, rows{end, 4}, rows{end, 5}, rows{end, 8}, ba, auc, dp, baHB);
    end
end
A = cell2table(rows, VariableNames=["Participant" "Posture" "AmpRejPct" "HighBetaPct" "HF_dB" "HFpost_dB" ...
    "HFFz_dB" "BlinkRate" "BA" "AUC" "dprime" "BA_noHB" "HighBetaKeptPct"]);
writetable(A, fullfile(cfg.outputDir, "artifacts_separability.csv"));

% z-score rejection of the ERP analysis (s03)
E = readtable(fullfile(cfg.outputDir, "erp_trial_counts.csv"), TextType="string");
E.ZRejPct = 100 * (1 - (E.TargetClean + E.NonTargetClean) ./ (E.TargetRaw + E.NonTargetRaw));

fprintf("\nSIT vs. SUP (n = 10 unless stated): mean +/- SD, HL [95%% CI], p\n");
for v = ["AmpRejPct" "HighBetaPct" "HF_dB" "HFpost_dB" "HFFz_dB" "BlinkRate" "BA" "AUC" "dprime" "BA_noHB"]
    a = A.(v)(A.Posture == "SIT"); b = A.(v)(A.Posture == "SUP");
    s = pairedStats(a, b);
    fprintf("%-11s SIT %7.3f +/- %6.3f  SUP %7.3f +/- %6.3f  HL %7.3f [%7.3f, %7.3f]  p = %.3f  g = %.2f  nSIT>SUP = %d\n", ...
        v, s.meanA, s.sdA, s.meanB, s.sdB, s.HL, s.HLci95(1), s.HLci95(2), s.p, s.g, sum(a > b));
end
a = E.ZRejPct(E.Posture == "SIT"); b = E.ZRejPct(E.Posture == "SUP"); s = pairedStats(a, b);
fprintf("%-11s SIT %7.3f +/- %6.3f  SUP %7.3f +/- %6.3f  HL %7.3f [%7.3f, %7.3f]  p = %.3f (n = 9)\n", ...
    "ZRejPct", s.meanA, s.sdA, s.meanB, s.sdB, s.HL, s.HLci95(1), s.HLci95(2), s.p);
dBA = A.BA(A.Posture == "SIT") - A.BA(A.Posture == "SUP");
dHB = A.HighBetaPct(A.Posture == "SIT") - A.HighBetaPct(A.Posture == "SUP");
dHF = A.HF_dB(A.Posture == "SIT") - A.HF_dB(A.Posture == "SUP");
fprintf("Spearman(dBA, dHighBeta) = %.2f (p = %.3f); Spearman(dBA, dHF) = %.2f (p = %.3f)\n", ...
    corr(dBA, dHB, Type="Spearman"), pval(dBA, dHB), corr(dBA, dHF, Type="Spearman"), pval(dBA, dHF));
a = A.BA_noHB(A.Posture == "SIT"); b = A.BA_noHB(A.Posture == "SUP"); ok = ~isnan(a) & ~isnan(b);
s = pairedStats(a(ok), b(ok)); fprintf("(n = %d; participants with too few epochs left are excluded)\n", sum(ok));
fprintf("SIT-SUP BA without high-beta epochs: HL %.3f [%.3f, %.3f] p = %.3f\n", s.HL, s.HLci95, s.p);

% ---------- Part B: posture order
Pt = readtable(fullfile(cfg.datasetDir, "participants.csv"), TextType="string");
O = readtable(fullfile(cfg.outputDir, "online_metrics.csv"), TextType="string");
rows = {};
for sub = cfg.allSubs
    ord = Pt.posture_order(Pt.participant_id == sub);
    firstP = extractBefore(ord, "-");
    r = {sub, ord};
    for v = ["BA" "AUC"]
        x = A.(v)(A.Participant == sub & A.Posture == "SIT"); y = A.(v)(A.Participant == sub & A.Posture == "SUP");
        r = [r, {x - y}]; %#ok<AGROW>
        r = [r, {ifelse(firstP == "SIT", x - y, y - x)}]; %#ok<AGROW>  % first minus second block
    end
    for v = ["ACC" "DT_correct_s"]
        x = O.(v)(O.Participant == sub & O.Posture == "SIT"); y = O.(v)(O.Participant == sub & O.Posture == "SUP");
        if isempty(x), r = [r, {NaN, NaN}]; else, r = [r, {x - y, ifelse(firstP == "SIT", x - y, y - x)}]; end %#ok<AGROW>
    end
    rows(end+1, :) = r; %#ok<SAGROW>
end
B = cell2table(rows, VariableNames=["Participant" "Order" "dBA_SITminusSUP" "dBA_firstMinusSecond" ...
    "dAUC_SITminusSUP" "dAUC_firstMinusSecond" "dACC_SITminusSUP" "dACC_firstMinusSecond" ...
    "dDT_SITminusSUP" "dDT_firstMinusSecond"]);
writetable(B, fullfile(cfg.outputDir, "order_effects.csv"));
fprintf("\nPosture order (SUP-SIT n = %d, SIT-SUP n = %d)\n", sum(B.Order == "SUP-SIT"), sum(B.Order == "SIT-SUP"));
for v = ["dBA_SITminusSUP" "dAUC_SITminusSUP" "dACC_SITminusSUP" "dDT_SITminusSUP"]
    g1 = B.(v)(B.Order == "SUP-SIT"); g2 = B.(v)(B.Order == "SIT-SUP");
    g1 = g1(~isnan(g1)); g2 = g2(~isnan(g2));
    fprintf("%-18s SUP-first: %7.3f +/- %6.3f (n=%d, %d>0)  SIT-first: %7.3f +/- %6.3f (n=%d, %d>0)  ranksum p = %.3f\n", ...
        v, mean(g1), std(g1), numel(g1), sum(g1 > 0), mean(g2), std(g2), numel(g2), sum(g2 > 0), ranksum(g1, g2));
end
for v = ["dBA_firstMinusSecond" "dAUC_firstMinusSecond" "dACC_firstMinusSecond" "dDT_firstMinusSecond"]
    x = B.(v)(~isnan(B.(v)));
    fprintf("%-22s mean %7.3f +/- %6.3f  median %7.3f  signrank p = %.3f (n = %d)\n", v, mean(x), std(x), median(x), signrank(x), numel(x));
end

function [ba, auc, dp] = cvScores(f, X, labels, nFolds, nFilters)
rng(1)
cvp = cvpartition(labels, KFold=nFolds);
sc = zeros(numel(labels), 1); accT = zeros(nFolds, 1); accN = zeros(nFolds, 1);
for k = 1:nFolds
    tr = training(cvp, k); te = test(cvp, k);
    W = f.ccaFilter(X(:, :, tr & labels), nFilters);
    [w, b] = f.shrinkLDA(f.features(X(:, :, tr), W), labels(tr));
    s = f.features(X(:, :, te), W) * w - b;
    sc(te) = s;
    accT(k) = mean(s(labels(te)) > 0); accN(k) = mean(s(~labels(te)) <= 0);
end
ba = (mean(accT) + mean(accN)) / 2;
[~, ~, ~, auc] = perfcurve(labels, sc, true);
dp = (mean(sc(labels)) - mean(sc(~labels))) / sqrt((var(sc(labels)) + var(sc(~labels))) / 2);
end

function p = pval(x, y)
[~, p] = corr(x, y, Type="Spearman");
end

function out = ifelse(c, a, b)
if c, out = a; else, out = b; end
end
