% S09_EARLY_ACTIVITY  Origin of the early (0-50 ms) fronto-central activity (revision R1: R2.5, R1.6, R3.4).
% Three complementary checks on the offline (training) recordings of the 9 participants of the ERP
% analysis:
%  (a) ICA + ICLabel (EEGLAB): extended Infomax on the continuous 1-40 Hz data of each recording;
%      ICLabel probabilities (Brain, Muscle, Eye, Heart, Line Noise, Channel Noise, Other); ICs with
%      probability >= 0.5 of a non-brain artifact class (Muscle, Eye, Heart, Line Noise, Channel
%      Noise) are flagged and removed from the original data (unmixing applied to the 0.5-60 Hz data).
%      Reported: number and variance of flagged ICs per posture. NOTE: with 8 channels and a single
%      frontal electrode (no EOG / Fp sites), ICLabel classifications are indicative only.
%  (b) Filter: ERPs computed with the zero-phase 4-14 Hz FIR of the article (filtfilt, order 64) and
%      with a causal 4-14 Hz Butterworth filter (4th order, forward only) and a causal broadband
%      0.5-15 Hz version; a causal filter cannot move post-stimulus activity to earlier latencies.
%  (c) Overlap with preceding flashes (SOA 156 ms): target epochs are grouped by the lag to the
%      previous flash of the same (target) item: lag 2 (~312 ms) vs. lag >= 4 (>= 625 ms). If the
%      0-50 ms activity is the late response to the previous target, it should be present only for
%      lag 2.
% Measures (Fz, Cz): mean amplitude 0-50 ms of the target ERP and of the target - non-target
% difference, per participant, posture and variant. Statistics: Wilcoxon vs. 0 and SIT vs. SUP.
% Output: output/early_activity.csv, output/iclabel_summary.csv, output/figures/early_activity_FzCz.pdf

cfg = config();
if isempty(which("iclabel")) || isempty(which("pop_runica")), eeglab nogui; end
fs = cfg.fs; pre = round(0.2*fs); post = round(0.8*fs);
t = (-pre:post-1) / fs;
win = t >= 0 & t <= 0.05;
cls = ["Brain" "Muscle" "Eye" "Heart" "LineNoise" "ChannelNoise" "Other"];
artCls = 2:6;
variants = ["zerophase" "zerophase_ICA" "causal" "causal_broad"];
fir = designfilt("bandpassfir", FilterOrder=64, CutoffFrequency1=4, CutoffFrequency2=14, SampleRate=fs);
[bC, aC] = butter(4, [4 14] / (fs/2));        % causal 4-14 Hz (applied forward only)
[bB, aB] = butter(4, 15 / (fs/2));            % causal low-pass 15 Hz (hardware high-pass 0.5 Hz)
chFC = find(ismember(cfg.channels, ["Fz" "Cz"]));

icRows = {}; rows = {}; GA = struct();
for sub = cfg.validSubs
    for P = cfg.postures
        rec = loadRecording(cfg, sub, P, "training");
        X = rec.eeg';                                     % channels x samples (uV)

        % ---------- (a) ICA + ICLabel ----------
        EEG = pop_importdata('dataformat', 'array', 'data', X, 'srate', fs, 'nbchan', 8);
        EEG.chanlocs = struct("labels", cellstr(cfg.channels));
        EEG = pop_chanedit(EEG, 'lookup', which('standard_1005.elc'));
        EEG.ref = 'right earlobe';
        [~, EEGf] = evalc("pop_eegfiltnew(EEG, 'locutoff', 1, 'hicutoff', 40)");
        rng(1)
        [~, EEGf] = evalc("pop_runica(EEGf, 'icatype', 'runica', 'extended', 1)");
        EEGf = iclabel(EEGf);
        pr = EEGf.etc.ic_classification.ICLabel.classifications;   % nIC x 7
        W = EEGf.icaweights * EEGf.icasphere; A = EEGf.icawinv;
        S = W * EEGf.data;
        vTot = sum(var(EEGf.data, 0, 2));
        vIC = arrayfun(@(k) sum(var(A(:, k) * S(k, :), 0, 2)) / vTot, 1:size(A, 2));
        bad = any(pr(:, artCls) >= 0.5, 2)';
        [~, lab] = max(pr, [], 2);
        for k = 1:numel(bad)
            icRows(end+1, :) = {sub, P, k, cls(lab(k)), max(pr(k, :)), pr(k, 3), pr(k, 2), vIC(k), bad(k)}; %#ok<SAGROW>
        end
        Xica = X - A(:, bad) * (W(bad, :) * X);           % remove flagged ICs from 0.5-60 Hz data

        % ---------- continuous filtering for each variant ----------
        Y.zerophase     = filtfilt(fir, X')';
        Y.zerophase_ICA = filtfilt(fir, Xica')';
        Y.causal        = filter(bC, aC, X, [], 2);
        Y.causal_broad  = filter(bB, aB, X - mean(X, 2), [], 2);

        % ---------- epochs, labels and lag to the previous flash of the same item ----------
        [on, isT, lagT] = flashOnsets(rec.marker);
        ok = on - pre >= 1 & on + post - 1 <= size(X, 2);
        on = on(ok); isT = isT(ok); lagT = lagT(ok);
        raw = epochs(X, on, pre, post);
        keep = squeeze(max(raw, [], 2) - min(raw, [], 2) <= 200 & std(raw, 0, 2) <= 50);
        keep = all(keep, 1)';                              % same amplitude criterion as the BCI
        for v = variants
            E = epochs(Y.(v), on(keep), pre, post);
            if startsWith(v, "zerophase")
                E = E - mean(E, 2);                        % demean + detrend, as in the ERP analysis
                for k = 1:size(E, 3), E(:, :, k) = detrend(E(:, :, k)')'; end
            else
                E = E - mean(E(:, t < 0, :), 2);           % baseline -0.2..0 s
            end
            tk = isT(keep); lk = lagT(keep);
            erpT = mean(E(:, :, tk), 3); erpN = mean(E(:, :, ~tk), 3);
            erpL2 = mean(E(:, :, tk & lk == 2), 3); erpL4 = mean(E(:, :, tk & lk >= 4), 3);
            GA.(v).(P)(:, :, :, find(cfg.validSubs == sub)) = cat(3, erpT, erpN, erpL2, erpL4); %#ok<SAGROW>
            for c = chFC
                rows(end+1, :) = {sub, P, v, cfg.channels(c), mean(erpT(c, win)), mean(erpT(c, win) - erpN(c, win)), ...
                    mean(erpL2(c, win)), mean(erpL4(c, win)), sum(tk & lk == 2), sum(tk & lk >= 4)}; %#ok<SAGROW>
            end
        end
        fprintf("%s %s: %d/%d ICs flagged (%s)\n", sub, P, sum(bad), numel(bad), strjoin(cls(lab(bad)), ", "));
    end
end
IC = cell2table(icRows, VariableNames=["Participant" "Posture" "IC" "Label" "pLabel" "pEye" "pMuscle" ...
    "VarFraction" "Removed"]);
writetable(IC, fullfile(cfg.outputDir, "iclabel_summary.csv"));
R = cell2table(rows, VariableNames=["Participant" "Posture" "Variant" "Channel" "T_0_50" "TminusNT_0_50" ...
    "T_lag2_0_50" "T_lag4_0_50" "nLag2" "nLag4"]);
writetable(R, fullfile(cfg.outputDir, "early_activity.csv"));
save(fullfile(cfg.outputDir, "early_activity_GA.mat"), "GA", "t", "variants");

% ---------------- statistics ----------------
fprintf("\n(a) ICLabel, per recording (mean +/- SD over %d participants)\n", numel(cfg.validSubs));
for P = cfg.postures
    for c = ["Eye" "Muscle"]
        n = arrayfun(@(s) sum(IC.Participant == s & IC.Posture == P & IC.Label == c & IC.Removed), cfg.validSubs);
        v = arrayfun(@(s) sum(IC.VarFraction(IC.Participant == s & IC.Posture == P & IC.Label == c & IC.Removed)), cfg.validSubs);
        fprintf("  %s %-6s ICs removed %.2f +/- %.2f, variance %.1f +/- %.1f %%\n", P, c, mean(n), std(n), 100*mean(v), 100*std(v));
        V.(P).(c) = v; N.(P).(c) = n;
    end
    nb = arrayfun(@(s) sum(IC.Participant == s & IC.Posture == P & IC.Removed), cfg.validSubs);
    fprintf("  %s all removed ICs %.2f +/- %.2f\n", P, mean(nb), std(nb)); NB.(P) = nb;
end
for c = ["Eye" "Muscle"]
    fprintf("  SIT vs SUP variance of %s ICs: p = %.3f; number: p = %.3f\n", c, signrank(V.SIT.(c), V.SUP.(c)), signrank(N.SIT.(c), N.SUP.(c)));
end

fprintf("\n(b, c) Mean amplitude 0-50 ms (uV), mean +/- SD over participants; p: Wilcoxon vs 0\n");
for ch = ["Fz" "Cz"]
    for v = variants
        for P = cfg.postures
            r = R(R.Channel == ch & R.Variant == v & R.Posture == P, :);
            fprintf("  %-2s %-14s %s  T %6.2f +/- %5.2f (p=%.3f)  T-NT %6.2f (p=%.3f)  lag2 %6.2f (p=%.3f)  lag>=4 %6.2f (p=%.3f)\n", ...
                ch, v, P, mean(r.T_0_50), std(r.T_0_50), signrank(r.T_0_50), mean(r.TminusNT_0_50), signrank(r.TminusNT_0_50), ...
                mean(r.T_lag2_0_50), signrank(r.T_lag2_0_50), mean(r.T_lag4_0_50), signrank(r.T_lag4_0_50));
        end
        a = R(R.Channel == ch & R.Variant == v & R.Posture == "SIT", :); b = R(R.Channel == ch & R.Variant == v & R.Posture == "SUP", :);
        fprintf("  %-2s %-14s SIT vs SUP: T p=%.3f, T-NT p=%.3f, lag2-lag4 (SUP) p=%.3f\n", ch, v, ...
            signrank(a.T_0_50, b.T_0_50), signrank(a.TminusNT_0_50, b.TminusNT_0_50), signrank(b.T_lag2_0_50, b.T_lag4_0_50));
    end
end

% ---------------- figure: grand averages at Fz and Cz ----------------
fig = figure(Color="w", Position=[100 100 1100 650]);
tl = tiledlayout(2, 4, TileSpacing="compact");
col = lines(4);
for ci = 1:2
    c = chFC(ci);
    for vi = 1:3
        nexttile; hold on
        for P = cfg.postures
            g = mean(GA.(variants(vi)).(P)(c, :, 1, :), 4);
            plot(1000*t, g, LineWidth=1.2, Color=col(1 + (P == "SUP"), :), DisplayName=P + " target");
        end
        xline(0, ":"); xregion(0, 50, FaceColor=[0.8 0.8 0.8]);
        title(cfg.channels(c) + " – " + strrep(variants(vi), "_", " ")); xlim([-200 800]); box on
        if vi == 1 && ci == 1, legend(Location="northwest"); end
    end
    nexttile; hold on
    g2 = mean(GA.zerophase.SUP(c, :, 3, :), 4); g4 = mean(GA.zerophase.SUP(c, :, 4, :), 4);
    plot(1000*t, g2, LineWidth=1.2, Color=col(3, :), DisplayName="SUP target, previous target at lag 2");
    plot(1000*t, g4, LineWidth=1.2, Color=col(4, :), DisplayName="SUP target, previous target at lag \geq 4");
    xline(0, ":"); xregion(0, 50, FaceColor=[0.8 0.8 0.8]);
    title(cfg.channels(c) + " – overlap check"); xlim([-200 800]); box on
    if ci == 1, legend(Location="northwest"); end
end
xlabel(tl, "Time (ms)"); ylabel(tl, "Amplitude (\muV)");
if ~isfolder(fullfile(cfg.outputDir, "figures")), mkdir(fullfile(cfg.outputDir, "figures")); end
exportFigure(fig, fullfile(cfg.outputDir, "figures", "early_activity_FzCz.pdf"), ContentType="vector");

% ---------------- helpers ----------------
function [on, isT, lagT] = flashOnsets(mk)
% Flash onsets of the stimulation phases, target flag and, for each flash, the number of flashes
% since the previous flash of the same item (NaN for the first flash of the item in the phase).
starts = find(mk >= 101 & mk <= 109); stops = find(mk == 200);
on = []; isT = false(0, 1); lagT = [];
for r = 1:numel(starts)
    stop = stops(find(stops > starts(r), 1));
    idx = starts(r) + find(mk(starts(r)+1:stop-1) >= 1 & mk(starts(r)+1:stop-1) <= 9);
    items = mk(idx); cue = mk(starts(r)) - 100;
    lag = nan(numel(idx), 1);
    for k = 1:numel(idx)
        prev = find(items(1:k-1) == items(k), 1, "last");
        if ~isempty(prev), lag(k) = k - prev; end
    end
    on = [on; idx]; isT = [isT; items == cue]; lagT = [lagT; lag]; %#ok<AGROW>
end
end

function E = epochs(Y, on, pre, post)
% channels x samples x epochs
E = zeros(size(Y, 1), pre + post, numel(on));
for k = 1:numel(on), E(:, :, k) = Y(:, on(k)-pre:on(k)+post-1); end
end
