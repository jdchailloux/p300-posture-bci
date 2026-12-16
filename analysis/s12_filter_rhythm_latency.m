% S12_FILTER_RHYTHM_LATENCY  Pass-band, stimulation rhythm and ERP latencies
% (revision R1: Reviewer 2 comment 2 and Reviewer 3 comment 5).
% Nine valid participants, offline training recordings.
%  (1) Stimulation rhythm. Power spectral density (Welch, 4-s Hann windows, 50 % overlap) of the
%      continuous EEG (0.5 Hz amplifier high-pass; only the mean is removed) during the 30-s
%      stimulation periods (from 1 s after run start to 1 s before its end) and during the
%      inter-run pauses (from 1 s after the end of a run to the start of the next one). The SNR
%      at the stimulation frequency is the power at that bin divided by the mean power of the
%      bins 0.75-2 Hz away on both sides. Stimulation vs pause and SIT vs SUP: Wilcoxon.
%      Flash markers: inter-flash intervals (SOA) are reported, because the markers are written
%      in blocks of 8 samples (31.25 ms) of the acquisition software.
%  (2) Amplitude of the stimulation-rate component in the subject-level ERPs: least-squares fit
%      of a sinusoid at the mean flash rate over the whole epoch (-0.2..0.8 s), 4-14 Hz
%      (erp_subject_level.mat, s03) and 0.5-15 Hz (erp_subject_level_broadband.mat, s10) ERPs.
%  (3) Latencies (0.5-15 Hz). Target - non-target difference waves averaged over two regions
%      of interest (centro-parietal: Cz, Pz; parieto-occipital: PO7, PO8, Oz). Measurement
%      windows are defined on the grand average collapsed across postures (contiguous interval
%      around the extremum with the same polarity), so they are unbiased for the posture
%      comparison. In each window the 50 % fractional-area latency (FAL) of the positive (or
%      negative) area is computed per participant; SIT vs SUP: Wilcoxon signed-rank test with
%      Hodges-Lehmann estimate and 95 % CI (src/pairedStats.m) and, as a robustness check, the
%      jackknife test of Ulrich & Miller (2001) (t_c = t/(n-1)).
%      Peak latencies of the three PO8 components of the paper (4-14 Hz target - non-target
%      difference; 130-200 ms positive, 200-270 ms negative, 270-340 ms positive).
%  (4) Rejection rate of the BCI amplitude criterion with the 0.5-15 Hz pre-processing.
% Outputs: output/stim_rhythm_psd.csv, output/erp_latencies.csv, output/erp_rhythm_amplitude.csv,
%   output/filter_rhythm_latency.mat, output/figures/FigS_rhythm_latency.pdf

cfg = config();
figDir = fullfile(cfg.outputDir, "figures");
fs = cfg.fs; subs = cfg.validSubs; nS = numel(subs); P = cfg.postures;
E14 = load(fullfile(cfg.outputDir, "erp_subject_level.mat"));
EBB = load(fullfile(cfg.outputDir, "erp_subject_level_broadband.mat"));
labels = E14.labels; ch = @(n) find(ismember(labels, n));

%% (1) continuous PSD: stimulation vs pause; SOA of the flash markers; rejection rate
win = 4*fs; [~, fpsd] = pwelch(zeros(win, 1), hann(win), win/2, win, fs);
psdStim = zeros(nS, 2, 8, numel(fpsd)); psdRest = psdStim;
soa = []; rej = zeros(nS, 2); nEp = zeros(nS, 2);
pre = round(0.2*fs); post = round(0.8*fs);
for s = 1:nS
    for p = 1:2
        rec = loadRecording(cfg, subs(s), P(p), "training");
        X = rec.eeg - mean(rec.eeg, 1); mk = rec.marker;
        starts = find(mk >= 101 & mk <= 109); stops = find(mk == 200);
        segS = {}; segR = {};
        fl = find(mk >= 1 & mk <= 9);
        for r = 1:numel(starts)
            stop = stops(find(stops > starts(r), 1));
            segS{end+1} = X(starts(r)+fs : stop-fs, :); %#ok<SAGROW>
            nxt = starts(find(starts > stop, 1));
            if isempty(nxt), nxt = min(size(X, 1), stop + 10*fs); end
            if nxt - (stop + fs) >= win, segR{end+1} = X(stop+fs : nxt-1, :); end %#ok<SAGROW>
            f = fl(fl > starts(r) & fl < stop); soa = [soa; diff(f)]; %#ok<AGROW>
        end
        if starts(1) - 1 >= win, segR{end+1} = X(1:starts(1)-1, :); end %#ok<SAGROW>
        psdStim(s, p, :, :) = welchSegs(segS, win, fs)';
        psdRest(s, p, :, :) = welchSegs(segR, win, fs)';
        % BCI amplitude rejection on raw epochs (as in s10, broadband pipeline)
        on = fl(fl - pre >= 1 & fl + post - 1 <= size(X, 1));
        keep = false(numel(on), 1);
        for k = 1:numel(on)
            R = X(on(k)-pre:on(k)+post-1, :);
            keep(k) = all(max(R) - min(R) <= 200 & std(R) <= 50);
        end
        nEp(s, p) = numel(on); rej(s, p) = mean(~keep);
    end
end
soaMs = soa * 1000 / fs;
fStim = fs / mean(soa);
[u, ~, j] = unique(round(soaMs, 2)); soaTab = table(u, accumarray(j, 1) / numel(soa) * 100, ...
    VariableNames=["SOA_ms" "Percent"]);
fprintf("Flash markers: mean SOA %.1f ms (%.3f Hz)\n", mean(soaMs), fStim); disp(soaTab)
fprintf("BCI amplitude rejection, 0.5-15 Hz pipeline: SIT %.2f%%, SUP %.2f%% (overall %.2f%%)\n", ...
    100*mean(rej(:, 1)), 100*mean(rej(:, 2)), 100*sum(rej(:).*nEp(:))/sum(nEp(:)));

% Stimulation-related power: ratio stimulation/pause (dB) at the flash rate (f1) and at its
% second harmonic (f2), minus the mean ratio of the bins 0.75-2 Hz away (i.e., a spectral peak
% of the stimulation/pause ratio at the flash rate, removing broadband changes such as alpha).
[~, k1] = min(abs(fpsd - fStim)); [~, k2] = min(abs(fpsd - 2*fStim));
nb = @(k) find(abs(fpsd - fpsd(k)) >= 0.75 & abs(fpsd - fpsd(k)) <= 2);
Rdb = 10*log10(psdStim ./ psdRest);                      % subj x posture x chan x freq
pkdb = @(k) Rdb(:, :, :, k) - mean(Rdb(:, :, :, nb(k)), 4);
pk1 = pkdb(k1); pk2 = pkdb(k2);
po = ch(["PO7" "PO8" "Oz"]);
rowsP = {};
for c = [1:8 0]
    if c == 0, cc = po; nm = "PO7-PO8-Oz"; else, cc = c; nm = labels(c); end
    a1 = mean(pk1(:, :, cc), 3); a2 = mean(pk2(:, :, cc), 3);   % subj x posture
    rowsP(end+1, :) = {nm, median(a1(:, 1)), signrank(a1(:, 1)), median(a1(:, 2)), signrank(a1(:, 2)), ...
        signrank(mean(a1, 2)), signrank(a1(:, 1), a1(:, 2)), median(mean(a2, 2)), signrank(mean(a2, 2))}; %#ok<SAGROW>
end
TP = cell2table(rowsP, VariableNames=["Channel" "f1_peak_dB_SIT" "p_SIT" "f1_peak_dB_SUP" "p_SUP" ...
    "p_both" "p_SITvsSUP" "f2_peak_dB_both" "p_f2_both"]);
writetable(TP, fullfile(cfg.outputDir, "stim_rhythm_psd.csv"));
fprintf("Flash rate bin %.2f Hz, harmonic bin %.2f Hz\n", fpsd(k1), fpsd(k2)); disp(TP)

%% (2) stimulation-rate component in the ERPs (sine fit over -0.2..0.8 s)
rowsA = {}; AMP = struct();
bands = struct("name", {"4-14 Hz", "0.5-15 Hz"}, "E", {E14, EBB});
for bi = 1:2
    E = bands(bi).E; t = E.time(:);
    M = [cos(2*pi*fStim*t) sin(2*pi*fStim*t) ones(size(t))];
    A = zeros(nS, 2, 2, 8);   % subject x posture x class (T, NT) x channel
    for s = 1:nS, for p = 1:2, for c = 1:8
        bT = M \ squeeze(E.erpT(s, p, c, :)); bN = M \ squeeze(E.erpN(s, p, c, :));
        A(s, p, 1, c) = hypot(bT(1), bT(2)); A(s, p, 2, c) = hypot(bN(1), bN(2));
    end, end, end
    AMP.(matlab.lang.makeValidName(bands(bi).name)) = A;
    for c = [ch("Fz") ch("Cz") ch("Pz") ch("PO8") ch("Oz")]
        nt = squeeze(A(:, :, 2, c)); tg = squeeze(A(:, :, 1, c));
        rowsA(end+1, :) = {bands(bi).name, labels(c), median(nt(:, 1)), median(nt(:, 2)), signrank(nt(:, 1), nt(:, 2)), ...
            median(tg(:, 1)), median(tg(:, 2)), signrank(tg(:, 1), tg(:, 2)), ...
            signrank(mean(tg, 2), mean(nt, 2))}; %#ok<SAGROW>
    end
end
TA = cell2table(rowsA, VariableNames=["Band" "Channel" "NT_SIT_uV" "NT_SUP_uV" "p_NT_SITvsSUP" ...
    "T_SIT_uV" "T_SUP_uV" "p_T_SITvsSUP" "p_TvsNT"]);
writetable(TA, fullfile(cfg.outputDir, "erp_rhythm_amplitude.csv")); disp(TA)

%% (3) latencies
t = EBB.time(:)'; dBB = EBB.erpT - EBB.erpN;            % subj x posture x chan x time
rois = struct("name", {"Centro-parietal positivity", "Parieto-occipital positivity", "Parieto-occipital negativity"}, ...
    "chans", {["Cz" "Pz"], ["PO7" "PO8" "Oz"], ["PO7" "PO8" "Oz"]}, "sgn", {1, 1, -1}, ...
    "search", {[0.15 0.40], [0.25 0.42], [0.40 0.75]});
rowsL = {}; LAT = struct();
for r = 1:numel(rois)
    W = squeeze(mean(dBB(:, :, ch(rois(r).chans), :), 3));   % subj x posture x time
    ga = rois(r).sgn * squeeze(mean(mean(W, 1), 2))';       % collapsed localizer
    sIdx = find(t >= rois(r).search(1) & t <= rois(r).search(2));
    [~, m] = max(ga(sIdx)); m = sIdx(m);
    a = m; while a > 1 && ga(a-1) > 0, a = a - 1; end
    b = m; while b < numel(t) && ga(b+1) > 0, b = b + 1; end
    w = [t(a) t(b)];
    fal = zeros(nS, 2); pk = fal;
    for s = 1:nS, for p = 1:2
        y = rois(r).sgn * squeeze(W(s, p, :))';
        fal(s, p) = fracArea(t, y, w, 0.5); pk(s, p) = peakLat(t, y, w);
    end, end
    st = pairedStats(1000*fal(:, 2), 1000*fal(:, 1));       % SUP - SIT (ms)
    jk = jackknifeFAL(t, rois(r).sgn * W, w);
    rowsL(end+1, :) = {rois(r).name, strjoin(rois(r).chans, "/"), "0.5-15 Hz", "FAL50", round(1000*w(1)), round(1000*w(2)), ...
        mean(1000*fal(:, 1)), std(1000*fal(:, 1)), mean(1000*fal(:, 2)), std(1000*fal(:, 2)), ...
        st.HL, st.HLci95(1), st.HLci95(2), st.p, jk.diff, jk.tc, jk.p}; %#ok<SAGROW>
    LAT(r).name = rois(r).name; LAT(r).win = w; LAT(r).fal = fal; LAT(r).peak = pk; LAT(r).W = W;
end
% PO8 components, 4-14 Hz, peak latency of the target - non-target difference
d14 = squeeze(E14.erpT(:, :, ch("PO8"), :) - E14.erpN(:, :, ch("PO8"), :)); t14 = E14.time(:)';
comp = struct("name", {"PO8 positive (~160 ms)", "PO8 negative (~230 ms)", "PO8 positive (~300 ms)"}, ...
    "win", {[0.13 0.20], [0.20 0.27], [0.27 0.34]}, "sgn", {1, -1, 1});
for k = 1:3
    pk = zeros(nS, 2);
    for s = 1:nS, for p = 1:2
        pk(s, p) = peakLat(t14, comp(k).sgn * squeeze(d14(s, p, :))', comp(k).win);
    end, end
    st = pairedStats(1000*pk(:, 2), 1000*pk(:, 1));
    rowsL(end+1, :) = {comp(k).name, "PO8", "4-14 Hz", "peak", round(1000*comp(k).win(1)), round(1000*comp(k).win(2)), ...
        mean(1000*pk(:, 1)), std(1000*pk(:, 1)), mean(1000*pk(:, 2)), std(1000*pk(:, 2)), ...
        st.HL, st.HLci95(1), st.HLci95(2), st.p, NaN, NaN, NaN}; %#ok<SAGROW>
    LAT(3+k).name = comp(k).name; LAT(3+k).win = comp(k).win; LAT(3+k).peak = pk;
end
TL = cell2table(rowsL, VariableNames=["Component" "Channels" "Band" "Measure" "WinStart_ms" "WinEnd_ms" ...
    "SIT_mean_ms" "SIT_sd_ms" "SUP_mean_ms" "SUP_sd_ms" "HL_SUPminusSIT_ms" "CI95_lo" "CI95_hi" "p_Wilcoxon" ...
    "Jackknife_diff_ms" "Jackknife_tc" "Jackknife_p"]);
writetable(TL, fullfile(cfg.outputDir, "erp_latencies.csv")); disp(TL)

save(fullfile(cfg.outputDir, "filter_rhythm_latency.mat"), "fpsd", "psdStim", "psdRest", "fStim", "soaTab", ...
    "rej", "nEp", "AMP", "LAT", "TL", "TP", "TA")

% ---------------- helpers ----------------
function S = welchSegs(segs, win, fs)
% Welch PSD averaged over segments, weighted by the number of windows of each segment.
acc = 0; nw = 0;
for i = 1:numel(segs)
    x = segs{i}; if size(x, 1) < win, continue, end
    k = floor((size(x, 1) - win) / (win/2)) + 1;
    acc = acc + k * pwelch(x, hann(win), win/2, win, fs); nw = nw + k;
end
S = acc / nw;   % freq x channel
end

function L = fracArea(t, y, w, frac)
% Fractional-area latency of the positive area of y within window w (linear interpolation).
i = t >= w(1) & t <= w(2); tt = t(i); yy = max(y(i), 0);
if all(yy == 0), L = NaN; return, end
c = cumtrapz(tt, yy); c = c / c(end);
k = find(c >= frac, 1);
if k == 1, L = tt(1); else, L = interp1(c(k-1:k), tt(k-1:k), frac); end
end

function L = peakLat(t, y, w)
% Latency of the largest local maximum of y within window w (window maximum if none).
i = find(t >= w(1) & t <= w(2)); yy = y(i);
lm = find(islocalmax(yy));
if isempty(lm), [~, k] = max(yy); else, [~, j] = max(yy(lm)); k = lm(j); end
L = t(i(k));
end

function R = jackknifeFAL(t, W, w)
% Jackknife test of the SUP - SIT FAL difference (Ulrich & Miller 2001). W: subj x posture x time.
n = size(W, 1); dj = zeros(n, 1);
for k = 1:n
    o = setdiff(1:n, k);
    dj(k) = fracArea(t, squeeze(mean(W(o, 2, :), 1))', w, 0.5) - fracArea(t, squeeze(mean(W(o, 1, :), 1))', w, 0.5);
end
D = fracArea(t, squeeze(mean(W(:, 2, :), 1))', w, 0.5) - fracArea(t, squeeze(mean(W(:, 1, :), 1))', w, 0.5);
se = sqrt((n - 1) / n * sum((dj - mean(dj)).^2));
R.diff = 1000 * D; R.tc = D / se; R.p = 2 * tcdf(-abs(R.tc), n - 1);
end
