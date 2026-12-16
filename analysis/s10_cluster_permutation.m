% S10_CLUSTER_PERMUTATION  Subject-level cluster-based permutation tests of the ERPs
% (revision R1: Reviewer 2 comment 3; also R2.5, R1.6, R2.2). Replaces the KDE test of s03.
% Data: subject-level ERPs of the nine valid participants.
%   * 4-14 Hz: output/erp_subject_level.mat from s03 (FieldTrip pre-processing of the paper).
%   * 0.5-15 Hz sensitivity analysis: continuous zero-phase 4th-order Butterworth low-pass at
%     15 Hz (the amplifier high-pass is 0.5 Hz), epochs -0.2..0.8 s, baseline -0.2..0 s, same
%     amplitude rejection as the BCI pipeline (peak-to-peak > 200 uV or SD > 50 uV).
% Tests (0-0.8 s, 8 channels x 205 samples, src/clusterPermPaired.m, exact 2^9 = 512 sign
% flips, cluster-forming threshold two-sided p < 0.05, cluster mass = sum of t, alpha = 0.05):
%   (1) target vs non-target in each posture;
%   (2) posture x stimulus interaction: (T - NT)_SUP vs (T - NT)_SIT;
%   (3) target ERP, SUP vs SIT.
% A priori windows at PO8 (130-200, 200-270, 270-340 ms; Section 2.6): T - NT mean amplitude,
% Wilcoxon signed-rank test, Holm correction over the 6 tests.
% Outputs: output/cluster_permutation.csv, output/po8_windows_TminusNT.csv,
%   output/erp_subject_level_broadband.mat, output/figures/{SIT,SUP}_topo_9subs_cluster.pdf,
%   output/figures/cluster_tmaps_4-14Hz.pdf, output/figures/cluster_tmaps_0.5-15Hz.pdf,
%   output/figures/PO8_TvsNT_9subs.pdf

cfg = config();
figDir = fullfile(cfg.outputDir, "figures");
E14 = load(fullfile(cfg.outputDir, "erp_subject_level.mat"));
labels = E14.labels;   % Fz Cz P3 Pz P4 PO7 PO8 Oz

% channel neighbourhood (nearest neighbours of the 10-20 layout)
pairs = ["Fz" "Cz"; "Cz" "P3"; "Cz" "Pz"; "Cz" "P4"; "P3" "Pz"; "Pz" "P4"; "P3" "PO7"; ...
         "P4" "PO8"; "Pz" "Oz"; "PO7" "Oz"; "PO8" "Oz"];
adj = false(numel(labels));
for i = 1:size(pairs, 1)
    a = labels == pairs(i, 1); b = labels == pairs(i, 2); adj(a, b) = true; adj(b, a) = true;
end

%% broadband subject-level ERPs
bbFile = fullfile(cfg.outputDir, "erp_subject_level_broadband.mat");
if isfile(bbFile)
    EBB = load(bbFile);
else
    EBB = broadbandERPs(cfg); EBB.labels = labels;
    save(bbFile, "-struct", "EBB");
end
assert(isequal(EBB.labels, labels))

%% cluster tests
bands = struct("name", {"4-14 Hz", "0.5-15 Hz"}, "E", {E14, EBB});
rows = {}; RES = struct();
for b = 1:2
    E = bands(b).E; post = E.time >= 0; tp = E.time(post);
    D = struct();
    D.SIT = squeeze(E.erpT(:, 1, :, post) - E.erpN(:, 1, :, post));
    D.SUP = squeeze(E.erpT(:, 2, :, post) - E.erpN(:, 2, :, post));
    D.interaction = D.SUP - D.SIT;
    D.target_SUPvsSIT = squeeze(E.erpT(:, 2, :, post) - E.erpT(:, 1, :, post));
    for tname = string(fieldnames(D))'
        R = clusterPermPaired(D.(tname), adj);
        R.time = tp; RES(b).(tname) = R;
        fprintf("\n[%s] %s: %d clusters, %d significant\n", bands(b).name, tname, height(R.clusters), nnz(R.clusters.p < 0.05));
        for c = 1:height(R.clusters)
            r = R.clusters(c, :);
            rows(end+1, :) = {bands(b).name, tname, r.sign, r.mass, r.p, strjoin(labels(r.channels{1}), " "), ...
                round(1000*tp(r.tStart)), round(1000*tp(r.tEnd))}; %#ok<SAGROW>
            if c <= 6 || r.p < 0.05
                fprintf("  %+d  mass %7.1f  p = %.3f  %-26s %4.0f-%4.0f ms\n", r.sign, r.mass, r.p, ...
                    strjoin(labels(r.channels{1}), " "), 1000*tp(r.tStart), 1000*tp(r.tEnd));
            end
        end
    end
end
C = cell2table(rows, VariableNames=["Band" "Test" "Sign" "Mass" "p" "Channels" "Start_ms" "End_ms"]);
writetable(C, fullfile(cfg.outputDir, "cluster_permutation.csv"));
fprintf("\nMinimum attainable cluster p-value with exact sign flips: %.4f\n", 2/RES(1).SIT.nPerm);

%% a priori PO8 windows (T - NT)
win = [130 200; 200 270; 270 340] / 1000; c8 = labels == "PO8";
wr = {};
for p = 1:2
    for k = 1:3
        m = E14.time >= win(k, 1) & E14.time <= win(k, 2);
        v = mean(squeeze(E14.erpT(:, p, c8, m) - E14.erpN(:, p, c8, m)), 2);
        wr(end+1, :) = {cfg.postures(p), sprintf("%d-%d ms", 1000*win(k, :)), mean(v), std(v), sum(sign(v) == sign(mean(v))), signrank(v)}; %#ok<SAGROW>
    end
end
W = cell2table(wr, VariableNames=["Posture" "Window" "MeanTminusNT_uV" "SD_uV" "nSameSign" "p"]);
[~, ord] = sort(W.p); padj = zeros(height(W), 1); m = height(W);
padj(ord) = min(1, cummax((m - (0:m-1)') .* W.p(ord)));
W.pHolm = padj;
writetable(W, fullfile(cfg.outputDir, "po8_windows_TminusNT.csv"));
disp(W)

%% figures
colT = [0 0.447 0.741]; colN = [0.850 0.325 0.098];
colPos = [0.78 0.90 0.70]; colNeg = [0.99 0.84 0.70];
set(groot, "defaultAxesFontName", "Helvetica", "defaultTextFontName", "Helvetica");

% Figure 3 (revised): target vs non-target, 8 channels, significant T-NT clusters shaded
E = E14; yl = 2.25;
slot = dictionary(["Fz" "Cz" "P3" "Pz" "P4" "PO7" "Oz" "PO8"], [2 5 7 8 9 10 11 12]);
for p = 1:2
    P = cfg.postures(p); R = RES(1).(P);
    fig = figure(Color="w", Units="centimeters", Position=[2 2 17 11]);
    tl = tiledlayout(fig, 4, 3, TileSpacing="compact", Padding="compact");
    for c = 1:numel(labels)
        ax = nexttile(tl, slot(labels(c))); hold(ax, "on")
        sig = zeros(size(E.time)); sig(E.time >= 0) = R.sigMask(c, :);
        shadeMask(ax, E.time, sig, yl, colPos, colNeg)
        band(ax, E.time, squeeze(E.erpN(:, p, c, :)), colN);
        band(ax, E.time, squeeze(E.erpT(:, p, c, :)), colT);
        styleERP(ax, yl, labels(c))
        if labels(c) == "PO7", xlabel(ax, "Time (s)"), ylabel(ax, "Amplitude (\muV)"), end
    end
    axL = nexttile(tl, 3); hold(axL, "on"); axis(axL, "off")
    h = [plot(axL, nan, nan, Color=colT, LineWidth=1.2), plot(axL, nan, nan, Color=colN, LineWidth=1.2), ...
        patch(axL, nan, nan, colPos, EdgeColor="none"), patch(axL, nan, nan, colNeg, EdgeColor="none")];
    legend(axL, h, ["Target (mean \pm SEM)" "Non-target (mean \pm SEM)" "Cluster T > NT (p < 0.05)" ...
        "Cluster T < NT (p < 0.05)"], Location="north", Box="off", FontSize=7);
    pn = ["Sitting (SIT)" "Supine (SUP)"]; title(axL, pn(p) + ", n = 9", FontSize=9, FontWeight="bold")
    exportFigure(fig, fullfile(figDir, P + "_topo_9subs_cluster.pdf"), ContentType="vector");
    close(fig)
end

% Figure 4 (revised) and Supplementary figure: t-maps with significant clusters
for b = 1:2
    tests = ["SIT" "SUP" "interaction"];
    ttl = ["(a) SIT: target - non-target" "(b) SUP: target - non-target" "(c) Interaction: (T - NT in SUP) - (T - NT in SIT)"];
    fig = figure(Color="w", Units="centimeters", Position=[2 2 17 15]);
    tl = tiledlayout(fig, 3, 1, TileSpacing="compact", Padding="compact");
    order = [1 2 3 4 5 6 8 7];   % Fz Cz P3 Pz P4 PO7 Oz PO8 (anterior to posterior)
    for k = 1:3
        R = RES(b).(tests(k)); ax = nexttile(tl); hold(ax, "on")
        tms = 1000*R.time;
        imagesc(ax, tms, 1:8, R.t(order, :)); clim(ax, [-6 6]); colormap(ax, divMap());
        fade = image(ax, tms, 1:8, ones(8, numel(tms), 3)); fade.AlphaData = 0.6*(R.sigMask(order, :) == 0);
        outline(ax, tms, R.sigMask(order, :))
        ax.YDir = "reverse"; ax.YTick = 1:8; ax.YTickLabel = labels(order); ax.FontSize = 8;
        ax.XLim = [0 800]; ax.YLim = [0.5 8.5]; ax.TickDir = "out"; box(ax, "on"); ax.Layer = "top";
        title(ax, ttl(k), FontWeight="normal", FontSize=9, HorizontalAlignment="left", Units="normalized", Position=[0 1.01 0]);
        nSig = nnz(R.clusters.p < 0.05);
        if nSig == 0
            txt = sprintf("no significant cluster (smallest p = %.2f)", min(R.clusters.p));
        else
            txt = sprintf("%d significant cluster%s", nSig, repmat("s", 1, nSig > 1));
        end
        text(ax, 795, 0.6, txt, HorizontalAlignment="right", VerticalAlignment="top", FontSize=7, BackgroundColor="w", Margin=1);
        if k == 3, xlabel(ax, "Time after flash onset (ms)"), end
    end
    cb = colorbar(ax); cb.Layout.Tile = "east"; cb.Label.String = "t (8 df)"; cb.FontSize = 8;
    title(tl, "Cluster-based permutation tests, " + bands(b).name + " (n = 9; non-significant samples faded)", FontSize=9)
    exportFigure(fig, fullfile(figDir, "cluster_tmaps_" + strrep(bands(b).name, " ", "") + ".pdf"), ContentType="vector");
    close(fig)
end

% Figure 5 (revised): PO8, target vs non-target, both postures
fig = figure(Color="w", Units="centimeters", Position=[2 2 17 6.5]);
tl = tiledlayout(fig, 1, 2, TileSpacing="compact", Padding="compact");
for p = 1:2
    ax = nexttile(tl); hold(ax, "on"); R = RES(1).(cfg.postures(p));
    sig = zeros(size(E14.time)); sig(E14.time >= 0) = R.sigMask(c8, :);
    shadeMask(ax, E14.time, sig, 2.5, colPos, colNeg)
    r = W(W.Posture == cfg.postures(p), :);
    for k = 1:3   % windows of the three main components (posture comparison, Section 2.6): grey bars
        patch(ax, win(k, [1 2 2 1]) + [0.004 -0.004 -0.004 0.004], [2.15 2.15 2.3 2.3], [0.55 0.55 0.55], EdgeColor="none");
    end
    hN = band(ax, E14.time, squeeze(E14.erpN(:, p, c8, :)), colN);
    hT = band(ax, E14.time, squeeze(E14.erpT(:, p, c8, :)), colT);
    styleERP(ax, 2.5, "")
    pt = ["(a) PO8, sitting (SIT)" "(b) PO8, supine (SUP)"]; title(ax, pt(p), FontWeight="normal", FontSize=9)
    xlabel(ax, "Time (s)"); if p == 1, ylabel(ax, "Amplitude (\muV)"); end
    if p == 2, legend(ax, [hT hN], ["Target" "Non-target"], Location="southeast", Box="off", FontSize=7); end
end
exportFigure(fig, fullfile(figDir, "PO8_TvsNT_9subs.pdf"), ContentType="vector");
close(fig)

% ---------------- helpers ----------------
function E = broadbandERPs(cfg)
fs = cfg.fs; pre = round(0.2*fs); post = round(0.8*fs); t = (-pre:post-1) / fs;
[bL, aL] = butter(4, 15/(fs/2));
for si = 1:numel(cfg.validSubs)
    for p = 1:2
        rec = loadRecording(cfg, cfg.validSubs(si), cfg.postures(p), "training");
        X = rec.eeg'; X = X - mean(X, 2); Y = filtfilt(bL, aL, X')';
        mk = rec.marker; starts = find(mk >= 101 & mk <= 109); stops = find(mk == 200);
        on = []; isT = [];
        for r = 1:numel(starts)
            stop = stops(find(stops > starts(r), 1));
            idx = starts(r) + find(mk(starts(r)+1:stop-1) >= 1 & mk(starts(r)+1:stop-1) <= 9);
            on = [on; idx]; isT = [isT; mk(idx) == mk(starts(r)) - 100]; %#ok<AGROW>
        end
        ok = on - pre >= 1 & on + post - 1 <= size(X, 2); on = on(ok); isT = logical(isT(ok));
        Ep = zeros(8, pre + post, numel(on)); Rw = Ep;
        for k = 1:numel(on)
            Ep(:, :, k) = Y(:, on(k)-pre:on(k)+post-1); Rw(:, :, k) = X(:, on(k)-pre:on(k)+post-1);
        end
        keep = squeeze(all(max(Rw, [], 2) - min(Rw, [], 2) <= 200 & std(Rw, 0, 2) <= 50, 1));
        Ep = Ep - mean(Ep(:, t < 0, :), 2);
        E.erpT(si, p, :, :) = mean(Ep(:, :, keep & isT), 3);
        E.erpN(si, p, :, :) = mean(Ep(:, :, keep & ~isT), 3);
    end
end
E.time = t; E.subjects = cfg.validSubs; E.postures = cfg.postures;
end

function h = band(ax, t, Y, col)
% mean +/- SEM across participants (rows of Y)
m = mean(Y, 1); s = std(Y, 0, 1) / sqrt(size(Y, 1));
fill(ax, [t fliplr(t)], [m + s fliplr(m - s)], col, FaceAlpha=0.22, EdgeColor="none");
h = plot(ax, t, m, Color=col, LineWidth=1.1);
end

function shadeMask(ax, t, sig, yl, colPos, colNeg)
for s = [1 -1]
    d = diff([0 sig == s 0]); on = find(d == 1); off = find(d == -1) - 1;
    for k = 1:numel(on)
        x1 = t(on(k)); x2 = t(off(k));
        patch(ax, [x1 x2 x2 x1], [-yl -yl yl yl], (s == 1)*colPos + (s == -1)*colNeg, EdgeColor="none");
    end
end
end

function styleERP(ax, yl, ttl)
xline(ax, 0, "-", Color=[0.3 0.3 0.3]); yline(ax, 0, "-", Color=[0.6 0.6 0.6]);
ax.XLim = [-0.2 0.8]; ax.YLim = [-yl yl]; ax.FontSize = 7.5; ax.TickDir = "out"; box(ax, "off");
ax.XTick = -0.2:0.2:0.8;
if strlength(ttl) > 0, title(ax, ttl, FontSize=8.5, FontWeight="bold"); end
end

function outline(ax, t, M)
% black outline around each run of significant samples, per channel row
dt = mean(diff(t));
for r = 1:size(M, 1)
    d = diff([0 M(r, :) ~= 0 0]); on = find(d == 1); off = find(d == -1) - 1;
    for k = 1:numel(on)
        rectangle(ax, Position=[t(on(k)) - dt/2, r - 0.5, t(off(k)) - t(on(k)) + dt, 1], EdgeColor=[0.15 0.15 0.15], LineWidth=0.5);
    end
end
end

function cmap = divMap()
n = 128; b = [0.13 0.40 0.67]; w = [1 1 1]; r = [0.70 0.09 0.17];
cmap = [interp1([0 1], [b; w], linspace(0, 1, n)); interp1([0 1], [w; r], linspace(0, 1, n))];
end
