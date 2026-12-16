% S15_FIGURE_S1_TOPO  Supplementary Figure S1 in the topographic layout of Figure 3: grand-average
% target ERPs (4-14 Hz, n = 9, mean +/- SEM) in the sitting and supine postures for the eight
% channels, with the samples showing uncorrected SIT vs SUP differences (paired Wilcoxon signed-rank
% test, p < 0.05) marked in magenta (same test as s03; none survives FDR correction) and the result of
% the cluster-based permutation test of s10 in the legend.
% Output: output/figures/FigS1_SIT_SUP_comparison_topo_9subs.pdf

cfg = config();
E = load(fullfile(cfg.outputDir, "erp_subject_level.mat"));
labels = E.labels; t = E.time; nC = numel(labels);
pDiff = ones(nC, numel(t));
for c = 1:nC
    for k = 1:numel(t)
        pDiff(c, k) = signrank(squeeze(E.erpT(:, 1, c, k)), squeeze(E.erpT(:, 2, c, k)));
    end
end
colS = [0 0.447 0.741]; colU = [0.850 0.325 0.098]; colSig = [0.93 0.62 0.93];
yl = 2.25;
set(groot, "defaultAxesFontName", "Helvetica", "defaultTextFontName", "Helvetica");
slot = dictionary(["Fz" "Cz" "P3" "Pz" "P4" "PO7" "Oz" "PO8"], [2 5 7 8 9 10 11 12]);

fig = figure(Color="w", Units="centimeters", Position=[2 2 17 11]);
tl = tiledlayout(fig, 4, 3, TileSpacing="compact", Padding="compact");
for c = 1:nC
    ax = nexttile(tl, slot(labels(c))); hold(ax, "on")
    sig = pDiff(c, :) < 0.05 & t >= 0;
    e = diff([0 sig 0]); a = find(e == 1); b = find(e == -1) - 1;
    for k = 1:numel(a)
        patch(ax, t([a(k) b(k) b(k) a(k)]) + [-0.002 0.002 0.002 -0.002], [-yl -yl yl yl], colSig, EdgeColor="none");
    end
    band(ax, t, squeeze(E.erpT(:, 1, c, :)), colS);
    band(ax, t, squeeze(E.erpT(:, 2, c, :)), colU);
    xline(ax, 0, "-", Color=[0.3 0.3 0.3]); yline(ax, 0, "-", Color=[0.6 0.6 0.6]);
    ax.XLim = [-0.2 0.8]; ax.YLim = [-yl yl]; ax.XTick = -0.2:0.2:0.8; ax.FontSize = 7.5;
    ax.TickDir = "out"; box(ax, "off"); ax.Layer = "top";
    title(ax, labels(c), FontSize=8.5, FontWeight="bold")
    if labels(c) == "PO7", xlabel(ax, "Time (s)"), ylabel(ax, "Amplitude (\muV)"), end
end
axL = nexttile(tl, 3); hold(axL, "on"); axis(axL, "off")
h = [plot(axL, nan, nan, Color=colS, LineWidth=1.2), plot(axL, nan, nan, Color=colU, LineWidth=1.2), ...
     patch(axL, nan, nan, colSig, EdgeColor="none")];
legend(axL, h, ["Sitting, SIT (mean \pm SEM)" "Supine, SUP (mean \pm SEM)" "SIT vs SUP, uncorrected p < 0.05"], ...
    Location="north", Box="off", FontSize=7);
title(axL, "Target ERPs, n = 9", FontSize=9, FontWeight="bold")
exportFigure(fig, fullfile(cfg.outputDir, "figures", "FigS1_SIT_SUP_comparison_topo_9subs.pdf"), ContentType="vector");
close(fig)

function band(ax, t, Y, col)
% mean +/- SEM across participants (rows of Y)
m = mean(Y, 1); s = std(Y, 0, 1) / sqrt(size(Y, 1));
fill(ax, [t fliplr(t)], [m + s fliplr(m - s)], col, FaceAlpha=0.22, EdgeColor="none");
plot(ax, t, m, Color=col, LineWidth=1.1);
end
