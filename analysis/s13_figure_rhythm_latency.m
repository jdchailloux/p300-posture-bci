% S13_FIGURE_RHYTHM_LATENCY  Supplementary figure on the pass-band, the stimulation rhythm and the
% ERP latencies (revision R1: Reviewer 2 comment 2, Reviewer 3 comment 5). Uses the outputs of s12
% (output/filter_rhythm_latency.mat) and the subject-level ERPs of s03 (4-14 Hz) and s10 (0.5-15 Hz).
% (a) Ratio of the EEG power during stimulation to that during the pauses (PO7, PO8, Oz), SIT/SUP.
% (b) Grand-average non-target ERP at PO8 in both bands (postures pooled) with the flash onsets.
% (c, d) Grand-average target - non-target difference, centro-parietal (Cz, Pz) and
%        parieto-occipital (PO7, PO8, Oz) regions, both bands (postures pooled), with the windows
%        of the fractional-area latency.
% (e) Subject-level 50 % fractional-area latencies (0.5-15 Hz), SIT vs SUP.
% Output: output/figures/FigS_rhythm_latency.pdf

cfg = config();
S = load(fullfile(cfg.outputDir, "filter_rhythm_latency.mat"));
E14 = load(fullfile(cfg.outputDir, "erp_subject_level.mat"));
EBB = load(fullfile(cfg.outputDir, "erp_subject_level_broadband.mat"));
labels = E14.labels; ch = @(n) ismember(labels, n);
col.SIT = [0 0.447 0.741]; col.SUP = [0.850 0.325 0.098];
colBB = [0.10 0.10 0.10]; col14 = [0.55 0.55 0.55];
en = char(8211);
set(groot, "defaultAxesFontName", "Helvetica", "defaultTextFontName", "Helvetica");

fig = figure(Color="w", Units="centimeters", Position=[2 2 18 12.5]);
tl = tiledlayout(fig, 2, 3, TileSpacing="compact", Padding="compact");

%% (a) stimulation / pause power ratio
ax = nexttile(tl); hold(ax, "on")
f = S.fpsd; k = f >= 2 & f <= 16; po = ch(["PO7" "PO8" "Oz"]);
R = 10*log10(S.psdStim ./ S.psdRest);                       % subj x posture x chan x freq
xline(ax, S.fStim, "--", Color=[0.4 0.4 0.4]); xline(ax, 2*S.fStim, ":", Color=[0.4 0.4 0.4]);
yline(ax, 0, "-", Color=[0.7 0.7 0.7]);
h = gobjects(1, 2);
for p = 1:2
    Y = squeeze(mean(R(:, p, po, k), 3));                   % subj x freq
    m = mean(Y, 1); s = std(Y, 0, 1) / sqrt(size(Y, 1));
    fill(ax, [f(k)' fliplr(f(k)')], [m + s fliplr(m - s)], col.(cfg.postures(p)), FaceAlpha=0.18, EdgeColor="none");
    h(p) = plot(ax, f(k), m, Color=col.(cfg.postures(p)), LineWidth=1.1);
end
text(ax, S.fStim + 0.25, 2.35, sprintf("%.1f Hz", S.fStim), FontSize=6.5, Color=[0.3 0.3 0.3]);
text(ax, 2*S.fStim + 0.25, 2.35, sprintf("%.1f Hz", 2*S.fStim), FontSize=6.5, Color=[0.3 0.3 0.3]);
ax.XLim = [2 16]; ax.YLim = [-6 3]; styleAx(ax)
xlabel(ax, "Frequency (Hz)"); ylabel(ax, "Stimulation / pause power (dB)")
title(ax, "(a) EEG spectrum, PO7, PO8, Oz", FontSize=7.5, FontWeight="normal")
legend(ax, h, ["SIT" "SUP"], Location="southwest", Box="off", FontSize=6.5)

%% (b) non-target ERP at PO8, both bands, with flash onsets
ax = nexttile(tl); hold(ax, "on")
soa = 1000 / S.fStim;
for k2 = -1:5, xline(ax, k2*soa, "-", Color=[0.85 0.85 0.85], LineWidth=2.5); end
yline(ax, 0, "-", Color=[0.7 0.7 0.7]);
hb = plotGA(ax, 1000*E14.time, squeeze(mean(E14.erpN(:, :, ch("PO8"), :), 2)), col14, "--");
ha = plotGA(ax, 1000*EBB.time, squeeze(mean(EBB.erpN(:, :, ch("PO8"), :), 2)), colBB, "-");
ax.XLim = [-200 800]; ax.YLim = [-1.6 1.6]; ax.XTick = -200:200:800; styleAx(ax)
xlabel(ax, "Time after flash onset (ms)"); ylabel(ax, "Amplitude (\muV)")
title(ax, "(b) Non-target ERP, PO8", FontSize=7.5, FontWeight="normal")
legend(ax, [ha hb], ["0.5" + en + "15 Hz" "4" + en + "14 Hz"], Location="southeast", Box="off", FontSize=6.5)

%% (c, d) target - non-target differences, both bands, with FAL windows
rois = {["Cz" "Pz"], ["PO7" "PO8" "Oz"]};
ttl = ["(c) T " + en + " NT, Cz and Pz", "(d) T " + en + " NT, PO7, PO8, and Oz"];
win = {S.LAT(1).win, [S.LAT(2).win; S.LAT(3).win]};
for r = 1:2
    ax = nexttile(tl); hold(ax, "on")
    yl = 3;
    for w = 1:size(win{r}, 1)
        patch(ax, 1000*win{r}(w, [1 2 2 1]), [-yl -yl yl yl], [0.92 0.92 0.92], EdgeColor="none");
    end
    xline(ax, 0, "-", Color=[0.3 0.3 0.3]); yline(ax, 0, "-", Color=[0.7 0.7 0.7]);
    d14 = squeeze(mean(mean(E14.erpT(:, :, ch(rois{r}), :) - E14.erpN(:, :, ch(rois{r}), :), 3), 2));
    dBB = squeeze(mean(mean(EBB.erpT(:, :, ch(rois{r}), :) - EBB.erpN(:, :, ch(rois{r}), :), 3), 2));
    plotGA(ax, 1000*E14.time, d14, col14, "--");
    plotGA(ax, 1000*EBB.time, dBB, colBB, "-");
    ax.XLim = [-200 800]; ax.YLim = [-yl yl]; ax.XTick = -200:200:800; styleAx(ax)
    xlabel(ax, "Time after flash onset (ms)"); if r == 1, ylabel(ax, "Amplitude (\muV)"); end
    title(ax, ttl(r), FontSize=7.5, FontWeight="normal")
end

%% (e) fractional-area latencies, SIT vs SUP
ax = nexttile(tl, [1 2]); hold(ax, "on")
names = ["Centro-parietal positivity" + newline + "(Cz, Pz)", "Parieto-occipital positivity" + newline + "(PO7, PO8, Oz)", ...
         "Parieto-occipital negativity" + newline + "(PO7, PO8, Oz)"];
for r = 1:3
    L = 1000 * S.LAT(r).fal; x0 = 3*(r - 1);
    plot(ax, [x0 + 1, x0 + 2], L', "-", Color=[0.75 0.75 0.75], LineWidth=0.6);
    scatter(ax, repmat(x0 + 1, size(L, 1), 1), L(:, 1), 14, col.SIT, "filled");
    scatter(ax, repmat(x0 + 2, size(L, 1), 1), L(:, 2), 14, col.SUP, "filled");
    for p = 1:2
        plot(ax, x0 + p + [-0.28 0.28], mean(L(:, p)) * [1 1], "-", Color=col.(cfg.postures(p)), LineWidth=1.8);
    end
    row = S.TL(r, :);
    lbl = sprintf("\\Delta = %+.0f ms [%+.0f, %+.0f]\np = %.2f", row.HL_SUPminusSIT_ms, ...
        row.CI95_lo, row.CI95_hi, row.p_Wilcoxon); lbl = strrep(lbl, "-", char(8722));
    text(ax, x0 + 1.5, 845, lbl, HorizontalAlignment="center", VerticalAlignment="top", FontSize=6.5);
    text(ax, x0 + 1.5, 80, names(r), HorizontalAlignment="center", VerticalAlignment="bottom", FontSize=6.5);
end
ax.XLim = [0.3 8.7]; ax.YLim = [80 850]; ax.XTick = [1 2 4 5 7 8]; ax.XTickLabel = repmat(["SIT" "SUP"], 1, 3);
ax.YTick = 100:100:800; styleAx(ax)
ylabel(ax, "50% fractional-area latency (ms)")
title(ax, "(e) Subject-level latencies, 0.5" + en + "15 Hz (\Delta: SUP " + en + " SIT, Hodges" + en + "Lehmann [95% CI])", ...
    FontSize=7.5, FontWeight="normal")

exportFigure(fig, fullfile(cfg.outputDir, "figures", "FigS_rhythm_latency.pdf"), ContentType="vector");
close(fig)

function h = plotGA(ax, tms, Y, c, ls)
% Grand average (mean +/- SEM over subjects) of Y (subj x time).
m = mean(Y, 1); s = std(Y, 0, 1) / sqrt(size(Y, 1));
fill(ax, [tms fliplr(tms)], [m + s fliplr(m - s)], c, FaceAlpha=0.15, EdgeColor="none");
h = plot(ax, tms, m, ls, Color=c, LineWidth=1.1);
end

function styleAx(ax)
ax.FontSize = 7.5; ax.TickDir = "out"; box(ax, "off"); ax.Layer = "top";
end
