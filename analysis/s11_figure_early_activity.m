% S11_FIGURE_EARLY_ACTIVITY  Supplementary figure on the early (0-50 ms) fronto-central activity
% (revision R1: Reviewer 2 comment 5, Reviewer 1 comment 6). Uses the subject-level ERPs saved by
% s09 (output/early_activity_GA.mat) and the per-participant 0-50 ms means (output/early_activity.csv).
% Rows: Fz, Cz. Columns: (a) zero-phase 4-14 Hz FIR (pipeline of the article); (b) the same after
% removal of the ICs flagged by ICLabel; (c) causal 4-14 Hz Butterworth; (d) causal 0.5-15 Hz.
% Curves: target - non-target difference, mean +/- SEM over the nine participants, SIT and SUP.
% Each panel reports the 0-50 ms mean difference and the Wilcoxon signed-rank p-value vs. 0.
% Output: output/figures/FigS_early_activity_FzCz.pdf

cfg = config();
G = load(fullfile(cfg.outputDir, "early_activity_GA.mat"));
T = readtable(fullfile(cfg.outputDir, "early_activity.csv"), TextType="string");
variants = ["zerophase" "zerophase_ICA" "causal" "causal_broad"];
heads = ["(a) Zero-phase 4" + char(8211) + "14 Hz (article)", "(b) As (a) + ICA cleaning", ...
         "(c) Causal 4" + char(8211) + "14 Hz", "(d) Causal 0.5" + char(8211) + "15 Hz"];
chans = ["Fz" "Cz"];
col.SIT = [0 0.447 0.741]; col.SUP = [0.850 0.325 0.098];
tms = 1000*G.t;
yls = zeros(1, 4);   % common symmetric y-limit per column (both channels, both postures)
for vi = 1:4
    for P = cfg.postures
        Y = squeeze(G.GA.(variants(vi)).(P)(ismember(cfg.channels, chans), :, 1, :) - G.GA.(variants(vi)).(P)(ismember(cfg.channels, chans), :, 2, :));
        m = mean(Y, 3); s = std(Y, 0, 3) / sqrt(size(Y, 3));
        yls(vi) = max(yls(vi), max(abs([m(:) + s(:); m(:) - s(:)])));
    end
end
yls = ceil(1.45 * yls * 10) / 10;
set(groot, "defaultAxesFontName", "Helvetica", "defaultTextFontName", "Helvetica");

fig = figure(Color="w", Units="centimeters", Position=[2 2 18 9.5]);
tl = tiledlayout(fig, 2, 4, TileSpacing="compact", Padding="compact");
h = gobjects(1, 2);
for ci = 1:2
    c = find(cfg.channels == chans(ci));
    for vi = 1:4
        ax = nexttile(tl); hold(ax, "on"); yl = yls(vi);
        patch(ax, [0 50 50 0], [-yl -yl yl yl], [0.88 0.88 0.88], EdgeColor="none");
        xline(ax, 0, "-", Color=[0.3 0.3 0.3]); yline(ax, 0, "-", Color=[0.65 0.65 0.65]);
        lines = strings(0);
        for pi = 1:2
            P = cfg.postures(pi);
            Y = squeeze(G.GA.(variants(vi)).(P)(c, :, 1, :) - G.GA.(variants(vi)).(P)(c, :, 2, :))';   % subj x time
            m = mean(Y, 1); s = std(Y, 0, 1) / sqrt(size(Y, 1));
            fill(ax, [tms fliplr(tms)], [m + s fliplr(m - s)], col.(P), FaceAlpha=0.2, EdgeColor="none");
            h(pi) = plot(ax, tms, m, Color=col.(P), LineWidth=1.1);
            v = T.TminusNT_0_50(T.Variant == variants(vi) & T.Posture == P & T.Channel == chans(ci));
            lines(end+1) = sprintf("%s: %+.2f \\muV, p = %.3f", P, mean(v), signrank(v)); %#ok<SAGROW>
        end
        text(ax, 790, -yl + 0.04, lines, HorizontalAlignment="right", VerticalAlignment="bottom", FontSize=6.5, BackgroundColor="w", Margin=0.5);
        ax.XLim = [-200 800]; ax.YLim = [-yl yl]; ax.XTick = -200:200:800; ax.FontSize = 7.5;
        ax.TickDir = "out"; box(ax, "off"); ax.Layer = "top";
        if ci == 1   % raised so that the title does not touch the top y tick label
            th = title(ax, heads(vi), FontSize=7.5, FontWeight="normal");
            th.Units = "normalized"; th.Position(2) = th.Position(2) + 0.05;
        end
        if vi == 1, ylabel(ax, chans(ci) + ": T " + char(8211) + " NT (\muV)", FontWeight="bold"); end
        if ci == 2, xlabel(ax, "Time after flash onset (ms)"); end
    end
end
lg = legend(h, ["Sitting (SIT)" "Supine (SUP)"], Orientation="horizontal", Box="off", FontSize=8);
lg.Layout.Tile = "north";
exportFigure(fig, fullfile(cfg.outputDir, "figures", "FigS_early_activity_FzCz.pdf"), ContentType="vector");
close(fig)
