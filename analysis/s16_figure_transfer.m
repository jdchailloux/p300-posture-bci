% S16_FIGURE_TRANSFER  Figure of the cross-posture transfer (revision R1: R1.3, R2.1, R3.7, editor).
% Uses output/cross_posture.csv (s06) and output/pseudo_online_summary.csv (s07).
% (a) Offline single-trial balanced accuracy; (b) simulated online selection accuracy;
% (c) simulated selection time. For each test posture: classifier trained in the same posture,
% in the other posture, and in both postures (pooled). Grey lines join the values of each participant.
% Output: output/figures/cross_posture_transfer.pdf

cfg = config();
C = readtable(fullfile(cfg.outputDir, "cross_posture.csv"), TextType="string");
S = readtable(fullfile(cfg.outputDir, "pseudo_online_summary.csv"), TextType="string");
models = ["within" "cross" "pooled"];
col = [0.30 0.30 0.30; 0.80 0.25 0.20; 0.20 0.55 0.35];
names = ["Same" "Other" "Both"];
set(groot, "defaultAxesFontName", "Helvetica", "defaultTextFontName", "Helvetica");

fig = figure(Color="w", Units="centimeters", Position=[2 2 18 6.8]);
tl = tiledlayout(fig, 1, 3, TileSpacing="compact", Padding="compact");
spec = { C, "BA", 100, "Balanced accuracy (%)", "(a) Offline single-trial accuracy", [55 100];
         S, "ACC", 100, "Selection accuracy (%)", "(b) Simulated online accuracy", [45 102];
         S, "SelTime_s", 1, "Selection time (s)", "(c) Simulated selection time", [0 8.5]};
for k = 1:3
    T = spec{k, 1}; v = spec{k, 2}; sc = spec{k, 3};
    ax = nexttile(tl); hold(ax, "on")
    for b = 1:2
        B = cfg.postures(b); x0 = 4*(b - 1);
        Y = zeros(numel(cfg.allSubs), 3);
        for m = 1:3
            r = T(T.TestPosture == B & T.Model == models(m), :);
            [~, o] = sort(r.Participant); Y(:, m) = sc * r.(v)(o);
        end
        plot(ax, x0 + (1:3), Y', "-", Color=[0.8 0.8 0.8], LineWidth=0.5);
        for m = 1:3
            scatter(ax, repmat(x0 + m, size(Y, 1), 1), Y(:, m), 12, col(m, :), "filled", MarkerFaceAlpha=0.85);
            plot(ax, x0 + m + [-0.3 0.3], mean(Y(:, m)) * [1 1], "-", Color=col(m, :), LineWidth=2);
        end
        text(ax, x0 + 2, spec{k, 6}(1) + 0.03*diff(spec{k, 6}), "Test: " + B, HorizontalAlignment="center", ...
            VerticalAlignment="bottom", FontSize=7.5, FontWeight="bold");
    end
    ax.XLim = [0.4 7.6]; ax.YLim = spec{k, 6}; ax.XTick = [1:3 5:7];
    ax.XTickLabel = repmat(names, 1, 2); ax.FontSize = 7.5; ax.XAxis.FontSize = 6.5; ax.XTickLabelRotation = 0; ax.TickDir = "out"; box(ax, "off");
    ylabel(ax, spec{k, 4}); title(ax, spec{k, 5}, FontSize=8, FontWeight="normal")
    xlabel(ax, "Training posture")
end
exportFigure(fig, fullfile(cfg.outputDir, "figures", "cross_posture_transfer.pdf"), ContentType="vector");
close(fig)
