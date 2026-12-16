% S05_EFFECT_SIZES  Effect sizes and confidence intervals of the SIT vs. SUP comparisons
% (revision R1: Reviewer 1, comments 4-5; Academic Editor).
% Reads output/offline_cv.csv (s02) and output/online_metrics.csv (s01).
% For each metric: Hodges-Lehmann estimate of the paired difference (SIT - SUP) with its
% exact 95% and 90% CIs, Wilcoxon p, dz (Hedges-corrected) and rank-biserial r; for online
% accuracy also the equivalence test (two one-sided Wilcoxon tests, margin +/-5 points).
% Output: output/effect_sizes.csv

cfg = config();
off = readtable(fullfile(cfg.outputDir, "offline_cv.csv"), TextType="string");
on  = readtable(fullfile(cfg.outputDir, "online_metrics.csv"), TextType="string");

spec = { ...  % table, variable, scale, label, equivalence margin (NaN = none)
    off, "Global",          100, "Offline balanced accuracy (pp)", NaN
    off, "Target",          100, "Offline target accuracy (pp)",   NaN
    off, "NonTarget",       100, "Offline non-target accuracy (pp)", NaN
    on,  "ACC",             100, "Online accuracy (pp)",           5
    on,  "DT_correct_s",    1,   "Online detection time (s)",      NaN
    on,  "ITR_correct_bpm", 1,   "Online ITR (bits/min)",          NaN};

rows = {};
fprintf("\n%-34s %3s %8s %8s %18s %18s %6s %6s %6s %6s\n", "metric (SIT - SUP)", "n", "mean", "HL", ...
    "HL 95% CI", "HL 90% CI", "p", "g", "rrb", "pTOST");
for k = 1:size(spec, 1)
    [T, v, sc, lab, m] = spec{k, :};
    subs = intersect(T.Participant(T.Posture == "SIT"), T.Participant(T.Posture == "SUP"));
    a = zeros(numel(subs), 1); b = a;
    for i = 1:numel(subs)
        a(i) = sc * T.(v)(T.Participant == subs(i) & T.Posture == "SIT");
        b(i) = sc * T.(v)(T.Participant == subs(i) & T.Posture == "SUP");
    end
    if isnan(m), s = pairedStats(a, b); s.pTOST = NaN; else, s = pairedStats(a, b, m); end
    fprintf("%-34s %3d %8.2f %8.2f [%7.2f, %7.2f] [%7.2f, %7.2f] %6.3f %6.2f %6.2f %6.3f\n", lab, s.n, ...
        s.meanDiff, s.HL, s.HLci95, s.HLci90, s.p, s.g, s.rrb, s.pTOST);
    rows(end+1, :) = {lab, s.n, s.meanA, s.sdA, s.meanB, s.sdB, s.meanDiff, s.HL, s.HLci95(1), ...
        s.HLci95(2), s.HLci90(1), s.HLci90(2), s.p, s.dz, s.g, s.rrb, s.nTies, s.pTOST}; %#ok<SAGROW>
end
E = cell2table(rows, VariableNames=["Metric" "n" "MeanSIT" "SDSIT" "MeanSUP" "SDSUP" "MeanDiff" ...
    "HL" "HL95lo" "HL95hi" "HL90lo" "HL90hi" "p" "dz" "g" "rrb" "nTies" "pTOST"]);
writetable(E, fullfile(cfg.outputDir, "effect_sizes.csv"));
