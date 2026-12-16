% S08_STOPPING_RULE  Behaviour of the adaptive stopping rule online (revision R1: R2.4, R3.1, Editor).
% For each online selection: total number of flashes until the decision, flashes per item
% (total / nItems) and number of flashes of the selected item. Per participant and posture:
% mean, SD, min and max; SIT vs. SUP compared with pairedStats (Wilcoxon + Hodges-Lehmann).
% Also: observed selection error rate vs. the nominal maximum error rate (qMax = 0.05), the
% single-trial false-positive rate estimated in training (s06, within-posture CV), and the
% minimum number of consecutive target classifications that the rule requires with that rate.
% Output: output/stopping_rule.csv (one row per selection), output/stopping_rule_summary.csv

cfg = config();
qMax = 0.05; nfMin = 2; nfMax = 10;
CP = readtable(fullfile(cfg.outputDir, "cross_posture.csv"), TextType="string");
off = readtable(fullfile(cfg.outputDir, "offline_cv.csv"), TextType="string");

rows = {};
for sub = cfg.validSubs
    for P = cfg.postures
        rec = loadRecording(cfg, sub, P, "online");
        mk = rec.marker;
        starts = find(mk >= 101 & mk <= 109);
        for r = 1:numel(starts)
            % the decision must occur before the next start marker (same logic as onlineSelections)
            nxt = numel(mk); if r < numel(starts), nxt = starts(r+1) - 1; end
            d = starts(r) + find(mk(starts(r)+1:nxt) >= 1001 & mk(starts(r)+1:nxt) <= 1009, 1);
            if isempty(d), continue, end
            seg = mk(starts(r)+1:d-1);
            fl = seg(seg >= 1 & seg <= 9);
            selItem = mk(d) - 1000; cue = mk(starts(r)) - 100;
            rows(end+1, :) = {sub, P, r, cue, selItem, selItem == cue, numel(fl), ...
                numel(fl)/cfg.nItems, sum(fl == selItem), (d - starts(r) + 1)/cfg.fs}; %#ok<SAGROW>
        end
    end
end
T = cell2table(rows, VariableNames=["Participant" "Posture" "Trial" "Cue" "Selected" "Correct" ...
    "nFlashes" "FlashesPerItem" "FlashesSelectedItem" "DetectionTime_s"]);
writetable(T, fullfile(cfg.outputDir, "stopping_rule.csv"));

G = groupsummary(T, ["Participant" "Posture"], ["mean" "std" "min" "max"], ...
    ["FlashesPerItem" "FlashesSelectedItem"]);
G2 = groupsummary(T, ["Participant" "Posture"], "mean", "Correct");
G.ErrorRate = 1 - G2.mean_Correct;
G.qNT_train = zeros(height(G), 1); G.minConsecutive = zeros(height(G), 1); G.BA_offline = zeros(height(G), 1);
for i = 1:height(G)
    w = CP(CP.Participant == G.Participant(i) & CP.TestPosture == G.Posture(i) & CP.Model == "within", :);
    G.qNT_train(i) = 1 - w.NonTargetAcc;
    G.BA_offline(i) = off.Global(off.Participant == G.Participant(i) & off.Posture == G.Posture(i));
    for nf = nfMin:nfMax   % smallest nf at which nf/nf target decisions satisfy the rule
        q = 1 - (1 - G.qNT_train(i)^nf)^(cfg.nItems - 1);
        if q <= qMax, G.minConsecutive(i) = nf; break, end
    end
end
writetable(G, fullfile(cfg.outputDir, "stopping_rule_summary.csv"));

fprintf("\nOnline stopping rule (n = %d participants), mean +/- SD across participants\n", numel(cfg.validSubs));
for P = cfg.postures
    g = G(G.Posture == P, :); t = T(T.Posture == P, :);
    fprintf("%s: flashes/item %.2f +/- %.2f (selection-level range %.1f-%.1f); selected-item flashes %.2f (range %d-%d);\n", ...
        P, mean(g.mean_FlashesPerItem), std(g.mean_FlashesPerItem), min(t.FlashesPerItem), max(t.FlashesPerItem), ...
        mean(g.mean_FlashesSelectedItem), min(t.FlashesSelectedItem), max(t.FlashesSelectedItem));
    fprintf("    error rate %.3f +/- %.3f (nominal max %.2f); training false-positive rate %.3f +/- %.3f; min consecutive targets %.2f (range %d-%d)\n", ...
        mean(g.ErrorRate), std(g.ErrorRate), qMax, mean(g.qNT_train), std(g.qNT_train), mean(g.minConsecutive), ...
        min(g.minConsecutive), max(g.minConsecutive));
end
for v = ["mean_FlashesPerItem" "mean_FlashesSelectedItem" "ErrorRate" "qNT_train"]
    a = G.(v)(G.Posture == "SIT"); b = G.(v)(G.Posture == "SUP");
    s = pairedStats(a, b);
    fprintf("SIT - SUP %-26s: HL %7.3f [%7.3f, %7.3f], p = %.3f\n", v, s.HL, s.HLci95, s.p);
end
% does the posture effect on offline accuracy predict the effect on the number of flashes?
dBA = G.BA_offline(G.Posture == "SIT") - G.BA_offline(G.Posture == "SUP");
dFl = G.mean_FlashesPerItem(G.Posture == "SIT") - G.mean_FlashesPerItem(G.Posture == "SUP");
[rho, pr] = corr(dBA, dFl, Type="Spearman");
fprintf("Spearman(dBA offline, dFlashes/item) = %.2f, p = %.3f\n", rho, pr);
[rho2, pr2] = corr(G.BA_offline, G.mean_FlashesPerItem, Type="Spearman");
fprintf("Spearman(BA offline, flashes/item) across participant-postures = %.2f, p = %.3f\n", rho2, pr2);
