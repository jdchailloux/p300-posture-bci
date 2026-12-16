% S07_PSEUDO_ONLINE_TRANSFER  Simulated online operation with within-, cross-posture and pooled
% classifiers (revision R1: R1.3, R2.1, R3.7, R2.4/R3.1, R3.3).
% The training recording of each posture has 7 stimulation phases (one cued item, ~40
% flashes per item). Leave-one-phase-out: for held-out phase r of test posture B,
%   within : model trained on the other 6 phases of B
%   cross  : model trained on the other 6 phases of A (same training size, other posture)
%   pooled : model trained on the other 6 phases of both postures
% The held-out phase is then replayed flash by flash with the adaptive stopping rule of the
% P300Analyzer (Mendoza-Montoya, PhD thesis, Sec. 5.4): after each flash of item j, with
% m_j flashes of j since the last selection, nf = min(m_j, nfMax) (m_j >= nfMin), np = number of
% target decisions among the last nf flashes of j; j is selected if the probability of a
% wrong selection q = 1 - (1 - P[Bin(nf, qNT) >= np])^(nItems-1) <= qMax. After a selection the
% counters are reset and the replay continues, so each phase yields several pseudo-selections.
% pTarget/qNT are the single-trial rates that the system would estimate from its own
% training data (5-fold CV of s06 for the training posture), as in the real online system.
% Parameters qMax = 0.05, nfMin = 2, nfMax = 10 from the thesis (to be confirmed for 2023).
% The leave-one-phase-out single-trial balanced accuracy is also returned (R3.3).
% Output: output/pseudo_online.csv

cfg = config();
f = classification();
nFilters = 3; decim = 4; soa = 0.15;
qMax = 0.05; nfMin = 2; nfMax = 10;
bpf = designfilt("bandpassfir", FilterOrder=64, CutoffFrequency1=4, CutoffFrequency2=14, SampleRate=cfg.fs);
CP = readtable(fullfile(cfg.outputDir, "cross_posture.csv"), TextType="string");

rows = {};
for sub = cfg.allSubs
    chans = 1:8;
    if ismember(sub, cfg.badOzSubs), chans = 1:7; end
    D = struct();
    for P = cfg.postures
        rec = loadRecording(cfg, sub, P, "training");
        D.(P) = phaseEpochs(rec, chans, bpf, decim, f);
    end
    for B = cfg.postures
        A = cfg.postures(cfg.postures ~= B);
        for r = 1:max(D.(B).phase)
            trB = D.(B).phase ~= r & D.(B).ok;
            trA = D.(A).phase ~= r & D.(A).ok;
            te = D.(B).phase == r;
            mdl.within = fitModel(f, D.(B).X(:, :, trB), D.(B).y(trB), nFilters);
            mdl.cross  = fitModel(f, D.(A).X(:, :, trA), D.(A).y(trA), nFilters);
            mdl.pooled = fitModel(f, cat(3, D.(B).X(:, :, trB), D.(A).X(:, :, trA)), ...
                [D.(B).y(trB); D.(A).y(trA)], nFilters);
            for m = ["within" "cross" "pooled"]
                % single-trial rates the system would believe (CV on its own training data)
                if m == "within", src = CP(CP.Participant == sub & CP.Model == "within" & CP.TestPosture == B, :);
                elseif m == "cross", src = CP(CP.Participant == sub & CP.Model == "within" & CP.TestPosture == A, :);
                else, src = CP(CP.Participant == sub & CP.Model == "pooled", :);
                end
                pT = mean(src.TargetAcc); qNT = 1 - mean(src.NonTargetAcc);
                dec = f.features(D.(B).X(:, :, te), mdl.(m).W) * mdl.(m).w > mdl.(m).b;
                [sel, nFl] = replay(dec, D.(B).item(te), qNT, qMax, nfMin, nfMax, cfg.nItems);
                cue = D.(B).cue(find(te, 1));
                lab = D.(B).y(te);
                ba = (mean(dec(lab)) + mean(~dec(~lab))) / 2;
                rows(end+1, :) = {sub, B, m, r, numel(sel), sum(sel == cue), sum(nFl), ba, pT, qNT}; %#ok<SAGROW>
            end
        end
    end
    fprintf("%s done\n", sub);
end
R = cell2table(rows, VariableNames=["Participant" "TestPosture" "Model" "Phase" "nSel" "nCorrect" ...
    "nFlashes" "BA_phase" "pTargetAssumed" "qNTAssumed"]);
writetable(R, fullfile(cfg.outputDir, "pseudo_online.csv"));

% ---------------- per participant summary ----------------
G = groupsummary(R, ["Participant" "TestPosture" "Model"], "sum", ["nSel" "nCorrect" "nFlashes"]);
G.ACC = G.sum_nCorrect ./ G.sum_nSel;
G.FlashesPerItem = G.sum_nFlashes ./ G.sum_nSel / cfg.nItems;
G.SelTime_s = G.sum_nFlashes ./ G.sum_nSel * soa;
G.ITR = arrayfun(@(a, t) itrWolpaw(cfg.nItems, a, t), G.ACC, G.SelTime_s);
B2 = groupsummary(R, ["Participant" "TestPosture" "Model"], "mean", "BA_phase");
G.BA_LOPO = B2.mean_BA_phase;
writetable(G, fullfile(cfg.outputDir, "pseudo_online_summary.csv"));

fprintf("\nPseudo-online replay (n = %d), mean +/- SD across participants\n", numel(cfg.allSubs));
for B = cfg.postures
    fprintf("\nTest posture %s\n", B);
    for m = ["within" "cross" "pooled"]
        g = G(G.TestPosture == B & G.Model == m, :);
        fprintf("  %-7s sel/part %5.1f  ACC %5.1f +/- %4.1f %%  flashes/item %4.2f +/- %4.2f  time %4.2f +/- %4.2f s  ITR %5.1f +/- %4.1f  BA(LOPO) %.3f +/- %.3f\n", ...
            m, mean(g.sum_nSel), 100*mean(g.ACC), 100*std(g.ACC), mean(g.FlashesPerItem), std(g.FlashesPerItem), ...
            mean(g.SelTime_s), std(g.SelTime_s), mean(g.ITR), std(g.ITR), mean(g.BA_LOPO), std(g.BA_LOPO));
    end
    w = G(G.TestPosture == B & G.Model == "within", :);
    for m = ["cross" "pooled"]
        c = G(G.TestPosture == B & G.Model == m, :);
        for v = ["ACC" "SelTime_s" "ITR" "BA_LOPO"]
            sc = 1 + 99*ismember(v, ["ACC" "BA_LOPO"]);
            s = pairedStats(sc*w.(v), sc*c.(v));
            fprintf("  within - %-6s %-9s: HL %6.2f [%6.2f, %6.2f], p = %.3f\n", m, v, s.HL, s.HLci95, s.p);
        end
    end
end

% ---------------- helpers ----------------
function D = phaseEpochs(rec, chans, bpf, decim, f)
% Flash-locked epochs (-0.2..1.0 s, filtered, trimmed to 0..0.8 s, decimated) with item,
% phase, cue and amplitude-rejection flag (rejected epochs are excluded from training only).
mk = rec.marker; pre = round(0.2*rec.fs); post = round(1.0*rec.fs);
starts = find(mk >= 101 & mk <= 109); stops = find(mk == 200);
ep = zeros(pre + post, numel(chans), 0); item = []; phase = []; cue = [];
for r = 1:numel(starts)
    stop = stops(find(stops > starts(r), 1));
    fl = starts(r) + find(mk(starts(r)+1:stop-1) >= 1 & mk(starts(r)+1:stop-1) <= 9);
    for i = fl'
        if i - pre < 1 || i + post - 1 > numel(mk), continue, end
        ep(:, :, end+1) = rec.eeg(i-pre:i+post-1, chans); %#ok<AGROW>
        item(end+1, 1) = mk(i); phase(end+1, 1) = r; cue(end+1, 1) = mk(starts(r)) - 100; %#ok<AGROW>
    end
end
badAmp = f.reject(ep, rec.fs);
for k = 1:size(ep, 3), ep(:, :, k) = filtfilt(bpf, ep(:, :, k)); end
first = pre + 1;
D.X = ep(first:decim:first + floor(0.8*rec.fs) - 1, :, :);
D.item = item; D.phase = phase; D.cue = cue; D.y = item == cue; D.ok = ~badAmp;
end

function mdl = fitModel(f, X, y, nFilters)
mdl.W = f.ccaFilter(X(:, :, y), nFilters);
[mdl.w, mdl.b] = f.shrinkLDA(f.features(X, mdl.W), y);
end

function [sel, nFl] = replay(dec, item, qNT, qMax, nfMin, nfMax, nItems)
% Adaptive stopping rule replayed over a flash sequence; returns the selected items and the
% number of flashes used for each selection (incomplete selections at the end are discarded).
sel = []; nFl = [];
hist = cell(nItems, 1); count = 0;
for k = 1:numel(dec)
    j = item(k); count = count + 1;
    hist{j}(end+1) = dec(k);
    m = numel(hist{j});
    if m < nfMin, continue, end
    nf = min(m, nfMax);
    np = sum(hist{j}(end-nf+1:end));
    qt = 1 - binocdf(np - 1, nf, qNT);          % P[Bin(nf, qNT) >= np]
    q = 1 - (1 - qt)^(nItems - 1);
    if np > 0 && q <= qMax
        sel(end+1, 1) = j; nFl(end+1, 1) = count; %#ok<AGROW>
        hist = cell(nItems, 1); count = 0;
    end
end
end
