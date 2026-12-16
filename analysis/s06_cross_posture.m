% S06_CROSS_POSTURE  Offline cross-posture transfer of the classifier
% (revision R1: Reviewer 1 comment 3, Reviewer 2 comment 1, Reviewer 3 comment 7, Academic Editor).
% Same pipeline as s02 (Mendoza-Montoya, 2018). For each participant, both postures are split
% into the same stratified 5 folds (rng(1), as in s02). In fold k:
%   * model trained on the training folds of posture A is tested on the test fold of A
%     (within-posture, identical to s02) and on the test fold of B (cross-posture);
%   * pooled model trained on the training folds of A and B together, tested on each posture;
%   * size-matched pooled model: half of the training epochs of each posture (stratified
%     random half), so that it has the same number of training epochs as a within model.
% The cross-posture test therefore uses the same classifier and test-set size as the
% within-posture test, so differences reflect only the posture of the test data.
% Exploratory: cross-posture with unsupervised bias adaptation (threshold set so that 1/nItems
% of the test epochs are classified as target, which requires no labels).
% Metrics: balanced accuracy (BA) and area under the ROC curve (AUC; threshold-independent).
% Output: output/cross_posture.csv (one row per participant x test posture x model)

cfg = config();
f = classification();
nFolds = 5; nFilters = 3; decim = 4;
bpf = designfilt("bandpassfir", FilterOrder=64, CutoffFrequency1=4, CutoffFrequency2=14, SampleRate=cfg.fs);

rows = {};
for sub = cfg.allSubs
    chans = 1:8;
    if ismember(sub, cfg.badOzSubs), chans = 1:7; end
    X = struct(); y = struct(); cvp = struct();
    for posture = cfg.postures
        rec = loadRecording(cfg, sub, posture, "training");
        [ep, lab] = extractEpochs(rec, 0.2, 1.0, chans);
        badAmp = f.reject(ep, cfg.fs);
        ep = ep(:, :, ~badAmp); lab = lab(~badAmp);
        for k = 1:size(ep, 3), ep(:, :, k) = filtfilt(bpf, ep(:, :, k)); end
        t = (0:size(ep, 1) - 1) / cfg.fs - 0.2;
        first = find(t >= 0, 1);
        X.(posture) = ep(first:decim:first + floor(0.8*cfg.fs) - 1, :, :);
        y.(posture) = lab;
        rng(1)   % same folds as s02
        cvp.(posture) = cvpartition(lab, KFold=nFolds);
    end

    % accumulate decision values over folds: S.(model).(testPosture) = [score label]
    S = struct();
    for k = 1:nFolds
        tr = struct(); te = struct();
        for P = cfg.postures, tr.(P) = training(cvp.(P), k); te.(P) = test(cvp.(P), k); end
        models = struct();
        for A = cfg.postures   % posture-specific models
            models.("train" + A) = fit(f, X.(A)(:, :, tr.(A)), y.(A)(tr.(A)), nFilters);
        end
        Xp = cat(3, X.SIT(:, :, tr.SIT), X.SUP(:, :, tr.SUP));
        yp = [y.SIT(tr.SIT); y.SUP(tr.SUP)];
        models.pooled = fit(f, Xp, yp, nFilters);
        rng(100 + k)
        h = [halfStrat(y.SIT(tr.SIT)); halfStrat(y.SUP(tr.SUP))];
        models.pooledHalf = fit(f, Xp(:, :, h), yp(h), nFilters);

        for m = string(fieldnames(models))'
            for B = cfg.postures
                sc = f.features(X.(B)(:, :, te.(B)), models.(m).W) * models.(m).w - models.(m).b;
                if ~isfield(S, m) || ~isfield(S.(m), B), S.(m).(B) = zeros(0, 2); end
                S.(m).(B) = [S.(m).(B); sc, y.(B)(te.(B))];
            end
        end
    end

    for m = string(fieldnames(S))'
        for B = cfg.postures
            sc = S.(m).(B)(:, 1); lab = logical(S.(m).(B)(:, 2));
            if m == "train" + B, kind = "within";
            elseif startsWith(m, "train"), kind = "cross";
            else, kind = m;
            end
            ba = balAcc(sc > 0, lab);
            thr = quantile(sc, 1 - 1/cfg.nItems);          % unsupervised bias adaptation
            baAdapt = balAcc(sc > thr, lab);
            [~, ~, ~, auc] = perfcurve(lab, sc, true);
            rows(end+1, :) = {sub, B, kind, extractAfter(m, "train"), ba, baAdapt, auc, ...
                mean(sc(lab) > 0), mean(sc(~lab) <= 0)}; %#ok<SAGROW>
        end
    end
    fprintf("%s done\n", sub);
end
R = cell2table(rows, VariableNames=["Participant" "TestPosture" "Model" "TrainPosture" ...
    "BA" "BA_biasAdapted" "AUC" "TargetAcc" "NonTargetAcc"]);
R.TrainPosture(R.Model ~= "within" & R.Model ~= "cross") = "SIT+SUP";
writetable(R, fullfile(cfg.outputDir, "cross_posture.csv"));

% ---------------- summary and paired statistics ----------------
fprintf("\nCross-posture transfer, mean +/- SD (n = %d)\n", numel(cfg.allSubs));
for B = cfg.postures
    fprintf("\nTest posture %s\n", B);
    for m = ["within" "cross" "pooled" "pooledHalf"]
        r = R(R.TestPosture == B & R.Model == m, :);
        fprintf("  %-11s BA %.3f +/- %.3f   AUC %.3f +/- %.3f   BA(bias-adapted) %.3f   Tacc %.3f  NTacc %.3f\n", ...
            m, mean(r.BA), std(r.BA), mean(r.AUC), std(r.AUC), mean(r.BA_biasAdapted), mean(r.TargetAcc), mean(r.NonTargetAcc));
    end
    w = R(R.TestPosture == B & R.Model == "within", :);
    for m = ["cross" "pooled" "pooledHalf"]
        c = R(R.TestPosture == B & R.Model == m, :);
        for v = ["BA" "AUC"]
            s = pairedStats(100*w.(v), 100*c.(v));
            fprintf("  within - %-10s %-3s: HL %5.2f pp [%5.2f, %5.2f], p = %.3f, g = %.2f\n", m, v, s.HL, s.HLci95, s.p, s.g);
        end
    end
    c = R(R.TestPosture == B & R.Model == "cross", :);
    s = pairedStats(100*w.BA, 100*c.BA_biasAdapted);
    fprintf("  within - cross(bias-adapted) BA: HL %5.2f pp [%5.2f, %5.2f], p = %.3f\n", s.HL, s.HLci95, s.p);
end

% ---------------- helpers ----------------
function mdl = fit(f, X, y, nFilters)
mdl.W = f.ccaFilter(X(:, :, y), nFilters);
[mdl.w, mdl.b] = f.shrinkLDA(f.features(X, mdl.W), y);
end

function h = halfStrat(y)
% logical mask selecting a random half of each class
h = false(size(y));
for c = [true false]
    idx = find(y == c);
    idx = idx(randperm(numel(idx), round(numel(idx)/2)));
    h(idx) = true;
end
end

function ba = balAcc(pred, lab)
ba = (mean(pred(lab)) + mean(~pred(~lab))) / 2;
end
