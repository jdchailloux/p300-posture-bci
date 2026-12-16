function s = pairedStats(a, b, margin)
% PAIREDSTATS  Paired comparison a vs. b (e.g., SIT vs. SUP) with effect sizes and CIs.
%   s = pairedStats(a, b) returns a struct with:
%     n, meanA, sdA, meanB, sdB, meanDiff  - descriptive statistics of a, b and d = a - b
%     HL, HLci95, HLci90 - Hodges-Lehmann estimate of the location of d (median of the
%                          Walsh averages) and its exact distribution-free CIs, i.e. the
%                          CIs associated with the Wilcoxon signed-rank test
%     p                 - two-sided Wilcoxon signed-rank test (MATLAB signrank)
%     dz, g             - standardized paired effect size mean(d)/sd(d) and its
%                          Hedges small-sample correction
%     rrb               - matched-pairs rank-biserial correlation (zeros discarded)
%     nTies             - number of zero differences
%   s = pairedStats(a, b, margin) also returns pTOST, the p-value of the two one-sided
%   Wilcoxon signed-rank tests for equivalence within +/- margin.
%   The CIs use the exact null distribution of the signed-rank statistic for n pairs
%   (Hollander & Wolfe); with ties or zero differences their coverage is approximate.

d = a(:) - b(:);
n = numel(d);
s.n = n;
s.meanA = mean(a); s.sdA = std(a);
s.meanB = mean(b); s.sdB = std(b);
s.meanDiff = mean(d);

% Hodges-Lehmann estimate and exact CIs from the ordered Walsh averages
[i, j] = meshgrid(1:n);
w = (d(i) + d(j)) / 2;
w = sort(w(i <= j));
M = numel(w);                        % n(n+1)/2
cnt = zeros(1, M + 1); cnt(1) = 1;   % null distribution of W+ (values 0..M)
for k = 1:n
    cnt(k+1:end) = cnt(k+1:end) + cnt(1:end-k);
end
cdf = cumsum(cnt) / 2^n;
s.HL = median(w);
s.HLci95 = hlci(0.05);
s.HLci90 = hlci(0.10);

s.p = signrank(d);
s.dz = mean(d) / std(d);
s.g = s.dz * (1 - 3 / (4*(n - 1) - 1));
nz = d(d ~= 0);
r = tiedrank(abs(nz));
s.rrb = (sum(r(nz > 0)) - sum(r(nz < 0))) / sum(r);
s.nTies = sum(d == 0);

if nargin > 2
    pLow = signrank(d + margin, 0, Tail="right");   % H1: location > -margin
    pUpp = signrank(d - margin, 0, Tail="left");    % H1: location < +margin
    s.pTOST = max(pLow, pUpp);
end

    function ci = hlci(alpha)
        % C = largest c with P(W+ <= c - 1) <= alpha/2; CI = [w(C), w(M - C + 1)]
        C = find(cdf > alpha/2, 1) - 1;
        C = max(C, 1);
        ci = [w(C), w(M - C + 1)];
    end
end
