function R = clusterPermPaired(D, adj, alpha, clusterAlpha)
% CLUSTERPERMPAIRED  Paired cluster-based permutation test over channels x time
% (Maris & Oostenveld, 2007), exact sign-flip version for small samples.
%   D   : nSub x nChan x nTime array of paired differences (e.g., target - non-target)
%   adj : nChan x nChan logical channel-neighbourhood matrix (diagonal ignored)
%   alpha        : cluster-level significance (two-sided; default 0.05)
%   clusterAlpha : sample-level threshold used to form clusters (two-sided; default 0.05)
% Statistic: one-sample t across participants; clusters = connected supra-threshold
% samples of equal sign (neighbouring channels at the same sample, or the same channel at
% adjacent samples); cluster mass = sum of t. Null distribution: maximum absolute cluster
% mass over all 2^nSub sign flips (enumerated exactly when nSub <= 12, otherwise 10000
% random flips), which controls the family-wise error rate over channels and time.
% Output struct R: t (nChan x nTime), clusters (table: sign, mass, p, channels, tStart,
% tEnd as sample indices, mask), sigMask (nChan x nTime: +1/-1 in significant clusters,
% 0 elsewhere), nPerm, tThr.
if nargin < 3 || isempty(alpha), alpha = 0.05; end
if nargin < 4 || isempty(clusterAlpha), clusterAlpha = 0.05; end
[nSub, nChan, nTime] = size(D);
adj = logical(adj) & ~eye(nChan);
tThr = tinv(1 - clusterAlpha/2, nSub - 1);

if nSub <= 12
    flips = 1 - 2*(dec2bin(0:2^nSub - 1, nSub) == '1');   % all sign patterns, first = identity
else
    rng(1); flips = [ones(1, nSub); 1 - 2*(rand(9999, nSub) > 0.5)];
end
nPerm = size(flips, 1);

maxMass = zeros(nPerm, 1);
for k = 1:nPerm
    t = tstat(D .* flips(k, :)');
    [~, mass] = findClusters(t, tThr, adj);
    if ~isempty(mass), maxMass(k) = max(abs(mass)); end
end

R.t = tstat(D);
[lab, mass, sgn] = findClusters(R.t, tThr, adj);
R.nPerm = nPerm; R.tThr = tThr; R.sigMask = zeros(nChan, nTime);
nC = numel(mass);
p = zeros(nC, 1); chans = cell(nC, 1); t1 = zeros(nC, 1); t2 = zeros(nC, 1); masks = cell(nC, 1);
for c = 1:nC
    p(c) = mean(maxMass >= abs(mass(c)));      % identity included -> p >= 1/nPerm
    m = lab == c; masks{c} = m;
    chans{c} = find(any(m, 2))';
    tt = find(any(m, 1)); t1(c) = tt(1); t2(c) = tt(end);
    if p(c) < alpha, R.sigMask(m) = sgn(c); end
end
R.clusters = table(sgn(:), mass(:), p, chans, t1, t2, masks, ...
    VariableNames=["sign" "mass" "p" "channels" "tStart" "tEnd" "mask"]);
R.clusters = sortrows(R.clusters, "p");
end

function t = tstat(D)
n = size(D, 1);
t = squeeze(mean(D, 1) ./ (std(D, 0, 1) / sqrt(n)));
end

function [lab, mass, sgn] = findClusters(t, thr, adj)
% connected components of supra-threshold samples with the same sign
[nChan, nTime] = size(t);
lab = zeros(nChan, nTime); mass = []; sgn = [];
supra = {t > thr, t < -thr}; signs = [1 -1];
n = 0;
for s = 1:2
    M = supra{s};
    for idx = find(M)'
        if lab(idx), continue, end
        n = n + 1; lab(idx) = n; stack = idx; total = 0;
        while ~isempty(stack)
            cur = stack(end); stack(end) = [];
            total = total + t(cur);
            [c, k] = ind2sub([nChan nTime], cur);
            nb = [sub2ind([nChan nTime], find(adj(c, :)), repmat(k, 1, nnz(adj(c, :))))];
            if k > 1, nb(end+1) = sub2ind([nChan nTime], c, k-1); end %#ok<AGROW>
            if k < nTime, nb(end+1) = sub2ind([nChan nTime], c, k+1); end %#ok<AGROW>
            nb = nb(M(nb) & lab(nb) == 0);
            lab(nb) = n; stack = [stack nb]; %#ok<AGROW>
        end
        mass(n) = total; sgn(n) = signs(s); %#ok<AGROW>
    end
end
end
