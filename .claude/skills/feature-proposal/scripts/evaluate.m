function varargout = evaluate(featuresCsv, performanceCsv, varargin)
% evaluate  Run the feature-proposal checks over a set of candidate features.
%
%   evaluate('proposed.csv', 'perf.csv')
%   evaluate('proposed.csv', 'perf.csv', 'Existing', 'current.csv', ...
%            'MaxPerf', false, 'AbsPerf', false, 'Epsilon', 0.05)
%   r = evaluate(...)          % returns the results instead of printing them
%
%   CSV shape: the first column is the instance id; any further non-numeric
%   column is ignored; every numeric column is a feature (or, in the
%   performance file, an algorithm). Ids must match across files. A
%   feature_ or algo_ prefix is dropped from the names, as INIT drops it.
%
%   The correlation check reproduces SIFTED's own filter, which is what
%   decides whether a candidate survives selection. So the features and
%   performance go through the toolkit's own PRELIM, the correlation is the
%   same corr(..., 'rows', 'pairwise') call SIFTED makes, and the clusters
%   come from kmeans with SIFTED's settings and seed. Every default is read
%   from ISAdefaults. Against a built space, pass that space's
%   model.opts.perf, model.opts.sifted (rho, pval, K, seed, MaxIter,
%   Replicates), model.opts.auto.preproc,
%   model.opts.bound.flag and model.opts.norm.flag values instead of
%   trusting the defaults -- the run may have set them differently.
%
%   Missing and infinite values are handled as INIT handles them: an
%   infinite value stops the build, and so does a column missing on more than
%   opts.prelim.nanThreshold of the instances. Otherwise every instance with a
%   gap in a feature or an outcome is removed, unless more than that fraction
%   would go, and every check runs on the instances the build keeps. A
%   'source' column, in any of the files, is read as INIT reads it, to say
%   which groups the removed instances come from.
%
%   To audit a feature set rather than screen candidates against one, pass
%   the set itself as the features file and leave Existing off. The
%   degeneracy, correlation and clustering reports then describe that set.
%
%   Options (name-value pairs; defaults from ISAdefaults):
%     Existing    CSV of the feature set already in use (enables the overlap,
%                 incremental-value and joint clustering reports)
%     MaxPerf     opts.perf.MaxPerf: true = higher is better
%     AbsPerf     opts.perf.AbsPerf: true = fixed threshold, false = relative
%     Epsilon     opts.perf.epsilon: the good-performance threshold
%     Rho         opts.sifted.rho: minimum |correlation| to keep
%     Pval        opts.sifted.pval: significance level for that correlation
%     K           opts.sifted.K: how many clusters SIFTED forms
%     Seed        opts.sifted.seed: seed for SIFTED's k-means
%     MaxIter     opts.sifted.MaxIter: k-means iterations
%     Replicates  opts.sifted.Replicates: k-means replicates
%     Preproc     opts.auto.preproc: run PRELIM's feature processing at all
%     Bound       opts.bound.flag: clip features at median +/- 5*IQR
%     Norm        opts.norm.flag: Box-Cox and z-score features and performance
%     Print       print the report (default: true when no output is requested)
%
%   Runs in MATLAB and in GNU Octave with the statistics and datatypes
%   packages loaded, as the toolkit itself needs. Run it with the toolkit on
%   the path: it calls PRELIM, ISAdefaults and isacompat.
%
%   Companion function for the feature-proposal skill.
%
% -------------------------------------------------------------------------
% Instance Space Analysis (ISA) Toolkit
% Copyright (c) 2026 Mario Andres Munoz Acosta and contributors
% School of Computing and Information Systems
% The University of Melbourne, Australia
%
% SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
% License: https://polyformproject.org/licenses/noncommercial/1.0.0/
%
% You may use, modify, and redistribute this software for non-commercial
% research and educational purposes only. Commercial use requires prior
% written permission. See the LICENSE file for full terms.
%
% Reference:
%   Smith-Miles, K. & Munoz, M.A. (2023). Instance Space Analysis for
%   Algorithm Testing. ACM Computing Surveys, 55(12), Article 255.
%   https://doi.org/10.1145/3572895
% -------------------------------------------------------------------------

MIN_ROWS = 3;          % fewest observed rows a column needs to be correlated
MIN_DISTINCT = 2;      % fewest distinct values a column or label needs to correlate
NEAR_CONSTANT = 0.90;  % share of rows at the modal value that earns a WARN
CV_FOLDS = 5;          % folds for the incremental-value check

d = ISAdefaults(struct());
p = inputParser;
p.FunctionName = 'evaluate';
addRequired(p, 'featuresCsv', @(x) ischar(x) || isstring(x));
addRequired(p, 'performanceCsv', @(x) ischar(x) || isstring(x));
addParameter(p, 'Existing', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'MaxPerf', d.perf.MaxPerf, @isFlag);
addParameter(p, 'AbsPerf', d.perf.AbsPerf, @isFlag);
addParameter(p, 'Epsilon', d.perf.epsilon, @(x) isscalar(x) && isnumeric(x));
addParameter(p, 'Rho', d.sifted.rho, @(x) isscalar(x) && isnumeric(x));
addParameter(p, 'Pval', d.sifted.pval, @(x) isscalar(x) && isnumeric(x));
addParameter(p, 'K', d.sifted.K, @(x) isscalar(x) && isnumeric(x) && x >= 1);
addParameter(p, 'Seed', d.sifted.seed, @(x) isscalar(x) && isnumeric(x));
addParameter(p, 'MaxIter', d.sifted.MaxIter, @(x) isscalar(x) && isnumeric(x) && x >= 1);
addParameter(p, 'Replicates', d.sifted.Replicates, @(x) isscalar(x) && isnumeric(x) && x >= 1);
addParameter(p, 'Preproc', d.auto.preproc, @isFlag);
addParameter(p, 'Bound', d.bound.flag, @isFlag);
addParameter(p, 'Norm', d.norm.flag, @isFlag);
addParameter(p, 'Print', nargout == 0, @isFlag);
parse(p, featuresCsv, performanceCsv, varargin{:});
a = p.Results;
existing = char(a.Existing);
say = makePrinter(logical(a.Print));
% PRELIM clips only when it pre-processes at all and bounding is on
% (core/PRELIM.m, `opts.auto && opts.bound`), so a zero IQR is fatal
% only then.
bounding = logical(a.Preproc) && logical(a.Bound);

[ids, names, featRaw, src] = readNumericCsv(char(a.featuresCsv));
[pids, algos, perfRaw, psrc] = readNumericCsv(char(a.performanceCsv));
names = dropPrefix(names, 'feature_');
algos = dropPrefix(algos, 'algo_');
perfRaw = alignRows(ids, pids, perfRaw, char(a.performanceCsv));
if isempty(src) && ~isempty(psrc)
    src = alignRows(ids, pids, psrc, char(a.performanceCsv));
end
[n, m] = size(featRaw);
nAlgos = numel(algos);
enames = {};
existRaw = zeros(n, 0);
if ~isempty(existing)
    [eids, enames, existRaw, esrc] = readNumericCsv(existing);
    enames = dropPrefix(enames, 'feature_');
    existRaw = alignRows(ids, eids, existRaw, existing);
    if isempty(src) && ~isempty(esrc)
        src = alignRows(ids, eids, esrc, existing);
    end
end

% ---- INIT: missing and infinite values ----------------------------------
% INIT never drops a column. An infinite value stops it outright. Otherwise it
% removes every instance with a missing feature value or a missing outcome,
% and stops instead if more than opts.prelim.nanThreshold of the instances
% would go (core/INIT.m, `removeIncompleteInstances`). Everything after this
% section runs on the instances it keeps.
thr = d.prelim.nanThreshold;
if any(isinf(perfRaw(:)))
    error('evaluate:nonFiniteOutcomes', ['%s: infinite values in %s, so the build stops ' ...
        'at INIT (ISA:INIT:nonFiniteData)'], char(a.performanceCsv), ...
        strjoin(algos(any(isinf(perfRaw), 1)), ', '));
end
cInf = any(isinf(featRaw), 1);
% Counted, not averaged: Octave's mean fails on the empty existing set.
cMiss = sum(isnan(featRaw), 1) / n;
cOver = ~cInf & cMiss > thr;
eInf = any(isinf(existRaw), 1);
eOver = ~eInf & sum(isnan(existRaw), 1) / n > thr;
eOut = eInf | eOver;
inSet = ~(cInf | cOver);
badY = any(isnan(perfRaw), 2);
badE = any(isnan(existRaw(:, ~eOut)), 2);
badC = any(isnan(featRaw(:, inSet)), 2);
bad = badY | badE | badC;
overLimit = mean(bad) > thr;
removedIds = ids(bad);
if any(bad) || any(eOut) || any(~inSet)
    say('== INIT: missing and infinite values ==\n');
    if any(eInf)
        say(['  existing features with infinite values, left out. As they stand the build\n' ...
             '  stops at INIT (ISA:INIT:nonFiniteData): %s\n'], strjoin(enames(eInf), ', '));
    end
    if any(eOver)
        say(['  existing features missing on more than %.0f%% of the instances, left out. As\n' ...
             '  they stand the build stops at INIT (ISA:INIT:incompleteData): %s\n'], ...
             100 * thr, strjoin(enames(eOver), ', '));
    end
    if any(~inSet)
        say(['  candidates that stop the build on their own, failed below and not counted\n' ...
             '  here: %s\n'], strjoin(names(~inSet), ', '));
    end
    if any(bad)
        say(['  %d of %d instances (%.1f%%) have a gap. The limit is %.1f%%. With a gap in the\n' ...
             '  outcomes: %d; in the existing features: %d; in the candidates: %d. One instance\n' ...
             '  can count in more than one of these.\n'], sum(bad), n, 100 * mean(bad), ...
             100 * thr, sum(badY), sum(badE), sum(badC));
        adds = sum(isnan(featRaw) & ~(badY | badE), 1);
        adds(~inSet) = 0;
        if any(adds > 0)
            [~, order] = sort(-adds);
            order = order(adds(order) > 0);
            say(['  instances with a gap in each candidate, not counting those the outcomes or the\n' ...
                 '  existing set already account for. Two candidates can share an instance:\n']);
            for j = order
                say('    %-28s %d\n', lab(names{j}, 28), adds(j));
            end
        end
        if overLimit
            say(['  OVER THE LIMIT. As a set, these stop the build at INIT\n' ...
                 '  (ISA:INIT:incompleteData), even where each candidate is under it on its own.\n' ...
                 '  Complete the values, or drop the candidates that add the most. The checks\n' ...
                 '  below run on the complete instances, as if the limit allowed it.\n']);
        else
            say(['  Under the limit, so the build removes them and names each one in a warning\n' ...
                 '  (ISA:INIT:incompleteInstances). The checks below run without them.\n']);
        end
        which = 'removed';
        if overLimit, which = 'with a gap'; end
        if ~isempty(src)
            [groups, ~, gi] = unique(src);
            gone = accumarray(gi(:), double(bad(:)));
            tot = accumarray(gi(:), 1);
            say('  %s, by source:\n', which);
            for g = find(gone > 0)'
                say('    %-28s %d of %d\n', lab(groups{g}, 28), gone(g), tot(g));
            end
            say(['  Removals that come mostly from one source change the benchmark, not only\n' ...
                 '  its size.\n']);
        else
            say('  %s, e.g.:\n', which);
            say('    %s\n', removedIds{1:min(5, end)});
            say(['  Add a source column to see whether they come mostly from one source,\n' ...
                 '  which would change the benchmark, not only its size.\n']);
        end
    end
    say('\n');
end
existRaw = existRaw(:, ~eOut);
enames = enames(~eOut);
if ~isempty(existing) && isempty(enames)
    error('evaluate:noExisting', '%s: no existing feature is complete enough to compare against', existing);
end
featRaw = featRaw(~bad, :);
perfRaw = perfRaw(~bad, :);
existRaw = existRaw(~bad, :);
ids = ids(~bad);
n = numel(ids);
if n == 0
    error('evaluate:noInstances', 'every instance has a gap, so there is nothing left to evaluate');
end

% ---- the good/bad rule, and the target SIFTED would correlate against ----
popts = struct('MaxPerf', logical(a.MaxPerf), 'AbsPerf', logical(a.AbsPerf), ...
    'epsilon', a.Epsilon, 'betaThreshold', d.perf.betaThreshold, 'auto', false, ...
    'bound', false, 'norm', false, 'iqrMultiplier', d.prelim.iqrMultiplier);
yBin = runPrelim(ones(n, 1), perfRaw, popts);
yBin = double(yBin);
if popts.AbsPerf
    kind = 'absolute';
    target = 'raw performance';
else
    kind = 'relative';
    target = 'deficit from the best';
end
say('n = %d instances, %d candidate features, %d algorithms\n', n, m, nAlgos);
say('good rule: %s, epsilon %g, MaxPerf %s; the correlation target is the %s\n', ...
    kind, a.Epsilon, mat2str(popts.MaxPerf), target);
say('preprocessing: auto %s, bound %s, norm %s\n', mat2str(logical(a.Preproc)), ...
    mat2str(logical(a.Bound)), mat2str(logical(a.Norm)));
rates = cell(1, nAlgos);
for k = 1:nAlgos
    rates{k} = sprintf('%s %.0f%%', algos{k}, 100 * mean(yBin(:, k)));
end
say('  good rate: %s\n', strjoin(rates, ', '));
dead = mean(sum(yBin, 2) == 0);
note = '';
if ~popts.AbsPerf
    note = '  <- these are ties in the deficit target';
end
say('  instances no algorithm is good on: %.0f%%%s\n\n', 100 * dead, note);

% The build removes an algorithm that is good on no instance before PRELIM
% normalises anything, so it is not in the matrix SIFTED correlates against.
% Leave it out here too (InstanceSpace.m, `runPrelim`, "There are algorithms with no 'good' instances").
never = sum(yBin, 1) == 0;
if all(never)
    error('evaluate:noPortfolio', ['no algorithm is good on any instance under ' ...
        'this rule, so the build would have no portfolio left']);
end
if any(never)
    say('  never good, so the build removes them before anything else runs: %s. They are left out below.\n\n', ...
        strjoin(algos(never), ', '));
    perfRaw = perfRaw(:, ~never);
    yBin = yBin(:, ~never);
    algos = algos(~never);
    nAlgos = numel(algos);
end

% ---- reject 1: degeneracy -----------------------------------------------
say('== reject 1: degeneracy ==\n');
say('%-28s %8s %6s %8s %9s\n', 'feature', 'distinct', 'mode', 'missing', 'minority');
alive = true(1, m);
[~, spread] = isacompat.columnQuartiles(featRaw);
degen = cell(m, 1);
for j = 1:m
    v = featRaw(:, j);
    obs = v(~isnan(v));
    [vals, ~, ic] = unique(obs);
    counts = accumarray(ic(:), 1);
    k = numel(vals);
    if isempty(obs)
        mode = 1;
        top = 0;
    else
        top = max(counts);
        mode = top / numel(obs);
    end
    missing = cMiss(j);
    note = '';
    minority = '        -';
    if cInf(j)
        alive(j) = false;
        note = '  FAIL infinite values, so the build stops (ISA:INIT:nonFiniteData)';
    elseif cOver(j)
        alive(j) = false;
        note = sprintf('  FAIL missing on more than %.0f%%, so the build stops', 100 * thr);
    elseif k <= 1
        alive(j) = false;
        note = '  FAIL constant';
    elseif spread(j) == 0 && bounding
        alive(j) = false;
        minority = sprintf('%9d', numel(obs) - top);
        note = '  FAIL zero IQR, PRELIM''s bounding collapses it to a constant';
    elseif mode >= NEAR_CONSTANT
        minority = sprintf('%9d', numel(obs) - top);
        note = sprintf('  WARN near-constant, %d rows carry the signal', numel(obs) - top);
    elseif missing > 0
        note = '  WARN has gaps; the build removes those instances (see above)';
    end
    degen{j} = strtrim(note);
    say('%-28s %8d %6.2f %8.2f %s%s\n', lab(names{j}, 28), k, mode, missing, minority, note);
end
say(['  %d/%d pass. A WARN passes through to the next check; all it costs is\n' ...
     '  sample size, since the correlation rests on the minority rows alone.\n'], sum(alive), m);
if bounding
    say(['  A zero IQR is different and is fatal as the pipeline is configured: the middle 50%%\n' ...
         '  of the column is a single value, so median +/- %g*IQR has zero width and PRELIM''s\n' ...
         '  bounding step (core/PRELIM.m, `out.hibound`) clips every row to that value.\n' ...
         '  SIFTED then sees a constant column, scores it 0 in its correlation filter\n' ...
         '  (core/SIFTED.m, `out.p > opts.pval`) and drops it. Any binary column whose\n' ...
         '  minority is under a quarter of the rows lands here. To keep such a feature, set\n' ...
         '  opts.bound.flag false, or redefine it so the middle 50%% is not one value.\n\n'], ...
         d.prelim.iqrMultiplier);
else
    say('  Bounding is off, so a zero IQR is not fatal here: PRELIM leaves the column as it is.\n\n');
end

% ---- reject 2: SIFTED's correlation filter ------------------------------
% A column that failed above, for an infinite value or for missing on too many
% instances, is still shown below; with gaps where it has them and in place of
% Inf, which PRELIM's Box-Cox fit cannot take. A column with fewer than
% MIN_ROWS observed values is not processed at all -- Octave's Box-Cox fit
% rejects an empty column -- and stays NaN, so its correlations read as none.
featRaw(isinf(featRaw)) = NaN;
ppopts = popts;
ppopts.auto = logical(a.Preproc);
ppopts.bound = logical(a.Bound);
ppopts.norm = logical(a.Norm);
canProc = sum(~isnan(featRaw), 1) >= MIN_ROWS;
feat = nan(size(featRaw));
if any(canProc)
    [feat(:, canProc), yProc] = runPrelim(featRaw(:, canProc), perfRaw, ppopts, 'processed');
else
    [~, yProc] = runPrelim(ones(n, 1), perfRaw, ppopts, 'processed');
end
[rMat, pMat] = corr(feat, yProc, 'rows', 'pairwise');
rMat(isnan(rMat)) = 0;
pMat(isnan(pMat)) = 1;

% The existing set goes through PRELIM here, before the correlation check,
% because SIFTED ranks every feature in the build together (see below).
existProc = [];
if ~isempty(existing)
    existProc = runPrelim(existRaw, perfRaw, ppopts, 'processed');
end

% Which features survive is SIFTED's own decision, so ask it. It ranks every
% feature in the build together -- the existing set first, then the candidates
% that passed the degeneracy check -- and keeps any that clears the floor plus,
% whatever its value, the one most correlated with each algorithm. With 3 or
% fewer features in all it keeps every one without looking.
nE = numel(enames);
aliveIdx = find(alive);
nTot = nE + numel(aliveIdx);
siftedStops = false;
sel = [];
if ~isempty(aliveIdx)
    try
        sel = siftedSelect([existProc, feat(:, aliveIdx)], yProc, yBin, a.Rho, a.Pval);
    catch err
        if ~strcmp(err.identifier, 'ISA:SIFTED:tooFewFeatures'), rethrow(err); end
        siftedStops = true;
    end
end
keptExist = ismember(1:nE, sel);
passes = false(1, m);
passes(aliveIdx(sel(sel > nE) - nE)) = true;

say('== reject 2: Pearson on processed values, |rho| >= %g at p <= %g ==\n', a.Rho, a.Pval);
say(['this is SIFTED''s correlation filter (core/SIFTED.m, `[out.rho, out.p] = corr`)\n' ...
     '-- same target, same transform, same thresholds, no correction\n']);
say('%-28s %s %7s\n', 'feature', strjoin(cellfun(@(c) sprintf('%10s', clip(c, 9)), algos, 'UniformOutput', false), ' '), 'spread');
hitMat = abs(rMat) >= a.Rho & pMat <= a.Pval;
for j = 1:m
    cells = cell(1, nAlgos);
    for k = 1:nAlgos
        star = ' ';
        if hitMat(j, k), star = '*'; end
        cells{k} = sprintf('%+9.3f%s', rMat(j, k), star);
    end
    drop = '';
    if siftedStops
        drop = '';
    elseif ~passes(j)
        drop = '  drop';
    elseif ~any(hitMat(j, :)) && nTot <= 3
        drop = '  kept';
    elseif ~any(hitMat(j, :))
        drop = '  top';
    end
    say('%-28s %s %7.3f%s\n', lab(names{j}, 28), strjoin(cells, ' '), max(rMat(j, :)) - min(rMat(j, :)), drop);
end
if siftedStops
    say(['  ''*'' marks an algorithm this feature clears the floor on; spread is the\n' ...
         '  range across the portfolio.\n']);
    error('evaluate:siftedStops', ['SIFTED would be left with a single feature, ' ...
        'and the build stops there (ISA:SIFTED:tooFewFeatures)']);
end
say(['  %d/%d pass. ''*'' marks an algorithm this feature clears the floor on;\n' ...
     '  spread is the range across the portfolio, high meaning the feature separates\n' ...
     '  algorithms rather than only tracking difficulty.\n'], sum(passes), m);
if nTot <= 3
    say(['  With 3 or fewer features in all, SIFTED skips its correlation filter and\n' ...
         '  keeps every one; ''kept'' marks a candidate that clears the floor nowhere.\n']);
else
    say(['  The floor is sufficient, not necessary. A candidate marked ''top'' clears it\n' ...
         '  nowhere, but is the feature most correlated with some algorithm across the\n' ...
         '  whole set, existing features included, and SIFTED keeps that one whatever its\n' ...
         '  value.\n']);
end

curved = zeros(0, 3);
for j = 1:m
    if passes(j) || ~alive(j), continue; end
    for k = 1:nAlgos
        if hitMat(j, k), continue; end
        [rq, pq] = quadFit(feat(:, j), yProc(:, k));
        if rq >= a.Rho && pq <= a.Pval && rq > abs(rMat(j, k))
            curved(end + 1, :) = [j, k, rq]; %#ok<AGROW>
        end
    end
end
if ~isempty(curved)
    say(['\n  NON-MONOTONE SIGNAL in candidates the check above drops. A quadratic reaches\n' ...
         '  the same floor where Pearson does not, so the relationship is real and runs\n' ...
         '  both ways around a turning point:\n']);
    [~, order] = sort(-curved(:, 3));
    for t = order'
        j = curved(t, 1); k = curved(t, 2);
        say('    %-28s %-20s Pearson %+.3f, quadratic R %.3f\n', lab(names{j}, 28), ...
            lab(algos{k}, 20), rMat(j, k), curved(t, 3));
    end
    say(['  The pipeline is Pearson throughout, so it will not find these as they\n' ...
         '  stand. Redefine the feature so the relationship runs one way -- the distance\n' ...
         '  from the turning point rather than the raw value -- and run it again.\n']);
end
say('\n');
if ~any(passes)
    error('evaluate:nothingSurvives', 'nothing survives the correlation check');
end
survivors = find(passes);

% ---- rank ---------------------------------------------------------------
rbMat = zeros(m, nAlgos);
for j = 1:m
    ok = ~isnan(featRaw(:, j));
    for k = 1:nAlgos
        if sum(ok) < MIN_ROWS || numel(unique(yBin(ok, k))) < MIN_DISTINCT || ...
                numel(unique(featRaw(ok, j))) < MIN_DISTINCT
            continue;
        end
        c = corrcoef(yBin(ok, k), featRaw(ok, j));
        if isfinite(c(1, 2)), rbMat(j, k) = c(1, 2); end
    end
end

overlap = table();
if ~isempty(existing)
    near = cell(numel(survivors), 1);
    rNear = zeros(numel(survivors), 1);
    for s = 1:numel(survivors)
        rr = abs(corr(feat(:, survivors(s)), existProc, 'rows', 'pairwise'));
        rr(isnan(rr)) = 0;
        [rNear(s), kNear] = max(rr);
        near{s} = enames{kNear};
    end
    overlap = table(names(survivors)', rNear, near, 'VariableNames', {'feature', 'maxAbsR', 'nearestExisting'});
end

say('== rank: point-biserial against the binary label, per algorithm ==\n');
say('what PYTHIA predicts and TRACE draws footprints from, so it can order the\n');
say('survivors differently from the check above\n');
say('%-28s %s %7s\n', 'feature', strjoin(cellfun(@(c) sprintf('%10s', clip(c, 9)), algos, 'UniformOutput', false), ' '), 'spread');
[~, order] = sort(-max(abs(rbMat(survivors, :)), [], 2));
for j = survivors(order)
    say('%-28s %s %7.3f\n', lab(names{j}, 28), strjoin(arrayfun(@(x) sprintf('%+10.3f', x), rbMat(j, :), 'UniformOutput', false), ' '), ...
        max(rbMat(j, :)) - min(rbMat(j, :)));
end
say('\n');

if ~isempty(existing)
    say('== rank: overlap with %d existing features ==\n', numel(enames));
    say(['whether the set already measures this. A duplicate does no harm, since SIFTED\n' ...
         'clusters the two and keeps one, but it buys nothing either\n']);
    say('%-28s %7s  %-28s\n', 'feature', 'max|r|', 'nearest existing');
    [~, order] = sort(-overlap.maxAbsR);
    for s = order'
        say('%-28s %7.3f  %-28s\n', lab(overlap.feature{s}, 28), overlap.maxAbsR(s), lab(overlap.nearestExisting{s}, 28));
    end
    say('\n');
end

poolNames = names(survivors);
poolKind = repmat({'candidate'}, 1, numel(survivors));
poolMat = feat(:, survivors);
nLeftOut = 0;
if ~isempty(existing)
    % SIFTED clusters only the features that pass its correlation filter, so an
    % existing feature that would fail it -- a constant after PRELIM's
    % bounding, say -- never reaches the clustering. Leave it out here too.
    eKeep = keptExist;
    nLeftOut = sum(~eKeep);
    poolNames = [poolNames, enames(eKeep)];
    poolKind = [poolKind, repmat({'existing'}, 1, sum(eKeep))];
    poolMat = [poolMat, existProc(:, eKeep)];
end
clusters = {};
say('== rank: the clusters SIFTED would form ==\n');
if nLeftOut > 0
    say('  %d existing feature(s) left out: they would not pass SIFTED''s correlation filter.\n', nLeftOut);
end
npool = numel(poolNames);
if npool <= max(a.K, 3)
    plural = 's';
    if npool == 1, plural = ''; end
    say(['  %d column%s is not more than K = %d, so SIFTED skips the clustering\n' ...
         '  and keeps all of them (core/SIFTED.m, "Fewer features than clusters").\n\n'], npool, plural, a.K);
else
    grp = siftedClusters(poolMat, a.K, struct('seed', a.Seed, 'MaxIter', a.MaxIter, ...
        'Replicates', a.Replicates));
    say(['  k-means on correlation distance into opts.sifted.K clusters, with SIFTED''s\n' ...
         '  own settings and seed (core/SIFTED.m, `kmeans(Xaux''`). It then keeps exactly\n' ...
         '  one column from each (core/SIFTED.m, `out.selvars(decoder)`), so columns\n' ...
         '  sharing a cluster are competing and all but one of them will be dropped\n' ...
         '  whatever you add to the set.\n']);
    for g = 1:a.K
        members = find(grp == g);
        if isempty(members), continue; end
        tags = cell(1, numel(members));
        for t = 1:numel(members)
            tags{t} = lab(poolNames{members(t)}, 24);
            if ~isempty(existing) && strcmp(poolKind{members(t)}, 'existing')
                tags{t} = [tags{t} ' (existing)'];
            end
        end
        clusters{end + 1} = poolNames(members); %#ok<AGROW>
        say('    cluster %d: %s\n', g, strjoin(tags, ', '));
    end
    nused = numel(unique(grp(~isnan(grp))));
    say('  %d columns in %d clusters, so the set comes out of selection\n  at %d columns however many go in.\n\n', ...
        npool, nused, nused);
end

incremental = table();
if ~isempty(existing)
    xExisting = existProc;
    xPool = feat(:, aliveIdx);
    say('== rank: incremental value, %d-fold CV AUC, existing vs existing + survivors ==\n', CV_FOLDS);
    say(['SIFTED''s filter picks the survivors again inside each fold, from the training\n' ...
         'instances only, so the held-out outcomes never choose the inputs they are\n' ...
         'scored on. PRELIM''s processing is fitted once on all the instances; it uses no\n' ...
         'good/bad labels.\n']);
    say('%-16s %9s %11s %8s %9s\n', 'algorithm', 'existing', '+survivors', 'gain', 'headroom');
    rows = {};
    for k = 1:nAlgos
        y = yBin(:, k);
        nMinority = min(sum(y), numel(y) - sum(y));
        if numel(unique(y)) < MIN_DISTINCT
            say('%-16s  single class, skipped\n', lab(algos{k}, 16));
            continue;
        end
        if nMinority < CV_FOLDS
            say('%-16s  %d in the smaller class, too few for %d-fold, skipped\n', lab(algos{k}, 16), nMinority, CV_FOLDS);
            continue;
        end
        [s1, s2] = cvGain(xExisting, xPool, yProc, yBin, k, CV_FOLDS, a.Rho, a.Pval);
        rows(end + 1, :) = {algos{k}, s1, s2}; %#ok<AGROW>
        say('%-16s %9.3f %11.3f %+8.3f %9.3f\n', lab(algos{k}, 16), s1, s2, s2 - s1, 1 - s1);
    end
    say(['  read the gain against the headroom beside it: a small gain on an already-high\n' ...
         '  baseline is a ceiling effect, not evidence the candidates add nothing\n\n']);
    if ~isempty(rows)
        incremental = cell2table(rows, 'VariableNames', {'algorithm', 'aucExisting', 'aucWithSurvivors'});
    end
end

say('== rank: ordered ==\n');
say('on |rho| against the performance values, because that is what decides whether\n');
say('SIFTED keeps the feature. ''on'' names the algorithm each figure belongs to; the\n');
say('two can be different algorithms, and either column can order the set its own\n');
say('way. Discount a candidate whose overlap above is near 1 however high its rho --\n');
say('the order below does not apply that discount for you.\n');
say('%-28s %8s %-11s %9s %-11s %7s\n', 'feature', '|rho| Y', ' on', '|r| Ybin', ' on', 'spread');
[~, order] = sort(-max(abs(rMat(survivors, :)), [], 2));
for j = survivors(order)
    [ry, ky] = max(abs(rMat(j, :)));
    [rb, kb] = max(abs(rbMat(j, :)));
    say('%-28s %8.3f %-11s %9.3f %-11s %7.3f\n', lab(names{j}, 28), ry, [' ' lab(algos{ky}, 10)], ...
        rb, [' ' lab(algos{kb}, 10)], max(rMat(j, :)) - min(rMat(j, :)));
end

% ---- yield --------------------------------------------------------------
say('\n== yield ==\n');
say('  %d of %d candidates evaluated in this run survive both checks.\n', numel(survivors), m);
say('  Report that against every candidate ever evaluated, not just this run''s.\n');

if nargout > 0
    r = struct();
    r.features = names;
    r.algorithms = algos;
    r.neverGood = never;
    r.removed = removedIds;
    r.overLimit = overLimit;
    r.degeneracy = table(names(:), alive(:), degen, 'VariableNames', {'feature', 'alive', 'note'});
    r.rho = rMat;
    r.pval = pMat;
    r.passes = passes;
    r.survivors = names(survivors);
    r.pointBiserial = rbMat;
    r.overlap = overlap;
    r.clusters = clusters;
    r.incremental = incremental;
    varargout{1} = r;
end
end

% =========================================================================
% Helpers
% =========================================================================
function tf = isFlag(x)
tf = isscalar(x) && (islogical(x) || isnumeric(x));
end

function say = makePrinter(enabled)
% makePrinter  fprintf when printing is on, a no-op otherwise.
if enabled
    say = @(varargin) fprintf(varargin{:});
else
    say = @(varargin) [];
end
end

function s = lab(name, w)
% lab  Feature names run long; keep the tail, which is what distinguishes them.
if numel(name) <= w
    s = name;
else
    s = ['..' name(end - w + 3:end)];
end
end

function s = clip(name, w)
% clip  The first w characters of a name.
s = name(1:min(end, w));
end

function [ids, names, X, src] = readNumericCsv(path)
% readNumericCsv  Id column, then every numeric column as a matrix. A column
%   named source, in any case, is returned as text and is not a feature, as
%   INIT reads it.
[header, cols, cells] = readCsv(path);
ids = cells(:, 1);
isSrc = strcmpi(strtrim(header), 'source');
isSrc(1) = false;
src = {};
if any(isSrc)
    src = strtrim(cells(:, find(isSrc, 1)));
end
keep = false(1, numel(header));
for c = 2:numel(header)
    keep(c) = isnumeric(cols{c}) && ~isSrc(c);
end
if ~any(keep)
    error('evaluate:noColumns', '%s: no numeric columns after the id column', path);
end
names = header(keep);
X = [cols{keep}];
end

function names = dropPrefix(names, prefix)
% dropPrefix  Drop the feature_ / algo_ column-naming prefix, ignoring case,
%   as INIT does when it reads metadata.csv (core/INIT.m, `strrep(data.featlabels, 'feature_', '')`).
for c = 1:numel(names)
    if strncmpi(names{c}, prefix, numel(prefix)) && numel(names{c}) > numel(prefix)
        names{c} = names{c}(numel(prefix) + 1:end);
    end
end
end

function Xb = alignRows(idsA, idsB, Xb, what)
% alignRows  Reorder the rows of Xb, keyed by idsB, into the order of idsA.
[found, pos] = ismember(idsA, idsB);
if ~all(found)
    missing = idsA(~found);
    error('evaluate:idsAbsent', '%s: %d ids absent, e.g. %s', what, numel(missing), ...
        strjoin(missing(1:min(3, end))', ', '));
end
Xb = Xb(pos, :);
end

function varargout = runPrelim(X, Y, opts, mode)
% runPrelim  Call the toolkit's PRELIM without its progress messages.
%   Returns Ybin, or with mode 'processed' the processed X and Y.
if nargin < 4, mode = 'labels'; end
[~, Xp, Yp, out] = evalcPrelim(X, Y, opts);
if strcmp(mode, 'processed')
    varargout = {Xp, Yp};
else
    varargout = {out.Ybin};
end
end

function [txt, Xp, Yp, out] = evalcPrelim(X, Y, opts) %#ok<INUSD,STOUT> used inside evalc
txt = evalc('[Xp, Yp, out] = PRELIM(X, Y, opts);');
end

function sel = siftedSelect(X, Y, Ybin, rho, pval)
% siftedSelect  Columns of X the toolkit's SIFTED keeps on correlation.
%   K = Inf makes SIFTED return straight after its correlation filter, before
%   the clustering and the GA; parallel = false keeps it off any pool.
sopts = struct('rho', rho, 'pval', pval, 'K', Inf, 'parallel', false);
labels = arrayfun(@(i) sprintf('f%d', i), 1:size(X, 2), 'UniformOutput', false);
[~, ~, out] = evalcSifted(X, Y, Ybin, labels, sopts);
sel = out.selvars;
end

function [txt, Xs, out] = evalcSifted(X, Y, Ybin, labels, opts) %#ok<INUSD,STOUT> used inside evalc
txt = evalc('[Xs, out] = SIFTED(X, Y, Ybin, labels, opts);');
end

function [r, p] = quadFit(x, y)
% quadFit  Multiple R for y ~ 1 + x + x^2 and its F-test p, pairwise-complete.
%   Pearson scores a U-shape near zero, so a feature that predicts
%   performance on both sides of a turning point fails the correlation check
%   at nothing. This is what finds those before they are discarded in silence.
r = 0;
p = 1;
ok = ~isnan(x) & ~isnan(y);
if sum(ok) < 10 || numel(unique(x(ok))) < 3, return; end
xs = x(ok);
ys = y(ok);
if all(abs(ys - ys(1)) <= 1e-8 + 1e-5 * abs(ys(1))), return; end
design = [ones(numel(xs), 1), xs, xs .^ 2];
beta = design \ ys;
sstot = sum((ys - mean(ys)) .^ 2);
if sstot <= 0, return; end
r2 = max(0, 1 - sum((ys - design * beta) .^ 2) / sstot);
dfres = numel(xs) - 3;
if dfres <= 0, return; end
if r2 >= 1
    r = 1;
    p = 0;
    return;
end
f = (r2 / 2) / ((1 - r2) / dfres);
r = sqrt(r2);
p = betainc(dfres / (dfres + 2 * f), dfres / 2, 1);  % upper tail of F(2, dfres)
end

function grp = siftedClusters(M, K, s)
% siftedClusters  Group columns of M the way SIFTED does (core/SIFTED.m, `kmeans(Xaux'`).
%   kmeans on correlation distance, over features as points, with SIFTED's
%   MaxIter, Replicates and seed. Every column is complete by now: the
%   instances with a gap were removed, as INIT removes them, and a column with
%   too many gaps or an infinite value failed the degeneracy check.
M = M';
prev = rng;
restore = onCleanup(@() rng(prev));
rng(s.seed, 'twister');
args = {'Distance', 'correlation', 'MaxIter', s.MaxIter, 'Replicates', s.Replicates};
if ~isacompat.isOctave()
    args = [args, {'OnlinePhase', 'on'}];
end
grp = kmeans(M, K, args{:});
end

function [aucE, aucC] = cvGain(xE, xPool, yProc, yBin, k, folds, rho, pval)
% cvGain  Mean K-fold ROC AUC of an L2 logistic regression for algorithm k:
%   on the existing set, and on the existing set plus the candidates SIFTED's
%   filter keeps. The filter runs inside each fold on the training instances
%   only, so the held-out outcomes never take part in choosing the inputs.
%   Folds are stratified and deterministic: each class's instances are dealt
%   round-robin in file order, so MATLAB and Octave give the same result.
y = yBin(:, k);
fold = zeros(numel(y), 1);
for cls = [0 1]
    idx = find(y == cls);
    fold(idx) = mod(0:numel(idx) - 1, folds) + 1;
end
nE = size(xE, 2);
aucsE = zeros(1, folds);
aucsC = zeros(1, folds);
for f = 1:folds
    tr = fold ~= f;
    te = ~tr;
    keep = [];
    if ~isempty(xPool)
        try
            sel = siftedSelect([xE(tr, :), xPool(tr, :)], yProc(tr, :), yBin(tr, :), rho, pval);
            keep = sel(sel > nE) - nE;
        catch err
            if ~strcmp(err.identifier, 'ISA:SIFTED:tooFewFeatures'), rethrow(err); end
        end
    end
    wE = fitLogistic(xE(tr, :), y(tr));
    aucsE(f) = rocAuc([ones(sum(te), 1), xE(te, :)] * wE, y(te));
    xC = [xE, xPool(:, keep)];
    wC = fitLogistic(xC(tr, :), y(tr));
    aucsC(f) = rocAuc([ones(sum(te), 1), xC(te, :)] * wC, y(te));
end
aucE = mean(aucsE);
aucC = mean(aucsC);
end

function w = fitLogistic(X, y)
% fitLogistic  Newton's method for logistic loss + 0.5*||w||^2, intercept unpenalised.
A = [ones(size(X, 1), 1), X];
w = zeros(size(A, 2), 1);
pen = eye(size(A, 2));
pen(1, 1) = 0;
for it = 1:100
    pr = 1 ./ (1 + exp(-A * w));
    g = A' * (pr - y) + pen * w;
    H = A' * bsxfun(@times, A, pr .* (1 - pr)) + pen + 1e-10 * eye(size(A, 2));
    step = H \ g;
    w = w - step;
    if max(abs(step)) < 1e-10, break; end
end
end

function auc = rocAuc(score, y)
% rocAuc  Area under the ROC curve via the rank-sum statistic, ties averaged.
pos = y == 1;
np = sum(pos);
nn = sum(~pos);
if np == 0 || nn == 0
    auc = NaN;
    return;
end
[s, order] = sort(score);
rk = zeros(size(score));
i = 1;
n = numel(score);
while i <= n
    j = i;
    while j < n && s(j + 1) == s(i)
        j = j + 1;
    end
    rk(order(i:j)) = (i + j) / 2;
    i = j + 1;
end
auc = (sum(rk(pos)) - np * (np + 1) / 2) / (np * nn);
end

function [names, cols, cells] = readCsv(path)
% readCsv  Every column of a CSV, numeric where each cell is a number or blank.
%   Read by hand rather than with readtable, which guesses the delimiter
%   (MATLAB picks '_' on some narrow files), renames headers that are not
%   valid identifiers, and in Octave fails on any empty cell. The delimiter
%   is whichever of comma, semicolon or tab the header holds most of. A
%   blank cell, or NaN spelled out, is read as NaN; any other cell that is
%   not a number makes its column text. cells keeps every cell as written.
if exist(path, 'file') ~= 2
    error('readCsv:cannotOpen', 'cannot open %s', path);
end
txt = fileread(path);
if ~isempty(txt) && double(txt(1)) == 65279, txt = txt(2:end); end  % BOM
lines = regexp(txt, '\r?\n', 'split');
lines = lines(~cellfun(@(l) isempty(strtrim(l)), lines));
if isempty(lines)
    error('readCsv:empty', '%s is empty', path);
end
delims = {',', ';', sprintf('\t')};
counts = cellfun(@(d) sum(lines{1} == d), delims);
[top, best] = max(counts);
delim = ',';
if top > 0, delim = delims{best}; end
names = splitLine(lines{1}, delim);
cells = cell(numel(lines) - 1, numel(names));
for i = 2:numel(lines)
    f = splitLine(lines{i}, delim);
    f(end + 1:numel(names)) = {''};
    cells(i - 1, :) = f(1:numel(names));
end
% A line of nothing but delimiters, as spreadsheets export below the data, is
% not an instance. readtable skips it, and so does INIT; skip it here too.
cells = cells(~all(cellfun(@(c) isempty(strtrim(c)), cells), 2), :);
cols = cell(1, numel(names));
for k = 1:numel(names)
    s = strtrim(cells(:, k));
    x = str2double(s);
    blank = cellfun(@isempty, s);
    lit = ~cellfun(@isempty, regexpi(s, '^[+-]?(nan|inf|infinity)$', 'once'));
    if all((~isnan(x) & imag(x) == 0) | blank | lit)
        x = real(x);
        x(blank) = NaN;
        cols{k} = x;
    else
        cols{k} = cells(:, k);
    end
end
end

function f = splitLine(line, delim)
% splitLine  Split one CSV line, honouring double-quoted fields.
if ~any(line == '"')
    f = strsplit(line, delim, 'CollapseDelimiters', false);
    return;
end
f = {};
buf = '';
inq = false;
i = 1;
while i <= numel(line)
    ch = line(i);
    if inq
        if ch == '"' && i < numel(line) && line(i + 1) == '"'
            buf(end + 1) = '"'; %#ok<AGROW>
            i = i + 1;
        elseif ch == '"'
            inq = false;
        else
            buf(end + 1) = ch; %#ok<AGROW>
        end
    elseif ch == '"'
        inq = true;
    elseif ch == delim
        f{end + 1} = buf; %#ok<AGROW>
        buf = '';
    else
        buf(end + 1) = ch; %#ok<AGROW>
    end
    i = i + 1;
end
f{end + 1} = buf;
end
