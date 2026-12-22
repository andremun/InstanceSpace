function [data, extra] = INIT(rootdir, opts, trainedModel)
% INIT  Load and filter instance-space metadata (build or explore time).
%
%   Training mode  (2 args): [data, extra] = INIT(rootdir, opts)
%     Reads rootdir/metadata.csv, applies opts.selvars.feats/.algos
%     column filtering, raising an error for a name that is not in the
%     file, and removes instances with missing values. It
%     never drops a feature or an algorithm. If more than
%     opts.prelim.nanThreshold of the instances have a missing value, or
%     any value is infinite, it raises an error instead.
%
%   Evaluation mode (3 args): [data, extra] = INIT(rootdir, opts, trainedModel)
%     Reads rootdir/metadata_test.csv, applies the same opts.selvars
%     filtering, validates the feature set/order against trainedModel
%     (a previously-built InstanceSpace object's obj.model), and
%     reconciles algorithm columns against trainedModel.data.algolabels:
%     known algorithms line up by name at their trained column position,
%     unseen ones are appended as new columns (NaN for training-only
%     algorithms). Instances with missing features are removed under the
%     same opts.prelim.nanThreshold limit; missing outcomes are allowed.
%
%   InstanceSpace exposes this as its first build stage, 'init', and
%   retains its output in model.init.data for independent PRELIM reruns.
%   Both build and explore report 'init' through their onStage callback.
%
%   Inputs
%     rootdir - directory containing metadata.csv (training mode) or
%               metadata_test.csv (evaluation mode), trailing slash
%     opts    - the full opts struct (obj.opts in training mode,
%               trainedModel.opts in evaluation mode)
%     trainedModel - (optional) a previously-built InstanceSpace object's
%               obj.model; presence selects evaluation mode
%
%   Outputs
%     data  - struct: instlabels, S (if a 'source' column is present), X,
%             Y, Xraw, Yraw, algolabels. Training mode also: featlabels
%             (evaluation mode's equivalent is finalised later by the
%             caller, after featsel.idx subsetting -- see extra.featlabelsAll)
%     extra - training mode: struct with rows (row numbers in
%             metadata.csv of the instances kept, for
%             opts.selvars.fileidx) and nrows (rows in metadata.csv)
%             evaluation mode: struct with featlabelsAll (feature labels,
%             'feature_'-prefixed, after opts.selvars.feats filtering but
%             before featsel.idx subsetting), modelalgos, newalgos, nalgos,
%             ninst -- all needed by the caller's downstream
%             PRELIM/normalisation/featsel step, which must treat the
%             first modelalgos columns of data.Y differently from newly
%             appended ones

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

narginchk(2, 3);
isEvalMode = nargin == 3;
extra = struct();

if isEvalMode
    fprintf('[EXPLORE] Loading metadata_test.csv.\n');
    datafile = [rootdir 'metadata_test.csv'];
else
    fprintf('[BUILD] Loading metadata.csv.\n');
    datafile = [rootdir 'metadata.csv'];
end
Xbar = readtable(datafile);
varlabels = Xbar.Properties.VariableNames;
isname   = strcmpi(varlabels, 'instances');
isfeat   = strncmpi(varlabels, 'feature_', 8);
isalgo   = strncmpi(varlabels, 'algo_', 5);
issource = strcmpi(varlabels, 'source');

data = struct();
data.instlabels = Xbar{:,isname};
if isnumeric(data.instlabels)
    data.instlabels = num2cell(data.instlabels);
    data.instlabels = cellfun(@(x) num2str(x), data.instlabels, 'UniformOutput', false);
end
if any(issource)
    data.S = categorical(Xbar{:,issource});
end
data.X = Xbar{:,isfeat};
data.Y = Xbar{:,isalgo};

if isEvalMode
    % ---------------------------------------------------------------
    [ninst, nalgos] = size(data.Y);

    % Mirror the training-mode opts.selvars.algos restriction: without
    % this, data.Y/algolabels keep every raw algo_ column from
    % metadata_test.csv, so an algorithm deliberately excluded from
    % training via opts.selvars.algos looks like a "new" algorithm to
    % the reconciliation step below -- appended as an extra column with
    % real performance data but no trained classifier -- instead of
    % simply being excluded from evaluation the same way it was
    % excluded from training.
    algolabelsAll = varlabels(isalgo);
    if isfield(opts, 'selvars') && isfield(opts.selvars, 'algos')
        isselalgo = false(1, length(algolabelsAll));
        for i = 1:length(opts.selvars.algos)
            isselalgo = isselalgo | strcmp(algolabelsAll, opts.selvars.algos{i});
        end
        data.Y = data.Y(:,isselalgo);
        algolabelsAll = algolabelsAll(isselalgo);
        nalgos = size(data.Y, 2);
    end

    % Mirror the training-mode opts.selvars.feats restriction (applied at
    % build time, before PRELIM computed model.prelim.hibound/lobound/
    % minX/etc, all of which are sized to the RESTRICTED feature count):
    % without this, data.X keeps every raw feature_ column from
    % metadata_test.csv, and the bound-clipping below fails with a
    % dimension mismatch against those restricted-size arrays -- or, if
    % it happened not to error, featsel.idx would silently select the
    % wrong columns positionally instead of the intended named features.
    featlabelsAll = varlabels(isfeat);
    if isfield(opts, 'selvars') && isfield(opts.selvars, 'feats')
        isselfeat = false(1, length(featlabelsAll));
        for i = 1:length(opts.selvars.feats)
            isselfeat = isselfeat | strcmp(featlabelsAll, opts.selvars.feats{i});
        end
        data.X = data.X(:,isselfeat);
        featlabelsAll = featlabelsAll(isselfeat);
    end
    % Models built with v0.9.2 or earlier dropped features with missing
    % values and recorded them here. Current builds never drop features.
    if isfield(trainedModel.data, 'discardedFeatures')
        keep = ~ismember(featlabelsAll, trainedModel.data.discardedFeatures);
        data.X = data.X(:,keep);
        featlabelsAll = featlabelsAll(keep);
    end
    % The retained schema must match the fitted transform width.
    if numel(featlabelsAll) ~= numel(trainedModel.prelim.lambdaX)
        error('ISA:InstanceSpace:featureCountMismatch', ...
            ['metadata_test.csv has %d feature column(s) after applying ' ...
             'opts.selvars.feats, but the trained model expects %d ' ...
             '(models built with v0.9.2 or earlier may have dropped features ' ...
             'with missing values). Check that metadata_test.csv has the ' ...
             'same feature_ columns as metadata.csv.'], ...
            numel(featlabelsAll), numel(trainedModel.prelim.lambdaX));
    end
    % A count match alone doesn't guarantee the same feature ORDER: every
    % bound-clipping/Box-Cox/normalisation step downstream indexes
    % trainedModel.prelim.hibound/lobound/lambdaX/etc positionally, so if
    % metadata_test.csv lists its feature_ columns in a different order
    % than metadata.csv did, columns would be silently misaligned --
    % normalised/clipped with the wrong feature's parameters -- instead
    % of erroring. Only checkable for models that retained the training
    % order (featsel.labels); older saved models without it just skip
    % this extra check.
    if isfield(trainedModel.featsel, 'labels')
        testLabels = strrep(featlabelsAll, 'feature_', '');
        if ~isequal(testLabels(:), trainedModel.featsel.labels(:))
            error('ISA:InstanceSpace:featureOrderMismatch', ...
                ['metadata_test.csv''s feature_ columns are not in the same order ' ...
                 'as the trained model''s (after applying opts.selvars.feats). ' ...
                 'Expected order: %s. Got: %s. Reorder metadata_test.csv''s columns ' ...
                 'to match metadata.csv.'], ...
                strjoin(trainedModel.featsel.labels, ', '), strjoin(testLabels, ', '));
        end
    end

    % Reconcile test algorithms against the trained model's: known
    % algorithms line up by name, unseen ones are appended as new
    % columns (NaN for training-only algorithms).
    data.algolabels = strrep(algolabelsAll, 'algo_', '');
    algoexist = zeros(1, nalgos);
    for ii = 1:nalgos
        aux = find(strcmpi(strtrim(data.algolabels{ii}), strtrim(trainedModel.data.algolabels)));
        if ~isempty(aux)
            algoexist(ii) = aux;
        end
    end
    newalgos  = sum(algoexist == 0);
    modelalgos = length(trainedModel.data.algolabels);
    Yaux  = NaN + ones(ninst, modelalgos+newalgos);
    lblaux = trainedModel.data.algolabels;
    acc = modelalgos + 1;
    for ii = 1:nalgos
        if algoexist(ii) == 0
            Yaux(:,acc) = data.Y(:,ii);
            lblaux(:,acc) = data.algolabels(ii);
            acc = acc + 1;
        else
            Yaux(:,algoexist(ii)) = data.Y(:,ii);
        end
    end
    data.Y = Yaux;
    data.algolabels = lblaux;
    nalgos = size(data.Y, 2);

    % Test outcomes may be missing: classifier scoring excludes them.
    data = removeIncompleteInstances(data, featlabelsAll, data.algolabels, ...
        false, opts.prelim.nanThreshold);
    data.Xraw = data.X;
    data.Yraw = data.Y;

    extra.featlabelsAll = featlabelsAll;
    extra.modelalgos = modelalgos;
    extra.newalgos = newalgos;
    extra.nalgos = nalgos;
    extra.ninst = size(data.X, 1);
else
    % ---------------------------------------------------------------
    data.featlabels = varlabels(isfeat);
    if isfield(opts, 'selvars') && isfield(opts.selvars, 'feats')
        isselfeat = selectColumns(data.featlabels, opts.selvars.feats, ...
            'opts.selvars.feats', 'feature_');
        fprintf('[BUILD] Using the following features: %s\n', strjoin(data.featlabels(isselfeat), ' '));
        data.X = data.X(:,isselfeat);
        data.featlabels = data.featlabels(isselfeat);
    end

    data.algolabels = varlabels(isalgo);
    if isfield(opts, 'selvars') && isfield(opts.selvars, 'algos')
        isselalgo = selectColumns(data.algolabels, opts.selvars.algos, ...
            'opts.selvars.algos', 'algo_');
        fprintf('[BUILD] Using the following algorithms: %s\n', strjoin(data.algolabels(isselalgo), ' '));
        data.Y = data.Y(:,isselalgo);
        data.algolabels = data.algolabels(isselalgo);
    end

    [data, keep] = removeIncompleteInstances(data, data.featlabels, data.algolabels, ...
        true, opts.prelim.nanThreshold);
    % opts.selvars.fileidx lists rows of metadata.csv, so keep the mapping
    % from the retained instances back to those rows.
    extra.rows = find(keep);
    extra.nrows = numel(keep);
    ninst = size(data.X, 1);
    nuinst = size(unique(data.X, 'rows'), 1);
    if nuinst/ninst < 0.5
        warning('-> There are too many repeated instances. It is unlikely that this run will produce good results.');
    end

    data.Xraw = data.X;
    data.Yraw = data.Y;
    data.featlabels = strrep(data.featlabels, 'feature_', '');
    data.algolabels = strrep(data.algolabels, 'algo_', '');
end

end

% =========================================================================
function selected = selectColumns(labels, names, option, prefix)
% Mark the columns listed in opts.selvars. A name that matches no column is
% an error: ignoring it would fit fewer columns than the user asked for.
names = cellfun(@char, names, 'UniformOutput', false);
unmatched = names(~ismember(names, labels));
if ~isempty(unmatched)
    error('ISA:INIT:unmatchedColumns', ...
        ['%s lists names that are not %s columns of metadata.csv: %s. ' ...
         'Use the full column names, including the ''%s'' prefix.'], ...
        option, prefix, strjoin(unmatched(:)', ', '), prefix);
end
selected = ismember(labels, names);
end

% =========================================================================
function [data, keep] = removeIncompleteInstances(data, featlabels, algolabels, needY, threshold)
% The researcher is responsible for complete metadata, so INIT never drops
% a feature or an algorithm. It removes instances with missing values only
% while they are at most the fraction threshold of the file, and lists
% them. Past that, or for an infinite value, it stops.
featlabels = strrep(featlabels, 'feature_', '');
algolabels = strrep(algolabels, 'algo_', '');
names = cellstr(string(data.instlabels));

infX = isinf(data.X);
infY = isinf(data.Y);
if any(infX(:)) || any(infY(:))
    bad = any(infX, 2) | any(infY, 2);
    error('ISA:INIT:nonFiniteData', ...
        'Replace the infinite values in columns %s, for instances: %s.', ...
        strjoin([featlabels(any(infX, 1)), algolabels(any(infY, 1))], ', '), ...
        strjoin(names(bad), ', '));
end

missX = isnan(data.X);
missY = isnan(data.Y) & needY;   % test outcomes may be missing
bad = any(missX, 2) | any(missY, 2);
keep = ~bad;
if ~any(bad), return; end

ninst = numel(bad);
% Compare fractions: threshold*ninst can round below an integer and reject
% a file whose missing fraction equals the threshold.
if mean(bad) > threshold
    counts = [sum(missX, 1), sum(missY, 1)];
    labels = [featlabels(:)', algolabels(:)'];
    cols = find(counts > 0);
    detail = strjoin(arrayfun(@(k) sprintf('%s (%d)', labels{k}, counts(k)), ...
        cols, 'UniformOutput', false), ', ');
    error('ISA:INIT:incompleteData', ...
        ['%d of %d instances (%.1f%%) have missing values, more than ' ...
         'opts.prelim.nanThreshold (%.1f%%) allows. Missing values per ' ...
         'column: %s. Complete these values, or remove the affected columns ' ...
         'or instances from the metadata.'], ...
        sum(bad), ninst, 100*mean(bad), 100*threshold, detail);
end

warning('ISA:INIT:incompleteInstances', ...
    'Removing %d of %d instances with missing values: %s.', ...
    sum(bad), ninst, strjoin(names(bad), ', '));
data.X = data.X(~bad,:);
data.Y = data.Y(~bad,:);
data.instlabels = data.instlabels(~bad);
if isfield(data, 'S')
    data.S = data.S(~bad);
end
end
