# INIT

Read and filter instance metadata

## Syntax

```
[data,extra] = INIT(rootdir,opts)
[data,extra] = INIT(rootdir,opts,trainedModel)
```

## Description

`[data,extra] = INIT(rootdir,opts)` reads `rootdir/metadata.csv`, keeps the features and algorithms listed in `opts.selvars.feats` and `opts.selvars.algos` (all of them when these fields are absent), and returns the matrices the other stages need. It removes instances with a missing feature or performance value and names them in a warning. It never removes a feature or an algorithm. If more than `opts.prelim.nanThreshold` of the instances have a missing value, it raises `ISA:INIT:incompleteData`. An infinite value raises `ISA:INIT:nonFiniteData`.

`[data,extra] = INIT(rootdir,opts,trainedModel)` reads `rootdir/metadata_test.csv` for evaluation. It checks that the test file has the trained model's features in the same order, and aligns the algorithm columns with the trained model: known algorithms go to their trained position, new algorithms are appended, and trained algorithms missing from the test file get a column of `NaN`. Instances with a missing feature value are removed under the same `opts.prelim.nanThreshold` limit. Missing performance values are permitted.

`InstanceSpace.build` exposes this as the first stage, `init`. Its output is cached in `model.init.data` for subsequent `prelim` runs. Both build and explore callbacks report `init` before `prelim`.

## Examples

### Read the reference metadata

```matlab
opts = ISAdefaults(struct());
data = INIT('test/data/', opts);
size(data.X)          % instances x features
data.algolabels       % algorithm names, without the algo_ prefix
```

### Read only some algorithms

```matlab
opts.selvars.algos = {'algo_NB', 'algo_KNN', 'algo_RandF'};
data = INIT('test/data/', opts);
```

## Input Arguments

### `rootdir` — Data folder

*character vector*

Folder that contains `metadata.csv` (training) or `metadata_test.csv` (evaluation). Must end with a file separator.

### `opts` — Toolbox options

*structure*

The complete options structure. INIT reads `opts.selvars.feats` and `opts.selvars.algos`, cell arrays of column names including their `feature_`/`algo_` prefix. The prefix is required because it is what identifies a column as a feature or an algorithm. In training mode, a name that matches no column raises `ISA:INIT:unmatchedColumns`. INIT also reads `opts.prelim.nanThreshold`, the largest fraction of instances it may remove for missing values (default `0.05`).

### `trainedModel` — Trained model

*structure*

The `model` property of a built `InstanceSpace` object. Its presence selects evaluation mode.

## Output Arguments

### `data` — Metadata

*structure*

#### `data.instlabels` — Instance names

From the `Instances` column.

#### `data.X`, `data.Xraw` — Features

Numeric matrix; both are the unprocessed values at this point.

#### `data.Y`, `data.Yraw` — Performance

Numeric matrix; both are the unprocessed values at this point.

#### `data.algolabels` — Algorithm names

Without the `algo_` prefix.

#### `data.featlabels` — Feature names

Training mode only, without the `feature_` prefix.

#### `data.S` — Instance sources

Categorical vector, present only when the file has a `source` column.

### `extra` — Evaluation bookkeeping

*structure*

In training mode: `rows`, the row numbers in `metadata.csv` of the instances kept, and `nrows`, the number of rows in `metadata.csv`. `InstanceSpace` stores them in `model.init` so that `opts.selvars.fileidx` selects the intended rows. In evaluation mode: `featlabelsAll`, `modelalgos` (number of trained algorithms), `newalgos` (algorithms new in the test file), `nalgos` and `ninst`.

## Tips

- See [Metadata File Format](MetadataFormat.html) for the file layout.
- Evaluation fails with `ISA:InstanceSpace:featureOrderMismatch` when `metadata_test.csv` lists its features in a different order from the training file.

## Version History

### Unreleased — Missing values remove instances, not features

INIT no longer removes features with missing values, and no longer returns `data.discardedFeatures`. It removes instances with missing values, up to `opts.prelim.nanThreshold` (now `0.05`, previously a per-feature fraction of `0.20`), and raises `ISA:INIT:incompleteData` above that. Infinite values raise `ISA:INIT:nonFiniteData`. In training mode, `extra` returns the kept rows of `metadata.csv`. Evaluation with a model built by v0.9.2 or earlier still removes the features that model recorded.

### Unreleased — Unmatched column names raise an error

In training mode, a name in `opts.selvars.feats` or `opts.selvars.algos` that is not a column of `metadata.csv` raises `ISA:INIT:unmatchedColumns`. Previously it was ignored without a warning.

### v0.9.2 — Independent pipeline stage

`InstanceSpace` exposes `init` as a selectable build stage, retains its output for preprocessing reruns, and reports it through build and explore callbacks.

### v0.9.1 — Introduced

Replaces two separate readers inside `InstanceSpace` (build and explore) with one function.

## References

- Smith-Miles, K. & Muñoz, M.A. (2023). Instance Space Analysis for Algorithm Testing. *ACM Computing Surveys*, 55(12), Article 255. <https://doi.org/10.1145/3572895>

## See Also

`PRELIM` | `InstanceSpace` | [Metadata File Format](MetadataFormat.html)
