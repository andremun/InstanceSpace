# Where everything lives

Load this to find a quantity: its field in a built model, its file in an
export, or the figure that shows it. `SKILL.md` carries the rules for
reading them, under the same heading; this file only says where they are.

## In the model and in an export

| What you want | In the model | In an export |
|---|---|---|
| Settings actually used | `model.opts` | — (`options.json`, if the run kept it) |
| Instance / feature / algorithm names | `model.data.instlabels` / `.featlabels` / `.algolabels` | the row and column headers of any export |
| Raw feature values | `model.data.Xraw` | `feature_raw.csv` |
| Feature values used by the pipeline | `model.data.X` (trimmed and rescaled, not raw) | `feature_process.csv` |
| Raw performance | `model.data.Yraw` | `algorithm_raw.csv` |
| Good/bad labels | `model.data.Ybin` | `algorithm_bin.csv` |
| Best algorithm per instance | `model.data.P` | `portfolio.csv` |
| How many algorithms are good per instance | `model.data.numGoodAlgos` | `good_algos.csv` |
| Instance source/class | `model.data.S` (only if the CSV had a `Source` column) | the metadata's `Source` column |
| Which features survived selection | `model.sifted.selvars` | — (infer from `feature_process.csv` headers) |
| Suggested better cluster count | `model.sifted.Ksuggested` (written only when the clustering that ran scored poorly — also absent when the stage was skipped) | — |
| Axis definitions | `model.pilot.A` | `projection_matrix.csv` |
| Instance coordinates | `model.pilot.Z` | `coordinates.csv` |
| Performance loadings | `model.pilot.C` | — |
| Outer boundary | `model.cloist.Zecorr` (correlation-pruned, prefer it) or `.Zedge` (feature ranges alone, wider) | `bounds_prunned.csv` / `bounds.csv` |
| Per-algorithm and Selector/Oracle table | `model.pythia.summary` | `classifier_table.csv` |
| Selector accuracy, precision, recall | `model.pythia.accuracy` / `.precision` / `.recall` | the `CV_model_*` columns of `classifier_table.csv` |
| Per-algorithm predicted-good labels | `model.pythia.Yhat` | `algorithm_svm.csv` |
| Selector's pick per instance | `model.pythia.selection0` (blank when unsure), `.selection1` (always picks), from the final models; `.selection0CV`/`.selection1CV`, the cross-validated picks the training summary scores | `portfolio_svm.csv` gives `selection0`; rebuild `selection1` by filling its blanks with the training fallback, as Step 8 describes — for a training export, the highest-mean column of its own `algorithm_bin.csv`. These are final-model picks, so in a training export they cannot reproduce the summary's cross-validated Selector row |
| Footprint measurements | `model.trace.summary` | `footprint_performance.csv` |
| Footprints per algorithm | `model.trace.good{i}`, `.best{i}` | `footprint_<algo>_good.csv` / `_best.csv` |
| Region where few algorithms are good | `model.trace.hard` — at most `opts.perf.betaThreshold` of the portfolio, 55% by default, so not the all-fail region | — (`beta_easy.csv` gives the easy/hard split per instance) |
| Every projection attempt, and its score | `model.pilot.alpha` / `.perf` | — |
| New instances projected into this space | `obj.getResults(idx)` — projecting does not alter `model` | — |

## Figures

Figures written by the pipeline, if `outputs.png` was on:

| File | Shows |
|---|---|
| `distribution_feature_<name>.png` | One feature's values across the picture |
| `distribution_performance_global_normalized_<algo>.png` | Performance on one shared scale across algorithms |
| `distribution_performance_individual_normalized_<algo>.png` | Performance rescaled per algorithm |
| `binary_performance_<algo>.png` | Where that algorithm is good |
| `binary_classifier_<algo>.png` | Where the selector *predicts* it is good |
| `footprint_<algo>.png` | Its footprint against its actual good instances |
| `distribution_number_good_algos.png` | How many algorithms succeed per instance — the hard/easy map |
| `distribution_beta_score.png` | Hard/easy as a yes/no split |
| `distribution_portfolio.png` | Which algorithm is actually best per instance |
| `distribution_svm_portfolio.png` | Which algorithm the selector picks — drawn from `selection0`, so blank where it abstained |
| `distribution_boundary.png` | The outer boundary (2D projections only) |
| `distribution_sources.png` | Instance sources |

Interactively: `obj.plot('sources')`, `'portfolio'`, `'good'`,
`'footprint'`, `'boundary'`; the last two take an algorithm index.
