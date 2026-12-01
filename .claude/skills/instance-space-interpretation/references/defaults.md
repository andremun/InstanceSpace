# Pipeline defaults

Any option a run did not set takes its default, whether it was left
out of `options.json` deliberately or simply never thought about. If
you have the model, you do not need this table for that run:
`model.opts` records the value every option actually took, defaults
included. Without the model, `options.json` tells you only the options
it names, and everything it leaves out took its default. That is the
case this table is for.

**This table is a snapshot, checked against the toolkit on
2026-12-01.** The source of truth is `utils/ISAdefaults.m`, one line
per option. If a conclusion depends on a default, check the value
there. The file can be older or newer than the version the user ran,
so if you still cannot see what their run used, ask them.

| Option | Default |
|---|---|
| `perf.MaxPerf` | false (minimise) |
| `perf.AbsPerf` | false (relative) |
| `perf.epsilon` | 0.05 |
| `perf.betaThreshold` | 0.55 |
| `prelim.nanThreshold` | 0.05: the largest share of instances INIT may remove for missing values. A model built with v0.9.2 or earlier shows 0.20, where it meant something else: the missing share at which a feature was dropped |
| `prelim.iqrMultiplier` | 5 |
| `sifted.rho` | 0.10 |
| `sifted.pval` | 0.05 |
| `sifted.K` | 10 |
| `sifted.diagnostics` | true |
| `cloister.maxFeatures` | 20 |
| `trace.method` | `trace3` |
| `trace.PI` (purity) | 0.6 |
| `trace.minInstances` | 4 |
| `trace.minAreaFrac` | 0.01 |

**The skills also quote some of these values where an argument depends
on the number**, usually as "N by default". If the file changes,
update this table and its date, then search the skills for "by
default" and fix each copy. Watch for numbers written as words, such
as "come out as ten".
