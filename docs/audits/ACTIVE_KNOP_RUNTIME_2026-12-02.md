# Active KNOP runtime investigation

Date: 02-Dec-2026

## Verdict

The run is still making population progress, but it is held at the
Knop Gauss-Seidel field-maturity gate. Repeated compression-set
rebuilds at depth 114 are the leading cause. The source comparison
shows a mismatch between the hysteretic topology check and the strict
map rebuilt after invalidation. The run did not log the sigma value at
depth 114, so a focused test is still needed before changing the code.

No source or model configuration was changed. Job 13902261 was left
running, and no comparison job was submitted.

## Run and progress

- Model: `SN_A_s12_H10_Ni10_E07_KNOP`, 10.0 days.
- Job: `13902261`, running on `vipc2104`; job `13902262` remained
  pending on its dependency.
- Mode: `DO_NONMONO_KNOP=T`, `USE_LAM_ES=T`, `SOL_METH=DIAG`,
  `DO_JFNK=T`, and `FIX_T=T`.
- Binary: SHA-256
  `b1291f1c174774dde42f5b42db444d0a25fc12e97971c9d06192a02e923c02ec`,
  matching `config_resolved.yaml`. The recorded source revision is
  `19dafaf2`; the submission records 15 dirty paths.
- At iteration 259, elapsed time was about 14 h 36 min. The raw
  population correction fell from `1.0E+7%` at iteration 1 to
  `0.730%`; the applied correction was `0.737%`. The run therefore
  contracts in this metric. The full convergence exit remained held
  at 70%, with `lam-field-not-ready`.
- Recent iterations take 173-175 s. At iteration 259, the ledger
  reports 88.82 s in radiation work, 78.34 s in the Knop refresh,
  and 0.20 s in population work. `TIMING` reports 28,931 s in
  `FG_J_CMF` and 22,526 s in `FG_SOL_INT`.

## Field-maturity hold

`GS_STATE` at iteration 259 reports `frozen=T`, `n_mature=0`,
`fg_rf_all_conv=T`, and `maxch_app=0.737`. The refresh residual is
`1.7681E-4`, but the latest iteration also reports a sweep drift of
`1.0`. The maturity code forms `GS_MAX_ALL` from the selected refresh
or commit residual, sweep drift, and retained-field change. Its unsafe
limit is `0.5`, so the sweep-drift term alone keeps the field immature. The
population correction is below `LAM_EXIT=5.0`, but the field gate
still blocks the automatic LAMBDA handoff. The JFNK gate reports
`GS radiation field not ready`; the ledger shows no JFNK correction
or GMRES work.

The refresh is active. VADAT resolution prints `knop_refresh=T`, the
iteration ledger records one refresh call per iteration, and OUTGEN
contains a `KNOP I_NEXT refresh` section for each iteration. An earlier
count of the literal string `FG_KNOP_REFRESH` was a text-search count,
not a call count.

## Repeated topology rebuild

At the last sample, OUTGEN contained 5184 reports of a compression
set change at depth 114 and 5184 Lambda-rebuild fallbacks. There were
no `RGRID`, velocity-drift, or `SIGMA_TRUE`-drift warnings. This is
about 20 topology rebuilds per outer iteration.

In `fg_j_cmf_nonmono_v1.f`, the reuse check applies one-sided
hysteresis to points already in the compression set. The rebuild path
recreates the set from the strict `SIGMA_TRUE_IN < -1` or `V < 0`
predicate and pads each selected point by one depth on either side.
On this fixed profile, the two paths repeatedly disagree at depth 114.
The rebuild then drops the ray arrays, clears the captured Knop store,
and sets `KN_STORE_READY=.FALSE.`. This resets the field state used by
the following sweep and matches the observed maturity hold.

The exact sigma and old/new membership at depth 114 were not printed.
At a boundary point inside the hysteresis band, the reuse check can
keep an expanded-set member that the strict rebuild drops. The next
check can then report the same difference again. A production-object
test must confirm this profile-specific case before a fix is chosen.

## Decision

Defer the source fix. The next scoped step is a small regression test
using a fixed profile near the compression threshold. It should prove
that the reuse check and rebuild produce the same topology after the
first construction, without changing the physical compression
criterion. If that passes, validate the build and run a bounded model
through `scripts/run_model_grid.py`. Do not bypass the maturity gate,
change the transfer residual, or alter the active job to shorten this
run.
