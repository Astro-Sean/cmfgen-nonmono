# E07 5d it-1 NaN: cross-epoch EDDFACTOR copy - summary

Verdict: VERIFIED (01-Dec-2026). The it-1 `COMP_OBS` NaN that killed every
5d cold start was caused by `EDDFACTOR` + `EDDFACTOR_INFO` copied verbatim
from the previous epoch (1.23d, 120 depths) into the 313-depth 5d run
directory. Seed content, the production binary, and the pin-repair build
were all exonerated. Fix: the pipeline generator no longer copies the pair
across epochs; cold starts compute Eddington factors fresh on the new grid.

## Symptom

Every cold start of the E07 5.00days model died within about 12 s at the
first iteration, first continuum frequency:

```
Error in COMP_OBS --- non-finite CMF intensity
NEW_IPLUS(1) = NaN   NEW_NU = 200.0
```

`NEW_NU=200` is the first frequency of the continuum grid (~15 Angstrom,
the blue edge); `NEW_IPLUS(1)` is the outermost-depth comoving-frame ray
intensity. The formal solve produced a non-finite boundary intensity
before any population update could run.

## What was happening

The chain of custody for the poisoned files:

1. The 5d epoch converged once on 29/30-Nov-2026 (it-639). Its directory
   held a consistent EDDFACTOR written for the 313-depth grid.
2. A restart on 01-Dec resumed a partially-solved state, diverged, and
   died at it-13 with the same COMP_OBS signature on a trajectory that
   was already poisoned.
3. During the reseed work at 10:57 on 01-Dec, `VADAT`, `RVTJ`, `GAMMAS`,
   `EDDFACTOR` and `EDDFACTOR_INFO` were copied afresh from the 1.23d
   epoch into the 5d directory. 1.23d is a 120-depth model; 5d is 313
   depths. The Eddington-factor pair is a direct-access file whose record
   layout depends on the grid.
4. The FINAL slurm flips `COMP_F` from T to F whenever `EDDFACTOR` and
   `EDDFACTOR_INFO` both exist. That flip exists for same-directory
   requeues, where reusing the converged factors is correct. In the
   reseeded directory the pair was present but belonged to a different
   grid, so the it-1 formal solve read misaligned Eddington factors and
   the boundary intensity came out non-finite on the first frequency.
5. Every cold start after 10:57 inherited the same pair and died at the
   same line, regardless of what seed was deployed or which binary ran.

## Why it took so long to find

Three confounders masked the file-level cause:

- A stale SCRATCH checkpoint (`POINT1/POINT2/SCRTEMP`) made the first
  resubmission silently resume the crashed it-13 trajectory instead of
  reading the fresh seed, so the earliest failures looked like seed
  problems. Clearing the checkpoint state was necessary but not
  sufficient.
- The CONTINUATION proxy seed had a genuine defect of its own (flat
  clamping of departure coefficients beyond the previous grid edge),
  which drew the investigation towards seed content. Fixing that did not
  cure the crash because the seed was never the it-1 killer.
- The binary was rebuilt mid-investigation with the DIAG pin-repair,
  which briefly made a build regression look plausible. The debug build
  (`-O0 -check bounds`, 27-Nov vintage) reproduced the identical crash,
  ruling the binary out.

## How it was found

The `interactive` partition accepts short jobs even when the group CPU
quota is saturated, and a shadow `cmfdist` tree (`exe/cmfgen_dev.exe`
symlinked to the debug build, everything else shared) lets `batch.sh`
run the `-O0 -check bounds` binary unmodified. A cold start there
reproduces the it-1 death in minutes, which made controlled bisection
cheap:

| dir state | seed | binary | it-1 |
|---|---|---|---|
| verbatim + 1.23d pair present | verbatim | debug | NaN |
| verbatim + pair present | verbatim | production | NaN |
| CONTINUATION + pair present | cont | production | NaN |
| pair, RVTJ, GAMMAS removed | verbatim | debug | PASS |
| 1.23d RVTJ restored alone | verbatim | debug | PASS (it-6+) |
| pair absent | verbatim | production | PASS (it-20+) |

`GAMMAS` is write-only in the main path and `RVTJ` restored alone did
not break it-1, leaving the EDDFACTOR pair as the only culprit. In the
passing runs OUTGEN prints `Unable to open EDDFACTOR_INFO -- will
compute new f`; in the failing runs that message never appears because
the file opened cleanly and its contents were used.

## The fix

Pipeline generator (`scripts/run_model_grid.py`, commit `20b56260` on
`knop/wp4-store-ls`): the epoch seed copy no longer carries `EDDFACTOR`
or `EDDFACTOR_INFO` across epochs. `COMP_F=T` then computes the factors
fresh on the new grid, which is correct for a cold start. Same-directory
requeue reuse is unaffected because the files stay in place there and
are consistent by construction.

The four hand-patched seed slurms for the 10/15/20/30d chain were edited
the same way before resubmission.

## Lessons for run procedure

- A reseeded directory must be treated as a fresh model: clear the
  SCRATCH checkpoint state, and do not carry direct-access grid-dependent
  files (`EDDFACTOR`, `EDDFACTOR_INFO`) from any other epoch or model.
- The presence of a file is not evidence that it belongs to the current
  model. Direct-access formats carry no self-describing grid information
  that the reader validates before use on this path.
- The `interactive` partition plus a shadow `cmfdist` gives a minutes-scale
  reproduction loop for cold-start failures while the production queue is
  saturated. That loop turned a day-long intermittent mystery into a
  one-afternoon bisection.
- The CONTINUATION regrid was never independently convicted. Its it-1
  deaths were the EDDFACTOR poison, so the proxy strategy remains a live
  option for smoother epoch transitions. The flat-clamp repair
  (truncating written depths to the previous grid's coverage) is still
  correct on its own merits and stays in place.

## Evidence pointers

- Failing runs: OUTGEN lines 116329, 116745, 117035 of the 5d directory
  (12:21, 12:43, 12:56 on 01-Dec), all `NEW_IPLUS(1)=NaN NEW_NU=200`.
- Passing run: production job 13900053 (OUTGEN from line 117673), it-1
  field solve completed, run iterating through the LAMBDA warmup.
- Seed-copy fix: `scripts/run_model_grid.py` commit `20b56260`.
- Operating record: `docs/CHECKLIST.md` entry of 01-Dec-2026.
