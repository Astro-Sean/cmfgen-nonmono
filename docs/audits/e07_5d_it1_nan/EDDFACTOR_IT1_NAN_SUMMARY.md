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

## Follow-up: seed-spacing restructure (01-Dec-2026)

After the EDDFACTOR fix the verbatim-seeded 5d run passed it1 but then
sat in a bounded oscillation (control demand flipping 1e20-1e25 per
iteration, outer-depth SkI spikes growing 1e58 -> 1e86 percent at
depths 6-15) instead of contracting, and the job failed after 37 min.
Root cause: the 0.7825d -> 5d seed hop is a x6.4 expansion - the donor
inner boundary is 78,500 K versus 9,700 K at 5d, the atmosphere
recombines in between, and the outer half of the 313-depth grid had no
donor coverage at all (extrapolated seed). The CMFGEN manual
(full_descr, "Continuing a SN sequence") recommends ~10% time steps;
empirically x1.3-2 hops converge in this chain while x6.4 does not.

Second scheduling defect: directory labels did not match hydro times.
The config requested day 1.0 but no STELLA epoch exists near 1.0d, so
the converter silently picked 0.7825d while the directory stayed
"1.00days" (epoch_tolerance unset).

Fixes:

1. scripts/run_model_grid.py commit b11951c6: new
   cmfgen_conversion.max_seed_time_ratio inserts real STELLA
   stepping-stone epochs between requested days so no seed hop exceeds
   the ratio; stones are full chain members (converted, converged,
   produce spectra).
2. config_resolved.yaml: snapshot day 1.0 replaced by the real epoch
   1.226, epoch_tolerance 0.1, max_seed_time_ratio 2.0.
3. Seed slurms now also delete any EDDFACTOR/EDDFACTOR_INFO already in
   the target dir (stale or nonconverged state), not just avoid copying
   the donor pair.

Restructured chain submitted 01-Dec-2026 ~15:00:
0.78d (converged, in legacy "1.00days" dir) -> 1.226d -> 2.528d -> 5d
-> 10d -> 15d -> 20d -> 30d; every hop at most x2.06 in time.
Job ids: 1.23d FINAL 13901332, 2.53d FINAL 13901335, 5d FINAL 13901338,
then 10/15/20/30d 13901341/44/47/50, each with seed+OBS companions.

## Follow-up: seeding-path audit (01-Dec-2026)

Audit of the epoch-to-epoch seed ingestion in CMFGEN
(set_new_model_estimates.f -> subs/regrid_log_dc_v1.f), question:
is verbatim snapshot feeding robust and optimized?

Verdict: VERIFIED sound in mechanics. Key findings:

1. The verbatim seed is NOT an index copy. With DC_METH=R,
   REGRID_LOG_DC_V1 rescales the donor radius grid by the core-radius
   ratio before interpolating in log(R). In homologous expansion the
   core radius scales ~linearly with time, so this is effectively
   velocity-space interpolation: donor material maps onto target
   material at the same velocity, the correct coordinate.
2. Outer uncovered depths are extended with frozen ionization scaled
   by the atom-density ratio (constant-ionization extrapolation), not
   left constant. The code itself warns this assumes ED proportional
   to POP_ATOM and may break down with composition gradients - the
   approximation lives exactly in the outer depths where the 5d
   oscillation amplified (depths 6-15).
3. The core-radius rescaling is approximate because the inner
   boundary is tau-based (tau_es~100), not fixed-velocity, and the
   photospheric velocity recedes with time. The distortion grows with
   hop ratio - one more reason the x6.4 hop failed and x1.5-2 hops
   are fine.
4. prepare_VADAT regenerates SN_AGE/RSTAR/RMAX/VINF/mass per epoch
   from the new hydro; T and ED come from USE_HYDRO, so the seed
   supplies only departure coefficients. EDDFACTOR reuse on requeue
   is safe (same-dir, same-grid). RVTJ is effectively unread in this
   chain (SUB_GUESS_DC_V2 never fires; species set is constant).
5. Correction of record: the seed_via_proxy comment claiming verbatim
   seeds are depth-index copies was wrong. The proxy regrid is an
   unvalidated alternative, not a fix for a defect that does not
   exist. The wrong-regime ionization structure across large hops is
   inherent and cannot be fixed by any copy-side machinery - the
   spacing cap is the correct remedy.
