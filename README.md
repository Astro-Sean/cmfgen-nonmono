# CMFGEN with non-monotonic velocity fields

> **Warning: this code is under active development.**
> Solver
> behaviour, input keys and outputs change between commits. Nothing
> here should be treated as production-ready or science-validated.
> No route or option is confirmed working on the current build;
> status entries in `docs/CHECKLIST.md` and `docs/audits/` are
> point-in-time claims tied to a specific build and deck, to be
> re-verified against the run directories before citing.

Development fork of [CMFGEN](https://sites.pitt.edu/~hillier/web/CMFGEN.html)
(baseline `cur_cmf_18jun25`, `pitt-phyast/cmfsource`) for supernova
ejecta where the velocity law is not monotonic. The case we care
about is a Type IIn: fast ejecta hit slow, dense circumstellar
material and a reverse shock stalls the shell. There
`sigma = d ln V / d ln r` drops below -1, which the stock code
assumes cannot happen, so the transfer inside the compression zone
returns negative or NaN intensities.

## What this fork adds

The non-monotonic transfer and JFNK solver paths are opt-in.
The observed-frame continuum rescue described below is enabled by default.

- **Knop formal solver** (Knop, Hauschildt & Baron 2009): sign-aware
  comoving-frame frequency coupling for velocity reversals. This route
  remains diagnostic; full-model convergence and physical correctness
  are not established. Input forcing sets `KN_NO_GAIN=T`,
  `USE_LAM_ES=T` and `DO_NONMONO_FREQ_MATCH=T` so the lagged map
  stays non-expanding. Lagged `I_NEXT`/`J_NEXT` maps are checkpointed
  across restarts and refreshed before each population update.
  Since 26-Nov-2026 the refresh marches with the alternating
  frequency-major sweep: the ordered characteristic march reads a
  stale donor share on inserted ray points and stalls, reproduced in
  `unit_tests/python/test_knop_ordering.py`.
  `CHECK_PARAM_CONSISTENCY` stops a broken tolerance ladder on the
  formal-solver routes: `KN_RAY_BULK_TOL` (default 0, the bulk exit
  disabled) must sit below the maturity gate `GS_MATURE_TOL` (a
  read-only key), `KN_RAY_TOL` must be at least a factor ten tighter,
  and an explicit `FG_COMMIT_NC` equal to the gate is rejected. The
  all-ray census counts only rays that carry a transfer domain; a
  single-point ray certifies vacuously under `KN_NI1_FULL`
  (default T) and leaves the convergence verdict to the marched rays.
  The inner field refresh is stable on the production A/B arms
  (wpA/wpB: 84 rays FULL, zero stagnant or invalid); the open
  defect is the outer BA-step population demand saturating the
  1e7% cap, and the owed investigation is the V14 cliff versus a
  coupled-solve defect (see `docs/CHECKLIST.md`).
- **Non-monotonic Sobolev treatment** (Dessart, Audit & Hillier
  2015): the unclamped velocity gradient drives the line opacity in
  the compression zone and the optical-depth denominator is floored
  so it cannot cross zero. Two routes sit under the flag. The
  production route (`USE_LAM_ES=T`) takes continuum J from the
  `FG_J_CMF_V13` formal solve on the clamped gradient and has
  produced converged m15 models on pre-repair builds (not yet
  re-verified post-Dec-2026 repairs). The opt-in moment route
  (`USE_LAM_ES=F`, `MOM_J_CMF_NONMONO_V1`) is experimental and has
  not shown contraction. Solver modes incompatible with the route
  are rejected at input and related keys are normalised.
- **Newton-Krylov population solve** (Knoll & Keyes 2004; Arramy et
  al. 2024): an optional GMRES population update with residual-based
  acceptance and bounded budgets. Admission requires the formal-J path
  (`USE_LAM_ES=T`); input checks reject `DO_JFNK` on the
  moment-store route and fail closed on the inner-boundary T pin
  the JFNK map cannot honour (`FIX_X_DPTH` requires `FIX_T=T`).
  Enabling the flag does not guarantee admission.
  Frozen-J updates use stored radiative terms; coupled transfer requires
  separate controls. The per-depth factorisation carries a
  certificate check with a least-squares fallback when the factor
  apply does not contract. On the SOB route an absent
  `JFNK_FRZ_FAIL_LIM` key arms a no-commit backoff (eight straight
  failed admissions, then fifty calls on the caller's path before a
  re-probe), so a radiation-pinned residual stops paying for
  reach-gate vetoes it cannot pass. Full-model effectiveness remains
  unverified - the 07-Dec-2026 ITER_LEDGER census counted ~600
  admissions and a single degenerate commit across all on-disk
  production runs, so the flag should be treated as experimental
  and not cited as a working convergence method.
- **Coupled moment block solve** (`MOM_BLKGMRES`, default off):
  on the opt-in `USE_LAM_ES=F` moment route, the captured
  wavelength-depth rows can be solved in one matrix-free restarted
  GMRES solve instead of lagging the frequency-neighbour term. The
  depth-tridiagonal inverse preconditioner is applied per frequency;
  opacities, electron-scattering terms, source functions, H closure
  and boundary closures remain outer-iteration data. The solver
  follows the Baron & Hauschildt coupled-system direction and remains
  an unvalidated research option.
- **Approximate-Lambda acceleration** (`DO_FG13_ALO`,
  `DO_BA_RES_ACC`, `DO_BA_RES_REUSE`): the V13 formal solve stores
  the same Olson-Auer-Buchler diagonal the Knop solver uses, and the
  population update accepts and reuses steps on residual criteria.
  `DO_FG13_ALO` is an absent-key auto-set on the production SOB
  route; `DO_BA_RES_ACC`/`DO_BA_RES_REUSE` are opt-in on every
  route (their auto-sets were removed after A/B arms showed the
  layer masking recoverable steps).
- **LAMBDA-phase quarantine** (`BA_LQ_DEM`, `BA_LQ_PAT`,
  `DO_BA_QUAR`): rows that demand beyond the cap on consecutive
  LAMBDA calls are parked so their corrections stop churning the
  exit census; each parking is reported and bounded by
  `BA_QUAR_MAX`.
- **Singular depth-block repair in the DIAG solve**
  (`CMF_DIAG_SOLVE` in `cmfgen/new_main/subs/cmf_blkband_v3.f`):
  under a rough warm-restart seed an ionisation ladder can
  collapse at a boundary depth and leave the diagonal block
  rank-deficient. Non-finite rows are pinned before
  equilibration, and a zero pivot in the factorisation replaces
  the dependent equation with a pinned zero correction and
  retries, up to eight pins per depth. Repaired depths solve in
  a restricted space and are reported to LUER rather than
  counted as failures; blocks beyond the cap still fail under
  the WP-7b solve contract.
- **Staged solver handoff and exit gating**: a gated LAMBDA warmup
  hands off to the BA/JFNK step only when field-convergence gates
  pass, and the converged exit runs a multi-gate census
  (`CONV_EXIT_EVAL`) including a stored f-iteration cap census, so a
  warm-started or still-drifting field cannot force an early exit.
  A two-leg stall verdict (`LAM_STALL_N`, `LAM_STALL_STOP`) covers
  both the warmup floor and the post-handoff plateau, and the
  `Model Convergence` headline prints the binding-gate margin in
  dex next to the share of gates passing. The exit audit reports
  the released demand, the masked and parked census, and the
  residual winners with their populations and per-population
  scale, and a machine-readable `CONV_EXIT_CLASS` file records
  whether a write converged clean or through a release leg.
- **Sobolev render wings** (`DO_SOB_DEP_WINGS`, `SOB_DEP_WING_EXT`
  OBS keys, default off): the deposited Sobolev line core continues
  as 1/x^2 damping wings out to a configurable extent instead of
  truncating at three Doppler widths, matching the optical wings
  the full CMF solve produces.
- **Trace-species handling**: demand floors plus a Stage-B polish
  phase stop physically empty levels from stalling the convergence
  exit. An exit through this leg still writes the literal string
  `Converged exit;` with a non-clean reason class - the pipeline
  donor gate now accepts only 'Convergence criteria met' or
  'reason: clean convergence' (run_model_grid.py), and
  `CONV_EXIT_CLASS` remains the per-write record.
- **Population audit diagnostics** (`POP_AUDIT` VADAT key): a
  per-iteration census of every species and ionisation stage, with
  conservation residuals and departure coefficients, for tracking
  down suspect ionisation balances.
- **Iteration diagnostics**: `ITER_HISTORY` plus a machine-readable
  `ITER_LEDGER` row per great iteration on the non-monotonic paths,
  recording solver call counts, refresh and stage timings,
  freeze/release events and memory use.
- **KNOP replay telemetry** (`KN_RDUMP_LS`, `KN_RDUMP_LS2`,
  `KN_RDUMP_LS3` VADAT keys, default off): writes a binary
  per-refresh deck for each armed ray (march coefficients, donor
  topology, both store columns, seeded and final fields, applied
  outcome) plus a per-pass applied-omega record, so a ray solve can
  be re-run offline under the same solver. The replay driver lives
  in `unit_tests/f90/drv_knop_replay.f90`; the audit trail is in
  `docs/audits/knop_phase2*`. Diagnostic only; the solve is
  unchanged.
- **ES accelerated Lambda iteration** (`DO_ES_ALI`, `DO_ES_ALI_BA`):
  on the formal-J routes (`USE_LAM_ES=T`), an Olson-Auer-Buchler
  Jacobi step on the stored approximate-Lambda diagonal converges
  the coherent electron-scattering J loop in a few passes instead
  of the ~2 Lambda steps per iteration the stock update allows,
  with an optional matching factor for the continuum BA Jacobian.
  The opt-in moment route (`USE_LAM_ES=F`) already treats coherent
  scattering implicitly in the moment row, so the acceleration is
  not applied there and `DO_ES_ALI_BA` is rejected on that route.
  `DO_ES_ALI_BA` requires `DO_ES_ALI`; denominator floor
  activations are counted in `ES_ALI_NFLOOR` and
  `ES_ALI_BA_NFLOOR`.
- **ES redistribution convergence diagnostic** (`ES_RESID_DIAG` OBS
  key, default off): writes per-sweep residuals of the non-coherent
  electron-scattering field (`RJ_ES`, the `ES_J_CONV` generations)
  to `ES_RESID_DIAG`, plus a final render-generation audit.
  Diagnostic only; the sweep and render are unchanged.
- **Continuum J rescue** (`J_RESCUE`, `RESC_JMAX` OBS keys, on by
  default): on dense interacting-SN structures the stock continuum
  J/f iteration can ratchet to an unphysical amplitude in the
  pure-scattering infrared, where the formal-solve source is nearly
  homogeneous in J and the `FEDD` convergence test is
  amplitude-blind. A frequency that exits with a non-finite or
  over-cap field restores the previous frequency's converged
  field and the render always returns a bounded spectrum; rescued
  frequencies are logged. Explicit `J_RESCUE=F` restores stock
  behaviour. See `docs/audits/BLANK_RENDER_J_RESCUE.md`.
- **Hydro-structure velocity grids** (`VEL_LAW` 12, 13 and 14):
  `RV_SN_MODEL_SNHYD` builds the depth grid from `SN_HYDRO_DATA`,
  uniform in `log tau_es` (VEL_LAW=13) or in a blended
  tau-Rosseland and log-radius coordinate with structure-aware
  insertion at velocity reversals (entries, minima and exits)
  and density spikes or steep monotone steps (VEL_LAW=14).
  `NEW_SN_R_GRID` carries the solver-consumed `SIG_TRUE` gradient
  beside the cubic `SIGMA` so run logs show the three-way
  file/delivered/consumed dilution at steep knots, and
  `RD_SN_DATA` logs the shell-mass drift of the density
  resampling. The `RV_SN_MODEL_SNIIN` reader was repaired so
  VEL_LAW=12 again runs on the standard seven-column
  `input_hydro.dat`.
- **Epoch-chaining regrid repairs** (`REGRID_LOG_DC_V1` RSP
  branch): spectral time series seed each epoch's populations from
  the previous converged epoch. Two upstream defects broke or
  corrupted that handoff. The donor radius stretch inverted the
  grid ordering whenever the epoch-to-epoch radius mismatch
  exceeded the first cell width, aborting the run in LINPOP; the
  stretch is now an affine map in log R matching both endpoints
  exactly. And the Boltzmann temperature correction used the bare
  ratio `1.5*(TA/OLD_T)` where the log departure coefficients
  require `1.5*LOG(TA/OLD_T)` (the form the TR branch of the same
  routine already uses), inflating every corrected level by a
  factor near 4.5 even at unchanged temperature. Both fixes are
  covered by `unit_tests/python/test_regrid_rsp.py`.
- General correctness fixes in the population solve, the
  observed-frame tools and the build.

## Layout

The Fortran source tree lives under `cmfgen/` (reorganised
26-Nov-2026); the repository root carries the development tooling.
Build outputs (`exe/`, `lib/`, `mod/`) still install at the root so
submitted run scripts keep their paths.

| Path | Contents |
|---|---|
| `cmfgen/` | The CMFGEN tree: upstream source plus this fork's additions |
| `cmfgen/new_main/` | Main program and the VADAT input readers |
| `cmfgen/new_main/subs/` | New-solver support routines |
| `cmfgen/plane/` | The Knop formal solver and non-monotonic moment solvers |
| `cmfgen/subs/`, `cmfgen/newsubs/`, `cmfgen/com/`, `cmfgen/disp/` | Upstream source, surgical edits only |
| `cmfgen/obs/` | Observed-frame tools (`cmf_flux`, `obs_frame`) |
| `cmfgen/obs_template/` | OBS job templates (`batobs.sh`, `CMF_FLUX_PARAM_INIT`) |
| `cmfgen/pgplot_stubs/` | Stub PGPLOT used where the library is absent |
| `unit_tests/` | Test drivers; `run_all_tests.py` runs the suite |
| `tests/` | Solver harnesses (`f90/`, `jfnk_core/`) |
| `docs/` | `audits/`, `plans/`, `figures/`, and the VADAT key reference `NONMONO_KEYS.md` |

## Building

```bash
module load intel mkl
./build.sh          # production build
./build_debug.sh    # bounds-checked debug build
```

VADAT input keys select the solver paths and diagnostics. Defaults can
also depend on the selected route; see `docs/NONMONO_KEYS.md` for details
and `AGENTS.md` for the development rules and verification checklist.

## Validation status

A clean build or a generated spectrum does not establish that the
new paths converge or produce a valid interacting-supernova
spectrum. Current runtime status is tracked in `docs/CHECKLIST.md`
and the audit notes under `docs/audits/`.

See [`docs/plans/NUMERICAL_METHODS_DEVELOPMENT_PLAN.md`](docs/plans/NUMERICAL_METHODS_DEVELOPMENT_PLAN.md)
for the staged investigation plan and acceptance tests.

## Attribution

All credit for CMFGEN itself goes to its original authors, led by
D. John Hillier (Hillier & Miller 1998, *ApJ* 496, 407,
[DOI](https://doi.org/10.1086/305350) |
[ADS](https://ui.adsabs.harvard.edu/abs/1998ApJ...496..407H)), and
to the authors of the methods this fork builds on (see References).
The maintainer takes no credit for any of the code in this repository.
All credit belongs to the original authors. Please cite the upstream
CMFGEN papers and the method papers listed below, not this fork.

## References

- Knop, Hauschildt & Baron 2009, *A&A* 496, 295,
  [DOI](https://doi.org/10.1051/0004-6361:200810290) |
  [arXiv:0902.1876](https://arxiv.org/abs/0902.1876)
- Knop, Hauschildt & Baron 2009, *A&A* 501, 813,
  [DOI](https://doi.org/10.1051/0004-6361/200911793)
- Baron & Hauschildt 2004, *A&A* 427, 987,
  [DOI](https://doi.org/10.1051/0004-6361:20040039) |
  [arXiv:astro-ph/0408212](https://arxiv.org/abs/astro-ph/0408212)
- Dessart, Audit & Hillier 2015, *MNRAS* 449, 4304,
  [DOI](https://doi.org/10.1093/mnras/stv609) |
  [arXiv:1503.05463](https://arxiv.org/abs/1503.05463)
- Feldmeier & Nikutta 2006, *A&A* 446, 661,
  [DOI](https://doi.org/10.1051/0004-6361:20053380)
- Knoll & Keyes 2004, *J. Comput. Phys.* 193, 357,
  [DOI](https://doi.org/10.1016/j.jcp.2003.08.010)
- Arramy, de la Cruz Rodriguez & Leenaarts 2024, *A&A* 690, A12,
  [DOI](https://doi.org/10.1051/0004-6361/202449963) |
  [arXiv:2406.17234](https://arxiv.org/abs/2406.17234)
