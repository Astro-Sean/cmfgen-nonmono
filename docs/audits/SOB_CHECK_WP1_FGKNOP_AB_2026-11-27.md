# WP1 audit: DO_SOB_FG_KNOP vs clamped-V13 on m15 @ 2.82d

Dated 27-Nov-2026; verdict update 29-Nov-2026.  Status: VERDICT
RECORDED for the solve-side arm at the 90%-plateau state; render-side
companion arm leg-1 INVALID (cold I_NEXT), leg-2 seeded render
submitted (job 13849375).  Leg-2 warm restart (FINAL 13774145) ran
to it684 and was cancelled 27-Nov-2026 on the plateau: Conv pinned
80-90% since ~it489, exempted demand flat ~1.6% for the last 10+
its, 0 unconverged population cells, worst active margin 1.43 dex
(ex_maxch); NUM_ITS=10000 would have ground ~85 s/it for days with
no further contraction.  Leg-2 end state is leg-1's 90% class, so
all numbers below (extracted at it448) stand as the plateau-state
A/B.  No JH_AT_CURRENT_TIME/POP* dump exists in the r1 dir - the
it448 extraction is the final solve-side data.

## Question (SOB_check.md WP1)

Does solving the formal field with the sign-aware Knop solver
(`DO_SOB_FG_KNOP=T`, GS_REL_STABLE=2) change the CSM-line excess
seen under the clamped-V13 formal solver on the m15 interacting
model, and by what mechanism?

## Arms

| arm | run dir | state |
|---|---|---|
| ref (clamped V13) | `cmfgen_validation/m15_2p82d_VAL_sob/cmfgen/2.82days/` | converged 100% at it414 (24-Nov job) |
| fgknop | `cmfgen_validation/m15_2p82d_VAL_sob_fgknop/cmfgen/2.82days/` | it448, 90% conv, NUM_ITS spent; pops demand ~3% declining, worst margin 0.78 dex |

Luc reference: `cmfgen_validation/luc_bundle/m15_z1p4em2_ekin1p2_mdot0p01_rcsm6e14_nb10a_vt50.fl`.

## Resolved-control diff (OUTGEN banners)

The fgknop arm adds `DO_SOB_FG_KNOP=T`; auto-sets
`GS_REL_STABLE=2` and `DO_NONMONO_FREQ_MATCH=T`.  The
`DO_FG13_ALO=T`/`DO_ES_ALI=T` absent-key auto-sets do NOT fire
(DO_ES_ALI suppressed "when COHERENT_ES and not
DO_SOB_FG_KNOP"): 0 ES_ALI lines in the fgknop OUTGEN vs 402 in
ref.  All other resolved controls identical (VEL_LAW=14,
DO_NONMONO_SOB=T, USE_LAM_ES=T).

## (a) Per-depth J_nu in the CSM (JH_AT_CURRENT_TIME)

Extraction: `cmfgen_validation/wp1_jdepth_bfac.py`; grids
verified identical (max |dV| = 0).  Records are `RSQ_J(70) +
RSQ_H(69) + H_INBC + H_OUTBC + NU`; J = RSQ_J/R^2.  8331
frequencies, nu 0.003..200.0 (1e15 Hz).

At the O V -> O VI gs edge (nu = 27.54e15 Hz, 113.9 eV):

- mid/inner CSM (depths ~18-45, V = 73-468 km/s): fgk/ref =
  0.79-0.85 - the Knop solve carries ~15-20% LESS EUV J.  Same
  sign at 129.9 eV (0.63-0.81) and 150.1 eV (0.63-0.80).
- outermost cells (depths 1-12, V = 49-55 km/s, the near-CSM
  edge): fgk/ref = 10^3-10^5 - the clamped solve leaves the
  outer CSM nearly dark at EUV (ref J ~1e-18 at 113.9 eV, ~1e-25
  at 150 eV); Knop transports ~1e-13/~1e-19 there.  Boundary
  records confirm it is transport, not normalization:
  RSQ_J[0] 3.5e-8 -> 3.9e-3 (nu 27.5), H_OUTBC 0.89 -> 0.98 and
  0.94 -> 0.16 (nu 36.3).
- crossover at depth ~13-16 (V ~57-68 km/s).

## (b) Departure coefficients (POP* `XzV_F` blocks)

O V 2s3s ^3Se / ^1Se, 2s3p ^1P^o / ^3P^o (levs 11-16): fgk/ref
0.42-0.95 across the CSM - deepest deficit ~0.43-0.60 at the
outer edge, rising through ~0.85-0.95 mid-CSM and crossing 1.0
at the deepest CSM cells (V >~ 380 km/s).  Follows the EUV J
deficit: less photo-pumping -> lower excited-state populations.

C IV 3s ^2Se (lev 4) and 3p ^2P^o (levs 5-6): fgk/ref =
1.05-1.35 - OPPOSITE SIGN to O V (higher populations under
Knop), largest at the outer edge and ~1.06-1.13 through the
mid-CSM.

## (c) Nine line probes vs Luc .fl (OBS renders, 90% state)

`plot_fgknop_ab_wp1.py`, +-8 A window maxima; figure
`cmfgen_validation/plots/validation/fgknop_ab_wp1.png`.

| probe | ref/luc | fgk/luc | fgk/ref |
|---|---|---|---|
| O V 3145 | 1.248 | 1.219 | 0.977 |
| O V 5115 | 0.918 | 0.909 | 0.991 |
| He II 5411 | 1.043 | 1.042 | 0.998 |
| O V 5573 | 1.288 | 1.254 | 0.974 |
| O V 5584 | 1.371 | 1.334 | 0.973 |
| O V 5605 | 1.425 | 1.387 | 0.973 |
| O V 5616 | 1.435 | 1.397 | 0.974 |
| C IV 5801 | 1.274 | 1.318 | 1.035 |
| C IV 5812 | 1.416 | 1.466 | 1.035 |

## J-ratio spectrum by band (mid-CSM depths 20-45)

Median fgk/ref over frequency bands:

| band (eV) | depth 20 | depth 30 | depth 45 |
|---|---|---|---|
| 3-10 (FUV) | 0.93 | 0.93 | 0.93 |
| 10-20 | 0.89 | 0.89 | 0.89 |
| 20-40 | 0.88 | 0.88 | 0.89 |
| 40-60 | 0.92 | 0.92 | 0.93 |
| 60-90 | 0.74 | 0.77 | 0.90 |
| 90-130 | 0.78 | 0.78 | 0.83 |
| 130-250 | ~295* | 1.85 | 0.81 |
| >250 | >>1 | >>1 | >>1 |

*outer-depth ratios at 130-500 eV are inflated by ref J ~ 0 there.
Above ~250 eV the clamped solve transported essentially no
field into the CSM (J underflow); Knop carries real X-ray flux -
ratio is formally huge but absolute J is small in both.

## Interpretation

The excess MOVES, but only by a few percent at line flux: the
Knop formal field carries ~15-20% less EUV J through the
bulk of the CSM (sign-aware transfer treats the compression
shell, sigma ~ -82, as genuinely optically thick to redshifted
photons), which lowers O V n=3 departure coefficients ~10-15%
and weakens the O V multiplet excess by ~2.5%.  C IV goes the
other way (~+7-13% DC, +3.5% line flux) - the 5801/5812 excess
is not reduced by the Knop solve.  Line-flux response is damped
relative to the DC change because the emitting weight sits in
cells where the ratio is nearer unity and the lines are partly
density-squared weighted.

The ~10^3-10^5x J boost at depths 1-12 is a real transport
difference (boundary H_OUTBC differs), but the absolute J there
is small in both arms.

The opposite signs of the O V and C IV DC shifts have a coherent
explanation.  The C IV boost is uniform across 3s and both 3p
levels (~1.05-1.35), which is the signature of an ionization-
fraction change, not an excitation change: the C IV -> C V
edge sits at 64.5 eV, inside the 60-90 eV window where the Knop
J is ~10-25% lower, so less C IV is destroyed and every C IV
level scales up together.  The O V n=3 suppression is an
excitation deficit: those levels are photo-pumped through the
114-150 eV edge region (deepest part of the J deficit), so the
excited states lose population while the underlying O V fraction
may itself rise.

## VERDICT (29-Nov-2026)

Solve-side question: does the clamped-continuum J explain the
CSM O V / C IV excess vs Luc?  **REJECTED as the dominant cause.**

The sign of the hypothesized mechanism is right - the Knop field
does carry ~15-20% less EUV through the bulk CSM and O V DCs do
fall - but the lever is an order of magnitude too weak: O V line
flux responds ~2.5% against a ~30-45% excess (probes ref/luc
1.288-1.435, fgk/luc 1.219-1.397), and C IV moves the opposite
way (excess grows, fgk/ref = 1.035).  To close the excess the
formal-solver change would need ~10x more line-flux movement than
it delivers.  Per the WP1 contingency clause, next candidates are
the render-side J (OBS_FG_KNOP, below) and ES_ALI redistribution,
in that order.

Caveats carried with this verdict:

1. 90%-plateau state, not 100% convergence.  The plateau held
   ~200 its (leg-1 it448 + leg-2 it684) with flat exempted demand
   ~1.6% and 0 unconverged population cells - a bounded plateau,
   and the A/B is a plateau-state comparison.  There is no
   evidence the remaining margin reverses a ~3%-vs-~35% gap.
2. Route-bundle confound (standing): the fgknop arm suppresses
   the DO_ES_ALI/DO_FG13_ALO absent-key auto-sets (0 ES_ALI lines
   vs 402 in ref).  "Does the excess move" is answered;
   attribution of the residual movement to the J clamp alone is
   not.  A DO_ES_ALI=F V13 third arm would separate it.

## Render-side companion arm (OBS_FG_KNOP)

DAH2015's non-monotonic J routine was built for the OBSERVED
spectrum, so rendering the same frozen converged state through
FG_J_CMF_NONMONO_V1 is the more paper-faithful arm and needs no
re-convergence.

Arm setup (27-Nov): control render `scratch/render_valsob_refctl`
(13783932) reproduced obs_fin_10/OBSFLUX bit-identical to the
24-Nov baseline on worktree exe 9c403faa; knop render
`scratch/render_valsob_obsknop` = identical staging + one line
`T [OBS_FG_KNOP]` (13783933 OOM'd at 30G, resubmitted 13784681
COMPLETED, 27m56s, MaxRSS 34.3 GB).

Leg-1 verdict: **INVALID as run - unmatured I_NEXT, not physics.**

Evidence (obs/OUT_FLUX, preserved as
`render_valsob_obsknop/leg1_products/OUT_FLUX.leg1_coldstart`):

- `I_NEXT checkpoint present: NO` / `FALLING BACK TO COLD START
  (I_NEXT=0)`.  The VAL_sob converged state was produced by the
  clamped-V13 route, which carries no lagged I_NEXT, so no
  FGINEXT_GS existed to restore; additionally the staged
  `obs/batobs.sh` ran a `find . -type f -delete` cleanup that
  would have removed one anyway (patched 29-Nov-2026:
  `FGINEXT_GS*` whitelisted).
- NUM_ES=2 means exactly one `FG_KNOP_REFRESH_V1` call (refresh
  only runs when ES_COUNTER < NUM_ES_ITERATIONS).  It ran 51
  passes and stalled: `residual max= 4.9792E-01` vs tol 2.0E-03,
  `unconverged cells= 23849161` (1.57%), `sweep max rel change=
  2.3181E+03`, `all-ray refresh conv: F`, 34 rays plateau-capped.
- The resulting obs_fin_10 is suppressed wavelength-dependently
  vs control: median knop/ctl ~1.00 far-IR, 0.61 at 3-10 um,
  0.20 near-IR, 0.077 optical (3k-10k A), 0.10 at 1k-3k A, 0.37
  at 300-1k A.  Probe maxima collapse: O V 5573-5616 at 5-7% of
  control, C IV 5801/5812 at 40-55%.  This is exactly the failure
  mode the code documents - cmf_flux_sub_v5.f:~2497 notes a cold
  or unconverged I_NEXT "shows up ... as a suppressed continuum
  in OBSFLUX".  The probe table therefore measures the artifact,
  not the physics.

Leg-2 (submitted 29-Nov-2026, job 13849375): the same obs dir
reseeded with the r1 model run's FGINEXT_GS (model frequency
grid, ~14k freqs, restored via the RESTORE_FG_INEXT_OBS remap;
fingerprint-compatible: same N_COMP/NP=50/ND, identical
R/V/SIGMA/COMP_DEPTH_IDX).  r1's I_NEXT is fully converged -
`rf_all_conv= T`, 0 unconverged cells of 113.6M, residual
~1.98-2.0E-3 at tol 2.0E-3 in <=4 passes - so leg-2 warm-starts
the obs-grid GS iteration instead of iterating from zero.
Exit criteria: refresh converges on the obs grid -> extract the
9 probes vs Luc and record the render-side verdict; refresh
stalls again at ~0.5 residual -> the obs-grid GS map is
non-contracting on this atmosphere and the arm is BLOCKED
(bounded non-contraction, the KNOP route's documented failure
mode), not merely slow.

## Render-side verdict 29-Nov-2026: PARTIAL-BLOCKED

Chained legs 2-4 across the obs-grid dump (restore confirmed
each leg via `checkpoint present: YES`):

| leg | job | field source | refresh residual |
|---|---|---|---|
| 2 | 13849375 | r1 model-grid seed (tag 684) | 5.5E-2 |
| 3 | 13851645 | leg-2 obs-grid dump (tag 0) | 4.2E-2 |
| 4 | 13854309->13854966 | leg-3 dump | 2.8/3.3/1.2/2.0/1.2/2.0 E-2 |

Leg-4 ran NUM_ES=14 (13 refresh passes in one leg; the fixed
DO trip count makes NUM_ES a cap - an adaptive bound-shrink +
foot-EXIT was added in b6444ce3 and mechanism-verified under a
scratch KN_RAY_TOL build: allconv=T -> exit at 2 sweeps).
Per-pass residuals settled into a ~2-period oscillation in a
0.012-0.033 band rather than contracting to 2.0E-3 - a limit
band, not slow contraction. The all-ray verdict is doubly
strict: `rf_all_conv` needs every ray's inner solve certified
class FULL (best seen 72/85 at a scratch looser tol), not just
the field residual under tol. The obs-grid GS map is
non-contracting on this atmosphere at the production tol;
note the model-grid map (r1) converged cleanly to 2.0E-3 in
<=4 passes, so the obstruction is specific to the OBS grid's
finer frequency/ray sampling.

Best-available 9 probes (leg-3 field, residual 4.2E-2; local
continuum suppression ~0.86 optical at that residual):

| probe | fgk/ctrl | | probe | fgk/ctrl |
|---|---|---|---|---|
| O V 3145 | 0.722 | | O V 5605 | 0.655 |
| O V 5115 | 0.998 | | O V 5616 | 0.652 |
| He II 5411 | 0.943 | | C IV 5801/12 | 0.830 |
| O V 5573 | 0.689 | | O V 5584 | 0.663 |

Reading: the O V cores sit ~20-25% BELOW the local continuum
suppression - the render-side mechanism's direction is right
(Knop field weakens O V cores for identical populations) and
the lever is far bigger than solve-side's 0.973-0.991, but the
magnitude is untrusted at an oscillating residual. Verdict
PARTIAL-BLOCKED: the obs-grid GS map does not converge at tol;
a converged render-side A/B needs the map fixed first.

Open fix candidates for the limit band (bounded investigation,
user decision): (a) under-relaxed/damped refresh - the classic
limit-cycle remedy, mix I_next_new with the lagged field;
(b) accept the oscillation mean (average the dumped field
across a 2-period); (c) record the band as the reachable
floor and flag all probes with the residual caveat.

## Open items

- Adaptive exit verified (b6444ce3); the chain dump currently
  holds leg-3's 4.2E-2 state (backup obs/FGINEXT_GS_leg3_res0042).
- Decision owed: damped-refresh investigation vs accepting the
  band for the render-side arm.
- Remaining candidates per the contingency ordering are ES_ALI
  redistribution and a DO_ES_ALI=F V13 attribution arm.
