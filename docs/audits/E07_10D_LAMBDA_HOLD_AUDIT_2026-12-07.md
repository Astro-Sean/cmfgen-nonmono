# E07 10d LAMBDA-hold audit: why the SOB deck cannot leave LAMBDA mode

Date: 07-Dec-2026
Run audited: SN_B_X_grid/SN_B_E07_V8M15a339i/cmfgen/10.00days
(job on vipc2208, started 12:04, live at audit time, ~it169)
Deck: DO_NONMONO_SOB=T, USE_LAM_ES=T, GLOBAL_LINE=SOB, VEL_LAW=14,
FIX_T=T, DO_JFNK=T, DO_NG=T, NG_ABSTAIN=T, DO_LAM_IT=T,
DO_LAM_AUTO=T, LAM_EXIT=5.0, LAM_N_STABLE=5, BA_MAXCH_FAIL=100,
BA_DAMP_CAP=2.0, BA_SAT_RAW=2.0D3, BA_NREJ_LIM=100, BA_PROBE_LAM=0,
DO_BA_RES_ACC=F, LAM_STALL_N absent (=0, off).

## What the run did

- it 1-143: LAMBDA_TFIX only. MAXCH_CTRL decayed 1.7E8 -> 4.77 at
  demand-rho ~0.99/call (OUTGEN 'demand rho' rows). SE residual flat
  ~1.1E10; luminosity ratio outer/inner drifted 0.65 -> 0.52 and was
  still falling ('lum diag 5.179E-01 2.084E-03' at it161).
- it 88, 105, 122, 150: NG extrapolations (DO_NG_BAND_ACCEL_V4) each
  produced >50% pop changes -> ng_kick demote: CNT_STABLE_LAM=0,
  LAM_STABLE_PROVEN=F, N_ACC_FULL=0 (solve_for_pops.f:4592-4607).
  Spikes: 195, ~300, 2359 percent demand; it123 also spiked SE res
  to 1.44E11. Post-kick decay rejoins the same rho~0.99 asymptote.
  NG_RHO_GATE is auto-set T on this route (rd_control_variables.f:4579)
  but only defers on rho>=1 calls, so cadence kicks during slow
  contraction pass through. After the it150 kick, demand rose again
  (4.6 -> 7.6 by it167).
- it 143: DO_LAM_AUTO stable-exit fired (5 consecutive its <5%).
- it 144: first non-LAMBDA call ever. JFNK deferred (JFNK_DEM_IN=4.77
  vs JFNK_FRZ_GATE=3.0, plus FRZ_HITS 0/1). SOLVEBA_V13 returned demand
  saturated at 1.0E7%; runaway table: -3297% Sk2 @d109 (ionf 7.5E-8),
  +596% SkI/Sk2 @d109 (ionf 0.33-0.62), -660% OI @d33. Demand saturated
  -> BA_DAMP_CAP committed at 400% -> BA_MAXCH_FAIL=100 vetoed ->
  rollback, COMPUTE_BA=T, demote LAMBDA_TFIX. 69.8 s spent.
- it 145-169+: every call reason=ba_res_hold. BA_REL_RESOK stays F;
  ex_maxch margin flat ~2.05-2.18 dex above VAL_ENTER_LAM (conv exit
  rows) -- the hold is NOT contracting toward the escape band. Only
  exits: ex_maxch dropping below gate (not happening), or rejects
  reaching BA_NREJ_LIM=100. LAM_STALL_N=0 -> no stall verdict armed.
- JFNK: 152 'JFNK DEFER' banners, jfnk_cmt=0 in every ledger row. Zero
  Newton steps all run. Under DO_NONMONO_SOB the coupled tier is
  unreachable except via the reach-fail fallback inside
  JFNK_SOLVE_CORR_V1, which itself needs a frozen admission first.

## Where the failure lives

- d33: R=3.5E5 (grid units), V~38-52 km/s, SIGMA=-1.06,
  SIG_TRUE=-1.16 (<-1): the CSM compression zone. OI demand 660%.
- d104-115: deep interior, TAU~360-378; d113-120 SIG_TRUE steps
  -1.6E-2 -> -0.30 (inner edge flattening). SkI/Sk2 demands ~600-3300%
  at d109; 'res depth' table puts ~52% of SE-residual column in
  d106-110.

## Adjudicated defects (devils-advocate review, same day)

VALID-MAJOR:
1. Stable-exit gate certifies the LAMBDA-map residual, not the BA
   residual the next call is judged on (4.7% -> >600% populated-level
   demand at handoff).
2. Commit envelope vetoes itself: saturated demand (>=BA_SAT_RAW)
   engages BA_DAMP_CAP (~400% excursion) which BA_MAXCH_FAIL=100 then
   rejects. Any populated-level demand >100% cannot commit.
3. ba_res_hold is unbounded here: no stall verdict armed, escape gate
   ex_maxch flat ~2 dex high; only BA_NREJ_LIM=100 bounds it.
4. NG cadence kicks inject escalating excursions AND erase the
   stable-exit credentials (counter resets); NG_RHO_GATE does not
   catch them because rho<1 passes. Net: periodic setback, no
   measurable acceleration on this model.
5. Demand record inconsistent: one iteration reported as 1E7
   (SOLVEBA return), 3297% (runaway max), 357% (exempted), 1.5E5
   (ledger clamp); ledger maxapp=1.5E5 on a step rolled back to zero
   applied is false; 'maxatt' column exists but is always 0.

PARTIALLY VALID:
6. JFNK dead weight: true (0 commits) but inert by design -- Newton
   far from the fixed point should not fire; defect is the deck
   carrying DO_JFNK=T where it can never engage. Honest fix is
   DO_JFNK=F on such decks, or BA-residual admission.
7. POP_MASK gate-blindness: real but masking is defensible; ex_maxch
   ~2 dex shows populated demand survives masking regardless.
8. Trust radius pinned 1E4: a static cap, not a ratchet; low impact.

VALID-MINOR:
9. 'Conv 83%' headline masks the stall (margin is printed below it).
10. No demand-provenance aggregation into the gate or the plot
    (ionf column exists in OUTGEN but is not a metric).

UNRESOLVED:
11. Luminosity-ratio drift under FIX_T (0.65->0.52, still falling):
    physical shell absorption vs artefact needs the energy budget or
    a converged sibling epoch. Test: compare L(r) profile and absorbed
    fraction against the epoch's shell tau; check drift stops when
    populations freeze.

REFUTED / corrected during adjudication:
- 'NG_RHO_GATE is not armed on this deck' -- wrong: it auto-sets T;
  the correct statement is it only defers on non-contracting calls
  (rho>=1), which never triggers during rho~0.99 grinding.
- 'the >100% demand is a trace-level metric artefact' -- wrong for the
  increases: +596% demands are on ionf 0.33-0.62 levels at d109.
  Masking floors would NOT rescue the commit.

## Verdict

REVISE AND RETEST (dated verdict, 07-Dec-2026).
The deck as deployed cannot converge this model/epoch: the only full
step ever attempted was guaranteed-reject by knob pairing, and the
hold state that followed is not decaying toward the escape gate.
The strategy framework is not irrational (res-hold is honest-stall
by design) but this configuration gives it no live exit.

Evidence: ITER_LEDGER/ITER_HISTORY rows it1-169; OUTGEN lines
15238-17492 (it143 handoff, it144 reject, res-hold, conv marg rows);
NEW_SN_R_GRID depths 33, 104-120; solve_for_pops.f:2591-2669,
3043-3300, 4140-4260, 4433-4617.

## Recommended actions (for user decision)

1. Cancel the job: question answered, hold not recovering (~35 s/it
   and demand rising post-kick). Record verdict in CHECKLIST.
2. Cheap diagnostic arm (new config, not this job): DO_NG=F,
   DO_JFNK=F, LAM_STALL_N=30 + LAM_STALL_STOP budget,
   BA_PROBE_LAM=10. Isolates the accelerator's contribution and
   gives the exit path periodic re-probes.
3. Decision arm (the real fork): DO_BA_RES_ACC=T masked commits vs
   accepting a LAMBDA-only deliverable for this epoch. ACC=T was
   disabled after vetoing recoverable steps on E07 1d -- the two
   failure modes need to be faced together, not oscillated between.
4. Code repairs (separate commits, verification ladder each):
   a) record attempted-vs-applied truthfully on rejected steps
      (use the dead 'maxatt' column; applied=0 on rejects);
   b) fold ex_maxch margin into the Conv% headline;
   c) JFNK admission evaluated on the BA-tier residual, else
      document DO_JFNK=F guidance for far-from-fixed-point decks.
5. Physics question for the user: is FIX_T=T acceptable at 10d given
   the luminosity drift, or should T be released at the fault depths
   (d33, d106-110) under the thin-release policy?
