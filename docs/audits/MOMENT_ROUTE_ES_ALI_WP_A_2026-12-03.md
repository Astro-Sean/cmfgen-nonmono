# WP-A - ES-ALI on the USE_LAM_ES=F moment route

Date: 03-Dec-2026. Evidence for `checklists/moment.md` WP-A.
Audited rev: `9d1d1dd2` plus the working-tree fix described here.
Scope: SOB + `USE_LAM_ES=F` (`MOM_J_CMF_NONMONO_V1`). The validated
SOB + `USE_LAM_ES=T` formal-J route is not changed.

## Verdict

VERIFIED. The moment-route ES-ALI update was built on the wrong
equation. Under coherent electron scattering `COMP_J_BLANK` builds
`TA=ETA_CLUMP+CHI_SCAT_CLUMP*RJ` for the formal solver, but then
resets `TA=ETA_CLUMP` before calling `MOM_J_CMF_NONMONO_V1`. The
moment row itself carries the absorption weight
`DTAUONQ*MAX(MOM_ABS_FLR,1-COH_VEC)`, with `COH_VEC=ESEC/CHI`, so
coherent scattering is already implicit in the solved row. There is
no lagged-scattering fixed-point residual of the form
`J-Lambda[eta+chi_s J]` for the OAB update to correct.

This is a correctness fix, not a claimed cure for the compressing
frequency-coupling stall. The noali production arm remains the
reconciliation: removing ES-ALI did not make the route converge, so
ES-ALI was noise-amplifying and mathematically invalid on this route
but was not the primary stall mechanism.

## Unit evidence

`unit_tests/python/test_mom_esali.py` drives the production
`mom_j_cmf_nonmono_v1.o` through `unit_tests/f90/drv_mom_esali.f90`;
it is not a Python reimplementation of the solver. The battery shows:

1. Input-seed independence: manufactured coherent-ES slabs seeded
   with input `JNU` scaled by 1e-12, 1, and 1e8 return the same
   output J to machine precision. The moment solve does not use the
   incoming RJ as an iterative scattering guess.
2. Row implicitness: the production row assembly pins
   `DTAUONQ*MAX(MOM_ABS_FLR,1-COH_VEC)` on the diagonal, and the
   returned field satisfies the captured production tridiagonal rows
   to round-off.
3. Wrong-premise amplification: replaying the removed OAB recursion
   with the production `GET_MOM_ALO_DIAG` diagonal gives
   `e(n+1)=(1-1/DEN)e(n)`. At the floored `DEN=0.01` the multiplier
   is exactly -99 per pass. In the manufactured slab 24 cells have
   `COH>0.5`, 22 meet `1-DJDETA*chi_s <= 0.01`, and the tracked
   floor rows follow the replayed recurrence; after six passes the
   normalised error is about 9.41e11, the expected `99^6` growth
   with alternating sign.
4. Regression pins: no `ES_ALI_MOM_ON`/`ROLD_ES` path remains in
   `comp_j_blank.f`; the formal `ES_ALI_ON` gate still contains
   `USE_LAM_ES`; the absent-key SOB auto-set is route-aware; and
   `DO_ES_ALI_BA` is rejected on SOB + `USE_LAM_ES=F`.

## BA-side decision (A2)

The BA factor has the same wrong premise on the moment route. On a
lagged-ES formal-J route the stored diagonal `D=dJ/deta` is the
bare-Lambda response, and the converged scattering iterate gives the
additional factor `1/(1-D*chi_s)`. On the ES-implicit moment row the
stored `MOM_ALO_DETA=DTAUONQ/(TB*CHI)` is already the local response
of the implicit solve. Multiplying it by the bare-Lambda OAB factor
would count the scattering response twice and can again hit the
floor for scattering-dominated cells.

`DO_ES_ALI_BA=T` is therefore a user error on SOB +
`USE_LAM_ES=F`, not an inert key. `CHECK_PARAM_CONSISTENCY` now
hard-stops that combination. The existing formal-route requirement
`DO_ES_ALI_BA` requires `DO_ES_ALI` is unchanged.

## Code change

One numerical component changed: removal of the wrong moment-route
OAB consumer.

- `comp_j_blank.f`: removed `ES_ALI_MOM_ON`, `ROLD_ES`, and the
  post-solve moment-route OAB update. `ES_ALI_ON` on `USE_LAM_ES=T`
  is unchanged.
- `rd_control_variables.f`: the absent-key SOB auto-set now requires
  `COHERENT_ES .AND. USE_LAM_ES .AND. .NOT. DO_SOB_FG_KNOP`.
  Explicit keys still win.
- `check_param_consistency.f`: explicit `DO_ES_ALI=T` on the moment
  route warns as inert; `DO_ES_ALI_BA=T` hard-stops there.
- `control_variable_mod.f` and `do_var_cont.f`: comments corrected
  in the same edit; no additional solver branch changed.

No floor was retuned and no convergence criterion was changed. The
hardcoded 0.01 floor remains only in the valid formal-J OAB path.

## Documentation corrections

The earlier statements that `TA=ETA+chi_s*RJ` is unconditional under
coherent ES were wrong for the moment solver. Corrections were added
to `docs/CHECKLIST.md`,
`docs/audits/USE_LAM_ES_F_CHECKLIST_DIAGNOSIS_2026-11-26.md`,
`docs/audits/ES_ALI_BA_AUDIT.md`,
`docs/audits/FULL_ITERATION_CYCLE_AUDIT.md`, and
`docs/NONMONO_KEYS.md`.

## Acceptance state

`test_mom_esali.py` passes 21/21 against the production
`mom_j_cmf_nonmono_v1.o`. The input-seed check reads the returned
`JNU` column directly; the three seeds agree exactly. The captured
row residual is 4.71e-16 in the manufactured slab, 22 cells meet
the floored-DEN condition, and the replayed error growth is
9.41e11 after six passes.

The prepared production arm is
`../../../configs/dessart_m15_2p82d_VAL_sob_lamesF_blkgmres_esalifix.yaml`.
It is intentionally not submitted. Its scorer is
`../../../scripts/score_moment_esali_arm.py`; it reports whether any
`ES_ALI:` line appears, the J/BA floor-hit counters if present, and
the outer/inner luminosity ratio history. A successful arm is not a
route-convergence claim: it only verifies that the removed OAB noise
channel stays absent while the compressing-stall investigation
continues in WP-B/WP-C.
