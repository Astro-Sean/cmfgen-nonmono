# JFNK production no-commit audit

Question (06-Dec-2026, user-directed): is JFNK correctly
integrated - does the production stack ever commit a Newton step,
and if not, at which layer does every admission die? Trigger: the
SN_A_s12_H10_Ni10_E07 5.00d run converged at it639 with
jfnk_cmt=0.

Evidence plan: census every ITER_LEDGER under /ptmp/sbrennan for
jfnk_cmt>0; trace the admission-to-commit ladder in
solve_for_pops.f and jfnk_solve_corr_v1.f; inspect one admitted
call end-to-end in the 5.00d OUTGEN; inspect the only runs where
the coupled tier fired.

Prior art: docs/audits/JFNK_ACCEPTANCE_AUDIT.md recorded 1030
m15 admissions / 0 commits pre-WP and 116 / 0 on the post-WP
cplsob_ab arm. This audit confirms the zero on a second model
family and on post-WP builds, and adds the integration-layer
defects the m15 harvest did not isolate.

## 1. Field census: no commit in any run

Summed jfnk counters over all 42 ITER_LEDGER files on disk
(col 14 = jfnk, 15 = jfnk_cpl, 39 = jfnk_cmt):

| population | admissions | commits |
|---|---|---|
| SN_A_s12_H10_Ni10_E07, 7 epochs 1-40d | 870 | 0 |
| m15 jfnk arms (4 runs, prior audit) | 1030 | 0 |
| m15 cplsob_ab (post-WP, JFNK_COUPLED_SOB=T) | 115 | 0 |
| handoff_smoke probes (frz + cpl forced) | 48 | 0 |
| total | ~2060 | 0 |

The only jfnk_cmt>0 record anywhere is the synthetic writer test
output (unit_tests/work/iter_ledger_dbg/ITER_LEDGER, emitted by
test_iter_ledger.py with fabricated counters). No production or
validation run has ever committed a Newton step.

## 2. What kills the frozen tier on lagged-field routes

The frozen-J residual is the same fixed-J SE system SOLVEBA
solves directly (solve_for_pops.f:2565). After each BA step the
residual that remains is the part the fixed-J iteration could not
move, so the demand-admission gate (JFNK_FRZ_GATE=3.0,
JFNK_GATE_NREQ=2, contraction required) selects exactly the
regime where the tier cannot help. The gates are contradictory
by construction on SOB + USE_LAM_ES=T.

5.00d admission anatomy (representative, OUTGEN ~it200):

- |F| = 1.59E6 dominated by stiff HI lev 2/3 rows at depths
  67-74 (Fshare 0.95). These are coll-rad cancellation rows:
  F_i ~ 8E5 = coll(8E6) - rad(7.4E6).
- z = M^-1 F is priced with JFNK_PC_DIAG_ONLY=T - the LU is
  deliberately unfactored on the skip-cheap path, so the
  folded-diagonal direction is polluted by dead trace rows:
  max|z| 79.8 clipped to 2.30 on 67 components, |Jz|/|F| =
  1.3E13, REACH = -1.7E26 vs gate 1E-3.
- Per-ion Jz/F: HI 0.91, Fe2 380, Ca2 1.2E4, Sk2 3.3E6. The
  dominant residual rows are individually reachable under the
  stored operator (Jz_i ~ F_i on the top rows); the veto is
  driven by the direction amplifying near-null trace rows
  1e4-1e6x over their F share.
- cos(BAz,A_FDz) = 1.000 on every probe: the FD image is
  parallel to the stored-BA image, so the operator is verified;
  what fails is the preconditioned direction (WP-6 class, now
  with per-row reachability data attached).

So the recorded reason ("residual unreachable by population
step", "radiation-pinned") describes the motivating m15 census
case; on this model the gate actually certifies that z = M^-1 F
is a catastrophic step, not that no population step can reduce
F. The proxy prices the alpha=1 preconditioned step, not a
Krylov step; GMRES never runs to re-weight the direction.
Practically the veto probably still saves wasted GMRES cycles
(section 4 shows the same preconditioner stalls the coupled
solve), but the logged diagnosis is wrong: it conflates
unreachable residual with unusable preconditioned direction.

## 3. The coupled tier when forced

SOB routes admit coupled only via the reach-fail fallback inside
JFNK_SOLVE_CORR_V1 (jfnk_solve_corr_v1.f:2099); demand admission
is compiled out under DO_NONMONO_SOB (solve_for_pops.f:2533).
cplsob_ab (JFNK_COUPLED=T, JFNK_COUPLED_SOB=T) therefore ran 115
coupled admissions. Every one passed the STEQ consistency gate
(A3, |F_eval-F_prod|_w <= 1E-5), so the coupled residual
evaluator is consistent with production. What follows fails:

- The LU preconditioner on stored BA has ||M z - v||_inf =
  3.3E21 on v=F (pop rows), driven by 39744 regularized
  near-null rows (JFNK_ROW_TINY=1E-30, all on the JFNK_POP_FL
  population floor). ||Mz-v||/||v|| = 1.0 on the T test column:
  the preconditioner cannot invert the residual at all.
- Stored-BA vs coupled FD action disagree 6-70x per direction
  (|diff|/|anal|), and the per-direction FD cap inflates the
  operator ~300x on pinned rows (prior audit, WP-4 class).
- GMRES stagnates at ~fixed residual; exits are budget_stop
  (4), wall-budget 900 s exhaustion (2), failed Newton info=2
  (2), finite GMRES stagnation (2). The remaining ~110
  admissions die after ~2 Newton-level evals without reaching a
  contracting Krylov cycle.
- Perturbed coupled evals print "repaired bad entries ~1.3E5"
  per JVP: population perturbations drive trace rows through
  floors/non-finite values en masse.

Each forced coupled attempt costs up to ~15 min wall for zero
committed corrections.

## 4. Defects at the integration layer

Beyond the two structural failures, the audit found these
accounting and wiring defects (all confirmed in the 5.00d and
cplsob_ab outputs):

1. jfnk_cpl ledger column misses reach-fail CPL admissions.
   cplsob_ab ran 115 coupled admissions (jfnk col counts them)
   while jfnk_cpl reads 0; the column only counts demand-admitted
   coupled, which cannot occur under DO_NONMONO_SOB.
2. JFNK_COR_GATE / JFNK_CPL_HITS demand-admission ladder is dead
   code on SOB (compiled out at solve_for_pops.f:2533); the
   ITER_SUM "hits cpl" row is telemetry for a path that cannot
   fire.
3. jfnk_ev / jfnk_jvp count diagnostic probes (REACH-FD, column
   probes) as solver work - 5.00d shows 444 evals / 443 JVPs
   with Newton-level F evals = 0. Admission "activity" reads as
   work that never happened.
4. Probe evals consume the same JFNK_N_RESIDUAL_EVALS budget as
   the Newton solve, so deep-diagnostic admissions can starve
   their own GMRES attempt (observed: "eval budget (12)
   exhausted" in jfnk_probe_cp).
5. Converged iterations run labeled JFNK-FRZ with Newton
   skipped (5.00d it639): the mode tag overstates the tier's
   role in the converged result.
6. Frozen admissions cost ~0.4 s each (reach precheck aborts
   before the LU factor), so ~300 dead admissions per model are
   cheap (~2 min) but pure overhead; DO_JFNK=T is a no-op on the
   production route.

## 5. Test coverage gap

Unit batteries exercise the solver core on surrogates
(test_jfnk_solver.py T0-T22, test_jfnk_opint.py operator
consistency, hookstep/GMRES/PC machinery). No production-object
end-to-end test asserts a committed Newton step, so the "unit
batteries green" route status in section 5 cannot detect that
JFNK never fires in the field. A meaningful acceptance test is a
small model run asserting jfnk_cmt >= 1.

## Verdict (06-Dec-2026)

PARTIAL -> architectural finding, not a wiring bug. The gate and
telemetry ladder is internally consistent and correctly
disciplined; the failure is that no offered tier can ever commit
on the production route:

- Frozen tier: inert by construction on lagged-field solvers.
  Quiet demand selects the J-pinned/stiff regime, the
  preconditioned direction is polluted by near-null trace rows,
  and the reach/FD gates veto every admission (~2060:0
  observed). The logged reason overstates the diagnosis - on
  this model the dominant residual rows are individually
  reachable; what fails is the step the preconditioner proposes.
- Coupled tier: the only operator carrying pops->opacity->J->
  rates, unreachable except via reach-fail fallback, and its
  LU-on-stored-BA preconditioner cannot approximate that
  operator (||Mz-v|| up to 1E21); every forced attempt ends
  budget_stop/stagnation with zero commits.

Options ranked by effort: (a) refuse DO_JFNK under
DO_NONMONO_SOB unless JFNK_COUPLED_SOB=T - honest status,
removes ~300 dead admissions/model; (b) record the reach gate
as "preconditioned-step veto" rather than "residual
unreachable" and stop charging probes to the Newton eval
budget; (c) the real fix - an operator-consistent coupled
preconditioner (carry the dJ/dn coupling, Schur or Broyden
class) plus repair of the mass non-finite perturbed evals;
(d) add a production end-to-end commit test as the acceptance
gate for pillar 4. Until (c) lands, DO_JFNK=T contributes
zero Newton steps and should not be cited as functional.
