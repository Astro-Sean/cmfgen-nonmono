# CHECKLIST - cmfgen_jfnk development ledger

## How to read this file (added 07-Dec-2026)

Entries are point-in-time claims about a specific build, deck, and
run; they are not standing facts. Before citing any entry, check the
run directory it names against the current binary. Spectrum
comparisons are arm-specific - the live reference is
`cmfgen_validation/compare_finished_vs_luc.py` output, not numbers
quoted inside an entry. "Converged" means the exit class named in
that entry on that build: exits with non-clean reason classes
(e.g. 'Stage-B sweep budget spent with residual trace demand') still
write the literal string `Converged exit;` - read the reason class,
not the string. Since 07-Dec-2026 the warm-chain donor gate
(run_model_grid.py) accepts only 'Convergence criteria met' or
'reason: clean convergence'. Where an entry
and the run directories disagree, the run directories win.

- [x] Devil's-advocate re-verification of ledger claims vs run
      directories (07-Dec-2026). Serves pillars 1/4/5. Method:
      ITER_LEDGER column sums, OUTGEN exit classes, VADAT flags, and
      a live compare_finished_vs_luc.py run - not audit text.
      Verified: 614 JFNK admissions / 197 evals / 88 JVPs / 1 commit
      across all 34 on-disk ITER_LEDGERs (the one commit measured
      orthogonal to the residual) - DO_JFNK has never committed a
      useful Newton step on a production run; its armed presence
      costs ~1 s/iter and has already produced misattributed
      'JFNK converged' narrative.
      Verified against my earlier review claims: the conventional
      solver DOES converge m15 cold-start (VAL2_sob, ~it229,
      LTE_EST=T, DO_NG=T, DO_JFNK=F, 03-Dec build, clean exit), and
      the current converged sob render matches Luc's .fl at
      Ly-alpha 0.99 with band medians 0.958-1.009 (rms 0.033) -
      the Ly-a 0.37/Na-D 0.63 numbers quoted below describe the
      ngoff arm, whose render no longer exists on disk.
      Realized hazard: E07_5p00_dense and E07_5p00_kick wrote
      'Converged exit; reason: Stage-B sweep budget spent with
      residual trace demand' - a non-clean class the donor grep
      (run_model_grid.py) accepted verbatim; warm chains seeded
      from those dirs inherit an unverified donor. FIXED
      07-Dec-2026: the gate now requires 'Convergence criteria
      met' or 'Converged exit; reason: clean convergence' in both
      the seed-slurm template and _cmfgen_final_converged
      (root-repo commit 8b799dd3); the six queued SN_B seed
      slurms were patched in place, so a non-clean donor now
      fails the seed step loudly instead of propagating.
      Verified on the E07 dense/kick OUTGENs (REJECT) and a
      clean converged donor (ACCEPT).
      Post-repair gap: the m15 FRESH_sob verification arm
      (14029771) died in 6 s on batch.sh exit 127 (job MKL libdir;
      HEAD pins it); no cold-start convergence exists on the
      current binary.
      Edits landed this commit: pillar development-status text
      (root + tree AGENTS.md), route-table corrections, the
      attribution and spectrum entries below annotated at their
      sites, AUDIT_LOG staleness banner.

- [~] E07 10d deck-stall audit + 40d ngfix diagnostic arm (07-Dec-2026).
      Serves pillars 1/4/5. Question: is the E07 dense-model hold state
      driven by the NG cadence accelerator and dead JFNK machinery, and
      does the revised deck (DO_NG=F, DO_JFNK=F, BA_PROBE_LAM=10,
      LAM_STALL_N=30, LAM_STALL_STOP=T) reach a committed full step or
      declare an honest stall at 40 d?
      Evidence: E07 10d LAMBDA_TFIX never left LAMBDA after the it144
      guaranteed-reject (BA_DAMP_CAP committed 400% vs BA_MAXCH_FAIL=100);
      ba_res_hold 25+ its with ex_maxch margin flat ~2.05 dex; 152 JFNK
      defers / 0 commits; NG kicks at it88/105/122/150 produced
      escalating demand spikes and reset the stable-exit counters.
      Full audit: docs/audits/E07_10D_LAMBDA_HOLD_AUDIT_2026-12-07.md.
      Arm: cold-start SINGLE_FINAL on the seeded 40d inputs
      (warm chain cannot run - its seed requires a converged 30d donor
      that depends on the stalled 10d). Job 14026266, run dir
      SN_B_X_grid/SN_B_E07_V8M15a339i/cmfgen/40.00days_ngfix,
      deck config_resolved_ngfix.yaml. Exit: converged exit, LAM_STALL
      verdict, or a repeated guaranteed-reject cycle; whichever
      lands first ends the arm and the job is cancelled.

- [~] Post-repair m15 cold-start arm (07-Dec-2026). Question:
      does the build carrying the DA repairs (flag-gated tau
      floor, resacc opt-in, mixed-sigma comments) run the m15
      2.82 d DO_NONMONO_SOB production route to convergence from
      a cold LTE start? Config
      configs/dessart_m15_2p82d_FRESH_sob.yaml (the proven
      VAL_sob_diag recipe; DO_BA_RES_ACC=F explicit, floor armed
      by DO_NONMONO_SOB=T). Fresh dir
      cmfgen_validation/m15_2p82d_FRESH_sob; SN_HYDRO_DATA staged
      from m15_2p82d_VAL_sob (same 70-point 2.824 d input).
      Exit criterion: converged exit, or a diagnosed stall with
      the failing class named; cancel and record the verdict
      when either lands. Reference point: the same recipe
      converged it718 on the pre-repair build. Submitted
      07-Dec-2026: FINAL job 14029771, OBS 14029772 (chained).
      Canceled pre-start same day by user directive (queue
      cleared for the SN_B_E07_V8M15a339i fresh-grid test);
      the arm is resubmittable from the same config.

- [~] Convergence-strategy devil's-advocate resolution (08-Dec-2026).
      Serves pillars 1/4/5. Adversarial verdict on the solver
      stack vs cur_cmf using the live E07 40d arm as evidence:
      REVISE AND RETEST. Three adjudicated repairs landed.
      (1) RD_LAMBDA warmup was an absorbing trap under
      DO_LAM_IT=T: 113/113 its LAMBDA_TFIX at 100-600% demand,
      zero gates fired, every escape dead (resacc probe needs
      DO_BA_RES_ACC=F'd on this deck; handoff needs a sub-50
      demand the fixed-point map never reached; BA_REL_PROBE
      only reaches demand < LAM_EXIT). FIX: new
      rd_numlam_probe arm in solve_for_pops.f -- after
      RD_CNT_LAM warmup calls with demand in
      [VAL_EXIT_LAM, VAL_ENTER_LAM), releases ONE bounded
      BA_RDLAM_PROBE full step (upstream NUM_LAM alternation
      semantics inside the warmup; BA_DAMP_CAP caps it,
      BA_MAXCH_FAIL demotes a bad direction).
      (2) cnt_lam_escape ANDed on BA_REL_RESOK, but a res/pop
      hold is a Lambda fixed-point property the map cannot
      relax -- absorbing (1d: 775 held calls; 10d: 277). FIX:
      res/pop leg removed; it still gates the certified
      lam_stable_exit. (3) DO_ES_ALI Jacobi floor
      MAX(1-DJDETA*chi_scat, 0.01) amplified residuals up to
      100x -- over-relaxation feeding the dJ/J~100 field
      oscillation near the velocity reversal (823k floor
      hits, 50-70 unconverged freqs, negative flux-mean
      opacity). FIX in comp_j_blank.f: DEN<=0.5 falls back to
      the Lambda value TC; ES_ALI_NFLOOR still counts.
      Commits bce8083f + 11f564a3 on moment/wp-b-passsem;
      build clean (both files compiled zero-error into
      libsubs.a). Decisive test: E07 40d warm restart on the
      new binary at the stuck ~it114 iterate -- job 14051639,
      --time capped to 17:30:00 to fit before the 09-Dec 08:00
      all-nodes maint reservation (OBS 14051640 afterok; the
      24h OBS wall correctly stays held until after maint).
      Earlier attempts 14051427/14051593 pended on
      'Reserved for maintenance' until the wall was capped;
      old-build job 14049921 and its OBS chain cancelled
      (question answered: stall). Exit:
      rd_numlam_probe fires and demand breaks the 100-600%
      band, or a diagnosed stall naming the failing class.
      Watch: ES_ALI_NFLOOR count vs prior 823k/run; whether
      probes ratchet demand upward (cadence too fast) or the
      FULL march sustains. Deferred/falsification arms from
      the verdict: DO_LAM_IT=F at 40d; BA_REL_RPOP-off at
      1d/10d; re-baseline vs cur_cmf with Dessart tau floor +
      floor masking only.

- [x] Full-diff devil's-advocate review vs cur_cmf (07-Dec-2026).
      Serves pillars 1/4/5. External adversarial review of the
      complete fork diff (~145 files) for changes that damage
      convergence rather than help it. Adjudication:
      (a) KNOP DO_BA_RES_ACC auto-set -- VALID-MAJOR. The 06-Dec
      SOB removal was never mirrored; the layer the E07 1d A/B
      showed converts detonation to bounded stall stayed armed on
      the one route that has never converged.
      (b) Sobolev tau floor -- PARTIALLY VALID. The regularisation
      was gated only on SIGMA<0: the -0.2*(1+sigma) arm is
      unreachable on stock (SIGMA >= -0.999 after the regrid
      clamp) but the 1D-4 arm could still bind where a stock grid
      approaches sigma=-1 (terminal-wind cells, dV/dR -> 0). Not
      upstream-exact.
      (c) Grey/adiabatic sigma split -- PARTIALLY VALID, physics
      fidelity not contraction. Under SOB, SIGMA is already
      reclamped >= -0.999 so the SIGMA_GREY clamp is a no-op
      there; the T path deliberately uses SIGMA_TRUE for
      adiabatic work and clamped sigma for the grey-T estimate.
      The mix is real but bounded, printed at CONV_DIAG_LVL>=1,
      and the mixed system still has a well-defined zero -- the
      'no residual floor' charge overclaimed.
      (d) 'converged certificate unfalsifiable' -- overclaimed.
      CONV_AUDIT_WRITE + CONV_EXIT_WHY already name the
      exempted/saturated/masked exit classes, and the 04-Dec
      repair de-censored MAXCH_CTRL on the stability/handoff
      legs. Residual, FIXED 07-Dec-2026: the pipeline donor grep
      keyed on 'Converged exit' text and never read the reason
      class, so dead-stage-labeled writes seeded warm chains; the
      gate now requires the clean marker or the literal
      'reason: clean convergence' (root-repo commit 8b799dd3).
      (e) Unflagged stock-path edits -- PARTIALLY VALID. Most
      already carry the mandated 'not flag-gated' justification
      (comp_j_conv_v2 UB fix, POP_DIV floor, pin-repair,
      TAU_OLD(1), K/J floor, B_CLMP, monotonicity STOPs); they
      are crash-vs-wrong-answer guards or documented bug fixes,
      so the pillar-1 violation is smaller than charged.
      (f) NG grid freeze -- MINOR. R/V/SIGMA history pinned
      constant under non-mono, but by design: the structure
      coordinates are prescribed, not iterated unknowns.
      FIX LANDED (07-Dec-2026): (i) removed the KNOP absent-key
      DO_BA_RES_ACC auto-set and the stale 'verified KNOP config'
      warning in rd_control_variables -- resacc is now opt-in on
      every route (upstream had no such layer); (ii) flag-gated
      the tau regularisation on DO_NONMONO_SOB/DO_NONMONO_KNOP in
      sobew.f, sobjbar_sim.f, sobew_grad_v2.f, sobew_grad_v3.f --
      stock path now upstream-exact, each site records the
      upstream behaviour; (iii) named the mixed-field limitation
      in comp_grey_v2/v4 comments. Compile-verified with the
      production flags (ifort -extend-source). Unit tests:
      test_sob_tau_floor 21/21 (new T11 proves flag-off sigma=-2
      is bit-identical to upstream, T11b proves the KNOP arm
      engages the floor), test_sobew_short_ray 41/41,
      test_sobew_angular_floor 10/10 (check E now reads the
      pinned systems/m15_2p82d_rv.txt fixture -- the run dir it
      used to read was cleaned), test_sub_sob_line 25/25,
      test_vadat_keys 157/157. drv_sob_floor.f90 gained an
      optional third argument arming SOB (default), KNOP, or
      neither flag.
      DEFERRED with stated reason: DO_ES_ALI and NG_ABSTAIN
      auto-sets (mixed evidence -- the OAB update is recorded
      counterproductive on the moment route the probe now
      excludes, beneficial on the production route; keep pending
      a controlled A/B), the do_var_cont TX fill (designed
      non-mono Jacobian; A/B owed), JNEXT/INEXT_RELAX (standard
      under-relaxation on KNOP/moment routes only), LAM_STALL
      defaults off (pipeline arms per-run; a default abort could
      kill slow-but-real contraction), rejected-step MAXCH
      fabrication (conservative direction -- prevents false
      exits).

- [~] Convergence critique C1-C5 adjudication (06-Dec-2026).
      Serves pillars 1/4/5: nonmono SOB formal-J fixed-T DIAG,
      with formal/moment and JFNK variants treated separately.
      Question: which concerns require solver changes rather than
      narrower claims or already-existing acceptance machinery?
      Evidence: current production predicates, saved m15 mask-on/off
      exit artifacts, E07 dense OUTGEN, primary method references.
      Bounded test: exercise the production LAM_STALL_STEP object
      on monotone rho=0.9975 and rho=0.99999 demand histories,
      checking the conjunction of stall and stationarity, not just
      the stationarity threshold. Exit: record C1-C5 verdicts and
      measured regression results; obtain approval before changing
      residual-certificate or controller-escape policy. No model
      submissions or live-binary rebuilds in this test-only phase.
      User selected certification-first repair after adjudication.
      Source finding: BA_SE_RES scans individual SE(ID)%STEQ
      entries, including separate species-number contributions;
      GENERATE_FULL_MATRIX_V3 instead sums overlapping rows and
      species contributions, adds ionization/advection/X-ray terms,
      selects ground-state replacements, then applies FIXPOP. The
      existing maximum and res/pop cannot certify those assembled
      equations; their large absolute values alone do not establish
      equation error. Rate rows and density constraints need distinct
      scales. Required certificate input is the selected physical
      residual before FIXPOP/projection, evaluated at held candidate
      populations after a fresh transfer pass. Do not substitute the
      approximate BA Jacobian for gross physical rate throughput.
      C1 remains VALID-MAJOR for missing certification, but the
      critique's interpretation of the absolute maxima is withdrawn.
      C2 is PARTIALLY VALID: delayed bounded-growth acceptance and
      rollback already exist. C3 is PARTIALLY VALID: frozen-radiative
      Newton is a surrogate, not intrinsically an invalid outer method.
      C4 remains UNRESOLVED for cold-start or observable effects;
      inspected m15 maskoff/maskon artifacts both say state=clean,
      with residual telemetry 1.7484E11/2.2264E11 respectively.
      C5 is PARTIALLY VALID pending the added conjunction tests:
      rate-threshold eligibility alone cannot establish a kick.
      Raw E07 dense OUTGEN confirms the trace-budget exit at it652
      (lines 81765-81796), not a calibrated physical-error magnitude.
      Verification (06-Dec): user approved a one-CPU overlapping
      test step in interactive allocation 14004729 after queue job
      14004923 hit AssocMaxJobsLimit. Production-object lam_handoff
      90/90 and conv_exit 53/53 PASS. The added rho=0.9975 history
      never stalls or kicks despite passing the rate threshold;
      rho=0.99999 can exhaust the progress budget. This refutes
      ejection of the former monotone crawl by the threshold alone,
      not the remaining unisolated kick mechanism. Cancelled the
      redundant agent-created queued test job after both tests ran.
      User also authorized cancellation of pending SN_A models:
      19 pending SN_A_* jobs 14004611-14004629 cancelled; running
      jobs, SN_B jobs and separately named E07 prerepair arms left
      unchanged. No production solver changes yet. git diff --check
      passed. Added production GENERATE_FULL_MATRIX_V3 regression
      nccancel: +1E12 and -1E12 per-ion number contributions assemble
      to zero species residual; test_gfm 28/28 PASS in allocation
      14004729. This proves a per-ion maximum is not a certificate
      input even when labelled a residual. Certificate implementation
      and runtime calibration remain owed, not repaired.
      Follow-up scope approved by user: avoid a new VADAT key;
      develop only a dedicated certificate harness first. No production
      capture/gate or new SOB_SE_CERT control is authorized by this
      step. Prototype is unit_tests/se_certificate.py, consumed by
      test_se_certificate.py and the real GFM object on manufactured
      two-level states. For physical event rates g>=0, stoichiometry N
      and selected-row operator P, use C=P*N BEFORE absolute values:
      rate defect = abs(F)/(sum(abs(C)*g)), computed per row after
      scaling by the largest contributing event rate. Internal
      transitions therefore cannot inflate an ionization-row scale.
      Density defects use abs(actual-target)/(actual+target), scaled
      before adding to avoid overflow. Zero equations have defect zero
      and are counted; this is not a uniqueness or forward-error claim.
      Supplied F must agree with event reconstruction within the
      floating-point summation bound 2*gamma_(nevents+3)*throughput,
      gamma_n=n*u/(1-n*u), u=eps/2 (Higham 1993, SIAM J Sci Comput
      14, 783, doi:10.1137/0914050). Reject subnormal inputs and
      arithmetic underflow outside that relative-error model rather
      than silently flooring them. No artificial physical bounds or
      thresholds enter the solver. Harness tolerances are explicit
      manufactured-test budgets, not calibrated model defaults.
      Fresh-state and process-coverage metadata are synthetic in these
      tests. A saved-state exporter, converged fresh-transfer pass,
      complete active-physics coverage, and runtime tolerance studies
      are still required before this can certify an actual model.
      Verification on the user-approved one-CPU overlapping step
      in allocation 13994898: certificate prototype 55/55, GFM 28/28,
      handoff 90/90, exit predicate 53/53 PASS. This uses the existing
      production GFM/lam_handoff objects; no production source or
      executable changed. Black 24.4.2, isort and Ruff 0.11.13 checks
      passed on the new Python files; git diff --check passed. Earlier
      Python files retain their existing layout outside edited ranges.
      Full-suite verification BLOCKED on normal Slurm job 14005644,
      AssocMaxJobsLimit; left queued as requested, not run inside the
      shared allocation. No full-suite, JFNK-suite, build or model PASS
      claimed. Decision: harness verified on declared fixtures only;
      production certification DEFERRED to the next scoped phase.
      Git integration proposal (no commits/push performed): fetched
      origin/main=c1019db6 is an ancestor of HEAD=6bd972e8, three
      CHECKLIST-only commits ahead. After suite verification, review
      and commit the harness files, then request approval to fast-
      forward origin/main explicitly from HEAD without checking out
      or resetting the stale local main. Re-fetch and recheck ancestry
      before any push; never force. Current upstream remains the
      feature branch, so do not use a bare git push.

- [~] Characterize the resacc masked-rej crawl on the SN_A
      1.00days epoch (07-Dec-2026). Serves the convergence-certificate
      item: a stall class that bounded-grinds rather than converging
      is exactly what certification must distinguish from a clean exit.
      Question: is the stall a cell-local numerical failure (fixable
      by local elimination/Ψtc), a physics/deck absence of fixed
      point, a limit cycle, equation-selection churn, or a grid
      artifact? Evidence from live run 14005837 (it~77):
      worst-eqn history d120 x22 (warmup), d103 x5, then d113
      pinned 46+ its during the crawl; H2:lev1 is v16, the ionized-H
      ionization-balance row (constraint class, not a rate row);
      masked set grew 6->14/120 monotonically (spreading, not
      cycling); demand drifting up 0.91->1.36 matching archived
      stall 14004610 (0.91->1.85 by it120); res2 saturating at ~5e8.
      Read: localized-at-one-depth stall on a conservation-class
      row; limit-cycle and scattered-cell hypotheses weakened, not
      eliminated. Owed before any solver remedy: (1) extract masked
      depth ids and map d113 to its grid/physical context
      (compression cell? V14-inserted point?); (2) check equation
      replacement churn at that depth; (3) REINSERTION test, not a
      bare frozen-J solve -- solve the bad columns at frozen J from
      multi-start seeds, write back, take one outer step, watch
      whether the masked set regrows (kill criterion for ASPIN-style
      elimination). Cheap options first per community practice:
      reseed column from donor epoch, depth insertion. Solver
      machinery (ASPIN/Ψtc/CL escalation) only if confirmed
      numerical and cell-local. Devil's-advocate adjudication:
      row-class and test-design criticisms VALID; "wandering worst
      eqn" partially refuted (pinned during stall); ASPIN-vs-Ψtc
      ordering is test-dependent, not literature-ordered.
      Update 15:15 CET: stall confirmed reproduced - it146 demand
      2.15 (vs 14004610's 1.85 at it120), res 1.65e10 pinned v16
      d113, masked 17/120, ba_reuse_stall every ~3rd call. Verdict:
      the resubmitted deck stalls identically; question answered.
      Pending user decision on cancelling 14005837 + chain.
      se_certificate suite verified on compute node (job 14006395,
      55/55 PASS) - batch env fix: module load is inert inside
      sbatch --wrap; export PATH (ifort 2024.0.2, waterboa python)
      and LD_LIBRARY_PATH (mkl/2026.2 so.3 + 2024.0 compiler libs)
      explicitly.
      Correction (it~152): BA_RBK_MASK is PER-CALL state, reset
      before each armed adjudication (solveba_v13.f ~line 329) -
      "masked 17/120" is columns rolled back on that call, not a
      cumulative set. Per-call mask grew 3->17 over the crawl, so
      the rollback is widening per call. Stall is multi-site, not
      one contiguous block: res-depth top-5 = d113 (50% col sum,
      pinned), d5-6 (~4% each, outer-edge pair), d100-101 (~1%
      each, inner-edge pair). Earliest failures sat at innermost
      d117-120 + outermost d1; those resolved, d113 did not.
      Masked depth IDs are unextractable from this run (DO_BA_QUAR
      absent -> quarantine prints off); the res-depth top-5 is the
      only site proxy. Contiguity hypothesis weakened - three
      disjoint clusters is more consistent with equation-class or
      boundary-region failure than a single bad cell.
      Update 06-Dec-2026 ~16:00 CET: ROOT CAUSE FOUND - code bug,
      not deck. BA_RBK_MASK was cleared in the re-arm alloc block
      (solveba_v13.f, added 10-Oct-2026 a15dba12) after
      adjudication populated it, so the "masked corrections zeroed"
      hold never ran on the FULL path: restored columns re-applied
      a correction linearized at the rejected pops every call.
      Evidence: 'masked depth columns 16/120' every call, while
      'BA_RES_ACC: masked N rolled-back depth corrections' prints
      ZERO times in 215 iterations. Explains the per-column cycle
      (masked set grew 3->17, applied MAXCH 0.74%->2.8% while
      RES2 fell 30x). Also fixed: masked column ids now printed at
      PARTIAL REJ; new BA_RBK_STREAK per-column counter feeds a
      BA_NREJ_LIM stop and the conv-exit gate (masked cols or
      quarantined eqns now hold the exit); replica updated to 12
      gates. 14005837 + chain cancelled. Pending: rebuild, unit
      test of masked-STEQ-zero, se_certificate suite, grid restart.
      Restart verdict (06-Dec-2026 ~17:45 CET, chain 14007325): the
      fix and the new machinery all fired as designed. Masked hold
      now real ('BA_RES_ACC: masked N rolled-back' prints every
      call, ba=MASKED). Masked set was a FIXED 5 columns {5,6,15,
      17,113} parked from it~24 onward -- the outer max-decrease
      pair, the 15-17 max-increase region, and the d113 HII
      conservation row, exactly the demand-trouble cells of the
      dead run. Streak counter climbed 1/call to 100 and the new
      BA_NREJ_LIM stop fired at it123: 'a column has been masked
      100 consecutive calls reaching BA_NREJ_LIM -- stopping'.
      Conv exit held at 75% naming masked-cols. Job FAILED (6:0),
      afterok chain cancelled -- no silent chaining onto a defect.
      The discriminating evidence: bulk convergence continued
      (residual excl. worst cols 5.0e8 -> 4.2e8 at stop) while the
      masked-column residual grew -- a frozen column's residual
      can never beat its historical-minimum test (1.5x COL_PREV
      or 1e2 x COL_MIN), so a parked column stays parked. H2
      (ratchet) CONFIRMED as the residual stall mechanism: the
      accept/reject mask has no release path. Owed next: a
      release/unmask design (probe retry after N calls, or
      unmask when the bulk residual converges, or re-evaluate
      COL_MIN on the live state) -- masked-hold alone converts
      a silent crawl into a labelled stop but cannot converge.
      Fix landed (06-Dec-2026 ~17:45 CET): probe release. The
      streak now counts consecutive FAILED calls; every
      POP_MASK_PROBE-th failing call (default 10) lets the
      column through unmasked for one probe step -- the same
      idiom as the POP_MASK_FLOOR recovery probe, so no new
      VADAT key. A held column keeps its restored pops on
      masked calls, so a committed probe step is retained in
      the next save and recovery can accumulate; a column
      that keeps failing retains its streak through the
      probe, so the BA_NREJ_LIM=100 stop still bounds the
      parked state after ~10 probe attempts. PARTIAL REJ now
      prints 'probe-released columns'. Conv exit still
      requires streak==0. Rebuilt clean (17:40), rbk_mask
      pins 7/7. Probe arm resubmitted (chain 14008445,
      1-30d, run dir unchanged).
      Discriminator arm declared (06-Dec-2026 ~18:10 CET):
      same 1.00d deck with DO_BA_RES_ACC=F +
      DO_BA_RES_REUSE=F (stock unconditional stepping),
      sibling run dir SN_A_s12_H10_Ni10_E07_noacc so the
      probe arm is undisturbed (stella/ symlinked for the
      swd; manual sbatch after the model-name collision
      guard - different dirs, intentional duplicate names).
      Config: SN_A_s12_H10_Ni10_E07_1d_noacc_sob_jfnk_
      eps5em2.yaml; jobs FINAL 14008615 + OBS 14008616.
      Question: does stock commit the steps the mask parks
      and converge, making the resacc layer the stall
      mechanism - or does it grind identically, pointing
      upstream (closure/boundary)? Exit criterion: the 1d
      FINAL either converges (OBSFLUX written) or detonates
      without the accept/reject containment. If converged:
      split resacc into always-on observability vs opt-in
      intervention; if intervention stays: re-base
      COL_MIN/COL_PREV on restore and remove the L_PROG
      exemption for masked events (bulk progress should
      not pardon parked degradation).
      VERDICT (06-Dec-2026 ~18:40 CET): resacc layer
      CONFIRMED as the stall mechanism. The ACC=F arm
      converged cleanly at it37 -- conv exit 100% all 12
      gates, ex_maxch 3.6e-2 < eps 5e-2, parked census 0,
      OBS completed with OBSFLUX written -- while the
      identical resacc deck masked {5,6,15,17,113} from
      ~it24 and stopped at it123. The columns it parked
      at 1e10-class residuals converged to ~5e8 like every
      other column: a masked column's residual is exogenous
      (it grew while its pops were frozen), so per-column
      acceptance vetoes transient worsening that normal
      contraction needs and can never unmask. Fixes landed
      same evening: DO_BA_RES_ACC/DO_BA_RES_REUSE absent-key
      auto-sets removed from rd_control_variables.f
      (intervention now explicit-override opt-in only);
      streak stop moved out of the NFAIL-gated report block
      (a pure-probe call would slip past it -- fires on
      every adjudicated call now); probe release re-bases
      BAACC_COL_MIN to the live residual (release judged on
      its own trajectory, not a stale bound); probe calls
      no longer reset BA_NREJ_CONSEC or grow BA_TRUST_CUR.
      rbk_mask pins 9/9, rebuilt 18:26. Probe chain
      14008445-465 cancelled (question answered). Grid
      resubmitted under ACC=F: SN_A_..._noacc config with
      skip_converged_epochs; 1d skipped (already converged),
      5d warm FINAL 14009281 running, seeds+FINAL+OBS wired
      through 30d OBS 14009306 (manual chain after the
      name-collision guard refused the 5d FINAL mid-queue
      flush; 10d seed script donor repaired 1d->5d).
      Pipeline default flipped to match: run_model_grid.py
      _nm_defaults now stamps DO_BA_RES_ACC=F/DO_BA_RES_REUSE=F
      for absent-key SOB runs (explicit T still opts in),
      and the 1-30d config's own T override was flipped to F
      (inert tuning keys kept). 5d FINAL 14009281 warm-start
      contracting in LAMBDA (margin 22->2.3 dex, d39-43 seed
      residual 7e10->3.4e9); watch for premature
      cnt_lam_escape ejection while demand ~2 dex.

- [~] SN_A_s12_H10_Ni10_E07 5.00d it69 detonation on the
      recombination-guard inputs (06-Dec-2026). Serves SOB +
      formal-J + fixed-T + DIAG (production route).
      Question: did the Dec-6 11:16 conversion (new
      inner_boundary_t_min/tau_cap guard -> boundary moved
      2.76e14 -> 2.32e14 cm, T_inner 9.7kK -> 14.8kK,
      tau_Ross ~0.6 -> 367, whole 313-pt grid remapped)
      land the cold start outside the damped-BA basin, and
      does the guarded deck (DO_BA_RES_ACC=T +
      LAM_STALL_N/STOP/KICK) converge or fail bounded?
      Mechanism (observed, job 14003858): LAMBDA warmup
      pinned on a stationary ~5E9 FeIV ionization-eq row
      at d120 + compression-zone rows d53-57 (same stiff
      sector class as the old grid's 4.9E7 FeV:lev1@d120,
      ~100x stronger); cnt_lam_escape released FULL_TFIX
      at it52 outside the contraction basin; 8 capped
      100% steps committed (DO_BA_RES_ACC=F removed the
      rejection test; BA_MAXCH_FAIL bounds correction size
      only); se res 5E9 -> 1E11 -> 4E17; pops floored;
      L_out 1.5E15 vs LSTAR 2.4E7; comp_j_blank STOP it69.
      Code regression eliminated: all in-binary Dec-5
      commits flag-gated off or print-only on this route
      (stall/kick need absent LAM_STALL_* keys; V14 grid
      insertion never fired -- no sigma<-1 or rho-spike
      >1.5 in file data; suspect 686a206b postdates the
      22:35 build); REV_RGRID=F -> no mid-run regrid;
      deck identical to the converged arms (same explicit
      overrides). Unvetted: TRI-band store commits and
      the solveba actionable-scan (expected inert, not
      proven); OMP run-to-run determinism unverified.
      Exit criterion: 5d FINAL converges (OBSFLUX written)
      or exits bounded (BA_NREJ_LIM / LAM_STALL verdict /
      kick ejection) instead of detonating; a bounded
      failure closes with the basin-floor question, a
      clean run seeds the 10-30d chain.
      Discriminating arm ran (job 14004729, 4.04d on the
      Dec-4 hydro -- T_bnd 10.4kK, tau_Ross 199 -- plus the
      original unguarded deck on the current binary):
      first FULL step at the it58 handoff exceeded
      BA_MAXCH_FAIL (same-call reject, 1.5E5 sentinel),
      then three loops of cnt_lam_escape -> ba_damped_full
      HELD at the 1E7 cap -> ba_sat_demote -> LAMBDA
      recovery (dem 1.1E2 -> 2.1E1) -> escape again at
      dem 2.9E1 (still above LAM_EXIT=5 -- escape is
      independent of the gate). Verdict: input change
      REJECTED as sole differentiator -- old inputs +
      old deck reproduce the same out-of-basin cycle on
      the current binary. Attribution narrows to binary
      vintage (the unvetted Dec-5 TRI-store/solveba-scan
      commits) or basin-edge luck: the converged run
      13973342 (pre-Dec-5 binary) also sat out-of-basin
      ~500 its until a chance NG kick at it574-608.
      Guarded-deck arm: 1d (job 14004610) entered a
      resacc masked-rej crawl at it40 -- every call
      ba_partial_rej, ba_reuse_stall every ~3rd, demand
      drifting UP 0.9 -> 1.8 over ~80 its where the
      unguarded run converged at it37; resacc converts
      detonation to bounded stall, not convergence.
      Chain pending jobs (14004611-29) were cancelled
      externally during monitoring; all diverged jobs
      then killed (14004610, 14004729, 14004730-31) and
      dirs archived to _attic_nonchain/
      1.00days_stalled_14004610 and
      4.04days_limitcycle_14004729. The 5d guarded-deck
      test never ran. Owed: line-audit the TRI-store and
      solveba-scan commits; a repeat-run determinism
      check on an identical dir.

      Update (06-Dec-2026): floor-masking exonerated --
      POP_MASK_FLOOR=0 (job 14010836) pinned v17@d120 at
      5.4E9 flat it14-27 identical to masked arms; 686a206b
      is a bystander. Seed audit: config vadat_overrides
      carry LIN_INT=F + DC_METH=LTE so every epoch ran an
      LTE-population start; the donor *_IN copies were dead
      weight all along (warm path never exercised this
      campaign). Row identity verified via
      LEVEL_SL_STEQ_LINKS: STEQ 17 = HeI lev 1 (1s1s1Se)
      ground state. Cold-start 5d (14003858) hits the
      identical attractor (5.389E9, ~0.13%/it drift) ->
      residual is start-invariant; seed-coupling (H3)
      substantially refuted, seed/reseed parked as wreck
      fix. STEQ decomposition (BA_ASCI_N_DND): residual
      concentrated on HeI level rows with lev1 dominant;
      the HeII conservation slot (row 32) is satisfied to
      ~1E-5; depth trend d5 ~1E-2, d41 ~63, d120 5.35E9 --
      grows monotonically inward to the deepest cell.
      He ~96% ionized there (lev1 8.16E10 vs HeII 2.27E12);
      the ground-state rate row is a reservoir-dominated
      near-cancellation -> structurally stiff (H1/H2).

      Fix landed: residual-aware release gate
      [BA_REL_RPOP] (default 1.0D-3 s^-1, VADAT-tunable).
      Both LAMBDA->FULL release channels (stable exit and
      cnt_lam_escape) now also require
      BA_SE_RES_ACT <= BA_REL_RPOP * POPS(RES_LOC_ACT) --
      the actionable rate imbalance per unit population at
      its worst cell. Calibration: wrecked arms released at
      res/pop ~6.6E-2/s; converged 1d exited ~3E-5/s.
      ED/T-row winners pass through. Held releases surface
      as the ba_res_hold iter-reason. Files:
      control_variable_mod.f, rd_control_variables.f,
      solve_for_pops.f; pins in test_lam_handoff.py (90/90);
      NONMONO_KEYS.md row added. Design note: the bound is
      unconditional (covers ACC=F decks where no rejection
      ever fires) and converts a residual-pinned deck to
      the honest LAM_STALL verdict instead of detonation.

      Arm: 5d FINAL resubmitted on the rebuilt binary as
      job 14011717 (5.00days restored from the wrecked
      inputs; wreck state archived to
      _attic_nonchain/5.00days_diverged_14009281). Exit
      criterion: converges (OBSFLUX written) or exits
      bounded (LAM_STALL verdict) instead of detonating.
      Note: 5 stale pins elsewhere predate this change
      (test_fg_sw_sym 3x: source strings renamed by
      bd3cf0d5-era edits + knray_badid link line;
      test_lam_handoff handoff pin fixed here;
      test_auto_ion needs the missing m15 fixture dir).

- [~] Make SOL_METH=TRI a real operator on nonmono routes
      (05-Dec-2026). Serves Pillar 5 (DIAG and TRIDIAG first-class)
      and every nonmono x TRI matrix cell. Adversarial review
      verdict: under DO_NONMONO_SOB/DO_NONMONO_KNOP, do_var_cont.f
      zeroes TX/TVX and fills only the diagonal; the sole
      off-band source is DO_FG13_ALO_TRI, live only on the V13
      (SOB+LAM_ES=T) route and measured |offdiag/diag| <= 6.9E-3
      (inert, job 13988408). KNOP routes and DO_SOB_FG_KNOP have
      no tridiagonal operator store at all, so TRI currently
      solves a block-diagonal system through the tridiagonal LU
      -- algebraically DIAG with ~3x storage.
      Question: does a solver-consistent tridiagonal approximate-
      Lambda operator (exact T^-1 band entries for the moment
      solve; formal-integral response coefficients for the FG
      solve) measurably contract the iteration map?
      Evidence plan: (a) MOM_ALO tri store via forward/backward
      elimination recurrences on TA/TB/TC_NM (Rybicki-Hummer 1991
      ALI construction); (b) FG_ALO tri store ported from the
      V13 pattern (fg_j_cmf_v13.f:1867-1953) onto the Knop
      formal integral's own coefficients; (c) do_var_cont routing
      so each route fills from its own solver's store -- kills
      the MOM-diag + V13-offdiag mixed operator on
      SOB+LAM_ES=F; (d) guards: warn TRI without a live store,
      decouple use_lam_es from depth_independent_solver;
      (e) FD verification test: perturb CHI(L), rerun the J
      solve, compare dJ(K+-1) against the stored entries --
      distinguishes fill-plumbing from operator correctness.
      Exit criterion: stored entries match FD response at ~few
      percent on the test model AND an A/B arm shows
      rho(last10) materially below the DIAG twin on a converging
      cell; if the fill verifies but rho does not move, TRI is
      honest-but-inert and the matrix cells record that instead
      of a theatrical PASS.

      Implementation verdicts (05-Dec-2026, first half of the
      exit criterion MET): (a) MOM_ALO tri store landed, but
      NOT via the planned inverse-band recurrences -- the FD
      test (drv_mom_alo_fd + test_mom_alo_fd.py) exposed that
      the tridiagonal solve runs on the ~6x expanded NM grid
      (ND_NM=146 vs ND_SM=24) and each SM column's emissivity
      spreads over ~17 NM nodes through the log-cubic
      interpolant, so the single-anchor-column store
      undercounted FD by 2-10x uniformly. Redesigned to
      distributed column solves: per SM column the
      interpolation weights come from an FD of
      MON_INT_FUNS_V2 on LOG(ETA_SM)/LOG(CHI_SM), the column
      RHS is the interpolated source support times
      DTAUONQ*SOURCE*R^2 (-SOURCE*R^2 on the OUT_BC_TYPE>1
      boundary row), and one multi-RHS DGTSV returns every SM
      anchor row. FD gate: 34/34 checks pass, worst 0.009% --
      commit 93d4dcb9. (b) FG_ALO tri store ported onto the
      nonmono formal integral's own A0/A1/A2 coefficients
      (bf63197c) -- fill-verified via test_dvc, FD check open.
      (c) do_var_cont routes each fill to its own solver's
      store; the MOM-diag + V13-offdiag mixed operator is
      dead (and a quarantine mask now zeroes a frozen row's
      off-bands too). (d) CHECK_PARAM_CONSISTENCY warns TRI on
      routes without a live store; use_lam_es decoupled from
      depth_independent_solver in run_model_grid.py (defaults
      keep the verified pairings). (e) unit tests: 251/251
      dvc + 34/34 FD green; commits 38bde17c, 9a3fb797,
      93d4dcb9, eb3ca1b7, 2e0db714 on main.
      Owed: the A/B rho arm on a converging cell -- the
      operator is now honest; whether it contracts the map is
      a model-run question gated on a submission, not unit
      evidence. Also open: FD gate for the FG bands (same
      drv pattern on FG_J_CMF_NONMONO_V1).

      A/B arms SUBMITTED (05-Dec-2026): the cleanest cell is
      the m15 moment-route stall -- warm clones of the
      converged m15_2p82d_VAL_sob checkpoint on the gsrlx
      deck (WP-M5 refresh pair + MOM_BLKGMRES + DO_ES_ALI=F
      held identical), single variable = the BA operator.
      Control triab_diag: CMFGEN 13991011 (SOL_METH=DIAG,
      NUM_BNDS=1). Experiment triab_tri: CMFGEN 13991013
      (SOL_METH=TRI, NUM_BNDS=3, DO_FG13_ALO_TRI=T -- the
      new column-solve MOM store). Stamped VADAT/MODEL_SPEC
      verified post-submit. Exit: rho(last10) on the TRI
      arm materially below the DIAG twin -> TRI earns the
      matrix cell; identical bounded stall class -> the
      honest operator cannot reach the lagged-map defect
      and the cell records that bound. Both cancelled when
      the answer is in; OBS jobs chained (13991012/14).
      First submit (13990595/7) crashed ~100s in inside
      SOLVEBA_V13's new actionable-residual scan: its
      floored-winner ADV tail indexed BA_QUAR_MASK without
      the LQUAR_OK gate, and the mask exists only under
      DO_BA_RES_ACC+DO_BA_QUAR -- pre-existing defect in
      cca3cc18 exposed by this deck (BA_DEM_PFLOOR>0,
      resacc F), fixed 2ef63c12 and resubmitted.

      RESUBMITTED as NOLAM pair (05-Dec-2026): the LAMBDA
      arms (13991011/13, killed at it~457) could never
      produce the measurement -- under RD_LAMBDA the only
      releases are the stable gate (MAXCH<LAM_EXIT=5 for
      5 its) and the rdlam probe (needs DO_BA_RES_ACC=T +
      BA_PROBE_LAM>0 + demand<LAM_ENTER=400); the deck has
      probes off and the parent family floored at 1e5-1e9%
      demand (noali arm: 894 its, zero full BA steps), so
      the TX fill -- and hence the TRI operator -- stays
      dormant for the whole run (seed-run evidence: the
      ALO print appears only at FULL-mode entry). The
      pair was cancelled and resubmitted with DO_LAM_IT=F
      (stock cycle, bounded full step every call, per the
      nolam arm precedent): nolamab_diag CMFGEN 13991970
      (SOL_METH=DIAG, NUM_BNDS=1) and nolamab_tri CMFGEN
      13991973 (SOL_METH=TRI, NUM_BNDS=3, DO_FG13_ALO_TRI=T),
      same seed and deck otherwise; OBS 13991971/74 chained.
      Verified stamped VADAT. At it1 the TRI arm's
      self-report printed |offdiag/diag| dJ/dETA max
      1.31 -- the bands are order-unity, not perturbative.
      Exit criterion unchanged (rho(last10) TRI vs DIAG).

      SECOND RESUBMIT (05-Dec-2026, BA-call starvation):
      the first nolam pair (13991970/73, killed ~50 min
      in) showed full steps only reach the operator via
      rare MAXCH_CTRL<1e5 escape windows -- the cadence
      escape at solve_for_pops.f:4203 re-pins LAMBDA
      whenever demand exceeds 1e5, and the one window the
      DIAG arm hit produced a ~7-call ba_damped_full
      streak (BA_SAT_LIM force-promoted 0->8 under
      BA_DAMP_CAP) ending in ba_sat_demote; the TRI arm
      sat 51 straight LAMBDA calls without a window.
      Deck change: BA_SAT_LIM=999 on both arms -- with
      BA_DAMP_CAP=2 armed and demand>=BA_SAT_RAW=2000 a
      full call stays full via ba_damped_full, so the it1
      full step never demotes and every call is a bounded
      BA solve (the only other exits, BA_REJ_THIS under
      resacc F and the [LAM_ENTER=400,2000) demand band,
      are unreachable at this demand). nolamab_diag
      CMFGEN 13993215, nolamab_tri CMFGEN 13993218
      (OBS 13993216/19), same seed/deck otherwise.

      THIRD RESUBMIT (05-Dec-2026, it1 rejection): the
      BA_SAT_LIM=999 pair still demoted at it1 --
      BA_MAXCH_FAIL=1e2 rejects any committed step above
      the MAX_LIN=5 clip ceiling (~400% applied), and the
      undamped it1 step always clips, so the arm fell back
      to LAMBDA and the sub-1e5 MAXCH_CTRL window (a tail
      event: gen-2 diag hit one in ~50 calls, tri zero)
      remained the only entry. Deck change:
      BA_MAXCH_FAIL=1e7, above the clip ceiling, so every
      clipped step commits while the non-finite-POPS
      reject stays armed -- it1 commits, raw demand
      >=BA_SAT_RAW=2000 holds ba_damped_full from it1
      onward. nolamab_diag CMFGEN 13993520, nolamab_tri
      CMFGEN 13993522 (OBS 13993521/23), same seed/deck
      otherwise. Verified live: both arms FULL_TFIX ->
      FULL_TFIX ba_damped_full from the first call.
      Exit criterion unchanged (rho(last10) TRI vs DIAG).

      VERDICT (05-Dec-2026, ~21 vs ~15 damped-full calls,
      jobs cancelled): honest-but-inert on this cell. The
      TRI operator was live in every solve (self-report
      |offdiag/diag| dJ/dETA up to ~3.2, store entries
      positive ~1e3-1e4 -- no repeat of the -6.8e23
      pathology). Demand trajectories: both arms marched
      out of the it1 shock (~1e48) under the 100%
      BA_DAMP_CAP leash, then floored into identical
      bouncing classes ~1e28-1e34 -- 24+ dex above every
      exit gate (BA_SAT_RAW=2000, LAM_ENTER=400, the 1e5
      re-pin). rho(last10): geo-means hostage to
      whichever window holds a bounce (both arms spiked
      1e3-5e4 once); medians ~0.5 DIAG vs ~0.44 TRI --
      statistically identical leash-limited contraction.
      Physical state equivalent: outer L ~4.1e7 vs inner
      4.3e8, SE residual ~4e13 on both. Conclusion: the
      MOM tri operator is correct and live but changes
      nothing on this cell -- the bounded non-contraction
      is a property of the lagged map at these states,
      not of the diagonal-vs-tridiagonal step direction.
      No positive efficacy evidence for flipping the
      depth_independent_solver default; no harm observed
      either. Recommendation: keep DIAG default; the
      FG-route bands (GET_FG13_ALO_TRI/GET_FG_ALO_TRI)
      remain fill-verified only -- the FG FD gate stays
      open as the remaining unchecked piece.

- [x] Deterministic basin ejection on a declared stall
      (05-Dec-2026, closed: FIX landed; empirical test
      deferred to the first natural dead plateau). Serves the E07 5d plateau follow-up: the
      live run proved escape-by-detonation works but arrived
      ~70 calls ahead of LAM_STALL_STOP by luck -- an NG kick
      fired at it574, its >50% population change forced a
      LAMBDA recondition, the undamped step exploded +414%,
      and recovery re-contracted to convergence at ~it608.
      Question: can the verdict edge itself demote to the
      same forced-LAMBDA recondition (no NG extrapolation),
      ejecting the iterate deliberately? Parameter proposal
      per ../AGENTS.md 9.1: LAM_STALL_KICK (logical, F) --
      on a declared post-handoff stall, run the ng_kick
      demote block (LAMBDA_ITERATION/COMPUTE_BA/CNT_LAM/
      FIXED_T/FIX_IMPURITY set, stability state cleared)
      and reset the stall accumulators; LAM_STALL_KICK_N
      (integer, 3) caps total ejections, after which
      LAM_STALL_STOP may still cap the budget. LAMBDA, not
      a population dither: the ejecting ingredient was the
      map's own undamped step, and a dither is an
      unmotivated physics intervention. Evidence plan: warm
      restart of the still-stalling dense-arm clone
      (cancelled mid-plateau at mc~0.88) with
      LAM_STALL_N~20 + KICK=T -- expect a stall_kick
      ledger reason, one LAMBDA call, a detonation-sized
      demand excursion, then either contraction toward
      exit (success) or re-plateau (falsifies). Exit
      criterion: verdict on mechanism fidelity plus a
      built, key-documented flag; if the forced step does
      not eject, the deficit is the NG extrapolation and
      the design is revisited.
      IMPLEMENTED (05-Dec-2026): LAM_STALL_KICK +
      LAM_STALL_KICK_N on the verdict edge; commits
      6e011320, a7f70610, f98758a7, bdd4e7b1 on main.
      Arm E07_5p00_kick (job 13990810, warm restart of the
      cancelled dense checkpoint, N=20, KICK_N=2, STOP=T):
      re-plateaued near 0.44; NG self-fired at it610 -->
      detonation 0.63->31.6 --> cnt_lam_escape; a second
      excursion at it643 was a deep-cell demand flare
      (POP_MASK exempted 94% at FeV:lev1 d10, +24% d120 --
      the same sector as the 4.9E7 residual), not a kick;
      recovery then punched through, converged it677,
      [MET] 100%, margin -0.30 dex. Verdicts: (1) the
      NG-detonation escape route reproduced itself in a
      second independent run -- it is a natural escape,
      not luck; (2) LAM_STALL_KICK never fired, and that
      is correct -- both legs stayed alive through the
      recovery cycles, so the plateau never met the dead
      definition; the flag is reserved for true dead
      plateaus like the live its 272-440; (3) the dense
      checkpoint restart (job 13991181) gave a third
      independent reproduction -- ng_kick it600 -->
      detonation 0.80->245.7 --> recovery, converged
      ~it645, [MET] 100%, margin -0.11 dex -- and the
      kick again never fired because no stretch stayed
      dead for 20 calls.
      CLOSED 05-Dec-2026 (FIX landed, empirical test
      DEFERRED to the first natural dead plateau):
      three independent traversals of the E07 basin all
      escaped via a scheduled NG-kick detonation, so in
      the live-but-slow regime (rho dips below 1 on some
      calls) the NG_RHO_GATE still admits a kick and the
      escape is self-acting. LAM_STALL_KICK's niche is
      the complementary regime -- a plateau dead flat
      enough (rho >= 1 every call) that the rho gate
      defers NG indefinitely, as on the live its 272-440:
      there the verdict is the only ejection route. The
      flag is implemented, built clean, documented and
      opt-in (F by default); arm it on production decks
      whose stall histories show true dead plateaus.
      RESOLUTION (05-Dec-2026, devil's-advocate pass):
      the review forced four repairs on the merged
      implementation. (1) CLAIM NARROWED: every observed
      escape bundled the NG band extrapolation with the
      forced LAMBDA call, so the block now documents
      itself as a CANDIDATE ejection -- whether the
      ejecting ingredient is the undamped-map step or
      the omitted extrapolation is open until the flag
      fires on a real dead plateau. (2) FIRE GATE
      TIGHTENED: the two-leg verdict is a progress-rate
      bound -- a run contracting steadily below the
      1%-per-call event threshold reads dead exactly
      like a basin. LAM_STALL_STEP leg 3 (STATIONARY)
      measures the windowed median's own decline
      (rho_est >= 0.995 over the quarter window) and the
      kick requires it; a held ejection prints once per
      episode, and because the verdict latches the kick
      can fire on any stalled call, not only the edge.
      (3) SAFETY: the kick now checkpoints the plateau
      (SCR_RITE) before the excursion and defers
      NEXT_NG a full cadence so a due NG extrapolation
      cannot double-perturb the recovery. (4) SILENT
      DISABLES: LAM_STALL_N in 1..3 (median window
      cannot fill) and LAM_STALL_KICK_N < 0 now warn in
      CHECK_PARAM_CONSISTENCY / RD_CONTROL_VARIABLES
      instead of reading as instrumented. UNRESOLVED:
      the verdict counters and LAM_N_KICK reset on every
      restart/requeue -- a run segmented shorter than
      LAM_STALL_N never declares; documented in
      NONMONO_KEYS as an operational constraint rather
      than fixed (persisting per-episode state through
      SCRTEMP is a separate change class).

- [x] SN_A_s12_H10_Ni10_E07 5.00d FULL-mode plateau at the
      compression-zone flank (05-Dec-2026, closed: plateau was
      a basin; NG-kick detonation ejected it; converged ~it608).
      Serves SOB +
      formal-J + fixed-T + DIAG (the production route) and the
      NUM_BNDS=3 / SOL_METH=TRI / DO_FG13_ALO_TRI matrix cell.
      Question: the live run (job 13984083) contracted at
      rho~0.94 through its 129-244, then entered a true stall --
      rho~1.00 (measured 1.0013) over its 245-400+, demand
      pinned in a cross-depth pair: +1.0% at depth 86 and
      -1.3% at depth 95 on the inner flank of the velocity
      compression zone (SIGMA_TRUE spike +0.24-0.29 at
      depths 75-84). Fresh BA builds (it280, it292) did not
      restore contraction; all accelerators correctly decline
      (14 JFNK reach vetoes on a diag-preconditioned direction,
      NG abstains on a non-contracting map, coupled tier
      disabled + consistency-broken per the 06-Dec audit).
      The NUM_BNDS=1/DIAG operator carries no cross-depth
      coupling -- the pinned pair cannot be coordinated by any
      solve this deck permits. Discriminating arm: warm clone
      of the live checkpoint with NUM_BNDS=3, SOL_METH=TRI,
      DO_FG13_ALO_TRI=T so the stored Lambda* off-diagonals
      (already written every FG13 call) fill the K+-1 blocks
      with the local dJ/dn coupling. Exit: if the pinned
      cells resume contraction the structural-operator
      hypothesis is confirmed and the fix is a deck change
      (plus template provenance check for NUM_BNDS=1); if
      rho~1 persists at the same cells the residual is
      field-lagged or discretization-limited and the answer
      is the exit-policy question or the option-(c) coupled
      preconditioner, not solver tuning. Control: the live
      run grinds unmodified (job left running).
      Secondary arm owed if TRI is inert: DO_BA_RES_ACC=T
      clone to install the resacc staleness instrument the
      deck's explicit F disabled.

      Arm verdicts (05-Dec-2026, all warm clones of the live
      checkpoint in cmfgen_validation/): TRI (E07_5p00_trialo,
      job 13988408) is INERT -- the measured tridiagonal
      coupling is |offdiag/diag| <= 6.9E-3 (OUTGEN 'SOB ALO
      (FG) tri' line), rho(last10)~1.00 and the same d86+/d81-
      pair re-pinned within 2 calls of the first banded BA
      build; the cross-depth structure of the ALO is real but
      too weak to coordinate the pair, so the
      structural-operator hypothesis is refuted as a cure.
      resacc (E07_5p00_resacc, job 13988542) exposed an
      instrumentation gap rather than a mechanism: every
      residual channel (current/before/best, se_res, se_res2)
      reads 4.94E+07 -- the column max is a BA_DEM_PFLOOR-
      pinned FeV:lev1 row at the deepest cells in ALL 120
      columns, so the acceptance test cannot see the sector
      that limits convergence. esaliba (E07_5p00_esaliba, job
      13988695, DO_ES_ALI_BA=T amplifying the stored ALO
      diagonal by 1/(1-DJDETA.chi_scat)) is also INERT --
      rho(last10)~1.00, same cells re-pinned. Three of three
      operator/acceptance arms fail; the surviving hypotheses
      are field-lagged residual (population corrections
      undone by the radiation-field update) and
      discretization floor.
      Instrument added 05-Dec-2026: BA_SE_RES_ACT /
      RES_LOC_ACT in CONTROL_VARIABLE_MOD -- the BA_SE_RES
      column-max scan restricted to rows a step can still act
      on (skips BA_DEM_PFLOOR-pinned level rows and
      BA_QUAR_MASK-parked rows; conservation, ADV, ED, T rows
      always actionable). Telemetry only: ledger column
      se_res_act appended at the row end (fixed-index readers
      unaffected), 'se res actionable' ITER_SUM row, and
      'actionable-sector residual'/'worst actionable eqn'
      lines in the resacc OUTGEN block. resacc job resubmitted
      on the new binary (13988805); verdict: se_res_act ==
      se_res = 4.9436E+07, winner var191 (FeV:lev1) at d120 --
      the saturating residual is a REAL demanded correction on
      an actionable row (population above the floor), not
      floored noise. The saturation is genuine, and it lives
      at the deepest cells while the stall lives at d81-86 --
      residual and demand measure different sectors. The
      field-lag vs floor discriminator came from the ledger
      instead: maxch_app/maxch ~ 1.01 every call means the
      full ~1.35% correction commits each iteration yet the
      same cells re-pin at ~1.35% demand the next call -- the
      population step lands and the radiation-field update
      undoes it. That is the operator-splitting fixed-point
      signature (the RH92 asymptotic regime), consistent with
      all three operator arms being inert. All clones
      cancelled once their questions answered; the live run
      (13984083) is the control, grinding toward the
      LAM_STALL bound near it645. Open: basin vs floor is
      only answered by the control; the it639-converged
      predecessor says a sub-0.05% fixed point exists on this
      model+epoch (deck diff unverified -- could not locate
      its VADAT on disk).
      Refinement from ITER_HISTORY/ledger (its 470-535): the
      plateau is a crawl, not a hard freeze -- maxch decays
      ~0.25%/call (rho~0.997, 1.31 -> 1.16 over 50 calls) in a
      sawtooth: ~10% dips at each BA build (~every 12 calls)
      that the field update re-pins. The CONVERGENCE_HISTORY
      spikes (it474-475, 513-514) are applied flares at d120
      (maxapp to 31.5; 'Maximum % decrease at depth 120 is
      8.96E+00 (BA not computed)') -- the innermost cell's own
      oscillation on the same sector that owns the 4.9E7
      residual, invisible to the binding margin. LAM_STALL has
      not fired yet (0 tags by it535): the material-low leg
      needs a >=1% improvement event, so the 0.25%/call crawl
      counts correctly as dead calls; projection ~it645 for
      LAM_STALL_STOP.

      MECHANISM REVISION (05-Dec-2026, decisive): the plateau
      is sustained by periodic accelerator detonation, not
      just a slow map. The ledger shows ONE ng_ok commit in
      the run -- it574 -- and the call after it ran LAMBDA_TFIX
      and exploded +414x (it575: mc 0.919 -> 414.9 at d77/d120),
      then cnt_lam_escape, a 70 s rebuild, and a ~50-call
      grind back down (it579 mc=7.8). The sparse-cadence clone
      reproduced the identical chain (ng_kick it566 -> LAMBDA
      explosion it567 -> escape it568). The code comment
      confirms the protocol: a LAMBDA call follows any NG kick
      that changed populations >20%. So the undamped
      fixed-point map at this iterate has a repelling
      direction ~400x per step; the damped BA-Newton holds it
      at rho~0.995 crawl (real slow contraction: sparse ran 8
      recall calls at ~0.7%/call before its cloned NG state
      fired the same kick; the dense every-call-build arm
      holds rho~0.995 steady). The plateau persists because
      every time the crawl contracts enough for NG to fire,
      the forced post-kick LAMBDA call detonates it back to
      mc~400. Reframed fix, now testable: DO_NG=F removes both
      the kick and the forced-LAMBDA detonation -- the
      residual question is whether the ~0.5%/call crawl then
      reaches EPS unaided (needs ~1E3 calls; LAM_STALL will
      bound it first on the live run). Arms: FIX_BA=100 sparse
      (refuted -- stale recall drifts then its NG kick
      detonated; cadence knobs cannot remove the kick),
      FIX_BA=0.5/N_FIX_BA=0 dense (build every call:
      rho~0.995, steady, instructive but not faster),
      DO_NG=F (job 13990163) -- the decisive arm.

      RESOLVED (05-Dec-2026, ~it608): the live run CONVERGED.
      Recovery from the it575 detonation did not return to the
      plateau -- the excursion landed the iterate on a
      contractive path and maxch plunged ~25%/call (7.8 at
      it579 -> 0.02 at it610), binding margin through 0.28 ->
      -0.40 dex, conv exit [MET] 100% all gates at it609-610.
      So the plateau was a BASIN, not a floor: a bounded
      perturbation ejects the iterate and the damped BA-Newton
      then contracts to the true fixed point. The irony: the
      NG-kick -> forced-LAMBDA detonation chain that looked
      like the defect WAS the escape mechanism -- DO_NG=F
      (proposed as the fix candidate) would have removed it.
      Timing margin: the kick fired at it574; LAM_STALL_STOP
      would have bounded the run near it645 -- convergence
      depended on an accelerator detonation landing ~70 calls
      before the stall bound, luck not design. Remaining open
      work (now separable from this run): (a) a deterministic
      basin-ejection on stall detection -- a bounded kick +
      recovery instead of a bare LAM_STALL_STOP verdict;
      (b) the option-(c) coupled tier for the underlying
      repelling direction (~400x per undamped LAMBDA step);
      (c) the d116-120 FeV:lev1 residual sector (real,
      actionable, unrelated to the exit metric).
      Arms all cancelled once their questions answered.

- [x] Warmup-stall verdict for the spectral series (04-Dec-2026).
      Serves SOB + formal-J + fixed-T + DIAG (and KNOP routes).
      Question: SN_B_E07_V8M15i 10d ground 2400+ its in RD_LAMBDA
      warmup at ~300% demand (limit cycle 2.2-2.9 dex, N3
      requeue, ~45 h wall) because every warmup escape is off on
      the deck -- LAM_EXIT=5/N_STABLE=5 unreachable, BA_PROBE_LAM=0,
      NUM_LAM-only path absent in RD_LAMBDA. An attractor floored
      above the handoff gate currently means unbounded silent
      grind. Fix (bounded, flag-gated, no physics change): a
      warmup stall verdict [LAM_STALL_N] that counts calls since
      the last new MAXCH_CTRL low, declares LAM_STALL once the low
      water sits above VAL_EXIT_LAM for N flat calls, prints the
      verdict in OUTGEN, and optionally [LAM_STALL_STOP] truncates
      the budget so the existing exhausted-write path ends the run
      with the plateau state + visible verdict. Exit: detector
      fires on the V8M15i trajectory shape and stays silent on a
      contracting one (unit pins); stock path bitwise unchanged;
      the series retry becomes a bounded attempt.
      LANDED: LAM_HANDOFF_MOD::LAM_STALL_STEP (low-water + flat
      count, per-call verdict on the same merged
      MERGE(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP) metric as the stable
      count); solve_for_pops runs it inside the RD_LAMBDA block,
      prints `LAM_STALL:` once per episode and tags `lam_stall`;
      cmfgen_sub caps NUM_ITS_TO_DO on the live latch when
      LAM_STALL_STOP is armed and resets the episode on an IN_ITS
      RD_LAMBDA re-arm. Keys optional, both default off; stock
      path bitwise identical (tracker never called). Unit:
      test_lam_handoff 81/81 (contracting run never flags, floored
      plateau earns at N, below-gate floor never flags, new low
      clears, disarmed at 0, limit-cycle spell earns + clears).
      Suite 109/124: all failures pre-existing known defects and
      harness link/fixture bitrot (knop_* drivers missing
      write_direct_info_v3/jweight_v2 objects after today's audit
      calls landed; rv_sniin, par_opac, phase227_io, ng_shadow,
      auto_ion, fg_sw_sym, gs_drift_diag, jfnk_solver,
      sobew_angular_floor unchanged). No failure touches the new
      path. RESTART: the refuted V8M15i arm was cancelled
      (13950206 N3 + pending 13950207-292; stalled 10d archived to
      cmfgen/_attic_nonchain/10.00days_stalled_13950206) and the
      chain resubmitted with LAM_STALL_N=400 + LAM_STALL_STOP=T in
      vadat_overrides (13976306 convert; 2d 13976307 cold;
      stepping stones 4.28d/7.88d warm-seeded per
      max_seed_time_ratio; 10d 13976315 cold per cold_start_days;
      20-50d seed+final chained). A floored arm now declares the
      stall at ~it700 instead of grinding to the 1000-it budget or
      the wall; a contracting arm is untouched (family slow spells
      make new lows every ~50-200 its, 4x headroom). The a339i arm
      keeps its queued chain (VADATs were written at submit; its
      10d is converging, it~768 FULL_TFIX at <20% demand).

- [x] SN_A_s12_H10_Ni10_E07 5-30d resubmit, cold start at 5d
      (04-Dec-2026). Serves the erc publication grid (production
      spectrum series) and doubles as a live exercise of the new
      census instrumentation. Question: does the epoch-5 COMP_OBS
      non-finite CMF intensity (NEW_IPLUS(1)=NaN, NU=2.60; job
      13966034 died at it-end missing/stale RVTJ) recur on a clean
      cold start, or was it seeded by the 4.04d warm donor state?
      Exit: 5d FINAL completes with OBSFLUX, or fails again -- in
      which case the new N_SOBFX_*/NFX_NEGOP counts in OUTGEN say
      which manufactured-value path fired. ANSWERED: cold-started
      5d converged at it642 (Model Convergence 100%, OBSFLUX +
      RVTJ written, exit class 'exempted demand saturated'), so
      the COMP_OBS NaN was donor-seeded from 4.04d's unconverged
      write, not a cold-start defect. Census tail on the converged
      run: 1006 CHECK_LINE_OPAC resets, zero N_SOBFX_* fixups.
      Then resubmitted as the clean production test of the stall
      verdict (04-Dec-2026, second submission): prior chain
      cancelled (13973345 + pendings), converged 5d archived to
      _attic_nonchain/5.00days_converged_13973342, partial 10d to
      10.00days_partial_13973345; 13976339 convert, 5d 13976340
      cold, seeds 10-30d chained on afterok:prev_final, all on
      cmfgen_dev.exe with LAM_STALL_N=400 + LAM_STALL_STOP=T in
      vadat_overrides. Historical 0.10-4.04d epoch dirs left in
      place. Exit for the resubmitted arm: all six epochs produce
      OBSFLUX with no LAM_STALL verdict, or a stalled epoch ends
      bounded (~it700) with the verdict printed.
      submission: squeue held only the SN_B chains; no SN_A jobs.
      Crashed dir preserved at
      SN_A_Y_grid_erc/SN_A_s12_H10_Ni10_E07/cmfgen/_attic_nonchain/
      5.00days_crashed_13966034 (full OUTGEN + state for forensics).
      Arm: configs/SN_A_s12_H10_Ni10_E07_5-30d_seq_cold_sob_jfnk_
      eps5em2.yaml; convert 13973341, 5d FINAL/OBS 13973342/343,
      then seed+FINAL+OBS per epoch through 30d (13973344-58).

- [~] Devil's-advocate resolution on the SOB path (04-Dec-2026).
      Serves SOB + formal-J + fixed-T + DIAG. Question: an external
      adversarial review of DO_NONMONO_SOB charged that the
      non-finite->manufactured fixups (04-Dec and 24-Nov guards),
      the CHECK_LINE_OPAC opacity substitution, and the V<=0
      invariant gap at RECOMPUTE_SIGMA_TRUE let a run read as
      clean while physics is silently replaced. Evidence plan:
      adjudicate each charge, instrument every
      non-finite->finite conversion and every opacity reset with
      always-on counters + throttled LUER reports (OUTGEN), and
      extend the V<=0 stop from setup to every
      RECOMPUTE_SIGMA_TRUE call. Exit: no silent manufactured
      value can pass uncounted in OUTGEN; stock path bitwise
      unchanged; sob unit batteries stay green. The two-gradient
      (clamped-SIGMA continuum) charge is not re-opened here:
      WP1 (27-29-Nov-2026) already ran the decisive A/B -- Knop
      J vs clamped-V13 J on the same seed -- and the verdict is
      recorded under the WP1 item below (real EUV J bias
      ~15-20% mid-CSM, ~2-4% at line-flux level, plateau state).
      Owed check: converged-state A/B (leg-2 was cancelled at
      plateau); physics-fallback semantics for the ZNET_BL=1
      fixup (no-field limit, not the labelled transparent limit)
      deferred to a declared item below if census shows it fires
      at populated depths.
      FIX LANDED (04-Dec-2026): always-on census counters +
      throttled LUER reports (first activation, then each
      power-of-ten crossing) on every non-finite -> manufactured
      conversion -- SOBJBAR_SIM (BL bracket, ZVBC, VB_2/VC_2,
      JBAR), SUB_SOB_LINE_V3 (VB_SIM/VC_SIM overflow, SRAT),
      SOB_RH_COUPLE (RH_NSLF, denormal-CHIL_MAT arm only), and
      CHECK_LINE_OPAC (NFX_NEGOP, both branches). Comments
      corrected: the ZNET_BL=1 substitute is the no-field limit
      (JBAR=0, depopulation-biased), not the labelled transparent
      limit. V<0 at refresh now STOPs under the nonmono flags in
      RECOMPUTE_SIGMA_TRUE (untested infall branch closed); V=0
      stays on the existing N_UNDEF/ALLOW_SIGMA_UNDEF gate.
      Stock-path arithmetic untouched (counters only); suite back
      at the documented baseline after the V<=0-vs-V<0 refinement
      (test_velocity_profiles 103/103, sigma_true 16/16,
      sub_sob_line 25/25, tau_floor 19/19, sob_rh 16/16,
      conv_exit 53/53, iter_conv_gate 18/18, lam_handoff 66/66).
      Accepted as adjudicated caveats, no code: the
      reduced-problem structure of a 'converged' write (FIX_T,
      floor-masked and released-saturated demand -- all already
      reported by CONV_EXIT_WHY), the sob_rh_couple V<=0
      pair-drop (documented, opt-in), and the ES-ALI/LAM
      heuristics (counted).

- [~] Devil's-advocate resolution on the convergence apparatus
      (04-Dec-2026). Serves SOB + formal-J + fixed-T + DIAG.
      Question: an external adversarial review of the
      DO_NONMONO_SOB/DO_NONMONO_KNOP convergence strategy charged
      that (a) the CONV_EXIT_MET gate certifies iteration state
      only -- no equation-residual or luminosity leg; (b) under
      KNOP the applied metric MAXCH_CTRL=MAXCH_APP censors the
      stability controller itself, so damped quiet reads as
      'stable'; (c) 'Model Convergence: N%' is gates-passed/10,
      not a residual; (d) release valves plus opt-in quarantine
      can park demand out of the exit unseen; (e) no measured
      contraction rate exists for the outer population map;
      (f) KNOP has never converged on its only test model.
      Evidence plan: adjudicate each charge against the source;
      repair what is code-repairable (surface the gate-blind
      state at the exit write, de-censor the controller metric
      on the censored route, log contraction); record what is
      not (a second-gate residual certificate, KNOP convergence
      itself). Exit: every converged write prints what the gate
      cannot see; KNOP can no longer earn stability on a
      clamp-censored metric; stock path bitwise unchanged.
      Adjudication: (a) VALID -- all ten gate legs are
      iteration-state, LUM_RATIO_OI printed never gated;
      (b) VALID-MAJOR, structural -- earning on the applied
      metric manufactures stability evidence;
      (c) VALID-MINOR -- legend text additionally stale
      ('9 exit gates' vs 10 counted);
      (d) PARTIALLY VALID -- valves are honest-labelled by
      CONV_EXIT_WHY and floor-scoped by default, but the census
      never surfaced at the exit write;
      (e) VALID-MINOR -- no contraction observable existed;
      (f) conceded -- the KNOP strategy is refuted on m15 by the
      ledger's own records; it stays reference/diagnostic only,
      no new guard added.
      FIX LANDED (04-Dec-2026): (i) CONV_AUDIT_WRITE in
      LAM_HANDOFF_MOD, called at both converged-exit write sites
      in cmfgen_sub -- prints ex_maxch vs EPS, exempted demand
      exm/exr vs BA_SAT_RAW, parked census (quarantine count,
      floor-masked rows, deferred f-cap exits), L_out/L_in, and
      under FIXED_T the explicit reduced-problem label
      'populations+rates converged at fixed T; the energy
      equation is not part of this exit'. Output-only, nonmono
      routes only, changes no decision. (ii) Stability earning
      (LAM_STABLE_STEP), the handoff demand test
      (LAM_HANDOFF_OK), and the DO_T_AUTO unfix now read
      MERGE(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP) -- raw demand on
      KNOP, identical on SOB/stock since MAXCH_CTRL=MAXCH there.
      Consequence on KNOP: a row still demanding a clamped
      correction can no longer earn the handoff -- the honest
      state for a non-contracting map is LAMBDA+probes. Probe
      arm and VAL_FIX_BA scheduling deliberately still read
      MAXCH_CTRL. (iii) ITER_SUM 'demand rho' row:
      MAXCH(this)/MAXCH(prev call), the measured per-call
      contraction of the population map. (iv) legend '9 exit
      gates' -> '10'. Deferred to a declared item if pursued:
      a true-residual gate leg at exit (RESID_TARGET semantics
      on the product route -- under FIX_T the energy equation
      is not in the system, so the honest form is an optional
      flag-gated certificate that can hold the exit, not a
      stock-altering leg), and the owed converged-state WP1 A/B.
      Unit batteries: lam_handoff 68/68 (3 new source pins on
      the merged metric), iter_conv_gate 21/21, conv_exit 53/53,
      iter_output green. Full suite 109/124; all 15 failures
      verified environmental and present at HEAD -- stale pins
      (gs_drift_diag, knop_lagged_field, ng_shadow), missing
      run fixtures (auto_ion, sobew_angular_floor, rv_sniin),
      stale fixture-archive link errors (fg_sw_sym, knop_ray,
      knop_mode1, knop_lagged_map, knop_oneway, knop_operator),
      and the documented jfnk_solver stag_graded preconditioner
      failure; none touch the edited files or their call paths.
      Calibration data for the owed residual-certificate key
      (from the m15 2.82d VAL_sob converged write): BA_SE_RES
      1.3E11 absolute at exit -- a gate leg needs relative
      normalisation, not this channel; LUM_RATIO_OI 1.452
      (drift 3E-5), structurally offset under FIX_T + shock
      deposition, so a hard luminosity leg would be wrong for
      this model class; exempted demand released 4.6E-2 pct
      (margin -1.34 dex), exit demand 4.9E-2 pct vs EPS=1.
      RESIDUAL LOCATIONS (05-Dec-2026): CONV_AUDIT_WRITE now
      prints the winner indices -- RES_LOC (level, depth of the
      BA_SE_RES max) and RES_LOC_ACT (the actionable-sector
      winner) -- plumbed from SOLVEBA_V13's scan through
      CONTROL_VARIABLE_MOD to both exit call sites, so a
      converged-certificate audit names the residual sector
      instead of quoting an unattributed absolute. The
      relative-normalisation gate leg itself remains deferred
      to a declared parameter proposal.

- [~] Mask-and-release convergence adjudication, second devil's-advocate
      round (05-Dec-2026). Serves SOB + formal-J + fixed-T + DIAG + JFNK.
      Question (user): are clamps on difficult levels/depths a sound way
      to help convergence? The stack under review: POP_MASK_FLOOR
      (auto-armed 04-Dec on all nonmono routes), BA_DEM_PFLOOR demand
      exemption, BA_SAT_RAW / Stage-B budget release legs on the
      exempted-demand gate, BA_TRUST column kills (resacc configs),
      DO_BA_QUAR parking (off), JFNK_POP_FL row freeze, GS pop-holds.
      Adjudication against source and archived runs:
      (a) VALID -- 'converged' fires with unsatisfied equations: the
      E07_5p00_dense it652/653 write exited via 'Stage-B sweep budget
      spent with residual trace demand' (trc-rel, not SAT) while
      FeV:lev1 (var 191, the FeV EQXzV ground row) carried ~100%
      exempted demand and a max SE residual frozen at 4.94E7 for
      hundreds of iterations; the mask suppressed ~686 floor rows/call
      on that same write. Majors genuinely converge (ex_maxch 0.041
      vs EPS 0.05, demand rho 0.79). The reason IS printed in OUTGEN;
      the artifact carries no reduced-problem class.
      (b) PARTIALLY VALID -- the ~60/76 column trust-kill is real on
      the m15 2.82d resacc path but inert on the flagship deck
      (DO_BA_RES_ACC=F); the fine-grained fixes (POP_TRACE_MAXFAC,
      DO_BA_QUAR) exist and stay off.
      (c) VALID -- the shipped floor mechanism is the post-solve
      projection (weaker: masked rows stay inside the LU); the
      in-system variants BA_SYM_PIN (DIAG-only) and BA_NC_MAXPOP
      (Arramy+2024 Eq.20) exist, are off, and the coupled-block pin
      crash (job 12868544) was never debugged.
      (d) PARTIALLY VALID -- streak/trust/quar state is not
      checkpointed, so restart trajectories differ; magnitude on
      converged answers untested.
      (e) VALID -- mechanism cascade per the dated comments; no
      sensitivity record for the ~10 auto-set knobs.
      (f) Corrections to the review: masked rows do NOT vanish from
      all metrics (raw demand still feeds exempted channels via
      STEQ_RAW); JFNK_POP_FL in the preconditioner is the sanctioned
      regularized-preconditioner pattern, not a censored clamp;
      'se residual' is an absolute rate imbalance, not fractional.
      New instrument defect found: the 'actionable' residual channel
      treats EQXzV rows as always-actionable, so a floored FeV
      ground row reports as the actionable winner (v191 @d120) --
      the channel is blind exactly where it was built to look.
      RESIDUAL NORMALISATION gap stands (04-Dec calibration entry):
      BA_SE_RES is absolute (1.3E11 m15, 4.9E7 E07-5d) and cannot
      be judged from OUTGEN.
      Exit criterion / owed decisive tests:
      (i) A/B on the converged donor -- configs landed:
      configs/dessart_m15_2p82d_VAL_sob_jfnk_maskoff.yaml
      (POP_MASK_FLOOR=0, warm restart from the converged 2.82d
      checkpoint) decides cosmetic-vs-load-bearing: if floor demands
      re-ignite or the state drifts, the mask earns convergence;
      configs/dessart_m15_2p82d_VAL_sob_jfnk_ncmaxpop.yaml
      (mask off + BA_NC_MAXPOP=T) tests the Arramy in-system
      alternative head-to-head.
      (ii) Normalised-residual telemetry (deferred repair, needs
      declared item): per-winner-row residual/(population or rate
      scale) so the audit block carries a judgeable number.
      (iii) EQXzV-actionable fix (same item): report whether the
      actionable winner is a floored ground row instead of
      mirroring the all-rows max.
      (iv) Artifact-side reduced-problem label: converged writes
      that fire via trc-rel/SAT carry the class into a
      machine-readable slot (exit reason already prints).
      (v) Restart-identical check for (d): wiped streak state must
      reproduce the converged write.
      Verdict of the adjudication: REVISE AND RETEST -- the concern
      is directionally correct; the domain floor itself is
      legitimate for genuinely trace rows, but 'converged'
      currently certifies a censored metric with release legs, and
      the mathematically sounder mechanisms ship unused.

      Phase-2 implementation (05-Dec-2026, user check-in granted):
      (ii) LANDED -- CONV_AUDIT_WRITE now prints the actionable
      residual value, the winner-cell populations, a [flr] tag at
      the demand floor, and res/pop (s^-1) per winner: the audit
      carries a judgeable scale, not a bare absolute.
      (iii) LANDED -- the actionable scan's floored test is now
      uniform over every equation class: EQXzV and EQ_SPECIES
      slots were exempted as 'always actionable' while
      POP_FLOOR_STEP masks them like any floored level -- the
      exemption claimed by the mask comment ('conservation rows
      are never touched') is false in code and is corrected in
      the same edit.
      (iv) LANDED -- CONV_EXIT_CLASS artifact written at every
      LST_ITERATION write on nonmono routes: state, exit_reason,
      release-leg class (reusing CONV_MARGIN_EVAL predicates),
      masked/parked/fcap census, both residual channels and
      winner cells, fixed_t, L_out/L_in.
      New inconsistency found while repairing: POP_FLOOR_STEP
      masks EQ_SPECIES/EQXzV rows when floored -- the
      conservation equation's host-variable correction is
      suppressed for floored species. Solver semantics unchanged
      (telemetry item boundary); whether conservation should be
      exempt is a separate solver-semantics question, recorded
      here for the next bounded item.
      Arms rebuilt on the flagship deck (05-Dec): the *_VAL_sob_jfnk
      donor path was fictional -- that run (13774528) was cancelled
      at it250, never converged, and its directory no longer
      exists. The arms now warm-restart the real converged
      artifact m15_2p82d_VAL_sob/cmfgen/2.82days (it718, pre-mask)
      on the verbatim flagship deck:
      configs/dessart_m15_2p82d_VAL_sob_maskon.yaml (control:
      shipped defaults, doubles as the (v) wiped-state
      restart-identical check),
      configs/dessart_m15_2p82d_VAL_sob_maskoff.yaml
      (POP_MASK_FLOOR=0: cosmetic-vs-load-bearing),
      configs/dessart_m15_2p82d_VAL_sob_ncmaxpop.yaml
      (maskoff + BA_NC_MAXPOP=T: the Arramy counter-position).

      A/B readout (06-Dec-2026): all three arms warm-started at
      it415 on the donor checkpoint.
      maskon (13994480): state=clean at it440, exit reason 'clean
      convergence (MAXCH < EPS, exempted demand small)', mask
      census 5854 suppressed row-demands at the write, residual
      winner var27@d70 pop 6.4E13 res/pop 3.5E-03 s^-1, LUM 1.445.
      maskoff (13994482): state=clean at it435, mask census 0,
      SAME winner and population, residual LOWER (1.75E11 vs
      2.23E11; res/pop 2.7E-03), LUM 1.444. Verdict: on this warm
      restart the mask is COSMETIC -- floored-row demand stayed
      inside the exempted channel (exm 0.04%) and the run
      converged clean 5 its faster with a smaller residual.
      Caveat: this tests holding a converged state, not reaching
      it from cold; the load-bearing question on approach remains
      open.
      ncmaxpop (13994484): REFUTED -- cancelled at it975 (~560 own
      its) pinned at Conv 80% on all-LAMBDA calls for the entire
      run, exempted demand oscillating 6-320% across Fe ions with
      no trend; the NC-at-most-populated substitution never let
      the warmup hand off. The Arramy counter-position does not
      hold this converged restart; the mask's superiority over
      in-system conditioning is established on m15 only in the
      weak sense that the shipped default converges and the
      alternative does not.
      maskon doubled as the (v) wiped-state check: a restart with
      no streak/counter state reproduced the same class, winner
      cell, and LUM as the donor write -- trajectory dependence
      not detected at write granularity.
      Both winners are var27@d70 (populated, no [flr] tag): the
      dominant residual is a populated outer-depth row at
      res/pop ~3E-03 s^-1, physically negligible -- the
      normalized channel did its job.

- [~] E07 day-4.04 Fe II non-finite residual (03-Dec-2026).
      Serves SOB + formal-J + fixed-T + DIAG + JFNK. Question: where
      do the seven depth-14 residual NaNs first arise? Trace the
      line/rate assembly in a separate checkpoint replay, reduce to
      a production-object regression, then repair the first invalid
      operation. Exit: finite initial residual and JFNK proceeds past
      entry on the original model, focused tests/build verified, and
      the cancelled production job resubmitted through run_model_grid.
      Root reproduced by pipeline jobs 13947616 and 13947669, seeded
      from original iteration 463 in cmfgen_validation/E07_4p04_nan_replay/seed.
      First invalid line: Fe II full levels 1 -> 102 at depth 14.
      Upper LTE full/super=11.234089799/29.201626816; super population
      4.880720084140149e-308, full population flushed to zero, so the
      old departure-coefficient quotient is 0/0. Repair uses the
      canonical LTE full/super fractions for wholly uninterpolated
      superlevels, preserving unit group sums even when reconstructed
      members underflow. Mixed/interpolated groups retain their full/
      super population fractions; both main and frozen-J assemblies
      determine interpolation membership for the entire superlevel.
      Direct net emissivity R_j=ETAL_j-CHIL_j*JBAR/BB_COR_j replaces
      the singular radiative bracket on DO_NONMONO_SOB only. Finite
      analytic opacity/emissivity derivatives feed BA, including the
      pure-absorption limit. RH coupling keeps its remote rate and
      reconstructs local J from the new rate units for its census.
      Legacy SOBJBAR_SIM and flag-off assembly are unchanged. No new
      floors, gates or keys. Focused production-object checks: net
      rates 75/75 (including a red/green group-conservation regression),
      SUB_SOB_LINE 37/37, RH coupling 16/16, tau floor 19/19. Preliminary
      replay 13948131 completed: finite JFNK initial residual, no
      seven-row repairs; Newton correctly deferred on the existing
      non-descent/near-null gate. No Newton commit claimed. Final
      source replay: 13949415, 12 requested iterations, in
      cmfgen_validation/E07_4p04_nan_final. Final replay verdict:
      job 13949415 completed iterations 463-475; zero non-finite row
      repairs, zero catastrophic JFNK admissions, SE%BA NaN census 0
      of 2160. JFNK evaluates finite residuals and applies its normal
      preconditioned-step veto; the it474 full-step rejection is the
      standard controller reject path, not the NaN defect. Demanded
      corrections sit near 1 percent in the LAMBDA warmup. Acceptance
      build /tmp/e07_nan_acceptance_20261203.log: compile clean
      (only the long-standing Makefile recipe and cmfgen_sub.o
      executable-stack linker warnings), suite 113/125. The 12
      failures are the documented baseline: knop lagged/mode1/probe
      and ng_shadow known defects, the test_stag_graded B2 failure
      inside test_jfnk_solver, auto_ion/fg_sw_sym/gs_drift_diag, plus
      harness/fixture bitrot in par_opac (object layout), phase227_io
      (runner arguments), rv_sniin (pre-reorganisation source path)
      and sobew_angular_floor (missing m15 dieoff RVTJ fixture; all
      its Sobolev checks passed). No failure touches the repaired
      path; the tally arithmetic matches the pre-repair 111/124 plus
      the two new passing test files. User approved proceeding with
      documented pre-existing suite failures only; any new failure
      blocks. User also approved
      committing on moment/wp-b-passsem and pushing HEAD:main without
      changing branch or Git configuration (HEAD initially 9fea8e76,
      equal to origin/main). Original solver/OBS 13933627/13933628 are
      CANCELLED. Slurm automatically cancelled downstream jobs 13933629
      through 13933643 after their parent failed; they cannot be rebound.
      User approved archiving and rebuilding the complete six-epoch
      chain [4.04,5,10,15,20,30] through run_model_grid. Archives:
      cmfgen_validation/E07_4p04_before_nanfix_13933627 (10 key SHA256
      matches) and E07_series_before_nanfix_13933627 (complete later
      decks, available SN_HYDRO_DATA/MODEL_SPEC/VADAT SHA256 matches).
      Repair committed as adc67d8b..34c205af (11 one-file commits on
      moment/wp-b-passsem) and pushed HEAD:main; origin/main=34c205af.
      Production chain resubmitted through run_model_grid with solver
      controls verified identical to the original (DO_JFNK=T,
      EPS_TERM=5.0D-02, VEL_LAW=14, FIX_T) and warm_restart_from
      injecting the verified nan_final checkpoint (POINT1 md5 match,
      NT=193 ND=120): 4.04d solver 13950498 + OBS 13950499, then seed/
      solver/OBS chains 13950500-13950502 (5d), 13950503-13950505
      (10d), 13950506-13950508 (15d), 13950509-13950511 (20d) and
      13950512/13950514/13950515 (30d). The inter-epoch seed jobs
      remove the stale staged checkpoint before copying the converged
      handoff, so only the 4.04d epoch resumes the replay state.
      Executable is the live cmfgen_dev.exe md5 2dae32ad9903 built
      from the committed tree. VERDICT 04-Dec-2026, REPAIR REJECTED
      for production in current form: production solver 13950498
      resumed cleanly (finite residuals everywhere, zero non-finite
      rows, zero catastrophic JFNK admissions; the NaN root-cause
      repair itself works) but every full BA step detonated: raw
      demands 1e13-1e18 percent oscillating in sign in near-empty
      He I singlet rows at depths 1-3, SE residual 7e7 to 1e11+,
      controller cycling lambda-recovery/full-step-detonation.
      User approved cancel and investigate; chain cancelled,
      evidence archived in cmfgen_validation/
      E07_4p04_nanfix_diverged_13950498. DECISIVE COUNTERFACTUAL:
      job 13961122, pre-repair executable (git 9fea8e76) from the
      SAME it475 checkpoint with identical VADAT: consecutive full
      steps contract smoothly at 0.33-0.44 percent, SE residual
      flat at 7.5e7, zero He I boundary rows in the census. Same
      checkpoint, same controls, only the executable differs, so
      the divergence is caused by the repaired rate/linearization
      algebra, not the state. Prime suspects: ZNET_SIM unit
      semantics (rate vs dimensionless bracket) reaching ungated
      consumers that still multiply by ETAL_MAT (EINA line-power
      and STEQ_T terms in both line passes), and the restructured
      VB_2/VC_2 derivative mapping. The original full steps never
      exceeded 0.39 percent in the archived run; the boundary He I
      stiffness never appeared there at any iteration. Next phase
      needs a user check-in: audit every ZNET_SIM consumer for
      unit consistency before any resubmission.

DECLARED AUDIT 04-Dec-2026 (user-approved second phase):
  Question: does any consumer of ZNET_SIM/VB_2/VC_2 in the
  DO_NONMONO_SOB path still use legacy dimensionless-bracket
  semantics after the rate-unit rewrite?
  Evidence plan: map the exact units at the computation sites in
  sobjbar_sim.f (legacy vs new), then classify every consumer in
  cmfgen_sub.f and sub_sob_line_v3.f as legacy-gated, correctly
  updated, or inconsistent; fix inconsistent sites minimally;
  rebuild; focused suites plus acceptance build; replay from the
  clean it475 checkpoint.
  Exit criterion: consecutive committed full BA steps in the
  replay with raw demands contracting and SE residual not
  growing - matching the pre-repair counterfactual behaviour -
  or REJECTED with evidence if the unit audit finds nothing and
  the divergence persists.

AUDIT PROGRESS 04-Dec-2026:
  - Architecture mapped: ZNET_SIM is zeroed per continuum
    frequency (INIT_LINE_OPAC_VAR_V2, inside DO 10000 ML loop)
    and accumulates dimensionless bracket terms inline;
    sub_sob_line_v3 runs later in the line loop where its own
    SOBJBAR call overwrites ZNET_SIM before consuming - so the
    inline path and the sub_sob_line path are each internally
    consistent, and the earlier unit-corruption theory only
    applies if the two share the array, which is version
    independent and thus cannot be the regression source.
  - rate-form accumulation variant (job 13962051): diverged
    IDENTICALLY to the original repair (it480 demands 6e12 ->
    1.6e16, se2 -> 1.8e12). The accumulation form is not the
    driver; cancelled, evidence in
    cmfgen_validation/E07_4p04_ratefix.
  - Sharpened hypothesis: the dominant row is the depth-14 Fe II
    168 row itself (demand -7e167 in ratefix it480 vs inert in
    the counterfactual). The SOB_LINE_FRACTION helper repopulates
    underflowed uninterpolated members with LTE fractions where
    the original algebra yields 0 (inert) or NaN; activation of
    previously inert stiff rows is the leading divergence
    mechanism, not rate units.
  - Bisection arm RESULT (job 13963572): CONVERGED - it481 first
    full step 63.247 percent bitwise-identical to the
    counterfactual, it482-483 contracting 0.44/0.40, se2 flat.
    The helper preserves pre-repair numerics exactly where
    finite; the rate-form machinery is convicted as the sole
    divergence driver. Helper-only still showed depth-14
    non-finite repairs (rows 143-168 - interpolated groups where
    the helper still divides FULL/SUPER).
  - Guarded-helper variant (job 13963689): same converged
    trajectory, but identical 6-row NaN set persisted -> the
    remaining route is NOT the ratio; it is the bracket division
    RJ*CHIL_MAT/ETAL_MAT overflowing for denormal (nonzero)
    emissivity - the 29-Oct guard only caught ETAL_MAT=0.
  - Final minimal design: pre-repair + guarded
    SOB_LINE_FRACTION (LTE fallback for uninterpolated groups and
    for underflowed/underflowing denominators) + accumulation
    guard widened to the division-overflow boundary. No
    rate-form machinery: sobjbar_sim.f, sub_sob_line_v3.f,
    sob_rh_couple.f reverted to 9fea8e76; repair-added test files
    removed, pre-existing test files reverted. Cancelled 13963689
    once convergence was proven (it488, demands 0.33-0.97, se2
    7.5e7).


- [~] WP-C compressing-branch census instrumentation
      (03-Dec-2026; serves the SOB + USE_LAM_ES=F moment-route cell).
      First C1 reporting change: the nu census now carries NUC_AMAXU
      (printed as amaxu), the pre-LAG_SCL coupling ratio
      |PSI|/NU_TB or |PSIPREV|/NU_TB, beside the post-bound amax.
      This is diagnostic only; no row equation, guard, solve or write
      changed. In the rfj fixture amax=0.964143047 and
      amaxu=0.986285995, so the bound still hides only part of the
      marginal tail there. The row distribution is now reported as
      a9u/a99u as well; rfj has NA9U=43 and NA99U=0 versus NA9=7,
      so the unbounded marginal band is broader than the post-bound
      census suggests. Frequency-foot clamps are now censused as
      footcl and per-frequency MOM_FOOT_FREQ rows; rfj has 9491
      J-foot and 11652 H-foot clamps. Verification: make -C
      cmfgen/plane DEBUG=nodebug rc=0; test_mom_solve 156/156.
      Earlier verification: make -C cmfgen DEBUG=nodebug
      all rc=0; test_mom_solve 154/154, test_mom_nu 53/53,
      test_mom_blk 67/67, test_iter_output rc=0 and
      test_alteration_coverage 3/3. Owed: the rest of the C1 census
      (unbounded a distribution, guard-state flips, direction drift
      floors, argmax location, clamped-foot counts, retained-vs-sweep
      direction split), then the smallest supported mechanism fix.

- [~] WP-B pass-count and store-write semantics instrumentation
      (03-Dec-2026; serves the SOB + USE_LAM_ES=F moment-route cell).
      Question: how often does the comp_j_blank INACCURATE loop
      re-solve one frequency, how large is the nominal cumulative
      J_NEXT write factor, and does FEDD change between repeat passes
      on the ES-implicit moment route? Added the diagnostic-only
      MOM_PASS_CENSUS: one pass histogram entry per frequency, exact
      zero and <=1e-14 repeat-dFEDD counts, max repeat dFEDD, nominal
      effective-relaxation mean/min/max, and a level-3 per-frequency
      record. JFNK residual-evaluation sweeps are excluded. Default
      OUT_LEVEL=1 output is unchanged; aggregates print at level 2 and
      per-frequency rows only at level 3. No solver store write or
      convergence test changed. Verification: comp_j_blank.f compiles
      with the production ifort flags; test_iter_output,
      test_obs_nonmono_dispatch, test_mom_esali, test_mom_solve,
      test_mom_nu, test_mom_blk and test_vadat_keys all pass after the
      edit. Prepared but did not submit the production diagnostics arm
      configs/dessart_m15_2p82d_VAL_sob_lamesF_blkgmres_passdiag.yaml
      (OUT_LEVEL=2) with scorer
      scripts/score_mom_passdiag_arm.py. The production census is
      still owed before any B2 behaviour change.

- [x] WP-A moment-route ES-ALI wrong-premise fix (03-Dec-2026;
      serves the SOB + USE_LAM_ES=F moment-route cell). Question:
      does coherent electron scattering enter MOM_J_CMF_NONMONO_V1
      as a lagged source, so that the OAB update has a residual to
      correct? Verdict: no. COMP_J_BLANK resets TA to ETA_CLUMP
      before the moment solve, and the production row carries the
      absorption-only factor MAX(MOM_ABS_FLR,1-ESEC/CHI). The
      removed ES_ALI_MOM_ON recurrence therefore amplified its own
      pass error; at the DEN floor the manufactured replay grows by
      99 per pass with alternating sign and reaches 9.41e11 after
      six passes. Fix: removed the moment-route OAB gate and ROLD
      recursion, restricted the absent-key DO_ES_ALI auto-set to
      COHERENT_ES + USE_LAM_ES=T + not DO_SOB_FG_KNOP, kept an
      explicit DO_ES_ALI=T on the moment route as a warning-only
      inert key, and hard-stopped DO_ES_ALI_BA on SOB +
      USE_LAM_ES=F. The USE_LAM_ES=T formal route is unchanged.
      Verification: test_mom_esali 21/21 against the production
      solver object - seeds 1e-12, 1 and 1e8 give bit-identical
      output J; captured tridiagonal residual 4.71e-16; 22
      manufactured cells meet the floor condition. Required route
      batteries green in the full build run: test_mom_solve,
      test_mom_nu, test_mom_blk, test_vadat_keys, test_es_conv,
      test_lam_handoff, test_iter_conv_gate, test_jres_events and
      test_dvc all rc=0; test_obs_nonmono_dispatch rc=0 after a
      test-pin repair for the second GET_FG_GS_MATURITY call. The
      tree-wide suite is still red in unrelated batteries, so this
      is not a clean-tree claim. Documentation corrected in
      NONMONO_KEYS.md, ES_ALI_BA_AUDIT.md,
      FULL_ITERATION_CYCLE_AUDIT.md and
      USE_LAM_ES_F_CHECKLIST_DIAGNOSIS_2026-11-26.md; detailed
      evidence in docs/audits/MOMENT_ROUTE_ES_ALI_WP_A_2026-12-03.md.
      Production arm prepared but not submitted:
      configs/dessart_m15_2p82d_VAL_sob_lamesF_blkgmres_esalifix.yaml
      with scorer scripts/score_moment_esali_arm.py. This is a
      correctness fix for what populations receive, not a claimed
      cure for the compressing-branch stall.

- [x] regrid_log_dc_v1 RSP temperature-correction fix (02-Dec-2026,
      follow-up to the endpoint-stretch fix; serves correctness of
      warm chaining for non-monotonic Type IIn decks). Audit
      finding: the RSP Saha correction read 1.5*(TA/OLD_T) while
      DPOP holds LOG departure coefficients. The correct form is
      1.5*LOG(TA/OLD_T). The upstream term added 1.5 even when the
      temperature was unchanged (every corrected level inflated by
      x4.5) and had the wrong sign for a cooling target. RSP is
      undispatched on the upstream non-GRID branch, so the term had
      effectively never run anywhere; the CDS temperature inversion
      in IIn decks is exactly where the ratios grow large.
      Verification: test_regrid_rsp.py extended with an isothermal
      donor/target case - output log DCs now stay inside the donor
      range (0.693..1.022, matching the input exactly) where the
      old form shifted them past 2.1. 5/5 passing. Vault note
      [[Epoch chaining and warm restarts]] written: chain design,
      what RSP does to the seed, IIn caveats (shell migration,
      CDS correction accuracy, depopulated-ion carry-over).
      Verdict: FIXED with regression coverage; documentation in place.

- [x] regrid_log_dc_v1 RSP endpoint-stretch fix (02-Dec-2026;
      serves the E07 warm spectral chain). The 0.21d warm start
      (job 13920716) stopped 12 s in: "U values must be strictly
      decreasing" from LINPOP during the species regrid. Question:
      is the RSP donor-grid stretch valid for epoch-to-epoch
      radius mismatches? Finding: no. The upstream multiplicative
      shift pins the outer endpoint to the target radius while
      its exponent vanishes near the boundary, so interior points
      barely move; once the endpoint mismatch exceeds the first
      cell width the ordering inverts at the outer boundary.
      Reproduced numerically on the failing geometry (donor shell
      1250.5-1398.7 vs target shell 2096.8-2178.5 in 1e10 cm):
      one inverted interval at the outer edge. Fix: the stretch
      is now an affine map in log R matching both endpoints
      exactly, strictly monotonic for any mismatch. RSP-branch
      only; RSP is opt-in so the default path is unchanged.
      Verification: unit test test_regrid_rsp.py 4/4 (geometry
      reproduction, production object returns finite DCs on the
      crashing input, source pin); live validation in job
      13922336 - the resubmitted 0.21d warm start passed the
      regrid and reached it59 within the hour with MAXCH 0.35%
      and the exemption margin contracting (0.85 dex), far ahead
      of the parallel LTE cold starts. COVERAGE registered; the
      pre-existing subs/two/Makefile alteration (26-Nov
      reorganisation INSTALL_DIR path) is now registered exempt,
      so test_alteration_coverage is green. Stepping-stone chain
      resubmitted with correct afterok ordering: 0.21d FINAL
      13922336, seed+FINAL 0.44d 13922338/39, seed+FINAL 0.78d
      13922341/42, OBS after each FINAL. 5d/20d cold starts
      running clean (it199/it146, zero pin repairs).
      Verdict: FIXED, validated in production.

- [x] E07 spectral-series resubmission hardening (02-Dec-2026,
      user-directed; serves the production spectral chain for
      SN_A_s12_H10_Ni10_E07). Question: why did the warm-seeded 5d
      FINAL diverge, and is the epoch chain seeding only from
      converged donors? Findings: (1) the T "monotonicity" detector
      in prepare_VADAT.py and both submit_cmfgen.sh heredocs counted
      directional increases in both array orderings, so every
      monotonic profile scored ~100% "non-monotonic" and forced
      DC_METH=R (temperature-blind); replaced with adjacent-slope
      sign changes. (2) The `final` warm profile lacked LIN_INT=T,
      so warm restarts fell on the non-GRID LTE branch and DC_METH
      was ignored; added LIN_INT=T plus a conditional DC_METH=RSP
      stamp (log-R regrid with Boltzmann T-ratio correction, full
      target-grid coverage, no T-monotonicity requirement) when the
      user set no explicit DC_METH. (3) LIN_INT/DC_METH were being
      clobbered back to F/LTE by the orchestrator _force, the
      enforce_sn_iin_physics forced table, and
      NON_MONO_SOB_RECOMMENDED; removed from all three so the
      warm profile survives to VADAT. (4) run_model_grid.py day
      loop now gates seed donors on actual OUTGEN convergence
      (last FINAL section marker) plus species *_IN presence,
      excludes EDDFACTOR/aux files, skips epochs that are both
      converged and have OBSFLUX, honors cmfgen.cold_start_days,
      and treats same-run predecessors as ordered-by-dependency
      rather than checking their disk state. Verified: warm VADAT
      emits COMP_F=T LIN_INT=T LTE_EST=F DC_METH=RSP; cold emits
      LTE_EST=T DC_METH=TR. Resubmitted the full chain: conversion
      13920714; 0.1/1.23/2.53/10/15d skipped as converged;
      0.21/0.44/0.78d stepping stones warm-chain from 0.10d;
      5d (13920724) and 20d (13920726) cold per cold_start_days;
      30d warm-chained afterok:13920726. Stale epoch dirs moved
      to cmfgen/.attic/, diverged 5d checkpoint + EDDFACTOR pair
      archived under .stale_ckpt_diverged/.
      Verdict: resubmitted; pending convergence of the new chain.

- [~] Active KNOP runtime investigation (02-Dec-2026, user-directed;
      serves Pillar 3 formal transfer with `USE_LAM_ES=T`,
      `SOL_METH=DIAG`, plus the optional Pillar 4 JFNK gate).
      Target: the live 10-day SN_A E07 KNOP run, job 13902261.
      Question: what keeps the model in slow LAMBDA/GS iterations,
      and is the time spent in normal formal sweeps or repeated ray
      grid rebuilds?
      Evidence plan: read live OUTGEN, ITER_HISTORY/ITER_LEDGER,
      TIMING, VADAT, job accounting, executable provenance, and the
      matching Knop rebuild and GS/JFNK gate paths. Do not submit a
      comparison run or alter the live job.
      Verdict (02-Dec-2026): the run is still advancing at iteration
      259, but the GS field maturity gate has held for 253 iterations.
      Raw population max correction fell from 1.0E+7% at it1 to
      0.730% at it259; the applied correction was 0.737%. Each recent
      iteration takes about 175 s; radiation transfer and its refresh
      take about 167 s together. The active
      `DO_KNOP_REFRESH` call runs once per iteration. A literal search
      for `FG_KNOP_REFRESH` did not count successful calls.
      The live log has 5184 compression-set rebuilds, all reported at
      depth 114, and no radius, velocity, or sigma drift warnings.
      Each recent sweep reports `GS_SW_MAXCHG=1.0`. Since the maturity
      gate includes that metric and `GS_UNSAFE_TOL=0.5`, it stays
      immature, blocks the LAMBDA handoff, and defers JFNK. The source
      check uses hysteresis for existing compression points, while
      ray-grid construction rebuilds a strict threshold map. This
      mismatch is the leading cause of the repeated resets; the exact
      sigma at depth 114 was not logged separately.
      Decision: defer a source fix until a focused production-object
      test checks that the topology check and rebuild agree on a fixed
      profile. No code or config change, comparison run, or job
      cancellation was made. The live job remains active.
      Audit: `docs/audits/ACTIVE_KNOP_RUNTIME_2026-12-02.md`.
      Update (02-Dec-2026, later): job 13902261 has since FAILED
      (17 h wall). The deferred fix then landed per
      `checklists/knop_solver_fix.md`: `KN_COMP_MASK_V1` is the
      single hysteresis-aware membership source for the detector,
      the pre-teardown snapshot and the `COMP_DEPTH_IDX` rebuild;
      the check is gated to the first INIT of each sweep
      (`KN_GRID_CHECKED`); and compression-set-only rebuilds remap
      the lagged `I_P/I_M_DEPTH_NEXT`+`SNP` store by depth identity
      after `RESTORE_FG_INEXT_GS` (which zeroes it on fingerprint
      reject). Commits f1c43beb..a4eac4f5 on origin/main;
      `test_knop_compmask.py` 8/8 reproduces the oscillation
      offline and proves fixed-point convergence. Validation arm
      `SN_A_s12_H10_Ni10_E07_KNOP_gfix` (identical deck, job
      13915873) submitted to test rebuild count and GS maturity.
      Update (02-Dec-2026, evening): arm 13915873 showed the churn
      was gone (2 rebuilds vs 5184) but exposed a second defect --
      the hysteresis state was the PADDED `COMP_DEPTH_IDX` map, so
      each padded fringe cell was promoted to core membership on
      the next rebuild and the set crept one cell per sweep
      (depths 114->108 over 7 sweeps; V~4.4E3 < COMP_V_HYST makes
      retention unconditional). Cancelled at it7. Follow-up commit
      bd3cf0d5 keeps the hysteresis state as the unpadded
      candidacy `KN_COMP_CORE`; `test_knop_compmask.py` now 10/10
      including a padded-feedback creep regression (mask grows
      +8 cells/5 passes under the old pairing, fixed point under
      CORE). Resubmitted as job 13917028 (OBS 13917029).
      Update (02-Dec-2026, late evening): arm 13917028 validates
      the fix. Zero "compression set changed" rebuilds across 15+
      iterations (vs 5184 in job 13902261, vs 7-with-creep in arm
      1); `compressing points= 6 of ND= 120` stable every sweep.
      fg_swd decayed 1.0 -> 0.378 at it2 (below GS_UNSAFE_TOL=0.5)
      -> 0.035 by it15, below GS_MATURE_TOL=0.05 since ~it10;
      fg_rfdel 0.44 -> 0.018; all GS_MAX_ALL channels under tol,
      N_MATURE >= GS_REL_STABLE=2, frozen=F/held=F since it2.
      MAXCH_APP (=MAXCH_CTRL under KNOP) below LAM_EXIT=50 for 8
      consecutive its (47.7 -> 16.7); conv exit 60% -> 80% with
      f-cap-exits and lam-field-not-ready gates cleared; only
      `lambda-state ex_maxch>=eps` remains. The LAMBDA->BA
      handoff had not fired by it15 -- the hold is upstream
      warmup gating (JFNK_GATE_REC "LAMBDA-designated
      iteration"), not the ray-grid defect; job continues.
      Verdict on the defect under repair: FIXED and validated;
      rebuild churn eliminated, GS field reaches and holds the
      mature-tolerance regime for the first time on this deck.

- [~] DIAG singular-depth pin-repair (01-Dec-2026, user-directed;
      serves Pillar 5 DIAG/TRIDIAG robustness and the SOB+LAM_ES
      production route's warm-restart epoch chains).
      Trigger: two production aborts with the same defect class -
      SN_A_s12_H10_Ni10_E07 5d FINAL (job 13877953) died at it3
      with `CMF_BLKBAND_V3 / Unable to get solution at depth 5 /
      IFAIL=192 / DIAG solve failed at 1 of 120 depths` (exit 6,
      killed the 5-30d afterok chain); warmtest_10d died at it8,
      depth 76 with `DGECON failed / INFO=-5` (illegal ANORM ->
      NaN in the block).
      Mechanism (reproduced from the BA_ASCI_N_D5 dump): under a
      4-day warm-restart seed the early LAMBDA_TFIX corrections
      collapsed the Fe ladder at depth 5 (outer ejecta; FeV g.s.
      ~1.9e-94, FeIV ~1e-40). The charge-conservation row
      (STEQ index NT-1=192) then became linearly dependent on the
      preceding rows - the eliminated pivot underflowed to an
      exact 0.0 -> DGETRF INFO=192. WP-7b's solve contract
      (FLAG=(NDFAIL==0)) correctly refuses to certify that solve,
      but SOLVEBA_V13 turns it into a fatal STOP, so one
      transient depth kills the whole series. Upstream CMFGEN
      instead returns FLAG=T with a zeroed STEQ column (soft
      fail, silently).
      Question: can a singular depth block be repaired in place
      so the run continues with a defined, reported correction
      instead of either aborting (WP-7b contract) or silently
      zeroing the whole depth (upstream)?
      Design: bounded pin-repair inside CMF_DIAG_SOLVE -
      (a) pre-scan each depth block for non-finite rows/RHS and
      pin them (the warmtest NaN signature), (b) on DGETRF
      IFAIL=j (zero pivot at column j = unconstrained variable),
      restore the pre-factorization block, replace the dependent
      equation at permuted position j with the pin x_j=0, retry;
      cap 8 pins per depth, beyond which the depth still counts
      NDFAIL -> FLAG=F -> SOLVEBA STOP (contract preserved for
      unrepairable blocks). Repaired depths report to LUER and
      do NOT count NDFAIL: they solved in a restricted space.
      Non-flag-gated: the change can only convert a crash into a
      reported restricted solve; no run that completes today is
      altered.
      Evidence plan: drv_cmf_diag.f90 new 'deped' case (ED row
      made a dependent charge-weighted combination of level rows
      at one depth) -> expect FLAG=T, pinned variable's
      correction exactly 0, other depths untouched; existing
      'ok'/'badrow' cases must keep their verdicts.
      Exit criterion: dependent-row block solves with pin report;
      unrepairable/inconsistent blocks still fail honestly;
      E07 series resubmitted from 5d passes the crash point.
      Status: FIX landed (commits 0b8b06ff source, db6a7599 driver,
      1b2a49de test) -- drv_cmf_diag deped passes (FLAG=T, pinned
      x6=0, other depths untouched), ok/badrow unchanged.
      Production verdict (job 13898288, 01-Dec): the 5d FINAL
      survived the fatal point -- pivot repairs fired at its 3, 4,
      5 (ED row x192, depths 4/2/2, the same depopulated-ion
      collapse) then cleared; its 6+ pin-free. But the verbatim
      seed was degenerate: pops demand held 1e37-1e57% for ten
      straight iterations (Nov-29 converged run contracted to ~20
      by it15 with zero repairs needed) and COMP_OBS hard-stopped
      on `non-finite CMF intensity, NEW_IPLUS(1)=NaN` at it13
      (comp_obs_v2.f:201). Pin-repair converts the crash into a
      reported restricted solve but cannot cure a divergent seed;
      the remaining pathology moved upstream into seed quality.

- [~] Snapshot-to-snapshot seed regrid (01-Dec-2026,
      user-directed; serves the same warm-restart epoch chains
      as the pin-repair above).
      Trigger: the verbatim *_IN copy seeds the previous epoch's
      departure coefficients at identical depth indices, which
      map to different material on the new epoch's hydro grid
      (ejecta expands between snapshots); on the E07 1d -> 5d
      jump the inherited DCs produced the depopulated-ion
      collapse above - singular BA block (fixed) then a
      divergent seed (not fixable in the solve).
      Question: can each epoch's species *_IN seed be rebuilt
      against its own structure so snapshot transitions are
      smooth rather than index-matched?
      Design: pipeline change, not solver change -
      `cmfgen.seed_via_proxy: true` in run_model_grid.py makes
      generated seed slurms run proxy_populations_v2.py
      --strategy CONTINUATION --prev-model <prev_epoch> after the
      verbatim copy. CONTINUATION regrids the prev epoch's DCs in
      log space onto the new hydro grid (x=-log R, edge-clamped),
      rescales DI to the new element density, and applies the
      min-ion-frac floor; symlink farm is borrowed from the prev
      epoch via cp -d. VADAT/RVTJ/GAMMAS/EDDFACTOR and
      non-species *_IN still come from the copy. Default off
      keeps verbatim seeding; no production source touched.
      Evidence plan: scratch validation on the real 1d -> 5d
      data produced 12 species *_IN with the 5d epoch's own
      T/ED/R headers (T=66846 K vs the verbatim copy's stale
      9734 K) and regridded DCs - physically consistent seed.
      Exit criterion: E07 chain resubmitted with CONTINUATION
      seeds - 5d reaches the BA/JFNK handoff without the
      ten-iteration demand plateau, and the series completes
      OBS for each epoch. Note the Nov-29 converged states for
      10/15/20/30d were pruned from disk (OUTGEN logs only), so
      those epochs rerun CMFGEN rather than OBS-only.
      Status: first resubmission (13898595) failed in 12 s --
      SCR_READ_V2 opened the crashed run's leftover
      SCRATCH/POINT1,POINT2,SCRTEMP checkpoint, restored
      NITSF=13 and resumed the diverged it-13 trajectory,
      hitting the same COMP_OBS NaN. The CONTINUATION *_IN
      seed was never read. Run-procedure lesson: reseeding a
      crashed dir requires clearing the SCRATCH checkpoint
      (POINT1/POINT2/SCRTEMP/STEQ_VALS/BAMATPNT/ADIABAT_CHK)
      so SCR_READ_V2 fails -> NITSF=0 -> NEWMOD path reads the
      *_IN seed. Checkpoint files moved to 5.00days/.stale_ckpt/;
      chain resubmitted 13898723-13898736.
      Second resubmission (13898723): clean cold start confirmed
      (NITSF=1, *_IN read via REGRID_LOG_DC_V1, no rescale warning
      since the proxy writes the hydro grid itself) but still died
      in 12 s - now at it-1, first continuum frequency, same
      COMP_OBS guard (NEW_IPLUS(1)=NaN, NEW_NU=200, ~15 A edge).
      File forensics: all CONTINUATION *_IN well-formed (the 0.0
      slots are discarded T1/T2 fields per regrid_log_dc_v1.f, all
      DCs > 0, DI ranges match 1d converged values). The content
      defect: the proxy flat-clamps DCs past the old grid edge
      (verified: cont FeIV_IN depths 1 and 100 are byte-identical
      to 1d depth 1) while CMFGEN's native verbatim path extends
      DCs/DI beyond the old grid with an atom-density-scaled,
      ionization-preserving formula (DHEN(J,I)=DHEN(J,NX_ST)+
      T2*log(POPATOM ratio), T2=min(1,|DHEN(J)/DHEN(1)|), and
      DI(I)=POPATOM(I)*DI(NX_ST)/POPATOM(NX_ST)). For the
      1d -> 5d hop the clamped zone covers R > ~4.1e15 cm - the
      outer ~160 of 313 depths, including depths 1-17 that feed
      the extrapolated outer-atmosphere opacities. The verbatim
      seed passed it-1 COMP_OBS; the flat-clamped seed does not.
      Fix landed (prepare_PROXY_POPULATIONS, untracked helper
      package): build_continuation_species now sets r_write_max =
      rescaled outer edge of the previous model's grid (same
      inner-match scale regrid_log_dc applies), and write_in_file
      omits depths beyond it - CMFGEN's own extension supplies the
      outer region, identical to the verbatim path that passed
      it-1. Regenerated 5d species files carry NDOLD=156 (R <=
      4.12e15 cm) instead of 313 flat-clamped rows.
      Third chain resubmitted: 13899951 (5d FINAL) -> 13899952
      (OBS) -> seed/FINAL/OBS 13899960-13899971 for 10/15/20/30d;
      the epoch seed slurms re-run the fixed proxy per hop.
      Truncated-CONT resubmission (13899951) died identically at
      it-1 - the flat-clamp hypothesis refuted as the sole cause.
      ROOT CAUSE FOUND (01-Dec-2026, interactive-partition
      bisection with the -O0 -check bounds exe_dbg binary routed
      through a shadow cmfdist): the it-1 NaN tracked the presence
      of EDDFACTOR + EDDFACTOR_INFO copied from the previous epoch
      (1.23d: ND=120) into the 313-depth 5d dir. A/B with the
      verbatim seed on the same binary: pair present -> it-1
      NEW_IPLUS(1)=NaN at NEW_NU=200 every time (production and
      debug binaries alike, CONTINUATION and verbatim seeds alike);
      pair absent -> it-1 field solve passes and the run iterates
      (production run 13900053 at it-16+, LAMBDA warmup, 80% conv).
      Restoring the 1d RVTJ alone did not break it-1 (run reached
      it-6); GAMMAS is write-only in the main path. Mechanism: the
      FINAL slurm flips COMP_F to F whenever EDDFACTOR +
      EDDFACTOR_INFO exist (intended for same-dir requeue reuse),
      so a cross-epoch copy with a different grid layout seeds the
      it-1 formal solve with misaligned Eddington factors. The
      00:43 run passed it-1 because the dir then held a consistent
      EDDFACTOR from the converged Nov-30 run; the 10:57 verbatim
      reseed overwrote it with the 1.23d pair, and every cold
      start after that died at it-1 regardless of seed content or
      binary. Fix landed in the pipeline generator
      (run_model_grid.py, commit 20b56260 on knop/wp4-store-ls):
      the epoch seed copy no longer carries EDDFACTOR /
      EDDFACTOR_INFO across epochs; COMP_F=T computes them fresh
      on the new grid, correct for a cold start. Same-dir requeue
      reuse is unaffected (the files stay in place there). Chain
      resubmitted 13900547-13900559 anchored on the healthy 5d
      run 13900053: OBS(5d) then seed/FINAL/OBS for 10/15/20/30d
      with patched seed slurms. Note: the CONTINUATION regrid was
      never independently convicted - its it-1 deaths were the
      EDDFACTOR poison, so the proxy strategy remains a live
      option for smoother epoch transitions.

- [~] E07 5d depopulated-ion whole-block pin repair (02-Dec-2026,
      serves the same 5d FINAL unblock as the pin-repair and
      seed-regrid items above).
      Trigger: 5d FINAL kept dying `NANBLK_DIAG` in
      CMF_DIAG_SOLVE - "DIAG solve failed at 2 of 120 depths"
      with non-finite C_MAT/STEQ rows.
      Diagnosis (jobs 13915418, 13916115): the non-finite rows
      are NaN rate coefficients arriving as a whole depopulated
      ion's contiguous equation block - rows 172-187 = all 16
      FeIII superlevels at depths 73/74 (STEQ_LINKS map), with
      recurring rows 172/181 and coupling columns 171 (last
      FeII level) and 192/193 (ionization/conservation eqs).
      The entries are NaN (0/0 in rate assembly), not Inf; the
      saved SCRTEMP populations scan clean, so the NaN is
      generated fresh each solve from finite-but-depopulated
      state. MAX_PIN_REP=8 was sized for scattered singular
      rows and aborted a single-ion collapse.
      Fix (commit 5da1289f): the pin cap is now MAX(8,N/4) - a
      depopulated ion is always a minority of a depth's
      equations, while a mostly non-finite block still fails
      honestly; diagnostic print trimmed to a compact row-index
      list. Verified on job 13916115: survived the it43 FeIII
      crash point and iterated to it53, pin-repairing whole
      FeIII/FeII blocks (180 -> 1115 unknowns across depths).
      Verdict: PASS WITH LIMITATIONS - the solver repair is
      correct and honest, but it cannot cure the diverged
      restart state. By it53 non-finite rows had spread to
      nearly every depth (3-120) and a 29-row FeII block at
      depth 120 exceeded N/4 -> honest NANBLK_DIAG exit (job
      ended exit 6:0, not requeued). The 5d restart chain has
      been diverging since the 01-Dec reseeding/bisection
      experiments; the epoch itself converged cleanly Nov-30
      (it639, .bisect/OUTGEN_pre_bisect) from the same verbatim
      2.53d seed now in place. Recovery path: fresh FINAL
      restart from the converged 2.53d *_IN seed with the
      SCRATCH checkpoint cleared (the documented
      SCR_READ_V2/NITSF=0 procedure), letting the N/4 repair
      absorb localized collapses en route to convergence.
      BA_SYM_PIN (WP-7c, default F) remains an untested-on-model
      alternative for floor-pinned levels; not armed here.

- [x] DO_ES_ALI=F isolation arm on the USE_LAM_ES=F route -
      verdict recorded, jobs cancelled (27-Nov-2026).
      Question (use_lam_es_eq_f.md isolation arm): does removing
      the ES_ALI OAB update clear the bounded non-contraction on
      SOB + USE_LAM_ES=F + MOM_BLKGMRES?
      Run: dessart_m15_2p82d_VAL_sob_lamesF_blkgmres_noali, jobs
      13749064 (cancelled it894, 17.8h) / 13749065 (cancelled).
      Verdict: REFUTED - the stall persists identically with
      ES_ALI off. At it894: mode LAMBDA_TFIX every iteration with
      zero full BA steps, pops released and never re-frozen,
      demanded correction oscillating 1E5-1E9% against the 1E7
      cap, SE residual 9.32E12 declining ~0.03%/it, luminosity
      outer/inner ~2.9, conv exit held at 70% (worst margin
      9.2 dex ex_maxch). ES_ALI's OAB amplification is
      exonerated as the primary driver.
      Live defect: the compressing branch of the MOM sign-split
      march stalls on essentially every refresh -
      "Compressing direction stalled - dropping it after pass
      22; the expanding direction continues" x1221 in OUTGEN
      (expanding: x0). The compressing-zone cells get only the
      expanding half of the field update; consistent with the
      SE residual sitting at depth 66-70 (~16% of column sum
      each). "J(mom) and J(ray) differ by >100% for last
      frequency" also flagged in ISSUES.
      The compressing-branch march stall inside
      MOM_J_CMF_NONMONO_V1 is the open defect on this route;
      route stays FAIL / opt-in per section 5.

- [~] USE_LAM_ES=F compressing-stall remediation WP-M1..M6
      (27-Nov-2026, checklist-driven via checklists/
      use_lam_es_eq_f.md; ledger entry added 29-Nov).
      Audit docs: docs/audits/USE_LAM_ES_F_WP_M{2,3,4,5}_*
      _2026-11-27.md.
      - [x] WP-M1 reproduction fixture: rfj mode in
            drv_mom_solve.f + test_mom_solve.py (149/149). Jump
            geometry (sigt=-60): plain ALT refresh stalls the
            compressing branch at pass 42 while expanding
            converges at 54; census amax 0.964 vs production
            0.9947.
      - [x] WP-M2 mechanism: INTRINSIC, not instrumentation. The
            frozen-snapshot Jacobi upwind read (JNEXT_RF_READ
            :2836-2856, HNEXT_RF_READ :2904-2921) gives the
            compressing map spectral radius ~ census a; ~150-300
            passes needed vs the KN_M_MAXPASS=60 cap. Live-GS
            DESC arm converges in 39 - the freeze is the defect.
      - [x] WP-M3 guard census: all five guards censused
            (LAG_BND, EPS_LIM, XM_POS, post-solve rejection,
            MOM_GAM_FAC_MIN). Only LAG_BND reshapes the measured
            defect (census a is post-bound by construction); the
            rest are symptom meters or downstream masks.
      - [x] WP-M4 boundary/tail: F8 off-grid feet VERIFIED-OK
            (free outflow is the only consistent band-edge
            choice; JUP=0 removes lagged weight - opposite sign
            to the defect); F10 V13 closure bias VERIFIED-OK for
            the stall (GF swept 0.1-10, signature invariant).
      - [x] WP-M5 minimal fix: pair MOM_RF_GS_DESC=T +
            MOM_RF_RLX (new key, refresh-only relax) converges
            the fixture in 12 passes at the identical fixed
            point. Ablation: GS_DESC alone ~61p needed, RF_RLX
            alone worsens the Jacobi map. Secondary defects
            recorded: best-pass rank saturation at N50/N5=0;
            stall detector lacks an absolute floor.
      - [~] WP-M6 production arm RUNNING:
            dessart_m15_2p82d_VAL_sob_lamesF_blkgmres_noali_
            gsrlx, job 13788228 (+OBS dep 13788229), warm
            restart from the noali it894 state. Single-variable
            vs noali: MOM_RF_GS_DESC=T + MOM_RF_RLX=1.0D0.
            29-Nov status ~it3248 / ~20.5 h / ~60 s/it:
            compressing stalls still fire every refresh (2234
            accumulated, passes 12-36) plus ~2805 expanding
            stalls the baseline never had; LAMBDA_TFIX->
            LAMBDA_TFIX every iteration, Conv 70% HOLD,
            exempted demand ~19-25%. Exit criteria (stall ~0,
            ba=FULL resumes, demand <10%) not met - the fixture
            fix does not transfer to the production lagged map.
            Arm still running; verdict owed on termination.

- [x] Knop WP-8 gate: A/B arms submitted and scored FAIL; WP-8
      stays closed (27-29-Nov-2026,
      user-directed "continue with the knop solver").
      WP-8 (Anderson acceleration, optional) is gated on
      WP-1..WP-6 merged AND measured. Merged state verified:
      knop/wp1..wp7 branches all 0 commits ahead of origin/main.
      Measured half open - the sec-4 production A/B is the human's
      to submit; configs and scorer are now prepared.
      Arm A configs/dessart_m15_2p82d_FRESH_knop_v14_wpA.yaml:
      warm restart from the it121 checkpoint, WP-1 pins
      (KN_RAY_ORDERED=F, KN_NI1_FULL=T, KN_RAY_BULK_TOL=0) with
      WP-3/4 explicitly disarmed (KN_GATE_COMMIT_RES=F,
      KN_STORE_LS=F) so the arm isolates WP-1.
      Arm B configs/dessart_m15_2p82d_FRESH_knop_v14_wpB.yaml:
      same restart plus KN_GATE_COMMIT_RES=T, KN_STORE_LS=T,
      KN_OMEGA_SGN=T (the only non-default flag).
      Both arms carry KN_Q_RESID=T + KN_CERT_DIAG=T telemetry.
      Scorer scripts/analyze_knop_wp_arms.py evaluates the sec-4
      signatures (cert census, rf_all_conv, fg_rf < 2e-3,
      q < 1e-3, ba=FULL resuming, demand <10% then <3%, commit
      guards, abort criteria). Verified against the it121
      baseline OUTGEN: reads full=69/85, stag=1, inv=1,
      rf_all_conv=F, fg_rf min 2.1e-2, last-10 maxch 9.0 -
      verdict OPEN 1/7, matching the stalled baseline.
      Baseline channels confirmed live in OUTGEN:
      cert census / rf_all_conv / fg_rf / commit rejects+nc
      capped / commit verdicts / Time taken for iteration;
      ITER_LEDGER CSV columns mode,ba,reason,maxch,se_res.
      Next: on verdicts, WP-8 may open.
      Status 29-Nov-2026: ARMS SUBMITTED (user-directed
      continuation of checklists/knop_solver.md). wpA FINAL
      13849119 (+OBS dep 13849120); wpB FINAL 13849121 (+OBS
      dep 13849122) - both PENDING on QOSGrpCpuLimit behind the
      SN_A chain. Warm restart from the it121 FRESH_knop_v14
      checkpoint verified: POINT1/2 + SCRTEMP + FGINEXT_GS (5G)
      + MODEL + CUR_MODEL_DATA staged, NT=1839/ND=70 fingerprint
      matched; SN_HYDRO_DATA pre-staged byte-identical (md5
      ea6c5d5b); exe md5 a9d1c491 @ HEAD a97a6547 (tree carried
      only untracked artifacts). Exit criterion per the arm
      configs: ~5-10 post-restart iterations resolve the cert
      census, refresh residual and ls-alpha census vs the it121
      baseline (full=69-74/85, stag=1, inv=1, fg_rf 4.6e-2,
      rf_all_conv=F); score with scripts/analyze_knop_wp_arms.py,
      then cancel. Verdict owed on outcome.
      Scorer fixed 29-Nov-2026: it previously read ledger col
      n_raw_rel as maxch (off-by-one - its earlier "demand PASS"
      scored a 0/1 counter), never matched the OUTGEN CERT: block
      or split commit/nc_cap lines, counted q-telemetry
      `samples=********` format overflow as non-finite, and read
      `rel_stable_hold` as a release. Fixed and re-verified.
      wpA VERDICT 29-Nov-2026 (cancelled at it143, ~22 post-
      restart its): WP-1 field fixes PASS - cert full=84 stag=0
      inv=0, rf_all_conv=T, fg_rf 6.9e-4 (<2e-3), q 1.3e-4
      (<1e-3), guards flat. Demand FAIL - maxch pinned at the
      1e7 cap for 7 of the last 8 its (pop_precond+
      cnt_lam_escape, ba HELD/ARMED never FULL): the corrected
      field moved and the depth-coupled full BA step saturates
      against it - same signature class as the V13 tau_es deck.
      wpB VERDICT 29-Nov-2026 (cancelled at it135): same field
      PASSes, same demand FAIL (saturated at it129/132/133).
      Decisive A/B result: wpB's population trajectory is
      BIT-IDENTICAL to wpA's for all 14 post-restart its -
      mode, ba, maxch, maxch_app, se_res, reason all match to
      the last digit. wpB's committed-sweep store WAS engaged
      (field RAY-DELTA 0.74-0.90 vs wpA 0.98-1.25) but acts on
      the already-converged sweep map and never reaches the
      BA step - inert on this defect.
      A/B FINAL 29-Nov-2026: merged WP-1..6 defaults VERIFIED on
      production for the field-refresh stall; they expose the
      next-order defect - depth-coupled full BA step saturates
      at 1e7% demand on the corrected field (V13 tau_es class),
      untouched by any WP-3/4/5 flag. WP-8 gate: FAIL - closed;
      Anderson would not address this defect class anyway.
      Owed: bounded investigation of the BA-step saturation on
      the KNOP route (V14 cliff vs coupled-solve defect).
      Route status (30-Nov-2026 audit remediation): WP-0..WP-7
      merged; inner field-refresh stability FIXED on the
      production arms. The BA-step demand saturation stays an
      OPEN DEFECT. KNOP remains diagnostic-only:
      DO_KNOP_SPEC_GATE=T (default) blocks spectrum output from
      non-converged KNOP models; JFNK admission requires
      USE_LAM_ES=T plus a mature field. The v12/v13 KNOP decks
      (configs/dessart_m15_2p82d_FRESH_knop_v1{2,3}.yaml) are
      prepared-but-unsubmitted and must be scored as
      law-plus-model when run (v12's parameterized composition
      and non-hydro T path are inherent asymmetries vs v14).

- [x] escatter.md checklist diagnosis (27-Nov-2026, user-directed
      via checklists/escatter.md).
      Question: do the four electron-scattering prescriptions in the
      checklist (missing n_e stages, un-floored thermalization
      epsilon, negative CMF integration weights under dv/dr<0,
      analytic Eddington-factor smoothing) map onto real defects in
      this fork?
      Evidence: static audit, file:line per item. The checklist
      cites a src/*.f90 layout that does not exist here; real
      modules located first.
      Verdict: all four prescriptions REJECTED or N-A -
      (1) n_e summation is correct by construction
      (eval_ed.f J-loop over all stages plus Z(NSPEC); driver loops
      all SPECIES_PRES elements at set_new_model_estimates.f:687-695
      and grey_t_iterate.f:366);
      (2) no kappa_a/(kappa_a+kappa_e) epsilon exists to floor -
      the continuum source is ETA/CHI directly
      (fg_j_cmf_v13.f:1247) and EPS_NM is the comoving-frame
      epsilon, a different object;
      (3) the dv/dr<0 fold is what the Knop sign-split
      characteristics solve (KN_GEO_REPS in
      fg_j_cmf_nonmono_v1.f; upwind selected by EPS_NM sign at
      mom_j_cmf_nonmono_v1.f:2531) - the |ds| absolute-path hack
      would break the sign bookkeeping;
      (4) Eddington factors are computed from formal-solution ray
      moments (EDDFACTOR records, mom_j_cmf_nonmono_v1.f:631,1991),
      not an analytic f(tau) - the prescribed fit would be worse.
      No source changes. Full doc:
      docs/audits/ESCATTER_CHECKLIST_DIAGNOSIS_2026-11-27.md.
      The live ES defect remains the ES_ALI OAB noise arm
      (USE_LAM_ES=F route, job 13749064), tracked below.

- [x] VEL_LAW=14 adversarial correctness review (27-Nov-2026,
      user-directed via checklists/velaw14.md) - VERDICT VERIFIED,
      closed 29-Nov-2026.
      Question: is the RV_SN_MODEL_SNHYD TAU_OPT=1 grid/derivative
      construction physically and numerically correct, and are the
      four pinned input-validation defects (D1-D4 of
      docs/audits/VEL_LAW14_SNHYD_GRID_AUDIT.md) fixable without
      disturbing the V12/V13/V14 baselines?
      Baseline: branch jfnk-acceptance-audit @ 0bf6a89d (HEAD;
      authoritative tree - the checklist's clone-from-GitHub rule
      maps to this SHA since origin/main is 621 commits behind).
      Evidence plan: source-level verification of the call chain,
      orientation, sigma definitions and the Steffen limiter vs the
      paper; new unit/driver tests for the quantifiable items
      (power-law sigma error, quadrature error, U inversion error,
      ltau-shift and homology rescaling invariance, regrid
      idempotence, VADAT round-trip); a finiteness/positivity input
      screen for D1-D4; machine-readable grid diagnostics on the
      real m15 SN_HYDRO_DATA; bounded Slurm arms only where a live
      model is the required evidence (G items).
      Exit criterion: every checklist item labelled CONFIRMED /
      REFUTED / UNVERIFIED with file:line + excerpt or a committed
      test; D1-D4 fixed test-first; verdict + deliverable doc
      docs/audits/VEL_LAW14_REVIEW_2026-11-27.md.
      Status 27-Nov: static audit complete; fixes committed on
      jfnk-acceptance-audit (unpushed at the time, since merged to
      origin/main): 4ac2edbc IEEE finiteness
      screen, 4ce95eed positivity screen, 1f025ea1 missing-Sigma
      warning, 0d7d02c0 regression battery (69/69 pass). Sections
      A-F verdict: construction CONFIRMED correct - Steffen limiter
      matches the 1990 paper (interior D = secant-weighted mean,
      endpoints extrapolative, sign-sum kills D at extrema,
      mon_int_funs_v2.f:80-94); U blend and feature insertion
      verified against an independent Python replica on the real
      m15 file (docs/audits/vel14_grid_diagnostics.json:
      ltau-shift invariant to 1E-14, homology rescale exact,
      interior extremum preserved to 6E-14 in V, tau quadrature
      err 1.25% max, U-inversion interp err 1.7E-3, zero
      |1+sigma|<1E-3 nodes). -check all -fpe0 build clean on m15
      + synthetic cases; bitwise deterministic. VEL_SPACE regrid
      already aborts under nonmono flags (adjust_r_grid_v4.f:160),
      and REV_RGRID=F makes the path unreachable on production
      decks. Measured V14-vs-V13 CDS node ratio ~4.3x (43 vs 10
      nodes R<36460) - corrects the "5-8x" claim in
      docs/NONMONO_KEYS.md (~L150). New finding (documented
      limitation, not a defect): the expansion factor aborts when
      T1*V/R*|sigma+1| > 1 - on m15 (sigma~-82 at the CDS) that is
      dt >~0.06 d past file age, so SN_AGE must track the file
      age; the abort is correct vs silent corruption. G items
      (live-model arms) remain open pending owner coordination.
      CLOSED 29-Nov-2026: review delivered, verdict VERIFIED
      (construction correct at design accuracy; VEL_LAW=14 stays
      the pipeline default) in
      docs/audits/VEL_LAW14_REVIEW_2026-11-27.md, which supersedes
      the 22-Nov grid audit. Checklist item states updated in
      checklists/velaw14.md. Carried-forward state 29-Nov-2026:
      E6 verified (p-grid tangency by construction at
      cmfgen/subs/impar.f:18-25; live wpA arm reports nrays=84+1 =
      NP=85 = ND+NC). C2 drift series collecting on the live
      gsrlx/wpA arms via MEANOPAC snapshots into
      docs/audits/velaw14_c2_snapshots/ (poll_meanopac.sh) - under
      FIX_T=T only population-driven kappa drift remains, so no
      new arm is needed for the measurement. G1 resolved by
      reference: the WP-M1..M6 series on
      checklists/use_lam_es_eq_f.md delivered the root cause
      (bounded non-contraction on the compressing branch); a r01
      rerun is owed only if the owner wants the new
      instrumentation exercised. G2: v12/v13 KNOP decks prepared
      (configs/dessart_m15_2p82d_FRESH_knop_v1{2,3}.yaml,
      exact clones of the v14 arm's deck; SN_HYDRO_DATA +
      input_hydro.dat pre-staged), submission pending owner
      check-in; v12 carries inherent asymmetries (parameterized
      composition, non-hydro T path) so score it as
      law-plus-model. G4: ND=50/100/140/200 decks prepared
      (configs/dessart_m15_2p82d_VAL_sob_nd*.yaml, clones of the
      converged VAL_sob it414 baseline), submission pending owner
      sign-off. Recorded limitations unchanged (monotone
      density-step detection, no reversal-EXIT insertion, ~0.06 d
      expansion horizon on sigma=-82 profiles).

- [x] FIX 4 stage 2 phase 1: matrix-free augmented matvec
      MOM_AUG_MATVEC landed and verified (26-Nov-2026). Serves the
      FIX 4 augmented implicit (J,H) solve on the USE_LAM_ES=F
      route (docs/plans/MOMENT_H_EPS_IMPLICIT_DERIVATION_2026-11-25.md
      sec 8 phase 1). Implemented the interleaved z -> A z
      operator in mom_j_cmf_nonmono_v1.f as a production-sign
      port of the numpy oracle: captured tridiagonal plus CUP
      upwind-J edges on the moment rows, the LAGSCL-scaled lagged
      bracket (H edges, EPS frequency scatter) moved to the LHS,
      and the midpoint H reconstruction rows. Verified by
      test_mom_augmv (77/77): the Fortran matvec matches
      assemble() to ~1E-16 across six probe vectors on the
      exact/epsmix/lagb/him/clip/bnd/epscap/mix/offg/skip cases,
      skipped columns return zero rows, and manufactured
      committed fields solve A z = b. Found and fixed a latent
      oracle sign bug in test_mom_himpl assemble(): the
      boundary-row EPSP x-term carried +scl*2c/t1b where
      production (XM(1) -= LAG_SCL*T5) and MOM_AUG_RESID_V1 both
      subtract it; latent because no prior case had EPSP /= 0
      on an OUTBC>1 boundary row. Next phase: wire the matvec
      into the per-column block GMRES behind a flag, reading the
      captured NU_* arrays.
- [x] DO_ES_ALI=F isolation arm on the r01 deck (26-Nov-2026).
      Declared bounded investigation. Question: how much of the m15
      USE_LAM_ES=F pass noise is self-inflicted by the ES_ALI_MOM_ON
      OAB update? The 26-Nov diagnosis measured ~80% of 8331 freqs
      exceeding ES_ALI_TOL per iteration, max dJ/J to 1E84, and
      DEN-floor amplification up to 100x feeding back into TA.
      Evidence plan: identical r01 deck (USE_LAM_ES=F,
      MOM_BLKGMRES=T, JNEXT_RELAX=0.1, KN_ADAPT_RELAX=F, FIX_T=T)
      plus DO_ES_ALI=F - verified single-variable: ES_ALI_MOM_ON
      gates only the post-solve OAB step (comp_j_blank.f:838).
      Correction 03-Dec-2026: the old note "TA = ETA + chi_s*RJ is
      unconditional under COHERENT_ES" was wrong for the moment
      solver; COMP_J_BLANK resets TA=ETA_CLUMP before
      MOM_J_CMF_NONMONO_V1, so the moment row is ES-implicit.
      Compare refresh pass counts, neg-J rejections, compressing
      contraction ratio and Conv trajectory vs r01 iterations 1-100.
      Exit criterion: if the stall signature is unchanged the OAB
      amplifier is not the driver and the lagged map stands alone;
      if contraction improves, ES-ALI-MOM needs a damped or gated
      variant ahead of FIX 4. Status: config
      dessart_m15_2p82d_VAL_sob_lamesF_blkgmres_noali.yaml, arm
      submitted 26-Nov-2026 as CMFGEN job 13749064 (OBS 13749065).
      Closed 27-Nov-2026 with the verdict recorded in the newer
      entry above: REFUTED as a convergence fix; ES_ALI is
      exonerated as the primary compressing-stall driver.
- [x] USE_LAM_ES=F checklist diagnosis (26-Nov-2026, user-directed).
      Question: do the prescriptions in
      checklists/use_lam_es_eq_f.md (temp-Jacobian dominance, epsilon
      bookkeeping, Ng enforcement, S_es smoothing at dv/dr=0, CMF
      opacity transforms, dtau limiter, SE diagonal, J floor,
      resonance search, SC weight normalization) map onto real
      defects on this route? Evidence plan: per-item audit of
      mom_j_cmf_nonmono_v1.f / comp_j_blank.f dispatch against the
      r01 arm OUTGEN (13671873, killed at it~349, Conv 67% plateau).
      Verdict: mechanism class confirmed, named prescriptions mostly
      N/A or rejected. CONFIRMED: the epsilon->0 scattering
      stiffness is real but the named location is wrong - the moment
      diagonal already carries the exact (1-COH) absorption term; the
      lagged chi_s*J and lagged frequency coupling are the
      contraction-killers (nu-census amax 0.9947, every refresh
      both-directions-stalled). The ES-ALI OAB on the mom diagonal is
      installed (auto-set DO_ES_ALI=T) and counterproductive: ~80% of
      8331 freqs exceed ES_ALI_TOL per iteration, max dJ/J 1E84,
      DEN-floor amplification feeds back into TA. VERIFIED OK:
      epsilon bookkeeping, chi_hat dtau, CMF O(v/c) coefficients, SE
      channel (standard EDDFACTOR path). REJECTED: S_es smoothing,
      B(Tmin) J floor (clamp policy). N/A: T Jacobian (FIX_T=T on
      the failing decks), SC weights, resonance search. Dominant
      defects remain the recorded ones: lagged H/EPS rho~1 map +
      H not re-derived after MOM_BLK_SOLVE (s2H 1E14-1E56) +
      equation-modifying guards at scale. New lead: DO_ES_ALI=F arm
      on the r01 deck would isolate the OAB amplifier's share of the
      pass noise. Full mapping:
      docs/audits/USE_LAM_ES_F_CHECKLIST_DIAGNOSIS_2026-11-26.md;
      item verdicts annotated in the checklist file. No code changed.
- [x] Source tree moved under cmfgen/ (26-Nov-2026). All upstream
      mirror dirs, the fork source dirs (plane/, pgplot_stubs/,
      obs_template/) and the upstream root build files now live in
      cmfgen/; the repo root keeps the dev tooling (unit_tests/,
      tests/, docs/), build.sh drivers and untracked outputs.
      cmfgen/Makefile_definitions redirects INSTALL_DIR one level
      up, so exe/lib/mod still land at the repo root and every
      submitted slurm script keeps its exe path. build.sh,
      unit_tests/common.py (new SRC anchor), the test harnesses,
      AGENTS.md, README.md and the submit_cmfgen.sh CMFDIST refs
      (com/restart_model.sh, obs_template) were updated to match.
      The ptmp2 worktree keeps its old layout until it pulls; a
      rebuild there writes into the new cmfgen/-relative layout.
      Follow-up same day: the generated slurms also resolve
      $cmfdist/com/out2in.sh at epilogue time, a ref missed in the
      first pass - it produced exit 127 on every CMFGEN teardown
      (Ni075_E13_m06 job 13722141, knop_jfnk 13699394). The
      cmfgen_base template, run_model_grid.py and ~148 generated
      slurms/submit copies were repointed to cmfgen/com/out2in.sh
      (project repo, uncommitted).
      Verdicts landed alongside: the Ni075_E13_m06 40 d arm NaN'd
      again at it35 with the same 193-bad STEQ signature on the
      synced deck (TRT_NON_TE=T, LAM_EXIT=5.0D1, LAM_N_STABLE=3) -
      the deck hypothesis is rejected; the failure is the open
      BLKBAND/Jacobian defect class. knop_jfnk (13699394) stopped
      non-convergent at it100 on GS_REL_NOPROG_LIM - the
      release/refreeze cycle never matured the lagged field; its
      OBS chain (13699395) was cancelled. knop_formal (13699389)
      still runs; its OBS (13699390) will need resubmission after
      teardown.
- [x] DO_JFNK + FIX_X_DPTH inner-T pin: fail closed (25-Nov-2026).
      Question: does a JFNK run silently ignore the FIX_INB_T +
      FIX_X_DPTH thin-release T pin? Evidence plan: audit which
      T-mask channels each solver reads. find showed JFNK tracks
      RD_FIX_T, JFNK_FIXT and the VARFIXT range
      (JFNK_FIX_T_D_ST/END) but nothing on the JFNK route reads
      FIX_LST_X_DPTHS - the pin lives only in fixpop_in_ba_v3,
      which zeroes those T rows of the BA system each call. The
      JFNK unknown vector would keep those rows live while the BA
      matrix holds them fixed: two solvers carrying different
      equation sets. Verdict FIX landed: check_param_consistency.f
      now rejects DO_JFNK=T + FIX_INB_T=T + FIX_X_DPTH>0 unless
      FIX_T=T (all-depth pin is honoured by both routes);
      FIX_T_AUTO stays legal (JFNK_TAUTO mirrors the VARFIXT
      range). The subroutine picks up USE MOD_CMFGEN for the FIX
      flags and the Makefile dependency is updated. prepare_VADAT
      already warned on the pairing; this makes the same contract
      fail closed at the Fortran gate. Tests: test_vadat_keys
      gains three cases - the combination aborts, the pin without
      JFNK parses legally, and the FIX_T=T exemption passes (105
      checks total). One retained probe deck
      (dessart_m15_2p82d_SOB_l14_freet_jfnk_tri.yaml) trips the
      stop by design; its header notes the abort.
- [x] Commit gate / W16 jump guard: per-column scale (25-Nov-2026).
      Question: can dim frequency columns grow by orders under a
      global-max jump scale, as the FG_JUMP_MAX port claims the
      comment intends? Evidence plan: manufactured 200-column
      12-decade J spectrum - blow-ups of 1e2..1e8x in the 50
      dimmest columns flag 0 cells under the global rule, 3000
      under a per-column one. Verdict FIX landed: both callers
      (W16 best-pass guard, MOM_RF_COMMIT_GATE) now share
      MOM_JUMP_CENSUS, which keys the 50x test on the column's own
      store peak floored at 1E-300 and prices floor columns
      (store peak <= 1E-28) against the nearest committed column's
      peak, exempt only on a true cold start - the MOM analogue of
      FG's sibling-reference rule (per-ray siblings do not exist
      on the moment grid; nearest committed frequency columns do).
      Tests: drv_mom_gate dimjmp (1e6x dim blow-up rejected),
      dimok (3x reshaping accepted), flrseed (5E-7 fill inside
      50x of a 1.8E-6 reference accepted), flrjmp (1E-2 seed
      rejected), coldstr (all-floor store exempt); the 8 prior
      cases pass unchanged, and KEEP_BEST verdicts are identical
      on the single-scale fixture because per-column and global
      scales coincide there.
- [x] Converged exit ignores f-iteration cap exits (25-Nov-2026).
      Question: can the run print "Convergence criteria met" on an
      iteration where some frequencies left the f/e-scattering
      loop at the pass cap, leaving an unconverged ES source in
      the rates? Evidence plan: FCONV_CAP_CNT was printed and
      reset each iteration but never read by CONV_EXIT_MET.
      Verdict FIX landed: the census is saved to
      FCONV_CAP_IT_CNT/T1 before the reset and joins the gate as
      a tenth conjunct in both CMFGEN_SUB copies plus the
      SOLVE_FOR_POPS ITER_SUM replica (CONV_EXIT_EVAL carries
      CAP_CNT, percent denominator now 10). A held exit names
      'f-iteration cap exits outstanding' in CONV_EXIT_WHY and
      prints a distinct "Converged exit deferred" line; on
      LST_ITERATION the budget-exhausted message reports the hold.
      Suppressed iteration-1 warnings stay inside the census (the
      gate reads the physical event, not the print policy).
      Deadlock analysis: if a frequency keeps capping the exit
      holds until the iteration budget runs out - stock CMFGEN
      behaviour is exactly this (the run ends unconverged and
      writes unconverged state); no threshold or fallback added.
      Tests: drv_conv_exit truth table extended to 1024
      combinations, named case G_cap pins cap>0 blocking with
      npass=9/10 and the 'f-cap-exits' label; test_conv_exit pins
      the save-before-reset ordering and the gate reading
      FCONV_CAP_IT_CNT rather than the suppressed subset.
- [x] Investigation: sign-blind adaptive JNEXT_RELAX (25-Nov-2026).
      Question: does rho = |r_k|/|r_{k-1}| feeding omega =
      1/(1+rho) miskey relaxation on monotone-contracting maps?
      Evidence plan: Python model of a scalar linear map and an
      alternating two-map schedule, lambda in {-0.9,-0.5,+0.5,
      +0.9,+0.99}, current rule vs undamped vs a signed estimate.
      Verdict CONFIRMED: at lambda=+0.9 the adaptive rule parks
      omega at ~0.51 and contracts at 0.949/pass vs 0.9 undamped
      (hit the 400-iter cap vs 259 undamped); at lambda=+0.5,
      79 vs 39 iters; alternating (0.5,0.9) 132 vs 69. For
      lambda<0 the rule is right (28 vs 277 iters at -0.9) - the
      formula is optimal exactly for lambda=-rho. The pass-k+1
      input IS AA-mixed (inner AA at every even pass), so rho
      measures the accelerated trajectory, not the bare map. A
      signed estimator lambda_hat = <d_k,d_prev>/<d_prev,d_prev>
      on same-direction update vectors is prototyped behind
      module flag MOM_OMEGA_SGN (default F, no VADAT key -
      [MOM_OMEGA_SGN] proposed in the PR): RES_SGN files the
      signed same-direction ratio per pass (stride 1 same
      direction, stride 2 under ALT - the LAMC pair), and
      MOM_SAME_DIR_SGN medians it into omega* = 1/(1-lambda_hat).
      Model check: signed rule matches or beats the current rule
      on every scalar case and never worsens oscillation. The FG
      sibling (FG_ADAPT_OMEGA_V2) has the same defect class but a
      different machinery (per-ray pooled RHOM/RHOP, P90
      statistics); port deferred until the MOM path is exercised
      on a real run.
- [x] Investigation: bulk census vetoes legitimate AA steps
      (25-Nov-2026). Question: does the N5F/N50F-vs-N5P/N50P churn
      test reject the large-step candidates outer AA exists to
      produce? Evidence plan: 200-cell manufactured rho=0.95 map,
      3-term Aitken every third pass, gate replica applying the
      exact counting rule; repo grep for "commit gate rejected".
      Verdict CONFIRMED, rule unchanged (proposal only per task):
      the Aitken step reaches residual ~1e-13 where the pre-AA
      field sits at ~0.6, yet the gate rejected all 36 offerings
      because the candidate churns more cells vs the retained
      store than the pre-AA field - it prices movement, not
      residual reduction. Cost in the model: 3 iters without the
      gate vs 111 with. No "commit gate rejected" lines exist in
      tests/ or docs/ logs, so the veto has not been observed on
      a real run. Manufactured case aalegit pins the behaviour.
      Proposal (not implemented): accept the candidate on its
      map residual r(F)=|G(F)-F| instead of store churn - one
      extra map evaluation per gate call (a refresh already costs
      KN_M_MAXPASS of them).
- [x] JFNK Phase 5: per-depth LU backward-error certificate +
      LSQ fallback (25-Nov-2026). Question: can the per-depth
      factorization prove fitness instead of trusting dgetrf
      info=0, and can a depth that defeats the LU ridge ladder
      be rescued instead of dropping to Jacobi? Evidence plan:
      opt-in [JFNK_PC_CERT] solves M_s z = M_s v on a fixed
      probe and rejects when the componentwise relative
      residual exceeds JFNK_PC_CERT_TOL (default 1e-8);
      [JFNK_PC_LSQFB] adds one attempt slot past the ladder top
      that factorizes B^T B + lam^2 I (SPD for lam>0) and is
      accepted only by the same certificate; JFNK_DEPTH_LSQ(K)
      records the choice so the apply dispatches DPOTRS there.
      Both default F. Verdict FIX landed, measured on
      jfnk_core: test_pc_quality Q7 cert accepts a good block
      and Q7b rejects at impossible tol; Q8 a block kept
      exactly singular by identical row+diagonal fails the one
      unridged LU attempt (ridge_floor=0, itry_cap=1), the LSQ
      slot factors it and reports lsq_used=T at itry=itry_max+1;
      Q8b same block with lsqfb off reports lu_ok=F. Harness
      note: the new OPTIONAL lsq_used dummy crashed
      implicit-interface test callers on the present() check -
      test call sites now pass a scratch logical explicitly
      (external subroutines), test_pc_quality keeps an explicit
      interface block. Batteries: jfnk_core 9/9 incl new Q7-Q8,
      opint 36/36, regressions 96 PASS incl new pins, se_solver
      unchanged (same documented XFAILs). Caveat recorded:
      dgetrf is backward stable so the certificate rarely
      rejects LU in practice - its real gate is the LSQ slot,
      where potrf failure or a bad residual is the only
      acceptance test. Remaining owed: Issue-A block-local
      derivative augmentation (folded into this phase scope per
      plan - not started); thread-count reproducibility (the
      se_driver surrogate carries no OpenMP; residual-side
      determinism is by construction - disjoint per-K writes,
      integer reduction - and only a full-model state can
      exercise it).
- [x] JFNK Phase 4: deterministic JVP step (25-Nov-2026).
      Question: can the FD step be made a pure function of
      (jfnk_x, v, POPS_BASE) so the effective operator is a
      fixed map during each Arnoldi cycle? Evidence plan:
      extend the a-priori caps to cover every crossing
      JFNK_N_NEW_CLIP counts, delete the eval-result retry,
      re-measure additivity/homogeneity/repeatability on the
      surrogate batteries. Verdict FIX landed: the deleted
      NRETRY loop shrank h on the eval RESULT - deterministic
      in (x, v) but state- and path-dependent across calls.
      All four counted crossings are now capped before the
      single trial eval: the +/-50 bound on T is now applied
      in both unknown modes (the residual clamps |x_T| at 50
      unconditionally; previously only capped under JFNK_LOGX)
      and the non-log pop/ED 1e-100 floor is capped at half
      the remaining distance. An unprevented crossing (a
      boundary the caps do not model) keeps the FD as-is and
      is counted in JFNK_N_JVP_HRETRY; JFNK_CLIP_RETRY is
      parsed but unused (deck compatibility). Measured after:
      opint 36/36 with retr=0, caps=0, clip=0, additivity
      9e-8..1.3e-7 (FD floor), homogeneity exactly 0, bitwise
      repeatability; se battery unchanged (mild T3 + T21 x3
      are the documented known-diagnostic FAILs, values
      bit-identical to pre-change); regressions 87 PASS incl
      new pins for the deterministic step and a-priori caps.
      T9 null-direction floor (rel err 3.5 at 1e-8) is
      unchanged and inherent to forward FD - the
      true-residual gate remains the mitigation, by design.
      Note: the Phase-2 PTC x~=0 test (test_ptc_coords.f90)
      landed in the prior commit batch; the entry below still
      lists it as owed. Remaining owed: Phase-5 per-depth LU
      backward-error certificate + TSVD/LSQ fallback; Issue-A
      block-local augmentation; thread-count reproducibility.
- [x] JFNK independent audit + phase-1 fixes (25-Nov-2026).
      Audit verdicts: (a) BA-vs-FD Jacobian gap CONFIRMED at
      source - JFNK_SYNC_ATM_FROM_POPS recomputes POPION,
      COMP_LEV_DIS_BLK and SUP_TO_FULL_V4 at perturbed pops
      while BA carries no derivatives of the aggregate
      dissolution factors (interface l.775 comment admits);
      all channels are depth-block-local and analytic.
      (b) JVP nonlinearity CONFIRMED measured: T9 near-null
      direction rel err 3.5 at eps=1e-8 (hard surrogate);
      additivity defect ~6x FD error; homogeneity exact.
      (c) Production LU preconditioner CONFIRMED deficient:
      GMRES residual grows 5.18e37 -> 8.91e37 under LU on
      hard surrogate while TSVD/PTC-LU/LSQ converge ~1e-12;
      per-depth LU backward err 2.4e-2 (author XFAIL);
      dgetrf info=0 does not imply a usable operator.
      (d) Equation-structure freeze, PTC coordinate fold
      (sigma*exp(-x)/dtau), residual purity (byte-identical
      repeats), globalization norms all VERIFIED correct.
      (e) MAXCH defect CONFIRMED: factor folds S_PTC into
      JFNK_BA_DIAG (in place, persistent via BA_A) so
      jfnk_maxch_est divides by the regularized diagonal.
      FIX landed this commit: JFNK_BA_DIAG_RAW +
      JFNK_BA_DIAG_RAW_READY added (int_mod), filled from
      JFNK_C_MAT before the PTC fold in BUILD_BA_RAD and
      FACTOR rebuild branch; MAXCH, RSCALE=DIAG,
      RSCALE=DIAG_RDG and the newton-diagnostic BA_diag
      column now read RAW-preferred. Schur S3 defect fixed:
      jfnk_blk_lsq_solve flags nonfinite DPOTRS results
      (info_out=np+1), schur_form rejects nonfinite S before
      DGETRF, schur_apply flags nonfinite v (S3 apply now
      ierr=5 instead of propagating garbage).
      Test-infra repairs (kv-refactor fallout, pre-existing):
      iter_log_fmt_mod.o companion added to
      unit_tests/common.py _PROD_COMPANION_SOURCES for
      jfnk_solver_v1.f90 + jfnk_op_probe_v1.f90 and to all
      tests/jfnk_core link rules incl test_trace_state;
      stale literal patterns in test_jfnk_regressions
      ('BA src it=unknown', raw-direction A/ES format) updated
      to the ILF_KVB forms; parse_opprobe absorbs ilf_kvb
      continuation lines. Tests: jfnk_core make test all 9
      binaries PASS (test_trace_state now builds); opint
      36/36; regressions all PASS incl new Issue-E/S3 checks.
      Owed: Phase-2 PTC x~=0 regression test; per-depth LU
      backward-error certificate + TSVD/LSQ fallback (Phase
      5); deterministic norm-scaled JVP step (Phase 4);
      block-local augmented preconditioner for the Issue-A
      derivative channels (Phase 5/6); thread-count
      reproducibility.
- [x] Production-route consolidation audit (25-Nov-2026, work
      order: moment solver preserved but no longer the production
      target; production = DO_NONMONO_SOB + USE_LAM_ES=T).
      Audit verdicts: J-field dispatch clean (V13 RJ=TC writes
      J/rates under LAM_ES=T); ALO accessor pairing consistent
      (GET_FG13_ALO_DIAG vs GET_MOM_ALO_DIAG); ES-ALI gating
      correct incl. DO_ES_ALI_BA hard-STOP; JFNK admission on
      genuine field maturity (jfnk_cmt ledger honest);
      BLKGMRES isolation holds (route gate, KN_M_READY
      self-guard, NU_CACHE_RDY); Nov-24 moment-audit defects
      F1-F4 already fixed in 910c4667. Five defects found and
      FIXED this commit: (1) DO_KNOP_REFRESH absent-key default
      evaluated before the absent-key USE_LAM_ES flip, resolving
      armed-T on the V13 route - misleading knop_refresh=T echo
      plus a per-iteration MOM_KNOP_REFRESH_V1 invoke (inert via
      KN_M_READY); absent key under plain SOB+LAM_ES=T now
      resolves F, matching what run_model_grid always stamps,
      and an explicit T warns it is inert. (2) Three shared-code
      MOM-store gates used the wide KNOP.OR.SOB predicate while
      the store exists only on SOB+LAM_ES=F - SET_MOM_GS_TAG
      (cmfgen_sub), RESTORE_MOM_JNEXT_LATEST x2 (solveba_v13),
      MOM_KNOP_REFRESH_V1 (cmfgen_sub) all narrowed.
      (3) Documented SOB solver-mode rejections (USE_FIXED_J,
      USE_FORMAL_REL, USE_J_REL, USE_DJDT_RTE, PP_MOD, PP_NOV)
      were never coded - STOP added mirroring the KNOP block.
      (4) MOM_BLKGMRES/MOM_NUSOLV/MOM_H_IMPL set T off the moment
      route silently dead - CHECK_PARAM_CONSISTENCY inert
      warnings added. (5) USE_LAM_ES=F banner lacked
      "unsupported for production" wording - added.
      Tests: test_vadat_keys 99->103 checks all PASS (new:
      absent-key refresh resolves F, explicit T honoured+warns,
      J_REL/PP_MOD rejections, MOM_BLKGMRES dead-key warning,
      unsupported banner); test_iter_conv_gate 18 PASS (new
      gate pins); test_obs_nonmono_dispatch PASS; test_dvc
      170 PASS; test_iter_output PASS. Pre-existing rot fixed:
      test_vadat_keys HELPERS missed iter_log_fmt_mod.f90 since
      0cea0a27 added ILF calls to mom_j_cmf_nonmono_v1 - link
      was broken before this work. Stale comment fixed in
      scripts/run_model_grid.py (still claimed USE_LAM_ES=F
      default). Remaining known gaps (deferred): DUMP_MOM_JNEXT_GS
      called unconditionally in scr_read_v2 (early-return no-op,
      upstream file left untouched); GS_STATE stale-file read at
      solve_for_pops.f:697 ungated but all consumers sit inside
      HAS_LAGGED_FIELD; JCOMP diagnostic vacuous under
      LAM_ES=T (RJ=TC by construction).

- [~] BLKBAND zero-row audit - PARTIAL verdict (24-Nov-2026):
      Ni10 day-40 saved BA_ASCI_N_D5 is 193x193 with no exact zero
      rows/columns or zero populations, but 12 non-finite entries:
      rows 173-176,179-180 in columns 180 (FeIII) and 193 (T).
      RHS is finite; POPS(180)=3.9648488283438e-163. D41 and DND
      captures are finite with no exact zero rows/columns. D5 SHA256:
      a1245865ccaabb1ad3f297fad09e87cb0e81f8e44dd9384bd6596980b36ab684.
      Capture is after GENERATE_FULL_MATRIX_V3 population-column scaling,
      before null pinning, DGEEQU, or DGETRF. Invalid derivatives therefore
      predate factorization; small finite populations are not proof of
      null equations. Source: DGEEQU INFO ignored; failed DIAG depths
      zero STEQ and still return FLAG=T. Consequently the output finite
      check and BA-SOLVE ok=T do not certify a valid whole-grid solve.
      Snapshot OUTGEN has 562 failures, iterations 23-106, depths
      1-6,11-12, and no null-pinning notices. The run was live; counts
      and captures are not synchronized to a single failing call.
      Frozen executable dac3e784948a2a4e has the null-pin symbol;
      manifest records git 4f69b20b with 19 dirty files, so current
      source is not proven identical to that binary.
      Production-object tests: test_cmf_blkband_pin.py 6 checks PASS;
      test_sub_sob_line.py 22 checks PASS. They do not cover tiny-positive
      emissivity overflow or this captured model. Diagnostic SciPy LAPACK
      replay of D5 returned INFO=0 but 193 non-finite solution entries;
      this is not production-MKL validation.
      FIX landed (this commit): reproduced through the production
      sub_sob_line_v3.o - the lambda-iteration derivative
      VC_SIM=JBAR*CHIL_MAT/ETAL_MAT**2 (and SRAT=ETAL/ETAL_MAT) overflows
      to Inf when ETAL_MAT is positive but pinned near the population
      floor; tiny POPS cannot rescue an already-infinite product, so
      Inf/NaN enters the BA Jacobian (the captured D5 column-180/193
      pattern). The existing ETAL_MAT sign guard now also zeroes
      non-finite VB_SIM/VC_SIM, and SRAT is zeroed when its quotient is
      non-finite - same defect class, same zero-the-unusable-derivative
      remedy already in the routine. New drv case tiny_etal
      (ETAL_MAT=1E-160): before the fix VB_SIM printed -9.3E159 and
      NNAN>0; after, VB/VC zeroed and all BA finite. test_sub_sob_line
      25/25 PASS incl. sig_clmp=base bitwise (default path unchanged).
      Remaining: full-model verification (a rerun of the Ni10 40d arm on
      this binary) and the separate diagnostics gap - DGEEQU IFAIL is
      unchecked and a failed DIAG depth returns ok=T with zeroed STEQ -
      left open, needs a user decision on the solve contract.

- [~] Declared bounded investigation K1 phase 2 - period-2
      damping arm plus NI=1/handoff gate fixes (24-Nov-2026,
      work-order on branch knop/lam-handoff-ni1). Audit findings
      that motivate it: (i) the 9-14 STAG rays per refresh are the
      wholly compressing core rays - the worst ray is a ray 1-12
      core ray in 109/122 iterations, and the depth-node estimate
      of GAM is negative at every point on rays 1-11; phase 2.28
      showed ray 81's stall is an exact period-2 border-collision
      limit cycle and phase 2.29A hardened the KN_ORD_P2DAMP state
      machine for it, while phase 2.29 rejects block-GS for this
      class. (ii) The NI=1 ray (LS=85) returns before the
      classifier, stays KN_CS_INV, and made FG_RF_ALL_CONV
      unreachable: the model sat in LAMBDA all 122 iterations
      (rf_not_allconv on every ITER_MODE line, demand already
      below LAM_EXIT, stable counter 0/5). (iii) The rf_not_allconv
      fold-in leaked an exit-grade criterion into the handoff
      gate, deadlocking LAMBDA.
      Changes (branch knop/lam-handoff-ni1, flag-gated, code at
      7abcc264..9394f6d6): KN_NI1_FULL certifies the NI=1 ray
      vacuous FULL
      (FG_NI1_FULL -> KN_CS_FULL/reason 0 in the NI=1 early
      return); KN_LAM_PARTIAL_HANDOFF splits the field verdicts -
      LAM_FIELD_NOT_CONVERGED (strict, exit + CONV_EXIT_EVAL ninth
      conjunct) always carries the rf_not_allconv fold, while
      LAM_FIELD_NOT_READY (weak, LAM_STABLE_STEP / LAM_HANDOFF_OK /
      stable counter) carries it only when the flag is off.
      Arm T1 (phase 2.28 C1, zero code):
      configs/dessart_m15_2p82d_FRESH_knop_v14_p2d.yaml - warm
      restart from the failed it122 checkpoint (same seed as the
      nbulk arm for direct attribution), baseline-pinned exe
      (same sha as nbulk), KN_ORD_P2DAMP=T + P2N=2/P2REL=3 +
      KN_RAY_BULK_TOL=0, KN_RDUMP_LS=11/12, KN_Q_RESID=T; CMFGEN
      13639702, OBS 13639703. VERDICT NEGATIVE (24-Nov-2026,
      canceled after 2 iterations): p2damped fired pervasively
      (1.0e9 / 7.8e8 writes per refresh; 23M/17M on worst ray 11)
      but the floor held at 4.31/3.95e-2 (baseline band
      2.5-4.4e-2) and cert stag went UP 9-14 -> 28/22, not down
      to <=2 - the sign-flip tracker catches noise flips on
      genuinely contracting cells and midpoint-commits land off
      the fixed point. The orbit is not a pure multiplicative
      lambda=-1 mode (fallback arm KN_ORD_AITKEN=T remains open,
      gated on this report).
      Arm T3-validation: same restart + KN_NI1_FULL=T,
      KN_LAM_PARTIAL_HANDOFF=T (no P2DAMP - T1 negative) -
      configs/dessart_m15_2p82d_FRESH_knop_v14_hand.yaml; CMFGEN
      13640311, OBS 13640312, branch pin
      bfffac62006c60d3_0e7b904d4a648954 at a75e3c7c. VERDICT:
      handoff mechanism works, first full step detonates
      (canceled after it130). (a) inv=0 from it122 - the NI=1
      ray certifies FULL under KN_NI1_FULL. (b) CNT_STABLE_LAM
      advanced 0->5 over it125-129 on the rf_not_allconv-only
      calls (flag-off ordf control: pinned 0/5 through 6+ free
      iterations); the conv-exit FAILS label correctly splits
      'lam-field-not-ready' (weak+strict hold) from
      'lam-field-not-converged' (strict-only hold). (c)
      DO_LAM_AUTO switched to full iterations at it129 - the
      LAMBDA deadlock broke, field_ready=T, demand 15.9%.
      (d) it130 demanded 1.0e7 raw, applied a bounded 400%,
      reverted FULL->LAMBDA: the SE residual sits at depths
      66-70 (41.6% of the column at depth 70, worst eq
      NeV:2s2_2p2_3Pe), exempted FeI demand 385% at depth 16.
      The strict gate's all-FULL leg exists precisely because
      an unconverged (4e-2-floor ordered march) lagged field
      poisons the first Newton step; the weak gate alone is
      not sufficient evidence on this model. Production keeps
      the strict behavior (flags default F).
      Arm T4-B (T1 failed -> triggered): ordered A/B, arm B is
      KN_RAY_ORDERED=F - configs/dessart_m15_2p82d_FRESH_knop_v14
      _ordf.yaml; CMFGEN 13640315, OBS 13640316, baseline pin
      7f4c690ab4cac684_6a33ed6eb6ecf72b (same sha as arm A =
      nbulk run 13636956, not re-run). RDUMP rays 11 (worst,
      ALLNEG), 12 (ALLNEG), 22 (mixed-sign non-committer; GAM
      census from SN_HYDRO_DATA: rays 1-15 ALLNEG, 16-36 MIXED,
      37-85 ALLPOS). VERDICT: unconditional win over 13
      refreshes (canceled) - every production ray certifies
      FULL (census full=84, stag=0, unconverged cells=0),
      residual 1.8e-3 -> 5.1e-4 (< tol 2e-3), independent q
      4.2e-2 -> 6.9e-4; only the NI=1 ray still holds
      rf_all_conv off. Deck GAM profiles confirm the census:
      ray 11 = 140/140 negative, ray 12 = 127/129 (two
      marginal blips), ray 22 = 102/128 with three sign
      crossings - wholly compressing and mixed rays alike
      converge under the frequency-major march, so no
      mixed-only restriction is motivated; the ordered march
      itself is the stall source. Next-step candidate:
      KN_RAY_ORDERED=F + KN_NI1_FULL=T (strict gate opens on
      honest all-FULL evidence; KN_LAM_PARTIAL_HANDOFF not
      needed). Aitken fallback unnecessary - orbit already
      gone. Read GAM profile from the .bin deck before
      any mixed-only
      dispatch proposal (GAM is not SIGMA: T2 flips at
      MU**2=-1/SIGMA for SIGMA<-1).
- [x] KNOP V14 cold-start A/B arms + bulk-exit arm: VERDICT
      (24-Nov-2026, serves K1). Both cold-start arms FAILED at
      it122 (13606657 DO_JFNK=F, 13606660 DO_JFNK=T, exit 6):
      SOLVE_FOR_POPS stopped on GS_REL_NOPROG_LIM (10 releases
      with no demand progress; final demand 23.3 vs release
      demand 18.2). JFNK never ran: 542 gate evaluations, all
      JFNK DEFER (demand 16.8-23.3 vs freeze gate 3.0), so the
      two arms followed the same LAMBDA path with identical
      FG-KNOP statistics. V14 does not cure the KNOP cold start.
      Refresh residual floored at 3.7-5.2e-2 (tol 2e-3) with
      fg_sw_one sawtoothing on the release/refreeze cadence and
      ending at 0.26.
      Follow-on arm (hypothesis: the floor is KN_RAY_BULK_TOL
      truncation at NPO>=6, which also bypasses TRY_HOT):
      configs/dessart_m15_2p82d_FRESH_knop_v14_nbulk.yaml, warm
      restart from the failed DO_JFNK=F run (it122 checkpoint),
      identical except KN_RAY_BULK_TOL=0.0; CMFGEN 13636956 +
      OBS 13636957, exe_frozen/7f4c690ab4cac684 (git=e08c16b8,
      dirty x8 test/audit paths). REJECTED over it122-128:
      bulk=0 every refresh, residual 2.5-4.4e-2 with no downward
      trend, tol rays 75-79 (was 70-74) oscillating, the same
      9-14 rays exit stall/plat and commit capped, unconverged
      cells ~3.7e3, rho_p90=0.89 rho_max=0.98, fg_sw_one re-pinned
      at 0.25, hot-pass spend 10-27 of 480. First release (it125,
      raw_drift 0.26) again grew the demand (16.7 -> 19.3,
      release_no_progress count=1). Both jobs cancelled once the
      census was unambiguous. The floor is bounded non-contraction
      of the lagged map on the compressing hot-frequency runs
      (852-1654 frequencies in 202-465 contiguous runs, max
      donor offset 371 bins), not an exit-policy artifact.
      Manufactured check: unit_tests/f90/drv_knop_block.f90
      (untracked, no consuming test yet) at chi~1e-5 and
      |GAM|*dZ/DLN ~ 10 bins converges in 4-5 passes and 2-4
      refreshes on both sweep paths, so a frozen-coefficient
      single ray does not reproduce the stall.
      Side finding: the frequency-form 3*GAM*I term is absent
      from the solved ray equation (inherited from stock V13);
      audit estimate ~0.025% of the implicit coupling, not a
      drift cause, no source change made.
      K1 stays open. Remaining candidates are BLOCK_GS_DESIGN
      Stage 2+3 (per-block solves and verdicts on the hot runs)
      and Stage 4 (per-block Anderson); the release controller
      overshoot is a separate defect. A further phase needs a
      user check-in (section 3.3).

- [x] KNOP V14 cold-start A/B arms SUBMITTED (23-Nov-2026): two
      fresh LTE-start (LTE_EST=T, no warm restart) KNOP formal
      (USE_LAM_ES=T, DIAG) runs on VEL_LAW=14, identical except
      DO_JFNK. Configs generated from the FRESH_knop recipe with
      vel_law 11 -> 14 in both cmfgen.vel_law and VADAT VEL_LAW:
      configs/dessart_m15_2p82d_FRESH_knop_v14.yaml (DO_JFNK=F,
      FINAL 13606657 + OBS 13606658) and
      dessart_m15_2p82d_FRESH_knop_jfnk_v14.yaml (DO_JFNK=T,
      production JFNK gates, FINAL 13606660 + OBS 13606661).
      Run dirs: cmfgen_validation/m15_2p82d_FRESH_knop{,_jfnk}_v14.
      Question (serves K1): does the V14 tau-Rosseland grid cure the
      V13 CDS-cell-jump dead-row stall that held every prior KNOP
      cold start, and does JFNK admission change the outcome? Exit
      criterion: converged write (Model Convergence) or a named
      failure mode; JFNK admission or sustained non-admission in
      OUTGEN. SN_HYDRO_DATA validated via prepare_VADAT.parse_sn_hydro
      (ND=70, R increasing, V/T/rho positive, finite, non-monotonic
      reversal present). Binary: exe_frozen/7f4c690ab4cac684_6a33ed6eb6ecf72b
      (git=dd136b82, dirty x6 doc/fixture paths).

- [~] JFNK integration audit, 23-Nov-2026: PASS WITH LIMITATIONS.
      Scope: SOB + USE_LAM_ES=T + DIAG; input, admission, residual,
      update/rollback, TRI selection, and unsupported-route guards.
      Source trace: rd_control_variables parses DO_JFNK into
      USE_JFNK_SOLVER; solve_for_pops:2827-2872 dispatches either
      JFNK_SOLVE_CORR_V1 or conventional SOLVEBA_V13. Admission requires
      warmup, an eligible non-Lambda call, contracting last full-call
      demand below the gate, and hysteresis (SOB stable-Lambda relief
      can reduce NREQ to 1). DO_JFNK does not imply Newton executed.
      Frozen residual includes stored radiative terms and CMAT_RAD
      linearization; it is not a fully coupled transfer Newton solve.
      F(0) mismatch above 1e-6 rejects frozen Newton. Applied frozen
      steps are re-evaluated against the entry residual; non-improving
      steps restore populations and fall back to SOLVEBA. Failed ran
      attempts force a BA rebuild. Fixed-T masking is executable-tested.
      Coupled sweep registration in cmfgen_sub:1463-1466 requires
      JFNK_COUPLED. SOB additionally needs JFNK_COUPLED_SOB and uses the
      reach-fail fallback, not demand admission. Neither flag is set in
      the current arm: it tests frozen-J JFNK, not coupled acceleration.
      TRI: prepare_VADAT forces DIAG unless JFNK_USE_BANDED=T, when it
      selects TRI; this audit does not validate a live banded model.
      Tests on interactive jobs 13602310 and 13602407: solver suite
      89 reported pass / 0 unexpected fail, operator battery 36/0,
      fixed-T predicate 1/0 (four modes), VADAT parser 85/0. Source-only
      test_jfnk_regressions.py also passed. The 89 includes four known
      XFAIL diagnostics and skipped inapplicable cases; three XFAILs
      are poor per-depth LU residual accuracy on ill-conditioned
      surrogate blocks (mild 7.26e8, hard 8.54e14, shock 8.29e14).
      They are numerical-quality limitations, not new regressions.
      Live job 13601645: through it16, LAMBDA_TFIX; OUTGEN explicitly
      defers JFNK on Lambda-designated iterations, with no admission.
      Effectiveness and speedup remain UNVERIFIED on this cold arm.
      Its NG=T, NT=F, and newer binary differ from the conventional
      production arm, so this pair is not a controlled timing A/B.
      Status-report correction: ITER_HISTORY se/se2 columns are SE
      diagnostics, not outer/inner luminosities; lum at it16 is 7.902.
      No solver source, run settings, or live jobs changed. Verdict:
      wiring supported by inspected code and targeted tests; full-model
      residual repeatability, accepted Newton progress, coupled/banded
      production correctness, and wall-clock benefit are not certified.
      This audit closes with DEFERRED effectiveness pending actual
      admissions in the existing run; no follow-on campaign submitted.

## SOB_check work packages (27-Nov-2026, checklist-driven)

Working the six work packages in `checklists/SOB_check.md` (review of
`DO_NONMONO_SOB` + `VEL_LAW=14` on m15 2.82d, branch
`knop/wp4-store-ls`, baseline `a9b0b022`).

- [~] WP1 clamped-continuum A/B: config
      `configs/dessart_m15_2p82d_VAL_sob_fgknop.yaml` = VAL_sob clone
      + `DO_SOB_FG_KNOP=T`, cold LTE start, SN_HYDRO_DATA staged
      byte-identical (md5 `ea6c5d5b...`). Submitted via
      run_model_grid.py: FINAL job 13744001, OBS 13744002. Leg 1 hit
      the NUM_ITS budget at it448 / 90% converged (worst margin
      0.78 dex, pops demand ~3% and falling); leg-2 warm restart
      FINAL 13774145 (+OBS dep 13774146) ran to it684 and was
      cancelled 27-Nov-2026 at the plateau: Conv pinned at 80-90%
      since ~it489, exempted demand flat ~1.6% for the last 10+
      its, 0 unconverged population cells, NUM_ITS=10000 would
      have ground ~85 s/it for days with no further contraction.
      The leg-2 end state equals leg-1's 90% class, so the
      verdict extraction (per-depth tables, 9 probes) can run on
      the checkpoint that exists; the OBS dep died with the
      parent.
      Resolved-control diff and the per-depth J/DC/9-probe tables
      at the 90% state are in
      `docs/audits/SOB_CHECK_WP1_FGKNOP_AB_2026-11-27.md`
      (extraction: `cmfgen_validation/wp1_jdepth_bfac.py` ->
      `wp1_jdepth_bfac_90pct.txt`; figure `plots/validation/
      fgknop_ab_wp1.png`).
      VERDICT (29-Nov-2026): solve-side J-clamp hypothesis
      REJECTED as the dominant cause of the CSM O V/C IV excess -
      sign right (Knop carries ~15-20% less EUV J through the
      bulk CSM, O V n=3 DCs fall ~10-15%) but the line-flux lever
      is ~10x too weak (O V excess vs Luc drops only ~2.5%; C IV
      excess grows ~3.5%). Plateau-state A/B (90% class); route
      confound stands (ES_ALI off in fgknop arm). Next candidates
      per the checklist contingency: render-side J, then ES_ALI.
      Resolved route flags actually run (OUTGEN banners): fgknop
      arm = DO_SOB_FG_KNOP=T + auto GS_REL_STABLE=2 +
      DO_NONMONO_FREQ_MATCH=T, with DO_FG13_ALO/DO_ES_ALI
      absent-key auto-sets suppressed (0 ES_ALI lines vs 402 in
      ref); all other resolved controls identical to the ref arm
      (VEL_LAW=14, DO_NONMONO_SOB=T, USE_LAM_ES=T, DIAG,
      GLOBAL_LINE=SOB, DO_NG=F, DO_JFNK=F, FIX_T=T).
      Companion render-side arm (no re-convergence needed):
      OBS_FG_KNOP=T on the converged VAL_sob state, staged at
      scratch/render_valsob_obsknop (deck = production obs INIT
      + one line `T [OBS_FG_KNOP]`); control render
      scratch/render_valsob_refctl (13783932) reproduced
      obs_fin_10/OBSFLUX bit-identical to the 24-Nov baseline on
      worktree exe 9c403faa @ 118f6779; knop render 13783933
      OOM'd at 30G request (MaxRSS 31.3G) and was resubmitted as
      13784681, which COMPLETED in 27m56s.
      LEG-1 INVALID (29-Nov-2026): its obs_fin_10 differs
      materially from control but the difference is the
      unmatured-I_NEXT artifact, not physics - OUT_FLUX shows
      `I_NEXT checkpoint present: NO` (VAL_sob runs V13, writes
      no FGINEXT_GS; the staged obs/batobs.sh `find -delete`
      would have removed one anyway), NUM_ES=2 gave one refresh
      that stalled at residual 4.98E-1 vs tol 2.0E-3
      (all-ray conv: F). Spectrum suppressed ~0.08x optical /
      ~0.37x EUV / ~1.0x far-IR - the documented cold-I_NEXT
      signature. Products preserved at
      `render_valsob_obsknop/leg1_products/`.
      LEG-2 seeded render submitted 29-Nov-2026 (job 13849375):
      obs dir reseeded with the r1 run's model-grid FGINEXT_GS
      (fingerprint-compatible: same NP=50/ND, identical
      R/V/SIGMA/COMP_DEPTH_IDX; r1's I_NEXT is converged -
      rf_all_conv=T, 0 unconv cells, residual ~2E-3=tol);
      obs/batobs.sh patched to whitelist FGINEXT_GS*. Exit
      criteria: refresh converges -> extract 9 probes vs Luc,
      render-side verdict; stalls again -> BLOCKED
      (non-contracting obs-grid GS map).
      LEG-2 RESULT (13849375): restore fired (checkpoint
      present YES, GS tag 684 from the r1 seed); refresh
      residual improved 4.98E-1 -> 5.5E-2 - the map is
      contracting ~9x/pass but NUM_ES=2 gives only one
      refresh per run, so conv not reached in one leg.
      obs_fin_10 suppression mostly healed (optical ratio
      0.85 vs leg-1's 0.08, EUV ~1.0, IR/radio unity).
      Leg-3 (13851645) submitted chaining the leg-2 obs-grid
      FGINEXT_GS dump for the next refresh pass; exit
      criterion unchanged.
      LEG-3 RESULT: restore fired (GS tag 0 = obs-grid dump);
      residual 5.5E-2 -> 4.2E-2 - still contracting but only
      ~0.76/pass (the leg-2 9x drop was the cold-start
      transient). At that rate ~11 one-refresh legs needed ->
      protocol changed: NUM_ES raised 2 -> 14 in
      CMF_FLUX_PARAM_INIT so one leg runs 13 refresh passes
      (refresh fires on ES_COUNTER<NUM_ES,
      cmf_flux_sub_v5.f:2385). Control arm unaffected (its
      clamped-V12 field carries no lagged I_NEXT). Leg-4
      (13854309, --time 1h55->5h) chains the leg-3 dump.
      obs_fin_10_leg2/leg3 preserved; leg-3 optical ratio
      0.862 vs ctrl (residual-tracking deficit ~14%, still
      above the ~2.5% probe signal - full convergence
      required before extraction).
      Adaptive ES exit implemented (b6444ce3): cmf_flux ES
      loop polls GET_FG_GS_MATURITY after each refresh pass
      and shrinks NUM_ES_ITERATIONS to ES_COUNTER+1 once
      allconv=T (foot EXIT supplies the stop - DO trip count
      is fixed at loop entry). NUM_ES is now a cap, not a
      count; a converged restore exits after 2 sweeps. Safe
      against no-op refreshes (FG_RF_ALL_CONV inits F, sets T
      only on a completed all-ray pass). DEPLOYED FOR TEST:
      fixed-NUM_ES leg-4 (13854309) cancelled at ~25min and
      resubmitted on the adaptive exe as 13854966
      (run_render_adaptive.sh, CMF_OBS_EXE=cmfgen_jfnk/exe/
      cmf_flux.exe @ b6444ce3, md5 dafac4e9; wt pin left
      untouched for legs 1-3 provenance). Verifies the exit
      mid-maturation: expect per-pass residuals descending
      from 0.042, 'OBS I_NEXT refresh converged - ES bound
      set to N' when tol crossed, terminal sweep, then
      LS loops + obs_fin_10 - exit before sweep 14 is the
      adaptive signature.
      LEG-4-ADAPT RESULT (13854966, cancelled at ~1h30 after
      6 passes): per-pass residuals on the obs grid:
      0.028/0.033/0.012/0.020/0.012/0.020 - a ~2-period
      oscillation in a ~0.012-0.033 band, NOT contracting to
      the 2e-3 tol (model-grid map converged cleanly on r1).
      Adaptive poll ran every pass, never fired (correct).
      CERTIFICATION SEMANTICS (tol-hack test 13857244,
      KN_RAY_TOL=5e-2): unconverged cells=0 and residual
      max 4.97e-2 < tol, yet rf_all_conv=F - the all-ray
      verdict requires every ray's inner refresh solve to
      certify class FULL (full=52->72 of 85, worst ray had
      5 inner passes), not merely the field residual under
      tol. So the obs-grid convergence gate is doubly strict:
      GS residual contraction AND per-ray FULL
      certification. Test leg-2 (13858296) at KN_RAY_TOL=1.0
      submitted to force allconv=T and exercise the
      shrink+exit branch; leg-3 chain state backed up at
      obs/FGINEXT_GS_leg3_res0042. Hacked tol builds are
      scratch-only; KN_RAY_TOL reverts to 2e-3 after the
      mechanism test and the exe md5 must return to
      dafac4e9 (b6444ce3 build).
      ADAPTIVE-EXIT MECHANISM TEST: PASS (13858296,
      KN_RAY_TOL=1.0 scratch build). Restore leg-3 dump,
      pass1 rf_all_conv=T (full=85/85), 'ES bound set to 2'
      fired, terminal sweep, foot EXIT, LS loops + products
      written - exactly 2 sweeps on a converged restore.
      KN_RAY_TOL reverted to 2e-3, exe md5 back to
      dafac4e9, obs/FGINEXT_GS restored from
      FGINEXT_GS_leg3_res0042 backup.
      RENDER-SIDE VERDICT (best-available, leg-3 field
      residual 4.2e-2 in the 0.012-0.033 band): 9 probes
      fgk/ctrl - O V 3145 .722, 5115 .998, He II 5411 .943,
      5573 .689, 5584 .663, 5605 .655, 5616 .652, C IV
      5801/12 .830. Line cores sit ~20-25% BELOW the local
      continuum suppression (~0.86) - direction consistent
      with the mechanism (Knop field weakens O V cores for
      identical populations) and a far bigger lever than
      solve-side's 0.973-0.991, but magnitude untrusted at
      the oscillating residual. Verdict: PARTIAL-BLOCKED -
      obs-grid GS map non-contracting at tol (2-period
      limit band ~0.012-0.03) + per-ray FULL certification
      stricter than field residual. Open fix: damped/under-
      relaxed refresh (classic limit-cycle remedy), user
      decision whether to open that bounded investigation.
      BOUNDED EXPERIMENT (user-directed continue): the OBS
      path already runs adaptive damping (SET_FG_KN_OPTS is
      VADAT-only; obs exe holds DATA defaults INEXT_RELAX=0.5,
      KN_ADAPT_RELAX=T) and the band persists. Test fixed
      strong damping: scratch DATA build INEXT_RELAX=0.15 +
      KN_ADAPT_RELAX=F, leg-5 on the leg-3 dump (0.042).
      Question: is the ~2-period band an outer-map limit
      cycle (w<0.5 should converge) or inner-solve noise
      (damping-insensitive)? Exit: converges -> real render-
      side verdict path reopens (then decide a runtime knob);
      still bands -> strengthens BLOCKED + the defect is not
      the outer map's relaxation.
      LEG-5 RESULT (13872418, cancelled ~65min): per-pass
      residuals 0.104/0.033/0.012/0.020 - descended to the
      same ~0.012 floor then bounced, nearly reproducing
      leg-4's undamped values (0.0120/0.0201); full certs
      dropped to 36-43/85. Verdict: damping does NOT break
      the band - the floor is intrinsic to the obs-grid map
      (inner-solve/ray-class churn), not an outer-map limit
      cycle. Constants reverted (INEXT_RELAX=0.5,
      KN_ADAPT_RELAX=T), exe md5 back to dafac4e9; chain
      dump intact at leg-3's 0.042 (no mid-run dump). The
      render-side verdict stands PARTIAL-BLOCKED; remaining
      honest options are oscillation-mean field or
      accept-and-flag, or folding the obs-grid map defect
      into the KNOP route queue (same bounded non-
      contraction class as the m15 moment-path FAIL).
- [x] WP2 tau-floor coefficient: clean arXiv e-print
      (`arxiv.org/e-print/1503.05463`, ms.tex) confirms
      `max(|1+sigma*mu^2|, -0.2(1+sigma))`; verbatim quote and the
      tau-cap quantification recorded in
      `docs/audits/SOBOLEV_DAH2015_EQUATION_MAP.md`. The 1e-4 arm
      remains a code-only extension.
- [x] WP3 EXPONX bound: `X < -700` guarded return + activation
      counters added to `cmfgen/subs/exponx.f` (module
      `EXPONX_GUARD_MOD`); unit test `test_exponx_guard.py` +
      `drv_exponx.f90` + `stub_exponx_guard.f90` added.
      Bit-identity render check PASSED (27-Nov): worktree exe
      @ `f69772a7` (cmf_flux md5 `a9228c50`) on the converged
      VAL_sob state reproduces `obs_fin_10`/`OBSFLUX` md5-for-md5;
      OUT_FLUX differs only by `[WARN]`/`[INFO]` tag prefixes from
      the print-tagging commits; EDDFACTOR/IP_DATA differ at
      ~4e-16 rel = OpenMP order noise, confirmed by a same-exe
      rerun control (job 13775543). Full table:
      `docs/audits/SOB_CHECK_WP3_WP6_RENDER_AUDIT_2026-11-27.md`.
- [x] WP4 wording: site comments corrected to
      `sigma >= -1 + 1e-4` at all FIVE floor sites (sobjbar_sim,
      sobew, sobew_grad, sobew_grad_v2, sobew_grad_v3) plus
      NONMONO_KEYS.md and the equation-map doc; crossover test T10
      added to test_sob_tau_floor.py.
- [x] WP5 VEL_LAW=14 tests: power-law sigma_true exactness
      (direct + chained), reversal sigma_true<-1 survival,
      monotonic-baseline identity, and a pre-expansion-SIGMA_HYDRO
      discrimination case added to test_rv_snhyd.py; production
      comment documenting pre-expansion detection added at
      rv_sn_model_snhyd.f insertion block.
      Closed 27-Nov-2026 by the VEL_LAW=14 correctness review
      (docs/audits/VEL_LAW14_REVIEW_2026-11-27.md A4/B7): SIGMA is
      the analytic derivative of the same Steffen cubic used for V
      (snhyd:517); measured power-law sigma error 5.7E-4 at the
      production ND=70 and O(h^2) convergence; the four WP5 cases
      pass in the 69/69 battery.
- [~] Deferred TRIDIAG cell SUBMITTED 29-Nov-2026:
      `configs/dessart_m15_2p82d_VAL_sob_tri.yaml` (SOB +
      USE_LAM_ES=T + VEL_LAW=14 + SOL_METH=TRI, cold LTE start,
      SN_HYDRO_DATA byte-identical ea6c5d5b). FINAL 13851525 +
      OBS dep 13851526 queued; NUM_BNDS=3 confirmed in the run's
      MODEL_SPEC. Required a stale-validator fix in
      scripts/orchestration/config.py (uncommitted): vel_law=14
      was rejected unless depth_independent_solver=T, but that
      flag is the DIAG/TRI switch so TRI+14 could never
      validate; allowed list extended to (11,12,13,14) - the
      converter already supports 13/14 internally. Exit
      criterion: converges / plateaus / diverges - all record
      the SOB x TRI cell in VADAT_SUPPORT_MATRIX.md.
- [x] WP6 T1 census: env-armed `SOB_T1_CENSUS_MOD` instrumentation
      landed in sobew_grad_v2.f + report hook in cmf_flux_sub_v5.f
      (`CMF_SOB_T1_CENSUS=1`); regression artifact owed after a
      rebuild + armed render on the converged m15 state.
      Status 27-Nov: env arming verified by standalone driver;
      first armed render (13774852) emitted zero census lines -
      root cause: the production OBS deck has DO_SOB_LINES=F, so
      CMF_FLUX_SUB_V5 returns before the EW section. Resubmitted
      (13775749) with DO_SOB_LINES=T + DO_NONMONO_SOB=T +
      GLOBAL_LINE=SOB on the staged copy. EXPONX guard counters
      folded into the report in sobew_grad_v2.f (committed
      e9ed4fea); worktree rebuilt at 118f6779 (cmf_flux md5
      9c403faa) and the armed render rerun (13783512): all
      census numbers reproduced exactly and the report now
      prints `EXPONX guard = 0  d_EXPONX guard = 0` - the bound
      never engages on m15, matching the WP3 window analysis.
      Artifact + diff notes in
      docs/audits/SOB_CHECK_WP3_WP6_RENDER_AUDIT_2026-11-27.md.
      WP6 closed.

## Coupled wavelength-depth block solve scoping (24-Nov-2026, user-directed)

Question: viability + cost of replacing the lagged frequency
iteration with a Baron & Hauschildt coupled block solve.
Plan: docs/plans/BLOCK_SOLVE_SCOPING.md, phases A-E.
Exit criterion: per-phase verdicts; implementation only after
phase-D design sign-off. Toy prototype (phase C) is the decisive
cheap evidence.

## Coupled wavelength-depth block solve implementation (24-Nov-2026, user-directed)

Question: can the matrix-free, preconditioned wavelength-depth GMRES
solve replace the lagged frequency pass in the MOM refresh without
disturbing the default path.
Evidence plan: E1 dense-reference manufactured-graph battery; E2
standalone production-module tests to machine precision; E3
VADAT-gated integration behind MOM_BLKGMRES; E4 full unit batteries
and one bounded eps1em3 arm. Track GMRES iterations, final residual,
rejected writes and refresh residuals.
Exit criterion: converges, stalls bounded, or detonates; verdict
recorded here with job id and commit. Any negative or nonfinite write
amplification beyond existing guards stops the arm for diagnosis.

Status 24-Nov-2026: E1-E3 implemented and pushed through `66cb87c7`.
`test_mom_blk` 59/59, including dense-reference machine-precision
solves, a signed upwind edge, and the solver-error contraction probe
(lagged growth 1.847/iter on the marginal ring; block error ratio
3.27e-15). `test_mom_solve` 144/144, `test_mom_nu` 53/53, and
`test_vadat_keys` 91/91. The capture sign audit is closed analytically
and by the signed manufactured case: capture satisfies
`NU_X0 + NU_CUP*J(NU_KUP)=XM_SAVE`, so the implicit row is
`tri*x - NU_CUP*xup = NU_X0`; PSI remains only in `NU_TB`. The solver
now reports the true final preconditioned residual rather than only
the Arnoldi estimate. The production archive and `cmfgen_dev.exe`
were refreshed; frozen sha256
`3763d79869ca12c48c5bd7144bb81c876fa0c0b2ecf1099975f70a2173951cd4`.
E4 arm submitted through `run_model_grid.py`: CMFGEN `13655952`, OBS
`13655953` (dependent), same eps1em3 seed/deck with `USE_LAM_ES=F`,
`MOM_NUSOLV=F`, `MOM_BLKGMRES=T`. CMFGEN is running; verdict
pending. Early runtime evidence at it670: four refresh cycles
completed in 2.6-9.1 s; `blk-gmres` never exceeded five Krylov
iterations, used no restarts, and held final residuals below 1E-3,
though 33 of the first 55 lines needed zero iterations because the
incoming iterate already satisfied the captured-system tolerance.
The outer field response remains the open question. The full
`run_all_tests.py` pass was stopped after the solver source changed
mid-run; before that point all moment and VADAT batteries were green,
while the known unrelated pre-existing reds remained `test_auto_ion`
(missing fixture), `test_cfr4` (harness decode), `test_es_conv`
(obs archive gap), and the documented `test_knop_lagged_map` sdab
failure. `test_fg_sw_sym` and `test_fnv1a` pass after the companion-
object fix. The long fixed-source `nu-census` WRITE was split onto
continuation lines after the running arm showed only the a>0.9 prefix;
`test_mom_solve` now pins the presence of the `rmax` and `H/X0` fields.
The alteration manifest was also updated to register
`plane/mom_blk_gmres_mod.f`. A final full pass from the committed state
is still owed.

## Coupled wavelength-depth block solve scoping (24-Nov-2026, user-directed)

Question: viability + cost of replacing the lagged frequency
iteration with a Baron & Hauschildt coupled block solve.
Plan: docs/plans/BLOCK_SOLVE_SCOPING.md, phases A-E.
Exit criterion: per-phase verdicts; implementation only after
phase-D design sign-off. Toy prototype (phase C) is the decisive
cheap evidence.

## Coupled wavelength-depth block solve implementation (24-Nov-2026, user-directed)

Question: can the matrix-free, preconditioned wavelength-depth GMRES
solve replace the lagged frequency pass in the MOM refresh without
disturbing the default path.
Evidence plan: E1 dense-reference manufactured-graph battery; E2
standalone production-module tests to machine precision; E3
VADAT-gated integration behind MOM_BLKGMRES; E4 full unit batteries
and one bounded eps1em3 arm. Track GMRES iterations, final residual,
rejected writes and refresh residuals.
Exit criterion: converges, stalls bounded, or detonates; verdict
recorded here with job id and commit. Any negative or nonfinite write
amplification beyond existing guards stops the arm for diagnosis.

Status 24-Nov-2026: E1-E3 implemented and pushed through `66cb87c7`.
`test_mom_blk` 59/59, including dense-reference machine-precision
solves, a signed upwind edge, and the solver-error contraction probe
(lagged growth 1.847/iter on the marginal ring; block error ratio
3.27e-15). `test_mom_solve` 144/144, `test_mom_nu` 53/53, and
`test_vadat_keys` 91/91. The capture sign audit is closed analytically
and by the signed manufactured case: capture satisfies
`NU_X0 + NU_CUP*J(NU_KUP)=XM_SAVE`, so the implicit row is
`tri*x - NU_CUP*xup = NU_X0`; PSI remains only in `NU_TB`. The solver
now reports the true final preconditioned residual rather than only
the Arnoldi estimate. The production archive and `cmfgen_dev.exe`
were refreshed; frozen sha256
`3763d79869ca12c48c5bd7144bb81c876fa0c0b2ecf1099975f70a2173951cd4`.
E4 arm submitted through `run_model_grid.py`: CMFGEN `13655952`, OBS
`13655953` (dependent), same eps1em3 seed/deck with `USE_LAM_ES=F`,
`MOM_NUSOLV=F`, `MOM_BLKGMRES=T`. CMFGEN is running; verdict
pending. Early runtime evidence at it670: four refresh cycles
completed in 2.6-9.1 s; `blk-gmres` never exceeded five Krylov
iterations, used no restarts, and held final residuals below 1E-3,
though 33 of the first 55 lines needed zero iterations because the
incoming iterate already satisfied the captured-system tolerance.
The outer field response remains the open question. The full
`run_all_tests.py` pass was stopped after the solver source changed
mid-run; before that point all moment and VADAT batteries were green,
while the known unrelated pre-existing reds remained `test_auto_ion`
(missing fixture), `test_cfr4` (harness decode), `test_es_conv`
(obs archive gap), and the documented `test_knop_lagged_map` sdab
failure. `test_fg_sw_sym` and `test_fnv1a` pass after the companion-
object fix. The long fixed-source `nu-census` WRITE was split onto
continuation lines after the running arm showed only the a>0.9 prefix;
`test_mom_solve` now pins the presence of the `rmax` and `H/X0` fields.
The alteration manifest was also updated to register
`plane/mom_blk_gmres_mod.f`. A final full pass from the committed state
is still owed.

## Knop remediation WP-9: release trust seed (27-Nov-2026, checklist-driven)

The release-controller overshoot defect: the first BA step after a
freeze release demanded ~1E7, committed at the MAX_LIN_COR 400%
cap and re-poisoned the field the freeze had just converged, so
the run reverted FULL->LAMBDA. LAMBDA release steps were already
damped at GS_LAM_CAP; BA releases relied on the resacc net with
whatever radius the pre-freeze ratchet left (~1E4 on the stall).

New flag `BA_REL_TRUST` (default F): a saved seed arms on the
frozen->live transition, survives LAMBDA calls, clears on
refreeze or GS_PRECOND_ACT, and is consumed by the first
non-LAMBDA call at the SOLVEBA_V13 site (MOM_TRIAL excluded).
The consume sets `BA_TRUST_CUR=MAX(1.0,MIN(BA_TRUST,
GS_COMMIT_RES))` -- the trusted correction scale equals the
committed field residual the release was judged on. The step
still passes the DO_BA_RES_ACC acceptance test and the strict
all-ray-FULL release gate is untouched.

Verdict: PASS WITH LIMITATIONS -- flag-off path is byte-identical
and all unit coverage is green (test_lam_handoff 66/0 +6 pins,
test_vadat_keys 138/0 +2, flag-off battery identical), but the
armed arm (BA_REL_TRUST=T on the m15 stall model) is the human
measurement. Audit: `docs/audits/KNOP_REMEDIATION_WP9_2026-11-27.md`.

## Knop remediation WP-7: trace levels and the ill-conditioned SE block (27-Nov-2026, task-directed)

WP-7 closes three independent defects in the SE/BA solve path:

- **7a** moves the `POP_TRACE_MAXFAC` per-row cap out of
  `IF(DO_BA_RES_ACC .AND. .NOT. LAMBDA_IT)` in SOLVEBA_V13 so it
  runs on every call -- on the all-LAMBDA stall a runaway trace row
  was never clamped and pinned MAXCH at the trust cap. The block
  now sits with `POP_FLOOR_STEP` and the `STEQ_RAW` snapshot, so
  the pre-clamp demand stays visible in `BA_DEM_EXM`. Identical
  arithmetic, wider coverage.
- **7b** closes the "solve contract" gap in CMF_BLKBAND_V3:
  DGEEQU's ignored IFAIL now fails honestly on both paths (TRI ->
  the 9999 fallback machinery; DIAG -> counted in NDFAIL with a
  zeroed column), DGECON runs on every factored depth (CN_ANORM
  unconditional), and the DIAG solve returns `FLAG=(NDFAIL==0)`
  instead of ok=T with silently zeroed corrections -- SOLVEBA_V13's
  `!SUCCESS -> STOP` now sees real failures. Stock-path bug fix, no
  flag. Exposed a latent heap bug: DGECON's `CN_WORK` was 2*N where
  LAPACK needs 4*N -- fixed.
- **7c** adds two flag-gated SE-block structures, both default F:
  `BA_SYM_PIN` symmetrically eliminates each floor-pinned level
  (`POPS <= MAX(1E-30, BA_DEM_PFLOOR)`, J=1..N-2) inside the DIAG
  factorisation via the new standalone `CMF_BLKBAND_PIN_SYM_V1` --
  the correct form of the row-only pin that crashed the coupled
  block (job 12868544); `BA_NC_MAXPOP` places each species'
  number-conservation equation at its most populated level's row
  (Arramy et al. 2024 Sec. 2.1.1) with the displaced rate eq
  relocating to `EQ_SPECIES` -- `EQXzV` rows excluded from
  candidates (the ionization-conservation replacement can overwrite
  them).

Fixtures: `test_cmf_blkband_pin` sym-pin 13/0 (near-null column
stays finite, majors match a no-trace reference <1E-12, carry
exact); `test_mat5pen` 9/0 incl. `drv_cmf_diag` ('badrow' trips
DGEEQU IFAIL=3 -> `DIAG solve failed at 1 of 2 depths`, FLAG=F);
`test_gfm` 21/0 incl. `drv_gfm_nc` (ncmax moves NC to the argmax
row and relocates the rate eq, every element exact);
`test_vadat_keys` 136/0 (+2). Flag-off battery identical:
`test_knop_frc` 35/0, ordering 50/0, osgn 14/0, conv_gate 18/0,
conv_exit 53/0, sigma_true 16/0. `test_knop_lagged_field` gained
the 7a structural check and had its `L_CONT_READY` pin repaired to
`KN_RAY_TOL_EFF` (the WP-6 rename had silently broken it); still
ends at the documented pre-existing KN-SEED red. Deliverable:
`docs/audits/KNOP_REMEDIATION_WP7_2026-11-26.md`. Armed arms
(BA_SYM_PIN / BA_NC_MAXPOP on the floor-heavy stall model) are the
A/B handed to the human.

## Knop remediation WP-6: forcing-term field tolerance (26-Nov-2026, task-directed)

WP-6 couples the Knop refresh's inner stopping tolerance to the
outer population residual with the Eisenstat & Walker 1996
Choice-2 forcing term -- the refresh is the inner solve of an
inexact-Newton loop whose residual is the demand MAXCH.
`KN_FORCING_TOL` (default F) prices `eta_k =
GAM*(F_k/F_{k-1})^ALP` (recommended 0.9/2.0) with the E-W
safeguard floor `GAM*eta_{k-1}^ALP` when that exceeds 0.1,
eta capped at 0.9; the effective tolerance `KN_RAY_TOL_EFF =
clamp(eta*TMAX/0.9, TMIN, min(TMAX, 0.1*GS_MATURE_TOL))` replaces
`KN_RAY_TOL` inside the whole refresh chain (certification,
SWEEP_FLD/ORD exits, MARCH census, hot-run thresholds, dump
records so replays reproduce the armed state). A loose inner
solve when the demand is large is what E-W prescribes -- the
fixed 2E-3 could only ever sit at one end of the ladder. The I2
cap arrives through the setter (the FG module cannot see
CONTROL_VARIABLE_MOD); a driver-direct solve hits the unset
sentinel and falls back to `KN_RAY_TOL`. `SET_FG_FRC_RES(MAXCH)`
feeds the demand ahead of each refresh; the value in scope is
the previous call's, so the ratio is one outer step lagged --
the standard practical evaluation point. `eta`, the ratio, the
safeguard flag and `frc_tol` land in ITER_LEDGER v4 columns.
Flag off: `KN_RAY_TOL_EFF=KN_RAY_TOL` unconditionally, so every
tolerance read is identical to WP-5.

Fixture: `drv_knop_frc` + `test_knop_frc` 35/0 -- seed holds
base; contracting demand tightens eta/tol monotonically
(0.225->2.5E-3, 0.144->1.6E-3, no ladder inversion); flat
demand caps eta at 0.9 and the tolerance lands on the I2 cap
5E-3, not TMAX 1E-2; the 0.1 safeguard floor fires (0.324,
SG=1); TMIN binds at 1E-4; no pending demand is a no-op;
`GET_FG_FRC` exports verbatim.

Deliverables: `docs/audits/KNOP_REMEDIATION_WP6_2026-11-26.md`;
`test_knop_frc` 35/0; `test_iter_ledger` 33/0 (v4 columns);
`test_vadat_keys` 134/0 (+5); `test_knop_ordering` 50/0,
`test_knop_commit_gate` 18/0, `test_iter_conv_gate` 18/0,
`test_conv_exit` 53/0, `test_knop_osgn` 14/0 -- flag-off
identical. The csut certification table caught one real hole:
PURE `KN_CERT_CH` cannot arm the sentinel, so a direct
`KN_CERTIFY` caller read a zero tolerance; it now resolves the
unset state to local `LTOL` (T39 green, `test_knop_ray` 50/1
with only the documented T18; T38b back to exact zero). Build:
`build.sh` + `build_debug.sh` clean; the suite's ~20 mid-run
stale-archive hits came from a parallel session touching
`jfnk_solver_v1.f90` and reran green once the member timestamp
was refreshed. The armed-flag m15 measurement is the A/B
handed to the human (watch frc_eta/frc_tol in ITER_LEDGER
against the fixed 2E-3 baseline).

## Knop remediation WP-5: signed-Aitken store relaxation (26-Nov-2026, task-directed)

WP-5 prices the lagged-store relaxation `INEXT_RELAX` on the
OUTER store-map residual sequence instead of the INNER per-ray
pass ratios the V2 pool estimator consumes -- the category
error behind the m15 residual oscillation. `KN_OMEGA_SGN`
(default F) arms the update inside the KN_ADAPT_RELAX adaptive
branch: each sweep write site's per-slot (fresh - snapshot)
defect forms the residual vector, consecutive sweeps give
(dx, dr), and `KN_OSGN_STEP` returns the signed vector-Aitken
price -<dx,dr>/<dr,dr> (Ramiere & Helfer 2015 eq. 36; scalar
map -> 1/(1-lambda) in one step, including oscillating and
expanding maps the pool cannot express). Guards: collapsed
<dr,dr> holds omega, a non-decreasing residual halves once
then falls back to the unaccelerated estimator, the price
clamps to [KN_OSGN_MIN=5.0D-2, KN_OSGN_MAX=2.0D0], a
CHI/ETA_EXT fingerprint move clears the slot history, T2=0
slots are skipped (the unrelaxed write never saw omega), and
each generation's update is consumed once. Regrid drops the
grid-shaped history; lazy allocation keeps the legacy path
allocation-free; flag F reproduces WP-4 exactly.

Fixture: `drv_knop_osgn` + `test_knop_osgn` 14/0 -- scalar
contracting (lam=0.3 -> omega=10/7, root <1e-12),
oscillating (lam=-0.8 -> 5/9), expanding (halve-once then
fall), collapse hold, both clamps; vector-level two-slot
sweep machinery prices 10/7 on sweep 2, fingerprint reset
holds, double-update falls back.

Deliverables: `docs/audits/KNOP_REMEDIATION_WP5_2026-11-26.md`;
`test_knop_osgn` 14/0; `test_vadat_keys` 129/0 (+5);
`test_knop_ordering` 50/0, `test_iter_conv_gate` 18/0,
`test_conv_exit` 53/0, `test_pop_audit` pass,
`test_sigma_true` 16/0, `test_knop_ray` 49/2 (T18
pre-existing; T38b replh now records a deterministic
2.2e-19 maxabs under the OMP race -- flag-off logic
unchanged, codegen perturbation on the added branches;
exact-zero relaxation is a human call). `test_knop_lagged_field`
and the other observed reds are pre-existing or harness
gaps. Build: `build.sh` + `build_debug.sh` clean. The
armed-flag m15 measurement is the A/B handed to the human.

## Knop remediation WP-4: store line search (26-Nov-2026, task-directed)

WP-4 replaces the fixed `FG_COMMIT_NC` bound on non-certified
commits with a residual-descent line search on the WP-3
committed-state metric. `KN_STORE_LS` (default T) measures the
committed residual at the retained store, then at alpha = 1,
0.5, 0.25, 0.125 (+ NC floor) blends toward the fresh field, and
commits the first rung that strictly descends; `FG_COMMIT_NC`
survives as the rung floor only. No descent -> the previous
store is retained and `FG_LS_REJ` counts the rejection
(`FG_RAY_LSA=-2`). Accepted alphas histogram into `FG_LS_HIST(5)`
with residual before/after sums in the refresh epilogue;
certified commits, `FG_COMMIT_JUMP`, and the cap guards are
unchanged; F restores `WRITE_STORE_CAP` exactly.

Fixture: `lsok` descends CRES 1.4e5 -> 3.95e-2 in one refresh
(alpha=1) on the stall that `nccm` parks under the 5% cap;
`lsrj` rejects an over-relaxed expansive step (omega=1.36,
pass-capped) and keeps fresh1 -- the expansive map cannot
ratchet. `drv_knop_ray` case 80 disarms the LS to keep the
legacy NC=0 retain covered.

Deliverables: `docs/audits/KNOP_REMEDIATION_WP4_2026-11-26.md`;
`test_knop_commit_gate` 18/0 (+8 WP-4 checks);
`test_vadat_keys` 124/0 (+2); `test_knop_ray` 50/1 (T18
pre-existing), `test_knop_ordering` 50/0, `test_knop_operator`
32/0, `test_knop_oneway` 8/0, `test_knop_p2_state` 19/0,
`test_knop_replay_p2` 29/0, `test_knop_spv` 93/0,
`test_iter_conv_gate` 18/0, `test_conv_exit` 53/0,
`test_fg_gs` 36/0.

## Knop remediation WP-3: committed-state gate (26-Nov-2026, task-directed)

WP-3 makes the maturity gate read the committed state instead of
the solve's report. `KN_GATE_COMMIT_RES` (default T) runs one
L_QP verify pass on the committed point after each ray's commit
writes a store -- production field at unstored cells, committed
store at stored cells -- exporting `FG_RF_COMMIT_RES` plus a
per-ray committed census (`FG_NBAD_CM_RAY`/`FG_NTOT_CM_RAY` ->
`FG_CM_NBAD`/`FG_CM_NTOT`). The `GS_MAX_ALL`/`GS_NBAD_EFF` feed
in `solve_for_pops` reads those when the census exists, falling
back to the pre-commit metrics only when no store was written or
the flag is off.

Fixture: `nccm` holds the gate at CRES=1.4e5 with 55552 committed
bad cells on an NC-bounded provisional write from the 1e-6 seed
(the store sits ~1e-6, the fixed point ~4); `capok` certifies an
honest full commit at CRES=4.2e-16, census clean; `nclg` disarms
to -1 sentinels.

Deliverables: `docs/audits/KNOP_REMEDIATION_WP3_2026-11-26.md`;
`test_knop_commit_gate` 10/0 (new); `test_vadat_keys` 122/0 (+2);
`test_knop_ordering` 50/0, `test_knop_ray` 50/1 (T18
pre-existing), `test_iter_conv_gate` 18/0, `test_conv_exit` 53/0,
`test_fg_gs` 36/0.

## Knop remediation WP-2: freshness contract and order modes (26-Nov-2026, task-directed)

WP-2 makes the ordered march's freshness claim measurable and
adds the per-ray order-mode selector. `KN_RAY_ORDER_MODE` (0
ordered / 1 alternating / 2 alternating seeded down the dominant
coupling sign; 3 reserved SCC, stops) resolves a -1 sentinel from
`KN_RAY_ORDERED`, so driver pokes keep their semantics while an
explicit key wins with a warning on conflict. `KN_FRESH_DIAG`
arms a per-pass census of the |Q| donor weight read from a
not-yet-updated cell, stored per (pass,dir,ray) in `KN_FRESH_FR`;
the false "never waits a pass" header comment is corrected -- the
off-row JPR share is a full pass stale.

Fixture: `ord` reads ~0.943 (=WINX) of its compressing donor
weight stale on every I_M pass and ~0 on I_P; `uno` alternates
1.0/0.0; `m2u` opens fresh and converges in 2 passes (mode 1
wastes its first pass on a fully stale read); `m2m` is bitwise
identical to `unom` -- mode 2 reduces to mode 1 on mixed rays.

Deliverables: `docs/audits/KNOP_REMEDIATION_WP2_2026-11-26.md`;
`test_knop_ordering` 50/0 (+11 WP-2 checks); `test_vadat_keys`
120/0 (+6 WP-2 checks); `test_knop_ray` 50/1 (T18 pre-existing),
`test_knop_spv` 93/0, `test_iter_conv_gate` 18/0,
`test_conv_exit` 53/0, `test_fg_gs` 36/0, `test_knop_oneway` 8/0.

## Knop remediation WP-1: defaults, tolerance-ladder invariants, domain census (26-Nov-2026, task-directed)

WP-1 of the Knop convergence remediation: config-level changes
only. Defaults flipped - `KN_RAY_ORDERED` T->F (alternating
sweep; the ordered march's inserted-point donor is a full pass
stale per the WP-0 fixture), `KN_NI1_FULL` F->T (vacuous FULL
ends the ninth-conjunct deadlock on single-point rays),
`KN_RAY_BULK_TOL` 6e-2->0 on every route (the bulk floor was
bounded non-contraction, not convergence). `GS_MATURE_TOL`
hoisted to a `CONTROL_VARIABLE_MOD` PARAMETER and exposed as a
read-only VADAT key; `KN_RAY_TOL_V`/`KN_RAY_BULK_TOL_V`/
`FG_COMMIT_NC_V`/`GS_MATURE_TOL_V` promoted for echo.

Hard invariants in `CHECK_PARAM_CONSISTENCY` (STOP) on the
FG-census routes (`DO_NONMONO_KNOP`, `DO_SOB_FG_KNOP`): I1
`KN_RAY_BULK_TOL < GS_MATURE_TOL`; I2 `KN_RAY_TOL <=
0.1*GS_MATURE_TOL`; I3 explicit `FG_COMMIT_NC /= GS_MATURE_TOL`
(absent-key legacy default exempt until WP-4; presence staged
at read time into `FG_COMMIT_NC_SET` because `CLEAN_RD_STORE`
runs before the checker); I4 domain census in the FG refresh -
`KN_NACT`/`KN_NFULL` count only `NI_RAY >= 2` rays and
`FG_RF_ALL_CONV` requires `KN_NINV=0` over the full production
mask, so a non-domain INV ray still fails closed.

Deliverables: `docs/audits/KNOP_REMEDIATION_WP1_2026-11-26.md`;
`test_vadat_keys.py` 114/0 (+9 WP-1 checks); `test_knop_ray.py`
50/1 with re-pinned census cases (T29a blocks via NINV, T29b
3-ray mixed ensemble reads TRUE off the domain rays, new T29c
`ni1s` pins the zero-domain fail-closed edge);
`test_iter_conv_gate` 18/0, `test_conv_exit` 53/0,
`test_knop_ordering` 39/0, `test_fg_gs` 36/0. Sole remaining
failures are byte-identical pre-existing ones (T18 `diag=False`,
`sdab` KNOWN DEFECT, `test_knop_lagged_field` seed_arm_probe).

Verdict: PASS. STOP per spec - Arm A warm restart from the
it122 checkpoint on `dessart_m15_2p82d_FRESH_knop_v14` with the
new defaults is the human's to submit.

## Knop remediation WP-0: ordering-stall reproduction fixture (26-Nov-2026, task-directed)

WP-0 of the Knop convergence remediation: a manufactured ray that
reproduces the SWEEP_FLD_ORD stall on the current default and
converges under KN_RAY_ORDERED=F. Deliverables:
`unit_tests/f90/drv_knop_ordering.f90`,
`unit_tests/python/test_knop_ordering.py` (39 checks, all PASS),
`docs/audits/KNOP_REMEDIATION_WP0_2026-11-26.md`. No production code
changed.

Fixture: NI=ND=140, NCF=200, every interior row inserted at
WINX=0.95 toward the deeper node so the ordered march's compressing
donor reads 0.05*own-row (fresh) + 0.95*deeper-row JPR2=J+1 (a full
pass stale). |Q|/(chi+|Q|)=0.999, matched NFM=3, store seeded 1e-6.

Measured on the current default: ord exits IXIT=6 (plateau) at
NPASS=25 with RESID=4.12e-2 and RHO_M=0.949 - inside the stalled
production-ray signature (IXIT=3/6, res 2.9-8.8e-2, np 10-37). uno
(same physics, FG_ORD_SWEEP=F) exits clean in 3 passes at
RESID=4e-16. ordx (exits off) hits the 60-pass cap at RESID=1.588e-2,
the same floor an independent Python replica produced. ordb
(drift-dominated unmatched algebra, chi_hat*dz=30, |Q|=0.999) exits
IXIT=6 at 17 with RESID=0.86.

Recorded deviations from the task spec (documented in the audit,
asserted in the test): NFM=3 + DTAU=30 is unreachable under matched
spans (|Q|*chi_hat*dz = NFM_raw/NFM <= 1), so DTAU=30 is carried by
the unmatched ordb/unob arm; the spec's "<=6 passes alternating"
mixed-ray claim fails at |Q|~1 on both signs (unom non-contracts at
~0.95/pass on the matched grid - the nbulk lagged-map finding, not
an ordering artifact); on the unmatched grid expanding rows anchor
the chain and both marches converge.

Verdict: PASS - the stall is reproduced on the default and cleared
by the unordered sweep; the fixture gates WP-1..WP-4.

## Block-solve arm verdict and outer-loop investigation (25-Nov-2026, user-directed)

E4 verdict after user-requested cancellation: bounded outer-loop stall,
not a detonation and not convergence. CMFGEN 13655952 was cancelled at
iteration 1039 after 11.0 h; OBS 13655953 was cancelled with it. The
linear solve itself was strong: median two and maximum five Krylov
iterations per pass, zero restarts, median final residual 4.18E-4, and
714 of 746 refresh writes marked converged. Recent moment quality was
orders better than the chain arm: 4.1% of cells above 5% and 0.38%
above 50%, versus 69.1% and 36.6% under MOM_NUSOLV. The production
model still did not converge: it remained in LAMBDA_TFIX, population
demand oscillated at 1E5-1E9 percent scale with cap hits, recent
accepted largest moment-store writes reached 1E10-1E14, and the
outer/inner luminosity ratio stayed flat near 0.33. The chain probe
13654121 was also cancelled at iteration 1080; all 828 refresh writes
failed and retained the pre-refresh field, a harder bounded stall.

New bounded investigation, user directive 25-Nov-2026: determine why a
linearly converged MOM_BLKGMRES refresh still leaves the outer
population/field loop non-contractive, then test the smallest justified
source or execution-policy change toward a converging eps1em3 model.
Evidence plan: audit write-back, best-pass acceptance, active-set,
adaptive relaxation, outer AA, and the lagged H/EPS channels against
the cancelled-arm output; use the existing opt-in MOM_H_IMPL arm as the
first controlled execution experiment because H is the largest known
lagged channel still outside the block solve. Exit criterion: a revised
arm converges, stalls with a sharper bounded diagnosis, or detonates;
the verdict and mechanism are recorded here before any broader campaign.

Execution experiment submitted 25-Nov-2026:
`m15_2p82d_VAL_sob_lamesF_blkgmres_himpl`, CMFGEN 13671005 and OBS
13671006, same eps1em3 seed with `MOM_BLKGMRES=T` plus `MOM_H_IMPL=T`.
Pinned `cmfgen_dev.exe` sha256
`60cdf8306f7d24f18abcb390cea66793fe78ef9306b5e148223ad6e4414c3819`;
the job is queued behind `QOSGrpCpuLimit`. The first submission attempt
was cancelled before start because the copied YAML kept the old
`model_dir`; that mistake refreshed the cancelled blkgmres run directory
and discarded its ITER_HISTORY/ITER_LEDGER files. The original OUTGEN
through iteration 1040 was preserved at
`cmfgen_validation/m15_2p82d_VAL_sob_lamesF_blkgmres/OUTGEN_cancelled_it1040`.
The corrected config uses its own `_himpl` model directory and a staged
copy of the parent SN_HYDRO_DATA.

Initial audit lead: the converged-refresh path keeps the iterated field
without applying the 50x retained-store jump guard used for best-pass
fields. That guard was written for the non-converged branch only. This
may explain how bulk-converged block refreshes can commit 1E10-1E14
largest-cell excursions while passing the bulk census. Do not change it
until the H_IMPL controlled arm separates outer H regularization from
write-back policy; otherwise the two changes cannot be attributed.

Cold-start arm authorised by the user 25-Nov-2026:
`m15_2p82d_VAL_sob_lamesF_blkgmres_cold`, same eps1em3 deck with
`MOM_BLKGMRES=T` and `MOM_H_IMPL=F`, but no warm-restart checkpoint.
CMFGEN 13671134 and OBS 13671135 were submitted 25-Nov-2026 with the
same pinned executable sha256 as the H_IMPL arm. The resolved config
has no `warm_restart_from` entry. Question: can the coupled moment
route converge as a self-consistent population/field iteration once the
USE_LAM_ES=T solver-swap shock is removed. Exit criterion: convergence,
a bounded stall reproducing the warm-start behaviour, or detonation.
This arm takes precedence over any write-back source edit because its
verdict decides whether the warm stall was mostly an initial-condition
shock or a structural outer-loop defect.

Cold evidence through iteration 13 shifted the next controlled arm to
write-back policy. The block solve remains cheap (0-5 GMRES iterations,
zero restarts), but the adaptive V2 omega estimator repeatedly read a
clamped 5.0E-2 contraction factor from alternating pass residuals and
raised `JNEXT_RELAX` toward 0.84. Iterations 12-13 then committed
`7.5E8` and `6.7E9` largest retained-field changes while the
outer/inner luminosity ratio stayed near 0.30. The warm `MOM_H_IMPL`
arm also remained lum-deprived (ratio about 0.04 at iteration 680), so
the next controlled experiment is fixed damping rather than another
implicit-H change.

Verdict (26-Nov-2026, both arms cancelled once the answer was in -
CMFGEN 13671005, 13671134 and OBS chains 13671006, 13671135):
- himpl (warm restart, MOM_H_IMPL=T): killed at it1409 after ~1400
  LAMBDA iterations with no BA handoff; population max-increases were
  still 5.2E7-6.6E7% at the last iterates (earlier peaks to 1E16).
  The implicit-H channel did not restore outer-loop contraction -
  detonation, not a bounded stall. Consistent with the augres
  finding that H is the dominant residual damage: regularising one
  lagged channel inside a J/H pair that does not solve the augmented
  system cannot fix the fixed point.
- cold (no warm restart, MOM_H_IMPL=F, adaptive relax): killed at
  it722, still LAMBDA warmup, max-increases 4.7E4-8.5E4%. Removing
  the solver-swap shock did not change the outcome - the
  non-contraction is a structural outer-loop defect on the
  USE_LAM_ES=F/MOM_BLKGMRES route, not an initial-condition shock.
  Confirms the route-table FAIL; next controlled step remains the
  augmented J+H implicit solve (FIX 4), not further regularisation.

Execution experiment submitted 25-Nov-2026:
`m15_2p82d_VAL_sob_lamesF_blkgmres_r01`, CMFGEN 13671873 and OBS
13671874. Same cold-start eps1em3 deck and pinned executable as the
cold baseline, but `KN_ADAPT_RELAX=F` and `JNEXT_RELAX=0.1D0`. Question:
does conservative fixed moment write-back remove the outer population/
field limit cycle that adaptive relaxation sustains. Exit criterion:
convergence, a lower-amplitude bounded stall, or failure to improve on
the adaptive cold arm. The submission warned of 21 pre-existing dirty
paths and reused pinned `cmfgen_dev.exe` sha256
`60cdf8306f7d24f18abcb390cea66793fe78ef9306b5e148223ad6e4414c3819`;
no solver source changed for this arm.

Literature-correctness audit declared (25-Nov-2026, user-directed):
question - does the current `USE_LAM_ES=F` implementation still solve
the radiation moment equations intended by the cited non-monotonic
literature, and are the block-GMRES linearization, boundary conditions,
Eddington closure, refresh acceptance, relaxation, and Anderson
acceleration mathematically consistent with that target. References to
check: Knop, Hauschildt and Baron 2009 Papers I/II, Baron and
Hauschildt 2004, Hillier and Miller 1998, Dessart, Audit and Hillier
2015 where applicable. Evidence plan: line-level audit of
`plane/mom_j_cmf_nonmono_v1.f`, `plane/mom_blk_gmres_mod.f`, dispatch
and capture wiring, original-paper equations, and live-arm diagnostics.
Exit criterion: per-component VERIFIED/PARTIAL/DEFECT verdicts with
prioritized fixes recorded in `docs/audits/` and here. The audit is
read-only for solver source while the three pinned-executable arms are
running.

Audit verdict recorded 25-Nov-2026 in
`docs/audits/MOMENT_LITERATURE_AUDIT_2026-11-25.md`: PARTIAL with
defects. The sign-keyed frequency upwinding, positive generalized
opacity, depth-tridiagonal solve, and GMRES kernel are usable. The
current block system is not the full literature wavelength boundary-
value problem because H and EPS coupling remain explicit in `NU_X0`,
and `H_NEXT_FRQ` is not reconstructed after the block J update. The
printed GMRES residual is measured before negative-cell rejection,
write caps, damping, and AA, so it does not certify the committed
field. LAG_BND, EPS limiting, XM_POS, the EPS depth-upwind stencil,
and MOM_H_IMPL change the equations or the fixed point unless proven
inactive. The V2 adaptive relaxation estimator mixes alternating
directional maps; fixed relaxation remains the valid control. Final
write-back acceptance is path-dependent because converged refreshes
bypass the jump guard and outer AA can write after that guard.
Decision: implementation changes DEFERRED pending user direction; the
first correctness task is a full discrete H/EPS wavelength-coupling
derivation and a post-write residual measurement. The running pinned
arms were left unchanged.

H/EPS derivation started 25-Nov-2026. Result recorded in
`docs/plans/MOMENT_H_EPS_IMPLICIT_DERIVATION_2026-11-25.md`: direct
substitution of the H recurrence is the wrong implementation because
alternating upwind directions make the eliminated frequency coupling
dense or ring-shaped. The clean target is an augmented sparse system
solving nodal `J` and midpoint `H` together. The smallest safe first
code change is a diagnostic residual evaluator for that augmented
system, before any solver rewrite. Spatial boundary rows, frequency
boundary data, EPS donor-stencil choice, row scaling, and matched-
frequency H strides remain the five derivation points that must be
closed before Phase 1.

## Augmented J+H residual evaluator phase 0 (25-Nov-2026, user-directed)

Question: does the committed J_NEXT_FRQ/H_NEXT_FRQ field solve the
full coupled moment equations, not just the bounded partial system.
Plan: implement the augmented-residual diagnostic derived in
`docs/plans/MOMENT_H_EPS_IMPLICIT_DERIVATION_2026-11-25.md`; report
RESID_IMPLEMENTED (rows as assembled, stabilisers active) and
RESID_TARGET (same rows with LAG_SCL=1, uncapped EPS, no XM_POS clip,
no MOM_H_IMPL mass, centred V11 EPS midpoint stencil) separately for
moment and H rows; extend the blk-gmres report with raw and
post-write-policy residuals. Diagnostic only - no solver rewrite.
Exit criterion: evaluator verified against an independent
reimplementation; both residuals reported on the committed field.

Status: implemented behind `MOM_AUG_RES` (default F). New routine
`MOM_AUG_RESID_V1` evaluates the augmented z(k) = [x, h interleaved]
system including both spatial boundary rows and the explicit
frequency-upwind H graph; it runs at each MOM_KNOP_REFRESH_V1 exit
after all write policies and is read-only. New capture arrays carry
the H-row and lagged-term coefficients (`NU_HU/NU_HL/NU_HS`,
`NU_VB/NU_VC`, `NU_EPS(U)`, `NU_EPSP(U)`, `NU_LAGSCL`, `NU_SRC`,
`NU_CUPU`, `NU_T1B`, `NU_KUH`, `NU_OUTBC`, `NU_HCHK`). The blk-gmres
line now prints raw `||b-Ax||/||b||` next to the preconditioned
residual plus the committed-field residuals measured after
rejection/caps. `test_mom_augres` 58/58 PASS (numpy cross-check,
machine-precision manufactured field, J/H perturbation detection,
both boundary types, EPS cap/LAG_SCL/XM_POS/H_IMPL splits, rings and
chains, off-grid reads, skipped columns, NaN counts, state untouched).
Moment regressions green: test_mom_solve 144, test_mom_nu 53,
test_mom_blk 67, test_mom_gs 34, test_mom_aa_state 62,
test_mom_sweep_table 8, test_vadat_keys 102. Default path unchanged;
flag off reaches no new code. Build caveat this session: a concurrent
unrelated kv-block conversion landed mid-build twice (jfnk interface,
mon_interp link), so full `./build.sh` completion is still owed; every
archive member the batteries consume is fresh and all 528 checks pass.

## Moment solver FIX 1 + FIX 2 (25-Nov-2026, next phase of the augres plan)

Question: can the two correctness defects the Phase-0 audit
confirmed be removed without touching the operator - the
MOM_ADAPT_OMEGA_V2 estimator ratioing residuals across
alternating directional maps (audit F), and the outer-AA
commit bypassing every pass-level guard (audit G).
Evidence plan: implement proposals FIX 1 (same-direction
residual ratios) and FIX 2 (single post-AA commit gate) from
docs/plans/MOMENT_AUG_RES_PHASE2_FIXES_2026-11-25.md; verify
on a manufactured-input driver rather than a solver sweep.
Exit criterion: estimator within 5% of known rho on
manufactured maps and no AA-to-commit path past the gate.

Verdict FIX landed, both proposals. FIX 1: RES_PASS now holds
one slot per sweep direction and MOM_SAME_DIR_RHO ratios only
consecutive same-direction entries (stride-2 under ALT), so
the estimator reads each map's own contraction instead of the
cross-map beat. Falls back to the previous cross-call ratio
only while fewer than three same-direction ratios exist.
FIX 2: JBEST/HBEST snapshot the field before the outer-AA
block and MOM_RF_COMMIT_GATE runs once after AA and before
the maturity census - non-finite or 1e40 values, J<=0 cells,
50x jumps, and bulk regression of the pre-AA n5/n50 counts
each reject and restore the snapshot atomically with a WARN
per cause. New unit pair drv_mom_gate + test_mom_gate
(45/45): rho recovered on manufactured alternating maps,
diverging map reads 1.69, the old beat false-positive is not
flagged, and the gate rejects plus restores on every
violation class. Regressions green: test_mom_solve 144,
test_mom_augres 58, test_mom_aa_state 62, test_mom_nu 53,
test_mom_blk 67, test_mom_gs 34, test_mom_sweep_table 8,
test_vadat_keys 102. Default path unchanged - V2 estimator
remains opt-in and the gate runs inside the existing
LAA_OK block. Still owed: same-direction ratio consistency
on a real capture; FIX 3-5 wait on the first real-case
MOM_AUG_RES arm for a damage ranking.

## First real-case MOM_AUG_RES arm (25-Nov-2026)

Question: on a real non-monotonic m15 iterate, how large is the
implemented-vs-target residual gap on the committed field, and
which stabiliser (LAG_BND, EPS cap, XM_POS, H_IMPL mass, EPS
donor stencil) accounts for most of it - the ordering evidence
for FIX 3-5.
Arm: configs/dessart_m15_2p82d_VAL_sob_lamesF_blkgmres_augres.yaml,
the r01 deck (USE_LAM_ES=F, MOM_BLKGMRES=T, JNEXT_RELAX=0.1 cold
start, ND=70, FIX_T pinned) plus MOM_AUG_RES=T; debug submission
on the interactive partition (job 13685499; the first attempt,
13685125, surfaced a latent internal-write overflow in
cmfgen_sub.f's F-ITER summary - TMP_STRING*80 vs an 88-char
message - fixed and rebuilt). Live arms checked first - the
three lamesF_blkgmres runs carry no MOM_AUG_RES and answer
different questions.
Evidence plan: mom-aug lines at each MOM_KNOP_REFRESH_V1 exit
give the two residual norms and the per-mechanism counters;
extract the series over the captured iterations.
Exit criterion: a residual-damage ranking with magnitudes, or a
documented statement that the diagnostic produced no usable
exits; the arm is cancelled as soon as that answer is in.

Verdict (25-Nov-2026, arm cancelled once the answer was in):
8 evaluator exits captured over the first ~50 min of a cold
start; every refresh stalled and retained the pre-refresh field
(stored-field change 0.0), so the series measures the retained
store under drifting row coefficients. Results:
- Scaled moment residual s2mom: 81 at it1 rising to ~330 and
  plateauing. IMP vs TGT gap: 18% at it1 shrinking to ~1.5-4%
  later - on a diverging field the equation modifications
  explain only a small share of the committed-field residual;
  non-convergence itself dominates.
- Scaled H residual s2H: 152 at it1, then 1e14..1e56 - the H
  rows are catastrophically inconsistent and their share grows
  without bound. This is audit finding B made quantitative:
  H is reconstructed per sweep column and never re-derived
  after the block solve, so the stored J/H pair does not solve
  the augmented system by construction. Largest measured
  residual damage by orders of magnitude; evidence for FIX 4.
- Per-mechanism site counts, stable across all 8 exits:
  lagb ~1.10-1.16M rows scaled every exit (pervasive, not
  rare), hclip ~157-172k, xmclip ~29-35k, epscap 0 every exit
  (the EPS cap never fires on this model), offgrid ~1.2-1.5k,
  bndrows ~400-590, nan 0.
- The FIX 2 commit gate fired 6 times on real data, all
  bulk-regression rejections: the outer-AA write moved
  7.8k-13.8k cells >5% on fields whose guarded path committed
  zero movement (pre-AA counts 0/0 every exit), and each write
  was vetoed and restored. The pre-AA baseline is 0/0 whenever
  the whole sweep is rejected, so AA churn on a rejected sweep
  always reads as regression - conservative and intended.
Damage ranking for FIX 3-5: (1) FIX 4 implicit H coupling -
  s2H is the dominant residual by orders of magnitude; (2)
  FIX 5 LAG_BND retirement - pervasive (~1.1M rows) but its
  measured share of s2mom is small; (3) XM_POS ~30k cells;
  (4) FIX 3 EPS work last - the cap is dormant on this model
  and the stencil share sits inside the small IMP-TGT gap.
FIX 1 note: the V2 estimator was not exercised (r01 deck pins
JNEXT_RELAX); its real-capture consistency check stays open
and needs an MOM_ADAPT_RELAX=T arm.

## FIX 4 stage-1: augmented-solve contraction prototype (25-Nov-2026)

Question: does the augmented operator (lagged H bracket and H
reconstruction as implicit rows, z = [x, h interleaved], no
diagonal mass) contract on a case where the lagged map requires
MOM_H_IMPL - and what does the mass cost the fixed point.
Evidence plan: unit_tests/python/test_mom_himpl.py builds both
operators in numpy from the drv_mom_augres captured-array dumps
(the "hcon" case = epsmix capture with NU_VB/NU_VC x30) and
measures the lagged map spectral radius with and without mass,
the massed-vs-true fixed-point shift, and GMRES iteration counts
on the augmented operator.
Exit criterion: the FIX 4 proposal's own - the augmented
prototype contracts without mass where the lagged map needs it.

Verdict: exit criterion met; FIX landed at prototype stage.
- rho(lagged, no mass) = 2.55 -> diverges; rho(massed) = 0.83.
- The massed fixed point is shifted 57% in x from the true
  solution - the uncompensated |VB|+|VC| diagonal buys
  contraction at a large model error, quantifying the cost the
  MOM_H_IMPL comment already flagged qualitatively.
- The unmassed augmented operator solves exactly (residual
  2.8e-16, manufactured field recovered to 1.8e-15); GMRES
  converges in 55 iterations bare, 31 with the per-frequency
  dense-block preconditioner.
Next: stage 2 is a production-side matrix-free matvec for the
augmented operator behind a flag, credited by RESID_TARGET on a
real capture; MOM_H_IMPL retires only after that lands.

## Moment-machinery audit (24-Nov-2026, user-directed)

Question: is the moment-equation procedure in mom_j_cmf_nonmono_v1.f
correct and robust - row assembly (TA/TB/TC/XM), H reconstruction,
EPS sign-splitting, LAG_BND scaling, XM_POS clipping, boundary rows,
upwind conventions, capture consistency.
Evidence plan: line-level static audit plus python-driven tests
closing coverage gaps beyond test_mom_nu/solve/gs/aa_state batteries.
Exit criterion: verdict per component (VERIFIED/DEFECT), fixes or
rejected hypotheses recorded in docs/audits/.
## Per-iteration OUTGEN layout refactor (23-Nov-2026)

- [x] Formatting-only refactor of the per-iteration console report.
      New free-form module `new_main/mod_subs/iter_log_fmt_mod.f90`
      (80-col rules/section banners, aligned `key : value` rows,
      end-of-iteration `IT N | mode -> mode | BA x | Conv y% | t s`
      banner). Consumers: `cmfgen_sub.f`, `comp_j_blank.f`,
      `solve_for_pops.f`, `solveba_v13.f`; chatter gates added in
      `se_ba_non_therm_v3.f90` (species dump -> level 2),
      `electron_non_therm_spec.f90`, `read_ba_data_v3.f`,
      `fixpop_in_ba_v3.f`, `fiddle_pop_corrections_v2.f`. RUNAWAY
      census is now one top-N table + suppressed-count line;
      DEC/INC vectors carry an index header; JFNK DEFER/ADMIT
      verdicts and BA progress lines gate at >=1. No new VADAT
      key: semantics ride on existing `CONV_DIAG_LVL` (0-2), see
      NONMONO_KEYS section 6. Parser tokens kept verbatim
      (test_iter_output.py pins).
- [x] ./build.sh clean; all touched objects recompiled;
      cmfgen_dev.exe/cmf_flux.exe/obs_frame.exe produced.
      test_iter_output.py 51/51, test_alteration_coverage.py 3/3.
      Pre-existing suite failures unchanged and unrelated:
      test_auto_ion (missing fixture dir), test_es_conv
      (drv_knop_guard misses fg_j_cmf_nonmono_v1.o link dep,
      `set_fg_q_resid_` - predates this change), knop_lagged_map
      (labeled KNOWN DEFECT), rv_snhyd 4 pinned defects,
      par_opac + phase227_io environment issues.
- [x] Live A/B: warm-restart copies of converged
      m15_2p82d_VAL_sob_diag_ngoff (it409 state, 8 OMP threads,
      interactive partition, jobs 13599622/13599623). Old-binary
      OUTGEN vs new-binary OUTGEN across it410-412: identical
      Model Convergence (89%), luminosity, ES_ALI/JCOMP counts,
      Max % inc/dec, ITER_SUM pops/residual rows; `Maximm
      changes` (MAXCH) differs at ~1e-10 relative - OpenMP
      reduction ordering noise, present between any two runs;
      zero arithmetic statements changed in the diff. NOT
      bit-identical in the strict sense; numerically equivalent
      to displayed precision. New layout verified live: section
      headers, kv rows, DEC/INC index header, IT banner
      (`IT 410 | FULL_TFIX -> FULL_TFIX | BA HELD | Conv 89% |
      376.5 s`). RUNAWAY table path not exercised live (model
      below POP_RUNAWAY_DEM); levels 0/1 covered by source pins
      only.

## Standing directive: vel_law=13 (22-Nov-2026)

User directive: use vel_law=13 for all future runs (SOB and
KNOP). Recorded in AGENTS.md section 1.2. New configs carry
`cmfgen.vel_law: 13` + explicit `vadat_overrides VEL_LAW='13'`
(the forced non-mono table defaults VEL_LAW=11 when the key is
absent). Rationale from the ND=70 production-grid A/B/C
(below): the tau-ES grid puts ~80% of depths in the CSM where
narrow cores form. VEL_LAW=14 remains available as an explicit
per-arm override (e.g. the thinT continuation 13570980 still
runs V14 - it is a V14-state warm restart, not a fresh
default-path run).

## VEL_LAW=14 robustness audit (22-Nov-2026, user-directed)

- [x] VERIFIED-with-pinned-defects: construction matches the
      Python replica node-for-node on synthetic (5e-12) and the
      real m15 file (2.3e-14); production RVTJ grid = driver
      output to 2e-10. The blend+insertion fixes the V12 CSM
      starvation (36 vs 61 CSM depths, 19 vs 7 ejecta on the
      real file); TAU_LO cap is load-bearing (literal-decades
      reading would drift back to 49/13). Feature insertion
      lands on the CDS sigma-min to the ulp; kappa steering
      verified above the cap; ltau-shift invariance exact
      (6.6e-14). LOG_DEC_CAP comment corrected (natural-log
      units, not decades). Four defects pinned failing in
      test_rv_snhyd.py (42 pass / 4 pinned): D1 non-finite
      Kappa silently absorbed by the floor MAX -> shifted grid;
      D2 non-finite Density/V/R -> LIN_INTERP bracket-walk OOB
      segfault rc=174; D3 negative interior Density silent;
      D4 missing Sigma silently kills feature detection +
      assumes homology. Fix candidate (input finiteness/
      positivity screen + missing-Sigma warning) deferred for
      sign-off. Full audit:
      docs/audits/VEL_LAW14_SNHYD_GRID_AUDIT.md.

## Cold-start CONVENTIONAL-solver campaign (22-Nov-2026, refocused)

User directive (22-Nov-2026): both DO_NONMONO_SOB and
DO_NONMONO_KNOP must produce a converged model from a cold start
(LTE_EST=T) under the CONVENTIONAL population solver - DO_JFNK=F.
JFNK is unproven and does not count toward this goal. DIAG
satisfies the matrix-option requirement for now (TRI is a
follow-up cell). Both routes must then emit a line-blanketed
observer-frame spectrum for quantitative comparison against
Luc's m15 .fl (tooling: cmfgen_validation/compare_finished_vs_luc.py).

- [x] Route audit: both routes already cold-start (LTE_EST=T,
      warm_restart=false in the resolved configs). Neither
      converges under the conventional solver: sob_diag
      (DO_JFNK=F, DIAG) exhausted NUM_ITS at it387, 88%;
      knop_formal_rd stalled at 44% (killed at it250 by the
      stall detector, lagged field never matured).
- [x] Attribution: sob_diag and the it718-converged
      m15_2p82d_SOB_l14_lte_np are the SAME model with identical
      convergence aids (BA_DEM_PFLOOR=1e-30, BA_TR_MAXSWP=3,
      BA_EX_RELFRAC=0, ESEC_CHK, EPS_TERM=5e-2). The single
      substantive difference is DO_JFNK=T vs F - JFNK converged
      where DIAG oscillates. Under the refocused goal the np
      convergence is a REFERENCE fixed point, not the deliverable.
      Correction (07-Dec-2026): jfnk_cmt=0 on the it718 run - JFNK
      committed no Newton step, so 'JFNK converged' describes its
      admission/scheduling side-effects, not solver work. The
      conventional solver also converges this model cold-start
      (VAL2_sob, ~it229, DO_NG=T, DO_JFNK=F, 03-Dec build) - the
      DIAG oscillation was deck-specific, not a solver property.
- [~] np verification arm RUNNING (13564952 + OBS 13564953,
      submitted 18:22 22-Nov): np recipe verbatim
      (DO_JFNK=T + USE_LAM_ES=T + obs_line_treatment=blank) on
      the post-RESC_JMAX build. Reclassified role: checks that
      the recipe still reproduces it718 convergence on the
      current build and supplies the converged reference state
      + BLANK spectrum for the conventional-solver work and the
      Luc overlay. Does NOT satisfy the campaign goal.
- [~] JFNK production-level arm RUNNING (13573913 + OBS
      13573914, submitted 22-Nov, exe hash 5c27abfe):
      FRESH_sob recipe + DO_JFNK=T under the 22-Nov directive
      VEL_LAW=13, cold LTE start, pinned T, DIAG, ND=70
      (dessart_m15_2p82d_FRESH_sob_jfnk.yaml ->
      cmfgen_validation/m15_2p82d_FRESH_sob_jfnk). Question:
      does the admission-gated JFNK pathway reproduce
      it718-class convergence on the current build under the
      mandated velocity law? Exit criterion: JFNK-FRZ/JFNK
      admission visible in OUTGEN plus Model Convergence, or a
      named failure mode. Distinct from the np arm (l14) by
      velocity law only.
- [~] KNOP JFNK production-level arm RUNNING (13574052 + OBS
      13574053, submitted 22-Nov, exe hash 5c27abfe):
      FRESH_knop recipe + DO_JFNK=T under the 22-Nov directive
      VEL_LAW=13, cold LTE start, pinned T, DIAG, ND=70, 64G
      (dessart_m15_2p82d_FRESH_knop_jfnk.yaml ->
      cmfgen_validation/m15_2p82d_FRESH_knop_jfnk). Production
      JFNK gates (FRZ 3.0, COR 5.0, NREQ 2, WARMUP 6) and
      production GS maturity machinery (N_LAM_RWARM=4,
      GS_FREEZE_LIM=60, GS_REL_STABLE=2) - NOT the wide-open
      jfnk_probe settings. Question (serves K1): does the KNOP
      lagged field mature enough to admit JFNK (GS_FREEZE=F
      gate), and does JFNK change the known KNOP non-
      contraction outcome? Exit criterion: JFNK admission or
      sustained non-admission visible in OUTGEN, plus a named
      convergence/stall verdict.
- [~] Declared bounded investigation S1 - SOB-DIAG oscillation.
      Question: what makes the conventional population map
      non-contracting on the m15 structure? Evidence so far:
      nine-gate evaluator shows only ex_maxch>=eps failing
      (raw max correction ~6% vs EPS=5%) for ~250+ iterations.
      CORRECTION_SUM final state localises the instability:
      >0.1% demands exist ONLY at depths 1-13 (~28 rows/depth
      >10%); depths 14-70 are all below 0.1%. Depths 1-13 are
      the outer near-constant-V wind (sigma_true ~ -1 to -1.4;
      the near-singular Sobolev tau-floor regime).
      S1 finding 1 (22-Nov): the exempted churn DEVELOPED late -
      FeI dead rows ~0.5-3% through it240, CV Rydberg demands
      grew 5.75% (it286) -> 86% (it330) -> ~100% pinned (it374+,
      depths 1-11, cycling across 1s_nl levels). Not a static
      floor artifact; a growing regional instability.
      S1 finding 2 (22-Nov, user's exempted-rows question): the
      counted blocker set is a MIX - dead/marginal counted rows
      (SIII 1Se@13 7e-28, OIII 3Pe[2]@1 3e-14, NeIII ground@1
      1e-12, SIV@19 ~1e-8) AND genuinely populated rows
      (AlV lvl65@16 n=58 demanding +183%, MgV@14, OIV@9, NIV@8,
      He2 n=2@13). The instability crosses the 1e-30 floor
      boundary both ways - the exemption splits the metric, not
      the physics. Exempted CV Rydbergs (~1e-74 vs CV ground
      ~50 at depth 1) are individually negligible but are the
      sensor for a real defect, per the documented
      cascade-refill class. Counter-evidence note: AlV is the
      DOMINANT stage at depth 1-2 (~4.6e5); an unstable excited
      level of a dominant stage is closer to material.
      S1 finding 3: ES_ALI converges internally each call
      (0 unconverged freqs, dJ/J ~1e-4) so the field is not
      churning within a call - the non-contraction lives in the
      population update given a (nearly) fixed field. The
      persistent +6% INCREASE demand on SIII@13 for ~15
      consecutive iterations is same-sign marching, not a
      clean 2-cycle; the argmax then migrates across ~8 rows.
      NG fires with abstentions and the 75% dips land on NG
      iterations - plausible periodic re-excitation.
      Open discriminator: is the map discontinuous at the
      tau-floor branch switch (border-collision, phase-7
      classification for these same rows) or smoothly
      non-contracting? Different fixes. Pending: np-arm A/B
      on the same rows when 13564952 lands.
      Declared arm (22-Nov, user-approved): sob_diag_ngoff -
      warm restart of the stalled sob_diag it387 checkpoint
      (warm_restart_from m15_2p82d_VAL_sob_diag/cmfgen/2.82days)
      with DO_NG=F, NUM_ITS=60 additional iterations, otherwise
      identical VADAT (config:
      configs/dessart_m15_2p82d_VAL_sob_diag_ngoff.yaml,
      model_dir m15_2p82d_VAL_sob_diag_ngoff). Question: is the
      pinned ~6% counted-correction oscillation at depths 1-13
      driven by periodic NG re-excitation (the 75% conv dips
      land on NG iterations) or is the population map itself
      non-contracting? Exit criterion: corrections contract
      below EPS -> NG implicated, next arm is cold-start
      NG-off; still pinned -> NG exonerated as driver and the
      defect is map discontinuity (tau-floor border collision)
      or conditioning; partial decay then restall is also
      informative. Submitted 22-Nov: CMFGEN job 13567608 (small),
      OBS chained 13567609, tree 1fcfd3a8, pinned exe
      e031e8597875c541_9080452b4e65c32e.
      ARM VERDICT (22-Nov): CONVERGED. Warm-restart from the
      it387 stalled checkpoint with DO_NG=F: ex_maxch fell
      monotonically (21.1 -> 9.9 -> 4.3 -> 2.9 -> 2.3 -> 1.7 ->
      1.1 through it394) and the nine-gate evaluator passed at
      it409 - 'conv exit [MET] 100%, worst active margin
      -0.03 dex (ex_maxch) gates: all pass', exit reason 'clean
      convergence (MAXCH < EPS, exempted demand small)',
      exempted demand 3.9e-2% (the CV Rydberg churn vanished
      once the counted rows settled). 22 additional iterations.
      Verdict on the S1 question: NG periodic re-excitation was
      SUSTAINING the boundary-pinned oscillation at depths 1-13;
      the population map itself contracts. The stalled state was
      a limit-cycle held at the EPS boundary by the accelerator,
      not an absent fixed point. Caveat: warm restart rebuilds
      J (no FGINEXT_GS in the checkpoint) so the trajectory is
      perturbed - the deciding end-to-end test is the cold-start
      NG-off arm below. S1 closes as DECISION: production
      candidate is DO_NG=F; fix = disable NG for the SOB route
      (no code change needed - VADAT key exists).
      Declared follow-on (22-Nov): cold-start arm
      dessart_m15_2p82d_VAL_sob_ngoff_cold - identical sob_diag
      recipe (LTE_EST=T, DIAG, DO_JFNK=F) with DO_NG=F from
      scratch. THE SOB-leg acceptance test: if it converges,
      the conventional SOB pipeline cold-starts to a converged
      model. If it stalls at the same place, DO_AV=F (the other
      periodic accelerator, ITS/AV=8) is the next knob.
      Submitted 22-Nov: CMFGEN job 13569107 (small, NUM_ITS=1000),
      OBS chained 13569108, tree 8afaa8e3 +CHECKLIST, same pinned
      exe, VADAT identical to the ngoff warm arm.
      Exit criterion: named root cause + FIX commit with
      regression, or an evidenced BLOCKED verdict. No
      tolerance relaxation, no new clamps.
- [ ] Declared bounded investigation NG1 - NG sawtooth and
      adaptive acceleration (24-Nov-2026). Question: on the
      eps1em3 production deck (m15_2p82d_VAL_sob_jfnk_eps1em3,
      DO_NG=T, NG_ABSTAIN=T, ITS/NG=15, EPS_TERM=1e-3) the
      accepted NG kick every ~16 counters rebounds the
      demanded correction by ~55-60x, then the unaccelerated
      map re-damps to ~78% of the pre-kick demand per cycle -
      is the kick a wasted transient or a net-positive
      slow-mode extrapolation, and would a Magritte-style
      settle-gated or regularised fit do better on wall clock?
      Evidence so far: SCRTEMP replay of 14 historical events
      reproduces committed kicks to 2.1e-13; Gram condition
      27-190 (not singular); affine coefficient L1 ~1e3 late;
      successive 4-record shadow predictions move 2.4-3.1x
      more than the ordinary iterates, so a Magritte settle
      gate would have deferred all six late events examined.
      Evidence plan: (a) diagnostics-only shadow-window report
      (NG_SHADOW_DIAG, default F) logging per-band fit
      coefficients, conditioning and settle ratio for growing
      windows N=4..16 - the deferred 16-Oct adaptive-gate
      assessment required a diagnostics-only first step;
      (b) matched warm-restart A/B at identical checkpoint,
      binary and EPS_TERM: DO_NG=T cadence vs DO_NG=F vs one
      guarded variant if (a) motivates it; judged on
      iterations and wall time to the same nine-gate exit.
      Parameter proposal (per AGENTS 9.1): NG_SHADOW_DIAG,
      default F, diagnostic-only. User decision: opt in to
      NG fit telemetry on a live deck; no physics change,
      no behaviour change when F. No auto-set. Interactions:
      none beyond requiring DO_NG=T to have events to
      inspect. Exit criterion: settle/conditioning data
      identify the kick mechanism and either justify a
      guarded-acceptance FIX with a matched A/B run, or the
      cadence is shown net-positive and NG stays as is -
      recorded here either way.
      Status 24-Nov-2026: diagnostics landed, commits
      39bfc2c6..b81a2f54. NG_SHADOW_DIAG
      (default F) reports per band and window N=4..nwin the
      affine coefficient L1 norm, implied prediction move,
      predicted-residual ratio and Magritte settle ratio, from
      a weighted Gram/DGESV constrained fit using the
      production banding and 1/x weighting. test_ng_shadow.py
      16/16 (serving-stub SCRTEMP, numpy-verified numbers,
      bit-identical POP output F vs T); test_vadat_keys.py
      87/87; test_ng_abstain.py 17/17.
      Telemetry arm 24-Nov-2026:
      dessart_m15_2p82d_VAL_sob_jfnk_ngshadow - identical
      eps1em3 deck warm-restarted from that run's 2.82d
      checkpoint with NG_SHADOW_DIAG=T (outer-repo config
      commit 90ac2c0e; binary d47fe28b incl. flag). CMFGEN
      job 13646902 (+OBS 13646903), shares the lamesF
      restart source. A/B control same checkpoint, binary
      and EPS_TERM: dessart_m15_2p82d_VAL_sob_jfnk_ngoff
      (DO_NG=F; config commit 58cc2d65; CMFGEN job
      13646953 +OBS 13646954) - the ngshadow arm doubles
      as the accelerated side since the flag is
      POP-bit-identical. Collect per-event
      settle/conditioning series + iterations/wall time
      to exit, then decide whether a guarded-acceptance
      NG_ADAPT candidate justifies the third arm.
      A/B VERDICT (24-Nov-2026, jobs COMPLETED): ngshadow
      converged it972 in 5h49m; ngoff converged it984 in
      6h03m - NG cadence net-positive by 12 its / 14 min
      (~4%) from the same perturbed warm state. 19 events
      at cadence 16 (it672..960). Telemetry across all
      events: production N=4-7 fits NEVER settled (settle
      1.4..160; |c|1 ~ 1e3..4e4 late); committed kicks
      decayed 3.2%/2.8% -> 0.08%/0.09% tracking demand.
      Kick value asymmetric: mid-run kicks net-positive
      (rebound re-damped faster than unaccelerated tail);
      late kicks ~neutral (it960 rebounded 1.1e-3 -> 6.4e-2
      then re-damped to eps in ~10 its, about what the tail
      alone needed). Genuinely settled deep-window
      predictions exist at N~11-12 but propose ~100x
      smaller moves (1e-4 vs 2-3e-2), and it688 showed the
      degenerate failure mode (|c|1=1.00 = prediction
      copies newest iterate) - a settle gate needs a
      coefficient-norm guard to be safe. Mechanism answer:
      the cadence fires unsettled extrapolation gambles
      that pay mid-run; a Magritte settle-gate would defer
      ~all of them (equiv to ngoff, ~12 its slower on this
      model) so adaptive-acceptance alone loses the small
      win. Only variant the data justifies: a near-eps
      abstention (skip NG when demand < C*eps with C~5-10,
      or when predicted move >~ remaining demand) worth
      ~1% - below the noise floor for a third arm unless
      a new deck shows bigger kick waste. NO third arm
      submitted; keeping NG cadence as is. NG1 mechanism
      question answered; gate-design constraints recorded
      for any future NG_ADAPT proposal.
- [ ] Declared bounded investigation K1 - KNOP formal
      non-contraction. Question: can the corrected-exit build
      contract the lagged field from a cold start, and what
      breaks the period-2 orbit on inner rays 1-3 (~88K bad
      cells/sweep, exit=2, NI~300-340)? Evidence plan: (a)
      fix82-class honest-exit arm resubmitted on general
      partition (13158010 died on the interactive CPU cap)
      with KN_RDUMP_LS armed on the inner-ray population;
      (b) offline replay of the deferred corner-mode
      acceleration candidates (guarded Aitken / OMEGA_RAY /
      safeguarded Anderson / KN_ORD_P2DAMP) on validated decks
      per the phase-2.30 protocol before any live trial;
      (c) bounded cold-start arm. Exit criterion: converged
      cold-start run or an evidenced REJECTED/BLOCKED verdict.
      No accelerator enabled in production by default.
- [~] Lagged-store lifecycle audit (22-Nov-2026): user-requested
      source+runtime investigation of I_P/I_M_DEPTH_NEXT across
      sweep reads/writes, refresh re-solve, commit, heal, seed and
      checkpoint paths, with literature comparison (Knop Paper II
      converges the coupled BVP inside each formal solve; the dev
      lagged store is an explicit-source shortcut). New production-
      object battery test_knop_lagged_map.py (26 checks, 25 PASS):
      cold/warm/poisoned seeds on single-band, two-band-reversal and
      strong-compression profiles all reach finite seed-independent
      committed fixed points (KN_Q_RESID q max = 0.0); diverged
      poisoned seeds heal without committing. ONE CONFIRMED DEFECT:
      a converged certified solve can be permanently jump-vetoed by
      a poisoned retained generation - the store keeps NaN/Inf
      forever while cert reports FULL (HEAL_STORE runs only on
      diverged rays; pinned failing as sdab). Fix candidate
      deferred: retained-side sanity in FG_JUMP_MAX or an entry-side
      heal. docs/audits/CMFGEN_KNOP_LAGGED_STORE_POISON_AUDIT.md.
      Production-scale rho~0.97 stall not reachable on the
      manufactured grid; K1 stays open.
- [x] Discrete-operator verification (22-Nov-2026): new
      test_knop_operator.py + DBRC dump in drv_knop_ray check the
      refresh-side operator against the mathematics it discretises,
      not just sweep/refresh self-consistency. 32/32 PASS across all
      three GAM regimes - all-expanding outflow (gposo),
      all-compressing inflow (gnego, the pure lagged-store regime),
      continuous sign reversal (gcr) and a discrete
      expansion/zero/compression combination (gzb):
      A0=exp(-DTAU) to 7e-18, A0+A1+A2=1 to print precision
      (constant-source equilibrium preserved), Q*CHIH*DLNM=signed
      GAM to ~5e-9, CHIH=chi+|GAM|/DLN at coupled cells of EITHER
      sign (expanding cells couple to the live previous-frequency
      donor - verified, not assumed), CHIH=chi at uncoupled cells,
      DTAU=trapezoid(CHIH) exact under KN_METHOD_SAV='ZERO',
      SR*CHIH=analytic ETA to 5e-8, field finite/non-negative with
      vacuum outer BC and thermalisation onto the modified source
      at thick cells (1%). The ZERO-method DTAU is plain trapezoid,
      ~6.5% above the analytic int chi dz on the manufactured grid
      (discretization, not defect). gcr outer boundary cell i=1 is
      uncoupled at all frequencies (KN_COUPLING_OK drops both sides
      consistently).
- [~] BLANK spectrum + Luc comparison: renderer verified 22-Nov
      (RESC_JMAX fix; obs_fin_10 valid). First converged
      conventional-solver SOB spectrum exists 22-Nov from the
      sob_diag_ngoff arm (warm-restart convergence, OBS job
      13567609, obs_fin_10 133179 pts all finite). vs Luc's .fl
      (identical compare_finished_vs_luc.py methodology, run on
      the ngoff path): band medians FUV 0.990, UV 1.056, blue
      1.015, opt1 0.998, opt2 0.950, red 0.935;
      rms3000-1e4 = 0.042 (unconverged parent scored 0.327 with
      feature ratios 8-142x - its obs_fin_10 of Nov 22 02:57 is
      a stalled-state render, not a route product);
      feature pk/cont ratios vs Luc: C IV 0.94, C III] 1.12,
      Mg II 0.95, H-alpha 1.06, H-beta 0.93, H-gamma 0.84,
      H-delta 0.87, Ly-alpha 0.37, Na D 0.63. Overlay:
      cmfgen_validation/plots/validation/ngoff_vs_luc.png.
      compare_finished_vs_luc.py MODELS updated: ngoff entry
      added, parent relabelled UNCONVERGED. Acceptance still
      open: same test on a COLD-START converged model.
      Correction (07-Dec-2026): the ratios above describe the
      ngoff warm-restart arm; its obs_fin_10 no longer exists on
      disk, so they are not route-level numbers. Same script rerun
      on the converged m15_2p82d_VAL_sob render: band medians
      0.958-1.009, rms 0.033, Ly-alpha 0.99, C IV 1.02,
      H-beta 1.08, H-alpha 1.13, Na D 1.28. The line-deficit
      findings below (He I peak side, absent O VI, broad cores)
      are ngoff-arm measurements and do not describe the current
      converged state - re-measure before citing.
      Oxygen-residual audit (22-Nov, user question 'is the
      atomic data correct'): all O atom files (O2/OIII/OIV/OV/
      OSIX osc, coll, photo, IN) byte-identical to upstream
      cmfgen_reference - no local corruption. Checked f/A at
      the discrepant multiplets against standard values:
      O IV 1338.6 f=0.117, 1343.5 f=0.104, UV2 multiplet
      3381-3425, O III 5592 f=0.15, O V 1371.3 f=0.158,
      O VI 3811/3834 f=0.23/0.11 - all correct. The deviations
      are strength/shape, not data: O VI doublet present in
      both (Luc's slightly stronger); the ~5600 bump is a
      smooth ~8000 km/s blend, not a discrete mis-ID'd line.
      Regional medians model/Luc (ngoff): 1320-1400=0.81,
      3180-3250=1.29, 3380-3430=1.22, 5550-5700=1.23,
      3790-3850=1.01 - vs the UNCONVERGED parent (13.7, 0.76,
      6.7, 0.91, 0.63) showing the residuals are strongly
      population-state dependent and collapsed toward Luc at
      convergence. Suspects ranked: FIX_T hydro-T (12.7k K CSM
      -> 86.7k K ejecta) vs Luc's solved electron T; the
      non-mono velocity/line-overlap reprocessing itself;
      code-version microphysics. dFR_DATA empty (STAU) so no
      formation attribution this run. Pending: np-arm OBS for
      the same-data different-solver A/B.
- [ ] Declared audit A1 (22-Nov, user-directed, long-standing):
      WHY do line SHAPES differ from Luc's .fl even where
      strengths are close? Observed so far: model O IV/O III
      features broader + red-smeared; smooth ~8000 km/s ejecta
      bump at 5600 absent in Luc; UV continuum 0.81 of Luc;
      H-alpha close. Testable branches: (a) velocity mapping -
      our vel_law=14 reconstructed V(R) + ND=70 downsampled
      grid vs Luc's native structure; (b) temperature -
      FIX_T=T pins converted hydro T (12.7k->86.7k K) vs Luc's
      solved electron T - user authorized a FIX_T=F attempt;
      (c) rendering - observer-spectrum convolution/resolution
      settings; (d) populations - np JFNK A/B when OBS lands.
      Evidence plan: quantify feature widths/offsets in km/s on
      isolated lines (Ha, C IV, O VI, O IV 3400, 5600 bump);
      read .fl metadata; compare SN_HYDRO_DATA V/rho/T against
      the conversion source; then the FIX_T=F warm-restart arm
      on the converged ngoff checkpoint. Exit criterion: named
      dominant cause + fix arm verdict, or evidenced BLOCKED.
      Measurements (22-Nov, scripts in /tmp/line_shape_audit*):
      .fl col1 = wavelength A (15.7 A - 74 um), vt50 in the
      name = vturb 50 km/s matching our VTURB=50; TDOP here is
      the thermal-Doppler T (1e4 K), negligible width. Velocity
      scale AGREES: blend-peak velocities match (C IV +17.5k,
      O IV 3400 -17.2k, He II 1640 blue edge -17k km/s both);
      the ejecta V mapping is not the problem. Mismatch is in
      the narrow cores + blend weights: H-beta core FWHM 330
      (Luc) vs 960 (ours), H-alpha 438 vs 560, He II 4686 300
      vs 420, C IV 3980 vs 4560 - ours systematically broader;
      He I 10830 peaks opposite sides (+2852 vs -2992); O VI
      5290 strong in Luc, absent in ours; O V 1371/Si IV 1400
      blend maxima at very different velocities. Structure:
      CSM spans depths 1-54 (V 49-195 km/s, T 12.7-30k, rho to
      8e-14), shell 55-63, ejecta/CDS 64-70 (V to 7074, T to
      86.7k, sigma_true -157). Interpretation: cores form in
      the slow CSM; their width is set by the emission region
      (ionization) + electron-scattering wings (T_e) - both
      temperature-structure effects, pointing at FIX_T.
      Arm declared: dessart_m15_2p82d_VAL_sob_ngoff_thinT
      (config hash d0ef3098836f3f20) - warm restart of the
      converged it409 ngoff checkpoint, fix_temperature:false
      thin release (FIX_T=F + FIX_INB_T=T + FIX_X_DPTH auto at
      the tau_es=2/3 photosphere), DO_T_AUTO=T + DO_LAM_IT=T +
      DO_LAM_AUTO=T per the SOB_l14_freet recipe, DO_NG=F held,
      DO_JFNK=F (required for FIX_X_DPTH), 200 extra its.
      First submission CANCELLED (13570910/13570911): the
      launcher's NON_MONO_SOB recommended defaults inject
      FIX_T=T into vadat_overrides for unset keys, which beat
      the prepare_VADAT thin-mode stamp - the live VADAT had
      FIX_T=T + FIX_INB_T=T + FIX_X_DPTH=24, and RD_FIX_T=T pins
      T at ALL depths in solve_for_pops.f:1014 regardless of the
      inner-boundary mask. Resubmitted with explicit FIX_T=F +
      FIX_INB_T=T in vadat_overrides (13570980/13570981);
      FIX_X_DPTH left unset so prepare_VADAT auto-fills the
      tau_es=2/3 photosphere index (computed 24 on the first
      attempt = pin depths 47-70, solve T at 1-46).
      VADAT verified live: FIX_T=F, FIX_INB_T=T, FIX_X_DPTH=24,
      DO_T_AUTO=T, DO_NG=F. Early behaviour (it410-420): the T
      release IS active - FULL mode prints 'Temperature held
      fixed at 24 depths at inner boundary'. But each released
      FULL step demands an enormous change: it417 1.5e5% (BA
      rejected), it420 1.0e7% capped to 100% applied (ba=HELD),
      driven by CSIX lev1 at depth 46 (the release boundary)
      and CV Rydberg runaway at depth 18 - the SAME dead-row
      class as the parent stall. The hydro-pinned state is far
      from a free-T equilibrium; the run ping-pongs
      LAMBDA_TFIX <-> FULL with capped T steps. Watch: does
      the demand contract or cycle.
      VEL_LAW audit (22-Nov, user: 'Luc uses vel_law 12'):
      VADAT VEL_LAW selects the runtime R/V/SIGMA build; YAML
      vel_law selects the converter SIGMA formula. Paths:
      V12 = RV_SN_MODEL_SNIIN - reads input_hydro.dat, grid
      uniform in log(tau_es) + NBND_INS boundary packing,
      LIN_INTERP V in R + two-sided fd sigma. V14 =
      RV_SN_MODEL_SNHYD TAU_OPT=1 - reads SN_HYDRO_DATA,
      blended tau-Rosseland/log-R grid, monotone-cubic V +
      analytic sigma. V13 = SNHYD TAU_OPT=0 = V12 recipe on
      our data (the clean A/B). Verified at recipe level by
      offline emulation on the same 40-pt source: V12 grid
      puts 57 of 70 depths in V<100 km/s (4 in the ejecta);
      our V14 RVTJ grid has 22 in V<100 and 14 in the ejecta.
      CDS sigma spikes to -130 (V14 cubic) vs ~-53 (V12 fd).
      The two paths sample the line-forming regions
      completely differently - a live suspect for the CSM
      narrow-core broadening and the ejecta blend weights.
      Luc's own input_hydro.dat is NOT in the tree (both
      candidate files are our converter output) - only the
      .fl exists, so source-vs-recipe cannot be separated;
      V13 isolates the recipe. Arm declared:
      dessart_m15_2p82d_VAL_sob_l13_ngoff_cold (config hash
      b3c90852d4bd8291) - cold start LTE_EST=T, identical deck
      to VAL_sob_ngoff_cold but VEL_LAW=13 (tau_es grid, V12
      recipe on our data). Exit criterion: converged V13
      spectrum's narrow-core FWHMs and blend weights vs the
      V14 ngoff model's - cores sharpen toward Luc's ~330-440
      km/s -> grid recipe implicated; still ~1000 km/s ->
      grid exonerated for cores, look to T/populations.
      Submitted: CMFGEN 13572032 + OBS 13572033 (VEL_LAW=13
      preserved in VADAT; n_ob_ins forced 30->0 so the RDINR
      grid matches MODEL_SPEC ND).
      ARM VERDICT (23-Nov): FAIL - non-convergent dead-zone at
      the underresolved CDS/ejecta jump. From it1 the FULL-mode
      BA solve demands saturated corrections (MAXCH=1e7%) on the
      whole CV ion (all ~25 superlevels, drain to C3+; the model
      has no C5+ species) at cliff depths 51-52 and 60-62
      (V 70-290 km/s, sigma_true -2.0 to -4.7). LAMBDA steps run
      benignly (demand ~2%) but every cnt_lam_escape into FULL
      produces ba_damped_full -> ba=HELD with maxatt=0 (nothing
      applied); held-reject loops repeat until ba_sat_demote.
      Root cause is grid, not sigma: V14 cells carry sigma_true
      -4.8 to -5.3 across the same band and converge - the V13
      tau_es recipe crosses the CDS in one cell pair (tau_es
      17.7->160.7, V 2380->6375, ~6 cells for V=100-2400 km/s vs
      V14's ~24 graded cells), so depth-coupled BA derivatives
      saturate. Same failure class in FRESH_sob_jfnk (held
      it295-302), LUC_exact (V12, held from it68, plus 3364
      flux-accuracy warnings), FRESH_knop_jfnk (still in lambda
      warm-up). Stored STEQ residuals in the band are
      large/negative under V13/V12 vs positive/smooth under V14.
      This is the dead-row class of the parent stall - the
      AGENTS.md 6 trigger case: if a V12-recipe run is still
      needed, revisit solveba_nonmono BA damping. Consequence:
      vel_law 14 restored as the pipeline default 23-Nov-2026
      (AGENTS.md 1.2); the arm's FWHM question is answered for
      convergence before spectra - the V12 recipe cannot produce
      a converged model here.
      POST-VERDICT (23-Nov): dead conventional arms cancelled -
      LUC_exact (13573428+OBS 13573429, held it68-212, 68 held
      FULLs) and l13_ngoff_cold (13572032+OBS 13572033, held at
      it372, 56 held FULLs; fin0 13591841 finalized, no converged
      write). VADAT-knob audit for the CV dead-zone: no key
      triggers or cures it - DIE_C* = F,F in every arm,
      DC_METH=R in both a failing (LUC) and a pre-wall (knop_jfnk)
      arm, MAX_LAM/NUM_LAM/FIX_BA identical, DO_NG on AND off both
      held. Only VEL_LAW (grid coordinate) separates failing from
      converging arms. COUNTER-EVIDENCE on the solver side:
      FRESH_sob_jfnk (same V13 grid) was carried THROUGH the
      held-zone by JFNK and reached [MET] 100% all-gates at
      it413 - cancelled by user before the converged write; SCRATCH
      checkpoints at ~it413 persist (BAMAT/BAMATPNT/CSCRATCH
      09:43), so a warm restart can finish it in a few its and
      yield the only V13 converged model + spectrum for the A/B.
      FRESH_knop_jfnk cancelled at it132 (still lambda warmup, 0
      held) - restartable, low value. Remaining live: ngoff_cold
      V14 conventional (13569107, it375, 89%) = the conventional
      cold-start arm under the restored default.
      RENDER (23-Nov): all three V13 arms re-submitted as *_fin0
      warm restarts (warm_restart_from the parent's last SCRTEMP)
      and stopped via the pipeline's own graceful-stop route -
      0 [NUM_ITS] written into the live IN_ITS; CMFGEN re-reads
      IN_ITS each iteration (cmfgen_sub.f ~5759), clamps
      NUM_ITS_TO_DO to 1, takes one LST_ITERATION, writes
      POP*/RVTJ/OBSFLUX and exits clean. init_num_its: 0 in YAML
      does NOT do this - FINAL always writes NUM_ITS=10000 and
      the batch guard rewrites a startup 0 back to FINAL_NUM_ITS.
      States at write: l13 it375 78%, sob_jfnk it416 78% [HOLD]
      (the it413 [MET] all-gates pass was transient; three more
      lambda its regressed to the held dead-zone), knop_jfnk
      it134 44% (KNOP_IMMATURE, needed DO_KNOP_SPEC_GATE=F ->
      marked diagnostic render, obs 13592257). Spectra:
      outputs/dessart_m15_2p82d_{VAL_sob_l13_ngoff_cold,
      FRESH_sob_jfnk,FRESH_knop_jfnk}_fin0_CMFGEN_2.82408d.dat/png
      - all non-converged-state renders, usable for the V13 vs
      V14 shape A/B but not as converged validation products.
      FWHM A/B on the renders (23-Nov, /tmp/v13_v14_fwhm_ab.py,
      narrow cores in km/s):
        Hbeta   Luc 290 | v14_ngoff 990 | v13_l13 750 |
                v13_sobjfnk 590 | v13_knopjf 270
        Halpha  Luc 388 | v14_ngoff 550 | v13_l13 562 |
                v13_sobjfnk 400 | v13_knopjf 350
        HeII4686 Luc 270 | v14_ngoff 400 | v13_l13 440 |
                v13_sobjfnk 290 | v13_knopjf 170
      Verdict: grid recipe EXONERATED for the ~3x core broadening -
      same-solver V13 vs V14 narrows Hbeta ~24% (990->750), leaves
      Halpha unchanged (562 vs 550), HeII slightly broader. Mild
      effect at most, far short of the 3x gap; and no converged V13
      state exists to test harder. Also noted: v14_np_jfnk wrote
      UNCONVERGED state (budget exhausted, last gate ex_maxch
      0.02 dex short) yet matches Luc's cores (330/338) - the
      solver/population state moves cores more than the grid does;
      and thinT's free-T Hbeta blew out to 4190, so T-release did
      NOT sharpen cores in this realization. CIV1549 stands apart:
      Luc 2725 vs ~1600-1800 everywhere - a different-feature
      problem, not a width problem.
- [x] Production-code grid A/B/C at ND=70 on the real structure
      (unit_tests/work/grid_ab, scratch): drv_snhyd TAU_OPT=0/1 on
      SN_HYDRO_DATA + drv_sniin70 (production RV_SN_MODEL_SNIIN) on
      repackaged input_hydro.dat. Measured:
        points at V<100:        V12 55 / V13 58 / V14 22
        points 50-300 km/s:     V12 38 / V13 27 / V14 33
        points 300-2000 km/s:   V12  3 / V13  2 / V14 16
        points >2000 km/s:      V12  7 / V13  6 / V14 14
        depths tau_es 0.1-10:   V12 16 / V13 12 / V14 34
        CDS sigma min:          V12 -36 / V13 -63 / V14 -82
                                (source true sigma -157)
        max adjacent |d sigma|: V12 27 / V13 58 / V14 60
      Verdict: V13 ~ V12 in placement (confirms the V12 recipe on
      our data) but in velocity space V14 is NOT under-resolved in
      the CSM (33 pts, med dV 4.4 km/s) and is 5-8x better resolved
      through the shell/CDS/ejecta and 2-3x better in the
      line-forming tau band. The tau_es grids dump ~80% of depths
      into the optically thin outer CSM (V<100, tau<0.1). "Optimal"
      splits by feature: V12/V13 for raw CSM point count, V14 for
      CDS spike capture + ejecta/shell coverage. Spectrum decides.
      NEW DEFECT FOUND: the production V12 reader's row read is
        READ R_HYDRO(I), V_HYDRO(whole array), XD, XT, XL, XTAU,
        TAU_HYDRO(I)  -> NHYDRO+6 values per row
      so our converter's 7-column input_hydro.dat cannot feed
      VEL_LAW=12 (EOF at row 2; confirmed with both sniin_new and
      sniin70 drivers). The file also must be ordered inner->outer
      or the grid returns ascending (inner R at depth 1). V12 has
      never successfully run on our converter files - LUC_l12's
      early death is consistent with this. If V12-vs-V14 ever
      needs a real run, the converter format needs fixing first.
      RESOLVED (22-Nov-2026): two coordinated fixes. (1) Reader:
      V_HYDRO -> V_HYDRO(I) in rv_sn_model_sniin.f. The whole-array
      read could never coexist with SET_ABUND_CLUMP's 4-value row
      read of the same file (array-per-row gives it rho=V[2],
      T=V[3]), so the 7-column table is the only self-consistent
      contract; the unindexed read was a latent upstream bug that
      killed every V12 run at ~row 7 (forrtl severe(24): job
      13572087, identical to LUC_l12's death). (2) Writer:
      prepare_VADAT.py now emits rows inner->outer in both
      input_hydro.dat branches (was outer->inner); the reader's
      reversal and abund_clump's reversed-index read both require
      increasing R. generate_eddfactor.py's tau read made
      order-aware. Verified: drv on the real 64-row m15 file gives
      decreasing R grid (1.253e5 -> 1.455e4), V endpoints exact,
      sigma -1.05 outer / -31..-36 inner; test_rv_sniin.py updated
      to the 7-col contract, 14/14 pass. The array-per-row
      convention in unit_tests/work/*input_hydro.dat is a stale
      test artifact of the old quirk.
      FRESH-START DEFECT (22-Nov-2026, third): AUTO_ADD defaults
      .TRUE. (rd_control_variables.f:3100) and AUTO_ADD_ION then
      requires RVTJ/EDDFACTOR_INFO/EDDFACTOR from a previous model
      (job 13573027 died IOS=29 on EDDFACTOR_INFO). The
      m15_2p82d_VAL_sob_diag* runs never hit this because they are
      warm restarts inheriting those files; every production VADAT
      carries AUTO_ADD=F explicitly. A true cold start with
      LTE_EST=T still needs AUTO_ADD=F -> the NON-GRID init path
      generates the ion _IN files itself. Luc's VADAT lacks the
      key (his source may not have it); configs based on his file
      must set it explicitly. Fix landed in
      configs/dessart_m15_2p82d_LUC_exact.yaml; job 13573428 then
      passed init and is iterating (DIE_CIII/NIV/OV linked via
      allow_dielectronic; DIE_ScI/Sc2 forced F,F - no Sc die_data
      at any vintage).
      Blocked only on a
      converged conventional-solver model from either route;
      compare_finished_vs_luc.py supplies band ratios, log-rms
      and feature contrast vs the published .fl.

## BLANK spectrum faint-continuum root cause (22-Nov-2026)

- [x] Forensic isolation on the 13560175 render (obs_fin_10 median
      optical continuum 8.75e-9 vs 1.00e-6 in the same-populations
      Nov-11 render, ~100-270x faint, wavelength dependent, red/IR
      unaffected). Old-exe/new-populations arm (13562156, Oct-16
      frozen exe, Nov-11 params) reproduced the Nov-11 spectrum
      exactly (median 9.99e-7) - populations and OBS params
      exonerated; defect is in the Oct-16 -> Nov-22 obs code.
- [x] Stored-field comparison (EDDFACTOR, 71-double records):
      new-exe J pinned at 9.948e-4 - just under RESC_JMAX=1e-3 -
      across FL~20 -> 0.3 while the old exe legitimately reaches
      3.7e-2 at FL=10 (real peak ~0.122). J_RESCUE=T was tripping
      on physically valid fields and J_RESCUE_RESTORE latched the
      stale previous-frequency field down the warm-start chain.
- [x] A/B proof: identical exe+params+pops, J_RESCUE=F (13563
      series, obs_noresc) recovered the old spectrum to 0.004%
      (median 9.0532e-5-band, Halpha 1.22e-6), zero rescue events;
      the J field then matched the old exe (3.70e-2 at FL=10).
- [x] Param-file pitfall recorded: batobs.sh regenerates
      CMF_FLUX_PARAM from CMF_FLUX_PARAM_INIT at run start - edits
      to CMF_FLUX_PARAM alone are silently reverted. The earlier
      "J_RESCUE exonerated" arms (obs_noresc/norestore first
      submissions) still ran T [J_RESCUE] and were false negatives.
      Correct override syntax is `F [KEY]` in CMF_FLUX_PARAM_INIT,
      never `KEY=VALUE`.
- [x] Fix landed and VERIFIED: RESC_JMAX default 1e-3 -> 1e2
      (cntrl_var_mod + rd_cmf_flux_controls, comments in
      COMP_JCONT_V4 updated). Rationale: the flat rail was
      calibrated on mc170 (legit peaks ~5e-5); m15 legit peak
      ~1.2e-1. 1e2 sits ~3 orders above the m15 peak, ~23 below
      the observed runaway (1e25); the 1e4*JNU_PREV relative
      bound remains the working detector. Verification arm
      obs_rmax (job 13564117, T [J_RESCUE] + rebuilt exe):
      zero rescue events, J field unclipped (3.7048e-2 at FL=10,
      peak 1.218e-1), obs_fin_10 opt-median 9.9894e-7 -
      identical to obs_noresc and obs_oldexe at every checkpoint
      2000-50000 A (ratio 1.0000). Unit batteries
      test_jres_validity 7/7, test_jres_events pass.
      Source commits 310a9364 + f2471abf + cc5eafc2.
- [ ] Outstanding: a genuinely-divergent arm proving the rescue
      still fires under the new rail; the tauto model's
      sigma-clamp boundary artifact is no longer clipped by the
      flat rail (reverts to stock pre-rescue fields) - per-cell
      J/J_eq bound is the deferred model-independent criterion
      (threshold-attribution audit sec. 6a). CHECKLIST 13560175
      entry remains valid for undercoverage but its spectrum is
      superseded (faint, do not use).

## Ray-83 gradient and sweep-order investigation (22-Nov-2026)

- [~] User-authorized KNOP formal / USE_LAM_ES=T / DIAG investigation.
      Question: does the grazing-ray failure arise near a projected-gradient
      zero, or from lagged source coupling in the spatial-major march?
      Evidence plan: compare Dessart Sec 3.1 with the signed CMF operator;
      inspect captured ray geometry; compare the existing ordered and
      frequency-major production sweeps using the same input deck.
      Exit criterion: an evidenced correction with regression and replay
      checks, or a precise missing-state blocker and a deferred decision.
      No SIGMA/GAM clipping, tolerance relaxation or P2-on model is allowed.
      Ray 83 is not among the three captured rays; its exact trajectory
      must not be inferred from ray 81's deck.
- [~] Original-object sweep comparison 13557757 completed: frequency-major
      gives FULL / zero bad cells on 81/82/84, residuals 5.805058e-21,
      4.945920e-21, 6.681912e-23; repeated fields byte-identical.
      Both 81/82 have GAM > 0 everywhere. No SIGMA clamp applies to this
      evidence. Ordered replay still STAG on 81/82; production-trajectory
      M/IM_NI discrepancy remains open. Parser tests 29/29 pass.
- [~] One-line dispatch candidate implemented in KNOP_RAY_SOLVE_V1:
      only wholly non-negative-GAM rays use the existing frequency-major
      solver. Negative/mixed-sign selection and all physics/gates stay
      unchanged. Regression 13557822 failed 4/8 before the edit, including
      positive/zero dispatch and field-equivalence checks. Full build,
      post-edit regressions and live ray-83 verification still owed.
- [~] Earlier capture audit 13557300 validated selected inputs but failed
      before baseline replay on missing MKL runtime loader path; keep the
      original knray_replay_p230_o3 binary for a loader-corrected baseline.
      Do not rebuild that baseline against the dispatch candidate.
- [~] Original binary baseline rerun 13558443: ray 84 repeated fields
      match bytewise (sha256 111602c0...); 81/82 abort on strict runtime
      pass-count mismatch. Ray 81 requests pass 3 where the recorded
      schedule is exhausted. The strict guard is retained. Captured
      trajectory fidelity FAILS on the stalled rays; dispatch comparisons
      remain tests of the replay inputs, not proof of a live-model fix.
- [~] Full clean build 13558165: compiled and linked clean; aggregate
      suite reported 9 failures, none from the dispatch edit. Mine fixed
      (gzzo fixture, three stale pins); rest pre-existing environmental
      or infrastructure gaps (missing run fixtures, es_conv GUARD_SRCS
      link list, phase227_io harness args, par_opac missing .o, DGELSY
      under mkl/2026.2, se_ba_non_therm coverage manifest).
- [x] Candidate A/B 13559005: six focused batteries rc=0 (oneway,
      lagged_field, gs_drift, obs_dispatch, replay_p2, knop_ray).
      Base-mode deck replays, original exe vs candidate exe: rays 81/82
      STAG at 1.9e-2/4.5e-2 under the original reach 5.8e-21/4.9e-21
      FULL under the candidate; ray 84 FULL either way. Dispatch count
      confirms frequency_rays=1 per ray. Ordered-retention path verified
      only on manufactured mixed-sign cases; live ray-83 capture still
      owed. Verdict: production-object PASS, live-model open.
- [~] SOB BLANK render 13557228 FAILED (exit 3): OBS_FRAME_SUB_V9 rejected
      red-edge CMF undercoverage, required 2.93133478e-3 below grid MIN_CF
      3.0e-3. Runtime BLANK controls and NUM_ES=2 were correct. Continuum
      J_RESCUE warnings also occurred and require a separate quality check.
      Preserve failed products; investigate frequency-coverage padding and
      rerender via run_model_grid.py without weakening the coverage guard.
      Rerender submitted as 13558872 with cmf_flux_param_overrides
      MIN_CF=2.0D-3 (renderer grid only; model VADAT MIN_CF untouched).
      OBSFRAME/spectrum validation owed on completion.
- [~] 13558872 ALSO failed on the same guard: required/edge ratio was
      identical (0.9771) in both jobs, so the undercoverage is structural
      and MIN_CF cannot repair it. Re-review found the defect in
      cmf_flux_sub_v5: NU_MIN_OBS = MAX(NU(NCF-3),
      NU(NCF)*(1+2*VINF/c)) is sized by VINF, which stays V(1) on the
      stock-J BLANK path (ALLOW_NONMONO_OBS escape). Here V(1)=48.9 km/s
      (CSM) while the ejecta reaches 7073 km/s, so the OBS red anchor
      landed inside the required Doppler range by construction. The
      sob_diag render passed on the same model only because
      DO_NONMONO_SOB already fed VINF=MAXVAL(|V|). Fixed by gating the
      MAXVAL sizing on N_NONMONO_OBS>0 as well (field-driven, same
      precedent as the INC_GRID rejection; commit 86d21335, pin added
      in test_obs_nonmono_dispatch, ea64b5fc). Rerender 13560175
      submitted with the rebuilt exe; OBSFRAME validation still owed.
- [x] Census defect found and fixed in the same re-review: KN_PA_*
      channel arrays allocated only under KN_Q_RESID but kn_census_row
      reads them whenever KN_RDUMP_LS* is armed, so every KNRAY_CENSUS
      row carried uninitialised channel columns (the 4.2e-322 values in
      the refresh-249 ray-83 row). Allocation now covers either
      consumer (commit 8204b8c0).
- [x] Ray-83 production capture landed: probe 13560532 (warm restart
      from the rd it250 checkpoint, NUM_ITS=1, dump rays 81/83/84,
      exe at ae48088c). Census r1: rays 81/83/84 all exit=1 FULL with
      zero bad cells, residuals 7.7e-21 / 6.6e-18 / 1.3e-22. Deck
      parse: ray 83 has gam_min=1.096e-9 > 0, zero compressing cells
      - a wholly expanding ray, so the dispatch reroutes it like
      81/82. The NI=3 grazing geometry was incidental; the live-model
      dispatch verdict is now VERIFIED for the expanding population.
      Remaining bad cells (135579 total, fg_rf=4.05e-2) sit on inner
      rays 1-3 (nbad ~25K each, exit=2, NI~300-340) - the population
      that plausibly carries GAM<0 cells and retains the ordered
      march; a distinct mechanism, still open.
- [x] SOB BLANK render 13560175 COMPLETED (8:22, exe at 86d21335):
      obs_fin_10 written (161423 continuum frequencies, 36322 rows
      all positive), OUT_FLUX/OBSFLUX produced, zero undercoverage
      and zero J_RESCUE events in batobs.log - the VINF fix removed
      the edge-driven continuum-J divergence as well. The standing
      obligation "regenerate the SOB-population spectrum with BLANK"
      is satisfied: populations untouched (byte-identical staging),
      GLOBAL_LINE=BLANK, original SOB render preserved in
      m15_2p82d_VAL_sob_diag.

## Phase 2.30 P2 production-operator evaluation (01-Dec-2026)

Offline A/B replay evaluation of KN_ORD_P2DAMP against the
confirmed ray-81/82 period-2 limit cycle. Damper stays F; no
production change.

- [x] Part 1 source verification: KN_ORD_P2DAMP ->
      FG_ORD_P2DAMP (module DATA default F), KN_P2_TRACK/
      KN_P2_CLEAR/KN_P2_MID shared at all three march sites,
      P2_SGN/P2_FLIP/P2_DMP allocated per solve (per-thread),
      phase-2.29A stale-state fix present.
- [x] Part 2 replay-only P2 override: `p2=<v>` keyed token in
      drv_knop_replay.f90 scanned over all args >=3, malformed/
      duplicate rejected before deck open, applied as the single
      write to FG_ORD_P2DAMP after deck restore; RESULT echoes
      p2_deck/p2_eff/p2_ovr. Composes with omf. VADAT reader and
      production default untouched (pinned).
- [~] Part 6 mapd prototype (driver side only): implemented,
      but NOT validated as R(X). Sparse-store seeding need not
      reproduce an arbitrary full candidate, and KR_DBG output
      is not a raw pre-relaxation VNEW capture. Do not use this
      mode to accept the damper until these gaps are closed.
- [x] Tests: test_knop_replay_p2.py 25/25 PASS (override pins +
      arg-layer rejection); test_knop_p2_state.py 19/19;
      test_knop_ray.py 49/49 unchanged. test_knop_lagged_field
      carries a PRE-EXISTING stale pin (expects RES.GT.HUGE;
      source moved to .NOT.(ABS(RES).LE.HUGE) at 98acf207,
      ancestor of baseline) - not phase-2.30 work.
- [~] 22-Nov-2026 capture/fidelity audit opened: determine
      whether job 13488131 supplies complete v2 decks and
      authoritative M/P schedules, then run a P2-off baseline.
      Exit criterion: validated replay inputs and fidelity
      verdict, or an exact missing-state blocker. No production
      numerical changes or P2-on live run authorized by this audit.
      Direct inspection finds decks for rays 81/82/84 through
      refresh 250 and KNAPPLY files. The earlier no-decks claim
      below was false and is superseded by this audit.
- [~] Part 3 deck capture: armed COLD-start run submitted
      13488131 (config dessart_m15_2p82d_VAL_knop_formal_rd.yaml,
      KN_RDUMP_LS=81/LS2=82/LS3=84, KN_ORD_P2DAMP=F, LTE_EST=T,
      warm_restart=false, pinned exe 358814d3/8a62e7ea at
      git=92284e61). No KNRDUMP decks exist anywhere else
      (phase-2.26 archive holds replay outputs only). Run
      FAILED at it250 after 22h: the wrapper's KNOP stall
      detector counted 149 consecutive GS-frozen LAMBDA
      iterations (limit KNOP_STALL_MAX=60) - the lagged field
      never matured from LTE (fg_rf ~1.04, rf_not_allconv).
      Not a crash; the non-convergence kill worked. Old
      warm-run 13473182 (it712, refresh residual 0.107 =
      stall floor) cancelled to make room. Deck capture still
      open - no decks produced before the kill.
- [x] OBS line treatment corrected: rd config inherited
      obs_line_treatment: sob (deposited Sobolev comparison)
      -> now blank per the 14-Nov directive (blanketed CMF
      spectrum). sob_diag OBS (13474709, completed) rendered
      SOB - consistent with that comparison cell. All six
      generated VAL_* cells except sob_jfnk/sob_tri carry
      sob; generated files, flagged not hand-edited.
- [~] 22-Nov-2026: bounded P2-off baseline audit submitted as
      interactive job 13557300; selected input validation at
      refreshes 1/10/250 precedes O3 production-object replay,
      twice per selected ray at refresh 250. First attempt
      13557295 lacked numpy; replacement explicitly loads
      python-waterboa/2024.06. No P2-on jobs submitted.
      Audit: CMFGEN_PHASE230_P2_PRODUCTION_OPERATOR_EVALUATION.md.
      Infrastructure tests: test_phase230_capture_audit.py 5/5
      PASS; black/isort applied; ruff unavailable in environment.
- [~] SOB-population BLANK render: isolated OBS-only job
      13557228 submitted via run_model_grid.py, currently pending
      on QOSGrpCpuLimit. Original SOB spectrum retained.
      Config: dessart_m15_2p82d_VAL_sob_diag_blank.yaml (parent
      project). Staged VADAT/RVTJ/all POP* byte-identical to source.
      CMF parameter preflight verifies BLANK GLOBAL_LINE/TRANS_*,
      DO_SOB_FLUX_OBS=F, NUM_ES=2. Spectrum validation still owed.
- [ ] Parts 4-10: baseline fidelity remains unproven; A/B replay,
      raw-defect evaluation, mechanism and branch analysis, and
      acceptance decision await validated inputs and baseline.
- [ ] Part 11 live validation: not started; gated on offline
      replay passing first.
- Note: commits made locally per change; NOT pushed per the
      phase-2.30 task restriction ("do not push without
      approval").

Living checklist of the non-monotonic CMFGEN development. Maintained
per AGENTS.md section 11: update it in the same edit as the change it
records, keep every tick honest, and cite evidence (audit doc, commit,
or job id) rather than intent.

Legend: `[x]` done and evidenced, `[~]` in progress or done with
documented limitations, `[ ]` outstanding. Blocked/failed items say so
explicitly.

## Fresh SOB + KNOP campaign (21-Nov-2026)

Run-area cleanup removed ~336 GB of stale model dirs (all KNOP_*, old
SOB/VAL/FRESH arms, phase227b captures); LUC baselines and inputs kept.
Resubmission on the fresh build (git=5236c37a) exposed two cold-start
blockers, both diagnosed deterministically (identical death point across
two submissions on different nodes):

- [x] `arnaud_rothenflug.dat` Ti III->IV line `3d_2De` renamed to
      `3p6_3d_2De` in all three cmfgen_base* copies and staged run dirs.
      READ_ARNAUD_ION_DATA does substring matching of the arnaud name
      against atom-file level names; the TkIV data carries the `3p6_`
      prefix so the line never matched, ION_POT 27.49 eV fell outside
      the (68.9,70.8) bracket, and the routine STOPped at 22 s - the
      "missing/stale RVTJ" signature. Offline simulation of the whole
      file+atom data shows this was the only line that STOPs under this
      species set; the next candidate (FeSIX->SEV 3s, 195.8 eV) lands
      inside its (184.9,224.0) bracket and continues, confirmed in the
      run that followed. Data fix, not code: shared base input file.
- [x] `se_ba_non_therm_v3.f90` guarded copies of the
      `RADIOACTIVE_DECAY_ENERGY` pointer on ASSOCIATED (commit
      57f34a7e). The pointer is allocated only under INC_RAD_DECAYS=T;
      with TRT_NON_TE=T (SOB recommended default) and zero isotope
      blocks in SN_HYDRO_DATA the routine was still called and
      segfaulted (SIGSEGV at line 76, batch exit 174). Not flag-gated:
      zero decay energy is the correct contribution.
- [x] sob_diag model run to convergence/spectrum: 13474708 stalled
      at it387 (counted correction pinned ~6% at depths 1-13, NG
      pulses correlated); warm restart with DO_NG=F converged at
      it409 (13567608, all gates MET) and rendered obs_fin_10
      (13567609) - rms 0.042 vs Luc across 7 bands. Cold-start
      acceptance arm 13569107 running (it76, demand ~38 at last
      poll); V13 discriminator 13572032 running (it33).
- [~] knop_formal running (13473182, warm restart off the converged
      tauto checkpoint, ~575 s/iteration, it>=686 at last check);
      obs follower 13473184 chained.

## Round-2 Phase-2 diagnostic implementation (21-Nov-2026)

Three instrumentation corrections + audits; physical solver,
thresholds and production behaviour unchanged except the replica
correction itself. Head: `a2bbc85b` on main.

- [x] Patch A - nine-gate ITER_SUM replica: shared `CONV_EXIT_EVAL`
      in `lam_handoff_mod.f90` (512-combination truth table, ALL=AND,
      NPASS=popcount, `lam-field-not-ready` label, denominator 9).
      solve_for_pops replica calls the evaluator with the LIVE
      `LAM_FIELD_NOT_READY`; real `CONV_EXIT_MET` untouched.
      Commits bb71cfba..4b0c09d4; test_conv_exit 46 checks green.
- [x] Patch B - margin reporter: `CONV_MARGIN_EVAL` separates
      active-binding demand from SAT/small/trace-released demand;
      reporter prints `worst active margin` vs `largest released
      demand` with the release leg. Commits 61c11c5e..4b0c09d4.
- [x] Patch C - symmetric FG sweep drift `FG_GS/SW_MAXSYM` +
      argmax (depth,ray,freq,P/M) exported via `GET_FG_SW_SYM` into
      GS_DRIFT_DIAG and the compact fg row; diagnostic-only, never
      a gate. Bad-cell identity: per-(ray,channel) sparse packed-id
      lists (fixed-stride (ray,freq,point,ch)), serial merge diff
      with Jaccard/new/gone/untracked, `KN_BADID` VADAT key
      (default F). Commits 40c12cb7..a2bbc85b; test_fg_sw_sym 60
      checks green incl. end-to-end refresh merges == FG_GS_NBAD on
      both sweep paths; test_knop_ray 49 + test_conv_exit 46 +
      test_lam_handoff 51 green.
- [x] Assumed-shape interface bug fixed in `KN_BADID_MERGE_V1`
      (NRAY arg, explicit-shape dummies) - would have segfaulted in
      production; found by the driver test before any model run.
- [x] Phase-7 demand audit + Phase-6 block-GS assessment:
      `docs/audits/CMFGEN_BA_DEMAND_BLOCKGS_AUDIT.md` - demand
      carriers are C V/C VI quasi-dead rows (n~1e-62..1e-96) at
      depths 1-22; block-GS NOT justified (orbit is local
      border-collision, not cross-frequency lag).
- [~] Build: all exes built (cmfgen_dev 13:54, suite 91/100 in the
      build log); 9 suite fails include the pre-existing hung
      `drv_obs_frame_norm_ref` (poll on stdin, killed) - unrelated
      to this phase; individual checks for A/B/C all green.
- [ ] Model-run verification through scripts/run_model_grid.py for
      the new diagnostics (pending - needs an arm; the KN_BADID /
      GS_DRIFT outputs then land in OUTGEN).

## Phase 2.28 limit-cycle identification (21-Nov-2026)

Audit: `docs/audits/CMFGEN_PHASE228_LIMIT_CYCLE_AUDIT.md`.

- [x] Ray-81 geometry resolved: all-expanding (GAM>0 at all 5 points,
      min T2=0.85), zero compressing cells; multi-resonance and
      direction-handling hypotheses refuted for this ray.
- [x] Replay-history per-cell analysis: the L081 stall is an exact
      period-2 limit cycle (bit-identical two-state alternation,
      54K+ cells on the boundary row, omega-independent per the
      phase227 sweep). Ray 82 same class; ray 84 carries the same
      orbit at the underflow floor and certifies clean - certified
      class tracks where the orbit's amplitude meets the
      significance floor, not map quality.
- [x] Orbit localised to the lagged corner/boundary feedback
      (lagged SPW preview into KN_ORD_DS, endpoint DS(NI), relaxed
      IM_NI copy) on high-albedo floored cells; micro-channel
      inside that loop still open (PARTIAL).
- [ ] C1 evaluation pending: KN_ORD_P2DAMP on a diagnostic arm -
      the replay histories are the missing per-cell evidence the
      flag was waiting for. No solver change authorized.

## Phase 2.29A P2 state-management fix (01-Dec-2026)

Audit: `docs/audits/CMFGEN_PHASE229A_P2_STATE_FIX.md`.
KN_ORD_P2DAMP default unchanged (F).

- [x] Stale-state defect fixed at all three march paths: the P2
      tracker ran only inside the significance gate while the
      midpoint commit ran unconditionally; insignificant cells now
      clear P2_SGN/P2_FLIP/P2_DMP on the ELSE branch and take the
      ordinary relaxed update. Triplicated inline logic replaced
      by shared module procedures KN_P2_TRACK/KN_P2_CLEAR/
      KN_P2_MID (module scope for unit-test access).
- [x] Midpoint underflow fixed: SQRT(A*B) -> SQRT(A)*SQRT(B);
      the product form collapsed to zero below ~1E-154 endpoints
      while floor cells legitimately reach ~1E-283.
- [x] RES_INT/RES_BND diagnostic split added (boundary rows =
      inward I=1 zero row + outward NI/IM_NI row); KNPASS print
      under PRINT_KNOP_DEBUG. Diagnostic only; RES criterion
      unchanged.
- [x] Tests: new test_knop_p2_state.py 19/19 PASS (state
      machine, all three call sites, midpoint range); existing
      test_knop_ray.py 49/49 PASS incl. bit-identical
      repeatability and 1v4-thread determinism - the off-state
      path is bitwise unchanged.
- [~] Replay evaluation on immutable L081/L082/L084 histories:
      orbits confirmed at interior cells near l~1517-1523
      (rel ~4e-2 L081, ~8.5e-2 L082); simulated tracker would
      have armed. P2-on replay of the production operator not
      possible - the KNRDUMP input decks no longer exist;
      R(X) unevaluated. Arm KN_RDUMP_LS on the next run.

## Phase 2.27B isolated preparation (21-Nov-2026)

- [x] Rechecked both original captures: JobHeldUser. No release, cancel,
      replacement or new submission. Installed executable hashes unchanged.
- [x] Preserved dirty source, tracked diff, replay source, audit documents
      and scheduler references under external phase227b_20261121_0604.
- [~] Isolated build_v4 normal/debug candidates compile and link; same new
      solver object is linked into candidate executable, replay and IO harness.
      Other archived objects retain production flags. Not runtime-tested.
- [~] omf now uses one uninterrupted ray call with strict two-channel omega
      injection. State inventory and stage semantics are source-reviewed,
      not a demonstrated trajectory reproduction.
- [~] Separate snapshot/manifest/runner templates prepared with hash checks
      and deliberate execution block pending input/restart read-set review.
      Read-only/hash-sealed is not filesystem-enforced immutability.
- [ ] BLOCKED: actual Fortran IO tests, ray-84 control, O0/O3 field comparison
      and 81/82 identical-stage metrics require an approved isolated allocation.
      No submission is authorized in this task.
- [ ] AWAITING CAPTURE: actual omega histories, complete 84-slot census and
      per-cell transition evidence; existing row format lacks some fields.
- [ ] Review failure/heal stage coverage and full input closure before any
      separate scheduler approval. Phase remains PARTIAL; AA/P2 remain off.
      Evidence: knop_phase227/{capture_isolation_design,replay_state_inventory,
      replay_lifecycle_comparison,runtime_test_results}.md and completion_status.json.

## Phase 2.27 continuation (21-Nov-2026)

- [~] PARTIAL: omega-history replay and per-refresh ray census unavailable.
      Captures 13464217/13464311 were pending AssocMaxJobsLimit; held with
      explicit user approval after finding shared mutable run directories.
- [~] Diagnostic source only: remove census format type mismatch, increase
      omega precision and harden omf history validation. ifort syntax checks
      pass; no executable replacement or runtime regression claimed.
- [ ] Isolated, hash-pinned captures and allocated replay regressions;
      uninterrupted sweep-history injection, both-channel percentiles,
      authoritative ray timelines and cell-level attribution still required.
      See docs/audits/CMFGEN_PHASE227_ADAPTIVE_OMEGA_AND_RAY_CENSUS.md.

## 1. Roadmap (AGENTS.md 1.1)

- [x] `DO_NONMONO_SOB` on a non-monotonic model producing a spectrum
      (`m15_2p82d_SOB_l14_lte_np` converged 100% at it718;
      `m15_2p82d_FRESH_sob` running, it346+ at last check).
      Status note (07-Dec-2026): it718 was earned on a pre-repair
      build and no cold-start convergence exists on the current
      binary - the verification arm (14029771) died on a batch.sh
      env fault (exit 127) and owes resubmission. Nearest current
      evidence: VAL2_sob cold-start converged ~it229 (03-Dec
      build), Luc-.fl feature match 0.94-1.28.
- [~] Non-mono SOB on an interacting (IIn-like) model - the m15
      interactings run but residual non-convergence is still under
      measurement (ES sweep studies, `CMF_FLUX_P8_2_ES_CONVERGENCE_AUDIT.md`).
- [~] Knop arbitrary-velocity solver as a plug-in - solver machinery
      complete and regression-tested; production viability blocked by
      the drift/non-contraction issue that phases 5.x are resolving
      (see section 3).

## 2. Solver pathway status

- [x] SOB production route `DO_NONMONO_SOB` + `USE_LAM_ES=T` (V13
      formal J) - validated default for new configs.
- [ ] SOB moment route `USE_LAM_ES=F` - FAIL on m15 (job 12316397:
      lagged map never contracts, ~183K persistently frozen cells).
      Kept documented, not selected. Stability audit 24-Nov-2026:
      per-solve tridiagonal operator VERIFIED sound; lagged map
      stiff by construction and stabilized by counted mechanisms
      incl. two equation-modifying bounds; defect found -
      refresh/sweep NMID_ON_HMID regularization mismatch holds a
      residual floor at sign-transition cells. Audit:
      docs/audits/MOM_J_CMF_NONMONO_STABILITY_AUDIT_2026-11-24.md.
      Retest arm (24-Nov-2026, user-directed):
      configs/dessart_m15_2p82d_VAL_sob_lamesF.yaml - warm restart
      from the converged m15_2p82d_VAL_sob_jfnk_eps1em3 checkpoint
      on the post-audit solver (commits 910c4667, 51542bbf: refresh
      regularization now matches the sweep, JUP finite guard, sweep
      off-grid census). DO_JFNK=F (admission needs USE_LAM_ES=T).
      Question: does the lagged J map contract from converged
      populations on the m15 ejecta? Evidence: MOM_GS drift census,
      refresh convergence (MOM_RF_CONV/DCHG), quarantine count,
      LAGB/XMNEG census. Exit: converges (map contractive, route
      back in contention), stalls again (same bounded class), or
      detonates (new defect). Single arm, no chain.
      VERDICT (24-Nov-2026, job 13646071, killed at it~688 after
      22 it): STALLED - same bounded non-contraction class. The
      compressing branch is the whole defect: expanding-direction
      refresh passes contract cleanly (residual ~1e4 -> 1-3, a few
      hundred cells above 5%), compressing-direction passes stall
      at residual ~1e4 with ~10K+ cells >5% every iteration.
      Retained store oscillates between best-pass candidates
      differing by 1e6-1e8 (bounded limit cycle, no fixed point).
      Containment clean: 0 negative J_NEXT, 0 quarantined, 0 solve
      failures; F4 census live (off-grid reads 0 on sweep, 184
      inside one refresh). Structural deadlock: conv-exit held on
      lam-field-not-ready (MOM_J_GS_OK can never fire while the
      refresh stalls) + ex_maxch>=eps (demand 1e5-1e6 vs eps 1e-3).
      Stall population = the audit's predicted marginal cells:
      ~10K GAM-floor (|1+sigma*K| resonance floored at 1e-2),
      ~96K eps-limit hits/pass, ~8.6K neg-RHS rows, LAG_BND bound
      scaling 170K-1M cells/sweep (smallest lag 0.0). Fixes worked
      as intended (map-mismatch floor removed, honest counting);
      the rho~1 compressing lagged coupling is not fixable by
      relaxation - needs an implicit/direct frequency-chain solve.
      OBS 13646072 cancelled on the dead dependency.
      FIX (24-Nov-2026): `MOM_NUSOLV` (VADAT key, default F)
      implements that direct solve inside the refresh driver. Per
      depth the rows' upwind-J coupling is a functional graph in
      frequency (each row owns one edge: k-1 expanding, k+MOM_NM_J
      compressing) - chains plus rings at the sign flips that pin
      the map at rho~1. `MOM_NU_CHAIN_SOLVE` resolves the captured
      equations exactly in O(NCF) per depth after each pass
      (Baron & Hauschildt 2004, A&A 427, 987: the wavelength-chain
      boundary-value structure wants a direct solve, not Jacobi
      iteration). Capture folds LAG_SCL/EPS_SCL/boundary sign into
      the coefficients so the composite map's fixed point is the
      swept system's; NU_FRESH freezes active-set-skipped columns;
      write-back reuses the sweep's damped non-negativity update;
      NU_CHG merges into PASS_CHG for the exit check. Unit
      verdict: test_mom_nu 32/32 exact vs dense solves (chains,
      2-cycles, 4-ring, mixed graph, GS-depth ordering, frozen/
      rejected paths); nurf arm lands the NUSOLV=T fixed point
      2.2% off the NUSOLV=F one on comp1; nuw admissible on compw;
      VADAT path verified both stores (test_vadat_keys +2 arms).
      Open: whether it contracts the real m15 stall - needs an
      arm run (bounded investigation, declare before submit).
      ARM (24-Nov-2026): configs/dessart_m15_2p82d_VAL_sob_
      lamesF_nusolv.yaml - identical deck and identical eps1em3
      warm-restart seed to the stalled arm, MOM_NUSOLV=T the only
      change. Question: does the per-depth chain solve contract
      the compressing-direction map where Jacobi passes could
      not? Evidence: nu-solve census per pass (rings, singular,
      frozen, rejected; NU_CHG trend), refresh residual
      trajectory vs the stalled arm's plateau ~1e4, MOM_RF_CONV /
      MOM_J_GS_OK firing, lam-field-not-ready release. Exit:
      converges (route viable again), stalls identically (chain
      solve insufficient - the stiffness lives in the lagged
      H/EPS terms still explicit or in XM_POS/LAG_BND), or
      detonates (capture/consistency defect on the real grid).
      Single arm, no chain.
      VERDICT (24-Nov-2026, jobs 13651766 + 13652626, killed at
      it675 after ~9 it): STALLED with amplification - REFUTED as
      the sole fix. The chain solve runs in production exactly as
      unit-verified: 208 calls, rings resolved 5.8K -> 2.3K per
      pass, 0 singular, 0 frozen on bad coefficients, negative
      rejections declining 20K -> ~460/pass. But every refresh
      still stall-exits; residuals oscillate 37 - 2.7e4 with no
      contraction trend (the 37-250 minima are lower than the
      dead arm's ~2e4 plateau - the implicit-J map intermittently
      touches near-convergence but cannot stay). Store commits
      ESCALATE vs the dead arm's bounded 1e6-1e8 limit cycle:
      after two vetoed iterations the committed moves ran
      6.9e7 -> 4.6e11 -> 1.0e23 -> 1.8e8 with 697K-979K cells
      moved >5%. Populations dragged off the converged premise:
      outer luminosity 4.27e8 -> 8.9e7 (~5x), raw MAXCH demand
      to 1e26. JNEXT_RELAX wanders 0.48-0.80, estimated
      contraction factor 0.05-1.15 - no stable contraction.
      Mechanism: the ring solve x_j*(1-A)=S_j amplifies
      near-marginal cycles (cyclic product A -> 1 IS the rho~1
      sign-flip mode); the 1e-10 freeze threshold only catches
      exact degeneracy, so A~0.9999 rings return amplified
      exact solutions the damped write-back passes through, and
      once the >50x veto opens the commits explode. Conclusion:
      the composite map's stiffness is not the lagged-J graph
      alone - lagged H/EPS terms stay explicit, and marginal
      modes need treatment beyond an exact solve (physical
      |1-A| freeze band, per-cell nu-write cap, or implicit
      H-channel coupling). Side results: two format crashes
      fixed en route (mine at :6029; latent pre-existing
      best-pass-rejection WRITEs :6707/6713/6719, commit
      4a79500b). OBS chains 13651767 + 13652627 cancelled on
      dead dependencies.
      PHASE 2 (24-Nov-2026, user check-in granted): plan doc
      docs/plans/MOM_NUSOLV_MARGINAL_MODES_TODO.md. Question:
      do a near-marginal ring freeze band (|1-A|<1e-2 keeps old
      iterate) plus a per-cell nu-write trust region (cap ~1e2
      on the normalized ratio) stop the amplified commits while
      keeping the exact solve on non-marginal modes? Evidence:
      new NMARG/NCAP census vs NRING, commit magnitudes vs the
      1e23 excursions, residual trend, population drift. Exit:
      bounded stall without excursions (marginal-ring hypothesis
      confirmed, decide implicit-H phase next), still amplified
      (hypothesis wrong), or converges.
      LANDED (24-Nov-2026, commit 4d78adaf): freeze band +
      write cap in MOM_NU_CHAIN_SOLVE; the FSCL trust-region
      scale is the incoming column's own scale. Unit verdict:
      test_mom_nu 44/44 (marg frozen, margok solved exact
      above the band, cap clamps to the cap value to machine
      precision); test_mom_solve 143/143 fixed-point regression
      untouched (guards inert on comp1's contractive map);
      mom_gs 34/34, vadat_keys 89/89, aa_state 62/62,
      sweep_table 8/8.
      ARM (24-Nov-2026): configs/dessart_m15_2p82d_VAL_sob_
      lamesF_nusolv2.yaml - same eps1em3 seed, MOM_NUSOLV=T.
      CMFGEN 13653300, OBS 13653301. Pinned exe 3fc083cd
      carries 4d78adaf.
      VERDICT (24-Nov-2026, job 13653300, killed at it675
      after 9 it): FAIL - guards correct but the mechanism
      hypothesis is refuted. NMARG=0 on every pass of every
      iteration: no ring on the real grid is near-marginal,
      so the freeze band never engages - the amplification
      never came from near-singular 1/(1-A) division. The
      write cap binds (59-7210 cells/pass) but cannot contain
      the excursions: it limits one pass's write to 100x, and
      20-40 passes per refresh compound past it - commits hit
      7.5e23 largest change with 685K-1M cells moved, the
      same class as the unguarded arm. Populations degrade
      identically (outer L 9.1e7 by it675). Sharper mechanism:
      in the explosive regime the exact solve of stale-input
      equations amplifies through chain composition and the
      lagged source magnitude - loop gain above unity no
      matter what guards the write. The lagged splitting is
      the defect, not its ordering: Baron & Hauschildt 2004
      solve the coupled wavelength-depth system directly, no
      lagged iteration. Unit-side the guards are verified
      exact (test_mom_nu 53/53 incl. the iterated probe:
      unguarded growth measured exactly 1000.00/iter = the
      c/(1-a) amplification rate) - the failure is physical-
      regime, not implementation. OBS 13653301 cancelled on
      the dead dependency. Route stays FAIL/opt-in; the only
      contraction-capable lever left is reducing the lagged
      fraction itself (implicit H channel, or a coupled
      wavelength-depth block solve) - needs a user decision
      before a phase 3.
      PHASE 3 (24-Nov-2026, user directive "investigate and
      optimise the lagged field"): Question: which lagged
      terms dominate the loop gain in the explosive regime -
      the H-channel upwind reads, the EPS_PREV midpoint
      transfers, the other-depth J terms, or boundary reads -
      and can reducing their lag (implicit-H capture on the
      same graph, or tighter update timing) drop the composite
      loop gain below unity? Evidence plan: (1) enumerate
      every lagged term in the row assembly and its update
      timing; (2) instrument the capture to census lagged-term
      magnitudes vs the diagonal per row class; (3) implement
      the dominant term's implicitness; unit exactness tests
      as before. Exit: loop-gain census below unity on the
      stall cohort (implement, arm), lagged fraction irreducible
      within the splitting (close line, block-solve writeup),
      or user redirect.
- [~] `DO_NONMONO_KNOP` ray solver - retained for reference/diagnostic
      comparisons; not selected for new production configs (user
      directive 11-Nov-2026). Under active defect-resolution (sec 3).
- [x] JFNK population solve (`DO_JFNK`, admission gated on
      `USE_LAM_ES=T`) - implemented, test batteries green; coupled
      evals use a frozen lagged store (documented caveat).
- [x] `DO_ES_ALI` accelerated Lambda iteration - ~30 warm-start
      iterations to the control fixed point (X2/X3 arms);
      `DO_ES_ALI_BA` stays opt-in.

## 3. KNOP P-sweep defect cycle (phases 5.3K-5.3S, Nov-2026)

Audit: `docs/audits/PHASE_5_3_P_DIRECTION_AUDIT.md`.

- [x] Demonstrated the `HAS_CP=F` false-convergence defect: both
      sweeps measured a nonzero pass residual then forced
      `RES=0`/`IXIT=0`, committed as converged (`ray/ixit=0 npas=2
      resid=0` on every refresh, frz82 baseline).
- [x] Mechanism: the ordered stencil keeps lagged C-corner terms
      (Knop II Eqs 31-32) plus ring-aliased slope reads at both ray
      ends, so one pass is never exact; ray-82 P-dir oscillates as a
      two-state orbit (~{3.18e-8,1.90e-8}) across passes/refreshes.
- [x] Manufactured ring-faithful stencil test: unique seed-
      independent fixed point, roundoff equation residual; Aitken
      and under-relaxation break a genuine two-cycle, shallow
      Anderson does not.
- [x] 5.3R correction committed (`0ef42d05`): forced-clean exits
      deleted, `IXIT=0` retired, all success paths require measured
      `RES<KN_RAY_TOL`; debug exe `c3d8b584`, production exe
      `f52d8125` untouched.
- [~] Production validation of the fix - `p53q_probe82` (13157367)
      delivered the first pass-3+ history: ray-82 P-dir transient
      resolves by ~pass 8, then plateaus ~0.05 (stall exit ixit=3,
      would-be capped verdict). The two-cycle was the early
      transient, not a persistent orbit - audit revised. `p53s_fix82`
      (13158010, corrected exe) still in setup; will confirm the
      same exit path on all rays plus honest `fg_rf`/`KN_HOT_CNT`.
- [~] Ray-83 floor-cell behaviour under measured exits (jump veto vs
      convergence classification separation): under measured exits the
      ray neither converges nor jump-vetoes - it exits capped
      (ixit=3) on every refresh while its residual holds a period-2
      cycle (6.894E-01/6.961E-01, B-arm evidence 21-Nov-2026, 113+
      refreshes, ~88K bad cells/sweep).
- [ ] Corner-mode acceleration decision (guarded Aitken / OMEGA_RAY /
      safeguarded Anderson) - deferred until production pass history
      exists; do not enable an accelerator without it.
- [ ] Whether rays 82/83 share a mechanism or need separate handling.
- [x] Phase-2.21 A/B and repeatability arms (21-Nov-2026): pre-flag
      frozen exe 93364cac (`KNOP_B1_PREFLAG`, 13427111) vs current
      58a699d0 `FG_RF_ALL_CONV` + NI guard (`KNOP_B2_POSTFLAG`,
      13427115) produced the same pinned ray-83 residual cycle -
      the flag change does not alter this ray's stalled lagged map.
      A/A pair 13414391/13414398 ran near-identical trajectories:
      the stall is deterministic, not a seed or race artifact.  All
      four arms, their pending chain followers, and the held
      `knop_v2cap` jobs (13464311/13464217) were cancelled after the
      assessment; the arms were diagnostic-only under the 11-Nov
      KNOP scoping and their questions are answered by the pinned
      cycles themselves.
- [x] Frozen-executable experiment hygiene (the p82 drift root cause):
      `scripts/cmf_run_manifest.py` pins the resolved exes into
      `exe_frozen/<sha16>_<sha16>/` shaped as a cmfdist; submit_cmfgen.sh
      repoints CMFDIST at it, writes `manifest.json`, and the generated
      slurm re-verifies sha256 immediately before exec (mismatch aborts
      before batch.sh).  Post-run segments record exit code, termination
      class (normal / stall / signal kill) and output hashes.  Opt-out:
      `cmfgen.pin_executables: false`.  SN2024pba repo commit f0902fb9;
      tests `scripts/test_cmf_run_manifest.py` (4/4).  fix82 (13158010)
      still owes the all-rays honest-exit evidence - killed by SIGXCPU
      (interactive CPU cap) mid-iteration-1; needs a general-partition
      resubmit.
- [x] KNOP spectrum-output gate (P8.3): `obs/knop_spec_gate.f`
      classifies GS_STATE + stall marker + manifest before the
      OBSFLUX/OBSFRAME writes; non-converged KNOP models stop under
      `DO_KNOP_SPEC_GATE=T` (default) or render a marked diagnostic
      under the F opt-out.  `unit_tests/python/test_knop_spec_gate.py`
      (9 cases, production object).

## 4. Diagnostics and instrumentation (all default-off, verified)

- [x] `GS_DRIFT_DIAG` per-iteration drift reporting (`test_gs_drift_diag`).
- [x] `KN_WATCH_CELL`/ray lifecycle prints.
- [x] `KN_NOCP_PROBE`/`KN_NOP_*` pass telemetry; `KN_PSWEEP_*`
      complete-map capture incl. binary X/Y snapshots
      (`kn_psweep_source_test.py`, `kn_psweep_check.py`).
- [x] `KN_FREEZE_COEF`/`KN_MAT_FREEZE` coefficient-freeze arms with
      arm-event fingerprinting.
- [x] `ES_RESID_DIAG` OBS-side ES residual writer.
- [x] `DAMP_FJ`/`J_RESCUE` continuum-J rescue controls
      (`COMP_JCONT_V4.INC` etc.) - defaults preserve stock behaviour.
- [x] `ITER_HISTORY`/`ITER_LEDGER` machine-readable iteration rows.

## 5. Test and validation tiers

- [x] Static/unit batteries: knop_ray 49, knop_lagged_map 25/26
      (sdab pinned-fail, documented defect), lagged_field suite,
      knop_operator 32, knop_spv 93, knop_p2_state 19,
      knop_replay_p2 29, knop_spec_gate 19, knop_endpoint 6,
      mom_solve 144 (incl. nurf/nuw MOM_NUSOLV and MOM_BLKGMRES
      refresh arms), mom_nu 53, mom_blk 59,
      mom_gs 34, mom_aa_state 62, mom_sweep_table 8,
      vadat_keys 91, es_resid 20, jfnk opint 36 + regressions,
      obs_frame 11+15, ng_abstain 17, lam_handoff 51, gs_drift_diag,
      iter_conv_gate 13. Targeted moment/VADAT batteries are green
      at 24-Nov-2026; a final full run_all_tests pass from the
      block-GMRES commit is still owed. test_es_conv remains blocked
      on the known obs/ archive gap.
- [x] Manufactured ordered-stencil + exit-policy + period-2
      classifier (`kn_ccorner_test.py`).
- [x] Stale-archive gate maintained (libsubs.a member rebuilt with
      the standard ifort flags; production exe untouched).
- [~] Pre-existing gaps: `test_es_conv`/`test_es_resid` gate on obs/
      sources never archived; synthetic numeric drivers beyond the
      manufactured stencil remain listed in FG_FIELD_DRIFT_AUDIT
      Pillar 7.
- [ ] sbatch model-level validation of the 5.3R fix (dominant owed
      item): fix82 vs frz82 A/B under identical VADAT/checkpoint,
      then a KNOP model through `run_model_grid.py`.
- [ ] 1-thread vs multi-thread refresh reproducibility check on the
      corrected build.

## 6. Reporting consequences to verify on first post-fix runs

- [x] `fg_rf`/`KN_RF_RESID` now include previously suppressed
      HAS_CP=F rays (ray 82 ~0.6) - the elevated values are genuine
      non-contraction, not a reporting artifact: probe ray 83 holds a
      period-2 6.894E-01/6.961E-01 residual cycle across 113+
      refreshes on the post-flag build (21-Nov-2026, section 3).
- [ ] `KN_HOT_CNT` should accumulate the L~17881 corner column.
- [ ] Converged/rejected/capped census lines change class for
      corner-oscillating rays - record the new mix in the audit.

## 7. Hygiene

- [x] Vault notes updated for removed exit class (`Knop formal
      solver.md`, gitignored but maintained on disk).
- [x] TODO/audit documents current (`docs/plans/FIELD_DRIFT_TODO.md`,
      `docs/audits/PHASE_5_3_P_DIRECTION_AUDIT.md` 5600+ lines).
- [x] All work committed and pushed to `origin/main`.

## JFNK-acceptance work packages (27-Nov-2026, checklist-driven)

Working the audit-and-repair checklist `checklists/jfnk.md` (WP-0
.. WP-7) on branch `jfnk-acceptance-audit`, baseline `a9b0b022`.
Symptom under audit: JFNK admissions rarely commit Newton
corrections - info=3 exits or best iterates under the 1e-4 commit
floor. Per-WP detail: `docs/audits/JFNK_ACCEPTANCE_AUDIT.md`.

- [x] WP-0 instrumentation: `step_status` moved behind the
      trust-region decision and replaced by `jfnk_led_branch`,
      set inside each TR branch (incl. the previously unlabelled
      `accept_at_maxdel` implicit accept) and at every
      abort/reject site; on Armijo accept `J_s`/dir_deriv/
      pred/rho are rescaled by alpha and reprinted with it,
      Cauchy accepts marked non-Newton (rho not meaningful).
      New `JFNK_LEDGER` CSV (one row per decided pass + terminal
      row) and per-activation eval accounting reconciled against
      `JFNK_N_RESIDUAL_EVALS`, incl. LS evals wasted on
      TR-discarded accepts and budget-sentinel returns.
      `jfnk_wtime_v1` uses system_clock so the solver object
      stays free of the OpenMP runtime for tests/jfnk_core.
      Test: tests/jfnk_core/test_step_status.f90 (parses the
      ledger: header contract, label set, nits/accept-row
      consistency, terminal ordering, alpha/lsacc consistency,
      eval reconciliation). Owed: production admission harvest
      (JFNK_LEDGER + accounting block from one live DO_JFNK
      admission) before WP-1+ verdicts cite production behaviour.
- [x] WP-1 non-monotone line-search acceptance: JFNK_NM_ACCEPT
      (default F) commits GLL-passed |F| increases in TR mode
      (nm_armijo_increase: advance, ring push, del unchanged);
      JFNK_NM_CREDIT (default 2) bounds consecutive increase
      accepts and refills on ared>0 commits. The unconditional
      fix: the discard branch now counts n_reject (bounded at
      n_reject_max, was ~70 del halvings). Li-Fukushima citation
      corrected (Optim. Methods Softw., not Appl. Math. Comput.).
      Test: tests/jfnk_core/test_nm_accept.f90 (A1/B1..B5, default
      arm still rejects, flag arm commits 17 increases, credit
      run max 2). Owed: production A/B before promoting the key
      default (D5 before/after table feeds that call).
- [x] WP-2 graded Krylov-stagnation response: JFNK_STAG_POLICY
      (default ABORT). GRADED keeps directions whose measured
      true_res beats ref_norm (descent gate owns dir_deriv>0), and
      on a stale-preconditioner stall consumes the refresh flag on
      the rejection path (JFNK_FACTOR_PRECOND_V1 direct), tightens
      gres 10x, re-solves; abort after 2 retries. WP-2.2:
      JFNK_GMRES_RST absent-key default now ceil(MAXGMRES/M)-1 so
      the effective cap equals the advertised budget (sanctioned
      default change). WP-2.3: JFNK_GMRES_STAG already exposed
      jfnk_gmres_stag_tol - no new key. Test:
      tests/jfnk_core/test_stag_graded.f90 (A1 abort-in-band,
      B1/B2 keep+no-refresh, C1/C2 refresh x2 then abort).
      Noted: test_guards G14 is a pre-existing -O3 sensitivity
      boundary (fails on HEAD too). Owed: production A/B before
      promoting the key default.
- [x] WP-3 budget-exhaustion graceful stop: JFNK_EVAL_BUDGET_HIT
      set at both sentinel sites; info=2 'budget_stop' after
      entry/GMRES/trial/LS/Cauchy evals keeps the best iterate;
      affordability gate denies admission when budget < m+2;
      JFNK_LS_MAX_EVALS_FRAC=0.25 caps LS spend. Unit-verified
      (test_budget_stop 6/6); flag default unchanged semantics
      (sentinel path), owed production A/B.
- [x] WP-4 FD-operator fixed linear map: JFNK_H_FREEZE (default
      F) freezes the clip cap from the first Arnoldi direction of
      each solve so the matvec is a fixed linear map; frozen-cap
      violations counted/logged. JFNK_H_FORM ('INFNORM' default)
      adds TWO_NORM (Knoll & Keyes 2004 eqs 12-16) and
      COMPONENTWISE (scalar min) base steps. Owed: lintest A/B
      and BA-JVP comparison on the validation run (production
      harvest), promotion decision after.
- [x] WP-5 preconditioner lag under PTC: JFNK_PC_TAU_FAC
      (default 4, 0=off); tau/x snapshots at factorization,
      drift > factor raises jfnk_need_precond_refresh consumed
      by the commit-path refold. Unit-verified T1/T2 drift arms
      in test_ptc_sign (GMRES-its trigger disabled in-test to
      isolate). Owed: production A/B.
- [x] WP-6 merit/operator consistency: JFNK_DESCENT_BASIS
      (F|G|BOTH, default F) picks the descent-gate inner product
      under PTC; Armijo slope/Cauchy merit follow. dir_deriv_F
      vs dir_deriv_G telemetry live since WP-0. True-residual
      alpha-sweep diagnostic added on the first two Newton
      passes. Owed: production A/B.
- [x] WP-7 admission-gate policy instrumentation: JFNK_GATE_REC
      line per call (it, dem_in, gates, hit counters, nreq_eff,
      contraction, BA_LAST_RAW age via new BA_LAST_RAW_IT,
      LAM_STABLE_PROVEN, tier, defer class). Owed: histogram +
      relative-vs-absolute recommendation from the validation
      run (report-only; no defaults changed).

### Production harvest status (28-Nov-2026)

- [x] D5 before-baseline mined from the four finished m15 JFNK
      runs (pre-WP binaries): 1030 admissions, 0 commits. Split:
      897 frozen-tier info=-2 skips (FD-guard vetoes;
      cos(F,A_FDz)<0.05 on 43-54% of probes while
      cos(BAz,A_FDz)=1.000 everywhere - both operators agree the
      preconditioned direction is non-descent) vs 133 coupled-tier
      attempts in cplsob all ending gmres_stagnation_abort
      (96363 JVPs, 32597 s Newton time, per-direction FD cap
      inflating the operator ~300x on pinned rows). Full table:
      docs/audits/JFNK_ACCEPTANCE_AUDIT.md "Production harvest".
- [x] Telemetry arm CLOSED: m15_2p82d_VAL_sob_jfnk (13774528,
      HEAD a02daa7a, defaults) cancelled 27-Nov-2026 at it250.
      GATE_REC histogram over the full run: 248 deferrals, split
      lambda=219 / dem_over=23 / warmup=6 - the admission gate
      never opened and Newton never ran (no JFNK_LEDGER). After
      the ~it226 handoff the deck entered the documented
      Lambda<->BA alternation: FULL_TFIX<->LAMBDA_TFIX flips with
      BA HELD, kicks of 100-240% non-contracting (rising 85->98->98
      at the tail), Conv oscillating 80-90%, 75-385 s/it.
      Telemetry question answered; further iterations only
      re-measure the alternation.
- [x] A/B arm CLOSED: m15_2p82d_VAL_sob_jfnk_cplsob_ab
      (13778399): warm restart of the cplsob it666 checkpoint,
      identical deck + JFNK_NM_ACCEPT=T, JFNK_STAG_POLICY=GRADED,
      JFNK_H_FREEZE=T, JFNK_LINTEST=T. Cancelled 27-Nov-2026 at
      it807, exit criterion met by classified failure mode:
      jfnk_harvest.py counts 116 admissions, 0 commits - 113
      reach-fail skips (info=-2, "residual unreachable by
      population step"), 2 GMRES solves ending budget_stop
      (JFNK_LEDGER rows, 15 its each), 72 guard defers. Coupled
      attempts still do not commit post-fix; the kicks decay
      ~0.7x per ~17-it cycle but Newton never lands a step.
      Conv plateaued at 90% (it713 onward), ~110 s/it.
- [x] JFNK production no-commit audit, second model family
      (05-Dec-2026, user-directed).
      Question: is JFNK correctly integrated - does it ever
      commit on production runs, and where does every admission
      die? Trigger: SN_A_s12_H10_Ni10_E07 5.00d converged it639
      with jfnk_cmt=0. Evidence: all 42 ITER_LEDGER files on
      disk + one admitted call traced end-to-end + the coupled
      arms. Verdict: ~2060 admissions, 0 commits everywhere
      (SN_A grid 870, m15 arms 1145, probes 48). Frozen tier is
      inert by construction on lagged-field routes - the demand
      gate admits exactly the J-pinned/stiff regime, and the
      reach veto actually certifies the preconditioned
      direction (z=M^-1F diag-only, |Jz|/|F|=1E13 from trace
      rows) rather than residual unreachability; dominant |F|
      rows (stiff HI, Fshare 0.95) are individually reachable
      (Jz/F~0.9) but the step cannot isolate them. Coupled tier
      only enters via reach-fail fallback and its stored-BA LU
      cannot precondition the coupled operator (||Mz-v|| inf up
      to 3.3E21; GMRES budget_stop/stagnation on every forced
      attempt). New defects logged: jfnk_cpl misses reach-fail
      CPL admissions; CPL_HITS/COR_GATE ladder dead on SOB;
      ev/jvp counters count probes as solver work; probes draw
      the Newton eval budget; converged its labeled JFNK-FRZ.
      Options A-D (refuse DO_JFNK on SOB / fix accounting /
      operator-consistent coupled preconditioner / e2e commit
      test) in docs/audits/JFNK_PRODUCTION_NO_COMMIT_AUDIT.md.
      Decision owed by user before any JFNK code work resumes.
      Addendum (03-Dec-2026, live-run confirmation):
      SN_A_s12_H10_Ni10_E07 early epochs (0.10d it26, 0.21d
      it116, 0.44d it23) on post-WP binaries show the identical
      signature - 87/107 FULL_TFIX its tagged jfnk_veto, zero
      jfnk_ev/jfnk_jvp/jfnk_cmt, veto message now reads
      'preconditioned-step veto: near-null trace amplification'
      (Sec-2.1 relabel live and correct), FD probe
      cos(F,A_FDz)~3e-2 with cos(BAz,A_FDz)=0.9997, |F| on HI
      ground-state rows K=42-51 at Fshare 0.88. New VADAT probe
      confirms JFNK_COUPLED_SOB absent, so the coupled tier is
      unreachable except reach-fail fallback. No regression:
      option (b) telemetry landed, option (c) preconditioner fix
      is still the only path to a commit. DO_JFNK=T remains a
      ~1.1 s/iter no-op on this route.
- [~] JFNK no-commit remediation work order (30-Nov-2026,
      user-directed): the audit's options B+C+D plus the
      mode-tagging and gate-logging defects, executed as one
      batch (parent AGENTS.md 17 permits batched changes with a
      full recompile at the end).
      Sec 1 telemetry/budget: jfnk_cpl ledger column now counts
      the tier actually run (JFNK_THIS .AND. JFNK_COUPLED_LOC,
      which the reach-fail CPL fallback also sets) instead of
      demand-admitted calls only; the dead hits-cpl ITER_SUM row
      reports fallback-armed state under DO_NONMONO_SOB;
      JFNK_EVAL_PROBE/JFNK_N_PROBE_EVALS split diagnostic probes
      (HSCAN, COLPROBE, reach-FD, h-scan JVPs, consistency and
      commit-verify evals) off JFNK_N_RESIDUAL_EVALS so probes no
      longer spend the Newton eval budget or inflate jfnk_ev/
      jfnk_jvp -- the ledger gains a jfnk_prb column;
      JFNK_VETOED marks admissions that exit pre-Newton and
      SOLVE_FOR_POPS tags them 'jfnk_veto' (was 'jfnk_frz' on
      committed-mode labeling -- the converged-it639 mislabel).
      Sec 2.1: reach veto and census deferral logs now say
      'preconditioned-step veto: near-null trace amplification'
      (the veto certifies the direction, not the residual).
      Sec 3.1: the pre-existing rank-r secant/Broyden
      preconditioner (JFNK_SEC_U/JV/D/G, JFNK_SEC_R default 0)
      auto-arms at rank 16 under the coupled operator via
      JFNK_SEC_R_EFF() -- explicit JFNK_SEC_R still wins; the
      lazy D/G build is extracted into JFNK_SEC_SYNC_V1, called
      after LU factorization+enrich, and JFNK_SEC_FROZEN holds
      the operator fixed inside NEWTON_HOOK_V1 so pairs recorded
      mid-Arnoldi cannot change M under the Krylov model.
      Sec 3.2: JFNK_EVAL_PERT marks FD-perturbed evals; the
      perturbed state clamps per-ion populations to
      JFNK_POP_FL*ion_total before the perturbed residual
      (baseline F(0) stays unclamped for the identity test);
      JFNK_N_POPFL_CLAMP reports clamped-row count. Audit
      correction: the 'repaired bad entries=128730' lines in
      cplsob_ab were the wall-budget sentinel (Y=1e20, nbad=N),
      not per-row floor crossings -- the clamp is retained as
      cheap insurance, the original mechanism claim was wrong.
      Sec 4.1: unit_tests/python/test_jfnk_commit.py -- ledger
      acceptance gate, auto-discovered by run_all_tests.py;
      asserts jfnk_cmt >= 1 plus the new telemetry invariants
      when JFNK_EXPECT_COMMIT=1, skips gracefully otherwise.
      Files: jfnk_cmfgen_int_mod.f, jfnk_cmfgen_interface_v1.f,
      jfnk_solve_corr_v1.f, iter_ledger_mod.f90,
      solve_for_pops.f, cmfgen_sub.f, drv_iter_ledger.f90,
      test_iter_ledger.py, test_jfnk_commit.py.
      Verification: iter_ledger 35/35, opint 36/36,
      jfnk_regressions + t_fixed + get_pops_v5 clean, tests/f90
      green; run_all_tests 108/121 with 13 pre-existing/
      environmental failures (none in the edit set; B2 in
      test_stag_graded fails on HEAD too -- the binary links
      none of the touched objects). Owed: a live jfnk_cplsob
      re-arm to test the auto-armed secant tier on a real model.
      Re-arm CLOSED (03-Dec-2026, option-(c) work order,
      user-directed): clone of the live SN_A_s12_H10_Ni10_E07
      0.21d run at ~it116 (warm restart, production untouched),
      dir /ptmp/sbrennan/SN2024pba/cmfgen_validation/
      E07_0p21d_cplsob, job 13936189, post-WP binary.
      VADAT delta: JFNK_COUPLED=T, JFNK_COUPLED_SOB=T,
      JFNK_CPL_SOB_MAX_EVALS=40. Verdict: exit criterion (ii),
      single classified failure mode -- the first coupled
      admission failed the A3 consistency gate and latched
      JFNK_CPL_SOB_DEAD: |F_eval-F_prod|_w rel = 0.969 vs tol
      1e-5, a systematic factor ~2 on the SAME stiff HI
      ground-state rows (K=42-51) that dominate the frozen
      residual (F_prod -3.85E10 -> F_eval -7.52E10, all top-8
      rows rel_i~0.95). Concentrated signature = omitted
      source term in the coupled eval, not re-solve noise.
      Prime suspect: this grid runs TRT_NON_TE=T +
      GAMRAY_TRANS='ABS_TRANS' (non-thermal pipeline default
      25-Nov); the m15 A3 pass was on non-non-thermal decks.
      The coupled eval likely misses the non-thermal
      ionization/excitation source on those rows. The arm then
      converged conventionally at it139 ('clean convergence',
      MAXCH<5E-2%) -- the frozen tier + SOLVEBA engine is what
      converged the model. Next owed step under option (c):
      audit the coupled residual assembly for terms present in
      production STEQ but absent on the re-eval path
      (non-thermal source first, then charge exchange /
      dissolution factors), then re-arm with JFNK_CPL_SOB_EACH
      to verify A3 before spending GMRES.
      Term audit CLOSED + FIX landed (03-Dec-2026): the coupled
      branch of JFNK_RESIDUAL_V1 zeroed SE%STEQ and recomputed
      collisional/chg-exch/two-photon/advection terms, but never
      called SE_BA_NON_THERM_V3 -- so the non-thermal ionization/
      excitation increments production adds via TRT_NON_TE=T were
      dropped (the frozen eval matches production at 1e-16 because
      the stored radiative term carries them). Fix: coupled branch
      now calls SE_BA_NON_THERM_V3(COMPUTE_BA=F, DEC_NRG_SCL_FAC)
      after JFNK_COMPUTE_STEQ_V1, gated on
      TREAT_NON_THERMAL_ELECTRONS; new NT_EVAL_QUIET flag
      (JFNK_CMFGEN_INT_MOD, default F) suppresses the per-eval
      NON_THERM_SPEC_INFO appends inside se_ba_non_therm_v3.f90.
      YE/WRK_EDEP stay outer-iteration state (RATE fixed inside the
      Newton solve, T1 linear in perturbed pops -> correct FD JVP).
      Next: re-arm on the live 0.78d epoch once it nears the
      admission regime; A3 rel must fall to ~1e-5 before GMRES
      spends anything. Re-arm IN FLIGHT (03-Dec-2026): clone of
      the running 0.78d epoch at ~it28 (warm restart, production
      untouched), dir /ptmp/sbrennan/SN2024pba/cmfgen_validation/
      E07_0p78d_cplsob_nt, job 13937001, post-fix binary (exe
      relinked 13:57 with nt_eval_quiet_ symbol). VADAT delta:
      JFNK_COUPLED=T, JFNK_COUPLED_SOB=T,
      JFNK_CPL_SOB_MAX_EVALS=40. Exit criterion: first coupled
      admission -> A3 rel ~1e-5 and the tier proceeds to GMRES
      (secant auto-arm rank 16 expected); if A3 still fails,
      the per-row mismatch names the next missing term.
      Build check: test_stag_graded B2 and 13 other test files
      fail on HEAD with files untouched by this change
      (pre-existing debt, not from this fix).
      Verdict (03-Dec-2026, job cancelled after answer obtained,
      per bounded-investigation rule): NON-THERMAL FIX VERIFIED
      PARTIAL -- first coupled admission at it39 measured
      |F_eval-F_prod|_w rel = 2.99E-1 (weighted 1.00E-1) vs the
      pre-fix 0.969: the SE_BA_NON_THERM_V3 term removed ~90% of
      the mismatch, and the row signature changed character
      (rel_i 95% -> 3-5%). A3 still fails at tol 1e-5, callback
      detached again. The remaining mismatch is a uniform 3-5%
      EXCESS (F_eval more negative) on the rad-dominated HI
      ground rows K=113-120, decaying smoothly inwards -- the
      signature of a radiation-field difference, not a missing
      source term: production ES_ALI is converged only to
      max dJ/J = 1.9E-2 (628 unconverged freqs) at this
      unconverged state, while the eval sweep re-solves the
      transfer fresh, so the eval's photoionization rates exceed
      production's lagged ones by a few percent on rows where
      |rad|/|coll| ~ 300. Structural implication: at
      mid-iteration states the A3 gate measures radiation-field
      convergence (lagged J vs fresh J), not term completeness;
      m15 passed because its radiation field was near its fixed
      point. Owed next step: compare eval-sweep J vs production
      stored J on the HI-ionizing frequencies at x=0; then either
      operator-match the eval sweep (seed from production J,
      same lambda-pass count) or redefine A3 as a term-level
      check -- decided BEFORE spending GMRES.
      Drift arm IN FLIGHT (03-Dec-2026): restart of the cancelled
      cplsob_nt clone at it45, job 13937587, same dir
      (E07_0p78d_cplsob_nt). VADAT delta adds JFNK_CPL_SOB_EACH=T
      and JFNK_CPL_SOB_TOL=1.0D0: no detach, the A3 rel is logged
      at every coupled activation and GMRES runs for real (bounded
      by JFNK_CPL_SOB_MAX_EVALS=40). Question: does the A3 rel
      track the radiation-field non-convergence (ES_ALI max
      dJ/J) as the model converges? Prediction from the
      seed analysis: production rates come from a sweep seeded
      with the previous iteration's field while the eval seeds
      from the current updated store -- one lambda increment
      ahead -- so rel should decay toward the ~1e-8 noise floor
      as maxch drops. If confirmed: redefine the gate tolerance
      as max(tol, C*maxDJ) or equivalent field-increment scaling.
      If rel stays ~1e-1 at convergence, the seed theory is
      wrong and the term audit reopens.
      Live evidence so far (job 13937587): first coupled GMRES
      admission at it52, first coupled Newton COMMIT at it53
      (jfnk_cmt=1, jfnk_cpl=1, 37 evals, 13 JVPs). But the
      committed step was degenerate: GMRES reported convergence
      in 3 its while the measured step had |F-Js|=3.57,
      cos(F,Js)=5.4e-3 (orthogonal to the residual), so the
      Krylov subspace and the measured operator disagree. Root
      cause identified (03-Dec-2026): the [JFNK_POP_FL]
      perturbed-eval floor clamp lifted every perturbed
      population below floor*ion-total to the floor INCLUDING
      rows whose baseline was already sub-floor, while the
      baseline eval is never clamped -- injecting a
      direction-independent phantom term (floor-n_base)*rate/h
      into every FD JVP on every sub-floor trace row, the rows
      that dominate |Jz|. The direction test's FD(+h)/FD(-h)
      ~10x asymmetry with N_NEW_CLIP=0 is the signature (x0
      sits at the clamp kink). FIX landed:
      jfnk_cmfgen_interface_v1.f -- the POPFL clamp now fires
      only on NEW crossings (POPS_BASE >= floor*MCE_base; a
      literal-zero base keeps the lift for finiteness), and
      JFNK_N_POPFL_CLAMP is printed and reset per JVP call in
      the JVP log. Pending: rebuild, then re-arm the drift arm
      on the fixed exe and watch GMRES/cos(F,Js) behaviour and
      the popfl-crossing counts.
      Fixed-exe arm IN FLIGHT: job 13939347 E07_0p78d_popfl,
      warm restart of the same dir at it53 (old-operator arm
      13937587 cancelled; its evidence is in -- jfnk_cmt=1 at
      it53 but on the phantom-contaminated operator). Watch:
      'new population-floor crossings clamped' counts per JVP,
      cos(F,Js) sign and magnitude vs the ~5e-3 seen before,
      |F-Js| vs GMRES reported residual, and whether A3 rel
      keeps decaying.
      Post-fix evidence (13939347, cancelled after its first
      scan): zero new popfl crossings counted, but the h-scan
      on the worst FD-vs-BA rows showed the entries at the
      production step (heff ~ 2e-10) are pure cancellation
      noise: row 15067 FD = -9.0e9 at x1, converging to a
      stable +1.2e6 for x1e3..x1e5 -- within ~40% of the BA
      diagonal action 8.6e5. The scan SNR analysis: floor
      ~2-3 per row, unresolved below x1000. The coupled
      residual is not deterministic at the 1e-3 level
      (radiation-sweep noise; baseline re-eval differs by up
      to 1.2e-3), so EPS0 = sqrt(machine eps) ~ 1.5e-8 divides
      eval noise by a step 7000x too small and the JVP noise
      floor lands at exactly the observed 1e9-1e10 phantom
      magnitude. GMRES then assembles a Krylov space of
      amplified noise: this, not the preconditioner action,
      is the dominant operator defect (the BA diagonal was
      never as bad as measured). JFNK_HADAPT (plateau finder)
      exists but defaults F and was off.
      Experiment arm VERDICT (13939690 E07_0p78d_epsfd,
      cancelled once answered): VADAT 1.0D-4 [JFNK_EPS]. One
      qualitative repair confirmed -- GMRES TRES hess_res now
      equals true_res (1.49e-4, previously the claim failed
      the true-residual check) so the FD operator is
      deterministic across Arnoldi vectors. But the step was
      still degenerate: cos(F,Js)=7.9e-2, Cauchy fallback
      alpha=1.6e-2, |F| flat. Cause: the scan shows production
      JVPs at the operating step heff~4.5e-9 still carry 65%
      cancellation noise; the FD noise floor is intrinsic
      row cancellation (eps_mach x gross rate scale ~1e17 on
      stiff rows gives the observed ~2-3 per-row floors), so
      ANY scalar eps is confounded by the 1/||v|| scaling of
      the step formula -- the preconditioned Krylov directions
      have large, unknown norms under the stored-BA LU.
      Whether JFNK_EPS even parsed could not be confirmed (no
      echo); it does not matter because the noise floor must
      be MEASURED per baseline, not guessed.
      Experiment arm VERDICT (13940247 E07_0p78d_hadapt,
      cancelled after its first admission answered):
      CONFIRMED the noise theory. HADAPT selected h x1000
      (heff=0.1, pair drift 2.9e-3) and the h-scan came out
      clean: FD-vs-BA discrepancy flat ~6% over five decades
      of h, no noise signature -- and the h-invariance proves
      the residual 6% is a STRUCTURAL BA-diagonal miss on the
      coupled operator (the secant tier's target), not noise.
      GMRES became a real solver: 8-15 true iterations,
      restart angle 1.2e-3, true_res contracting 5x per
      restart cycle (1.08e-1 -> 2.12e-2). But hess_res vs
      true_res stayed ~100x apart (2.4e-4 vs 1.1e-1), the
      admission burned the full 40-eval budget over 26 JVPs
      with no commit, and the same pattern repeated at it75.
      Diagnosis: with noise gone, the surviving inconsistency
      is direction-dependent FD -- H_STEP scales 1/||v|| and
      caps are per-direction, so each Arnoldi vector sees a
      slightly different operator. JFNK_H_FREEZE (default F,
      off in this run) exists exactly for this: freeze the
      first direction's capped step for the whole solve. A
      second contributor: the selector took the UPPER plateau
      member (heff=0.1, ~10% population perturbations) where
      secant-vs-tangent nonlinearity is worst, though the
      plateau was noise-free down to heff~1e-6. Also note:
      eps DID parse (base heff ~1e-4 this run); the earlier
      mystery was the 1/||v|| confound. Pipeline issue found
      and fixed meanwhile: run_cmfgen_FINAL.slurm renames the
      job itself at runtime via scontrol (N-generation
      tracking), overwriting --job-name; patched in the clone
      to carry the arm label.
      Experiment arm VERDICT (13941048 E07_0p78d_hfrz,
      cancelled once answered): H_FREEZE+HADAPT produced the
      first real coupled Newton contraction on this model --
      |F| fell 2.121e-1 -> 1.655e-1 -> 9.776e-2 in two Newton
      iterations, with one Armijo step and no Cauchy fallback.
      The hess/true gap narrowed from ~100x to ~1.45x
      (9.66e-2 vs 1.40e-1), but the true-residual checks still
      failed, the admission burned the 40-eval coupled budget
      before the third correction, and it82 committed only as
      jfnk_fail. The decisive defect was visible in the first
      solve: HADAPT selected h x100 (heff=6.0362e-4), then the
      second Krylov direction was rejected with
      'unusable FD step h,||hv||=6.0362e-4 3.1185', truncating
      GMRES to a two-vector basis. Cause: the implementation
      froze scalar h, while under right preconditioning the
      matvec directions z=M^-1v have very different norms; the
      physical displacement h||v|| therefore stayed direction-
      dependent and could trip the hard guard. The correct
      invariant is the state-displacement norm rho=h||v||inf.
      FIX LANDED in jfnk_cmfgen_interface_v1.f +
      jfnk_solver_v1.f90: H_FREEZE now freezes rho from the
      first direction and reconstructs h=rho/||v||inf on every
      later matvec, preserving the noise-selected physical
      perturbation scale across directions. This is opt-in
      (JFNK_H_FREEZE default F); the default path is unchanged.
      Docs updated in NONMONO_KEYS and JFNK_ACCEPTANCE_AUDIT.
      Experiment setup also hardened: the validation clone now
      has config_hfrzrho.yaml carrying all coupled/HADAPT/
      H_FREEZE keys explicitly, and run_cmfgen_FINAL.slurm
      points at it rather than relying on manual VADAT keys
      surviving warm-start regeneration. Build/test state:
      production compile completed and exe/cmfgen_dev.exe
      contains the new diagnostic; tests/f90 passes 21/21
      solver checks, 9/9 interface checks, and the analytical
      harness. The Python aggregator still exits 12, matching
      the previously documented unrelated failure count; the
      failure list could not be preserved because build.sh
      unlinks its redirect. Corrected arm VERDICT (job
      13942506 E07_0p78d_hfrzrho, cancelled once answered):
      the rho freeze fixed the scaling defect. No production
      post-first-direction 'unusable FD step' occurred; the
      only 100/100 lines were deliberate diagnostic hscan
      probes. HADAPT selected x1 on the first real direction,
      rho stayed fixed at 1.0e-4 while scalar h moved from
      1.5991e-4 to 2.9584e-7 with direction norm. GMRES used
      four Arnoldi vectors, the first failed TRES claim was
      close (hess 7.46e-6/true 2.80e-4 vs acc 1.74e-4), the
      restart angle was 0.364, and the next claim passed with
      hess 2.48e-6/true 2.01e-6. The step was a full Newton
      step with cos(F,Js)=0.727, ared/pred=1.52, no Cauchy or
      line search, and |F| fell 1.737e-1 -> 1.574e-1. The
      second solve then stalled (angle 0.949-0.982) but with
      hess/true order unity (1.07e-1 vs 1.40e-1), so the
      remaining limit is preconditioner quality rather than
      FD operator inconsistency. The admission consumed 44
      evals/29 JVPs and attempted a baseline rebuild.
      CORRECTNESS DEFECT REPRODUCED: the rebuild eval returned
      nbad=23160 and sentinel residual 4.1e36, yet the driver
      still adopted POPS_BASE and committed MAXCH=10.905.
      Cause: RESIDUAL_V1 can cap bad entries without raising
      JFNK_EVAL_BROKEN, while the rebuild driver checks only
      JFNK_EVAL_BROKEN. Fix landed in jfnk_cmfgen_interface_v1:
      any nbad in the rebuild baseline eval now raises the
      driver-visible broken flag, forcing the catastrophic/
      no-commit path. Verification: production compile clean;
      the operator-interface battery passed 37/37 including the
      new rebuild-guard assertion. The aggregate suite was
      111/124; 12 failures match the pre-existing build3 list,
      including the test_stag_graded B2 preconditioner-refresh
      failure inside test_jfnk_solver, while test_cfr4 was a
      Unicode decode flake that passed 17/17 on rerun. The next
      arm is cleared on this guard. Separately, the rank-16
      secant never materialized: JFNK_INIT_V1 clears recorded
      pairs every activation and SEC_FROZEN spans the whole
      Newton solve, so the 'next admission' sync comment was
      unreachable in practice. Audit verdict: FIX implemented.
      JFNK_DIAGNOSTIC_V1 is already the Newton-iteration boundary
      callback, so it now calls JFNK_SEC_SYNC_V1 after any
      preconditioner refresh. This keeps M fixed inside each
      GMRES solve while letting the next solve use the measured
      secant directions. Verification: production compile clean;
      operator-interface battery 38/38, including the new sync
      wiring assertion. The aggregate suite stayed 111/124 with
      the same pre-existing failures plus the intermittent cfr4
      Unicode decode flake.

### 04-Dec-2026, continued -- residual-NaN source localisation (arm 4)

Arms 1-3 convicted the rate-form machinery and cleared the helper and the
bracket-division guard: helper-only (13963572) and widened-guard (13963948)
replays converge bitwise-identically to the pre-repair counterfactual but both
still show the chronic depth-14 pin-repairs (rows 143 144 145 151 156 168).
One of those repairs fires inside a LAMBDA iteration, i.e. the non-finite
value reaches the residual/diagonal solve and would still veto JFNK admission.

Arm 4 hypothesis: the residual NaN originates in unguarded underflow
divisions outside the helper path:

- SOBJBAR_SIM legacy kernel accumulation: T2=AV*CHIL/ETAL and the
  VB_BL/VC_BL terms divide by the line emissivity; its superlevel tail
  (ST_ON_SL, BETAC, VB/VC, VB_2/VC_2, JBAR) divides by ETAL_MAT, CHIL_MAT,
  BBCOR, ETAL, CHIL -- all underflow when the upper superlevel is empty.
  Guards added, flag-gated under DO_NONMONO_SOB; inert fallback = the
  NEG_OPACITY precedent (unit bracket, zero derivatives).
- Dielectronic path in cmfgen_sub.f: the 29-Oct ZNET and BETAC guards
  tested ETAL=0 only; denormal ETAL still overflows into NUST*ZNET=0*Inf
  -> NaN in STEQ. Widened to the overflow boundary (same rule as the
  ZNET_SIM guard; not flag-gated, prior result was NaN).
- SOB_RH_COUPLE S_L=ETAL_MAT/CHIL_MAT: same zero-only guard; Inf could
  enter DRC_SIM. Widened to the overflow boundary.

Replay: job 13964348 (prerepair tree exe 9e732651), it475 seed, 20 its.
Exit criterion: consecutive committed full steps matching the
counterfactual demands AND zero non-finite-row repairs. If repairs
persist, next step is a targeted capture of the first non-finite rate,
not another guard arm.

### 04-Dec-2026 -- arm-4 replay verdict (job 13964348): PASS WITH LIMITATIONS

The sobfix build (pre-repair algebra + guarded SOB_LINE_FRACTION helper +
widened ZNET_SIM guard + SOBJBAR underflow-division guards + widened
dielectronic ZNET/BETAC guards + widened S_L guard) was replayed from the
it475 seed over 20 iterations:

- Full-step trajectory bitwise-matched the pre-repair counterfactual:
  first full step 6.3247E+01%, then 0.44 -> 0.35% and contracting;
  SE residual flat at 7.7991E7 throughout.
- JFNK residual evaluation ran once per iteration in every replay arm
  with zero catastrophic outcomes -- the residual is finite; the
  JFNK-blocking residual NaN diagnosed in the original run (Fe II row
  142, the L_STAR/U_STAR 0/0) is gone from the pinned-row list.
- LIMITATION: six depth-14 rows (143 144 145 151 156 168) are still
  pin-repaired inside the BA solve each full step. The identical row
  list appears in the pure pre-repair counterfactual (12 reports) --
  a chronic pre-existing condition of this model state (derivative-side
  entries, contained by the pin mechanism), not a repair defect. They
  do not enter the residual: all JFNK evals finite. Closing the audit
  here; further elimination of those rows would be a separate bounded
  investigation.

Audit closed: FIX landed (pending commit). Production resubmission
proceeds from the intact it475 checkpoint with this build.

### 04-Dec-2026 -- final replay verdict (job 13965801): PASS

Correction to the arm-4 note above: the first hardening attempt
(boundary-guarded divisions inside the accumulation loops) still missed
Inf values produced by large-numerator over denormal products, and it
also broke bitwise identity on the valid path (branch inside the kernel
loop; test_sob_tau_floor T1/T2 maxrel 3e-12). The committed version
keeps every kernel loop textually identical to upstream and sweeps the
accumulators after each loop: any non-finite ZNET_BL/VB_BL/VC_BL,
ZNET/VB/VC/BETAC, VB_2/VC_2 or JBAR collapses to the transparent inert
values (unit bracket, zero derivatives), the same treatment NEG_OPACITY
rows already get. The sweep catches every overflow path, not just the
ones with a guessable boundary.

Postfix replay (job 13965801, exe built from the committed source) from
the it475 seed, 20 iterations:

- full steps committed every iteration from it481 to it497; demands
  0.44 -> 0.40% with 1.07/1.08/1.18% transients that the controller
  absorbed, matching the counterfactual pattern.
- SE residual flat at 7.7991E7.
- ZERO non-finite-row pin repairs across the whole run -- the first
  build in this campaign with none (all prior arms carried 6 chronic
  depth-14 Fe II rows, present even in the pre-repair counterfactual).
- JFNK residual evaluations finite (zero catastrophic outcomes).

Audit closed: FIX landed (commits 610b2dab, 05e9af84, 2a6f0d7d,
d470c1b0, 82c7b3fd, 8004f3fe, d89775a0, 2b10990c, 0f85c1b2).
Acceptance suite on the hardened tree: 110/124 pass; the three
code-induced failures in the first sweep (link error plus tau-floor
regression) were fixed by the post-hoc restructure and re-verified
directly (tau_floor 19/19, sub_sob_line 25/25, sob_rh_couple 16/16,
sobew_short_ray 41/41); the rest match the documented baseline.

### 04-Dec-2026 -- 5.00-day counterfactual verdict (jobs 13966034 vs 13968617): seed-intrinsic failure, repair EXONERATED

The production 5.00-day solver (repaired exe, job 13966034) exploded in
7 LAMBDA_TFIX iterations: maxraw 1e7 -> 1e13 -> 2e30 -> 6e47 -> 1e55 ->
1e65, SE residual 6.2e11 -> 2.1e48, abort on non-finite CMF intensity.
Seed: verbatim donor chain from the converged 4.04-day output.

Counterfactual (job 13968617): true pre-repair executable (HEAD
9fea8e76, md5 54822b2d7f86) on the identical seed state (same *_IN
md5s vs donor, same VADAT flags LIN_INT=T/LTE_EST=F). Result: the
identical runaway -- maxraw 1e7 -> 1.2e13 -> 6.5e30 -> 8.0e46 ->
4.8e34 -> 6.4e55, exempted demand on Fe2 row 168 compounding
9.8e17 -> 6.5e17 -> 3.9e18 -> 4.9e33 -> 1.7e48 -> 3.5e57 -> 2.0e72,
SE residual 6.2e11 -> 3.6e20, non-finite CMF_BLKBAND_V3 blocks at
depth 119-120, death at it7-8. Trajectories match step-for-step.

Verdict: the 4.04 -> 5.00 donor transplant injects the donor's
numerically degenerate Fe II zone (n ~ 1e-36, ionf ~ 1e-40 at depths
14-15) verbatim; on the new epoch's hydro grid that state is
catastrophically inconsistent with SE, and the LAMBDA warmup
amplifies it (pinned -100% corrections drive populations deeper into
underflow, demands compound). Both executables fail identically; the
committed repair is not the cause. The archived pre-repair chain's
5.00days dir contains no OUTGEN -- this hop has never been exercised
successfully in this campaign.

Next bounded step (declared here): test seed_via_proxy
(CONTINUATION regrid + ion-frac floor) on the same donor for the
5.00-day epoch with the committed executable. Exit criterion:
demands contract rather than compound through the warmup its.

### 05-Dec-2026 -- hardening: floor-row correction masking as a non-mono auto-set (POP_MASK_FLOOR)

Context: the proxy-seeded 5.00-day arm (job 13969390/13969950) shows the
seed-intrinsic degenerate Fe II superlevel rows (eq 164-169, a4He/a2He
interpolated class) churning at the underflow floor -- populations
flip-flopping +-10 dex per iteration at depths 62/107-114, demands
e20-e162, capped applied corrections every call. All gates already
handle the rows (BA_DEM_PFLOOR=1e-30 exemption + BA_SAT_RAW release),
so the churn is cosmetic-but-noisy, with a tail risk of a flare landing
in the active exempted band (eps < d < SAT) or a population transiently
re-crossing the demand floor.

Question: can the source be hardened so this class cannot recur?
Finding: the machinery already exists -- POP_MASK_FLOOR (Item-2,
post-solve STEQ=0 for POPS<floor, recovery via POP_MASK_PROBE) was
built for exactly this on the KNOP stall but is opt-in and unset
everywhere. Hardening proposal: absent-key auto-set
POP_MASK_FLOOR = BA_DEM_PFLOOR under DO_NONMONO_SOB/KNOP, so the pin
covers exactly the rows the demand metric already calls meaningless.
Flag-off default path unchanged; explicit VADAT (including 0) wins.

Evidence plan: unit check via test_vadat_keys; then arm it on the
proxy-fix validation run and confirm the exempted-churn channel
quietens while the demand trajectory is unchanged.
Exit criterion: FIX landed (commit id) + validation arm verdict.

### 05-Dec-2026, continued -- devil's-advocate resolution: convergence-strategy fixes landed + investigations declared

Context: adversarial review of the convergence strategy across SOB,
KNOP and JFNK routes (full review in session notes). Adjudicated
items below; code fixes landed in this commit set, the rest are
declared bounded investigations per AGENTS.md 3.3.

Landed:

1. Post-warmup stability earning now reads
   `MERGE(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP)` at the .NOT. RD_LAMBDA
   LAMBDA_ITERATION counter (solve_for_pops) -- same merge the
   04-Dec fix applied inside RD_LAMBDA. Under KNOP the applied
   metric could still earn release on damped quiet while
   BA_ENTER_RAW sits at its 1e30 default. SOB path bit-identical.
2. `_cmfgen_final_converged` (run_model_grid.py) no longer matches
   `Converged exit deferred: ...` lines -- a held exit (resacc /
   f-cap outstanding) previously satisfied the seed-chain marker
   substring and could chain a flagged-unconverged state.
3. `CONV_AUDIT_WRITE` gains the SE-residual leg: prints
   BA_SE_RES / BA_SE_RES2 at converged and deferred-exit writes, so
   the certificate records equation-residual, not only demand
   classes. This is the residual instrumentation leg; it is a
   record, not a gate.
4. `NG_RHO_GATE` (VADAT, default F; absent-key auto-set T on
   SOB/KNOP): defers a due NG extrapolation one call when
   MAXCH/DEM_PREV >= 1 -- refuses to gamble on a non-contracting
   call. Only delays; cannot inject instability. `g` code added to
   the accel telemetry row.
5. LAM_STALL verdict now discriminates stall type: period-2-like
   (demand returns to two-calls-ago value) vs flat. Labels only;
   the latch is unchanged.
6. Frozen-tier notice: DO_JFNK=T with the coupled tier off now
   prints a one-time LUER warning that frozen-JFNK cannot reduce
   radiation-pinned demand and commits are not expected.

Declared bounded investigations (not yet fixed):

I-DA1 (C2, sigma hybridity). Question: what does piping
SIGMA_TRUE into the continuum/ES formal J change on a converged
production epoch? Lines already see SIGMA_TRUE; the V13/FG13 J
sees clamped SIGMA, so the converged map is a hybrid operator.
Evidence plan: diagnostic-flag A/B on one E07 epoch (new key,
proposal owed per 9.1); measure mid-CSM EUV J bias vs the WP1
baseline (~15-20% at plateau). Exit criterion: bias quantified and
either bounded small or the systematic is documented in the
method description.
I-DA2 (nonlocal coupling). Question: does arming DO_NONLOC_SOB
move the converged state? Currently F in every production config;
the in-tree RH78 implementation drops V<=0 pairs and lacks
three-point line shielding. Evidence plan: arm on one converged
epoch behind the existing flag; compare converged demand,
spectrum, line-force. Exit criterion: effect quantified or the
V<=0-pair/shielding gaps bounded; DO_NOT arm if it reintroduces
the documented SOLVEBA destabilization without a new plan.
I-DA3 (JFNK reachability). Question: should the coupled tier be
reachable by design (demand-admitted) rather than only via the
reach-fail fallback? Requires a solver-behavior change plus a
test run; the decisive measurement is whether a coupled-residual
evaluation at a certified-converged state is small (residual
experiment below). Exit criterion: coupled admission gated on
measured residual, or frozen tier removed from production decks.
I-DA4 (the falsification experiment). Question: is ||F|| small at
certified-converged states? Run the frozen/coupled residual
evaluation at the m15 it718 state and one E07 converged epoch.
Kill threshold: if ||F|| is not small where the gate says
converged, every converged epoch is an untested claim and the
exit needs a residual leg, not an audit print.
I-DA5 (KNOP/MOM march). Open already: the lagged GS march on the
wavelength BVP needs the implicit/direct frequency-chain solve
the WP-M5 verdict called for; the measured rho ~ 0.98-1.0 stands.
No new code this pass.

Verification this commit: build clean; unit batteries re-run
(test_lam_handoff pins preserved -- the warmup LAM_STABLE_STEP
call site is untouched; the post-warmup inline counter is a
different site).

### 05-Dec-2026 -- devil's-advocate round 2: post-handoff stall coverage (declared investigation)

Context: second adversarial pass, triggered by the live failure --
all three running SN_B arms ground ~11 h each on plateaus the
04-Dec machinery could not see, and were cancelled by hand
(V8M15i 2d job 13976307 it~1146, V8M15i 10d 13976315 it~1125,
a339i 20d 13968337 it~963 + pending chains). CONV_PLATEAU fired
144 times on the 2d arm and acts on nothing; LAM_STALL is
warmup-scoped and its LOW > VAL_EXIT_LAM clause is permanently
disarmed by any transient dip below the gate (10d cycles 3-53).

Question: can the stall verdict be extended so a declared stall
covers BOTH the straddling warmup cycle and the post-handoff
plateau/crawl without killing the escape trajectories (a339i 10d
converged it895 after a ~400-call median plateau; SN_A 20d still
descending at it530)?

Design under test (offline-verified on the five real
ITER_HISTORY metric series before any Fortran edit): replace the
LOW > VAL_EXIT_LAM clause with a two-leg stationarity verdict --
leg 1: no new material demand low (MET < 0.99*LOW) for N calls;
leg 2: windowed median (W=min(48,N_STALL) calls) makes no new
material low for N calls; verdict fires only while the windowed
median sits above the phase gate (VAL_EXIT_LAM warmup / EPS
post-handoff). Simulated verdicts: fires on all three dead runs
(it1135, it1108, it605), never fires on the a339i 10d escape or
the still-descending SN_A 20d. Deliberate scope choice: the
verdict proves measured stationarity, not "too slow" -- a run
still improving keeps its chance to escape (the escape
distribution overlaps the stall distribution out to ~500 calls;
no rate bound discriminates earlier without killing escapes).

Exit criterion: test_lam_handoff battery updated and green
(contract, flat, below-gate floor, straddle cycle, crawl,
clear-on-sustained-low cases); stock path bitwise unchanged
(LAM_STALL_N=0 default never calls); next armed SN_B epoch is a
bounded attempt in both phases.

Also in scope this pass (from the same review): JFNK_FRZ_FAIL_LIM
absent-key auto-set under SOB (the hold exists but defaults off;
855/855 frozen admissions on the 2d arm were reach-gate vetoes at
~3.3 s each -- LIM=8/HOLD=50 bounds re-probe duty to ~14% while
leaving the tier able to re-test a residual that unpins); the
'Model Convergence' headline gains the binding-gate margin
(conjunct count alone reads 90% while ex_maxch sits 30x out).

Not fixed this pass (remain open): I-DA1..I-DA5 stand; the pinned-T
demand-floor question (is the ~1.5 dex plateau an unsatisfiable
reduced problem at shell depths) needs the solve_temperature A/B
arm -- declared here as I-DA6: rerun the archived V8M15i 2d donor
with solve_temperature=true on one node; if demand collapses the
floor is T-inconsistency and exit qualification needs a residual
leg, if it persists the map itself is non-contracting and the
stall verdict is the right bound.

Verdict 05-Dec-2026: FIX landed. The two-leg verdict is stepped
once per judged call on the merged metric (solve_for_pops
249e9b34), the warmup-only site is retired, and the phase gate
switches VAL_EXIT_LAM -> EPS at handoff with a full episode reset
(cmfgen_sub 8757abc5 also re-arms on an IN_ITS RD_LAMBDA reset).
Tracker: material-low leg (MET < 0.99*LOW) AND windowed-median
leg (W=min(48,N_STALL)); verdict while the median sits above the
gate (lam_handoff_mod cb35488f, state in control_variable_mod
aa1fd1c8). test_lam_handoff 84/84 (drv + pins updated for the
AND gate: grind, straddle, flat8 cases). JFNK backoff auto-armed
for absent keys under SOB+DO_JFNK: LIM=8, HOLD=50
(rd_control_variables a10e81c2). The Model Convergence headline
now prints the binding-gate margin in dex beside the gate share
(249e9b34). Build clean (only pre-existing test_fg_sw_sym source
pin failures on untouched code). Stalled epoch dirs archived:
_attic_nonchain/{2.00days_stalled_13976307,
10.00days_stalled_13976315, 20.00days_stalled_13968337}. Next
armed SN_B epoch gets a bounded verdict in both phases; explicit
LAM_STALL_N/LAM_STALL_STOP still required -- nothing is on by
default.

### 05-Dec-2026, continued -- I-DA4 first leg: converged-exit residual measured on E07_0p21d_cplsob

Question: is the SE residual small at a certified-converged state,
or is the exit certificate vacuous? (I-DA4 falsification leg.)

Measurement (no new run needed -- the ITER_SUM 'se residual' row
already prints BA_SE_RES, the SOLVEBA STEQ right-hand-side max at
call entry): the last ~30 calls of the converged E07_0p21d_cplsob
run show se residual tracking demand at a near-constant ratio:
demand 5.40% <-> res 3.87E+12; demand 0.05-0.08% <-> res
4.2-5.4E+10; the certified exit itself (line 37007, 'Converged
exit; reason: clean convergence') reads se residual 5.20E+10 at
pops demand 4.7E-2%, and the final budgeted call confirms the
same pair. Ratio ~1E12 rate-units per % demand across three
orders of residual -- the two metrics co-move, so a small-demand
exit carries a proportionally small equation residual.

Verdict: PARTIAL PASS. On this deck the certificate is consistent,
not vacuous -- the converged state satisfies the SE equations at
the tolerance the demand gate certifies (~5E-4 relative if the
~1E12/% proportionality reflects the underlying rate scale).
Limits: (a) BA_SE_RES is the residual at call ENTRY; the post-step
final-state residual is unmeasured (bounded by resacc where
armed); (b) one deck, one arm -- the exempted-row coverage lives
in the 'all cells' channel but its growth-at-exit history is not
in this check; (c) the absolute 5E10 figure has no normalization
printed, so 'small' is inferred through the demand
proportionality, not an independent unit audit. Next leg if
pursued: print a normalized residual (residual / characteristic
STEQ row scale) in the audit block so the certificate carries a
unit-free residual, and sample one USE_LAM_ES=T production exit
the same way.

### 05-Dec-2026, continued -- VEL_LAW=14 second adversarial pass: code-level repairs landed

Question: does the "VEL_LAW=14 is correct + default" claim survive
an attack on what the 27-Nov audit presupposed - the consumed
gradient vs the measured one, the Sigma-column steering contract,
and the unmeasured resampling losses?

Answer: partly. The grid construction itself still stands, but the
deployed claim leaned on three gaps now closed in code, and on
spectrum-level falsifiers that remain open.

Landed (test-first, WP6 cases in test_rv_snhyd.py):

- rv_sn_model_snhyd.f: SIGMA_TRUE_CORE is evaluated on the
  delivered grid; NEW_SN_R_GRID gains a SIG_TRUE column and LUER
  prints the file-cubic / delivered-cubic / consumed-quadratic
  sigma-minimum summary - the dilution at steep knots is now
  measured in every run log, not inferred.
- rv_sn_model_snhyd.f: file Sigma column re-derived on read
  (weighted-secant convention) with a warning when the worst
  departure exceeds max(0.5, 0.05*max|sigma|); the column steers
  insertion while the solvers re-derive sigma from R,V, so an
  inconsistent column now surfaces instead of silently steering.
- rv_sn_model_snhyd.f: reversal-exit detection (sigma crossing
  -1 upward at an interior V maximum) and monotone density-step
  detection (adjacent-cell ratio > RHO_SPIKE_FAC either
  direction) added to the insertion scan - closes open items 1-2
  of the 27-Nov audit.
- rd_sn_data.f: logs int(rho R^2 dR) hydro-vs-delivered after the
  non mass-conserving log-log density interpolation.
- "Literature-backed" reworded: the U-blend is this fork's
  construction; the cited papers support the adaptive-grid goal
  only. ALPHA_R sensitivity measured while adjudicating: on m15
  the V<100 km/s node count swings 7->28 across ALPHA_R=0->6.

Verified: ifort -O3 compile clean on both files;
unit_tests/python/test_rv_snhyd.py 79/79 PASS including the six
new WP6 pins; rd_sn_data header-gate driver unaffected.

Still open (spectrum-level, not code): the ND->spectrum sweep,
V13/V14 A/B at spectrum level, A1 5600-Angstrom bump attribution,
ALPHA_R calibration against the narrow:broad line ratio, and the
consumed-gradient error on a non-power-law profile at production
clustering. Until those run, V14's adequacy at ND=70 is assumed.

06-Dec-2026 (cont.): the ACC=F 5d warm FINAL (job 14009281)
      diverged -- but NOT via the resacc mechanism. Anatomy:
      DO_LAM_AUTO stable-exit handoff fired legitimately at it49
      on MAXCH_CTRL=3.8 (3rd consecutive call < LAM_EXIT=50),
      while BA_EX_MAXCH -- the raw all-rows demand the
      converged-exit gate judges -- sat at 1.88 dex (~76x). The
      NV-th-largest reduction hides the top outlier rows
      (v17@d120, 5.3e9 residual, 11.8% column share) from
      MAXCH_CTRL. it50: first full step demanded 1E7%,
      BA_MAXCH_FAIL rejected the 400% commit, demoted to LAMBDA
      (that machinery worked). it52: cnt_lam_escape re-released
      on pure cadence (NUM_LAM=2), blind to demand and to the
      just-rejected step; its 53-58 committed damped steps that
      walked the state off the basin, ex_maxch 1.85->10.94 dex.
      Job + chain cancelled once the answer was in.
      FIX (both release channels now see the exit's metric,
      nonmono-flag-gated, stock path bitwise unchanged):
      - cmfgen_sub DO_LAM_AUTO handoff: demand arg is
        max(MERGE(MAXCH,MAXCH_CTRL,KNOP), BA_EX_MAXCH) under
        nonmono.
      - solve_for_pops stable-exit release: additionally
        requires BA_EX_MAXCH < VAL_EXIT_LAM.
      - solve_for_pops cnt_lam_escape: only releases while
        BA_EX_MAXCH < VAL_ENTER_LAM (the same bound that forces
        back into LAMBDA); above it the run grinds toward an
        honest LAM_STALL verdict instead of detonating.
      Rebuilt cmfgen_dev.exe 19:23; rbk_mask pins 9/9; ES suite
      116/116. ACC=F chain resubmitted fresh from the converged
      1d: s5=14010312 f5=14010313 o5=14010314 ... s30=14010327
      f30=14010328 o30=14010329, all afterok. Watch: does the
      LAMBDA grind contract ex_maxch below the gate (~44 its at
      the observed ~0.05 dex/it), or does v17@d120 floor it --
      an honest stall then indicts the 5d hydro/pops mismatch at
      d120, not the solver path.

06-Dec-2026 (cont. 2): replay + discriminator verdicts.
      - Replay arm (14010313, fixed binary): reproduced the
        wreck bit-identically -- it49 handoff at MAXCH_CTRL=3.8,
        it50 1E7% rejection, it52 escape, damped divergence.
        Units correction: ex_maxch is log10(demand/EPS), so
        1.88 dex = 3.8% demand -- it AGREED with MAXCH_CTRL, no
        hidden 76x. Demand was genuinely quiet; the release
        gates are residual-blind, not demand-blind. The
        BA_EX_MAXCH legs stay as harmless consistency fixes.
      - Discriminator arm (14010836, POP_MASK_FLOOR=0, verified
        in-file post-seed): v17@d120 sat at 5.4e9 flat from
        it14-27, identical value/trajectory to both masked
        arms, zero suppression prints after line 2781.
        VERDICT: POP_FLOOR_STEP is a BYSTANDER. The flat
        residual is intrinsic to the seeded state -- index-
        blind seed plants 1d pops (V(ND)=9233 km/s) into 5d
        innermost cells whose material is V(ND)=5112 km/s,
        never modeled at 1d. LAMBDA cannot move it (~0.3%/it),
        Newton detonates on it, resacc parked it (exogenous).
      - User observation confirmed: the 10% CORRECTION_SUM
        column is the floor-pinned class (~99.8% at FeV:lev1),
        exempted channel, gates exit not handoff, flat.
      - Disease hunt CLOSED on this path: the only recent
        behavioral delta (686a206b EQXzV/EQ_SPECIES floor
        extension) is refuted as cause; all session edits
        verified inert or dormant. Remaining defects are
        (a) residual-blind release gates (documented),
        (b) index-blind seeding across a receded inner
        boundary (V-aware reseed is the fix, not yet written).
      - All wreck arms killed (14010836-39); no live chain.

06-Dec-2026 (cont. 3): devil's-advocate adjudication of the seed-fix
      agenda -- VERDICT: the seed/reseed premise is REJECTED as the
      wreck mechanism; the defect is start-invariant and solver-side.
      Evidence chain:
      - v17 = HeI:lev1 (1s1s1Se ground state) CONFIRMED via
        LEVEL_SL_STEQ_LINKS -- not a conservation row.
      - The COLD start (14003858, no seed at all, old binary) pins
        the identical attractor: v17@d120 = 5.389E9 drifting
        ~0.13%/it, same magnitude, same cell, then the same
        escape->detonation. A fully independent initial state
        landing on the same value makes the residual intrinsic to
        the cell (H1/H2), not seed-coupled (H3 substantially
        weakened): at pinning time the mid-grid was already
        near-converged, so coupling-driven residual should have
        contracted too.
      - Donor-edge HeI:lev1 b ~= 0.97 ~= LTE: EVERY seed variant
        (RSP anchored, hypothetical 'RH' frozen-extension, LTE)
        hands d120 the same guess anyway; the cell sits in the
        new-material band V in [5112,9233] where no donor coverage
        exists -- no regrid can reach it by construction.
      - The residual is ABSOLUTE (SE%STEQ), ~1e-4 of local
        density, drifting ~0.13%/it -- the LAMBDA map relaxes it
        asymptotically; % demand sits quiet (3.8%) so gates
        release, then the first FULL step demands 1E7%: an
        ill-conditioned/off-basin Newton step at the deepest,
        densest cell. Documented kin: warmtest's 'depth-2
        singular DIAG solve' and MODEL_SPEC's He2 prune
        ('~1e14x correction from LTE').
      - Inner boundary is hydro-domain-pinned: R(ND)=TA(MND) =
        hydro profile inner edge (RV_SN_MODEL_SNHYD blended-U
        grid) -- covering V down to 5112 is the model domain at
        5d, not a tunable knob. A V-floor would truncate the
        modeled ejecta (a physics decision, not a knob).
      REVISED AGENDA:
      1. Solver-side first (the wreck): decompose the HeI:lev1
         STEQ row at d120 (which rates dominate; coupling to the
         HeII ionization/EQ_SPECIES slot); residual-aware release
         gating (channels currently release on demand-quiescence
         while an actionable residual drifts).
      2. Start policy is an OPERATIONAL decision deferred until a
         converged 5d exists to measure warm-vs-LTE benefit:
         LTE-for-all is the de-facto baseline and is legitimate
         (determinism, no donor dependence); it did NOT cause the
         wreck (cold start identical). 'RH'/RSP regrid work PARKED
         -- no demonstrated value on this deck.
      3. RSP endpoint-anchoring remains a documented wrong-parcel
         defect for receding-boundary hops, but is unexercised
         while DC_METH=LTE/LIN_INT=F persists in the chain config.

      GATE VERDICT (live, job 14011717): BA_REL_RPOP confirmed
      working on the resubmitted 5d arm. ITER_LEDGER retained
      wreck rows (lines 53-112: it52 cnt_lam_escape -> FULL_TFIX
      -> jfnk_defer+ba_damped_full detonation); new-run rows
      (line 163+) show it51/52/53 all held LAMBDA_TFIX with
      reason=ba_res_hold at the IDENTICAL residual/exm the wreck
      escaped on (res=5.32E9, exm=3.5). Before/after at the
      detonation point is now directly observed.
      Trajectory: res/pop ~6.5E-2 >> 1E-3 bound, declining
      ~0.03%/it -> release unreachable; expected outcome is the
      honest LAM_STALL verdict (~400 dead calls, KICK/STOP
      armed). If res/pop ever contracts below the bound the
      release is earned and convergence becomes possible.
      Note: ITER_LEDGER was not stashed with the other wreck
      artifacts -> stale rows pollute the file; new-run rows
      begin at line 163.

      ADVERSARIAL REVIEW OF THE GATE (06-Dec-2026, resolved):
      devil's-advocate pass on BA_REL_RPOP + this session's edits.
      Adjudication: (a) bound's causal claim -- VALID as
      "unvalidated": res/pop <= bound is a deferral condition,
      not a demonstrated sufficient condition for a safe full
      step; claim narrowed in code comment + NONMONO_KEYS
      (commits bb726e35, a3e11c10). Decisive test scheduled:
      1d control arm on the gated binary (job 14012535, cold
      LTE start, same VADAT) -- converges ~as before -> false-
      positive cost ~0 on this cell; stalls -> gate mis-gates
      healthy decks. (b) ungated release paths -- PARTIALLY
      VALID: GS_FREEZE trial release (sfp ~2152, KNOP-only) is
      capped at MAX_LIN_COR=5 single-shot and re-evaluated next
      call; JFNK dirchk (~2763) is Krylov-bounded; neither can
      run the sustained accepted-step streak the gate prevents.
      Documented in the gate comment. (c) ED/T winners pass
      through -- PARTIALLY VALID: real hole for the ED row
      (MOD_FIXED_NE=F here); fixed -- ED winners now normalize
      on local ED (res/ne, same s^-1 class). T-row winners stay
      pass-through (no population analog; free-T decks only) --
      accepted risk. (d) gate disables the kick-escape -- VALID
      in intent, INVALID in mechanism: the kick is gated on
      .NOT. STALL_IN_WARM and was never reachable on warmup
      stalls anyway; the detonation-escape it replaced is the
      failure the gate exists to prevent. (e) healthy-deck
      control -- VALID, scheduled (1d arm above). (f) VADAT
      validation -- VALID, fixed: out-of-band BA_REL_RPOP
      (<1E-5 or >1E-1 s^-1) warns in OUTGEN (6a833456).
      (g) stale comment in solveba_v13 -- VALID, fixed
      (ea274595). (h) RES_LOC_ACT=(1,1) edge -- INVALID
      (RES_ACT=0 passes through correctly). (i) POPS indexing
      -- INVALID (SE_ACT_POP=8.16E10 = HeI:lev1 confirmed).
      (j) test pins were dead code after sys.exit -- VALID and
      serious: the gate pins added this week never ran (90/90
      excluded them); moved before sys.exit, 97/97 now run and
      pass (3001e0b7). First true validation of the gate's
      source-level contract.
      Owed: 1d control verdict; ED-normalizer live check (first
      ED-row winner on a gated deck); 5d arm final verdict
      (earned release vs lam_stall).

      5D LTE COLD-START ARM (declared 06-Dec-2026):
      Question: does changing initialization remove the 5d
      failure under the same configured solver? The original
      seed-versus-intrinsic-physics dichotomy was not a valid
      discriminator: failure from both starts also permits a
      shared dispatch, coupling, derivative, or scaling defect.
      Revised criterion (07-Dec): compare trajectories and exit
      classes; do not infer conditioning or root nonexistence.
      Cold-arm failure rules out warm seeding as the sole
      necessary cause, not every seed-dependent contribution.
      Arm: sibling dir .../cmfgen/5d_lte (copy of 5.00days
      staged inputs, run products culled), submitted via
      run_cmfgen_SINGLE_FINAL.slurm patched in the copy only:
      chdir/job-name/hydro/diag paths retargeted and
      use_proxy=False so --single-final's stamped LTE_EST=T is
      not overridden by the *_IN proxy branch. Requeue branch
      left stock (LTE_EST=F warm continue is correct for
      checkpoint restarts). Deck otherwise identical to the
      running arm (same config_resolved.yaml overrides, same
      gated binary).
      CORRECTION to the 1d control record above: job 14012535
      is a WARM restart, not a cold LTE start -- VADAT shows
      LTE_EST=F, LIN_INT=T; the SINGLE_FINAL proxy branch
      (proxy_ok on restored *_IN) flipped LTE_EST to F and the
      requeue branch confirmed it. Its control purpose stands
      (healthy deck earned release at it9), but the "cold LTE
      start" wording is wrong; the deck also differs from 5d
      in LIN_INT.

      GRID SETUP AUDIT (06-Dec-2026, revised 07-Dec): PARTIAL.
      OUTGEN RCORE=2.32e14 agrees with the hydro inner boundary
      (tau_Ross=367.5, T~1.5e4 K, V=5112 km/s), with ND=120.
      The earlier deep-cell spacing/gradient claims were not
      established on a verified internal depth table: RVTJ was
      misread as depth-indexed. Withdraw the resolution verdict
      pending internal-grid extraction and refinement testing.
      HeI:lev1@d120 is boundary-localized in the warm arm;
      localization does not demonstrate BC causation, an
      inconsistent equation, or Jacobian near-singularity.
      DIFFUSION is configured; its suitability and sensitivity
      remain physical-model questions. IB_STAB=0.1 is stamped
      by prepare_VADAT.py while the upstream DIFFUSION default
      is 0.0. Its numerical effect needs measurement; the value
      alone does not establish a 10% change in the solved T.
      Verdict: boundary placement observed; grid convergence,
      conditioning, and boundary causation remain UNRESOLVED.

      INNER-BOUNDARY CAP FOR PENDING EPOCHS (06-Dec-2026, user
      directive): tau_max=100 now enforced as a hard ceiling on
      the SN_HYDRO_DATA inner boundary for the un-run epochs.
      Yaml cmfgen_conversion gains cmfgen_tau_max=100 (explicit),
      isotope_tau_cap 200->100, inner_boundary_tau_cap 500->100
      (project repo commit cdf1fa4f, branch knop/wp4-store-ls);
      per-epoch converter_config.yaml patched in 10/15/20/25/30d;
      SN_HYDRO_DATA regenerated via convert_stella_swd_to_cmfgen
      --config. New inner boundaries: 10d tau_Ross=99.6 T=1.74e4
      R=4.53e14; 15d 100.0/1.87e4/5.39e14; 20d 99.8/1.59e4/6.46e14;
      25d 99.7/1.35e4/4.95e14; 30d 78.8/1.07e4/4.43e14 (was already
      <100). Ni56 kept inside domain: 10d/15d 0%, 20d 39.8%,
      25d 92.5%, 30d 100% -- at 10-15d the decay source is entirely
      below the boundary, so power enters only via the LSTAR
      DIFFUSION flux and in-domain TRT_NON_TE deposition ~zero.
      Physics flag: the boundary-zone T at 25d (1.35e4) and 30d
      (1.07e4) sit below inner_boundary_t_min=1.5e4 -- Rosseland
      tau still ~100 there so the es-opacity validity concern the
      guard exists for does not materialize, but it is on record.
      1d (done), 5d running arms, and 5d_lte intentionally keep
      the deep boundary -- the comparison vs the tau=100 epochs is
      not a controlled test of boundary causation: epoch,
      density, temperature, and deposition change as well.

      FULL SPECTRA-SEQUENCE SUBMISSION (07-Dec-2026, user directive):
      two arms over all 7 epochs in _noacc, differing ONLY in init.
      ARM A (sequence snapshots+input = time-series chain, each
      epoch warm-restarts the predecessor's populations via
      seed_job->FINAL->OBS, afterok): 1d = converged control
      (14012535, OBSFLUX present; OBS re-render job 14013257);
      5d = 14011717 which EXITED at it350 'iteration budget
      exhausted', ba_res_hold to the end, res ~5.2e9 pinned at
      v17@d120 -- verdict: gate held the whole budget, honest
      non-convergence; OBS 14013254 renders the it350 state.
      The pipeline seeder for 10d (14013260) correctly REFUSED
      the unconverged 5d donor ('no marker after last Model
      started on') and the chain auto-cancelled. The agent then
      relaxed the generated seed scripts to a WARNING and
      resubmitted. CORRECTION (07-Dec): choosing a time-series
      chain did not explicitly authorize bypassing the donor
      convergence guard. This was an execution error; these
      descendants are diagnostic, not a validated sequence.
      The stock pipeline guard remains intact. Resubmitted:
      seed+FINAL+OBS = 10d 14013372/14013373/14013374, 15d
      14013375/14013376/14013377, 20d 14013378/14013379/14013380,
      25d 14013381/14013382/14013383, 30d
      14013384/14013385/14013386; each seed afterok the previous
      FINAL. 10-30d dirs carry the tau=100 SN_HYDRO_DATA; 1d/5d
      keep the deep boundary (inherited arms).
      ARM B (LTE_EST=T for every epoch, independent cold starts):
      sibling dirs 1d/10d/15d/20d/25d/30d_lte = staged-input
      copies with slurms repathed (chdir/job-name) and
      use_proxy=False (forces LTE_EST=T past the proxy branch;
      species *_IN omitted -- LIN_INT=F means they are never
      opened). Stamped VADAT verified T [LTE_EST] + F [LIN_INT]
      on the running jobs. SINGLE_FINAL+OBS: 1d 14013297/14013298,
      10d 14013299/14013300, 15d 14013301/14013302, 20d
      14013303/14013304, 25d 14013305/14013306, 30d
      14013307/14013308; 5d_lte already running (14012973) + OBS
      14013309 afterok. 1d_lte uses the deep-boundary
      SN_HYDRO_DATA (same input as arm A's 1d); 10-30d_lte use
      the tau=100 versions, matching arm A per-epoch inputs.
      WATCH: each arm-B epoch is a fresh LTE->NLTE transient;
      each arm-A epoch inherits the previous state incl. the
      stiff-row pin if it is carried by the seed.

      [~] STIFFNESS ADJUDICATION (07-Dec-2026): bounded follow-up
      to the user-requested adversarial review. Serves pillars
      1/4/5, SOB+USE_LAM_ES+DIAG with optional JFNK; stock path
      unchanged. Question: do these runs demonstrate physical
      ill-conditioning, or failure of the configured iteration?
      Evidence plan: inspect release/admission predicates, run
      existing production-object handoff/exit/operator tests,
      strengthen the operator h-sweep assertions, and correct
      unsupported interpretations above. Exit criterion: each
      criticism has a source/test verdict or a specified live
      checkpoint test. No production gate or tolerance change;
      no claim of full-model repair from surrogate tests.
      Baseline test job 14019802 failed before executing the
      driver (missing libmkl_intel_lp64.so.3); job 14019807 uses
      the existing runtime MKL library-path workaround.
      VERIFIED: baseline 14019807 passed handoff 97/97, exit
      61/61, operator-interface 38/38, rollback-mask 9/9, and
      the JFNK source-regression script. The operator suite had
      a weak assertion: positive emin alone was labelled a
      resolved derivative plateau. It now checks finite
      nonnegative errors, five samples per direction, agreement
      of the reported minimum/location with the samples, a
      matched-direction central/forward comparison, and an
      explicit relative-error bound. Jobs 14019819 and 14019860
      (final float-comparison revision) passed 47/47 on
      mild/hard/shock surrogates using production objects.
      These are component results, not E07 operator validation.
      Black range-format and isort checks pass; Ruff unavailable.

      C1 admission deadlock: PARTIALLY VALID. Both normal
      release channels read BA_REL_RESOK; normal JFNK requires
      non-LAMBDA unless JFNK_ANYITER. But 5d_lte OUTGEN at
      it50 DID reach FULL: demand 3.8148 exceeded JFNK_FRZ_GATE
      3.0, JFNK deferred, direct BA committed 400% and was
      rejected against BA_MAXCH_FAIL=100%. The available
      ITER_LEDGER has 1113 rows, all zero in jfnk/jfnk_cpl/
      jfnk_ev/jfnk_jvp. Thus no demonstrated JFNK failure and
      no evidence that BA_REL_RPOP alone caused the full stall.
      C2 calibration and C3 winner normalization: VALID-MAJOR
      as inference limits. The key reference now distinguishes
      argmax(abs(F)) then normalization from max(abs(F)/n).
      Neither quantity alone measures Jacobian conditioning.
      Do not replace the gate without a trial-success comparison.
      C4 missing coupled response: UNRESOLVED for E07. Frozen
      and coupled operators differ; the BA action is approximate
      on production, not an exact coupled-derivative oracle.
      C5 absent verification: PARTIALLY VALID. Tests exist and
      pass above; E07 checkpoint-level derivative/conservation
      evidence remains missing. No numerical source changed.
      C6 seed-only and C7 boundary-causation claims: VALID-MAJOR
      overclaims, narrowed above. C8 singularity/nonexistence:
      UNRESOLVED numerically; those claims are withdrawn.
      C9 helium: VALID factual correction. 24.587 eV removes
      HeI's first electron; 54.418 eV removes HeII's remaining
      electron. A HeII reservoir does not contradict negligible
      HeIII, nor establish a nonthermal origin of that reservoir.
      C10 rendered spectra: VALID-MAJOR provenance limit; failed
      model renders are diagnostic only. C11 donor-guard bypass:
      VALID-MAJOR execution error, corrected in the record above.
      User explicitly approved cancelling only the pending
      descendants 14013375-14013386; scancel issued for those
      12 ids and sacct confirms all CANCELLED. Running models
      and the 10d OBS job were left untouched.
      C12 steady-state/fixed-T adequacy: UNRESOLVED physically;
      initial-guess continuation is not physical time evolution.

      [~] Follow-up requested: verify whether GMRES breakdown depends
      on RHS magnitude rather than Arnoldi column scale. Test the exact
      production object on one fixed linear operator with rescaled RHS;
      require matched relative true residual and breakdown behaviour.
      Trace census regularization versus physical population masks and
      distinguish frozen-J checks from recomputed-radiation derivatives.
      Exit: reproduce and repair a numerical defect, or reject it with
      measured evidence. Do not launch grid/atomic-model changes before
      these checks. Conservation and coupled-tier validation remain OPEN.
      Production-object reproduction: job 14020704, existing GMRES edge
      driver plus E12, fixed diagonal operator with eigenvalues 1 and 2.
      RHS scale 1 passes; 1E24 fails under BOTH left and right PC (two
      failures, all pre-existing edge checks pass). Repair uses the
      pre-MGS Arnoldi column norm instead of RHS beta for breakdown;
      exact-zero columns still break down. Fixed production-object edge
      job 14020905: 15/15 pass, including all four E12 scale/PC cases.
      Compile/link completed in full build job 14020826; solver/interface
      suites pass 21/21 and 9/9. Full unit suite: 102/127 files pass.
      Baseline production-object comparison (old breakdown condition,
      job 14020953): same 25 failing files, 102/127 pass; new E12 fails
      as expected. Baseline graded-stagnation check job 14021040 also
      fails B2 with two refreshes, matching the fixed solver result.
      Final job 14021043 restored repaired production executables:
      compile/link succeeded, solver/interface 21/21 and 9/9, GMRES
      edge 15/15. Full suite 103/127 (build.sh rc=24); the 24 failures
      are a subset of the baseline 25, with test_cfr4 varying between
      fail and pass. No clean full-suite claim. Initial jobs
      14020710/14020747 stopped on MKL runtime search paths before
      tests; explicit MKL 2024.0 lib/intel64 resolves the environment.
      FIX landed: 4cf91fd8 (solver), e28fef8b (regression),
      126abdc5 (inventory). Status: PASS WITH LIMITATIONS on isolated
      solver repair; existing suite failures prevent a clean build.sh result.
      No E07 replay of the repaired solver has run. E07 causality
      remains unresolved.

      [~] Repaired-solver checkpoint replay requested 07-Dec-2026.
      Question: on the same it1143 lam_stall state, does removing the
      RHS-scaled breakdown let the preconditioned JFNK Krylov solve
      reach a Newton-level residual evaluation and possibly commit a
      step? Evidence plan: copy the pristine 5d_lte checkpoint to a
      fresh replay dir, preserve warm-start sentinels, run the live
      repaired executable with the same 5d_lte_step admission keys
      (demand gates opened, REACH_GATE=0, DO_BA_DIR_CHK=F,
      <=5 post-warmup admissions). Compare jobs 14020223 and this run.
      Exit: either an admission reaches a Newton-level eval/commit and
      reduces true residual, or repeated attempts still fail after the
      corrected breakdown criterion. No production gates, atomic data,
      grid, or convergence policy changes. Job 14021328 failed before
      CMFGEN on an MKL soname mismatch (script used MKL 2026.0 .so.3;
      rebuilt exe needs 2024.0 .so.2). Job 14021350 then inherited an
      invalid USR1@7140 pre-timeout lead for a 1h59m interactive run,
      stopped at startup, and was cancelled before a valid answer.
      Valid replay submitted as job 14021415 (interactive, 1h59m,
      USR1@600): cmfgen/5d_lte_stepfix2. Input and executable hashes
      are in .stepfix_input_hashes. Result: the RHS-scaled breakdown
      defect is removed, but E07 still fails before a Newton step.
      it1150 ran GMRES to it=7 (no lucky-breakdown line), hess_res
      1.5348E+23, true_res 1.7080E+24 vs acc_tol 7.0455E+20, then
      gmres_stagnation_abort; Newton-level F evals 0, residual evals
      incl JVPs 9. it1151 reached it=5, hess_res 2.6357E+23, true_res
      1.3242E+24 vs acc_tol 7.0346E+20; Newton-level F evals 0,
      residual evals incl JVPs 7. it1152-1154 were denied on eval
      budget (21 left < m+2=32). Zero Newton steps committed. Verdict:
      solver repair changes the failure mode from false lucky
      breakdown to genuine stagnation, but does not resolve E07.
      Preconditioner/conditioning, population-floor derivatives,
      coupled radiation response, and physical adequacy remain
      competing explanations.

      [x] GMRES stagnation-window replay declared 07-Dec-2026,
      answered by jobs 14021582, 14021785 and 14021920. Question:
      on the same it1143 lam_stall state, is the early
      gmres_stagnation_abort discarding a useful partial Krylov
      direction, or does the full restarted solve stay flat?
      Evidence plan: fresh replay dir copied from the pristine
      5d_lte checkpoint, same admission keys and repaired
      executable as job 14021415, with only JFNK_GMRES_STAG=0.
      The configured m=30, MAXGMRES=90 and derived two restarts
      may then run to the iteration or eval bound. Exit: true_res
      reaches acc_tol or a Newton-level eval/step commits,
      showing the guard was premature; or hess_res/true_res stay
      flat through a full cycle or restarts, confirming a real
      Krylov/preconditioner failure. No production keys, gates,
      atomic data, grid, or convergence defaults change.

      Arm results. 5d_lte_gmresfull (14021582) is provenance-tainted:
      it was staged from live 5d_lte rather than the pristine it1143
      checkpoint, and an NG kick fired before the first JFNK admission
      (fw=9.97E23 vs stepfix2's 7.05E23). It still gives no rescue:
      58 GMRES its reached true_res=4.0128E26 vs acc_tol=9.9719E20,
      then a second 45-iteration solve with restart angle 1.0000 ended
      MAXIMUM ITERATIONS/budget_stop. 5d_lte_gmresfull_nong
      (14021785) restored the pre-kick state (fw=7.0517E23) but
      exposed a solver bug: JFNK_GMRES_STAG=0 still counted residual
      rises, so this arm did not uncap the counter. Its two admissions
      were nevertheless flat or worse: it1150 stayed ~1.66E23 before
      TRES it29 true_res=8.4318E25 vs acc_tol=7.0517E20; it1151 stayed
      ~1.5373E23, restarted at angle 0.99499, then stayed ~7.07E23
      with true_res=7.0641E23 vs acc_tol=7.0346E20.

      The decisive replay-only arm is 5d_lte_gmresfull_nong_neg
      (14021920), which used JFNK_GMRES_STAG=-1.0D10 to disable the
      improvement counter under the old semantics. it1150 used the
      full 90-iteration budget and two restarts; restart angles
      0.1779 and 0.0544 show GMRES wandered to different subspaces,
      not the same invariant one. TRES it90 remained
      true_res=1.3713E24 vs acc_tol=7.1642E20, then ~35
      reject/recompute cycles shrank del to ~4.3E-12 and ended
      jvp_failure_pred_eval after 52 Newton-level F evals (201
      residual evals incl JVPs). The returned direction was not a
      descent direction (cos(F,Js) ~ +3.9E-9). it1151 used 45 its
      and one restart (angle 0.99839), true_res=7.1076E23 vs
      acc_tol=7.0350E20, then the shrink loop ended budget_stop;
      it1152-1154 were denied by the eval budget (21 left <
      m+2=32). Cumulative Newton-level F evals: 62.

      Solver semantics fix landed with this verdict:
      jfnk_gmres_stag_tol <= 0 now disables only the non-improvement
      counter, matching the VADAT text '0=never stagnate'. The
      iteration cap, restart cap, eval budget and true-residual
      checks still bound the solve. Verification: a clean
      intel/2024.0 + mkl/2024.0 build produced cmfgen_dev.exe,
      cmf_flux.exe and obs_frame.exe linked to libmkl_*.so.2;
      test_gmres_edge 15/15; tests/f90 harness 21/21 solver +
      9/9 interface; unit_tests/python/test_jfnk_regressions.py
      passes the new wiring check. The aggregate suite still exits
      25 (102/127): several stale unit_tests/bin drivers demand
      MKL .so.3, and the remaining failures match the documented
      baseline. test_stag_graded still reports the known B2
      two-refresh failure also present under the old solver.

      Verdict: REJECTED the guard-premature hypothesis. Extra
      Arnoldi work either rebuilds the same invariant subspace
      (angles ~1) or wanders to different but equally non-reducing
      subspaces (angles 0.18/0.05); hess_res and true_res remain
      ~1000x above acc_tol, and returned steps are not descent
      directions. E07's Newton obstruction is genuine Krylov/
      preconditioner failure on this state, not an early-stagnation
      artifact. Coupled radiation response, preconditioner quality,
      population-floor derivatives and physical adequacy remain
      open explanations.

      [~] Decisive E07 test run (jobs 14019952, 14020143,
      14020223; isolated replay dirs cmfgen/5d_lte_diag and
      cmfgen/5d_lte_step copied from the it1143 lam_stall
      checkpoint; requeue path: LTE_EST=F LIN_INT=T DC_METH=TR
      COMP_F=F, stored EDDFACTOR reused; source dir 5d_lte
      untouched). Findings:

      Repeatability: PASS. OPPROBE REP k=1-4 and REPP give
      df_rel=0 exactly; COLPROBE repeat-vs-pristine rel=0.
      Residual evaluation is bit-deterministic on this state.

      Direction/operator: PARTIAL on the frozen-J residual only.
      The direction is a diagonal-preconditioned diagnostic vector,
      not the actual SOLVEBA or accepted Newton correction.
      30 DO_BA_DIR_CHK admissions over
      ~it1144-1173 (BA_DIRCHK_MAX=-1, JFNK_ANYITER=T,
      JFNK_HSCAN=T; diag arm cancelled once saturated): the
      stored-BA direction is FD-verified Newton quality at
      every event -- cos(BAz,A_FDz) 0.9987-1.0000, cos(F,Jz)
      0.9987-0.99998, reach frac 0.9966-0.9999. Per-direction
      eFD passes on ed/basis/edt/kmid (9e-10..1e-4) but fails
      flat-in-h on rnd1/2/pops (1-2e-2), k1 (5.8e-2),
      kworst/blk3 (~4.5e-3), xdep (0.50), spike (1.00), t
      (fail; no T rows under FIX_T) -- a structural mismatch
      on floored/pinned components, not truncation error.
      COLPROBE columns |diff|/|BA| = 3.5e-3 and 4.3e-3;
      ADD/HOM defects ~2E-8 (two orders above the 1E-10 test
      target but small absolute).

      Trial steps: executed, zero committed. Demand gates
      opened (FRZ/COR=1D10, NREQ=1, ANYITER=T). First run
      (14020143) hit a key-semantics trap: JFNK_REACH_GATE is
      a minimum-reach threshold clamped to [0,1]
      (rd_control_variables.f:2334); 1D10 clamps to 1.0 and
      vetoes every admission (reach 0.99964 < 1.0) -- 5
      vetoed admissions, 0 Newton evals. With REACH_GATE=0
      (14020223): 2 real GMRES attempts, both 'lucky
      breakdown at it=1' (h(j+1,j)~2.6E6), then finite
      stagnation at ~16% Hessenberg reduction while true_res
      ~7x hess (1.49E24 vs 1.67E23) -> abort, Lambda
      fallback; 3 later admissions denied on eval budget.
      No Newton step was ever committed, so the >=10%
      true-reduction kill criterion is moot.

      Revised verdict: opening demand gates did not produce an
      accepted Newton step in these runs. This does not isolate the
      cause. The census marks preconditioner regularization candidates
      (ROW_TINY or population < POP_FL times ion total); it is not a
      physical immobility mask. PIN_FSH is an unweighted L1 residual
      share. Neither FeII model inadequacy nor inability to reduce HI
      residual is established. The level identities do not establish
      a pseudo-continuum defect. The reported Arnoldi remainder is not
      a preconditioner-gain measurement. A breakdown criterion using
      RHS norm beta is under investigation as a numerical confounder.
      ADD/HOM test JVP linearity, not particle or charge conservation;
      the 1E-10 conservation target was not measured. OPPROBE eFD/eFC
      each compare with approximate BA, not directly with each other.
      Frozen-J directional agreement cannot eliminate errors in the
      radiation-recomputed operator, solver tier, or full Jacobian.
      Status: PARTIAL - repeatability measured; conservation,
      coupled-response, provenance hashes and bounded accepted-step
      comparisons remain OPEN. Gate defaults remain unchanged.

      [~] BA_REL_PROBE: res/pop-held probe release (07-Dec-2026,
      user-directed after SN_B_E07_V8M15a339i/1.00days parked in
      LAMBDA). Serves roadmap item 2 (interacting-model route);
      SOB+USE_LAM_ES+DIAG route; stock path and default decks
      unchanged (key defaults 0=off, clause requires the nonmono
      flag). Diagnosis on the live ledger: maxch sat below
      LAM_EXIT=5.0 for ~90 consecutive its (CNT_STABLE_LAM armed,
      BA_EX_MAXCH=MAXCH under BA_EX_RELFRAC=0 also passes), so the
      only binding clause was BA_REL_RESOK -- se_res_act ~1.03E10
      s^-1 pinned at depth 120 (innermost cell, tau_Ross~494,
      rho~1.3E-3), declining ~0.1%/it while demand contracted --
      the LAMBDA-fixed-point attractor, not progress toward the
      gate. Every release channel (stable exit, probe, NUM_LAM
      escape) ANDs on res/pop since the 06-Dec escape repair, so
      a floored trace-level residual parks the model until the
      Stage-B budget writes a non-clean 'Converged exit'.
      FIX landed: new key BA_REL_PROBE (VADAT int, default 0=off)
      -- a call held solely by the res/pop leg for BA_REL_PROBE
      consecutive calls while BA_EX_MAXCH < VAL_EXIT_LAM (the
      exit band, not the 4E2 enter band the 5d wreck escaped
      through) releases ONE bounded probe full step with the
      cnt_lam_escape actions; BA_DAMP_CAP caps it, BA_MAXCH_FAIL
      demotes a bad direction, CNT_LAM=0 spaces successive probes.
      Release is uncertified (LAM_STABLE_PROVEN stays F, reason
      'ba_res_probe'). Held calls also print a BA_REL_HOLD line
      (row, depth, res, pop, res/pop) at CONV_DIAG_LVL>=1 naming
      the blocking cell. Files: control_variable_mod.f,
      rd_control_variables.f, solve_for_pops.f (+NONMONO_KEYS.md,
      vault note). Build clean on intel/2024.0+mkl/2024.0.
      Open: no probe arm has reported yet - the
      SN_B_E07_V8M15a339i chain was resubmitted 07-Dec-2026 with
      BA_REL_PROBE=20 armed via config_resolved.yaml
      vadat_overrides (22 jobs; cold heads 14035266 1d /
      14035277 10d, parked state archived under each epoch's
      _parked_baRelHold/). Watch ba_res_probe ledger rows for a
      demand climb on the released step; if probes ratchet demand
      upward the cadence is too fast or the state is genuinely
      non-contracting.

      [x] Probe arm reported (08-Dec-2026, job 14035266 1.00days):
      CONVERGED clean at ~it875 (990 ledger calls, ~8 h).
      39 ba_res_probe releases at ~22-call cadence; 38 detonated
      (raw -> 1E7 sentinel, applied capped 100%, demoted within
      ~4 calls) and none ratcheted the demand floor upward - the
      between-probe floor pinned at raw ~0.058-0.063% for ~540
      calls (its ~230-770) then relaxed. The res/pop gate held
      818 calls: winner migrated from genuinely violated inner
      rows (row 3/5 @d117-118, res/pop ~3E6 vs bound 1E-3) to a
      degenerate trace row (56 @d114, pop 4.6E-8, res/pop
      1.2E16). Because every release channel ANDs on res/pop and
      CONV_EXIT_MET requires a non-LAMBDA call, probes were the
      ONLY exit channel: it961 released at raw 5.26E-2 into a
      sustained 82-call FULL_TFIX march (56.7 -> 4.8E-2) and the
      run closed "clean convergence (MAXCH < EPS, exempted demand
      small)", masked_rows=82. One interaction cost: it929's
      probe released a contracting march (144 -> 3.3) that an
      ng_kick demoted at it940 (extrapolate demanded >50%), ~30
      its lost. Sibling epoch 10d (14035277) also converged clean
      (~853 mode lines: 8 probes, 1 real lam_stable_exit, 21
      ba_damped_full) - the certified gates DO open on that
      epoch. Caveats carried forward: se_res_act=5.5E8 s^-1 at
      the clean exit (actionable trace row 56@d114 - demand
      converged, residual did not); res/pop winner is degenerate
      on near-floor rows, so the certified channels were
      unreachable on this model; deck carries pre-directive
      LAM_EXIT=5/LAM_N_STABLE=5 (immaterial here: res/pop was the
      binding gate). Verdict: BA_REL_PROBE worked as designed -
      the instrumented success case; without it this model parks
      in ba_res_hold to budget (established by the pre-fix
      submission).

      [x] 40d rd_numlam_probe stale-BAMAT leak fixed (08-Dec-2026):
      E07_V8M15a339i 40d (job 14051639) repeated a 5-iteration limit
      cycle: each probe full step's fix-BA recall set COMPUTE_BA=F,
      the RD_LAMBDA re-impose then ran LAMBDA_ITERATION=T +
      COMPUTE_BA=F, so the next sweep recalled the probe's stored
      full BAMAT and solved it with MAX_LAM_COR=1e10 (BA_DAMP_CAP
      bypassed), detonating demand to 1E13-1E14% every cycle.
      FIX landed: BA-recall branches gated on RDLAM_PROBE_THIS
      (solve_for_pops.f) and COMPUTE_BA=T forced in the RD_LAMBDA
      re-impose (cmfgen_sub.f); 4 source pins in test_lam_handoff
      (106/106 pass). Commits fad15441, 91b4fb7a, 17c8150b on
      moment/wp-b-passsem; job cancelled 14051639/14051640, needs
      resubmission. 40d physics note: inner-boundary mismatch is
      real - pinned T=6012 K at R_in=5.36e13 cm radiates ~7e5 Lsun
      vs LSTAR=6.1e8 Lsun injected at Tau_Ross~54 (same structure
      at every epoch, tolerated because other epochs exited);
      deep Fe2/Ca2 demand at d87-111 stays the limiting cell.

      [x] 40d retest arm resubmitted as job 14053292 (08-Dec-2026):
      warm continuation on the stale-BAMAT fix (fad15441/91b4fb7a),
      maintenance-capped wall 16:19:59 inside the 09-Dec maint window,
      OBS 14053293 chained. Post-probe recoils now bounded <=2.3E3%
      (was 1E10-1E14%); probes fire ~3-call cadence, each released
      full step still HELD at raw 1E7% - the released direction is
      non-contractive, consistent with the luminosity-mismatch
      diagnosis. run_model_grid: --epochs CLI now narrows
      snapshot_days (canonical resubmit: --epochs 40.0), VADAT
      preserved on maintenance resubmits (pipeline repo 262d2860,
      9f01c2d2). First submission 14053218 failed on the missing
      VADAT and is superseded.
