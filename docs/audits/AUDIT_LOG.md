# AUDIT LOG - active audit programme

Tracks the live audits on `main`: when the code was audited, which
revision, which commits landed the corrections, and what is still
owed. Dated entries are git commit dates; audit-doc dates use the
repo DD-Mon-YYYY convention and match the commit history.

Update this file in the same edit that lands audit-driven code.

## Staleness notice (07-Dec-2026)

Every audit doc is a frozen point-in-time analysis of the named
audited revision; the per-audit status table below was last
refreshed 10-Nov-2026 and does not reflect later builds. No row or
audit doc below is a current-build claim - re-verify against the
run directories and `docs/CHECKLIST.md` before citing a status.

## Validation status vocabulary

Each audit reports the highest level reached; a higher level is
never inferred from a lower one.

| Level | Meaning | Statuses |
|---|---|---|
| SOURCE AUDIT | Source inspected and findings recorded | NOT STARTED / IN PROGRESS / PASS / FAIL / BLOCKED |
| IMPLEMENTATION | Code changes landed | same |
| UNIT TESTS | Named tests and results recorded | same |
| BUILD | Build verification recorded | same |
| MODEL VALIDATION | Representative physical model runs completed | same |
| SCIENTIFIC VALIDATION | Populations, conservation and emergent spectrum compared against a baseline | same |

## Active audits

| Audit | Doc | Audited rev | Code commits |
|---|---|---|---|
| FG radiation-field drift | [FG_FIELD_DRIFT_AUDIT.md](FG_FIELD_DRIFT_AUDIT.md) | `7220b616` | `b49b32d3`..`e6e8f47a` (10-Nov-2026): A1 per-ray same-direction estimator + pooled P90, A3 res-pass ordering below divergence check, same-census `FG_RF_CAPPED`, `FG_JUMP_MAX` OMP/finite fixes, `KN_OMEGA_POOL_V1`, `FG_RF_PEND`, ray-class split, `HEAL_STORE` census, eval-state bracket, shared `KN_DTAU_INT_V1` |
| FG fail-safe follow-up | same doc, appended cycle | `e6e8f47a` | `8fe9f4dc`..`280c4a44` (10-Nov-2026): `KN_JMP_SIBREF_V1` ISTAT, `FG_RF_FAILED` fail-closed maturity, `FG_JMP_FAIL_INJ` hook, eval-bracket push moved past last early exit |
| SOB great-iteration acceleration | [ACCELERATION_AUDIT.md](ACCELERATION_AUDIT.md) + [ACCELERATION_TODO.md](ACCELERATION_TODO.md) | `280c4a44` | D1 `6b1fa6d4`..`9901e33b`, D1a `1a21f41b`..`c77114b5` (10-Nov-2026): ITER_LEDGER accel columns (contract v2+v3), ITER_SUM `accel` row, `GET_MOM_AA_STATE` + `MOM_AA_RST`, stale-counter gate on `MOM_RF_RAN`, outer AA decoupled from `MOM_RF_AA` |
| Population-solver integrity fixes | [POPULATION_SOLVER_FIXES_2026-11-09.md](POPULATION_SOLVER_FIXES_2026-11-09.md) | `5c59a53f` | FINDING 2 `STEQ_RAW` raw-demand metrics landed (see doc); FINDING 1 quarantine and FINDING 3 floor-pin analysis only |
| Full iteration-cycle audit | [FULL_ITERATION_CYCLE_AUDIT.md](FULL_ITERATION_CYCLE_AUDIT.md) + [FULL_ITERATION_CYCLE_TODO.md](FULL_ITERATION_CYCLE_TODO.md) | `30b596bd` | T-01/T-02/T-03/T-06/T-14 and related landed through 04-Nov-2026 (incl. `lam_handoff_mod.f90`, ITER_LEDGER instrumentation) | Open: T-04 SOB frozen-tier self-suppression, T-05 resacc-off path, T-07 transient-guard census, T-08..T-11 integration test matrix, T-12 BA_DEM_EXR bounded release, T-13 MAXCH semantics doc |
| ES_ALI/ES_ALI_BA/BA_RES_ACC stack audit | [ES_ALI_BA_AUDIT.md](ES_ALI_BA_AUDIT.md) + [ES_ALI_BA_TODO.md](ES_ALI_BA_TODO.md) + [SOB_ACCELERATION_RESULTS.md](SOB_ACCELERATION_RESULTS.md) + [SOB_SLOW_MODE_ANALYSIS.md](SOB_SLOW_MODE_ANALYSIS.md) | working tree post `d6b48b24` | audit-only findings + 11-Nov-2026 guard/counter work: ES_ALI_BA requires ES_ALI (hard STOP), floor-hit counters ES_ALI_NFLOOR/ES_ALI_BA_NFLOOR, comment/doc updates; X1-X4 warm arms submitted (jobs 13036072-79) |
| KNOP production readiness | [KNOP_PRODUCTION_AUDIT.md](KNOP_PRODUCTION_AUDIT.md) | synthesis of the KNOP audit chain through 11-Nov-2026 | audit-only, no code change; verdict NOT READY - no converged KNOP model exists (FRESH_knop STOP it124 GS_REL_NOPROG_LIM, VAL_knop_formal STOP it1489 L-divergence), OBS defects D1-D4 verified with fixes unapplied; SOB+LAM_ES=T is the production route per user directive |
| KNOP second-pass math/physics audit | [KNOP_SECOND_PASS_AUDIT.md](KNOP_SECOND_PASS_AUDIT.md) + [KNOP_SECOND_PASS_TODO.md](KNOP_SECOND_PASS_TODO.md) | working tree post `11863be8` | audit-only investigation; corrects the non-contraction mechanism (`|Q|->1` strong-coupling compressing cells, not near-zero-GAM), confirms `KN_NO_GAIN` modifies physical extinction and the `+3 a_nu I` term is omitted by V13 convention, confirms population floor-pinned approximate null-space (distinct from FRESH_knop's field-maturity stall), finds ordered-march branch unobservable at runtime; comment-only fix of three future-dated `20-Nov-2026` source comments to `10-Nov-2026`; verdict remains NOT READY |
| KNOP P1-T1 field sensitivity | [KNOP_P1_T1_FIELD_SENSITIVITY.md](KNOP_P1_T1_FIELD_SENSITIVITY.md) | working tree post second-pass audit | diagnostic-only experiment (no solver change); `p1t1` manufactured `|Q|->1` driver case confirmed by two methods - `p1t1_analyze.py` re-march (~1e-8 vs production `I_M`/`I_P`) and a direct production-solver store perturbation (`FREEZE_I_NEXT=T`+`NEW_FREQ=F`, two amplitudes); `KN_DBG_INEXTM/P` debug captures added (unallocated in production); result: outward formal-solve gain `g=dI/dI_NEXT -> ~0.97` at `|Q|=0.998` vs <=7e-2 elsewhere, effective store gain `(1-relax)+relax*g ~ 0.983` at `INEXT_RELAX=0.5` - strong-coupling hypothesis SUPPORTED for the outward `I_P` channel; L=1 boundary artefact flagged (non-local response, amplitude-independent inward step); local single-cell estimate, global eigenvalue (P1-T1b) still open |
| KNOP P1-T1b lagged-map eigenanalysis | [KNOP_P1_T1B_LAGGED_MAP.md](KNOP_P1_T1B_LAGGED_MAP.md) | working tree post P1-T1 | diagnostic-only experiment (no solver-equation change); `p1t1b` driver case builds the dense `30x30` central-FD Jacobian of the full lagged `I_NEXT` store map (`knray p1t1b`, `DRV_P1T1B`, production `libsubs.a`/`.mod`); result: transport Jacobian **nilpotent** (compressing reads always target `write_slot+NM_RAY`, an acyclic frequency-ladder shift, `NM_RAY>=1`), all eigenvalues `0`; relaxed map spectral radius `1-INEXT_RELAX=0.5`, measured NL contraction `0.500015`; full map (sweep+`FG_KNOP_REFRESH_V1`) exactly seed-independent (`J=0`, store slaved to fixed opacities); **network gain does not approach 1 - radiation `I_NEXT` map cannot sustain drift**, field-maturity stall redirected to population-opacity outer iteration (P5); `KNOP_DIAG_NO_REGRID` diagnostic hook added (default `.FALSE.`, production unchanged) |
| KNOP P1-T1c dependency graph + outer drift | [KNOP_PRODUCTION_DEPENDENCY_GRAPH.md](KNOP_PRODUCTION_DEPENDENCY_GRAPH.md) + [KNOP_OUTER_POPULATION_OPACITY_DRIFT.md](KNOP_OUTER_POPULATION_OPACITY_DRIFT.md) | working tree post P1-T1b | audit-only (no production equation changed); PARTS 1-2 code trace complete - all `I_*_DEPTH_NEXT`/`I_*_PREV` reads/writes mapped, `I_*_PREV` = within-sweep recomputed copy (not persistent state), expanding branch + `I_P(NI)=I_M(NI)` channel link traced, rays shown independent, compressing read proven strictly slot-ascending (`NM_RAY>=1`); dependency rules admit backward edges via expanding `I_*_PREV` chain so cycles are structurally possible, but manufactured `J_T` graph is a verified DAG at all thresholds (Tarjan SCC, max chain 6) - nilpotence confirmed structurally for the manufactured model, production geometry still open (PART 3 spot-check + PART 4 multi-seed refresh not yet run); PARTS 5-6 frozen-opacity/population-feedback experiment designs specified, Arm A is the decisive radiation-vs-population split - all require production checkpoint runs |
| KNOP P1-T1b state-completeness audit | [KNOP_P1_T1B_STATE_COMPLETENESS_AUDIT.md](KNOP_P1_T1B_STATE_COMPLETENESS_AUDIT.md) | working tree post P1-T1c | audit-only (no solver change); verifies the `30x30` Jacobian is the COMPLETE fixed-opacity store->store map, not conditional - `I_STORE`/`I_PREV` proven within-sweep slaves (`I_PREV=0` cold boundary at freq1 INIT, `I_STORE` overwritten before any read), `MAP_F` snapshot/restores all slaved arrays each call; expanding `I_PREV` feedback confirmed INSIDE the sweep as weak same-slot (~1e-3 P) and backward (~1e-6) edges between different compressing depths - real but one-directional dead ends, zero cross-channel entries, no element self-loops, graph still a verified DAG; nilpotency VALID and COMPLETE for the manufactured model, refined to CONDITIONAL/OPEN only for production geometry (expanding/compressing ordering + `I_P(NI)=I_M(NI)` M->P path unpopulated here); refresh shown to be a separate fixed-point operator whose internal FLD iteration reads opposite frequency directions and could host cycles - convergence not nilpotence sets its seed-independence; `KNOP_P1_T1B_LAGGED_MAP.md` over-strong "no same/lower-slot" claim corrected |
| KNOP P1-T1e final validation | [KNOP_PRODUCTION_CYCLE_AUDIT.md](KNOP_PRODUCTION_CYCLE_AUDIT.md) + [KNOP_REFRESH_CONVERGENCE_AUDIT.md](KNOP_REFRESH_CONVERGENCE_AUDIT.md) | working tree post P1-T1d | audit-only (no solver change); PART 1 call-order VERIFIED clean - exactly two production `FG_J_CMF_NONMONO_V1` sites (`comp_j_blank.f:897`, `obs/COMP_JCONT_V4.INC:816`), only `cmfgen_sub.f` 2663/6404 reach KNOP, all complete `ML=1..NCF` sweeps with `FIRST_FREQ=(ML==1)`, `FREQ_IDX_ITER=0` at every start, checkpoint/restart touches only `I_*_DEPTH_NEXT`, `I_STORE`/`I_PREV` stay slaved - no stale-state path; PART 2 same-slot edges PROVEN I_PREV-mediated by structural elimination; PARTS 3-6 production dependency graph/SCC/nilpotency SPECIFIED but BLOCKED on a production checkpoint; PART 7 refresh convergence PARTIAL - mechanism+exit semantics traced, manufactured `J_full=0` shows clean convergence, multi-seed/tolerance/cap production recheck specified (needs `FLD`-level residual instrumentation) |
| KNOP P1-T1g production checkpoint | [KNOP_PRODUCTION_CHECKPOINT_AUDIT.md](KNOP_PRODUCTION_CHECKPOINT_AUDIT.md) | working tree post P1-T1f | PART 1 read-set audit COMPLETE - full source-level inventory of what `FG_KNOP_REFRESH_V1`->`KNOP_RAY_SOLVE_V1`->`SWEEP_FLD`/`MARCH` consumes mapped (frozen `KN_CHI/ETA_COEF/EXT`, `KN_FREQ`/`DLN_*`/`DBB`/`IC`, ray geometry `R_RAY`/`Z`/`GAM`/`GAM_MAG`/`dGAMdR`/`RAY_PNT`/`J_PNT`/`NI_RAY`/`MAX_LS`/`NM_RAY`/`DLMN`, stores `I_*_DEPTH_NEXT`, boundary+config scalars); kernel reads `PK_*` pack rebuilt from `KN_*` inputs so checkpoint must carry the frozen inputs not nominal arrays; serial capture point chosen before the OMP ray loop (OMP-safe); PARTS 2-7 writer/reader/replay/tests SPECIFIED not implemented - in-situ replay recommended over offline (avoids exposing `CONTAINS` internals); no production nilpotency claimed, PARTS 2-4 of P1-T1h still blocked on the checkpoint |
| KNOP P1-T1f ablation + structural-graph/FLD-residual spec | [KNOP_PREV_ABLATION_AUDIT.md](KNOP_PREV_ABLATION_AUDIT.md) + [KNOP_PRODUCTION_STRUCTURAL_GRAPH.md](KNOP_PRODUCTION_STRUCTURAL_GRAPH.md) + [KNOP_REFRESH_FLd_RESIDUAL_AUDIT.md](KNOP_REFRESH_FLd_RESIDUAL_AUDIT.md) | working tree post P1-T1e | PART 5 DONE (causal, manufactured) - `FREEZE_I_PREV` diagnostic flag + `p1t1bf` driver case; same-slot P edges ~4.8e-4 and M edges ~3e-9 collapse to exactly 0 under ablation, both FD amplitudes, repeatability ~1e-11 - same-slot dependencies CONFIRMED entirely `I_PREV`-mediated; offdiag nonzeros 30->16 (compressing reads unaffected); commits `1d5aa693`,`15793f4c`,`27eaf9b0`,`41b01c0e`; PART 1 checkpoint survey COMPLETE - `FGINEXT_GS` lacks `CHI/ETA/GAM/DTAU/Q`/ray geometry/`NM_RAY`/`DLMN`/`INEXT_RELAX`, cannot rebuild a sweep offline, diagnostic-only checkpoint writer specified; PARTS 2-4 structural graph + Tarjan SCC + targeted FD SPECIFIED but BLOCKED on that checkpoint - no production nilpotency claimed; PART 6 refresh telemetry ~90% already present (`KR_DBG_FLDM/FLDP`, `FG_RAY_VC` commit verdicts, `KN_RES_PASS`, `RESID`/`NPASS`/`NBAD`/`NTOT`/`IXIT`/`NCAP`/`NNEG`), independent L2 residual `q=norm(FLD-T(FLD))/norm(FLD)` is the single specified-but-unimplemented gap with a surgical hot-kernel plan |
| KNOP P1-T1g checkpoint design review | [KNOP_CHECKPOINT_DESIGN_REVIEW.md](KNOP_CHECKPOINT_DESIGN_REVIEW.md) | working tree post `9d807b22` | design review only - no serializer/reader/replay written; `DLMN` resolved (does not exist; `NFM_L`/`DLNM_L`/`DRF_L`/`NNF` are per-ray locals rebuilt by `MATCH_FREQ`); transport map A vs full refresh map B distinguished (distinct Jacobians, B adds data-dependent veto/cap/heal edges + all-to-all sibling-median `JMP_SIB` cross-ray edges via `KN_JMP_SIBREF_V1`); `FG_RAY_SEEDED` confirmed persistent algorithm state; ordered dispatch shown per-ray (`FG_ORD_SWEEP .AND. HAVE_PACK .AND. NI>=3`, `HAVE_PACK` gated by `KN_RAY_PACK_MB`); OMP shared `KN_HOT_SPENT` budget race confirmed - `TRY_HOT` gate-check and `CRITICAL` increment non-atomic, overshoot observed (`spent=3 cap=2`) under `SCHEDULE(DYNAMIC)`; `DRV_REPL` repeatability driver added (cases `repl`/`replo`/`replc`/`replh`) - committed stores bit-identical across capture->run->restore->rerun at `N_TH=1` on all configs and at `N_TH=4` on the hot-stress model; recommends two-tier architecture (compact topology checkpoint for structural graph + in-situ FD probe on frozen live `KN_*`) over the ~300MB full serializer; test_knop_ray 41/41 PASS; no production nilpotency claimed, serializer deferred |
| KNOP P1-T1h topology checkpoint + Layer-A graph | [KNOP_PRODUCTION_STRUCTURAL_GRAPH_RESULTS.md](KNOP_PRODUCTION_STRUCTURAL_GRAPH_RESULTS.md) | working tree post `d3d2478e` | PART 1 COMPLETE - versioned atomic `KNOP_TOPO` topology checkpoint added (`KNOP_DUMP_TOPO` gate default F, `DUMP_KNOP_TOPO_V1` before the OMP ray loop, `NEWUNIT`+`RENAMEFILEQQ`, opacity packs excluded by design since transport sparsity is opacity-independent); `knop_topo.py` reader + `topo` driver case (63); manufactured checkpoint 2116 B verified, test_knop_ray 43/43 PASS; PART 2 Layer-A conservative graph built (`knop_graph.py`): 90 vertices (2ch x 3ray x 3depth x 5slot), 789 edges, 6 disjoint (channel x ray) components of 15, edges follow traced donor/stencil/`I_PREV`/`ZERO_FLUX` rules with `NM_RAY=1` (FG_FREQ_MATCH=F); conservative graph CYCLIC - 6 nontrivial SCCs largest 15, not a DAG (expanding `I_PREV` chain closes frequency cycles); PARTS 3-8 NOT implemented (B1/B2 layers, in-situ FD probe, eigen, full test matrix); NO production checkpoint used, nilpotency NOT established for any state - conservative cycles need FD weight validation; commits `90d41165`,`b63345c3`,`355d2f4b`,`0dd58b02` |
| KNOP production failure isolation | [KNOP_FAILURE_ISOLATION_RESULTS.md](KNOP_FAILURE_ISOLATION_RESULTS.md) | `f67034a1` | diagnostic-only instrumentation landed `a5b4164a`..`11ef75c6`: `KN_FREEZE_COEF` fixed-coefficient snapshots + `KN_COEF_FP`/`KN_COEF_FPR`/`KN_COEF_FP_DRIFT` fingerprints, `KN_MAT_FREEZE` population hold via GS_POPS_HELD, `KN_Q_RESID` independent one-pass map residual (shared sweep state saved/restored), ordered/unordered march census counters printed per refresh; VADAT plumbing `355f23cf`/`777b0e36`, hold `3b8f7959`, dispatch-pin update `11ef75c6`; semantics audit `9ffb62a5` (freeze scope = refresh snapshots only, RES_Q = raw pre-relaxation pass-1 defect at OMEGA_RAY=1.0, sum fingerprints weak to cancellation); coefficient checksum corrected to standard 64-bit FNV-1a (byte-wise, spec offset basis/prime, dims mixed, KN_FNV1A_* module procedures; supersedes word-wise `f67034a1`; ifort wrap verified by spec vectors; drv_fnv1a 12/12 + test_fnv1a 4/4; prod-size cost 0.28 s/refresh-pair; running exe 8afd8591 predates both, cmfgen_dev.exe restored bit-identical after validation build, cmf_flux.exe relinked 526d6301); test_knop_ray 43/43 PASS; four warm-restart arms from FRESH_knop it125 launched single-threaded (R freeze+hold, R2 perturbed I_NEXT seed, M hold-only, C control+q-resid; jobs 13065894/96/98/911); interim runtime its125-130: all arms inherit pops-held state (C not yet a live coupled control, M/C bit-identical through 6 refreshes), rf_resid plateau ~0.031 vs tol 0.002, Q ~3.09 static, R-vs-R2 seed diff decayed, cell50->0 indicates floor-normalized residual on weak columns; Phase 4 Q-location diagnostics added behind KN_Q_RESID (KN_QA_* per-ray per-channel argmax cell/value/VMAXF + q argmax/q dist refresh prints; compile clean, exe restored bit-identical, future runs only); GS_MAXCHG argmax trajectories parsed: R/R2 condense onto persistent deep cell (54,30,8712) 'cycle' class, M/C wander among shallow cells at pinned 3.11e-2 - first clean R-vs-M behavioral split; C still pops-held through it130, M/C comparison inconclusive; commit-path audit: verdicts mostly committed (2-4 jump-rej + ~1 capped of 85), per-cell proposed/retained at argmax not exposed by current output); it131-132: C still pops-held (M/C inconclusive), M/C argmax localized onto (4,81,1249) 'cycle', R/R2 retained_max jumped ~63 with rf_resid pinned; store-slot mapping verified: FREQ_IDX_ITER is 0-based so printed f=8712 -> field k=8713 -> store slot 8712, argmax d is geometry index K not model depth; its134-145: M/C converging (rf_resid ~0.031->0.0056, unconverged 5258->~200) with pops still held, R/R2 pinned ~0.030 with Q jumping to ~10 - consistent with D (frozen refresh-side coefficient snapshot destabilizes the lagged refresh map), C pop-release gate still closed so M/C population comparison remains inconclusive; watch-cell commit telemetry landed (`1c875cd5`/`86fca689`/`247c9ad6`/`5a60e316`): VADAT `KN_WATCH_CELL`/`KN_WATCH_K`/`KN_WATCH_LS`/`KN_WATCH_SLOT` arm a read-only capture in WRITE_STORE/WRITE_STORE_CAP (V1 raw/capped, V2, VMAX_F, DLOC denominator, DLOC, post-write store) plus a per-solve verdict/exit record in KNOP_RAY_SOLVE_V1 covering rejected rays, OMP CRITICAL print, single-writer capture under the parallel ray loop; diag exe md5 9d64ca53 staged at /tmp/cmfgen_diag_install (pinned 8afd8591 restored bit-identical); neutrality A/B jobs 13071411 (off) vs 13071413 (on at 54,30,8712) pending on interactive; libsubs.a FS-corruption repaired (53 members recompiled); test_knop_ray/lagged_field/status_text 35/35 PASS; Phase-2 completeness pass `6ce9a623`: record now prints IXIT_M/IXIT_P/NXIT exit classes, FG_RAY_DCH, rebuilt post-INEXT V1I with limiter flags (INEXT/sanitize/FG_COMMIT_NC bits) and DLOC branch id (V2>0 vs V2<=0 floor test); diag exe b4686fa1 staged (batch resolves exe at exec time so queued A/B jobs pick it up); neutrality jobs 13071411/13071413 still PENDING on interactive; its139-146: M argmax localized on shallow (3,82,****) 'cycle' at 5.6e-3 (f column overflows I-field, parser now tolerant, FREQ_IDX_ITER=1636 per user trace -> continuation watch slot 1636), M Q residual now growing 3.09->~20.7 on the same trajectory shape as R/R2 while rf_resid holds ~0.0056 - Q argmax fields unavailable on running exe, diagnostic exe emits them; Phase-2 review 2026-11 (results doc section 12): M watch slot VERIFIED from source - FG_GS_ARGL=FREQ_IDX_ITER is the 0-based store slot of I_M/I_P_DEPTH_NEXT(N_COMP,NP,NCF_IN), WRITE_STORE commits STORE(KC,LS,LS2-1) so slot=FREQ_IDX_ITER; KN_ND=ND and K=model-depth index in both argmax and WRITE_STORE conventions (correction: d is model depth, not a separate geometry index); DO_NONMONO_FREQ_MATCH unset so grid static; KN_Q_RESID semantics documented (one-pass per-ray max defect at OMEGA_RAY=1.0 vs committed store-to-store refresh residual - different maps, not comparable norms); Q growth shown NOT M-specific - R reaches ~325 by it146 vs M ~59 (it147), both with flat rf_resid and stable unconverged counts, consistent with commit-gating hypothesis (hypothesis only, KN_QA_* data pending on diag exe); M explicitly NOT at maturity (rf_resid ~0.0056 vs 2e-3 tol, cycle-class argmax, Q rising, pops held);  Phase-2 work order 2026-11-12 (results doc section 13): A/B jobs 13071411/13071413 (+chained 13071412/13071414) confirmed PENDING - never executed, all runtime neutrality comparisons BLOCKED on scheduling; pre-execution evidence verified - both jobs resolve CMFGEN_PROG=/tmp/cmfgen_diag_install/exe/cmfgen_dev.exe (md5 b4686fa1, path left untouched), all numerical inputs SHA-256-identical incl. FGINEXT_GS=7f080ec9 matching the FRESH_knop it125 source, only watch-cell keys+paths differ in config_resolved.yaml; fg_j_cmf_nonmono_v1.f proven identical 6ce9a623->88dcf220 (KNOP-source equivalence), complete exe provenance NOT PROVEN; Q-reporting corrected diagnostic-only (uncommitted diff): ray census KN_QS_STAT, sentinel-free per-ray-max percentiles, cell-level KN_QC histogram/threshold/max (0.1-dex bins, exact counts, KN_Q_ACC armed only during verify passes), argmax exact-defect/floor-dom/production-coincidence (SAME-RAY-SAME-CELL etc vs FG_RAY_WI/WL) and gs-cell-match (J_PNT model->ray direction corrected pre-build) telemetry; new diag exe 34f5c1d2 staged at /tmp/cmfgen_qcells_install, pinned 8afd8591 restored, b4686fa1 preserved; test_knop_ray 43/43 + lagged_field + status_text PASS; residual definitions documented (production = last-pass raw DCELL pre-relaxation vs Q = one-pass scratch map at KN_RAY_OMEGA=1.0, neither includes commits/ladder/outer chain); correction: DO_NONMONO_FREQ_MATCH is FORCED T under KNOP (freq_match=T in M OUTGEN), 12.1 "unset" claim corrected - slot mapping stands (slot=FREQ_IDX_ITER=1636, COMP_DEPTH_IDX identity since all 70 depths compress, L=1637, physical nu pending); M still RUNNING it~149 Q~79 rising, NOT converged; continuation NOT AUTHORIZED - gates 1-4 open (A/B pending, arms live, new-cell data needs 34f5c1d2 run); residual-semantics CORRECTION at e87f0e7b (results doc section 15): KN_RF_RESID/FG_GS_MAXCHG are per-ray PRODUCTION inner-sweep residuals (MAXVAL of KNOP_RAY_SOLVE_V1 MAX(RES_M,RES_P), div-masked), NOT committed store-to-store drift as sections 12-14 implied; FG_SW_MAXCHG is the I_NEXT write-back churn max (the printed "max rel. change" and argmax-history coords are CHURN argmax, not KN_RF_RESID argmax - M (3,82,1636) and R/R2 (54,30,8712) are churn cells); FG_RF_DCHG=max retained WRITE_STORE/_CAP delta over VC 0/3; FG_RF_PEND=max JUMP veto metric over VC 1/2 (proposed-but-unretained, veto normalization); commit verdict->FG_RAY_DCH map verified; commit-gating hypothesis re-stated against store-level metrics not KN_RF_RESID; four-arm termination 2026-11-12 ~15:51 (scancel at iteration boundaries, ~5h52m wall, diagnostic experiment NOT a converged model): final its R154/R2-153/M157/C157, snapshot metrics section 14, checkpoint md5s section 16.2 (C FGINEXT_GS re-checksummed post-termination 980b258c - first pass c5a95d9a was mid-write); Phase-3 ordered-branch Q histogram verified on current source - b5bca528 four gated KN_Q_ACCUM sites in SWEEP_FLD_ORD inline march + a37425a2 regression test, lagged_field "four gated KN_Q_ACCUM sites"/"MARCH keeps its four unordered sites" PASS, KN_Q_ACC armed only around the two L_QP verify passes; sibling-reference values added to watch record 3c41b335; per-channel production context + Q channel maxima + sibref@qargmax added to Q argmax report 4a37e175 (KN_PA_RES/IX/NP/OMG captured per ray after each production sweep before OMEGA_RAY resets, all inside [KN_Q_RESID] scope, off by default); diag exe f7e996d3 staged at /viper/ptmp1/sbrennan/SN2024pba/cmfgen_qfix_install (supersedes ad8e1e05), pinned 8afd8591 restored bit-identical; watch A/B pair 13073518/13073520 COMPLETED ~26min on viper07 - OUTGEN numerically identical modulo 10 KN_WATCH blocks+timestamps, GS_STATE bit-identical d8aebc35, FGINEXT_GS differs 59837 bytes ALL at 1-3 ulp (rel ~1e-16, denormal-tiny ~1e-34 values) under 2 allocated OpenMP threads (cpus_per_task=1 requested, 2 granted) - INCONCLUSIVE pending watch_A2 noise-floor control job 13075411; dependent OBS 13073519/21 still queued (not neutrality evidence); M continuation STILL NOT AUTHORIZED - needs bitwise-neutrality verdict on single thread if 2-thread noise floor nonzero, plus MATCH_FREQ donor map and Layer-D store checksums deferred to targeted follow-up (results doc section 17); Phase-3 continuation 2026-11-12 ~17:10 (results doc section 18): A2 control 13075411 COLD-STARTED (SCR_READ "Error opening POINT1/POINT2", great-iteration count 1, iter1=2149 s) and was cancelled ~45 min in - probable staging/submission race in the manual fallback path after the earlier conversion failure, NOT a checkpoint-content defect; thread-count correction - every "single thread" config actually ran 2 OpenMP threads (viper grants a core pair minimum, slurm bumps OMP_NUM_THREADS to allocated count; iso_M/.out confirms), so all four-arm and watch_A/B trajectories already contain 2-thread run-to-run noise and true single-thread is unavailable on this cluster; exe-pair neutrality SUBMITTED on partition=small, all warm from iso_M it157 (FGINEXT_GS 893143f3 verified staged), identical VADAT (KN_Q_RESID=T, KN_WATCH_* at 3/82/1636, KN_MAT_FREEZE=T, KN_FREEZE_COEF=F explicit), NUM_ITS=2: neut_QC 13077575 on qcells exe 34f5c1d2 (recovered /tmp->shared cmfgen_qcells_install, md5 re-verified) vs neut_QF 13077577 + neut_QF2 13077583 on qfix exe f7e996d3 (QF2 = run-to-run noise floor the failed A2 was meant to supply); SN_HYDRO_DATA ea6c5d5b pre-seeded so the pipeline takes the use_existing_sn_hydro skip-conversion branch (same path watch_A/B took, avoids missing-.swd failure and manual staging); jobs PENDING on QOSGrpCpuLimit at submission; verdict rules and first-check (great iteration count ~157 not 1) recorded in results doc 18.3; unit tests re-verified on current source (ray 43/43, lagged_field + status_text all PASS); Mcont config updated (KN_FREEZE_COEF=F explicit, SN_HYDRO_DATA seeded) still NOT submitted - gated on the exe-pair neutrality verdict; Phase-3b census-format fix + neutrality rerun: all three 18.3 jobs warm-started correctly (great iteration count 158, two its configured) but died at ~13 min with forrtl severe(61) format/variable-type mismatch at fg_knop_refresh_v line 7825 - the KN_QS_STAT census WRITE used '(A,7(I8))' with TWO character items + seven integers; diagnostic-only defect, no solver state at risk, no iteration could complete so no verdict possible (QC 13077575/QF 13077577/QF2 13077583 FAILED exit 61:0, OBS never ran); full audit of every WRITE in the 24c95ec1..HEAD diagnostic diff found this the only format/item mismatch; fix = '(A,A,7(I8))' commit 6f341c99; two fixed builds preserve the old-vs-new source comparison - qfix2 md5 6f7b9021 (HEAD) at cmfgen_qfix_install and qcellsfix md5 2ce56fca (24c95ec1 file + identical one-line fix) at cmfgen_qcellsfix_install (original 34f5c1d2 qcells exe permanently unusable for the byte-compare gate - carries the census bug); deterministic rebuild of HEAD reproduced 6f7b9021 bit-identically; pinned production 8afd8591 restored after each build; neut2 arms SUBMITTED on small partition, same iso_M it157 warm checkpoint (FGINEXT_GS 893143f3 verified in all three), identical VADAT_INIT, NUM_ITS=2: neut2_QC 13080449 (OBS 13080455) on qcellsfix 2ce56fca vs neut2_QF 13080450 (OBS 13080461) + neut2_QF2 13080451 (OBS 13080462) on qfix2 6f7b9021; failed-arm pre-crash telemetry recorded (results doc 19.4): ordered-only census 84+84 solves, Q max 80.585 vs refresh resid 0.033, unconverged 103520/623470296, 365 store cells >50% - first complete ordered-branch Q census on the iso_M it157 state |

## Per-audit validation status (10-Nov-2026)

| Audit | SOURCE AUDIT | IMPLEMENTATION | UNIT TESTS | BUILD | MODEL VALIDATION | SCIENTIFIC VALIDATION |
|---|---|---|---|---|---|---|
| FG drift (both cycles) | PASS | PASS | PASS - test_knop_ray 41/41, pin suites green | PASS - member objects compiled and archived each phase | NOT STARTED - run_model_grid job owed; 1 vs N-thread and emergent-spectrum checks still outstanding | NOT STARTED |
| SOB acceleration | PASS - Phases 1-6 audited | PASS - D1+D1a diagnostics landed | PASS - test_iter_ledger 31/31, test_mom_aa_state 62/62, test_knop_ray 41/41 | PASS - incremental member compiles (`solve_for_pops.o`, `iter_ledger_mod.o`, `mom_j_cmf_nonmono_v1.o`, `rd_control_variables.o`); full `./build.sh` not re-run this cycle | NOT STARTED - benchmark arms E1-E7 not submitted | NOT STARTED - Phase-8 validation not started |
| Population fixes | PASS | IN PROGRESS - FINDING 2 core landed; FINDING 1 analysis only; FINDING 3 partially done | NOT STARTED - cap-vs-raw and floor-semantics tests still owed | IN PROGRESS - `ifort -fsyntax-only` clean on `solveba_v13.f`; full `./build.sh` + `run_all_tests.py` pending per the audit doc | NOT STARTED - fast-model A/B/C pending | NOT STARTED |
| Full iteration-cycle | PASS | IN PROGRESS - see TODO row above | IN PROGRESS - T-06 ledger landed; T-08..T-11 integration matrix not started | NOT STARTED for this cycle | NOT STARTED | NOT STARTED |
| ES_ALI/ES_ALI_BA/BA_RES_ACC | PASS - three mechanisms traced to source, runtime evidence from adp2_tauto/FRESH_sob/dieoff | PASS (guards/diagnostics only) - check_param_consistency STOP on ES_ALI_BA without ES_ALI, inert-gate warning, TRI warnings, floor docs; no solver-math change | PASS - test_dvc 170/170 incl. new esalif floor case, test_vadat_keys 85/85, test_fg13 20/20, test_iter_ledger 31/31, test_sob_line_es 9/9; J-loop OAB block still lacks a compiled unit test (T3 open) | PASS - `make KEEP_EXE=1 all` exit 0 after counter/format fixes | IN PROGRESS - X1-X4 warm arms submitted 11-Nov-2026 (jobs 13036072-79), cold dieoff anchor running | NOT STARTED - decision gate pending arm convergence |

### Population-solver outstanding items (from POPULATION_SOLVER_FIXES_2026-11-09.md)

- BA_QUAR permanent quarantine: bounded quarantine age,
  periodic raw-residual reassessment, justified release criteria,
  diagnostics for newly-quarantined and released equations,
  protection against immediate re-quarantine.
- POP_TRACE_MAXFAC: raw-demand vs applied-correction diagnostic
  pair; unit tests proving clipping cannot manufacture
  convergence.
- POP_MASK_FLOOR: floor-semantics tests, conservation tests,
  disabled-path regression, decision on a matrix-level pin.
- Full `./build.sh`, aggregate `run_all_tests.py`, and fast-model
  validation - all pending.

## Rules for new entries

- One row per audit cycle (a new audit doc, or a follow-up cycle
  appended to an existing doc).
- `Audited rev` is the revision the audit inspected, not the rev
  that landed the fixes.
- `Code commits` lists the contiguous hash range the cycle landed;
  leave blank for audit-only findings.
- Update the per-audit validation table in the same edit that lands
  audit-driven code; a level moves only when its named evidence
  exists (e.g. MODEL VALIDATION needs the run recorded, not just
  submitted).
- Filenames in this folder: `NAME_AUDIT[_YYYY-MM-DD].md` for
  point-in-time audits, undated for living docs like this log and
  the two active audit files above.

## 2026-11-13 - Phase 4: KN_QC race fix + Q argmax store mapping

- Audited KN_QC histogram: confirmed shared-gate race
  (KN_Q_ACC/KN_Q_ACC_CH toggled per ray inside the OpenMP
  loop; shared KN_QC_* counters updated concurrently).
  Prior cell histogram/percentile/channel-max output is
  invalid evidence.
- Replaced with L_QP-gated per-ray/per-channel accumulation
  (KN_QC_*_RAY(LS,CH,...)), channel from local INWARD,
  serial reduction after the ray loop. MARCH gained L_QP.
- Added Q-argmax inverse J_PNT mapping (qmap2 class A/B/C),
  retained-store readback at slot L-1, pre-refresh
  KN_QARG_* snapshot for before/retained pairs, and
  VMAX_RAW vs floored VMAXF reporting.
- Tests: test_knop_lagged_field.py updated + 3 new checks,
  all pass; test_knop_ray 43/43; status-text all pass;
  build clean. Diagnostic-only, defaults off, production
  exe untouched.
- One-refresh iso_M it157 run staged recipe documented in
  KNOP_FAILURE_ISOLATION_RESULTS.md section 20.5; submission
  pending.

## 2026-11-13 - Phase 4 follow-up: KN_QC allocation-failure path

- Closed the KN_QC_READY gap: per-ray histogram arrays could
  be unallocated after a STAT=IOS2 failure while L_QP verify
  passes still called KN_Q_ACCUM.
- KN_QC_READY defaults FALSE, requires clean STAT plus all
  five ALLOCATED checks, gates the accumulator early return,
  the serial reduction and the summary; cleanup resets it and
  deallocates per array.
- Summary prints explicit unavailable text rather than a zero
  histogram; Q residual path unchanged.
- Tests: new alloc-failure-path checks, all 172 pass,
test_knop_ray 43/43, build clean. Diagnostic run still not
submitted.

## 2026-11-13 - Phase-4 measurement run 13117853

- Staged p4_qargmax run manually (pipeline conversion bypassed):
  Phase-4 exe 3457bbb2, iso_M it157 checkpoint verified
  (FGINEXT_GS 893143f3), neut2_QF config, KN_Q_RESID=T,
  KN_FREEZE_COEF=F, KN_MAT_FREEZE=T. Job ran 24.5 min on
  vipc2323, two refreshes at great iters ~158-159, scancelled.
- Result: Q argmax ray 83 ch2 j=2 L=1330 is class C writable
  (K=2, CDI=2, slot 1329). Store before==retained=2.79114E-28,
  delta 0, verdict jump-reject (vc=1) both refreshes. Ray-level
  FG_JUMP_MAX veto from an unidentified different cell freezes
  the whole ray; the argmax cell's own delta ratio ~0.26.
- VMAX_RAW=2.07e-28 proves the 1e-25 VMAXF was pure floor;
  defect is ~80x the dead column's peak.
- Race-free histogram valid for first time: ch2 max 80.58,
  only ~116 cells DCELL>1 of ~1e8 samples.
- Next: instrument FG_JUMP_MAX argmax to name the vetoing cell.

## 2026-11-13 - KN_JUMP_DIAG veto-trigger attribution implemented and measured

- FG_JUMP_MAX records the veto trigger per ray/channel under
  KN_JUMP_DIAG (VADAT key, default F): branch 0-3 (none,
  non-finite, sibling-fallback, ordinary jump), KS/KC/JP/L2,
  V1/V2/VMAX_S/REF, ratio/threshold. Production math unchanged;
  KN_JT(KN_NP,2) is ray/channel indexed for OpenMP safety; one
  compact record per exceeding channel on rejected rays.
- Commits 8d100053, dfef0cfb, 1cbe1904, 086b707c. Tests: 187
  lagged-field checks, 43/43 ray, status-text pass; builds
  0672cd89/d2f98b4d/5aac7cb6, final clean 597a500a.
- Experiment job 13120025 (p5_jtdiag, iso_M it157 lineage,
  KN_FREEZE_COEF=F KN_MAT_FREEZE=T KN_Q_RESID=T KN_JUMP_DIAG=T):
  two refreshes. Refresh 1 no veto; refresh 2 ray 83 ch2
  jump-rejected by BRANCH 3 ordinary jump at (K=2,j=2,L=1437,
  slot 1436): V1=1.70E-23 vs V2=9.51E-26, ratio 177.7 > 50.
- Column is floor-level dead (VMAX_S~9.5E-26); candidate is ~11x
  below sibling REF=1.83E-22 -- veto suppresses a recovery write,
  a self-reinforcing latch, not an extreme seed. Q argmax same
  ray/point, l=1372, still frozen (delta 0).
- Veto intermittent across the two refreshes; recurrence at the
  same cell not yet established. Diagnostic-only; no solver or
  commit-policy change; no production-readiness claim.

## 2026-11-13 (KN_SIB_DEPTH same-depth sibling measurement)

- Added KN_SIB_DEPTH_SNAP_V1 (commits b5048d7b, aadfa169): a
  serial, KN_JUMP_DIAG-gated snapshot of the retained M/P store at
  K=2, ray 83, L=1435..1439 taken before the OpenMP ray loop.
  Nearest-rank order statistics; invalid values excluded; no
  cross-ray reads inside the loop.
- Job 13122828 (exe 4bd70f4f, checkpoint 893143f3, it158-159, two
  refreshes): ray-83 P-channel retained store at K=2 is rank 2/84
  at L=1437, L=1438 AND L=1439 -- a contiguous band ~470x below
  the same-depth median. M channel dead floor, no anomaly.
- Classification A: genuinely anomalous stale store, not a
  legitimate spatial variation and not an over-broad distribution.
  The veto candidate V1=1.67E-23 sits at 0.35x the same-depth
  median -- the rejected write would move ray 83 TOWARD the
  sibling-consistent field, confirming the self-reinforcing latch.
- Spectral impact unverified; requires formal-solution/emergent-
  spectrum check. Diagnostic-only; no solver change.

## 2026-11-13 (Phase-5 stale-store audit: census, geometry, trajectory, provenance, data flow)

- Added KN_CEN full-store census (per-ray exceed counter,
  depth x log-band histogram, top-4 worst-VR records per
  ray/channel) and KN_GEO geometry-conditioned sibling stats
  (all / nearest-impact-parameter / nearest-|mu|, n=8), plus
  KN_WATCH_CELL per-cell commit tracing. All gated on
  KN_JUMP_DIAG/KN_WATCH_CELL; read-only; commits 1ac9d3a0,
  96acb945, b3ce7753 (report-format fixes after a forrtl
  severe(61) on the first census print).
- Job 13125258 (exe md5 116b8e87, checkpoint 893143f3, it158-162,
  five refreshes, vipm2001 2 threads): census finds exactly 14
  exceed cells per refresh, ALL on ray 83 ch2 (7 at K=1, 7 at
  K=2, band 22; worst at l2=1437 and l2=1371). M channel clean.
  No other stale regions.
- KN_GEO: ray 83 stays rank 2/8 of geometry-matched neighbors at
  all three slots; deficit ~142x at trigger L=1437, shrinking to
  ~6-15x at L>=1438 where near rays carry less flux. Outlier
  persists after geometry matching.
- Trajectory: V1 frozen at 1.6652E-23 (drift ~2E-05 over five
  refreshes), V2 frozen at 9.9945E-26, jump-reject every refresh,
  ray exits unsolved; global residual falls 3.3E-02 -> 5.6E-03
  and unconverged cells 103520 -> 156. Classification A: stable
  candidate under a frozen stale store.
- Provenance: anomaly present in FRESH_knop it124 cold-start
  checkpoint; rejections since ~it3; p5 tag-mismatch rebuild
  (I_NEXT=0, SEEDED=0) shows the anomaly REGENERATES from a
  zeroed store -- iteration dynamics produce it, the veto only
  preserves it. Exact first-writing iteration unrecoverable.
- Data flow: I_*_DEPTH_NEXT feeds only the KNOP lagged solve and
  the OBS KNOP warm-start under DO_NONMONO_KNOP; the SOB
  production path never allocates or reads it. Stale store
  cannot affect the production spectrum.
- Recommendation: commit-policy experimentation is justified as
  a gated diagnostic (the latch is confirmed), but the root
  cause is upstream -- ray 83's solve produces the low field in
  the l~1330-1437 band (same region as the persistent Q argmax).
- Tests: KNOP suites pass; build clean through the harness
  stage. Diagnostic-only; no solver/commit-policy/default
  change; no convergence or production-readiness claim.

## 2026-11-13 (Phase-5.1 ray-83 lifecycle and root-cause audit)

- Provenance resolved: the "git 1c6abd31(dirty x30)" submission
  string describes the PARENT workspace repo, not cmfgen_jfnk.
  The measured exe (md5 116b8e87) reproduces current source for
  every audited routine; only diff is the KN_WATCH relocation.
- NXIT=-1/NPASS=0 explained: KN_WATCH_CELL printed before the
  result-arg finalisation, so it emitted entry sentinels on every
  ray. Moved the block after NPASS/RESID finalisation
  (diagnostic-only; no solver change).
- Root cause narrowed: ray 83 has GAM>=0 at all ray points, so
  HAS_CP=false and both sweeps take the .NOT. HAS_CP fast exit
  at NPO>=2, which FORCES RES=0.0 without measuring. The "clean
  exit" is a minimum-pass shortcut, not a verified fixed point.
  KN_Q_RESID verify shows a true one-map residual ~8.0E+01 on
  ray 83 (argmax j=2, l~1330, near-floor cells ~1E-28).
- MATCH_FREQ/SRC_PRIME/KN_ORD_SPV audited: one consistent
  coupling contract (expanding L-1 signed-Q in-pass fresh;
  compressing L+NFM_L ABS-Q at compressing-depth points). Ray
  83 never invokes the compressing remap; MATCH_FREQ is correct
  and irrelevant to the anomaly.
- Directional sweep: M-then-P ordering correct; IM_NI supplies
  the outward inner boundary. First anomaly at inner boundary /
  ray point j=2 across l~1330-1437.
- Coefficients/geometry normal: rejected candidate V1 is
  sibling-consistent (0.35x median, inside p10-p90); only the
  retained store is anomalous -> lagged-store bookkeeping plus
  under-converged solve, not an operator fault.
- Tests: test_ray83_lifecycle_audit adds 14 source-pattern pins
  (all PASS); full KNOP suite passes; ifort build clean.
- GAM terminology corrected: signed comoving frequency drift,
  not Lorentz factor.
- Recommendation: commit-policy experiment NOT yet justified --
  releasing the veto would commit an unverified under-converged
  field. Next experiment: measure (not force) the residual on
  the .NOT. HAS_CP exit for ray 83 to test whether
  under-convergence is the root cause.
- Status: PASS WITH LIMITATIONS; diagnostic-only; no solver or
  commit-policy change; no production-readiness claim.

## 2026-11-13 (Phase-5.2 ray-83 no-compressing fast-exit probe: implementation)

Implemented the diagnostic experiment recommended by the
phase-5.1 audit: measure whether ray 83's expanding-only KNOP
solve converges under the ordinary iteration once the
.NOT. HAS_CP forced-clean-exit shortcut is bypassed, without
letting the measured candidate touch the retained store.

Source changes (all diagnostic-only, default off):

- plane/fg_j_cmf_nonmono_v1.f: KN_NOCP_PROBE/KN_NOCP_PROBE_LS
  module state + KN_NOCP_PROBE_RAY predicate + SET_FG_NOCP_PROBE;
  .NOT. HAS_CP exits in SWEEP_FLD and SWEEP_FLD_ORD gated on
  .NOT. L_NOPROBE; per-pass NOP_PASS/NOP_CELL telemetry
  (residual, |VNEW-VOLD| at argmax via WRC_ADEL, omega
  snapshot, same-direction ratio with freshness flag, five
  DCELL threshold counts inside the NBAD_CUR significance
  gate, hot flag, per-direction pass/exit recording);
  commit isolation (WRITE_STORE, WRITE_STORE_CAP, seed flag,
  HEAL_STORE all skipped for the probe ray; would-be verdict
  kept in NOP_VC, FG_RAY_VC=7); refresh-level KN_NOP_ARM
  index validation and before/after store checksums.
- new_main/mod_subs/control_variable_mod.f: VADAT declarations.
- new_main/mod_subs/rd_control_variables.f: VADAT reads +
  setter call.
- unit_tests/python/test_knop_lagged_field.py: 27 new pins
  plus updated HAS_CP-exit and seed-waiver regex windows.

Part-1 audit findings (recorded in results section 26.2):
SWEEP_FLD fast exit fires after pass 1, SWEEP_FLD_ORD after
pass 2; the just-measured RES is overwritten by RES=0; OMEGA
is per-sweep reset and ratio-damped; M/P are fully separate
solves; the L_QP verify path cannot be reused for iteration.

Verification: single-file ifort compiles clean for all three
sources; full python suite passes. Full ./build.sh and the
two-job baseline/probe experiment pending at log time.

Strict non-change list honoured: no transfer equation, GAM,
MATCH_FREQ, source coupling, boundary, opacity/emissivity,
population solver, KN_RAY_TOL, pass cap, commit threshold or
sibling-reference change; no new default-on diagnostic; no
convergence claim from IXIT=0/RES=0.

## 2026-11-13 (Phase-5.2 build, submission and static validation)

./build.sh completed clean for the Fortran tree; both
cmfgen_dev.exe and the obs binaries were produced. Unit
suite: 86/89 test files pass; the three failures are
environmental and pre-existing (two hardcode missing
/ptmp fixture paths, one needs the unbuilt opac/ module);
test_sob_prof recovered after an obs/ object rebuild.
Source revision f8c9573f + the uncommitted phase-5.2 diff;
exe md5 2f8fc36c888118dda3a8a4b1bcd80e85 identical for the
tree exe and the cmfgen_p8_install copy both jobs use.

Jobs: baseline dessart_m15_2p82d_KNOP_p8_base FINAL
13129245 (RUNNING, 2 OpenMP threads launcher-resolved),
probe dessart_m15_2p82d_KNOP_p8_probe FINAL 13129255
(PENDING at log time); OBS dependents 13129246/13129256.
Checkpoint FGINEXT_GS md5 893143f3c47405f23d4c7aca57d64080
and SN_HYDRO_DATA md5 ea6c5d5bd2d1c0ae785d70d4c9a56053
verified identical across iso_M, p8_base and p8_probe.
Resolved-config diff confirms the only VADAT delta is
KN_NOCP_PROBE=T + KN_NOCP_PROBE_LS=83; baseline VADAT
carries no KN_NOCP keys.

Static validation recorded in results section 26.5:
FG_RAY_VC=7 matches no verdict COUNT()/MAXVAL mask so the
probe ray is excluded from every commit-verdict counter
and maturity inputs (maturity reads residuals, not VC);
NOP_VC captures the would-be verdict before the 7
overwrite; WRITE_STORE/WRITE_STORE_CAP/HEAL_STORE are the
only store writers inside KNOP_RAY_SOLVE_V1 and all are
probe-guarded; the per-frequency in-place store writeback
in FG_J_CMF_NONMONO_V1 is a separate mechanism outside the
refresh window the checksums bracket. Bounded caveat: the
refresh scalar counters FG_NC_CAP/FG_NC_REJ can still count
a probe ray's would-be capped/nc-rejected verdict (+1 max);
per-ray truth is preserved by NOP_VC and VC=7.

Awaiting runtime KN-NOP pass histories and before/after
store checksums for the interpretation gate.

## 2026-11-13 (Phase-5.2 probe run 1: partial data, format fix, resubmit)

Probe job 13129255 ran 7 min, completed KNOP refresh 1 at
it158, then aborted on a format/variable-type mismatch at
fg_j_cmf_nonmono_v1.f:10143 -- three format strings in
the L_NOPROBE-gated KN-NOP report block had descriptor
errors. All three fixed; file recompiles clean; exe
rebuilt via incremental make DEBUG=nodebug cmfgen and
redeployed to cmfgen_p8_install (new md5
fee96b6a2a7c02fc176b0bf8ed9d0285; prior build
2f8fc36c888118dda3a8a4b1bcd80e85 differed only inside
the probe-gated report block). Probe resubmitted as
13134014; baseline resubmit 13130310 still pending and
will pick up the fixed exe by path, so both jobs will
run the same binary.

Partial data from the aborted run (ray header only):
npM=2 npP=30 resM=4.2390E-08 resP=6.2903E-01;
ixitM=1 ixitP=3 nxit=3; verdict=7; ray-dch=0.
Preliminary reading: M converged on tolerance, P bypassed
the fast exit and stalled (ixit=3) at residual ~0.63 --
early evidence for outcome B pending full pass histories.

Baseline job 13129245 (first submission) had earlier
completed refreshes 1-2 reproducing p7 bit-for-bit, then
failed at it161 on a transient Ca2_COL_DATA open (symlink
target mid-rewrite; infra flake). Resubmitted as 13130310.

## 2026-11-14 (Phase-5.2 corrected-exe experiment: outcome B, stall)

Both jobs ran on the fixed exe (md5 fee96b6a...,
tree/install byte-identical; 2 OpenMP threads each).
Baseline 13130310 and probe 13134014 share the iso_M
it157 checkpoint and identical VADAT except the probe
keys. Four refreshes each, mutually consistent
(docs/audits/KNOP_FAILURE_ISOLATION_RESULTS.md 26.9 has
the full record).

Baseline ray 83 every refresh: ixit=0 npas=2 resid=0,
ixitM/P/nxit=0/0/0, verdict=1 jump-veto, ray-dch=1.6561E+02
-- the manufactured RES=0 fast exit, unchanged.

Probe ray 83 every refresh: M solves to tolerance in 2
passes (resM 4e-8..1e-7, IXIT=1); P bypasses the fast
exit and runs 26-30 passes, residual oscillating ~0.57-3.3
in a limit cycle, OMEGA_RAY pinned at the 0.45 floor,
hot-pass extension fires (hot=T from ~p20) and fails to
break the cycle, production stall classifier exits
IXIT=3 at resP~0.696. Would-be verdict NOP_VC=3 (capped).
Store checksums for I_M/I_P_DEPTH_NEXT ray 83 identical
before/after every refresh, delta 0.000E+00 both channels
(cross-refresh drift ~1e-6 relative is the ambient
lagged-store rebuild, not ray-83 writes). VC=7 excluded
from all verdict counters at runtime: histograms account
84 rays + ray 83 = 85, worst=(ixit 3, v 7).

KN_Q_RESID independently flags the same ray/channel:
q argmax ray 83 ch2 at j=2 every refresh,
prod-coincidence=SAME-RAY-DIFF-CELL, exact-defect
9.41-12.30 vs production last-pass residual ~0.696 --
consistent once the differences are accounted for (single
undamped map vs 26-30 damped GS passes at the omega
floor; cycle amplitude vs distance to fixed point;
different argmax frequencies). Channel 1 agrees:
q chmax M ~1e-15, prod M res ~1e-7.

Interpretation gate: OUTCOME B (STALL). The no-CP fast
exit was masking a genuinely non-contractive
expanding-direction iteration for ray 83, not a slowly
convergent one. No commit-policy change justified; no
production-readiness claim; probe remains VADAT-gated,
default off. Census note: the >tol counts are the
significance-gated NBAD_CUR population (cross-checked:
pass-30 ct>tol=87145 equals the refresh 'bad cells' for
the stall ray); total marched cells = NI_83 x NCF(56377),
NI_83 not printed in production output.

## 2026-11-14 (Phase-5.2 final interpretation: oscillatory stall, 70 refreshes)

User accepted the 70-refresh record as complete (jobs
still running to the 24 h walltime; model convergence
~50%, exit will be a timeout not convergence). Final
classification and provenance recorded in
KNOP_FAILURE_ISOLATION_RESULTS.md section 26.10.

P-direction failure mode: class D oscillatory on a
class-B plateau. After collapsing to ~0.6 by pass ~10,
resP oscillates 0.57-3.3 for the remaining passes with
no downward trend; final-7 mean 0.646, range
[0.575,0.801], ~320x above KN_RAY_TOL=2e-3. Across 70
refreshes resP quantises to {0.629,0.575,0.689,0.696,
0.719} -- a stationary limit cycle. Hot-pass extension
fires ~p20 and fails; production exit IXIT=3 (stall).
Not slow convergence: no trend over the last 20 passes.

Localisation: every recorded P argmax has j in {1,2}
(inner boundary); L concentrated 1230-1660 with
excursions to 27683. The L~1437 store-anomaly cell is
inside the bad region but is NOT the dominant residual
site -- argmax and anomaly indices verified different.

Coupling: one-way M->P via IM_NI inner boundary
(fg_j_cmf_nonmono_v1.f:9665, 11185-11195); separate
FLD/FLD_P arrays and stores; probe touches neither.
M converges in 2 passes every refresh; P limit-cycles.

Baseline Q-resid ~80.6 vs probe ~9.4-12.3 on ray 83
ch2: the ~30 damped passes cut the one-map defect ~8x
but did not converge -- consistent with a limit cycle
that improves then stalls.

Established: fast exit masked a real non-contractive
P iteration; bypassing it does not fix convergence.
Unproven: causal order of store latch vs sweep defect;
any production remedy. No commit-policy change
justified. Commits held for user review.

## 2026-11-XX - Phase 5.3 expanding-only P-direction audit (docs only)

Created docs/audits/PHASE_5_3_P_DIRECTION_AUDIT.md: full
source-traced reconstruction of the P sweep (discrete
equation, dependency map, boundary conditions, frequency
march, iteration map, residual/relaxation audit), ranked
suspected mechanisms, and ten proposed tests with acceptance
criteria. No solver changes.

Key findings:
- Discrete equation and ordering verified: mixed
  Gauss-Seidel (fresh upwind radial + fresh frequency donor),
  SPW ring confirmed as a consistent shift register (no
  off-by-one); residual is the undamped defect measured
  pre-relaxation; OMEGA_RAY history consistent with a
  period-2-like limit cycle of the damped map.
- CORRECTION: j=1-2 argmax is the OUTER edge of the ray
  (depth K~1-2, top of atmosphere), not the inner boundary --
  per J_PNT(1)=1 / "R(1) sits on the outermost ray" (line
  4144) and J_PNT(2,83)=2. Phase-5.2 "inner boundary"
  phrasing corrected in the Phase-5.2 report status block.
- IM_NI verified: clean one-way snapshot of converged M
  inner-boundary intensity (line 9665), read-only during P.
- No array-bound, sign, aliasing, or OpenMP defect found in
  inspected paths. Top mechanism candidate: unaccelerated
  frequency-coupled GS map is non-contractive where Q is
  large (implicit S' = SR + Q*I term); secondary candidates:
  lagged C-corner preview, signed-vs-abs Q asymmetry (only
  if CHI_L<0 occurs), L=1 closure assumption.
- Ten tests proposed (T1-T10) pending ChatGPT review; no
  implementation authorised.

## 2026-11-15 - Phase 5.4: significant-cell Q metrics + three-seed design

Extended KN_Q_ACCUM (diagnostic-only, verify-pass gated) with a
significant-cell split: nsig count, sigmax, sig-RMS sum,
all-cell |VNEW-VOLD| max, and floor-cell max, using the
production significance test max(|VOLD|,|VNEW|) >
1.0E-4*VMAX(L) evaluated at the call site (VMAXF in the
ordered sweep, VMAX_L in MARCH). Per-ray/per-channel storage,
serial reduction, KN_QC_READY alloc-failure guard preserved;
unconditioned KN_QC_* output unchanged. Reported as a `q sig
ch=` line per channel per verify pass.

Three-seed P-direction probe designed (not yet implemented):
arms = retained store / smoothed retained / last candidate on
ray 83 via KN_NOCP_PROBE; sibling-median rejected as a seed
(KN_SIB_GEO_V1 is local statistics, not a full ray field);
measurements = production + significant-cell residuals,
OMEGA_RAY, argmax (j,L), signed direction, floor/cap counts,
j=1 vs j=2 split, pass snapshots, fixed-reference d_k metric
k=1..4. Interpretation gate recorded: identical plateaus
support seed-insensitive non-convergence only; no spectral
radius, periodicity, or causality claim. Phase-5.3
corrections (outer-edge argmax, bounded-not-proven-periodic
plateau, chi_hat sign consistent, ~0.1% Paper II grid
difference, seeds != causality) carried into the design.

Tests: unit_tests/python/test_knop_lagged_field.py extended
(new test_qsig_significant_cell_metrics; older call-site
regexes updated for the extended signature);
test_knop_ray.py and test_knop_status_text.py run. Build via
./build.sh. Details in KNOP_FAILURE_ISOLATION_RESULTS.md
section 26.11.

## 2026-11-15 - Phase 5.4b: three-seed probe implementation

KN_SEED_ARM (diagnostic, default -1 = off, requires
KN_NOCP_PROBE for the same ray): injects one of three I_P
seeds on the probe ray after SEED_FLD -- arm A retained store,
arm B same-depth sibling median where the mapping/sample is
valid (KN_SEED_SIB; the earlier rejection covered only
fabricating a full sibling field, not a partial valid fill),
arm C previous refresh's last P iterate (KN_SEED_PC,
cold-start falls back and reports used=3). I_M never
reseeded; store untouched; archive writes xref + x_0 to
KNSEED_P_*.bin per refresh. Telemetry adds fixed-reference
d_k(n)=||W(x_n-x_{n-k})||/||W x_ref|| for k=1..4 (per-cell
weight 1/MAX(|xref|,1E-4*colmax), W=0 on dead columns; -1
before x_{n-k} exists) and a j=1/j=2/j>=3 weighted update
split, recorded per P pass via NOP_PASS. Interpretation
gate and A2 VOLD-only caveat recorded in results section
26.11. Diagnostic-only; no solver, commit or store changes.
## 2026-11-19 - Phase 5.5: pre-launch audit + extended probe diagnostics

Source-level audit of the P-sweep dependency structure recorded
in KNOP_FAILURE_ISOLATION_RESULTS.md 26.12 (verified per call
site, not from prior docs): fresh vs lagged inputs per cell,
the j=NI boundary and IM_NI hand-off, per-pass vs per-refresh
invariants, and one design discrepancy fixed below.

Extensions to KN_SEED_ARM (diagnostic-only, zero store writes):

- Arm B is now leave-one-out (probe ray excluded from its own
  sibling sample) and reports NMAP/NUNM/NRET/NFILL counts, the
  weighted seed distance DAB, max replacement RMAX and the
  significant-changed fraction SCHG.
- Arm C carries provenance: source refresh PCREF, pass count
  PCNP, exit class PCIX, residual PCRS; repeated C refreshes
  are documented as chained, not independent, seeds.
- Arm 3 added: A/A reproducibility control (identical seed to
  arm 0). Cold-start fallback re-coded to used=4.
- New per-P-pass telemetry: C1..C4 lag correlations on the
  weighted update vectors (-2 sentinel for undefined lags --
  the period-2 gate now needs C2 up, C1 down and consistent
  even/odd d2, not d2 alone), significant-cell sign-reversal
  fraction, even/odd subsequence d2 drift, W=0 dead-column
  coverage, and ambient-input fingerprints (XOR/rotate folds
  of IM_NI, the PK pack, retained store, boundary inputs and
  the coupling map -- identical hashes prove input equality
  across arms and passes).
- Shadow cell evaluation: KN_SH_CELL re-evaluates each P-cell
  update on the live state and on the pass-start snapshot
  (KN_SH_SNAP) with independently assembled sources/secants
  and replicated KN_ORD_DS endpoint/interior branches.
  Live-vs-production measures assembly consistency (ring,
  preview lag, endpoint recurrence); snap-vs-live measures
  the ordered-vs-Jacobi ordering effect; both split
  j=1/j=2/j>=3 with argmax and RMS. The literal 2x2
  factorial is documented as not constructible and replaced
  by this pair.
- KN_FPH: multiply-free int64 bit-fold fingerprint helper.

Deferred: phase-8 directional Jv probes (need a full shadow
pass, not per-cell); period-2/seed-sensitivity verdicts await
the run. KN_NOP_MAXP already scales with KN_RAY_MAXPASS, so
MAXPASS>=80 gives the extended history; arm-C chaining is a
field-seed-with-history-reset arm, not uninterrupted
continuation (corrected in the 26.13 pass).

Tests: test_knop_lagged_field.py updated for the new arms and
records (LOO check, used=4, C_k/sign/W0/EOD/FP/shadow checks,
MARCH slice boundary narrowed to the routine itself). Build
via ./build.sh.

## 2026-11-19 - Phase-5.5 correction pass: shadow/frequency/endpoint audit fixes

Source-level audit and correction of the phase-5.5 diagnostics
(task: ensure the shadow measurements actually separate spatial
ordering, frequency ordering, endpoint reconstruction and their
interactions). Diagnostic-only; no solver arithmetic, relaxation,
commit policy, convergence or boundary changes.

- KN_SH_EVAL split: KN_SH_EVAL_H(FSL,FSF,J,L) is a two-field
  evaluator -- spatial inputs live (FSL(J+1,L) upwind, actual
  boundary row), every source rebuilt by KN_ORD_SPV on the
  frozen snapshot FSF. Inside SPV the only field reads are
  FLD(R,L-1) (expanding) and the FLD(JPR1/2,L+NFM_L) WINX donor
  (compressing), so FSF freezes exactly the frequency coupling.
  KN_SH_EVAL(FS)=H(FS,FS) keeps the one-field form.
- Three metric groups in KN_SH_R(3,12): shC=|VSL-VNEW|
  ENDPOINT_ASSEMBLY_CONSISTENCY (ring/preview lag, not a
  correctness proof), shO=|VSS-VNEW| SHADOW_FULL_ORDER_VS_
  FROZEN (mixed ordering, no longer called the frequency
  delta), shF=|VSL-VSH| DELTA_FREQ (isolated frequency
  ordering). Per group: abs max, j=1/2/3+ split, (j,l) argmax,
  abs RMS, count, DCELL-normalised max/RMS, significant-cell
  normalised RMS and count -- 36 slots in KN_NOP_SH.
- Normalisation passed in from the march call site:
  DNRM=MAX(|VOLD|,1E-4*VMAXF(L)), significance
  MAX(|VOLD|,|VNEW|)>1E-4*VMAXF(L) -- same test as production
  DCELL. d_k weight unchanged.
- Independent endpoint verification (offline):
  unit_tests/f90/drv_knop_endpoint.f, standalone driver, no
  production objects. Manufactured A-E S(tau) cases on a
  geometric tau grid, 4 refinement levels; production j=1
  secant-extrapolation+limiter formula vs independent
  Lagrange-basis derivative. test_knop_endpoint.py 6/6: A/B/C
  exact, D second-order (measured 2.00), E extremum bounded
  and shrinking -- limiter region documented.
- Arm C relabelled CHAINED_FIELD_SEED_WITH_HISTORY_RESET in
  docs: only the final P field crosses the refresh boundary;
  OMEGA_RAY, P2/AA history, rings and ambient inputs are all
  rebuilt. Not uninterrupted continuation.
- New KN_CONT_NP diagnostic (VADAT, default 0): single-refresh
  continuation on the probe P solve -- stall (IXIT=3/6) and
  cap (IXIT=4) exits gated on L_CONT so one solve runs
  KN_CONT_NP uninterrupted passes with all solve-local
  history persisting. Converged exits IXIT=1/2 unaffected.
  KN_NOP_MAXP sized to cover it. Same checkpoint/field/
  coefficients/IM_NI/ordering/relaxation; store writes stay
  suppressed.
- Fingerprint audit: fp6 added (JPR1/JPR2 rows, WINX weights,
  DRF_L donor grid, IKC indices) so all six fingerprints
  cover every static/coefficient/boundary/store/donor-map
  input. Coverage and the prove-equality-not-identity
  caveat recorded in 26.13; element-wise diffs are offline
  on the archived KNSEED xref payloads.

Verification: fg_j_cmf_nonmono_v1.f, control_variable_mod.f
and rd_control_variables.f compile with zero errors under
production flags; test_knop_lagged_field.py all checks pass
(pins updated for the 36-slot shadow, hybrid evaluator,
continuation gates); test_knop_endpoint.py 6/6. KN_SH_* state
is only written when the single probe ray is armed, so no new
OMP shared-state path exists. Three-seed launch still gated
on a debug-build pass.

## 2026-11-19 - Phase-5.5 final correction: shadow purity + continuation minimum

Narrow follow-up to the 26.13 pass. Two defects found by source
audit of the diagnostics, one test strengthening.

- KN_ORD_SPV contaminated KN_DBG_NDON: the shadow's source
  calls ran the expanding-branch donor counter. Fixed with an
  OPTIONAL L_CNT arg (default T, production call sites
  unchanged); KN_SH_EVAL_H passes F. SPV's other writes (T1,
  INEXT_V) are OMP-private host scratch, same as production.
- KN_CONT_NP was best-effort, not a minimum: the clean
  (IXIT=1) and bulk (IXIT=2) exits still fired early. Added
  L_CONT_READY=.NOT.L_CONT .OR. NPO>=KN_CONT_NP gating both
  exits in both sweeps. Safety exits (non-finite, blow-up,
  divergence, alloc) deliberately ungated and ordered before
  the convergence tests.
- drv_knop_endpoint prints the four-point reference error;
  test_knop_endpoint asserts prod+ref order 2.00 on case D,
  monotone decrease on case E, DUPD documented as
  unit-representative (A4REP=1).

Tests: both suites pass. Production and debug compiles clean.
### 2026-11-19 Phase-5.5 follow-up: KN_ORD_SPV ABI-safe interface

- Replaced the OPTIONAL L_CNT design with a module-scope worker
  (KN_ORD_SPV_IMPL, required LOGICAL L_CNT) plus two
  explicit-interface entry points: KN_ORD_SPV (production, .TRUE.,
  original 4-arg signature so all three production call sites are
  byte-identical) and KN_ORD_SPV_SHADOW (.FALSE.). No OPTIONAL
  argument remains; every caller has an explicit interface.
- Donor-counter guard restructured to nested IFs: SIZE is never
  evaluated on an unallocated array (Fortran does not short-circuit
  .AND.); first dimension checked too. Worker scratch T1L/INEXT_V
  made procedure-local.
- New runtime test drv_knop_spv.f90 + test_knop_spv.py: 10-branch
  matrix, bitwise SPV equality, counter delta assertions. 21/21
  pass. Caught a driver-side GAM column-index bug on first run.

Tests: spv 21/21, endpoint 6/6, lagged-field all pass. Production
and debug compiles clean (only pre-existing #6075 warnings);
debug exe relinked.
### 2026-11-19 Phase-5.5 test hardening: SPV entry points

- drv_knop_spv.f90 hardened: shape+SUM operand checksums before
  and after the branch matrix, elementwise KN_DBG_NDON diff
  (single expected +1 at (2,3)), JPR2-only compressing case
  added, unallocated-counter case run last.
- test_knop_spv.py: independent expected values for every branch
  (expanding, compressing donor subsets, boundary, FG_FREQ_MATCH
  NNF2), wrapper source pins, four-tier coverage report.
  72/72 pass; caught a format-descriptor bug on first run.
- Production source unchanged since c145ba16; builds from that
  revision remain valid. Suites: endpoint 6/6, lagged-field pass.
### 2026-11-19 Phase-5.5: elementwise SPV operand integrity

- drv_knop_spv.f90: SNAP_INP/NWRT_INP snapshot every worker input
  (incl. GAM and KN_DLN_N) before EACH invocation and compare
  elementwise after it - NWS/NWP per case replace the checksum
  as the primary integrity evidence. GAM is compared in its
  branch-configured state; no reset ahead of the comparison.
- KN_DBG_NDON remains the single permitted mutable input:
  elementwise diff shows exactly one +1 at (2,3).
- test_knop_spv.py: NWS/NWP assertions per case; GAM dropped
  from the checksum list (covered per-invocation). 93/93 pass.
- Mutation check: a test-only SR_A(1,1) overwrite failed the
  harness on both the per-invocation count and the checksum;
  reverted.
### 2026-11-19 Phase-5.5: SPV test-doc correction

- Section 26.15 updated to the current test revision: 93/93 for
  test_knop_spv (was stale 72/72 and 21/21), NWS=NWP=0 recorded
  as the elementwise per-invocation result, matrix checksums
  demoted to secondary evidence, and the operand scope stated
  explicitly (eleven array inputs; scalar controls and other
  module state are outside the compare).
- Documentation only: no production source, driver, or test
  changes. Suites rerun: spv 93/93, endpoint 6/6, lagged-field
  pass.
### 2026-11-19 Phase-5.4: three-seed probe experiment launched

- docs/audits/KNOP_THREE_SEED_EXPERIMENT.md opened (status RUNNING).
- Four arms submitted from the p8_probe recipe on the identical iso_M
  it157 checkpoint (FGINEXT_GS 893143f3): arm 0 retained store
  (13334092), arm 1 sibling-median (13334165), arm 2 chained candidate
  (13334174), arm 3 A/A control (13334185). Pinned exe md5 2e2c1522f5ec.
- Resolved-config diffs contain only KN_SEED_ARM and the description.
  All checkpoint checksums verified identical across arms.
- Caveat recorded in the doc: the exe was built on a dirty tree
  carrying uncommitted DO_J_RES_DIAG SIGMA_TRUE allocation guards
  (obs diagnostic path only); identical binary across arms.
### 2026-11-19 Three-seed doc: scientific scope clarified

- KNOP_THREE_SEED_EXPERIMENT.md rewritten to state what the design
  actually measures: the initial P-direction field of one probe ray,
  whose I_NEXT store commits (normal, capped, heal) and seed-commit
  marker are all suppressed via KN_NOCP_PROBE_RAY -> L_NOPROBE gates.
  The experiment isolates probe-P-solve seed sensitivity; it does not
  test whole-model initialisation sensitivity and cannot license a
  global KNOP robustness classification.
- A/A arm documented as a repeatability control for the same seed -
  differences measure run nondeterminism, not physics.
- Propagation channel caveat recorded: FG_RF_DCHG (feeding RF_DCHG /
  GS_MAX_ALL) and the veto counters are intentionally NOT gated on
  L_NOPROBE, so the probe's measured delta still enters the maturity
  diagnostic.
- No solver changes; running jobs untouched.
### 2026-11-19 KN-SEED telemetry format fix; experiment resubmitted

- Defect: WRITE(LUER) at fg_j_cmf_nonmono_v1.f:8603 crashed all four
  first-submission arms (13334092/13334165/13334174/13334185 FAILED
  ~6 min; OBS cancelled) with forrtl severe(61) - PCNP integer hit an
  A descriptor and ' schg='/SCHG had no descriptors.
- Corrected format to '(A,2I8,A,I8,A,2I4,A,3(1X,ES11.3),A,1X,F7.4)';
  verified in an isolated ifort runtime test (all 14 items in order).
  Diagnostic write only - no solver arithmetic.
- Salvaged r0001 KNSEED records prove the seed machinery worked before
  the crash: arm B filled 169128 probe cells from sibling medians,
  arm C took its documented first-refresh fallback, KN-NOP checksums
  showed zero store delta on every arm.
- Rebuilt exe md5 3f37f22bd133468fb2854758d19abf12 at commit e1df4324
  (+3 uncommitted obs JRESC-guard files, checksummed in the experiment
  doc). Resubmitted: a=13339955/56 b=13339970/71 c=13339980/81
  aa=13339988/89.
### 2026-11-19 Four-arm experiment live: first-refresh validation passed

- All four resubmitted arms printed KN-NOP store (delta M/P=0) and all
  three KN-SEED lines at refresh 1, wrote valid r0001 binary records,
  and continued past the prior crash point.
- First telemetry: arm B sibling-median seed is a large perturbation
  (dab=8.26E4, nfill=169128, schg=1.0, pcrs=2.280 vs 0.629 retained).
  Arm C used its documented fallback (used=4) on refresh 1.
### 2026-11-25 Convergence-strategy defects: jump-guard scale, cap-exit gate, omega sign, bulk veto

- FIX (confirmed defect): the W16 best-pass guard and
  MOM_RF_COMMIT_GATE both keyed the 50x jump test on
  MAX(|store|)/50 reduced over ALL frequency columns, so a bright
  column licensed unlimited growth in dim ones. Manufactured
  200-column 12-decade spectrum: dim-column blow-ups of 1e2..1e8x
  flagged 0 cells under the global rule vs 3000 under a
  per-column scale. Both callers now share MOM_JUMP_CENSUS:
  per-column store peak /50 floored at 1E-300, floor columns
  (peak <= 1E-28) referenced to the nearest committed column's
  peak, exempt only on a true cold start - the moment-grid
  analogue of FG_JUMP_MAX's sibling reference.
- FIX (confirmed gap): FCONV_CAP_CNT counted f-iteration cap
  exits but was reset each iteration unread, so CONV_EXIT_MET
  could report convergence with an unconverged electron-
  scattering source in the rates. The census is saved to
  FCONV_CAP_IT_CNT/T1 before the reset and added as a tenth
  conjunct in both CMFGEN_SUB exit blocks and the ITER_SUM
  replica (CONV_EXIT_EVAL); held exits name the reason via
  CONV_EXIT_WHY and a "Converged exit deferred" line. Deadlock
  note: a persistently capping run now holds until the iteration
  budget exhausts - identical to the stock outcome (unconverged
  exit), no new threshold or fallback.
- INVESTIGATION (confirmed, prototype off by default): the
  adaptive JNEXT_RELAX omega update is sign-blind -
  rho=|r_k|/|r_{k-1}| cannot separate oscillation (lambda<0,
  wants omega<1) from slow monotone contraction (lambda>0, wants
  omega up to 1/(1-lambda)). Scalar-map model: lambda=+0.9 gives
  asymptotic factor 0.949 vs 0.9 undamped (400-cap vs 259 iters);
  lambda=-0.9 gives 28 vs 277. Signed estimate
  lambda_hat=<d_k,d_prev>/<d_prev,d_prev> on same-direction
  update vectors implemented behind MOM_OMEGA_SGN (module flag,
  default F, no VADAT key; [MOM_OMEGA_SGN] proposed in the PR).
  Inner AA runs every second pass, so the measured trajectory is
  the AA-mixed one, not the bare map. FG_ADAPT_OMEGA_V2 shares
  the defect class but uses different machinery; port deferred.
- INVESTIGATION (confirmed, rule unchanged): the commit gate's
  bulk census prices movement vs the retained store, not
  residual reduction, so it vetoes exactly the steps outer AA
  exists to take. Manufactured rho=0.95 map: a 3-term Aitken
  step at residual ~1e-13 was rejected 36 times (gate: N5F/N50F
  counts exceed the pre-AA counts); 3 iters ungated vs 111
  gated. No "commit gate rejected" lines exist in repo test or
  audit logs. Proposal recorded in the PR: residual-based
  acceptance r(F)=|G(F)-F| at one extra map eval per gate call.
- Tests: drv_mom_gate gained dimjmp/dimok/flrseed/flrjmp/
  coldstr/aalegit and sgnpos/sgnosc/sgnfew cases;
  test_mom_gate.py asserts the new verdicts and warn text;
  drv_conv_exit.f90 extended to the 1024-combination truth table
  plus case G_cap; test_conv_exit.py pins the tenth gate, the
  saved census, and the suppressed-warning exclusion.
