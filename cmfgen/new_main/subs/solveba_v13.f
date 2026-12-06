	SUBROUTINE SOLVEBA_V13(STEQ,POPS,POP_ATOM,DIAG_INDX,NT,NION,NUM_BNDS,ND,
	1              MAXCH,MAXCH_APP,METH_SOL,SUCCESS,SCALE_OPT,
	1              LAM_SCALE_OPT,CHANGE_LIM,MAX_dT_COR,T_MIN,
	1              BA_COMPUTED,WR_BA_INV,WR_PRT_INV,LAMBDA_IT,
	1              MAIN_COUNTER,SET_POPS_D2_EQ_D1)
	USE SET_KIND_MODULE
	USE, INTRINSIC :: IEEE_ARITHMETIC
	USE CONTROL_VARIABLE_MOD, ONLY: LTE_MODEL,
	1     DO_BA_RES_ACC,BA_RES_GROW,BA_RES_HARD,BA_TRUST,
	2     BA_TRUST_CUR,BA_SE_RES,BA_SE_RES_ACT,RES_LOC_ACT,RES_LOC,
	3     BAACC_PENDING,BA_STEP_REJECTED,BAACC_RES_PREV,
	4     BAACC_RES_MIN,BA_NREJ,BA_NREJ_CONSEC,POPS_BA_SAVE,
	5     DO_NONMONO_SOB,DO_NONMONO_KNOP,BA_SE_RES2,
	6     BAACC_RES2_PREV,BAACC_RES2_MIN,BA_NREJ_LIM,
	7     CONV_DIAG_LVL,BA_SNAPSHOT_MISSING,BA_RES_SAT,
	8     BAACC_COL_PREV,BAACC_COL_MIN,BA_RBK_MASK,
	9     BA_PART_THIS,BA_REJ_FRAC,BA_NREJ_SOFT,BA_SOFT_THIS,
	1     BAACC_RDLAM_PROBE_ARM,BAACC_RDLAM_PROBE,
	1     USE_ELEC_HEAT_BAL,GS_POPS_HELD,DO_BA_QUAR,BA_QUAR_MAX,BA_QUAR_MASK,
	1     BA_QUAR_COUNT,BA_DEM_PFLOOR,
	2     BA_JUDGED,BA_JUDGE_RATIO,BA_MAXCH_FAIL,BA_COL_RES,
	3     BA_DEM_EXM,BA_TRACE_PHASE,BA_TR_ABS,POPS_GS_SAVE,
	4     BA_HOLD_RESTORE_REVIVAL,BA_EX_RELFRAC,BA_EX_MAXCH,
	5     BA_DEM_EXR,BA_LQ_HIT,BA_LQ_DEM,BA_LQ_PAT,
	6     BA_ARG_J,BA_ARG_I,BA_ARG_PCT,
	7     POP_RUNAWAY_DEM,POP_RUNAWAY_TOPN,POP_TRACE_MAXFAC,
	8     POP_MASK_FLOOR,POP_MASK_PROBE,BA_MASK_N,BA_MASK_MAX,
	9     BA_MASK_J,BA_MASK_I,BA_MASK_STREAK,USE_LAM_ES,
	1     BA_RBK_STREAK,BA_RBK_MAX_STREAK
	USE MOD_CMFGEN, ONLY: NUM_SPECIES,SPECIES_BEG_ID,
	1     SPECIES_END_ID,EQ_SPECIES,ATM,MOD_FIXED_NE,
	2     MOD_FIXED_T
	USE STEQ_DATA_MOD, ONLY: SE,STEQ_ED,STEQ_T,STEQ_T_EHB
	USE ITER_LOG_FMT_MOD, ONLY: ILF_SECTION,ILF_ES_TRIM,
	1   ILF_KVB,ILF_VI,ILF_VR,ILF_VL,ILF_VS
	IMPLICIT NONE
!
! Altered 20-Oct-2026 : BA13-TRACE also emits at CONV_DIAG_LVL=1
!                          under DO_NONMONO_KNOP, decimated to every
!                          10th great iteration (edited).
! Altered 16-Oct-2026 : Largest exempted (floor-hidden) demand is
!                          exported as BA_DEM_EXM and named in OUTGEN;
!                          the MAXCH metric itself is unchanged
!                          (edited).
! Altered 15-Oct-2026 : SE residual measured on every call (not only
!                          under DO_BA_RES_ACC); BA_COL_RES exported
!                          for the ITER_SUM depth profile (edited).
! Altered 15-Oct-2026 : BA_MAXCH_FAIL same-call rejection of a committed
!                          catastrophic full step (edited).
! Altered 07-Oct-2026 : Per-equation quarantine (DO_BA_QUAR) under the masked residual
!                          acceptance (edited).
! Altered 07-Oct-2026 : Held-call and residual-progress accounting for BA_NREJ_CONSEC (edited).
! Altered 05-Oct-2026 : Subheader for the per-iteration population-update report (edited).
! Altered 03-Oct-2026 : Per-depth masked acceptance (BA_REJ_FRAC) and honest accounting of armed
!                          steps on LAMBDA follow-ups (edited).
! Altered 01-Oct-2026 : Residual acceptance metric reads assembled SE residual, not the STEQ dummy (edited).
! Altered 01-Oct-2026 : Saturated-residual exemption for the acceptance test (edited).
! Altered 29-Sep-2026 : Hard stop at BA_NREJ_LIM consecutive rejections (edited).
! Altered 08-Dec-2013 : No longer scale the temperature when D2 EQ D1 -- Not T(2)=T(1)
! Altered 17-Feb-2016 : Added LTE_MODEL option.
! Created 14-Feb-2014 : Changed to V13 -- added MAX_dT_COR to call.
! Created 26-Mar-2013 : Changed to V11 and added POP_ATOM to call.
! Altered 12-MAr-2013 : We can now set the populations at depth 2 equal to those at depth 1 for
!                          a FULL iteration (i.e., non=LAMBDA). This is designed to overcome a convergence
!                          issue with SN models. This should only be done when depth 2 is very close to
!                          depth 1.
! Altered 08-Nov-2011 : Updated maximum correction output with info on whether BA was computed.
! Altered 15-Nov-2010 : FIDDLE_POP_CORRECTIONS added to assist convergence. This allows
!                         -ver relaxation to be used at some depths.
! Altered 13-Oct-2026 : BA_DEM_PFLOOR / BA_DEM_RELFRAC now also gate the
!                          MAX_INC_VEC / MAX_DEC_VEC accumulation, so the
!                          DO_LEVEL_CHK NV-th-largest MAXCH respects the
!                          dead-level floors (previously bypassed them).
! Altered 17-Oct-2026 : BA_DEM_RELFRAC removed entirely -- relative
!                          exemption hid a converged-exit on an
!                          unconverged model (SOB ).
! Altered 23-Apr-2010 : DO_LEVEL_CHECK, MAX_INC_VEC, & MAX_DEC_VEC variables installed.
!                         Return 10th maximum value, rather than biggest correction.
!                         Done to help with a few non-converging levels.
! Altered 23-Nov-2007 : Changed to V9
!                       LAM_SCALE_OPT inserted in call.
! Altered 23-May-2006 : Extra column output to CORRECTION_SUM.
! Altered 19-May-2005 : T_MIN inserted into call.
! Altered 11-Feb-2004 : Bug fixed with calculation of SCALE in 'GLOBAL' scale option.
! Altered 30-Mar-2003 : Output to CORRECTION_SUM file included.
! Altered 28-Jan-2002 : Changed to V& as BA_COMPUTED and WR_BA_INV now passed in the CALL.
!                       CMF_BLKBAND_V3 now used.
!
	INTEGER NT
	INTEGER NION
	INTEGER NUM_BNDS
	INTEGER ND
	INTEGER DIAG_INDX
	INTEGER MAIN_COUNTER
!
	REAL(KIND=LDP) STEQ(NT,ND)
	REAL(KIND=LDP) POPS(NT,ND)
	REAL(KIND=LDP) POP_ATOM(ND)
	REAL(KIND=LDP) MAXCH
	REAL(KIND=LDP) MAXCH_APP
	REAL(KIND=LDP) CHANGE_LIM
	REAL(KIND=LDP) MAX_dT_COR
	REAL(KIND=LDP) T_MIN
	CHARACTER*(*) METH_SOL
	CHARACTER*(*) SCALE_OPT
	CHARACTER*(*) LAM_SCALE_OPT
	LOGICAL SUCCESS
	LOGICAL BA_COMPUTED
	LOGICAL WR_BA_INV
	LOGICAL WR_PRT_INV
	LOGICAL LAMBDA_IT
	LOGICAL SET_POPS_D2_EQ_D1
!
	INTEGER ERROR_LU,LUER
	EXTERNAL ERROR_LU
	LOGICAL FG_RB_OK
	EXTERNAL RESTORE_FG_INEXT_LATEST
	LOGICAL MOM_RB_OK
	EXTERNAL RESTORE_MOM_JNEXT_LATEST
!
	INTEGER, PARAMETER :: IZERO=0
	INTEGER, PARAMETER :: IONE=1
	INTEGER, PARAMETER :: ITWO=2
!
!
! Local variables.
!
	INTEGER, PARAMETER :: NV=10
	REAL(KIND=LDP) MAX_INC_VEC(NV)
	REAL(KIND=LDP) MAX_DEC_VEC(NV)
!
	REAL(KIND=LDP) SCALE,MINSCALE,T1,T2,T3
	REAL(KIND=LDP) INCREASE,DECREASE
	REAL(KIND=LDP) STEQ_MASKED_MAX
	REAL(KIND=LDP) STEQ_EXM
	INTEGER IEXM,JEXM
	INTEGER ITRC,JTRC
	REAL(KIND=LDP) EX_DEC,EX_INC,EXR_VAL,T2EX
	INTEGER IEXR,JEXR
	REAL(KIND=LDP) BIG_LIM,LIT_LIM
! Allocatable, not automatic: NT*ND is too large to trust to the stack
! on nodes with a limited stack size.
	REAL(KIND=LDP), ALLOCATABLE :: POPS_OLD(:,:)
!
! Item-1 fix (08-Nov-2026): STEQ_RAW snapshots the demanded
! corrections after the band solve but BEFORE the trust/mask block
! zeroes over-trust columns, so the RUNAWAY census can still name the
! channels that were thrown away. Allocated only when the census is
! armed; a local allocatable auto-frees on RETURN.
!
	REAL(KIND=LDP), ALLOCATABLE :: STEQ_RAW(:,:)
	INTEGER I,J,K,IINC,IDEC,IOS,LU_SUM
	INTEGER JINC,JDEC
	INTEGER NFIN,IFIN,JFIN
	REAL(KIND=LDP) VFIN
	INTEGER RES2_COL
	INTEGER ISPEC,ID,JJ,JKACT
	REAL(KIND=LDP) COL_RES(ND)
	REAL(KIND=LDP) COL_RES_S(ND)
	INTEGER NFAIL,NPROBE
	LOGICAL LPROBE
	INTEGER JK,NQUAR_NEW
	LOGICAL LCOL_OK,LMASK_OK,LQUAR_OK,L_PROG,L_ANY_MASK,
	1    LADV_OK,LFLOORED
	REAL(KIND=LDP) STEQ_QMAX
	LOGICAL REJ_BULK,REJ_MAX,REJ_STATE,REJ_PART,WLD_REJ
	LOGICAL, SAVE :: BAACC_R2GATE_PRINTED=.FALSE.
	INTEGER, SAVE :: PV_JI=0,PV_II=0,PV_JD=0,PV_ID=0
	LOGICAL OSC_FL
	INTEGER COUNT(7)
!
! Item-1 [POP_RUNAWAY_DEM]/[POP_RUNAWAY_TOPN] census locals. RW_J/RW_I
! hold the picked (equation,depth) channels for dedup; JX/IX are the
! running argmax, NK the dedup loop, IDW/LEW the EQ_LOC decode,
! ILO/IHI the ion-stage row range, FLG/CGF the floor/conservation
! flags, L_DUP the dedup test.
!
	INTEGER JX,IX,NK,IDW,LEW,ILO,IHI,FLG,CGF
	INTEGER RW_NSUP,RW_NDONE
	REAL(KIND=LDP) RW_MAX,RW_T1,RW_NOLD,RW_IONF,RW_APP,RW_DEN
	INTEGER, ALLOCATABLE :: RW_J(:),RW_I(:)
	LOGICAL L_DUP
	LOGICAL LOC_WR_BA_INV
	LOGICAL DO_LEVEL_CHK
!
	LUER=ERROR_LU()
!
! Per-equation quarantine ([DO_BA_QUAR], default F): the mask is
! allocated (NT,ND) here on first use and persists across calls --
! a parked equation stays parked for the rest of the run.
! LQUAR_OK is the per-call guard -- the mask must exist and match
! the current NT/ND. Set unconditionally so the BA13-TRACE report
! below can read it even when DO_BA_RES_ACC is off.
!
	LQUAR_OK=.FALSE.
	IF(DO_BA_RES_ACC .AND. DO_BA_QUAR)THEN
	  IF(.NOT. ALLOCATED(BA_LQ_HIT))THEN
	    ALLOCATE(BA_LQ_HIT(NT,ND),STAT=IOS)
	    IF(IOS .EQ. 0)BA_LQ_HIT(1:NT,1:ND)=0
	  ELSE IF(SIZE(BA_LQ_HIT,1) .NE. NT .OR.
	1     SIZE(BA_LQ_HIT,2) .NE. ND)THEN
	    DEALLOCATE(BA_LQ_HIT)
	    ALLOCATE(BA_LQ_HIT(NT,ND),STAT=IOS)
	    IF(IOS .EQ. 0)BA_LQ_HIT(1:NT,1:ND)=0
	  END IF
	  IF(.NOT. ALLOCATED(BA_QUAR_MASK))THEN
	    ALLOCATE(BA_QUAR_MASK(NT,ND),STAT=IOS)
	    IF(IOS .EQ. 0)BA_QUAR_MASK(1:NT,1:ND)=.FALSE.
	  ELSE IF(SIZE(BA_QUAR_MASK,1) .NE. NT .OR.
	1     SIZE(BA_QUAR_MASK,2) .NE. ND)THEN
	    DEALLOCATE(BA_QUAR_MASK)
	    ALLOCATE(BA_QUAR_MASK(NT,ND),STAT=IOS)
	    IF(IOS .EQ. 0)BA_QUAR_MASK(1:NT,1:ND)=.FALSE.
	  ELSE
!
! No alloc ran: a stale IOS from an earlier call must not decide
! whether the mask is usable -- same hazard as POPS_BA_SAVE below.
!
	    IOS=0
	  END IF
	  LQUAR_OK=(IOS .EQ. 0)
	END IF
	NQUAR_NEW=0
	STEQ_QMAX=0.0_LDP
!
! edited 09-Nov-2026: [POP_MASK_FLOOR] recovery-probe streak.
! BA_MASK_STREAK(J,I) counts consecutive calls a floor-pinned level
! row was masked; every POP_MASK_PROBE-th masked call the row is
! left unmasked once so a temporarily underpopulated level can
! recover. Sized like BA_LQ_HIT, allocated whenever the floor mask
! is armed regardless of DO_BA_RES_ACC/DO_BA_QUAR. A size change
! reallocates and re-zeros, matching the BA_LQ_HIT pattern.
!
	IF(POP_MASK_FLOOR .GT. 0.0_LDP)THEN
	  IF(.NOT. ALLOCATED(BA_MASK_STREAK))THEN
	    ALLOCATE(BA_MASK_STREAK(NT,ND),STAT=IOS)
	    IF(IOS .EQ. 0)BA_MASK_STREAK(1:NT,1:ND)=0
	  ELSE IF(SIZE(BA_MASK_STREAK,1) .NE. NT .OR.
	1     SIZE(BA_MASK_STREAK,2) .NE. ND)THEN
	    DEALLOCATE(BA_MASK_STREAK)
	    ALLOCATE(BA_MASK_STREAK(NT,ND),STAT=IOS)
	    IF(IOS .EQ. 0)BA_MASK_STREAK(1:NT,1:ND)=0
	  ELSE
	    IOS=0
	  END IF
	END IF
!
! Residual-accepted BA update (VADAT DO_BA_RES_ACC, default F).
! STEQ enters as the statistical-equilibrium residual; its max
! modulus is the acceptance metric. If the previous BA step left
! the residual grown by more than BA_RES_GROW, that step was based
! on a stale or invalid Jacobian: restore the pre-step POPS
! snapshot, discard this iteration's correction entirely, and flag
! the rejection so SOLVE_FOR_POPS forces a fresh matrix next
! iteration. A hard bound BA_RES_HARD*BAACC_RES_MIN (smallest
! residual seen so far) closes the slow-growth loophole in which a
! run of accepted sub-GROW steps diverges geometrically.
! Rejection halves the trust radius BA_TRUST_CUR; acceptance
! recovers it toward BA_TRUST. Ordinary LAMBDA follow-ups are not
! rolled back, to avoid repeating the same BA/LAMBDA cycle. A rejected
! BA_PROBE_LAM trial is the exception: its follow-up restores the saved
! populations and radiation state, then skips the stale Lambda solve.
!
! edited 03-Oct-2026: per-depth masked acceptance
! ([BA_REJ_FRAC], default 0.25; <=0 restores the legacy all-or-
! nothing test). The observed failures are local: a few stiff
! cells at compression depths drive the residual rebound while
! the rest of the step contracts (H2:lev1@d70, CV:1s_2p_1Po
! @d13), and damping cannot help -- SOB v2 capped the applied
! step at +50% and the residual still rebounded 120x; the rebound
! is set by the direction, not the step size. A step that fails
! at a minority of columns is now partially committed: failing
! columns are restored from POPS_BA_SAVE and their fresh STEQ is
! zeroed below, passing columns keep their update, the call is not
! wasted, and SOLVE_FOR_POPS is not forced into the LAMBDA demote
! that recreates the FULL<->LAMBDA alternation. The RES2 rank
! channel stays the bulk veto and rolls the whole state back.
!
! A LAMBDA follow-up still cannot roll the armed step back (the
!  cycle note below stands), but it now MEASURES it: a degraded
! residual halves the trust radius and increments BA_NREJ_SOFT
! instead of silently clearing the flag as an acceptance.
!
! edited 01-Oct-2026: when the armed step's pre-step
! residual is already at/above BA_RES_SAT (default 1E30), the max
! channel is measuring a degenerate equation, not step quality --
! a bounded correction cannot move it, and any overflow above the
! floor trips the growth test spuriously, burning BA_NREJ_LIM on
! meaningless rejections (SOB run: res pinned at 1.5E262 from it 1,
! killed at 20 consec while res2 stayed ~90). In that regime only
! the RES2 rank channel judges the step; BA_RES_SAT <= 0 restores
! the legacy all-channel test.
!
! edited 15-Oct-2026: the residual MEASUREMENT below runs
! on every call, not only under DO_BA_RES_ACC. The ITER_SUM 'se
! residual' channel reads BA_SE_RES/BA_SE_RES2; with resacc off it
! printed 0.000E+00 on every iteration (its 170+),
! leaving the run blind while the JFNK residual was ~1E12. The
! scan is O(species*ND*N_SE) -- cheap next to the BA build. Only
! the acceptance bookkeeping and adjudication stay gated; the
! BAACC_*_MIN/BA_RBK_MASK/RES_LOC housekeeping here is write-only
! when resacc is off and changes no solver behaviour.
!
!
! edited 01-Oct-2026: STEQ is output-only scratch at this
! point -- the caller (SOLVE_FOR_POPS) passes uninitialized automatic
! storage (local SOL array) and the residual is only assembled into
! it inside CMF_BLKBAND_V3 below (GENERATE_FULL_MATRIX_V3 copies
! SE%STEQ, STEQ_ED and STEQ_T into each depth column). The previous
! version measured MAXVAL(ABS(STEQ)) here, i.e. stack garbage: on
!  res pinned bit-identically at 1.5465E262
! for ~80 iterations and res2 jumped only on fresh-matrix calls, so
! the acceptance test tracked the stack layout, not the solve.
! Measure the same residual content where it lives at entry:
! per-ion SE%STEQ rows (row N_SE is the species conservation
! residual summed into STEQ_NC at EQ_SPECIES; the ionization
! residual at EQXzV folds in STEQ_ADV), plus STEQ_ED and
! STEQ_T/STEQ_T_EHB.
!
! Two deliberate differences from the assembled STEQ_VEC: rows
! FIXPOP_IN_BA_V3 would zero for held populations stay in the
! metric so LAMBDA and full calls are compared on the same
! physical quantities, and STEQ_ED/STEQ_T are skipped while NE/T
! are held fixed -- a residual the step was not asked to solve
! must not drive the acceptance test.
!
! The rollback mask is per-call state: reset before the pending
! test so a mask left over from an earlier masked rollback can
! never zero a column of an unrelated solve.
!
	  IF(ALLOCATED(BA_RBK_MASK))THEN
	    IF(SIZE(BA_RBK_MASK) .EQ. ND)BA_RBK_MASK(1:ND)=.FALSE.
	  END IF
	  BA_PART_THIS=.FALSE.
	  BA_SE_RES=0.0_LDP
	  BA_SE_RES_ACT=0.0_LDP
	  RES_LOC_ACT(1)=1
	  RES_LOC_ACT(2)=1
!
! Per-call adjudication telemetry for the residual-driven recall
! policy [DO_BA_RES_REUSE] in SOLVE_FOR_POPS: reset each call so a
! deferred judgment (GS_POPS_HELD) or a call with no armed step
! leaves the flags false rather than replaying an old verdict.
!
	  BA_JUDGED=.FALSE.
	  BA_JUDGE_RATIO=1.0_LDP
	  RES_LOC(1)=1
	  RES_LOC(2)=1
	  COL_RES(1:ND)=0.0_LDP
	  DO ISPEC=1,NUM_SPECIES
	    DO ID=SPECIES_BEG_ID(ISPEC),SPECIES_END_ID(ISPEC)-1
	      DO I=1,ND
	        J=MAXLOC(ABS(SE(ID)%STEQ(1:SE(ID)%N_SE,I)),1)
	        T1=ABS(SE(ID)%STEQ(J,I))
	        IF(J .EQ. SE(ID)%N_SE)THEN
	          JJ=EQ_SPECIES(ISPEC)
	        ELSE
	          JJ=SE(ID)%EQ_IN_BA(J)
	        END IF
	        IF(ASSOCIATED(SE(ID)%STEQ_ADV))THEN
	          IF(ABS(SE(ID)%STEQ_ADV(I)) .GT. T1)THEN
	            T1=ABS(SE(ID)%STEQ_ADV(I))
	            JJ=ATM(ID)%EQXzV
	          END IF
	        END IF
!
! Per-equation quarantine [DO_BA_QUAR]: when the winning row of this
! ion column is parked, rescan the rows skipping quarantined
! equations -- a parked equation must not drive COL_RES and veto the
! acceptance test. The fast MAXLOC path is kept whenever the winner
! is free: a quarantined non-maximum row cannot change the column
! result. ED/T rows (NT-1,NT) are never parked and need no check.
! The mask index is tested in a nested IF: Fortran does not promise
! short-circuit .AND. evaluation, so BA_QUAR_MASK must not be
! indexed while JJ is unvalidated.
!
	        IF(LQUAR_OK .AND. JJ .GE. 1 .AND. JJ .LE. NT-2)THEN
	        IF(BA_QUAR_MASK(JJ,I))THEN
	          T1=0.0_LDP
	          DO K=1,SE(ID)%N_SE
	            IF(K .EQ. SE(ID)%N_SE)THEN
	              JK=EQ_SPECIES(ISPEC)
	            ELSE
	              JK=SE(ID)%EQ_IN_BA(K)
	            END IF
	            IF(JK .GE. 1 .AND. JK .LE. NT-2)THEN
	              IF(BA_QUAR_MASK(JK,I))CYCLE
	            END IF
	            IF(ABS(SE(ID)%STEQ(K,I)) .GT. T1)THEN
	              T1=ABS(SE(ID)%STEQ(K,I))
	              JJ=JK
	            END IF
	          END DO
	          IF(ASSOCIATED(SE(ID)%STEQ_ADV))THEN
	            JK=ATM(ID)%EQXzV
	            IF(JK .LT. 1 .OR. JK .GT. NT-2)JK=0
! Fortran does not promise short-circuit .OR. evaluation, so
! the BA_QUAR_MASK index must be staged behind the JK=0 test:
! row 0 does not exist.
!
	            LADV_OK=(JK .EQ. 0)
	            IF(.NOT. LADV_OK)
	1          LADV_OK=.NOT. BA_QUAR_MASK(JK,I)
	            IF(LADV_OK)THEN
	              IF(ABS(SE(ID)%STEQ_ADV(I)) .GT. T1)THEN
	                T1=ABS(SE(ID)%STEQ_ADV(I))
	                JJ=ATM(ID)%EQXzV
	              END IF
	            END IF
	          END IF
	        END IF
	        END IF
!
! Actionable-sector residual [BA_SE_RES_ACT, 05-Dec-2026]:
! census for the BA_REL_RPOP release gate in SOLVE_FOR_POPS --
! the gate normalizes it by the winner cell's population (or ED
! for an NT-1 winner) and holds LAMBDA->FULL release while the
! actionable residual is unrelaxed. The
! BA_SE_RES scan saturates on rows that cannot take a correction:
! level rows parked at the BA_DEM_PFLOOR population floor (the
! ~4.9E7 FeV:lev1 residual spanning every column on the SN_A E07
! 5d plateau), which leaves the residual census blind to the
! sector that actually limits convergence. T2/JKACT rescan the
! column over rows a step can still act on: floored rows
! and quarantined rows are skipped. Only a
! floored winner needs the rescan -- otherwise the
! post-quarantine T1/JJ already is the actionable winner.
!
! edited 05-Dec-2026 (devil's-advocate repair): the floor test is
! now uniform over every equation class -- EQXzV and EQ_SPECIES
! slots carry level variables and POP_FLOOR_STEP does not exempt
! them, so a floored ionization or conservation winner is as
! unactionable as a floored level row. The E07 audit found the
! 'actionable' winner mirroring the all-rows winner because it
! was FeV:lev1, the EQXzV slot, floored at 3.8E-33. ED and T
! rows stay exempt -- they carry no population to floor.
!
	        T2=T1
	        JKACT=JJ
	        LFLOORED=.FALSE.
	        IF(BA_DEM_PFLOOR .GT. 0.0_LDP .AND. JJ .GE. 1
	1      .AND. JJ .LE. NT-2)THEN
	          IF(POPS(JJ,I) .LT. BA_DEM_PFLOOR)LFLOORED=.TRUE.
	        END IF
	        IF(LFLOORED)THEN
	          T2=0.0_LDP
	          JKACT=0
	          DO K=1,SE(ID)%N_SE
	            IF(K .EQ. SE(ID)%N_SE)THEN
	              JK=EQ_SPECIES(ISPEC)
	            ELSE
	              JK=SE(ID)%EQ_IN_BA(K)
	            END IF
	            IF(JK .GE. 1 .AND. JK .LE. NT-2)THEN
	              IF(LQUAR_OK)THEN
	                IF(BA_QUAR_MASK(JK,I))CYCLE
	              END IF
	              IF(POPS(JK,I) .LT. BA_DEM_PFLOOR)CYCLE
	            END IF
	            IF(ABS(SE(ID)%STEQ(K,I)) .GT. T2)THEN
	              T2=ABS(SE(ID)%STEQ(K,I))
	              JKACT=JK
	            END IF
	          END DO
	          IF(ASSOCIATED(SE(ID)%STEQ_ADV))THEN
	            JK=ATM(ID)%EQXzV
	            IF(JK .LT. 1 .OR. JK .GT. NT-2)JK=0
	            LADV_OK=(JK .EQ. 0)
	            IF(.NOT. LADV_OK)THEN
	              LADV_OK=.TRUE.
	              IF(LQUAR_OK)LADV_OK=.NOT. BA_QUAR_MASK(JK,I)
	            END IF
	            IF(LADV_OK .AND. JK .GE. 1)THEN
	              LADV_OK=(POPS(JK,I) .GE. BA_DEM_PFLOOR)
	            END IF
	            IF(LADV_OK)THEN
	              IF(ABS(SE(ID)%STEQ_ADV(I)) .GT. T2)THEN
	                T2=ABS(SE(ID)%STEQ_ADV(I))
	                JKACT=JK
	              END IF
	            END IF
	          END IF
	        END IF
	        IF(.NOT. (T2 .LE. HUGE(1.0_LDP)))T2=HUGE(1.0_LDP)
	        IF(T2 .GT. BA_SE_RES_ACT)THEN
	          BA_SE_RES_ACT=T2
	          RES_LOC_ACT(1)=JKACT
	          RES_LOC_ACT(2)=I
	        END IF
!
	        IF(.NOT. (T1 .LE. HUGE(1.0_LDP)))T1=HUGE(1.0_LDP)
	        IF(T1 .GT. COL_RES(I))COL_RES(I)=T1
	        IF(T1 .GT. BA_SE_RES)THEN
	          BA_SE_RES=T1
	          RES_LOC(1)=JJ
	          RES_LOC(2)=I
	        END IF
	      END DO
	    END DO
	  END DO
	  IF(.NOT. MOD_FIXED_NE)THEN
	    DO I=1,ND
	      T1=ABS(STEQ_ED(I))
	      IF(.NOT. (T1 .LE. HUGE(1.0_LDP)))T1=HUGE(1.0_LDP)
	      IF(T1 .GT. COL_RES(I))COL_RES(I)=T1
	      IF(T1 .GT. BA_SE_RES)THEN
	        BA_SE_RES=T1
	        RES_LOC(1)=NT-1
	        RES_LOC(2)=I
	      END IF
	      IF(T1 .GT. BA_SE_RES_ACT)THEN
	        BA_SE_RES_ACT=T1
	        RES_LOC_ACT(1)=NT-1
	        RES_LOC_ACT(2)=I
	      END IF
	    END DO
	  END IF
	  IF(.NOT. MOD_FIXED_T)THEN
	    DO I=1,ND
	      IF(USE_ELEC_HEAT_BAL .AND. ALLOCATED(STEQ_T_EHB))THEN
	        T1=ABS(STEQ_T_EHB(I))
	      ELSE
	        T1=ABS(STEQ_T(I))
	      END IF
	      IF(.NOT. (T1 .LE. HUGE(1.0_LDP)))T1=HUGE(1.0_LDP)
	      IF(T1 .GT. COL_RES(I))COL_RES(I)=T1
	      IF(T1 .GT. BA_SE_RES)THEN
	        BA_SE_RES=T1
	        RES_LOC(1)=NT
	        RES_LOC(2)=I
	      END IF
	      IF(T1 .GT. BA_SE_RES_ACT)THEN
	        BA_SE_RES_ACT=T1
	        RES_LOC_ACT(1)=NT
	        RES_LOC_ACT(2)=I
	      END IF
	    END DO
	  END IF
! Scope: the running minima feed the BA_RES_HARD bounds of the
! armed acceptance test, so they only move on calls that actually
! adjudicate one (BAACC_PENDING still armed here -- it is cleared
! below). LAMBDA/held calls do not tighten bounds later FULL
! calls inherit.
!
	  IF(BAACC_PENDING)THEN
	    IF(BA_SE_RES .LT. BAACC_RES_MIN)BAACC_RES_MIN=BA_SE_RES
	    IF(ALLOCATED(BAACC_COL_MIN))THEN
	      IF(SIZE(BAACC_COL_MIN) .EQ. ND)THEN
	        DO I=1,ND
	          IF(COL_RES(I) .LT. BAACC_COL_MIN(I))
	1            BAACC_COL_MIN(I)=COL_RES(I)
	        END DO
	      END IF
	    END IF
	  END IF
!
! edited 30-Sep-2026: second channel blind to a persistent
! residual floor. BA_SE_RES saturates at the degenerate inner-
! boundary equations (~1E262 on the Dessart run), so growth anywhere
! below the floor was invisible -- an accepted BA step collapsed OI/
! HeI populations at depths 1-16 while the max never moved (FreeNe
! blow-up). RES2 is the K-th largest per-depth column max: it
! ignores the K-1 worst depth columns wherever they sit and tracks
! the largest residual of the remaining grid. K=ND/10 (min 4) keeps
! the channel live on small grids without dropping a large fraction
! of the model.
!
! edited 03-Oct-2026: rank a copy, not COL_RES itself --
! the masked acceptance test below reads COL_RES per column and the
! MAXLOC decimation used to erase the top entries in place.
!
	  K=MIN(ND,MAX(4,ND/10))
	  COL_RES_S(1:ND)=COL_RES(1:ND)
	  DO J=1,K-1
	    I=MAXLOC(COL_RES_S,1)
	    COL_RES_S(I)=-HUGE(1.0_LDP)
	  END DO
	  BA_SE_RES2=MAXVAL(COL_RES_S)
	  RES2_COL=MAXLOC(COL_RES_S,1)
!
! RES2 minima obey the same pending gate as the RES/COL minima
! above: a ratchet on an unjudged call (LAMBDA, demoted, held)
! tightens the BA_RES_HARD bound at :534 on a value no acceptance
! test produced, so the next legitimate FULL call trips a phantom
! rejection and the run settles into forced RA_LAMBDA alternation.
!
	  IF(BAACC_PENDING)THEN
	    IF(.NOT. BAACC_R2GATE_PRINTED .AND.
	1      CONV_DIAG_LVL .GE. 2)THEN
	      WRITE(LUER,'(A)')
	1   '    BA_RES_ACC: RES2-min ratchet is now acceptance-gated'
	      BAACC_R2GATE_PRINTED=.TRUE.
	    END IF
	    IF(BA_SE_RES2 .LT. BAACC_RES2_MIN)
	1      BAACC_RES2_MIN=BA_SE_RES2
	  END IF
!
! Per-depth export for the ITER_SUM residual profile (15-Oct-2026).
!
	  IF(.NOT. ALLOCATED(BA_COL_RES))THEN
	    ALLOCATE(BA_COL_RES(ND),STAT=IOS)
	  ELSE IF(SIZE(BA_COL_RES) .NE. ND)THEN
	    DEALLOCATE(BA_COL_RES)
	    ALLOCATE(BA_COL_RES(ND),STAT=IOS)
	  END IF
	  IF(IOS .EQ. 0)BA_COL_RES(1:ND)=COL_RES(1:ND)
!
	  IF(DO_BA_RES_ACC)THEN
!
! edited 29-Sep-2026: residual trajectory every call, not
! just on rejection -- needed to see whether accepted steps still
! grow the residual below the BA_RES_GROW/BA_RES_HARD thresholds.
! RES_LOC names the (variable,depth) with the largest residual --
! if one equation dominates, the residual acceptance criterion is
! measuring that equation, not the model as a whole.
!
	  IF(CONV_DIAG_LVL .GE. 1)THEN
	    WRITE(LUER,'(/,A,I5,A)')' ---------------------- BA_RES_ACC it',
	1    MAIN_COUNTER,' -------------------------------------'
	    WRITE(LUER,'(A,ES12.4)')
	1    '    max SE residual, current call   :',BA_SE_RES
	    WRITE(LUER,'(A,ES12.4)')
	1    '    residual before last full step  :',BAACC_RES_PREV
	    IF(BAACC_RES_MIN .GT. 0.5_LDP*HUGE(BAACC_RES_MIN))THEN
	      WRITE(LUER,'(A)')
	1    '    best residual seen              :  none yet'
	    ELSE
	      WRITE(LUER,'(A,ES12.4)')
	1    '    best residual seen              :',BAACC_RES_MIN
	    END IF
	    WRITE(LUER,'(A,L2)')
	1    '    acceptance test armed this call :',BAACC_PENDING
	    WRITE(LUER,'(A,L2)')
	1    '    lambda call                     :',LAMBDA_IT
	    WRITE(LUER,'(A,ES12.4)')
	1    '    correction cap, halves on reject:',BA_TRUST_CUR
	    WRITE(LUER,'(A,ES12.4)')
	1    '    residual excl worst columns     :',BA_SE_RES2
	    WRITE(LUER,'(A,I6)')
	1    '    depth of that residual          :',RES2_COL
	    WRITE(LUER,'(A,2I6,2A)')
	1    '    worst eqn (var,depth)           :',RES_LOC(1),
	1    RES_LOC(2),'  ',TRIM(EQ_DESC(RES_LOC(1)))
! 05-Dec-2026: actionable-sector companions -- the residual a step
! can still act on, floor-pinned and quarantined rows excluded.
	    WRITE(LUER,'(A,ES12.4)')
	1    '    actionable-sector residual      :',BA_SE_RES_ACT
	    WRITE(LUER,'(A,2I6,2A)')
	1    '    worst actionable eqn (var,depth):',RES_LOC_ACT(1),
	1    RES_LOC_ACT(2),'  ',TRIM(EQ_DESC(RES_LOC_ACT(1)))
	    IF(BA_HOLD_RESTORE_REVIVAL .GT. 0_8)WRITE(LUER,'(A,I6)')
	1    '    held-snapshot restore revivals  :',
	2    BA_HOLD_RESTORE_REVIVAL
	  END IF
! edited 29-Sep-2026: a non-finite residual (NaN or Inf in
! STEQ) fails every comparison below and so was silently accepted --
! the pending flag cleared and the trust radius grew after a poisoned
! step. .NOT.(X .LE. HUGE) catches both Inf and NaN and counts them
! as rejections. The same guard is applied to the RES2 channel
! (30-Sep-2026): the COL_RES clamp above already maps non-finite
! columns to HUGE, so this is belt-and-braces against any future
! change that lets an unclamped value through.
!
! An ordinary BA step followed by Lambda is not rolled back: the
! same correction can recur and form a FULL/LAMBDA cycle. A rejected
! BA_PROBE_LAM trial is different because it is a bounded measurement
! made inside RD_LAMBDA; if it degrades, the full snapshot is restored
! and this follow-up solve is skipped so its stale residual is not used.
! Other LAMBDA follow-ups are still evaluated but do not count as an
! acceptance when they show degradation.
!
! edited 03-Oct-2026: judge the armed step per depth
! column. Column I fails when its entry residual exceeds
! BA_RES_GROW times its own pre-step value or BA_RES_HARD times its
! own best-seen value; the BA_RES_SAT exemption applies per column
! (a column whose equation was already degenerate cannot fail on
! growth), and a column at the clamp value -- nonfinite entries map
! to HUGE above -- always fails the 0.5*HUGE floor even when its
! stored previous value was itself clamped.
!
! edited 07-Oct-2026: skip adjudication while the caller
! discards this call's correction. Under a population hold
! (GS_POPS_HELD, set by SOLVE_FOR_POPS before the call) POPS is
! restored to the pre-solve snapshot after SOLVEBA returns, so a
! rejection judged here acts on a state the step cannot change:
! the armed residual re-measures at frozen populations, the same
! columns mask, and BA_NREJ_CONSEC burns BA_NREJ_LIM on calls that
! could never pass (five guaranteed
! rejections at a pinned 1.4338E11 residual killed the run).
! Defer judgement -- pending stays armed, so the armed step is
! measured at the first call that can actually move the
! populations. The residual diagnostics above still print.
!
	  IF(.NOT. GS_POPS_HELD)THEN
	  NFAIL=0
	  NPROBE=0
	  LCOL_OK=ALLOCATED(BAACC_COL_PREV) .AND.
	1    ALLOCATED(BAACC_COL_MIN) .AND. ALLOCATED(BA_RBK_MASK)
	  IF(LCOL_OK)LCOL_OK=(SIZE(BAACC_COL_PREV) .EQ. ND .AND.
	1    SIZE(BAACC_COL_MIN) .EQ. ND .AND.
	2    SIZE(BA_RBK_MASK) .EQ. ND)
	  IF(BAACC_PENDING .AND. LCOL_OK)THEN
	    DO I=1,ND
	      IF(BA_RES_SAT .GT. 0.0_LDP .AND.
	1        BAACC_COL_PREV(I) .GE. BA_RES_SAT)CYCLE
	      IF(COL_RES(I) .GT. 0.5_LDP*HUGE(1.0_LDP) .OR.
	1        COL_RES(I)/BA_RES_GROW .GT. BAACC_COL_PREV(I) .OR.
	2        COL_RES(I)/BA_RES_HARD .GT. BAACC_COL_MIN(I))THEN
!
! edited 06-Dec-2026 (second pass): the streak counts consecutive
! FAILED calls, not consecutive masked calls. A held column keeps
! its restored populations, so its residual cannot move and the
! acceptance test can never unmask it -- the SN_A E07 1d restart
! parked {5,6,15,17,113} for 100 straight calls while the bulk
! converged (residual excl. worst cols 5.0e8 -> 4.2e8). The mask
! needs a release path: every POP_MASK_PROBE-th failing call the
! column is let through unmasked for one probe step (same idiom
! as the POP_MASK_FLOOR recovery probe). The step still passes
! the usual MAX_LAM/MAX_LIN clamps and the bulk reject can still
! roll it back, so a probe cannot inject a diverged correction.
! A column whose probe lands a consistent residual clears the
! test on the next call and its streak resets to zero; a column
! that keeps failing retains its streak through the probe call,
! so the BA_NREJ_LIM stop below still catches a permanently
! parked column (~10 probe attempts first). Streak lives only in
! BA_RBK_STREAK, so without it every failing column masks as
! before.
!
	        LPROBE=.FALSE.
	        IF(ALLOCATED(BA_RBK_STREAK))THEN
	          IF(SIZE(BA_RBK_STREAK) .EQ. ND)THEN
	            BA_RBK_STREAK(I)=BA_RBK_STREAK(I)+1
	            IF(POP_MASK_PROBE .GT. 0 .AND.
	1              MOD(BA_RBK_STREAK(I),POP_MASK_PROBE) .EQ. 0)
	2            LPROBE=.TRUE.
	          END IF
	        END IF
	        IF(LPROBE)THEN
	          NPROBE=NPROBE+1
! A released column must not be judged against a bound recorded
! under an earlier global field: its residual is dominated by the
! neighbors' evolved populations (the SN_A E07 parked columns
! drifted 1.3->2.2e10 while frozen). Re-base the absolute bound to
! the live residual so the next call's test asks only whether the
! probe step itself made things worse -- a genuine amnesty instead
! of a release into a test it could never pass. BAACC_COL_PREV
! re-bases itself at re-arm since the column is unmasked.
	          BAACC_COL_MIN(I)=COL_RES(I)
	        ELSE
	          BA_RBK_MASK(I)=.TRUE.
	          NFAIL=NFAIL+1
	        END IF
	      ELSE IF(ALLOCATED(BA_RBK_STREAK))THEN
	        IF(SIZE(BA_RBK_STREAK) .EQ. ND)BA_RBK_STREAK(I)=0
	      END IF
	    END DO
	    IF(ALLOCATED(BA_RBK_STREAK))THEN
	      IF(SIZE(BA_RBK_STREAK) .EQ. ND)
	1        BA_RBK_MAX_STREAK=MAXVAL(BA_RBK_STREAK)
	    END IF
! The streak stop lives here, not inside the partial-reject report:
! on a pure-probe call every failing column is released so NFAIL=0
! skips that block entirely, and a streak reaching BA_NREJ_LIM on
! exactly a probe call (MOD(LIM,PROBE)=0) would slip past it.
	  IF(BA_NREJ_LIM .GT. 0 .AND.
	1    BA_RBK_MAX_STREAK .GE. BA_NREJ_LIM)THEN
	    WRITE(LUER,'(A,I4,A)')'BA_RES_ACC: a column has been'//
	1    ' masked ',BA_RBK_MAX_STREAK,
	2    ' consecutive calls reaching BA_NREJ_LIM -- stopping'
	    STOP
	  END IF
	  END IF
!
! REJ_BULK is the grid-wide failure signal: the RES2 channel is the
! K-th largest column residual (K=ND/10), so it can only fail when
! more than K columns degraded. REJ_MAX is the legacy single-cell
! channel, kept as part of the fallback decision when the column
! arrays are unavailable or BA_REJ_FRAC <= 0 disables the mask.
! With the mask live, a lone-cell rebound is resolved by the mask
! itself -- a whole-state rollback there would throw away a mostly
! good step.
!
! Growth tests use X/G .GT. P rather than X .GT. G*P (identical for
! G=BA_RES_GROW,BA_RES_HARD >= 1, clamped in RD_CONTROL_VARIABLES):
! the *_MIN trackers start at HUGE, so G*P overflowed to +Inf on the
! first armed call. Harmless in production, but it aborted -fpe0
! debug runs before they reached the real fault. Not flag-gated;
! results are unchanged. edited 03-Nov-2026
	  REJ_BULK=.NOT. (BA_SE_RES2 .LE. HUGE(1.0_LDP)) .OR.
	1    BA_SE_RES2 .GT. HUGE(1.0_LDP)*0.5_LDP .OR.
	2    BA_SE_RES2/BA_RES_GROW .GT. BAACC_RES2_PREV .OR.
	3    BA_SE_RES2/BA_RES_HARD .GT. BAACC_RES2_MIN
	  REJ_MAX=(BA_RES_SAT .LE. 0.0_LDP .OR. BAACC_RES_PREV .LT.
	1    BA_RES_SAT) .AND.
	2    (.NOT. (BA_SE_RES .LE. HUGE(1.0_LDP)) .OR.
	3     BA_SE_RES/BA_RES_GROW .GT. BAACC_RES_PREV .OR.
	4     BA_SE_RES/BA_RES_HARD .GT. BAACC_RES_MIN)
	  REJ_STATE=.FALSE.
	  REJ_PART=.FALSE.
	  WLD_REJ=.FALSE.
	  IF(LCOL_OK .AND. BA_REJ_FRAC .GT. 0.0_LDP)THEN
	    REJ_STATE=REJ_BULK .OR.
	1      NFAIL .GT. MAX(1,NINT(BA_REJ_FRAC*DBLE(ND)))
	    REJ_PART=(.NOT. REJ_STATE) .AND. NFAIL .GT. 0
	  ELSE
	    REJ_STATE=REJ_MAX .OR. REJ_BULK
	  END IF
	  WLD_REJ=REJ_STATE .OR. REJ_PART
!
! Export the verdict of the armed step adjudicated this call for
! the residual-driven recall policy [DO_BA_RES_REUSE]. The RES2
! (rank) channel is the contraction measure: it is the bulk veto
! channel already, so a persistent degenerate floor cannot fake
! progress or fake a stall. The column scan clamps nonfinite
! entries to HUGE, so a post-step residual at the clamp reads as a
! stall, as does growth from a zero pre-step base.
!
	  IF(BAACC_PENDING)THEN
	    BA_JUDGED=.TRUE.
	    IF(BA_SE_RES2 .GE. 0.5_LDP*HUGE(1.0_LDP))THEN
	      BA_JUDGE_RATIO=HUGE(1.0_LDP)
	    ELSE IF(BAACC_RES2_PREV .GT. 0.0_LDP)THEN
	      BA_JUDGE_RATIO=BA_SE_RES2/BAACC_RES2_PREV
	    ELSE IF(BA_SE_RES2 .GT. 0.0_LDP)THEN
	      BA_JUDGE_RATIO=HUGE(1.0_LDP)
	    ELSE
	      BA_JUDGE_RATIO=0.0_LDP
	    END IF
	  END IF
!
! edited 07-Oct-2026: progress exemption for the
! consecutive-rejection streak. A masked or soft-judged step
! that still lowered either residual channel is the partially-
! committed case the mask exists for (every
! armed step improved the max residual yet each burned
! the counter on the same 3-4 stiff inner columns, and the
! halved trust cap then zeroed most corrections). L_PROG marks
! such a step: the streak resets instead of growing toward
! BA_NREJ_LIM, and the trust cap is left unchanged. A masked
! step with no channel improvement still counts, so the kill
! switch survives a genuine stall. The saturated-max exemption
! mirrors REJ_MAX.
!
	  L_PROG=BAACC_PENDING .AND.
	1    ((BA_SE_RES2 .LT. BAACC_RES2_PREV) .OR.
	2    ((BA_RES_SAT .LE. 0.0_LDP .OR.
	3      BAACC_RES_PREV .LT. BA_RES_SAT) .AND.
	4     BA_SE_RES .LT. BAACC_RES_PREV))
!
! A bounded RD_LAMBDA probe has a dedicated rollback contract only
! when the failure is grid-wide (REJ_STATE: the RES2 channel degraded
! or more than BA_REJ_FRAC of columns failed). Restore the complete
! pre-probe state and skip this call's population solve: the residual
! and radiation stores were evaluated at the probe populations and
! would mix states. When only a few columns fail (REJ_PART) the
! ordinary masked path below is now allowed to keep the good part of
! the probe -- the SOB probes repeatedly degraded a single
! innermost column ~20x while improving the other ~69 columns ~45%,
! and the blanket full rollback discarded that progress every
! BA_PROBE_LAM calls. At a masked column the pre-step populations
! are restored and that column's fresh STEQ correction is zeroed at
! application below, so a boundary column (ND or 1) is simply held at
! its pre-probe state for one call -- the per-depth SE system has no
! stencil to violate. Ordinary BA/Lambda follow-ups retain the
! established soft-reject behaviour to avoid the full/lam cycle.
! The flag is armed only by BA_PROBE_LAM on non-monotonic paths.
!
! edited 13-Oct-2026: gate on REJ_STATE, not WLD_REJ.
!
	  IF(BAACC_PENDING .AND. LAMBDA_IT .AND.
	1     BAACC_RDLAM_PROBE .AND. REJ_STATE)THEN
	    REJ_STATE=.TRUE.
	    REJ_PART=.FALSE.
	  END IF
!
	  IF(BAACC_PENDING .AND. LAMBDA_IT .AND.
	1     .NOT. (BAACC_RDLAM_PROBE .AND. WLD_REJ))THEN
!
! Honest accounting on a Lambda follow-up: the armed step is judged
! but not undone (see above). A measured degradation halves the
! trust radius and counts as a soft rejection; previously the flag
! was cleared here untested AND accepted -- the trust radius grew
! and BA_NREJ_CONSEC reset after a step that may have wrecked the
! residual, so repeated bad full steps were invisible.
!
	    IF(WLD_REJ .AND. .NOT. L_PROG)THEN
	      BA_NREJ_SOFT=BA_NREJ_SOFT+1
	      BA_SOFT_THIS=.TRUE.
	      BA_TRUST_CUR=MAX(1.0_LDP,0.5_LDP*BA_TRUST_CUR)
! edited 04-Oct-2026: count the soft rejection toward
! BA_NREJ_CONSEC. In the alternating FULL/LAMBDA regime every
! rejected armed step was judged on a LAMBDA follow-up, so it was
! committed unconditionally while nrej stayed 0 and the run
! reported [OK] (20 soft rejects by ). The step is
! still not undone -- the trust cap collapses toward its floor --
! but the same BA_NREJ_LIM bound that stops a same-call rejection
! run now also bounds a run of committed bad steps.
	      BA_NREJ_CONSEC=BA_NREJ_CONSEC+1
	      IF(CONV_DIAG_LVL .GE. 1)WRITE(LUER,'(A,I5,A,I4)')
	1        ' BA_RES_ACC it',MAIN_COUNTER,
	2        ': armed step degraded residual on LAMBDA'//
	3        ' follow-up (no rollback); soft rejects=',BA_NREJ_SOFT
	      IF(BA_NREJ_LIM .GT. 0 .AND.
	1         BA_NREJ_CONSEC .GE. BA_NREJ_LIM)THEN
	        WRITE(LUER,'(A,I4,A)')'BA_RES_ACC: ',BA_NREJ_CONSEC,
	1        ' consecutive rejections reach BA_NREJ_LIM -- stopping'
	        STOP
	      END IF
	    ELSE
!
! A judged-but-progressing step (WLD_REJ with L_PROG) resets the
! streak like a clean accept, but the trust radius stays put --
! the step was not clean. NPROBE>0 means every failure this call
! was a deliberately released probe step, not progress: leave the
! bookkeeping untouched rather than let a probe count as either.
!
	      IF(NPROBE .EQ. 0)THEN
	        BA_NREJ_CONSEC=0
	        IF(.NOT. WLD_REJ)
	1        BA_TRUST_CUR=MIN(BA_TRUST,1.25_LDP*BA_TRUST_CUR)
	      END IF
	    END IF
	    BAACC_PENDING=.FALSE.
	    BAACC_RDLAM_PROBE=.FALSE.
	  ELSE IF(BAACC_PENDING .AND. .NOT. REJ_STATE .AND.
	1    .NOT. REJ_PART)THEN
	    BAACC_PENDING=.FALSE.
	    BAACC_RDLAM_PROBE=.FALSE.
	    BA_NREJ_CONSEC=0
	    BA_TRUST_CUR=MIN(BA_TRUST,1.25_LDP*BA_TRUST_CUR)
	  ELSE IF(BAACC_PENDING .AND. REJ_PART)THEN
!
! Masked rollback: restore only the failed depth columns. The
! rest of the rejected step is kept -- per-depth SE consistency
! makes the column, not the individual level, the safe rollback
! unit (rolling back one level would tear the column's ionization
! balance). STEQ for the masked columns is zeroed after the solve
! below: it was linearized at the rejected populations. Pending
! clears -- the step was adjudicated -- and the call continues to
! a normal solve instead of paying a wasted iteration.
!
	    DO I=1,ND
	      IF(BA_RBK_MASK(I) .AND. ALLOCATED(POPS_BA_SAVE))THEN
	        IF(SIZE(POPS_BA_SAVE,1) .EQ. NT .AND.
	1          SIZE(POPS_BA_SAVE,2) .EQ. ND)
	2          POPS(1:NT,I)=POPS_BA_SAVE(1:NT,I)
	      END IF
	    END DO
	    IF(DO_NONMONO_KNOP)THEN
!
! The lagged I_NEXT store was solved against the rejected pops at
! the masked columns; restoring the whole store is the consistent
! choice -- it is lagged by construction, so one step of staleness
! at the kept columns is the normal operating condition, while a
! store seeded at rejected populations is the documented wreck
! path .
!
	      CALL RESTORE_FG_INEXT_LATEST(FG_RB_OK)
	      IF(FG_RB_OK)WRITE(LUER,'(A)')
	1    'BA_RES_ACC: lagged FG field rolled back to pre-step state'
	    END IF
	    IF(DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES)THEN
	      CALL RESTORE_MOM_JNEXT_LATEST(MOM_RB_OK)
	      IF(MOM_RB_OK)WRITE(LUER,'(A)')
	1    'BA_RES_ACC: lagged MOM field rolled back to pre-step state'
	    END IF
	    BA_PART_THIS=.TRUE.
	    BA_NREJ=BA_NREJ+1
	    IF(L_PROG)THEN
	      BA_NREJ_CONSEC=0
	    ELSE
	      BA_NREJ_CONSEC=BA_NREJ_CONSEC+1
	      BA_TRUST_CUR=MAX(1.0_LDP,0.5_LDP*BA_TRUST_CUR)
	    END IF
	    WRITE(LUER,'(/,A,I5,A)')
	1      ' ---------------- BA_RES_ACC PARTIAL REJ it',
	2      MAIN_COUNTER,' ----------------------------'
	    WRITE(LUER,'(A,I6,A,I6)')
	1      '    masked depth columns         :',NFAIL,' of ',ND
!
! edited 06-Dec-2026: name the masked columns and their streak.
! The count alone hides which columns keep failing (the SN_A E07
! 1d stall masked ~16 columns for 185 calls with no way to see
! which), and the L_PROG exemption lets a per-column cycle run
! forever without BA_NREJ_CONSEC ever growing. The streak stop
! uses the same BA_NREJ_LIM budget the scalar streak uses.
!
	    WRITE(LUER,'(A,*(1X,I4))')
	1      '    masked column ids            :',
	2      PACK([(I,I=1,ND)],BA_RBK_MASK)
	    IF(ALLOCATED(BA_RBK_STREAK))THEN
	      WRITE(LUER,'(A,I6)')
	1        '    max masked-col streak        :',BA_RBK_MAX_STREAK
	    END IF
	    WRITE(LUER,'(A,I6)')
	1      '    probe-released columns       :',NPROBE
	    WRITE(LUER,'(A,ES14.4)')
	1      '    SE residual before armed step:',BAACC_RES_PREV
	    WRITE(LUER,'(A,ES14.4)')
	1      '    SE residual measured this call:',BA_SE_RES
	    WRITE(LUER,'(A,ES12.4)')
	1      '    correction cap now           :',BA_TRUST_CUR
	    IF(L_PROG)WRITE(LUER,'(A)')
	1      '    residual improved; masked event not counted'
	    IF(BA_NREJ_CONSEC .GE. 3)WRITE(LUER,'(A,I3)')
	1      'BA_RES_ACC: consecutive rejections =',BA_NREJ_CONSEC
	    IF(BA_NREJ_LIM .GT. 0 .AND. BA_NREJ_CONSEC .GE. BA_NREJ_LIM)
	1    THEN
	      WRITE(LUER,'(A,I4,A)')'BA_RES_ACC: ',BA_NREJ_CONSEC,
	1      ' consecutive rejections reach BA_NREJ_LIM -- stopping'
	      STOP
	    END IF
	    IF(BA_NREJ_LIM .GT. 0 .AND.
	1      BA_RBK_MAX_STREAK .GE. BA_NREJ_LIM)THEN
	      WRITE(LUER,'(A,I4,A)')'BA_RES_ACC: a column has been'//
	1      ' masked ',BA_RBK_MAX_STREAK,
	2      ' consecutive calls reaching BA_NREJ_LIM -- stopping'
	      STOP
	    END IF
	    BAACC_PENDING=.FALSE.
	    BAACC_RDLAM_PROBE=.FALSE.
!
! edited 07-Oct-2026: quarantine each masked column's worst
! residual equation ([DO_BA_QUAR]). A column that failed residual
! acceptance has at least one equation the linearized step made
! worse; parking it lets the column's other variables take their
! correction next armed solve instead of re-failing on the same
! equation every probe cycle. SE%STEQ still holds the entry
! residual here (the solve has not run yet), so the scan identifies
! the equation that actually failed. ED/T rows are excluded inside
! BA_QUAR_WORST_EQ.
!
	    IF(LQUAR_OK)THEN
	      DO I=1,ND
	        IF(.NOT. BA_RBK_MASK(I))CYCLE
	        IF(BA_QUAR_COUNT .GE. BA_QUAR_MAX)EXIT
	        JK=BA_QUAR_WORST_EQ(I)
	        IF(JK .GT. 0)THEN
	          BA_QUAR_MASK(JK,I)=.TRUE.
	          BA_QUAR_COUNT=BA_QUAR_COUNT+1
	          NQUAR_NEW=NQUAR_NEW+1
	          IF(CONV_DIAG_LVL .GE. 2)WRITE(LUER,'(A,I6,A,I4,2A)')
	1            'BA_RES_ACC: masked col quarantines eqn (var,depth)',
	2          JK,' @',I,'  ',TRIM(EQ_DESC(JK))
	        END IF
	      END DO
	    END IF
!
! Re-arming below copies COL_RES into BAACC_COL_PREV; at a masked
! column the measured value belongs to the rejected pops, so keep
! the pre-step residual as the best estimate of the restored state.
!
	    DO I=1,ND
	      IF(BA_RBK_MASK(I))COL_RES(I)=BAACC_COL_PREV(I)
	    END DO
	  ELSE IF(BAACC_PENDING)THEN
	    BA_STEP_REJECTED=.TRUE.
	    IF(BAACC_RDLAM_PROBE)WRITE(LUER,'(A)')
	1    'BA_RES_ACC: rejected rd_lam probe; restoring pre-probe state'
	    BA_NREJ=BA_NREJ+1
	    BA_NREJ_CONSEC=BA_NREJ_CONSEC+1
	    BA_TRUST_CUR=MAX(1.0_LDP,0.5_LDP*BA_TRUST_CUR)
!
! Snapshot-source contract: POPS_BA_SAVE is only refreshed on
! non-LAMBDA calls whose POPS equal the last committed state
! (solve_for_pops restores POPS_GS_SAVE after every held call,
! :1401-1426), so inside a held sequence the two snapshots are
! identical and either would do. The post-:518 deferral means a
! restore can only run on an unheld call, but if the hold flag is
! ever armed while adjudication runs (contract violation), the
! caller's mandated restore target POPS_GS_SAVE is the fresher,
! committed-side state and wins. The swap is counted so the
! event is loud rather than silently absorbed.
!
	    IF(GS_POPS_HELD .AND. ALLOCATED(POPS_GS_SAVE) .AND.
	1      SIZE(POPS_GS_SAVE,1) .EQ. NT .AND.
	2      SIZE(POPS_GS_SAVE,2) .EQ. ND)THEN
	      POPS=POPS_GS_SAVE
	      BA_HOLD_RESTORE_REVIVAL=BA_HOLD_RESTORE_REVIVAL+1_8
	      WRITE(LUER,'(A)')
	1   'BA_RES_ACC: held-sequence restore revived from'//
	2   ' POPS_GS_SAVE (snapshot overlap)'
	    ELSE IF(ALLOCATED(POPS_BA_SAVE))THEN
	      IF(SIZE(POPS_BA_SAVE,1) .EQ. NT .AND.
	1         SIZE(POPS_BA_SAVE,2) .EQ. ND)THEN
	        POPS=POPS_BA_SAVE
	      END IF
	    END IF
	    IF(DO_NONMONO_KNOP)THEN
!
! Roll the lagged radiation field back with the populations: the
! in-memory I_NEXT was solved this call on the post-step (rejected)
! populations, and re-solving from that seed can leave the GS basin
! entirely (pops rollback alone left se_res2
! growing 439 -> 2e7 at held pops). FGINEXT_GS on disk still holds
! the generation written at the end of the rejected step's own
! iteration -- the field solved on the pre-step populations this
! block just restored -- so the pair stays consistent. This call's
! own SCR_RITE has not run yet and cannot have overwritten it.
!
	      CALL RESTORE_FG_INEXT_LATEST(FG_RB_OK)
	      IF(FG_RB_OK)WRITE(LUER,'(A)')
	1    'BA_RES_ACC: lagged FG field rolled back to pre-step state'
	    END IF
	    IF(DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES)THEN
	      CALL RESTORE_MOM_JNEXT_LATEST(MOM_RB_OK)
	      IF(MOM_RB_OK)WRITE(LUER,'(A)')
	1    'BA_RES_ACC: lagged MOM field rolled back to pre-step state'
	    END IF
	    WRITE(LUER,'(/,A,I5,A)')
	1      ' -------------------- BA_RES_ACC REJ it',MAIN_COUNTER,
	2      ' -----------------------------------'
	    WRITE(LUER,'(A,ES14.4)')
	1      '    SE residual before rejected step :',BAACC_RES_PREV
	    WRITE(LUER,'(A,ES14.4)')
	1      '    SE residual measured this call   :',BA_SE_RES
	    WRITE(LUER,'(A,ES12.4)')
	1      '    correction cap after halving     :',BA_TRUST_CUR
	    IF(BA_NREJ_CONSEC .GE. 3)WRITE(LUER,'(A,I3)')
	1      'BA_RES_ACC: consecutive rejections =',BA_NREJ_CONSEC
!
! edited 29-Sep-2026: unbounded consecutive rejections
! mean the linearized model cannot produce an acceptable step at
! any trust radius -- BA_TRUST_CUR floors at 1.0, so the trust-
! region mechanism on its own alternates LAMBDA and rejected BA
! steps forever and the job finishes un-converged while reporting
! as a completed model. Stop loudly instead; BA_NREJ_LIM <= 0
! disables the cap.
!
	    IF(BA_NREJ_LIM .GT. 0 .AND. BA_NREJ_CONSEC .GE. BA_NREJ_LIM)
	1    THEN
	      WRITE(LUER,'(A,I4,A)')'BA_RES_ACC: ',BA_NREJ_CONSEC,
	1      ' consecutive rejections reach BA_NREJ_LIM -- stopping'
	      STOP
	    END IF
	    BAACC_PENDING=.FALSE.
	    BAACC_RDLAM_PROBE=.FALSE.
	    STEQ=0.0_LDP
	    SUCCESS=.TRUE.
! edited 29-Sep-2026: cap the reported MAXCH -- an exploded
! residual (seen at 1E262 on the Dessart run) otherwise exceeds the
! MAX_CHNG guard and terminates the model with a misleading "bad
! initial populations" STOP instead of letting the trust radius
! contract and retry. 1.5E5 (not 1.0E5) keeps a worst-case rejection
! strictly above the 1.0E5 stay-in-Lambda guard in SOLVE_FOR_POPS;
! a cap at exactly the guard value would slip past its .GT. test.
! A non-finite residual skips the product so MIN/MAX never see NaN.
!
	    IF(BA_SE_RES .LE. HUGE(1.0_LDP))THEN
	      MAXCH=MAX(1.0E+02_LDP,MIN(1.0E+02_LDP*BA_SE_RES,1.5E+05_LDP))
	    ELSE
	      MAXCH=1.5E+05_LDP
	    END IF
! The KNOP controller reads MAXCH_APP; without this assignment a
! rejected step would report the previous call's committed change
! and could keep BA mode when it should demote.
	    MAXCH_APP=MAXCH
	    RETURN
	  END IF
	  IF(.NOT. LAMBDA_IT .OR. BA_SNAPSHOT_MISSING)THEN
	    IF(.NOT. ALLOCATED(POPS_BA_SAVE))THEN
	      ALLOCATE(POPS_BA_SAVE(NT,ND),STAT=IOS)
	    ELSE IF(SIZE(POPS_BA_SAVE,1) .NE. NT .OR.
	1       SIZE(POPS_BA_SAVE,2) .NE. ND)THEN
	      DEALLOCATE(POPS_BA_SAVE)
	      ALLOCATE(POPS_BA_SAVE(NT,ND),STAT=IOS)
	    ELSE
!
! No alloc ran: the stored IOS is stale and must not decide whether
! the snapshot is armed -- a leftover nonzero here reported "alloc
! failed" on every later call without ever attempting one, so the
! acceptance net stayed permanently disarmed .
!
	      IOS=0
	    END IF
!
! edited 03-Oct-2026: the masked acceptance test needs a
! per-depth residual history and mask alongside the snapshot. Each
! array gets the same alloc/realloc treatment; a failure anywhere in
! the chain leaves IOS nonzero so BA_SNAPSHOT_MISSING still reports
! the net as disarmed -- the masked test then falls back to the
! legacy scalar decision (LCOL_OK false).
!
	    IF(IOS .EQ. 0)THEN
	      IF(.NOT. ALLOCATED(BAACC_COL_PREV))THEN
	        ALLOCATE(BAACC_COL_PREV(ND),STAT=IOS)
	      ELSE IF(SIZE(BAACC_COL_PREV) .NE. ND)THEN
	        DEALLOCATE(BAACC_COL_PREV)
	        ALLOCATE(BAACC_COL_PREV(ND),STAT=IOS)
	      END IF
	    END IF
	    IF(IOS .EQ. 0)THEN
	      IF(.NOT. ALLOCATED(BAACC_COL_MIN))THEN
	        ALLOCATE(BAACC_COL_MIN(ND),STAT=IOS)
	        IF(IOS .EQ. 0)BAACC_COL_MIN(1:ND)=COL_RES(1:ND)
	      ELSE IF(SIZE(BAACC_COL_MIN) .NE. ND)THEN
	        DEALLOCATE(BAACC_COL_MIN)
	        ALLOCATE(BAACC_COL_MIN(ND),STAT=IOS)
	        IF(IOS .EQ. 0)BAACC_COL_MIN(1:ND)=COL_RES(1:ND)
	      END IF
	    END IF
	    IF(IOS .EQ. 0)THEN
	      IF(.NOT. ALLOCATED(BA_RBK_MASK))THEN
	        ALLOCATE(BA_RBK_MASK(ND),STAT=IOS)
	        IF(IOS .EQ. 0)BA_RBK_MASK(1:ND)=.FALSE.
	      ELSE IF(SIZE(BA_RBK_MASK) .NE. ND)THEN
	        DEALLOCATE(BA_RBK_MASK)
	        ALLOCATE(BA_RBK_MASK(ND),STAT=IOS)
	        IF(IOS .EQ. 0)BA_RBK_MASK(1:ND)=.FALSE.
	      END IF
	    END IF
	    IF(IOS .EQ. 0)THEN
	      IF(.NOT. ALLOCATED(BA_RBK_STREAK))THEN
	        ALLOCATE(BA_RBK_STREAK(ND),STAT=IOS)
	        IF(IOS .EQ. 0)BA_RBK_STREAK(1:ND)=0
	      ELSE IF(SIZE(BA_RBK_STREAK) .NE. ND)THEN
	        DEALLOCATE(BA_RBK_STREAK)
	        ALLOCATE(BA_RBK_STREAK(ND),STAT=IOS)
	        IF(IOS .EQ. 0)BA_RBK_STREAK(1:ND)=0
	      END IF
	    END IF
!
! edited 06-Dec-2026 (bug fix): the reset above now only runs on
! fresh storage. It previously ran on every armed call -- after
! adjudication had populated the mask -- so restored columns kept
! a STEQ column linearized at the rejected populations, which the
! masked hold in the DO_BA_RES_ACC .AND. .NOT. LAMBDA_IT solve
! block exists to zero (ES_ALI_BA_AUDIT contract). The
! pre-adjudication reset near the residual scan already clears
! the mask each call, so clearing here is only needed to
! initialize fresh storage.
!
! edited 07-Oct-2026: [DO_BA_QUAR] storage. The mask is
! persistent state -- quarantine must survive between armed calls,
! unlike the per-call BA_RBK_MASK -- so only a fresh or resized
! allocation is initialized.
!
	    IF(IOS .EQ. 0 .AND. DO_BA_QUAR)THEN
	      IF(.NOT. ALLOCATED(BA_QUAR_MASK))THEN
	        ALLOCATE(BA_QUAR_MASK(NT,ND),STAT=IOS)
	        IF(IOS .EQ. 0)BA_QUAR_MASK(1:NT,1:ND)=.FALSE.
	      ELSE IF(SIZE(BA_QUAR_MASK,1) .NE. NT .OR.
	1        SIZE(BA_QUAR_MASK,2) .NE. ND)THEN
	        DEALLOCATE(BA_QUAR_MASK)
	        ALLOCATE(BA_QUAR_MASK(NT,ND),STAT=IOS)
	        IF(IOS .EQ. 0)BA_QUAR_MASK(1:NT,1:ND)=.FALSE.
	      END IF
	    END IF
	    IF(IOS .EQ. 0)THEN
	      POPS_BA_SAVE=POPS
	      BA_SNAPSHOT_MISSING=.FALSE.
! Only non-LAMBDA steps arm the acceptance check. A large first
! BA correction is normal (Dessart M15 epoch 1 applies thousands of
! percent and the luminosity stays on the scale of LSTAR). Arming
! the rollback on a Lambda call would undo that class of step.
! The re-arm attempt still runs on forced-LAMBDA calls so a
! transient alloc failure can heal.
	      IF(.NOT. LAMBDA_IT)THEN
	        BAACC_PENDING=.TRUE.
	        BAACC_RDLAM_PROBE=BAACC_RDLAM_PROBE_ARM
	        BAACC_RES_PREV=BA_SE_RES
	        BAACC_RES2_PREV=BA_SE_RES2
	        BAACC_COL_PREV(1:ND)=COL_RES(1:ND)
	      END IF
	    ELSE
	      BA_SNAPSHOT_MISSING=.TRUE.
	      WRITE(LUER,*)
	1      'BA_RES_ACC: snapshot alloc failed; acceptance disabled'
	    END IF
	  END IF
	  END IF
	END IF
!
	CALL SET_CASE_UP(SCALE_OPT,IONE,IZERO)
	IF(SCALE_OPT(1:5) .NE. 'LOCAL' .AND. SCALE_OPT(1:4) .NE. 'NONE'
	1   .AND. SCALE_OPT(1:6) .NE. 'GLOBAL'
	1   .AND. SCALE_OPT(1:5) .NE. 'MAJOR')THEN
	  SCALE_OPT='MAJOR'
	  WRITE(LUER,*)'Warning - Invalid scale option in SOLVEBA',
	1          ' MAJOR scaling assumed'
	END IF
!
! edited 29-Nov-2026: section banner via ITER_LOG_FMT_MOD at
! CONV_DIAG_LVL>=1; level 0 prints nothing from this routine except
! the exception records (rejections, rollbacks, warnings).
!
	IF(CONV_DIAG_LVL .GE. 1)
	1    CALL ILF_SECTION(LUER,'SOLVEBA POPULATION UPDATE')
!
! Solve for the perturbations. ND: The scaling of BA is now done within
! CMF_BLKBAND.
!
	IF(METH_SOL(1:4) .EQ. 'DIAG' .OR. METH_SOL(1:3) .EQ. 'TRI')THEN
	  CALL TUNE(IONE,'BLKBAND')
!
! Perform the solution for depth L. The IONE refers to DIAG_INDX, NUM_BNDS,
! and ND respectively.
!
	    LOC_WR_BA_INV=WR_BA_INV
	    IF(LAMBDA_IT)LOC_WR_BA_INV=.FALSE.
	    CALL CMF_BLKBAND_V3(STEQ,POPS,METH_SOL,SUCCESS,
	1              DIAG_INDX,NT,NION,NUM_BNDS,ND,
	1              BA_COMPUTED,LOC_WR_BA_INV,WR_PRT_INV)
!
! edited 30-Sep-2026: record the linear-solve path --
! newmat=F with wrinv=T means the correction came from a stored
! inverse applied to a new residual, i.e. a stale Jacobian. That
! distinction decides whether the large corrections are a matrix
! problem or a genuine Newton overshoot.
!
	    IF(CONV_DIAG_LVL .GE. 2 .AND. (DO_NONMONO_SOB .OR.
	1       DO_NONMONO_KNOP .OR. DO_BA_RES_ACC))THEN
	      CALL ILF_KVB(LUER,' BA-SOLVE:',7,
	1      (/'it    ','lam   ','meth  ','newmat','wrinv ',
	2      'wrprt ','ok    '/),
	3      (/ILF_VI(MAIN_COUNTER),ILF_VL(LAMBDA_IT),
	4      ILF_VS(TRIM(METH_SOL)),ILF_VL(BA_COMPUTED),
	5      ILF_VL(LOC_WR_BA_INV),ILF_VL(WR_PRT_INV),
	6      ILF_VL(SUCCESS)/))
	    END IF
	    IF(.NOT. SUCCESS)THEN
	      WRITE(LUER,*)'Error in CMF_BLKBAND_V3 - shutting code down'
	      STOP
	    END IF
!
! Finite check on the fresh solve output: an Inf/NaN correction applied
! to POPS poisons the whole depth silently -- the sob_nonloc crash was
! an all-NaN STEQ(:,11) column reaching SCRTEMP, then GFF_VEC indexing
! with INT(NaN).  Stop with the culprit location instead of letting the
! NaN sail through the scale guards (every .GT./.LT. test fails on NaN).
!
	    NFIN=0
	    DO J=1,ND
	      DO I=1,NT
	        IF(.NOT. (ABS(STEQ(I,J)) .LE. HUGE(1.0_LDP)))THEN
	          NFIN=NFIN+1
	          IF(NFIN .EQ. 1)THEN
	            IFIN=I
	            JFIN=J
	            VFIN=STEQ(I,J)
	          END IF
	        END IF
	      END DO
	    END DO
	    IF(NFIN .GT. 0)THEN
	      CALL ILF_KVB(LUER,' SOLVEBA: non-finite STEQ output',5,
	1      (/'it   ','level','depth','STEQ ','nbad '/),
	2      (/ILF_VI(MAIN_COUNTER),ILF_VI(IFIN),ILF_VI(JFIN),
	3      ILF_VR(VFIN,6),ILF_VI(NFIN)/))
	      STOP 'SOLVEBA: non-finite STEQ'
	    END IF
!
	  CALL TUNE(ITWO,'BLKBAND')
!
	ELSE
	  WRITE(LUER,*)'Error - invalid solution method in SOLVEBA'
	  WRITE(LUER,*)'Solution method is ',METH_SOL
	  STOP
	END IF
!
! This is done to prevent corrections at depth 2 setting the nature of future iterations.
!
	IF(SET_POPS_D2_EQ_D1 .AND. .NOT. LAMBDA_IT)THEN
	  STEQ(:,2)=0.0_LDP
	END IF
!
! BA trust-region bound (VADAT BA_TRUST, only with DO_BA_RES_ACC).
! STEQ now holds the correction; a depth whose requested change
! exceeds the current radius BA_TRUST_CUR has a linearization that
! is invalid there (observed pathology: ~1e12 entries from a stale
! stored inverse). Zeroing the whole column keeps that depth at
! its previous populations instead of applying a scaled version
! of a garbage direction; valid depths still take their
! corrections. BA_TRUST_CUR halves on each rejected step and
! recovers 1.25x per accepted step, up to BA_TRUST.
!
!
! edited 08-Nov-2026: snapshot the demanded corrections into
! STEQ_RAW before the trust/mask block below zeroes over-trust,
! rolled-back and non-finite columns. The RUNAWAY census reads
! STEQ_RAW so it still reports the channels whose demand was large
! enough to trip the cap -- exactly the runaway population the
! census exists to name (H1). STEQ itself is left untouched; only
! the diagnostic copy is taken. Runs on LAMBDA and BA calls alike.
!
!
! edited 09-Nov-2026: STEQ_RAW is now taken unconditionally, not
! only under POP_RUNAWAY_DEM. The convergence-facing demand metrics
! below read STEQ_RAW so a correction suppressed or clipped by a
! safeguard (floor mask, quarantine, POP_TRACE_MAXFAC, trust) can
! never make an unsatisfied equation look converged; STEQ alone is
! reserved for the applied update returned to the caller.
!
	IF(.NOT. ALLOCATED(STEQ_RAW))THEN
	  ALLOCATE(STEQ_RAW(NT,ND),STAT=IOS)
	  IF(IOS .EQ. 0)STEQ_RAW=STEQ
	ELSE IF(SIZE(STEQ_RAW,1) .NE. NT .OR. SIZE(STEQ_RAW,2) .NE. ND)THEN
	  DEALLOCATE(STEQ_RAW)
	  ALLOCATE(STEQ_RAW(NT,ND),STAT=IOS)
	  IF(IOS .EQ. 0)STEQ_RAW=STEQ
	ELSE
	  STEQ_RAW=STEQ
	END IF
!
	STEQ_MASKED_MAX=0.0_LDP
	L_ANY_MASK=.FALSE.
!
! edited 09-Nov-2026: [POP_MASK_FLOOR] unified floor-level
! handler. Runs on EVERY call here -- after the band solve and the
! STEQ_RAW snapshot, before the resacc trust/mask block and before
! the demand scans -- so floor-pinned levels are masked consistently
! on LAMBDA and BA calls alike. The previous form sat inside
! DO_BA_RES_ACC .AND. .NOT. LAMBDA_IT and never fired on the KNOP
! stall, which is all LAMBDA calls. POP_FLOOR_STEP owns the mask,
! the masked-demand accounting (BA_MASK_*) and the recovery-probe
! streak; it self-guards on POP_MASK_FLOOR>0. On the BA path the
! mask still lands before the trust test, so a floor level cannot
! trip the all-or-nothing column mask; on LAMBDA it lands before
! the EXM/EXR/MAXCH scans.
!
	CALL POP_FLOOR_STEP()
!
! Masked-demand report (edited 09-Nov-2026): name the largest
! suppressed floor-level residual every call so a masked equation
! is never silent in OUTGEN. BA_MASK_* is reset inside
! POP_FLOOR_STEP even when the mask is off.
!
	IF(BA_MASK_N .GT. 0 .AND. CONV_DIAG_LVL .GE. 1)THEN
	  WRITE(LUER,'(A,I6,A,A,A,I4,A,ES12.4)')
	1    'POP_MASK: suppressed ',BA_MASK_N,
	2    ' floor-level corrections; largest ',
	3    TRIM(EQ_DESC(BA_MASK_J)),' @d',BA_MASK_I,
	4    '  dem%= ',100.0_LDP*BA_MASK_MAX
	END IF
!
! edited 27-Nov-2026: [POP_TRACE_MAXFAC] Item-2 per-row
! correction cap, moved out of the DO_BA_RES_ACC .AND.
! .NOT. LAMBDA_IT block (checklist WP-7a) so it runs on EVERY
! call, exactly as POP_FLOOR_STEP above does -- on the KNOP
! stall the calls are all-LAMBDA and the cap never fired. The
! resacc trust test quarantines a whole depth column when its
! largest |STEQ| exceeds BA_TRUST_CUR, so a single runaway
! trace level freezes every population at that depth. This
! clamps each level row's demanded fractional correction to
! POP_TRACE_MAXFAC first (sign preserved), so the offending
! row still moves -- bounded -- while the rest of the column
! is free to update and no longer trips the all-or-nothing
! column mask. Level rows J=1..NT-2 only; ED/T rows are
! untouched. 0 disables. STEQ_RAW above already holds the
! pre-clamp demand, so the raw channels keep it visible.
!
	IF(POP_TRACE_MAXFAC .GT. 0.0_LDP)THEN
	  DO I=1,ND
	    DO J=1,NT-2
	      IF(ABS(STEQ(J,I)) .GT. POP_TRACE_MAXFAC)THEN
	        STEQ(J,I)=SIGN(POP_TRACE_MAXFAC,STEQ(J,I))
	      END IF
	    END DO
	  END DO
	END IF
!
	IF(DO_BA_RES_ACC .AND. .NOT. LAMBDA_IT)THEN
	  COUNT(2)=0
	  COUNT(3)=0
	  COUNT(4)=0
	  LMASK_OK=.FALSE.
	  IF(ALLOCATED(BA_RBK_MASK))THEN
	    IF(SIZE(BA_RBK_MASK) .EQ. ND)LMASK_OK=.TRUE.
	  END IF
	  DO I=1,ND
!
! edited 07-Oct-2026: per-equation quarantine
! ([DO_BA_QUAR]). Parked equations are suppressed FIRST, before
! the trust test, so a parked variable's saturated demand can no
! longer zero the whole column. Suppression applies on non-LAMBDA
! solves only: LAMBDA calls still update the level, so a parked
! variable keeps contracting under fixed-point iteration. The
! suppressed demand is accumulated in STEQ_QMAX for the BA13-TRACE
! report but is deliberately kept out of MAXCH -- parking declares
! the equation out of play for the demand metric, and its
! Lambda-call correction still counts there.
!
	    IF(LQUAR_OK)THEN
	      DO J=1,NT-2
	        IF(BA_QUAR_MASK(J,I))THEN
	          STEQ_QMAX=MAX(STEQ_QMAX,ABS(STEQ(J,I)))
	          STEQ(J,I)=0.0_LDP
	        END IF
	      END DO
	    END IF
!
! Removed 27-Nov-2026 (WP-7a): the POP_TRACE_MAXFAC per-row cap
! moved ahead of this block so it also fires on LAMBDA calls; the
! clamp is now unconditional, next to POP_FLOOR_STEP.
!
! Masked (rolled-back) columns are held at their restored
! populations this call: their fresh STEQ was linearized at the
! rejected populations and must not be applied. The pre-mask
! demand is recorded so it can stay visible in MAXCH below.
!
! Bug fix (still gated on DO_BA_RES_ACC like the rest of this block):
! a non-finite STEQ entry means the solve produced a bad block -
! e.g. a singular depth block under the banded (NUM_BNDS=3) solve
! smearing one failed column across neighbors. IEEE comparisons
! make the MAXVAL trust test skip NaN, so without this check the
! column applied unbounded and NaN'd the whole population update
! (TRI crash: gff.f bounds fault downstream in comp_opac).
! Zeroing the column is the same recovery the over-trust path uses:
! the depth keeps its previous populations this call.
	    IF(.NOT. ALL(IEEE_IS_FINITE(STEQ(1:NT,I))))THEN
	      STEQ(:,I)=0.0_LDP
	      L_ANY_MASK=.TRUE.
	      COUNT(4)=COUNT(4)+1
	    ELSE IF(LMASK_OK .AND. BA_RBK_MASK(I))THEN
	      STEQ_MASKED_MAX=MAX(STEQ_MASKED_MAX,
	1        MAXVAL(ABS(STEQ(1:NT,I))))
	      STEQ(:,I)=0.0_LDP
	      L_ANY_MASK=.TRUE.
	      COUNT(3)=COUNT(3)+1
	    ELSE IF(MAXVAL(ABS(STEQ(1:NT,I))) .GT. BA_TRUST_CUR)THEN
	      STEQ_MASKED_MAX=MAX(STEQ_MASKED_MAX,
	1        MAXVAL(ABS(STEQ(1:NT,I))))
!
! edited 07-Oct-2026: an over-trust column is still
! zeroed -- this call's direction was solved jointly and cannot be
! partially trusted -- but under [DO_BA_QUAR] the population
! variables carrying the over-trust demand are parked so the next
! armed solve can move the rest of the column. On the 2.82d
! SOB run ~60 of 76 columns were being zeroed each armed solve
! because one equation per column demanded annihilation.
!
	      IF(LQUAR_OK .AND. BA_QUAR_COUNT .LT. BA_QUAR_MAX)THEN
	        DO J=1,NT-2
	          IF(ABS(STEQ(J,I)) .GT. BA_TRUST_CUR .AND.
	1            .NOT. BA_QUAR_MASK(J,I))THEN
	            BA_QUAR_MASK(J,I)=.TRUE.
	            BA_QUAR_COUNT=BA_QUAR_COUNT+1
	            NQUAR_NEW=NQUAR_NEW+1
	            IF(CONV_DIAG_LVL .GE. 2)
	1              WRITE(LUER,'(A,I6,A,I4,2A)')
	2              'BA_RES_ACC: over-trust demand quarantines eqn'//
	3              ' (var,depth)',J,' @',I,'  ',TRIM(EQ_DESC(J))
	            IF(BA_QUAR_COUNT .GE. BA_QUAR_MAX)EXIT
	          END IF
	        END DO
	      END IF
	      STEQ(:,I)=0.0_LDP
	      L_ANY_MASK=.TRUE.
	      COUNT(2)=COUNT(2)+1
	    END IF
	  END DO
	  IF(LQUAR_OK .AND. (NQUAR_NEW .NE. 0 .OR.
	1     STEQ_QMAX .GT. 0.0_LDP))THEN
	    WRITE(LUER,'(A,I5,A,I4,A,ES12.4)')
	1    'BA_RES_ACC: quarantined eqns (total/new):',BA_QUAR_COUNT,
	2    '/',NQUAR_NEW,'   max parked |STEQ|:',STEQ_QMAX
	  END IF
	  IF(COUNT(2) .NE. 0)THEN
	    WRITE(LUER,'(A,I6,A,ES12.4)')
	1      'BA_RES_ACC: zeroed ',COUNT(2),
	2      ' depth corrections with |STEQ|>',BA_TRUST_CUR
	  END IF
	  IF(COUNT(3) .NE. 0)THEN
	    WRITE(LUER,'(A,I6,A)')
	1      'BA_RES_ACC: masked ',COUNT(3),
	2      ' rolled-back depth corrections'
	  END IF
	  IF(COUNT(4) .NE. 0)THEN
	    WRITE(LUER,'(A,I6,A)')
	1      'BA_RES_ACC: zeroed ',COUNT(4),
	2      ' depth corrections with non-finite STEQ (solve fault)'
	  END IF
	END IF
!
! edited 13-Oct-2026: a partially rejected rdlam probe is
! adjudicated on a LAMBDA call, so the .NOT. LAMBDA_IT block above is
! skipped and its mask-zeroing never runs. The restored columns must
! still be held here: the Lambda correction at a masked column was
! solved against the rejected populations and would move the restored
! state along a stale direction. Zero it for the same reason the
! non-LAMBDA block does; the demand is not recorded in
! STEQ_MASKED_MAX because it was measured at the rejected state.
! Gated on BA_PART_THIS, not just the mask: the NFAIL loop also marks
! columns on a soft-rejected ordinary armed step where no rollback
! happened, and holding those (unrestored) columns would discard a
! valid Lambda correction.
!
	IF(DO_BA_RES_ACC .AND. LAMBDA_IT .AND. BA_PART_THIS)THEN
	  LMASK_OK=.FALSE.
	  IF(ALLOCATED(BA_RBK_MASK))THEN
	    IF(SIZE(BA_RBK_MASK) .EQ. ND)LMASK_OK=.TRUE.
	  END IF
	  IF(LMASK_OK)THEN
	    COUNT(3)=0
	    DO I=1,ND
	      IF(BA_RBK_MASK(I))THEN
	        STEQ(:,I)=0.0_LDP
	        L_ANY_MASK=.TRUE.
	        COUNT(3)=COUNT(3)+1
	      END IF
	    END DO
	    IF(COUNT(3) .NE. 0)THEN
	      WRITE(LUER,'(A,I6,A)')
	1        'BA_RES_ACC: masked ',COUNT(3),
	2        ' rolled-back depth corrections'
	    END IF
	  END IF
	END IF
!
! 
!
! Lambda iterations (for Ne fixed) should generally have corrections < unity.
! Due to instabilities, large -ve corrections can sometimes arrise. This
! limits these corrections, and potentilly wil help facilitate convergence.
!
	IF(LAMBDA_IT .AND. LAM_SCALE_OPT(1:5) .EQ. 'LIMIT')THEN
	  COUNT(1)=0
	  DO I=1,ND
	    DO J=1,NT-1
	      IF(STEQ(J,I) .GT. 1.1_LDP)THEN
	        STEQ(J,I)=0.999_LDP
	        COUNT(1)=COUNT(1)+1
	      END IF
	    END DO
	  END DO
	  IF(COUNT(1) .NE. 0)
	1   WRITE(LUER,*)'Warning -- using  LIMIT option for LAMBDA iteration in SOLVEBA_V13.f'
	END IF
!
! edited 21-Oct-2026: LAMBDA-phase quarantine extension
! ([DO_BA_QUAR] -- inert without DO_BA_RES_ACC as before). During
! population preconditioning every call is a LAMBDA step, so the
! reject-path parking above never runs -- on a
! handful of ill-conditioned rows demanded +1E15..+1E72% every call,
! churning at the +MAX_LAM clamp and pinning MAXCH so the
! GS_PRECOND gate could never open. A row still beyond BA_LQ_DEM
! percent after BA_LQ_PAT consecutive LAMBDA calls is degenerate:
! the level's SE target moves faster than the applied clamp can
! chase it. Park it like a BA-path offender; its correction is
! suppressed (zeroed) so it can no longer churn or drive the
! per-depth MAJOR scale. Floor-level rows are already exempt from
! the demand metric and are not counted. Held calls are skipped:
! their STEQ was solved against restored populations and is not a
! committed demand. Legitimately underpopulated levels fall
! through the band in a call or two (each applied step is capped
! near a factor MAX_LAM), so the persistence test does not catch
! them. Parking is reported loudly and bounded by BA_QUAR_MAX.
!
	IF(LQUAR_OK .AND. LAMBDA_IT .AND. .NOT. GS_POPS_HELD)THEN
	  IF(ALLOCATED(BA_LQ_HIT))THEN
	    DO I=1,ND
	      DO J=1,NT-2
	        IF(BA_QUAR_MASK(J,I))CYCLE
	        IF(BA_DEM_PFLOOR .GT. 0.0_LDP .AND.
	1           POPS(J,I) .LT. BA_DEM_PFLOOR)CYCLE
	        IF(100.0_LDP*ABS(STEQ(J,I)) .GE. BA_LQ_DEM)THEN
	          BA_LQ_HIT(J,I)=BA_LQ_HIT(J,I)+1
	          IF(BA_LQ_HIT(J,I) .GE. BA_LQ_PAT .AND.
	1             BA_QUAR_COUNT .LT. BA_QUAR_MAX)THEN
	            BA_QUAR_MASK(J,I)=.TRUE.
	            BA_QUAR_COUNT=BA_QUAR_COUNT+1
	            NQUAR_NEW=NQUAR_NEW+1
	            WRITE(LUER,'(A,I6,A,I4,3A,ES12.4)')
	1              'BA_QUAR: persistent LAMBDA demand parks eqn'//
	2              ' (var,depth)',J,' @',I,'  ',TRIM(EQ_DESC(J)),
	3              '   demand%=',100.0_LDP*ABS(STEQ(J,I))
	          END IF
	        ELSE
	          BA_LQ_HIT(J,I)=0
	        END IF
	      END DO
	    END DO
	  END IF
	  IF(BA_QUAR_COUNT .GT. 0)THEN
	    STEQ_QMAX=0.0_LDP
	    DO I=1,ND
	      DO J=1,NT-2
	        IF(BA_QUAR_MASK(J,I))THEN
	          STEQ_QMAX=MAX(STEQ_QMAX,ABS(STEQ(J,I)))
	          STEQ(J,I)=0.0_LDP
	        END IF
	      END DO
	    END DO
	    IF(NQUAR_NEW .NE. 0 .OR. STEQ_QMAX .GT. 0.0_LDP)
	1     WRITE(LUER,'(A,I5,A,ES12.4)')
	2       'BA_QUAR: suppressed',BA_QUAR_COUNT,
	3       ' parked eqns on LAMBDA call; max parked demand%=',
	4       100.0_LDP*STEQ_QMAX
	  END IF
	END IF
!
! Determine maximum corrections to the 'population parameters', and output
! summary file:
!
	LU_SUM=7
	CALL GEN_ASCI_OPEN(LU_SUM,'CORRECTION_SUM','UNKNOWN',' ',' ',IZERO,IOS)
	WRITE(LU_SUM,'(A)')' '
	WRITE(LU_SUM,'(A)')' Summary of changes at each depth '
	WRITE(LU_SUM,'(A,I6)')' NT=',NT
	WRITE(LU_SUM,'(A)')' '
! Cumulative demanded-correction counts over ALL NT rows per depth.
! The histogram is deliberately unmasked: gating it on the
! BA_DEM_PFLOOR floor hid that ~99% of rows demanded
! large corrections on the formal KNOP start (Oct-2026).
! The floor still gates the DECREASE/INCREASE scan below, which feeds
! the MAXCH control metric where unsatisfiable floor-level demands
! are noise.
!
	WRITE(LU_SUM,'(3X,A,7(1X,A))')'Depth',' 100.0%','  10.0%','   1.0%',
	1        '   0.1%','  0.01%',' 0.001%','0.0001%'
!
!   STEQ is +ve when the populations are to decrease.
!   STEQ is -ve when the populations are to increase.
!
	DECREASE=0.0_LDP
	IDEC=0
	INCREASE=0.0_LDP
	IINC=0
	JDEC=0
	JINC=0
	STEQ_EXM=0.0_LDP
	IEXM=0
	JEXM=0
	BA_DEM_EXM=0.0_LDP
	BA_TR_ABS=0.0_LDP
	EX_DEC=0.0_LDP
	EX_INC=0.0_LDP
	DO I=1,ND
	  COUNT(:)=0
!
! Removed 17-Oct-2026: the [BA_DEM_RELFRAC] relative demand floor and
! its POPS(J,I).LT.T2 skip below. Relative exemption let hundreds of
! populated-depth trace rows escape the MAXCH metric (SOB :
! ~700/depth >0.1% while MAXCH printed 0.08%).
!
! edited 18-Oct-2026: [BA_EX_RELFRAC] exit-only relative
! floor. T2EX uses the old RELFRAC predicate but feeds only
! EX_DEC/EX_INC, which become BA_EX_MAXCH -- the demand the
! converged-exit gate tests. DECREASE/INCREASE (MAXCH) are
! untouched, so the hidden rows stay in the reported metric and
! their largest demand is exported separately as BA_DEM_EXR.
!
	  T2EX=0.0_LDP
	  IF(BA_EX_RELFRAC .GT. 0.0_LDP)
	1   T2EX=BA_EX_RELFRAC*MAXVAL(POPS(1:NT-2,I))
	  DO J=1,NT
	    T1=1.0E+06_LDP*ABS(STEQ_RAW(J,I))+1.0E-31_LDP		!to ensure non-zero.
	    K=LOG10(T1)+1; K=MIN(7,K)
	    IF(K > 0)COUNT(1:K)=COUNT(1:K)+1
!
! edited 11-Oct-2026: [BA_DEM_PFLOOR] skip floor-level rows
! in the demanded-correction metric. A population already below the
! floor demands relative corrections that carry no physical
! information (its rates/opacities are all negligible), yet an
! unsatisfiable re-fed demand pins MAXCH at the 1E7 sentinel every
! call -- fresh run: CV:1s_4p_1Po at depth 16, n~1E-55, demanded
! decrease 1E7% on every non-LAMBDA call because cascade coupling
! refills it between BA solves. ED/T rows (J=NT-1,NT) are exempt;
! corrections on skipped rows still commit normally.
!
	    IF(BA_DEM_PFLOOR .GT. 0.0_LDP .AND. J .LE. NT-2 .AND.
	1     POPS(J,I) .LT. BA_DEM_PFLOOR)CYCLE
	    IF(STEQ_RAW(J,I) .GT. DECREASE)THEN
	      DECREASE=STEQ_RAW(J,I)
	      IDEC=I
	      JDEC=J
	    ELSE IF(STEQ_RAW(J,I) .LT. INCREASE)THEN
	      INCREASE=STEQ_RAW(J,I)
	      IINC=I
	      JINC=J
	    END IF
	    IF(J .LE. NT-2 .AND. POPS(J,I) .LT. T2EX)CYCLE
	    IF(STEQ_RAW(J,I) .GT. EX_DEC)EX_DEC=STEQ_RAW(J,I)
	    IF(STEQ_RAW(J,I) .LT. EX_INC)EX_INC=STEQ_RAW(J,I)
	  END DO
	  WRITE(LU_SUM,'(8I8)')I,COUNT(7:1:-1)
	END DO
	CLOSE(LU_SUM)
!
! edited 16-Oct-2026: the exempted rows' largest demand is
! exported as BA_DEM_EXM so a floor-hidden correction (e.g. a trace
! species below the relative floor) is still visible in OUTGEN and
! can gate the convergence exit in CMFGEN_SUB. STEQ is fractional;
! the export uses the same percent scale as DECREASE/INCREASE. A
! second scan is cheaper than folding into the masked loop above:
! the exempted set is exactly the rows the two floor tests skipped.
!
	DO I=1,ND
	  DO J=1,NT-2
	    IF(BA_DEM_PFLOOR .GT. 0.0_LDP .AND.
	1       POPS(J,I) .LT. BA_DEM_PFLOOR)THEN
	      IF(ABS(STEQ_RAW(J,I)) .GT. STEQ_EXM)THEN
	        STEQ_EXM=ABS(STEQ_RAW(J,I))
	        IEXM=I
	        JEXM=J
	      END IF
	    END IF
	  END DO
	END DO
	BA_DEM_EXM=100.0_LDP*STEQ_EXM
	IF(JEXM .GT. 0 .AND. CONV_DIAG_LVL .GE. 1)THEN
	  WRITE(LUER,9215)IEXM,BA_DEM_EXM,TRIM(EQ_DESC(JEXM)),
	1   '          --- iteration ',MAIN_COUNTER
	END IF
!
! edited 18-Oct-2026: [BA_EX_RELFRAC] BA_DEM_EXR is the
! largest demand over the rows the exit-only relative floor skips
! (the PFLOOR rows are already covered by BA_DEM_EXM). Exported on
! the same percent scale and printed every call so the demand the
! converged exit hides is never silent.
!
	BA_DEM_EXR=0.0_LDP
	EXR_VAL=0.0_LDP
	IEXR=0
	JEXR=0
	IF(BA_EX_RELFRAC .GT. 0.0_LDP)THEN
	  DO I=1,ND
	    T2EX=BA_EX_RELFRAC*MAXVAL(POPS(1:NT-2,I))
	    DO J=1,NT-2
	      IF(POPS(J,I) .LT. T2EX .AND.
	1        (BA_DEM_PFLOOR .LE. 0.0_LDP .OR.
	2         POPS(J,I) .GE. BA_DEM_PFLOOR))THEN
	        IF(ABS(STEQ_RAW(J,I)) .GT. EXR_VAL)THEN
	          EXR_VAL=ABS(STEQ_RAW(J,I))
	          IEXR=I
	          JEXR=J
	        END IF
	      END IF
	    END DO
	  END DO
	  BA_DEM_EXR=100.0_LDP*EXR_VAL
	  IF(JEXR .GT. 0 .AND. CONV_DIAG_LVL .GE. 1)THEN
	    WRITE(LUER,9217)IEXR,BA_DEM_EXR,TRIM(EQ_DESC(JEXR)),
	1     '      --- iteration ',MAIN_COUNTER
	  END IF
	END IF
9215	FORMAT(' Largest exempted demand at depth ',I4,' is',ES10.2,'%  (',
	1        A,')',A,I4)
9217	FORMAT(' Largest exit-exempted demand at depth ',I4,' is',ES10.2,
	1       '%  (',A,')',A,I4)
9216	FORMAT(' Stage-B trace |dn|/gas at depth ',I4,' is',ES10.2,'  (',
	1        A,')',A,I4)
!
	DECREASE=100.0_LDP*DECREASE
	INCREASE=100.0_LDP*INCREASE
!
! Dominant-demand location for the same-cell LAMBDA churn streak in
! SOLVE_FOR_POPS: the JINC/IINC vs JDEC/IDEC winner on the percent
! scale. Valid on LAMBDA calls too -- the lambda update applies
! STEQ scaled, so the applied argmax tracks the demand argmax.
!
	IF(-INCREASE .GT. DECREASE)THEN
	  BA_ARG_J=JINC;  BA_ARG_I=IINC;  BA_ARG_PCT=-INCREASE
	ELSE
	  BA_ARG_J=JDEC;  BA_ARG_I=IDEC;  BA_ARG_PCT=DECREASE
	END IF
!
! edited 29-Nov-2026: the per-call max-increase/decrease lines print
! at CONV_DIAG_LVL>=1. Exact wording kept -- the slurm tracker and
! check_convergence.py grep 'Maximum % increase/decrease'.
!
	IF(CONV_DIAG_LVL .GE. 1)THEN
	  IF(LAMBDA_IT)THEN
 	    WRITE(LUER,9000)IINC,ABS(INCREASE),'  (LAMBDA)',
	1            '          --- iteration ',MAIN_COUNTER
	    WRITE(LUER,9200)IDEC,DECREASE,'  (LAMBDA)',
	1            '          --- iteration ',MAIN_COUNTER
	  ELSE IF(BA_COMPUTED)THEN
 	    WRITE(LUER,9000)IINC,ABS(INCREASE),'  (BA computed)',
	1            '     --- iteration ',MAIN_COUNTER
	    WRITE(LUER,9200)IDEC,DECREASE,'  (BA computed)',
	1            '     --- iteration ',MAIN_COUNTER
	  ELSE
 	    WRITE(LUER,9000)IINC,ABS(INCREASE),'  (BA not computed)',
	1            ' --- iteration ',MAIN_COUNTER
	    WRITE(LUER,9200)IDEC,DECREASE,'  (BA not computed)',
	1            ' --- iteration ',MAIN_COUNTER
	  END IF
	END IF
9000	FORMAT(' Maximum % increase at depth ',I4,' is',ES10.2,A,A,I4)
9200	FORMAT(' Maximum % decrease at depth ',I4,' is',ES10.2,A,A,I4)
!
! Convert decrease into more useful form. If DECREASE=100, the
! new population value is zero and change is infinite. i.e we
! convert decrease to form 100(old-new)/new. Currently in the form
! 100(old-new)/old [same as INCREASE]. We allow for big decreases -
! limit MAXCH to 1.0D+07 - This value does not halt program execution.
!
	MAXCH=-INCREASE
	IF(DECREASE .LT. 99.999_LDP)THEN
	  DECREASE=100.0_LDP*DECREASE/(100.0_LDP-DECREASE)
	ELSE
	  DECREASE=1.0E+07_LDP
	END IF
	MAXCH=MAX(MAXCH,DECREASE)
!
! edited 04-Oct-2026: a column zeroed by the trust mask
! (or held by the roll-back mask) is a refused correction, not a
! satisfied one -- its demand must stay visible. Without this a
! fully masked step reported MAXCH=0 and tripped the MAXCH<EPS
! converged exit in CMFGEN_SUB (jfnk_hyb stopped at with
! 69/70 columns masked, se_res=1.1E14). MAXCH_APP stays
! post-mask: it correctly reports what was actually applied.
!
	IF(STEQ_MASKED_MAX .GT. 0.0_LDP)THEN
	  MAXCH=MAX(MAXCH,MIN(1.0D+07,1.0D+02*STEQ_MASKED_MAX))
	END IF
!
!Determine the largest set of changes:
!We determine the largest NV increases, and the largest NV decreases.
!
	MAX_INC_VEC=0.0_LDP
	MAX_DEC_VEC=0.0_LDP
	DO J=1,ND
!
! edited 13-Oct-2026: [BA_DEM_PFLOOR] must gate
! this scan too. When DO_LEVEL_CHK is true the NV-th largest STEQ value
! replaces MAXCH below, so floor-level rows skipped by the demand scan
! would still pin the metric whenever they fill all NV slots (the X_SOB
! 40d run: HeI singlet dead levels at depth 73 hold MAXCH ~9% while the
! spectrum is converged). ED/T rows (I>NT-2) stay exempt; the floor
! defaults to 0, which leaves this scan unchanged.
! (17-Oct-2026: the [BA_DEM_RELFRAC] second floor was removed here as
! everywhere -- see the module comment in CONTROL_VARIABLE_MOD.)
!
	  DO I=1,NT
	    IF(BA_DEM_PFLOOR .GT. 0.0_LDP .AND. I .LE. NT-2 .AND.
	1     POPS(I,J) .LT. BA_DEM_PFLOOR)CYCLE
	    T1=STEQ_RAW(I,J)
	    IF(T1 .LE. 0.0_LDP)THEN
	      IF(T1 .LT. MAX_INC_VEC(NV))THEN
	        DO K=NV-1,1,-1
	          IF(T1 .GT. MAX_INC_VEC(K))THEN
	            MAX_INC_VEC(K+2:NV)=MAX_INC_VEC(K+1:NV-1)
	            MAX_INC_VEC(K+1)=T1
	            EXIT
	          END IF
	          IF(K .EQ. 1)THEN
	            MAX_INC_VEC(2:NV)=MAX_INC_VEC(1:NV-1)
	            MAX_INC_VEC(1)=T1
	          END IF
	        END DO
	      END IF
	    ELSE IF(STEQ_RAW(I,J) .GT. 0.0_LDP)THEN
	      IF(T1 .GT. MAX_DEC_VEC(NV))THEN
	        DO K=NV-1,1,-1
	          IF(T1 .LT. MAX_DEC_VEC(K))THEN
	            MAX_DEC_VEC(K+2:NV)=MAX_DEC_VEC(K+1:NV-1)
	            MAX_DEC_VEC(K+1)=T1
	            EXIT
	          END IF
	          IF(K .EQ. 1)THEN
	            MAX_DEC_VEC(2:NV)=MAX_DEC_VEC(1:NV-1)
	            MAX_DEC_VEC(1)=T1
	          END IF
	        END DO
	      END IF
	    END IF
	  END DO
	END DO
!
! DO_LEVEL_CHECL allows us to check for oscillating variables, or a few non-coverging levels.
! If the fast majority of the corrections (in this case all bar 2*NV) are less than 10%,
! we set DO_LEVEL_CHK as TRUE. When DO_LEVEL_CHECK is true we will do the following:
!     (a) Ignore the levels with corrections > 10% when computing scale (MAJOR only)
!     (b) Scale the corrections > 10% down by a factor of 3 (-ve relaxation).
!
	DO_LEVEL_CHK=.FALSE.
!
! edited 12-Oct-2026: a masked column contributes STEQ=0
! here, so a fully masked step satisfies the "<10% nearly everywhere"
! test and line ~1234 overwrites MAXCH with 0 -- discarding the
! STEQ_MASKED_MAX boost above. exited "converged" at
!  this way with refresh delta=3.1E10. Refused demand is not a
! small correction: skip the level check when anything was masked,
! on either the armed or the Lambda mask path.
!
	IF(.NOT. L_ANY_MASK .AND.
	1   MAX_INC_VEC(NV) .GT. -1.0E-01_LDP .AND.
	2   MAX_DEC_VEC(NV) .LT. 1.0E-01_LDP)DO_LEVEL_CHK=.TRUE.
!
! Rather than return the largest change, return the max/min of the NV correction.
!
	IF(DO_LEVEL_CHK)THEN
	  MAXCH=MAX( ABS(MAX_INC_VEC(NV)), MAX_DEC_VEC(NV)/(1.0_LDP-MIN(MAX_DEC_VEC(NV),0.9999_LDP)))
	  MAXCH=100.0_LDP*MAXCH
	END IF
!
! edited 18-Oct-2026: [BA_EX_RELFRAC] the exit demand over
! non-exempted rows, on the same new-population scale as MAXCH. It
! is the raw max (no DO_LEVEL_CHK NV-th-largest reduction), so the
! converged exit is never looser than the reported metric. The
! masked-demand boost is kept: a refused correction is unsatisfied
! demand on either metric. Flag off -> BA_EX_MAXCH=MAXCH and the
! exit is identical to stock.
!
	BA_EX_MAXCH=MAXCH
	IF(BA_EX_RELFRAC .GT. 0.0_LDP)THEN
	  T1=-100.0_LDP*EX_INC
	  IF(EX_DEC .LT. 0.99999_LDP)THEN
	    T2EX=100.0_LDP*EX_DEC/(1.0_LDP-EX_DEC)
	  ELSE
	    T2EX=1.0E+07_LDP
	  END IF
	  BA_EX_MAXCH=MIN(1.0E+07_LDP,MAX(T1,T2EX))
	  IF(STEQ_MASKED_MAX .GT. 0.0_LDP)THEN
	    BA_EX_MAXCH=MAX(BA_EX_MAXCH,
	1      MIN(1.0D+07,1.0D+02*STEQ_MASKED_MAX))
	  END IF
	END IF
!
!
! edited 29-Nov-2026: the 'Maximm' typo is fixed to 'Maximum';
! check_convergence.py / cmfgen_convergence.py accept both
! spellings. The value prints through ILF_ES_TRIM so the exponent
! width cannot drift. The DEC/INC vectors are level-2 trace with
! an index header over their 10 columns.
!
	IF(CONV_DIAG_LVL .GE. 1)
	1    WRITE(6,'(A,1X,A)')'Maximum changes as returned by SOLVEBA_V13 is',
	2    TRIM(ILF_ES_TRIM(MAXCH))
	IF(CONV_DIAG_LVL .GE. 2)THEN
	  WRITE(6,'(10X,10I10)')(K,K=1,10)
	  WRITE(6,'(A,10ES10.2)')' DEC_VEC: ',MAX_DEC_VEC(1:10)
	  WRITE(6,'(A,10ES10.2)')' INC_VEC: ',MAX_INC_VEC(1:10)
	END IF
!
! edited 29-Sep-2026: locate the variable index driving the
! largest corrections. The depth-only print hides whether the same
! population variable oscillates between BA and LAMBDA iterations;
! J=NT is the temperature row. Variable-to-species mapping uses the
! per-ion SE block offsets in MODEL_SPEC/STEQ ordering.
!
! edited 30-Sep-2026: osc=T flags the case where this BA
! iteration's worst increase sits on the same (variable,depth) as the
! previous BA iteration's worst decrease (or vice versa) -- the
! signature of a Newton overshoot bouncing a single level.
!
! edited 06-Oct-2026: the trace now prints as a labelled
! section (----- NAME it ----- header + aligned rows), matching the
! BA_RES_ACC / ITER SUMMARY block style; fields unchanged.
!
! edited 20-Oct-2026: under DO_NONMONO_KNOP the block
! also emits at CONV_DIAG_LVL=1, decimated to every 10th great
! iteration -- the species driving the non-exempted max demand
! stays named without the full level-2 log volume.
!
	IF((CONV_DIAG_LVL .GE. 2 .OR.
	1    (DO_NONMONO_KNOP .AND. CONV_DIAG_LVL .GE. 1 .AND.
	2     MOD(MAIN_COUNTER,10) .EQ. 0)) .AND.
	3    (DO_NONMONO_SOB .OR. DO_NONMONO_KNOP .OR.
	4     DO_BA_RES_ACC))THEN
	  OSC_FL=.FALSE.
	  IF(.NOT. LAMBDA_IT)THEN
	    IF(JINC .EQ. PV_JD .AND. IINC .EQ. PV_ID)OSC_FL=.TRUE.
	    IF(JDEC .EQ. PV_JI .AND. IDEC .EQ. PV_II)OSC_FL=.TRUE.
	    PV_JI=JINC
	    PV_II=IINC
	    PV_JD=JDEC
	    PV_ID=IDEC
	  END IF
	  WRITE(LUER,'(/,A,I5,A)')
	1    ' ------------------------- BA13-TRACE it',
	2    MAIN_COUNTER,' ----------------------------------'
	  WRITE(LUER,'(A,L2,4X,L2)')
	1    '    lambda call / BA computed     :',LAMBDA_IT,BA_COMPUTED
	  WRITE(LUER,'(A,ES10.2,2X,I6,I4,2X,A)')
	1    '    largest increase  % @(J,I)    :',ABS(INCREASE),
	2    JINC,IINC,TRIM(EQ_DESC(JINC))
	  WRITE(LUER,'(A,ES10.2,2X,I6,I4,2X,A)')
	1    '    largest decrease  % @(J,I)    :',DECREASE,
	2    JDEC,IDEC,TRIM(EQ_DESC(JDEC))
	  WRITE(LUER,'(A,L2)')
	1    '    level-check                   :',DO_LEVEL_CHK
	  WRITE(LUER,'(A,I3,3X,I3)')
	1    '    rejects (hard / soft)         :',BA_NREJ,BA_NREJ_SOFT
	  WRITE(LUER,'(A,L2)')
	1    '    same-cell oscillation         :',OSC_FL
	  IF(LQUAR_OK)THEN
	    WRITE(LUER,'(A,I5,2X,ES10.2)')
	1    '    quarantined eqns / |STEQ|     :',BA_QUAR_COUNT,
	2    STEQ_QMAX
	  END IF
	END IF
!
!
!**********************************************************************************
!**********************************************************************************
!
! Adjust scale parameter so that the biggest decrease in any variable
! (except T) is a factor of 20, the biggest increase is a factor of CHANGE_LIM.
! T is limited to a maximum change of 20% . Three options are used.
! In case I (LOCAL), the changes are scaled local according to the largest
! single change. In case II (NONE) no scaling is done - the changes for EACH
! variable are limited to the values given above. Case III (MAJOR) is a
! combination of LOCAL and NONE scaling. We use NONE scaling for species
! whose population is significantly less then the Electron density. In case IV
! (GLOBAL), the biggest change at any depth is used to scale all changes.
! This option is probaly obsolete.
!
!**********************************************************************************
!**********************************************************************************

	IF(CHANGE_LIM .LE. 1.0_LDP)THEN
          WRITE(LUER,'(A,1PE12.4)')' Error in SOLVEBA_V13'
          WRITE(LUER,'(A,1PE12.4)')' Maximum change for normal iteration must be > 1.'
	  STOP
	END IF
	BIG_LIM=(CHANGE_LIM-1.0_LDP)/CHANGE_LIM
!	LIT_LIM=-CHANGE_LIM
	LIT_LIM=1.0_LDP-CHANGE_LIM
	MINSCALE=1.0_LDP
	ALLOCATE(POPS_OLD(NT,ND),STAT=IOS)
	IF(IOS .NE. 0)THEN
	  WRITE(LUER,*)'Warning - POPS_OLD alloc failed in SOLVEBA_V13;'
	1    ,' MAXCH_APP will fall back to raw MAXCH'
	END IF
	IF(ALLOCATED(POPS_OLD))POPS_OLD(1:NT,1:ND)=POPS(1:NT,1:ND)
	IF(SCALE_OPT(1:5) .EQ. 'LOCAL')THEN
	  DO I=1,ND
	    T1=BIG_LIM			!Prevents division by zero and insures
	    T2=LIT_LIM 			!SCALE=1 if small changes.
	    DO J=1,NT-1
	      T1=MAX(T1,STEQ(J,I))   	!Note + means decrease
	      T2=MIN(T2,STEQ(J,I))      !Note - means increase
	    END DO
	    SCALE=MIN( BIG_LIM/T1, LIT_LIM/T2 )
!
! Limit the change in T to a maximum of MAX_dT_COR, and ensure T > T_MIN.
!
	    T3=MAX( MAX_dT_COR,ABS(STEQ(NT,I)) )
	    SCALE=MIN( MAX_dT_COR/T3,SCALE )
	    IF(STEQ(NT,I) .NE. 0 .AND. POPS(NT,I) .GT. T_MIN .AND.
	1                      POPS(NT,I)*(1.0_LDP-STEQ(NT,I)*SCALE) .LT. T_MIN)THEN
	      SCALE=(1.0_LDP-T_MIN/POPS(NT,I))/STEQ(NT,I)
	    END IF
!
	    DO J=1,NT
	      POPS(J,I)=POPS(J,I)*(1.0_LDP-STEQ(J,I)*SCALE)
	    END DO
	    MINSCALE=MIN(SCALE,MINSCALE)
	  END DO
	  IF(CONV_DIAG_LVL .GE. 1)
	1    WRITE(LUER,'(A,1PE12.4)')
	2    ' The local minimum value of scale is:',MINSCALE
!
!
	ELSE IF(SCALE_OPT(1:4) .EQ. 'NONE')THEN
	  DO I=1,ND
	    DO J=1,NT-1
	      IF(STEQ(J,I) .GT. BIG_LIM)THEN
	        POPS(J,I)=POPS(J,I)*(1.0_LDP-BIG_LIM)
	        MINSCALE=MIN( BIG_LIM/STEQ(J,I),MINSCALE )
	      ELSE IF(STEQ(J,I) .LT. LIT_LIM)THEN
	        POPS(J,I)=POPS(J,I)*(1.0_LDP-LIT_LIM)
	        MINSCALE=MIN( LIT_LIM/STEQ(J,I),MINSCALE )
	      ELSE
	        POPS(J,I)=POPS(J,I)*(1.0_LDP-STEQ(J,I))
	      END IF
	    END DO
	    IF(POPS(NT,I) .LT. T_MIN)POPS(NT,I)=T_MIN
!
! Limit T to a 20% change if it is a variable.
!
	    SCALE=0.2_LDP/MAX( 0.2_LDP,ABS(STEQ(NT,I)) )
	    POPS(NT,I)=POPS(NT,I)*(1.0_LDP-STEQ(NT,I)*SCALE)
	    MINSCALE=MIN(SCALE,MINSCALE)
	  END DO
!
	  IF(CONV_DIAG_LVL .GE. 1)
	1    WRITE(LUER,'(A,1PE12.4)')
	2    ' The minimum value of scale for all species is:',MINSCALE
!
!
	ELSE IF(SCALE_OPT(1:5) .EQ. 'MAJOR')THEN
	  CALL FIDDLE_POP_CORRECTIONS_V2(POPS,STEQ,T_MIN,CHANGE_LIM,MAX_dT_COR,
	1        SCALE_OPT,LAMBDA_IT,LU_SUM,NT,ND)
!
!
	ELSE			!Global Scaling !
	  T1=BIG_LIM		!Prevents division by zero and insures
	  T2=LIT_LIM   		!SCALE=1 if small changes.
	  DO I=1,ND
	    DO J=1,NT-1
	      T1=MAX(STEQ(J,I),T1)			!Note + means decrease
	      T2=MIN(STEQ(J,I),T2) 			!Note - means increase
	    END DO
	  END DO
	  SCALE=MIN( BIG_LIM/T1, LIT_LIM/T2)
	  DO I=1,ND
	    IF(STEQ(NT,I) .NE. 0 .AND. POPS(NT,I) .GT. T_MIN .AND.
	1                      POPS(NT,I)*(1.0_LDP-STEQ(NT,I)*SCALE) .LT. T_MIN)THEN
	        SCALE=(1.0_LDP-T_MIN/POPS(NT,I))/STEQ(NT,I)
	    END IF
	  END DO
!
! Limit the change in T to a maximum of MAX_dT_COR.
!
! Upstream bug fix (not flag-gated): the loop used to overwrite T3 at
! each depth, so the T bound was enforced only against the last
! depth STEQ(NT,ND). T3 must accumulate the maximum T correction
! over the whole atmosphere. Only the SCALE_OPT='GLOBAL' branch is
! affected -- LOCAL, NONE and MAJOR are unchanged.
! Edited, 19-Oct-2026: the hardcoded 0.2 cap replaced by
! MAX_dT_COR, matching the LOCAL and MAJOR branches; identical
! behaviour at the default MAX_dT_COR=0.2.
!
	  T3=MAX_dT_COR
	  DO I=1,ND
	    T3=MAX( T3,ABS(STEQ(NT,I)) )
	  END DO
	  SCALE=MIN( MAX_dT_COR/T3,SCALE )
	  IF(CONV_DIAG_LVL .GE. 1)
	1    WRITE(LUER,'(A,1PE12.4)')' The value of scale is:',SCALE
!
! Update the population levels (and the temperature) .
!
	  DO I=1,ND
	    DO J=1,NT
	      POPS(J,I)=POPS(J,I)*(1.0_LDP-STEQ(J,I)*SCALE)
	    END DO
	  END DO
	END IF
!
	IF(SET_POPS_D2_EQ_D1 .AND. .NOT. LAMBDA_IT)THEN
	  POPS(:,2)=POPS(:,1)*POP_ATOM(2)/POP_ATOM(1)
	END IF
!
! This adjust populations to their LTE values. This is only done if LTE_MODEL
! is set to TRUE, which is ascertained in SET_POPS_TO_LTE.
!
	IF(LTE_MODEL)CALL SET_POPS_TO_PURE_LTE(POPS,NT,ND)
!
! edited 16-Oct-2026: Stage-B trace polish. When
! BA_TRACE_PHASE is armed by CMFGEN_SUB (majors converged, trace
! deltas still above BA_TR_ABSMAX) the committed update is restricted
! to the BA_DEM-floor-exempted rows; majors, ED and T are restored
! from POPS_OLD. Trace species are one-way coupled -- they absorb
! and emit but do not feed back on J/ED/T at their populations -- so
! solving them at a fixed major/field state is the lower triangle of
! the block-triangular system and cannot oscillate against the
! majors. Armed only when a floor is set (otherwise the mask is
! empty and every row is a major); LAMBDA calls are exempt.
! (17-Oct-2026: BA_DEM_RELFRAC removed -- the mask is now PFLOOR-only.)
!
	IF(BA_TRACE_PHASE .AND. .NOT. LAMBDA_IT .AND.
	1   ALLOCATED(POPS_OLD) .AND.
	2   BA_DEM_PFLOOR .GT. 0.0_LDP)THEN
	  DO I=1,ND
	    DO J=1,NT-2
	      IF(POPS_OLD(J,I) .GE. BA_DEM_PFLOOR)POPS(J,I)=POPS_OLD(J,I)
	    END DO
	    POPS(NT-1,I)=POPS_OLD(NT-1,I)
	    POPS(NT,I)=POPS_OLD(NT,I)
	  END DO
	  WRITE(LUER,'(A,I4)')
	1  ' Stage-B trace polish: majors/T/ED held --- iteration ',
	2  MAIN_COUNTER
	END IF
!
! edited 29-Sep-2026: report the maximum population change
! actually committed after FIDDLE_POP_CORRECTIONS_V2 / scale limits.
! The raw STEQ-based MAXCH can be 1.0E+7 for a pre-limit decrease that
! leaves the population at a finite floor; using the committed change
! for the KNOP mode decision prevents a raw sentinel from forcing a
! Lambda step after the update was already safely capped. Computed for
! all paths so the argument is always defined; if the POPS_OLD
! allocation failed, MAXCH_APP falls back to the raw MAXCH.
!
! A population driven non-positive is the worst committed change
! possible and must register as the 1.0E+7 sentinel, not be skipped.
! An increase from a non-positive old value is unbounded -- likewise
! sentinel. Increases are capped at 1.0E+7 for consistency with the
! raw metric: the committed ratio can exceed it when a post-scale
! overwrite (LTE_MODEL, D2_EQ_D1) or a tiny POPS_OLD inflates the
! ratio beyond what the scale limits imply.
!
! Unlike raw MAXCH this is a strict max over all variables -- the
! DO_LEVEL_CHK NV-th-largest reduction is not applied, so near
! convergence MAXCH_APP can read above MAXCH. That direction is
! conservative (later Lambda exit, more BA recomputes), which suits
! the KNOP path it was built for.
!
	MAXCH_APP=MAXCH
	IF(ALLOCATED(POPS_OLD))THEN
	  INCREASE=0.0_LDP
	  DECREASE=0.0_LDP
	  DO I=1,ND
	    DO J=1,NT
!
! edited 11-Oct-2026: same [BA_DEM_PFLOOR] exemption as the
! demand scan above -- a committed change on a floor-level row is
! equally uninformative for the mode decision. (17-Oct-2026: the
! [BA_DEM_RELFRAC] POPS_OLD.LT.T2 skip was removed with the key.)
!
	      IF(BA_DEM_PFLOOR .GT. 0.0_LDP .AND. J .LE. NT-2 .AND.
	1     POPS_OLD(J,I) .LT. BA_DEM_PFLOOR)CYCLE
	      IF(POPS_OLD(J,I) .LE. 0.0_LDP)THEN
	        IF(POPS(J,I) .GT. 0.0_LDP)INCREASE=1.0E+07_LDP
	      ELSE IF(POPS(J,I) .LE. 0.0_LDP)THEN
	        DECREASE=1.0E+02_LDP
	      ELSE
	        T1=1.0_LDP-POPS(J,I)/POPS_OLD(J,I)
	        IF(T1 .GT. 0.0_LDP)THEN
	          DECREASE=MAX(DECREASE,100.0_LDP*T1)
	        ELSE IF(T1 .LT. 0.0_LDP)THEN
	          INCREASE=MAX(INCREASE,MIN(1.0E+07_LDP,-100.0_LDP*T1))
	        END IF
	      END IF
	    END DO
	  END DO
	  MAXCH_APP=INCREASE
	  IF(DECREASE .LT. 99.999_LDP)THEN
	    DECREASE=100.0_LDP*DECREASE/(100.0_LDP-DECREASE)
	  ELSE
	    DECREASE=1.0E+07_LDP
	  END IF
	  MAXCH_APP=MIN(1.0E+07_LDP,MAX(MAXCH_APP,DECREASE))
!
! edited 15-Oct-2026: [BA_MAXCH_FAIL] (default 1.0D30 =
! off) same-call rejection of a committed non-LAMBDA step. The
! scale limits bound each correction but never refuse the update,
! and residual acceptance (DO_BA_RES_ACC) can only judge it next
! call -- a run with resacc off has no path that vetoes a committed
! update before the wrecked populations feed the next FG/MOM work.
! When the committed change exceeds BA_MAXCH_FAIL, or any population
! came out non-finite, restore the pre-step POPS_OLD and raise
! BA_STEP_REJECTED: SOLVE_FOR_POPS forces a BA recompute and demotes
! through the existing BA_REJ_THIS path, so no new machinery is
! needed downstream. No lagged-field rollback is required because
! nothing between the commit above and this point has consumed the
! rejected populations. MAXCH keeps the 1.5E5 sentinel used by the
! resacc reject so the step stays above the 1.0E5 stay-in-LAMBDA
! guard; .NOT.(X .LE. Y) also catches a NaN MAXCH_APP, which a
! direct .GT. test would miss. Inert at the default; LAMBDA calls
! are exempt (the Lambda map owns its own convergence behaviour).
!
	  IF(BA_MAXCH_FAIL .LT. 1.0E+29_LDP .AND. .NOT. LAMBDA_IT)THEN
	    T1=0.0_LDP
	    DO I=1,ND
	      DO J=1,NT
	        IF(POPS(J,I) .NE. POPS(J,I) .OR.
	1           ABS(POPS(J,I)) .GT. HUGE(1.0_LDP))T1=1.0_LDP
	      END DO
	    END DO
	    IF(T1 .GT. 0.0_LDP .OR.
	1       .NOT. (MAXCH_APP .LE. BA_MAXCH_FAIL))THEN
	      WRITE(LUER,'(A,I5,A,ES12.4,A,ES12.4)')
	1      ' BA_MAXCH_FAIL: rejecting committed step at it',
	2      MAIN_COUNTER,' -- committed max change',MAXCH_APP,
	3      ' vs limit',BA_MAXCH_FAIL
	      POPS(1:NT,1:ND)=POPS_OLD(1:NT,1:ND)
	      BA_STEP_REJECTED=.TRUE.
	      MAXCH=1.5E+05_LDP
	      MAXCH_APP=MAXCH
	    END IF
	  END IF
!
! edited 16-Oct-2026: BA_TR_ABS -- the absolute
! committed change on the floor-exempted (trace) rows, normalized by
! POP_ATOM. Relative change is meaningless across ~50 decades of
! population: 100% of 1E-55 carries no information, while a few
! percent on 1E-5 matters. Reported every call so Stage-B polish
! progress (and hidden trace motion before it) is visible; it is
! diagnostic only and does not gate MAXCH. Runs on the final
! committed state, so a rejected step reads 0.
!
	  ITRC=0
	  JTRC=0
	  DO I=1,ND
	    DO J=1,NT-2
	      IF(POPS_OLD(J,I) .GE. BA_DEM_PFLOOR)CYCLE
	      T1=ABS(POPS(J,I)-POPS_OLD(J,I))/
	1         MAX(POP_ATOM(I),1.0E-30_LDP)
	      IF(T1 .GT. BA_TR_ABS)THEN
	        BA_TR_ABS=T1
	        ITRC=I
	        JTRC=J
	      END IF
	    END DO
	  END DO
	  IF(JTRC .GT. 0 .AND. BA_TRACE_PHASE .AND.
	1     CONV_DIAG_LVL .GE. 1)THEN
	    WRITE(LUER,9216)ITRC,BA_TR_ABS,TRIM(EQ_DESC(JTRC)),
	1   '          --- iteration ',MAIN_COUNTER
	  END IF
!
! edited 08-Nov-2026: [POP_RUNAWAY_DEM] / [POP_RUNAWAY_TOPN]
! Item-1 diagnostic (hypothesis H1). When the largest demanded
! correction on a level/conservation row reaches POP_RUNAWAY_DEM
! percent, name the top POP_RUNAWAY_TOPN (equation,depth) channels.
! STEQ_RAW(J,I) is the demanded fractional correction (+ve =
! decrease) snapshotted after the band solve but BEFORE the
! trust/mask block zeroes over-trust columns, so the runaway depths
! the cap discards are still visible here; POPS vs POPS_OLD gives
! the change actually committed (post scale-limit, post
! BA_TRACE_PHASE hold, post any BA_MAXCH_FAIL restore). The floor
! flag tests the 1E-30 / BA_DEM_PFLOOR population level the JFNK
! audit found hosting the near-null SE columns; cons marks non-level
! conservation rows. Diagnostic only -- reads STEQ_RAW/POPS/POPS_OLD,
! writes OUTGEN, changes nothing. Runs on LAMBDA and BA calls alike.
!
	  IF(POP_RUNAWAY_DEM .GT. 0.0_LDP .AND. ALLOCATED(STEQ_RAW) .AND.
	1     POP_RUNAWAY_TOPN .GT. 0)THEN
	    RW_MAX=0.0_LDP
	    RW_NSUP=0
	    DO I=1,ND
	      DO J=1,NT-2
	        RW_MAX=MAX(RW_MAX,ABS(STEQ_RAW(J,I)))
	        IF(100.0_LDP*ABS(STEQ_RAW(J,I)) .GE. POP_RUNAWAY_DEM)
	1         RW_NSUP=RW_NSUP+1
	      END DO
	    END DO
!
! edited 29-Nov-2026: rows print as one aligned table at
! CONV_DIAG_LVL>=1 (columns: depth eq level n ionf demand%
! applied% fl cons) with a single '... and K more' line for the
! suprathreshold channels outside the top-N. RW_NSUP is a count
! only -- it feeds the suppressed-row line, not any test.
!
	    IF(100.0_LDP*RW_MAX .GE. POP_RUNAWAY_DEM .AND.
	1       CONV_DIAG_LVL .GE. 1)THEN
	      WRITE(LUER,'(A,I6,A,ES12.4,A,ES12.4,A,I4)')
	1       ' RUNAWAY it=',MAIN_COUNTER,' maxdem%= ',
	2       100.0_LDP*RW_MAX,' thresh%= ',POP_RUNAWAY_DEM,
	3       ' topn=',POP_RUNAWAY_TOPN
	      ALLOCATE(RW_J(POP_RUNAWAY_TOPN),RW_I(POP_RUNAWAY_TOPN),
	1         STAT=IOS)
	      IF(IOS .EQ. 0)THEN
! edited 29-Nov-2026: the header reuses the row's field widths so
! the columns stay aligned if the row format ever moves; REPEAT
! pads 'level' to its 30-wide column (A w>len right-justifies).
!
	        WRITE(LUER,'(1X,A5,2X,A5,1X,A30,4(1X,A11),'//
	1       '1X,A2,1X,A4)')'depth','eq',
	2       'level'//REPEAT(' ',25),'n','ionf','demand %',
	3       'applied %','fl','cons'
	        WRITE(LUER,'(A)')REPEAT('-',100)
	        RW_NDONE=0
	        DO K=1,POP_RUNAWAY_TOPN
	          RW_T1=0.0_LDP
	          JX=0
	          IX=0
	          DO I=1,ND
	            DO J=1,NT-2
	              L_DUP=.FALSE.
	              DO NK=1,K-1
	                IF(J .EQ. RW_J(NK) .AND. I .EQ. RW_I(NK))
	1               L_DUP=.TRUE.
	              END DO
	              IF(L_DUP)CYCLE
	              IF(ABS(STEQ_RAW(J,I)) .GT. RW_T1)THEN
	                RW_T1=ABS(STEQ_RAW(J,I))
	                JX=J
	                IX=I
	              END IF
	            END DO
	          END DO
	          IF(JX .EQ. 0)EXIT
	          RW_J(K)=JX
	          RW_I(K)=IX
!
! Decode the channel: EQ_LOC returns the owning ion and the
! 1-based level index (LEW<=0 for conservation/ion-eq rows, whose
! POPS entry is not a level population).
!
	          CALL EQ_LOC(JX,IDW,LEW)
	          RW_NOLD=POPS_OLD(JX,IX)
	          CGF=0
	          IF(LEW .GT. 0)THEN
	            ILO=ATM(IDW)%EQXzV
	            IHI=MIN(ILO+ATM(IDW)%NXzV-1,NT-2)
	            RW_DEN=0.0_LDP
	            DO JJ=ILO,IHI
	              RW_DEN=RW_DEN+POPS_OLD(JJ,IX)
	            END DO
	            IF(RW_DEN .GT. 0.0_LDP .AND. RW_NOLD .GT. 0.0_LDP)
	1           THEN
	              RW_IONF=RW_NOLD/RW_DEN
	            ELSE
	              RW_IONF=-1.0_LDP
	            END IF
	            FLG=0
	            IF(RW_NOLD .LE. 1.0E-30_LDP)FLG=1
	            IF(BA_DEM_PFLOOR .GT. 0.0_LDP .AND.
	1           RW_NOLD .LT. BA_DEM_PFLOOR)FLG=1
	          ELSE
	            RW_IONF=-1.0_LDP
	            FLG=0
	            CGF=1
	          END IF
	          IF(RW_NOLD .GT. 0.0_LDP)THEN
	            RW_APP=(POPS(JX,IX)-RW_NOLD)/RW_NOLD
	          ELSE
	            RW_APP=0.0_LDP
	            IF(POPS(JX,IX) .GT. 0.0_LDP)RW_APP=1.0E7_LDP
	          END IF
	          RW_NDONE=RW_NDONE+1
	          WRITE(LUER,'(1X,I5,2X,I5,1X,A30,4(1X,ES11.4),'//
	1         '1X,I2,1X,I4)')
	2         IX,JX,EQ_DESC(JX),RW_NOLD,RW_IONF,
	3         100.0_LDP*STEQ_RAW(JX,IX),100.0_LDP*RW_APP,FLG,CGF
	        END DO
	        IF(RW_NSUP .GT. RW_NDONE)
	1       WRITE(LUER,'(A,I6,A)')'    ... and ',
	2       RW_NSUP-RW_NDONE,' more rows at/above threshold'
	        DEALLOCATE(RW_J,RW_I)
	      END IF
	    END IF
	  END IF
	  DEALLOCATE(POPS_OLD)
	END IF
!
	RETURN
!
	CONTAINS
!
! edited 09-Nov-2026: [POP_MASK_FLOOR] unified floor-level
! handler, called once per SOLVEBA_V13 call after the band solve
! (and the STEQ_RAW snapshot) but before the resacc trust/mask block
! and the demand scans, so floor-pinned levels are treated
! identically on LAMBDA and BA calls. The earlier form lived inside
! DO_BA_RES_ACC .AND. .NOT. LAMBDA_IT and never ran on the KNOP
! stall, which is all LAMBDA calls.
!
! For each level row J=1..NT-2 with POPS(J,I) < POP_MASK_FLOOR the
! demanded correction is floor-pinned: the level is held at its
! floor value and its suppressed demand is accumulated into the
! BA_MASK_* diagnostics so a masked equation can never satisfy the
! converged exit silently. A per-(row,depth) streak in
! BA_MASK_STREAK gives recovery eligibility: after POP_MASK_PROBE
! consecutive masked calls the row is left unmasked for one call so
! a temporarily underpopulated level can climb back above the floor;
! the usual MAX_LAM/MAX_LIN clamps still bound that update. If the
! level stays below the floor, masking resumes. POP_MASK_PROBE<=0
! masks every call with no probe. ED/T rows are excluded by the
! J<=NT-2 loop bound. Conservation (EQ_SPECIES) and ionization
! (EQXzV) slots carry level variables and ARE masked when floored
! -- the host variable's correction is suppressed while the
! equation's matrix content stays inside the LU. STEQ/POPS/NT/ND
! are host-associated; the Item-2 controls and BA_MASK_* state
! come from CONTROL_VARIABLE_MOD.
!
	SUBROUTINE POP_FLOOR_STEP()
	USE SET_KIND_MODULE
	USE CONTROL_VARIABLE_MOD, ONLY: POP_MASK_FLOOR,POP_MASK_PROBE,
	1   BA_MASK_N,BA_MASK_MAX,BA_MASK_J,BA_MASK_I,BA_MASK_STREAK
	IMPLICIT NONE
	INTEGER I,J
	REAL(KIND=LDP) DEM
	LOGICAL L_STREAK
	BA_MASK_N=0
	BA_MASK_MAX=0.0_LDP
	BA_MASK_J=0
	BA_MASK_I=0
	IF(POP_MASK_FLOOR .LE. 0.0_LDP)RETURN
	L_STREAK=ALLOCATED(BA_MASK_STREAK)
	DO I=1,ND
	  DO J=1,NT-2
	    IF(POPS(J,I) .GE. POP_MASK_FLOOR)THEN
	      IF(L_STREAK)BA_MASK_STREAK(J,I)=0
	      CYCLE
	    END IF
!
! floor-pinned level row: recovery probe or mask
!
	    IF(L_STREAK .AND. POP_MASK_PROBE .GT. 0 .AND.
	1       BA_MASK_STREAK(J,I) .GE. POP_MASK_PROBE)THEN
	      BA_MASK_STREAK(J,I)=0
	    ELSE
	      DEM=ABS(STEQ(J,I))
	      IF(DEM .GT. 0.0_LDP)THEN
	        BA_MASK_N=BA_MASK_N+1
	        IF(DEM .GT. BA_MASK_MAX)THEN
	          BA_MASK_MAX=DEM
	          BA_MASK_J=J
	          BA_MASK_I=I
	        END IF
	      END IF
	      STEQ(J,I)=0.0_LDP
	      IF(L_STREAK)BA_MASK_STREAK(J,I)=BA_MASK_STREAK(J,I)+1
	    END IF
	  END DO
	END DO
	END SUBROUTINE POP_FLOOR_STEP
!
! edited 30-Sep-2026: map a global equation index J to a
! readable species:level label. Each ion's equations start at
! ATM(ID)%EQXzV (set_ba_storage.f); the first NXzV of that block are
! level populations, the rest are ionization/conservation equations
! of that ion/species. J=NT is T and J=NT-1 is ED for the DIAG
! band layout. Approximate for J inside a species conservation
! block -- adequate for diagnostics.
!
	FUNCTION EQ_DESC(J) RESULT(NAME)
	  USE MOD_CMFGEN, ONLY: ATM, ION_ID
	  INTEGER J
	  CHARACTER(LEN=60) NAME
	  INTEGER ID,BEST,L,NB
	  IF(J .EQ. NT)THEN
	    NAME='T'
	    RETURN
	  END IF
	  IF(J .EQ. NT-1)THEN
	    NAME='ED'
	    RETURN
	  END IF
	  BEST=0
	  L=NT
	  DO ID=1,NION
	    IF(ATM(ID)%EQXzV .GT. 0 .AND. ATM(ID)%EQXzV .LE. J .AND.
	1       J-ATM(ID)%EQXzV .LT. L)THEN
	      BEST=ID
	      L=J-ATM(ID)%EQXzV
	    END IF
	  END DO
	  IF(BEST .EQ. 0)THEN
	    NAME='?'
	    RETURN
	  END IF
	  L=L+1
	  IF(L .LE. ATM(BEST)%NXzV)THEN
	    IF(ALLOCATED(ATM(BEST)%XzVLEVNAME_F))THEN
	      NAME=TRIM(ION_ID(BEST))//':'//
	1        TRIM(ATM(BEST)%XzVLEVNAME_F(L))
!
! edited 02-Oct-2026: XzVLEVNAME_F is allocated for every
! ion but only filled for species whose atomic file supplies level
! names; an unfilled entry is NUL bytes, which TRIM leaves in place
! so the empty-name fallback below never fired and OUTGEN received
! binary garbage ('H2:' followed by NULs). Map any non-printable
! character to a space so the fallback can see the name as empty.
!
	      DO NB=1,LEN(NAME)
	        IF(ICHAR(NAME(NB:NB)) .LT. 32 .OR.
	1          ICHAR(NAME(NB:NB)) .GT. 126)NAME(NB:NB)=' '
	      END DO
	      IF(LEN_TRIM(NAME) .LE. LEN_TRIM(ION_ID(BEST))+1)
	1        WRITE(NAME,'(A,I6)')TRIM(ION_ID(BEST))//':lev',L
	    ELSE
	      WRITE(NAME,'(A,I6)')TRIM(ION_ID(BEST))//':lev',L
	    END IF
	  ELSE
	    NAME=TRIM(ION_ID(BEST))//':ion-eq'
	  END IF
	  RETURN
	END FUNCTION EQ_DESC
!
! edited 08-Nov-2026: decode a global equation index to (ion ID,
! 1-based level). LEW<=0 marks a non-level row (ion-eq / species
! conservation). Mirrors the EQ_DESC ownership scan so the RUNAWAY
! census can form the ion-stage fraction and the conservation flag
! without re-parsing the label string.
!
	SUBROUTINE EQ_LOC(J,IDW,LEW)
	  USE MOD_CMFGEN, ONLY: ATM
	  INTEGER J,IDW,LEW
	  INTEGER ID,BEST,L
	  IDW=0
	  LEW=0
	  IF(J .LE. 0 .OR. J .GT. NT-2)RETURN
	  BEST=0
	  L=NT
	  DO ID=1,NION
	    IF(ATM(ID)%EQXzV .GT. 0 .AND. ATM(ID)%EQXzV .LE. J .AND.
	1       J-ATM(ID)%EQXzV .LT. L)THEN
	      BEST=ID
	      L=J-ATM(ID)%EQXzV
	    END IF
	  END DO
	  IF(BEST .EQ. 0)RETURN
	  L=L+1
	  IDW=BEST
	  IF(L .LE. ATM(BEST)%NXzV)LEW=L
	  RETURN
	END SUBROUTINE EQ_LOC
!
! edited 07-Oct-2026: worst unquarantined residual
! equation at depth I under [DO_BA_QUAR]. Mirrors the entry column
! scan above: row N_SE is the species conservation residual mapped
! to EQ_SPECIES, and the ionization row at EQXzV folds in STEQ_ADV.
! Rows already parked are skipped so the call parks a different
! equation when a column fails twice. ED/T rows (NT-1,NT) are
! never candidates. Returns the global equation index, or 0 when
! no population equation remains free in the column.
!
	FUNCTION BA_QUAR_WORST_EQ(I) RESULT(JRES)
	  INTEGER I
	  INTEGER JRES
	  INTEGER ISPEC,ID,K,JLOC
	  REAL(KIND=LDP) T1
	  JRES=0
	  T1=0.0_LDP
	  DO ISPEC=1,NUM_SPECIES
	    DO ID=SPECIES_BEG_ID(ISPEC),SPECIES_END_ID(ISPEC)-1
	      DO K=1,SE(ID)%N_SE
	        IF(K .EQ. SE(ID)%N_SE)THEN
	          JLOC=EQ_SPECIES(ISPEC)
	        ELSE
	          JLOC=SE(ID)%EQ_IN_BA(K)
	        END IF
	        IF(JLOC .LT. 1 .OR. JLOC .GT. NT-2)CYCLE
	        IF(BA_QUAR_MASK(JLOC,I))CYCLE
	        IF(ABS(SE(ID)%STEQ(K,I)) .GT. T1)THEN
	          T1=ABS(SE(ID)%STEQ(K,I))
	          JRES=JLOC
	        END IF
	      END DO
	      IF(ASSOCIATED(SE(ID)%STEQ_ADV))THEN
	        JLOC=ATM(ID)%EQXzV
	        IF(JLOC .GE. 1 .AND. JLOC .LE. NT-2)THEN
	          IF(.NOT. BA_QUAR_MASK(JLOC,I) .AND.
	1            ABS(SE(ID)%STEQ_ADV(I)) .GT. T1)THEN
	            T1=ABS(SE(ID)%STEQ_ADV(I))
	            JRES=JLOC
	          END IF
	        END IF
	      END IF
	    END DO
	  END DO
	  RETURN
	END FUNCTION BA_QUAR_WORST_EQ
!
	END
