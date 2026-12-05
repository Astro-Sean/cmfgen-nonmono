!
! File to check the consistency of CMFGEN parameters
!
! Altered: 23-May-2010 - Fixed pontential compile problems with .NE. and logical operators.
! Created: 07-Jan-2008
!
	SUBROUTINE CHECK_PARAM_CONSISTENCY( )
	USE SET_KIND_MODULE
	USE CONTROL_VARIABLE_MOD
	USE MOD_CMFGEN, ONLY: FIX_IN_BOUND_T, FIX_LST_X_DPTHS
	IMPLICIT NONE
!
	INTEGER LUER
	INTEGER ERROR_LU
	EXTERNAL ERROR_LU
!
	CHARACTER(LEN=10) ER_LAB
!
	ER_LAB='Warning:'
	IF(STOP_IF_BAD_PARAM)ER_LAB='ERROR:'
	LUER=ERROR_LU()
!	
	IF(SN_MODEL)THEN
	  IF(.NOT. DO_FULL_REL_OBS)THEN
	    WRITE(LUER,*)TRIM(ER_LAB),' Problem with control parameters in VADAT'
	    WRITE(LUER,*)TRIM(ER_LAB),' DO_FULL_RELL_OBS should be true for SN MODEL'
	    IF(STOP_IF_BAD_PARAM)STOP
	  END IF
	  IF(.NOT. DO_FULL_REL_CMF)THEN
	    WRITE(LUER,*)TRIM(ER_LAB),' Problem with control parameters in VADAT'
	    WRITE(LUER,*)TRIM(ER_LAB),' DO_FULL_REL_CMF should be true for SN MODEL'
	    IF(STOP_IF_BAD_PARAM)STOP
	  END IF
!
! edited 22-Oct-2026: the DO_NONMONO_* flags legitimately
! run SN models with all three off -- under USE_LAM_ES=F the J update
! comes from MOM_J_CMF_NONMONO_V1 (Knop sign-split moment solve on
! SIGMA_TRUE), which rd_control_variables announces as the SOB
! field solver.  Under KNOP, USE_LAM_ES is forced T in the Rule-1
! enforcement block (08-Nov-2026), so only SOB can arrive here
! with F.  Exempt the nonmono modes so an honoured F is not
! rejected here; other SN checks and the stock path are unchanged.
!
	  IF(.NOT. USE_J_REL .AND. .NOT. USE_DJDT_RTE .AND.
	1     .NOT. USE_LAM_ES .AND.
	2     .NOT. (DO_NONMONO_KNOP .OR. DO_NONMONO_SOB))THEN
	    WRITE(LUER,*)TRIM(ER_LAB),' Problem with control parameters in VADAT'
	    WRITE(LUER,*)TRIM(ER_LAB),' USE_JREL or USE_DJDT_RTE should be true for SN MODEL'
	    IF(STOP_IF_BAD_PARAM)STOP
	   END IF
	  IF(USE_J_REL .AND. .NOT. INCL_REL_TERMS)THEN
	    WRITE(LUER,*)TRIM(ER_LAB),' Problem with control parameters in VADAT'
	    WRITE(LUER,*)TRIM(ER_LAB),' INCL_REL should be true for SN MODEL'
	    IF(STOP_IF_BAD_PARAM)STOP
	  END IF
	  IF(USE_J_REL .AND. .NOT. INCL_ADVEC_TERMS_IN_TRANS_EQ)THEN
	    WRITE(LUER,*)TRIM(ER_LAB),' Problem with control parameters in VADAT'
	    WRITE(LUER,*)TRIM(ER_LAB),' INCL_ADV_TRANS should be true for SN MODEL'
	    IF(STOP_IF_BAD_PARAM)STOP
	  END IF
!
	  IF(USE_DJDT_RTE .AND. .NOT. INCL_ADIABATIC)THEN
	    WRITE(LUER,*)'Error: inconsistency in control parameters in VADAT'
	    WRITE(LUER,*)'SN model has USE_DJDT_RTE set to TRUE.'
	    WRITE(LUER,*)'INCL_ADIABATIC must also be set to TRUE.'
	    STOP
	  END IF
	  IF(USE_DJDT_RTE .AND. .NOT. DO_CO_MOV_DDT)THEN
	    WRITE(LUER,*)'Error: inconsistency in control parameters in VADAT'
	    WRITE(LUER,*)'SN model has USE_DJDT_RTE set to TRUE.'
	    WRITE(LUER,*)'DO_CO_MOV_DDT should also be set to TRUE.'
	    IF(STOP_IF_BAD_PARAM)STOP
	  END IF
!
! AS TIME_SEQ_NO is not actually used, this check is not necessary.
!
!	  IF(USE_DJDT_RTE .AND. (TIME_SEQ_NO .EQ. 1) )THEN
!	    WRITE(LUER,*)'Error: inconsistency in control parameters in VADAT'
!	    WRITE(LUER,*)'SN model has TS_NO=1 implying initial model'
!	    WRITE(LUER,*)TRIM(ER_LAB),'USE_JREL=TRUE and USE_DJDT_RTE=FALSE for an initial model'
!	    STOP
!	  END IF
!
	  IF(USE_J_REL .AND. USE_DJDT_RTE)THEN
	    WRITE(LUER,*)'Error in control parameters in VADAT'
	    WRITE(LUER,*)TRIM(ER_LAB),'Error: USE_JREL or USE_DJDT_RTE cannot be true at the same time.'
	    WRITE(LUER,*)TRIM(ER_LAB),' For initial time seqnece model, only USE_JRL should be true.'
	    STOP
	  END IF
	  IF(PLANE_PARALLEL  .OR. PLANE_PARALLEL_NO_V)THEN
	    WRITE(LUER,*)'Error in control parameters in VADAT'
	    WRITE(LUER,*)'PP_NOV and PP_MOD cannot be TRUE for a SN model'
	    STOP
	  END IF
	END IF
!
	IF(PLANE_PARALLEL  .AND. PLANE_PARALLEL_NO_V)THEN
	  WRITE(LUER,*)'Error in control parameters in VADAT'
	  WRITE(LUER,*)'PP_NOV and PP_MOD cannot both be TRUE'
	  WRITE(LUER,*)'Use PP_NOV for a plane-parallel model with no velocity field'
	  WRITE(LUER,*)'Use PP_MOD for a plane-parallel model with a velocity field'
	  STOP
	END IF
!
! The [BA_PROBE_LAM] escape probe arms only when residual acceptance
! judges the trial (DO_BA_RES_ACC) and a factor bound holds it
! (BA_DAMP_CAP); without both, the key reads >0 yet no probe can
! ever fire. Warn rather than stop -- the run is legal, the dead
! key is just misleading in OUTGEN.
!
	IF(BA_PROBE_LAM .GT. 0 .AND.
	1   (.NOT. DO_BA_RES_ACC .OR. BA_DAMP_CAP .LE. 0.0_LDP))THEN
	  WRITE(LUER,*)TRIM(ER_LAB),' BA_PROBE_LAM > 0 but the probe'//
	1     ' cannot fire: it requires DO_BA_RES_ACC=T and'//
	2     ' BA_DAMP_CAP > 0'
	END IF
!
! edited 05-Dec-2026: LAM_STALL_STEP's median window is
! W=min(48,N_STALL) and the tracker early-returns for W<4, so
! LAM_STALL_N in 1..3 arms the verdict on paper yet no leg can
! ever run -- a dead key that reads as instrumented in OUTGEN.
! Warn rather than stop: the run is legal, the detector is off.
!
	IF(LAM_STALL_N .GT. 0 .AND. LAM_STALL_N .LT. 4)THEN
	  WRITE(LUER,*)TRIM(ER_LAB),' LAM_STALL_N=',LAM_STALL_N,
	1     ' < 4: the stall median window cannot fill;'//
	2     ' tracker disabled. Set 0 (off) or >= 4.'
	END IF
!
! DO_JFNK + USE_LAM_ES=F is a permanently dead combination (audit
! T-03/F-02, closed 04-Nov-2026): admission in SOLVE_FOR_POPS requires
! USE_LAM_ES because the eval-time lagged-field freeze covers only
! the Knop I_NEXT store (FREEZE_I_NEXT in FG_J_CMF_NONMONO_V1). The
! MOM_J_CMF_NONMONO_V1 J_NEXT_FRQ/H_NEXT_FRQ store -- the J path on
! every nonmono LAM_ES=F route -- has no equivalent, so each
! residual/JVP eval would overwrite the committed lagged coupling.
! Opening it needs a MOM eval freeze plus coupled-only admission
! (the frozen tier is the same fixed-J system SOLVEBA solves) and a
! fresh determinism audit of the MOM module state -- substantial
! work for unproven gain, so the combination is rejected here
! instead of reporting armed-but-always-deferred. DO_JFNK already
! requires a nonmono flag, and DO_SOB_FG_KNOP forces USE_LAM_ES=T,
! so this predicate is exactly the MOM-store routes. Stock configs
! are untouched (USE_JFNK_SOLVER is F there or already stopped).
!
	IF(USE_JFNK_SOLVER .AND. .NOT. USE_LAM_ES)THEN
	  WRITE(LUER,*)'Error in control parameters in VADAT'
	  WRITE(LUER,*)'DO_JFNK=T requires USE_LAM_ES=T: the JFNK'//
	1     ' residual evals have no freeze for the'//
	2     ' MOM_J_CMF_NONMONO_V1 J_NEXT/H_NEXT lagged store.'
	  WRITE(LUER,*)'Set USE_LAM_ES=T (Knop formal or V13 path),'//
	1     ' or set DO_JFNK=F.'
	  STOP
	END IF
!
! edited 25-Nov-2026: the FIX_INB_T + FIX_X_DPTH pin lives only in
! fixpop_in_ba_v3 -- it zeroes the inner FIX_LST_X_DPTHS T rows of
! the BA system each call.  The JFNK unknown vector masks T by
! RD_FIX_T, JFNK_FIXT and the VARFIXT range (JFNK_FIX_T_D_ST/END);
! no JFNK path reads FIX_LST_X_DPTHS, so those rows stay live
! Newton unknowns while the BA matrix holds them fixed -- the two
! solvers would carry different equation sets.  Reject the pairing
! instead of warning: a run that reaches the solver is wrong, not
! merely misleading.  FIX_T=T (all depths fixed by both routes) and
! FIX_T_AUTO (VARFIXT range, JFNK_TAUTO mirrors it) stay legal;
! prepare_VADAT already requires DO_JFNK=F for FIX_X_DPTH decks --
! this makes the same contract fail closed at the Fortran gate.
!
	IF(USE_JFNK_SOLVER .AND. FIX_IN_BOUND_T .AND.
	1   FIX_LST_X_DPTHS .GT. 0 .AND. .NOT. RD_FIX_T)THEN
	  WRITE(LUER,*)'Error in control parameters in VADAT'
	  WRITE(LUER,*)'DO_JFNK=T with FIX_INB_T=T and FIX_X_DPTH>0:'//
	1     ' fixpop_in_ba_v3 pins the inner FIX_X_DPTH T rows,'//
	2     ' but no JFNK masking path reads FIX_LST_X_DPTHS --'//
	3     ' those T rows stay live Newton unknowns.'
	  WRITE(LUER,*)'Set DO_JFNK=F for FIX_X_DPTH (thin-release)'//
	1     ' runs, or use FIX_T=T / FIX_T_AUTO for the T policy.'
	  STOP
	END IF
!
! edited 03-Dec-2026: the OAB scattering amplification is
! meaningful only for a solver whose coherent-ES source is lagged.
! On SOB + USE_LAM_ES=F the moment row is ES-implicit, so neither
! the J-loop OAB update nor the matching BA amplification has a
! valid premise there. Reject the route combination; retain the
! original DO_ES_ALI prerequisite for the formal-J routes.
!
	IF(DO_ES_ALI_BA .AND. DO_NONMONO_SOB .AND.
	1   .NOT. USE_LAM_ES)THEN
	  WRITE(LUER,*)'Error in control parameters in VADAT'
	  WRITE(LUER,*)'DO_ES_ALI_BA=T is invalid on SOB + USE_LAM_ES=F:'
	  WRITE(LUER,*)'MOM_J_CMF_NONMONO_V1 already treats coherent'//
	1     ' electron scattering implicitly, so the bare-Lambda'//
	2     ' OAB amplification factor does not apply.'
	  WRITE(LUER,*)'Set DO_ES_ALI_BA=F on the moment route.'
	  STOP
	END IF
	IF(DO_ES_ALI_BA .AND. .NOT. DO_ES_ALI)THEN
	  WRITE(LUER,*)'Error in control parameters in VADAT'
	  WRITE(LUER,*)'DO_ES_ALI_BA=T requires DO_ES_ALI=T: the BA'//
	1     ' amplification factor 1/(1-DJDETA*chi_scat) is only'
	  WRITE(LUER,*)'valid for the ES-relaxed J that the ES-ALI'//
	1     ' J-loop update converges; without it the Jacobian is'
	  WRITE(LUER,*)'heuristic. Set DO_ES_ALI=T or DO_ES_ALI_BA=F.'
	  STOP
	END IF
!
! Same audit: DO_ES_ALI itself is inert whenever its only live
! gate cannot fire -- COHERENT_ES off, USE_LAM_ES off, no nonmono
! flag, or DO_SOB_FG_KNOP. The USE_LAM_ES=F moment route is
! ES-implicit and intentionally has no ES-ALI gate. Warn rather
! than stop: the run is legal, the key is just dead.
!
	IF(DO_ES_ALI .AND.
	1   (.NOT. COHERENT_ES .OR. .NOT. USE_LAM_ES .OR.
	2    .NOT. (DO_NONMONO_SOB .OR. DO_NONMONO_KNOP) .OR.
	3    DO_SOB_FG_KNOP))THEN
	  WRITE(LUER,*)TRIM(ER_LAB),' DO_ES_ALI=T but no ES-ALI'//
	1     ' gate can engage (needs COH_ES=T, USE_LAM_ES=T,'//
	2     ' DO_NONMONO_SOB or DO_NONMONO_KNOP, and not'//
	3     ' DO_SOB_FG_KNOP)'
	END IF
!
! edited 25-Nov-2026 (production-consolidation audit): the MOM_
! solver keys only do work inside MOM_J_CMF_NONMONO_V1, which
! comp_j_blank dispatches solely on DO_NONMONO_SOB + USE_LAM_ES=F.
! On the production V13 route, under KNOP or DO_SOB_FG_KNOP
! (LAM_ES forced T), and on stock runs they can read T while
! nothing calls the solver -- dead keys in OUTGEN.  Warn rather
! than stop: the run is legal, the key is just misleading.
!
	IF((MOM_BLKGMRES .OR. MOM_NUSOLV .OR. MOM_H_IMPL .OR.
	1   MOM_AUG_RES) .AND.
	1   .NOT. (DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES))THEN
	  WRITE(LUER,*)TRIM(ER_LAB),' MOM_BLKGMRES/MOM_NUSOLV/'//
	1     'MOM_H_IMPL/MOM_AUG_RES: the MOM solver never runs'
	  WRITE(LUER,*)' on this route (needs DO_NONMONO_SOB=T and'//
	1     ' USE_LAM_ES=F)'
	END IF
!
! Same audit, same treatment for DO_KNOP_REFRESH=T away from the
! routes where a refresh really runs: KNOP and DO_SOB_FG_KNOP
! (FG refresh) and SOB + USE_LAM_ES=F (MOM refresh).  Everywhere
! else the flag is armed-but-inert -- the production call site
! is now gated on .NOT. USE_LAM_ES and KN_M_READY never arms.
!
	IF(DO_KNOP_REFRESH .AND.
	1   .NOT. (DO_NONMONO_KNOP .OR. DO_SOB_FG_KNOP .OR.
	2    (DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES)))THEN
	  WRITE(LUER,*)TRIM(ER_LAB),' DO_KNOP_REFRESH=T is inert'//
	1     ' on this route: no MOM/FG refresh runs outside KNOP,'//
	2     ' DO_SOB_FG_KNOP, and SOB + USE_LAM_ES=F'
	END IF
!
! WP-1 (26-Nov-2026): GS_MATURE_TOL is a read-only VADAT
! exposure of the population maturity gate -- a fixed PARAMETER
! in CONTROL_VARIABLE_MOD that never moves. A non-default value
! would read as if the gate were retuned while the solver keeps
! 5.0E-2, so it is rejected outright rather than warned.
!
	IF(GS_MATURE_TOL_V .NE. GS_MATURE_TOL)THEN
	  WRITE(LUER,*)'Error in control parameters in VADAT'
	  WRITE(LUER,*)'GS_MATURE_TOL is read-only: it exposes the'//
	1     ' fixed maturity gate GS_MATURE_TOL=5.0E-2'//
	2     ' (CONTROL_VARIABLE_MOD PARAMETER).'
	  WRITE(LUER,*)'Remove the key or set it to 5.0D-2.'
	  STOP
	END IF
!
! WP-1 (26-Nov-2026): tolerance-ladder invariants on the
! FG-census routes (DO_NONMONO_KNOP and DO_SOB_FG_KNOP -- the
! only routes that run KNOP_RAY_SOLVE_V1, certify rays, and
! feed GS_MAX_ALL in SOLVE_FOR_POPS). Each is a hard stop: the
! combination would certify a field looser than the gate that
! judges it. Evidence: audit KNOP_REMEDIATION_WP0_2026-11-26.md
! and the T4-B/nbulk arms in docs/CHECKLIST.md.
!
! I1: the bulk-exit residual floor must sit below the maturity
! gate -- a ray may not certify looser than the gate. The old
! 6.0E-2 KNOP default certified rays at 5.19-5.24E-2 against a
! 5.0E-2 gate (bounded non-contraction, not convergence).
!
! I2: the per-ray tolerance must be at least 10x tighter than
! the gate, so one certified ray cannot push GS_MAX_ALL across
! the threshold on its own.
!
! I3: the commit cap must not sit exactly at the gate. With
! FG_COMMIT_NC == GS_MATURE_TOL a capped ray pins GS_MAX_ALL at
! the threshold every call -- the freeze/release limit cycle.
! The absent-key legacy default (0.05 == 0.05) is exempt until
! WP-4 replaces the fixed cap; an explicitly-set equality is
! rejected now so a new deck cannot recreate the knife-edge.
!
	IF(DO_NONMONO_KNOP .OR. DO_SOB_FG_KNOP)THEN
	  IF(KN_RAY_BULK_TOL_V .GE. GS_MATURE_TOL)THEN
	    WRITE(LUER,*)'Error in control parameters in VADAT'
	    WRITE(LUER,*)'Invariant I1: KN_RAY_BULK_TOL must be'//
	1       ' < GS_MATURE_TOL on the FG-census routes -- a ray'//
	2       ' may not certify looser than the maturity gate.'
	    WRITE(LUER,*)'Got KN_RAY_BULK_TOL=',KN_RAY_BULK_TOL_V,
	1       ' GS_MATURE_TOL=',GS_MATURE_TOL
	    STOP
	  END IF
	  IF(KN_RAY_TOL_V .GT. 0.1_LDP*GS_MATURE_TOL)THEN
	    WRITE(LUER,*)'Error in control parameters in VADAT'
	    WRITE(LUER,*)'Invariant I2: KN_RAY_TOL must be'//
	1       ' <= 0.1*GS_MATURE_TOL on the FG-census routes --'//
	2       ' the certified field must be >=10x tighter than'//
	3       ' the maturity gate.'
	    WRITE(LUER,*)'Got KN_RAY_TOL=',KN_RAY_TOL_V,
	1       ' 0.1*GS_MATURE_TOL=',0.1_LDP*GS_MATURE_TOL
	    STOP
	  END IF
	  IF(FG_COMMIT_NC_SET .AND.
	1     FG_COMMIT_NC_V .EQ. GS_MATURE_TOL)THEN
	    WRITE(LUER,*)'Error in control parameters in VADAT'
	    WRITE(LUER,*)'Invariant I3: an explicit FG_COMMIT_NC'//
	1       ' must not equal GS_MATURE_TOL on the FG-census'//
	2       ' routes -- a capped ray pins GS_MAX_ALL exactly'//
	3       ' at the maturity gate (freeze/release cycle).'
	    WRITE(LUER,*)'Set FG_COMMIT_NC below 5.0D-2 (e.g.'//
	1       ' 4.0D-2), or remove the key.'
	    STOP
	  END IF
!
! WP-2 order-mode checks. Modes 0..2 are live; 3 is the reserved
! SCC ordering -- it lands only if mode 2 underperforms on mixed
! rays, so an explicit 3 is a config error until then. Anything
! outside 0..3 is rejected outright. KN_RAY_ORDER_MODE already
! carries the resolved value here (the rd read resolves -1 to
! the KN_RAY_ORDERED mapping), so the stops cover the absent-key
! path too. When both keys are explicit and disagree the mode
! wins -- warn rather than stop so a legacy ORDERED=T deck can
! still opt into a mode override.
!
	  IF(KN_RAY_ORDER_MODE .LT. 0 .OR.
	1     KN_RAY_ORDER_MODE .GT. 3)THEN
	    WRITE(LUER,*)'Error in control parameters in VADAT'
	    WRITE(LUER,*)'KN_RAY_ORDER_MODE must be 0, 1 or 2'//
	1       ' (3 is reserved): got ',KN_RAY_ORDER_MODE
	    STOP
	  END IF
	  IF(KN_RAY_ORDER_MODE .EQ. 3)THEN
	    WRITE(LUER,*)'Error in control parameters in VADAT'
	    WRITE(LUER,*)'KN_RAY_ORDER_MODE=3 (SCC ordering) is'//
	1       ' reserved: it lands only if mode 2 underperforms'//
	2       ' on mixed rays. Use 0, 1 or 2.'
	    STOP
	  END IF
	  IF(KN_ORD_MODE_SET .AND. KN_RAY_ORDERED_SET)THEN
	    IF((KN_RAY_ORDER_MODE .EQ. 0) .NEQV.
	1       KN_RAY_ORDERED)THEN
	      WRITE(LUER,*)'Warning: KN_RAY_ORDER_MODE=',
	1       KN_RAY_ORDER_MODE,' overrides explicit KN_RAY_ORDERED=',
	2       KN_RAY_ORDERED
	    END IF
	  END IF
	END IF
!
	RETURN
	END	
