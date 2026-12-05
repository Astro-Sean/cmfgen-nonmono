!
! Data module for FG_J_CMF. Data placed in this module is automatically
! saved between subroutine calls..
!
	MODULE FG_J_CMF_NONMONO_MOD_V1
	USE SET_KIND_MODULE
	USE ITER_LOG_FMT_MOD, ONLY: ILF_KVB,ILF_VI,ILF_VR,ILF_VL,ILF_VS
	IMPLICIT NONE
!
! The *_STORE routines are used to store the radiation field, as computed
! on the previous call to FG_J_CMF.
! The *_PREV routines are used to store the radiation field, as computed
! for the previous frequency.
!
! The *_PREV routines are updated from the *_STORE routines when NEW_FREQ
! is .TRUE.
!
!***************************************************************************
!***************************************************************************
!
! Data variables required by both routines.
!
! Dimensionded NRAY_MAX,NP
!
	REAL(KIND=LDP), ALLOCATABLE :: R_RAY(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: Z(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: GAM(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: DTAU(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: AV(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: CV(:,:)
!
! Dimensiond ND_EXT,4
!
	REAL(KIND=LDP), ALLOCATABLE :: V_COEF(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: SIGMA_COEF(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: CHI_COEF(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: ETA_COEF(:,:)
!
	INTEGER, ALLOCATABLE :: J_PNT(:,:)
	INTEGER, ALLOCATABLE :: H_PNT(:,:)
!
! Dimensioned ND+ND_ADD=ND_EXT
!
	REAL(KIND=LDP), ALLOCATABLE :: R_EXT(:)
	REAL(KIND=LDP), ALLOCATABLE :: LOG_R_EXT(:)
	REAL(KIND=LDP), ALLOCATABLE :: Z_EXT(:)
	REAL(KIND=LDP), ALLOCATABLE :: V_EXT(:)
	REAL(KIND=LDP), ALLOCATABLE :: SIGMA_EXT(:)
	REAL(KIND=LDP), ALLOCATABLE :: ETA_EXT(:)
	REAL(KIND=LDP), ALLOCATABLE :: CHI_EXT(:)
	REAL(KIND=LDP), ALLOCATABLE :: LOG_ETA_EXT(:)
	REAL(KIND=LDP), ALLOCATABLE :: LOG_CHI_EXT(:)
!
! Dimensioned NRAY_MAX,NP
!
	INTEGER, ALLOCATABLE :: RAY_PNT(:,:)
!
	INTEGER, ALLOCATABLE :: NI_RAY(:)
	INTEGER, ALLOCATABLE :: MAX_LS(:)
!
! Dimensioned NRAY_MAX
!
	REAL(KIND=LDP), ALLOCATABLE :: dCHIdR(:)
	REAL(KIND=LDP), ALLOCATABLE :: Q(:)
	REAL(KIND=LDP), ALLOCATABLE :: QH(:)
	REAL(KIND=LDP), ALLOCATABLE :: V_RAY(:)
!
	REAL(KIND=LDP), ALLOCATABLE :: SIGMA_RAY(:)
	REAL(KIND=LDP), ALLOCATABLE :: ETA_RAY(:)
	REAL(KIND=LDP), ALLOCATABLE :: CHI_RAY(:)
	REAL(KIND=LDP), ALLOCATABLE :: dCHIdR_RAY(:)
	REAL(KIND=LDP), ALLOCATABLE :: SOURCE_RAY(:)
!
! Non-monotonic velocity-field support.
!
! SIGN(1,GAM(I,LS)) identifies the local frequency-flow direction:
!   +1 => expanding flow (T2 >= 0, standard Sobolev/CMF resonance)
!   -1 => compressing flow (T2 < 0, reverse shock / cold dense shell)
! GAM_MAG(I,LS) = |V/R| * |1 + SIGMA*MU^2| = |GAM| (always >= 0).
! Use ABS(T1)*ABS(T2), not T1*ABS(T2): T1 carries the sign of V, so
! inflow (V < 0) would otherwise make GAM_MAG negative and corrupt chi_hat.
! GAM_MAG is used to construct the generalized opacity chi_hat (see below)
! and for resonance counting diagnostics.
! The signed GAM is retained as GAM(I,LS) and is used in the explicit
! source term Q = (GAM/dLOG_NU)/chi_hat per Knop et al. 2009
! (Paper I: A&A 496, 295; Paper II: A&A 501, 813).
! chi_hat = chi + |GAM|/dLOG_NU (the generalized opacity) is kept strictly
! positive; the velocity-coupling term is moved into the source
! S' = SOURCE + Q*I_upwind. CMFGEN solves the frequency (log-nu) form of
! the transfer equation. Knop's 4*a*I is the I_lambda proportional term;
! its I_nu analogue (+3*a_nu*I, or +4*a_nu*I under a d(nu*I)/dnu split)
! does NOT vanish -- only the invariant intensity I_nu/nu^3 is free of it.
! It is omitted here by the same convention as stock V13/V11: the ray
! equation carries only the GAM*dI/d(ln nu) drift term, and the dilution
! physics enters at the moment level via the advection terms (MOM_J_DDT)
! or relativistic coefficients (MOM_JREL). No S_tilde source is needed.
! Audit note: the 3a*I_nu term cancels identically between dI/ds and
! a*dI/dln(nu) in the I_nu form, so nothing is dropped; the piece of
! Knop's lambda-form 4*a*I that survives the split is the implicit
! (same-bin) part of his upwind frequency difference, which here is
! the |GAM|/DLN absorbed into chi_hat. Sign reversal under
! compression is handled by the GAM<0 upwind switch, not by the term.
! edited by Sean Brennan
!
	REAL(KIND=LDP), ALLOCATABLE :: GAM_MAG(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: dGAMdR(:,:)
!
! N_NEG_SIGMA : count of depths with Sigma < -1 (diagnostic only).
! N_NEG_INT : count of intensity points clamped to >= 0 (diagnostic).
! N_NAN_JNU : count of NaN/negative JNU_STORE points clamped (diagnostic).
! edited by Sean Brennan
!
	INTEGER :: N_NEG_SIGMA=0
	INTEGER :: N_NEG_INT=0
	INTEGER :: N_NAN_JNU=0
!
! N_NEG_INT and N_NAN_JNU are reset on every call (i.e. every frequency),
! so on their own they are invisible: nothing reported them and the sweep
! finished with the counters holding only the last frequency's value.
! The *_SWEEP totals below accumulate them across a whole frequency sweep
! and are reported at the start of the next sweep. A non-zero
! N_NEG_INT_SWEEP means the short-characteristics solution produced
! negative intensities that were clamped to 1.0E-30, which is the direct
! observable for an inconsistent source term in the compression zones.
! edited by Sean Brennan
!
	INTEGER :: N_NEG_INT_SWEEP=0
	INTEGER :: N_NAN_JNU_SWEEP=0
	INTEGER :: N_SWEEP_CNT=0
!
! V4 diagnostic (2026-09-09): Depth histogram of JNU clamping.
! JNU_CLAMP_DEPTH(I) counts how many times depth I had JNU_STORE clamped
! across the current sweep. Written to JNU_CLAMP_DIAG.txt at the end
! of the first sweep of the first great iteration, then cleared.
! edited by Sean Brennan
	INTEGER, ALLOCATABLE, SAVE :: JNU_CLAMP_DEPTH(:)
	INTEGER, SAVE :: JNU_CLAMP_DIAG_WRITTEN=0
	INTEGER, SAVE :: JNU_CLAMP_FREQ_CNT=0
	INTEGER, PARAMETER :: JNU_CLAMP_FREQ_MAX=10000
	REAL(KIND=LDP), SAVE :: JNU_CLAMP_FREQ_VALS(10000)
	REAL(KIND=LDP), SAVE :: JNU_CLAMP_FREQ_LAMS(10000)
!
! Phase 2 first-occurrence diagnostic: prints the FIRST NaN/negative
! value encountered in the formal solver, with full context.
! FIRST_FAIL_FOUND is .TRUE. after the first print, suppressing further
! output. Protected by OMP CRITICAL in the parallel ray loop.
! edited by Sean Brennan (Phase 2 audit)
!
	LOGICAL, SAVE :: FIRST_FAIL_FOUND=.FALSE.
	INTEGER, SAVE :: FIRST_FAIL_TYPE=0
!
! DIAG_PRINTED : ensures the per-ray resonance diagnostics are printed
! only once per CMFGEN run (on the first frequency), not on every INIT.
!
! edited by Sean Brennan
	LOGICAL, SAVE :: DIAG_PRINTED=.FALSE.
!
! INEXT_MAP_PRINTED : ensures the I_NEXT depth-mapping diagnostic table
! (ray point -> RAY_PNT -> K2 -> COMP_DEPTH_IDX) is printed once per
! grid definition, on the first frequency of a sweep. Re-armed whenever
! NEW_R_GRID rebuilds the ray geometry (audit diagnostic, 15-Sep-2026).
!
	LOGICAL, SAVE :: INEXT_MAP_PRINTED=.FALSE.
!
! SIGMA_ZERO_WARNED : ensures the all-zero SIGMA_TRUE_IN notice is
! printed once per process, not once per frequency.
!
	LOGICAL, SAVE :: SIGMA_ZERO_WARNED=.FALSE.
!
! Multi-root resonance summary counters (printed once after the LS loop).
!
! edited by Sean Brennan
	INTEGER, SAVE :: N_RAYS_MULTI=0
	INTEGER, SAVE :: NRES_MAX=0
	INTEGER, SAVE :: NRES_MIN=0
!
!***************************************************************************
!***************************************************************************
!
! Variables specific to the DIFFERENCE equation approach for solving the
! transfer equation.
!	
	REAL(KIND=LDP), ALLOCATABLE :: AV_PREV(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: AV_STORE(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: CV_PREV(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: CV_STORE(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: PAR_AV(:,:)
!
	REAL(KIND=LDP), ALLOCATABLE :: GAMH(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: TA(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: TB(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: TC(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: GB(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: H(:,:)
!
	REAL(KIND=LDP), ALLOCATABLE :: XM(:)
	REAL(KIND=LDP), ALLOCATABLE :: U(:)
	REAL(KIND=LDP), ALLOCATABLE :: VB(:)
	REAL(KIND=LDP), ALLOCATABLE :: VC(:)
	REAL(KIND=LDP), ALLOCATABLE :: DIV(:)
!
	REAL(KIND=LDP), ALLOCATABLE :: OLDCHI(:)
	REAL(KIND=LDP), ALLOCATABLE :: OLDCHI_STORE(:)
!
!***************************************************************************
!***************************************************************************
!
! Variables specific to short characteristic approach of solving the
! transfer equation.
!
! Dimensioned NRAY_MAX,NP
!
	REAL(KIND=LDP), ALLOCATABLE :: I_P_PREV(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: I_P_STORE(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: I_M_PREV(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: I_M_STORE(:,:)
!
	REAL(KIND=LDP), ALLOCATABLE :: A0(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: A1(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: A2(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: A3(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: A4(:,:)
!
	REAL(KIND=LDP), ALLOCATABLE :: I_P(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: I_M(:,:)
!
! Full Knop et al. 2009 sign-dependent upwind frequency coupling.
!
! In non-monotonic flows, compressing points (GAM < 0) couple to the
! NEXT frequency (lower frequency, higher FREQ_INDX), not the previous
! one. Since CMFGEN sweeps frequencies in decreasing order, the next
! frequency has not yet been computed in the current great iteration.
! We use a Gauss-Seidel approach: I_NEXT comes from the PREVIOUS great
! iteration, stored at depth grid points for all frequencies.
!
! OPTIMIZED (A+B): Sparse depth storage + in-place write to NEXT.
!
! Only depths where SIGMA_TRUE < -1 can ever have GAM < 0 (for any ray
! angle). We store only those N_COMP depths (Optimization A), using
! COMP_DEPTH_IDX(K) to map full-depth index K -> sparse index (1..N_COMP)
! or 0 if the depth is not compressing.
!
! The frequency sweep increments FREQ_IDX_ITER = 0, 1, ..., NCF-1 (0
! during the first frequency; storage slot s = FREQ_IDX_ITER+1). At step i
! we READ NEXT[i+1] and WRITE NEXT[i]. Since NEXT[i] was already read
! at step i-1, we can write directly to NEXT, eliminating the separate
! CURR arrays and the INIT copy/zero (Optimization B).
!
! Memory: 2 * N_COMP * NP * NCF_IN * 8 bytes (was 4 * ND * NP * NCF_IN * 8).
!
! edited by Sean Brennan
	REAL(KIND=LDP), ALLOCATABLE :: I_P_DEPTH_NEXT(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE :: I_M_DEPTH_NEXT(:,:,:)
!
! SNP_P/SNP_M (edited 02-Nov-2026): per-frequency snapshot
! of the stored I_NEXT column, taken on the NEW_FREQ call of each
! frequency. comp_j_blank re-enters this routine inside its J
! accuracy loop with NEW_FREQ=.FALSE. (DO_ES_ALI runs ~12 calls per
! frequency), so a relax-against-current-store write compounds per
! re-entry while only the first call's field is ever sampled. The
! write below therefore relaxes against this frozen snapshot on
! EVERY call, so the slot ends at
!   snapshot + INEXT_RELAX*(T1_last - snapshot)
! -- one relaxed write per frequency per sweep, but taken from the
! last (scattering-converged) pass instead of the first. SNP_FREQ
! is the store-slot index the snapshot covers; -1 = unset.
!
	REAL(KIND=LDP), ALLOCATABLE :: SNP_P(:,:), SNP_M(:,:)
	INTEGER, SAVE :: SNP_FREQ=-1
!
! COMP_DEPTH_IDX(K): sparse index for depth K (1..N_COMP) or 0 if not compressing.
! N_COMP: number of compressing depths (padded membership).
!
! edited by Sean Brennan
	INTEGER, ALLOCATABLE :: COMP_DEPTH_IDX(:)
	INTEGER, SAVE :: N_COMP=0
!
! KN_COMP_CORE(K) (edited 02-Dec-2026): the unpadded compressing
! candidacy REQ(K) that produced the current COMP_DEPTH_IDX map --
! the hysteresis state for KN_COMP_MASK_V1. It must NOT be derived
! from COMP_DEPTH_IDX: that array carries the one-cell padding, so
! feeding it back as OLD_MAP promotes each padded fringe cell to a
! core member on the next rebuild and the mask creeps one cell per
! rebuild (observed 02-Dec-2026: depths 114->108, one per sweep, on
! the gfix arm). CORE holds only true candidacy, so a fringe cell
! re-qualifies on the strict test alone and the map is a fixed
! point. Allocated once at ND and kept across rebuilds; an
! all-.FALSE. core is semantically identical to no OLD_MAP (every
! depth evaluated on the strict test).
!
	LOGICAL, ALLOCATABLE :: KN_COMP_CORE(:)
!
! Compression-set hysteresis (edited 29-Sep-2026): the
! NEW_R_GRID test below rebuilds the entire ray geometry -- and with
! it the I_P/I_M_DEPTH_NEXT coupling store, which is reallocated
! zeroed -- whenever the set of compressing depths changes. A depth
! whose SIGMA_TRUE hovers near -1 (or whose V hovers near 0) can then
! flap the set on each NG-acceleration/grid revision and cold-start
! the Gauss-Seidel field repeatedly, which the SOLVE_FOR_POPS maturity
! gate reads as a permanently immature field (forced LAMBDA forever).
! The mask is therefore sticky on exit only: a depth enters the set on
! the same SIGMA_TRUE < -1 / V < 0 test as before, but once flagged it
! leaves the set only when SIGMA_TRUE rises decisively above -1 (by
! COMP_SIG_HYST) or V rises decisively above zero (COMP_V_HYST, cm/s).
! The exit side is the only physically negligible direction: at
! SIGMA_TRUE > -0.98 the compressing term |1+sigma*mu^2| needs mu >
! ~0.99 to be negative at all, so which side of the flag a marginal
! depth sits on changes no ray source term meaningfully.
!
	REAL(KIND=LDP), PARAMETER :: COMP_SIG_HYST=2.0E-2_LDP
	REAL(KIND=LDP), PARAMETER :: COMP_V_HYST=1.0E+5_LDP
!
! FREQ_IDX_ITER counts frequencies within the current great iteration.
! Reset to 0 at each INIT, incremented at each NEW_FREQ.
!
! edited by Sean Brennan
	INTEGER, SAVE :: FREQ_IDX_ITER=0
!
! KN_GRID_CHECKED (edited 02-Dec-2026): sweep-scoped gate for the
! compression-set detector in FG_J_CMF_NONMONO_V1. V, R and
! SIGMA_TRUE_IN cannot change inside a frequency sweep, so the set
! can only change between sweeps; without the gate the detector
! re-ran on every INIT re-entry (the ES-ALI passes on frequency 1
! and each JFNK eval sweep) and every hysteresis creep step rebuilt
! the whole ray grid. The flag sets on the first compression check
! of a sweep and clears when a non-INIT NEW_FREQ call proves the
! sweep moved past frequency 1. The R/V/SIGMA_TRUE drift checks are
! not gated: they are the backstop for genuine structural change.
!
	LOGICAL, SAVE :: KN_GRID_CHECKED=.FALSE.
!
! HAS_COMPRESSING: .TRUE. if any input SIGMA_TRUE_IN < -1 (compression zones).
! When .FALSE., the large (ND,NP,NCF) Gauss-Seidel intensity arrays are NOT
! allocated (saving up to ~40 GB for ND=300), and all points use the
! standard I_PREV upwind path (identical to monotonic behaviour).
!
! edited by Sean Brennan
	LOGICAL, SAVE :: HAS_COMPRESSING=.FALSE.
!
! FREEZE_I_NEXT: when .TRUE., the in-place writes to I_P_DEPTH_NEXT /
! I_M_DEPTH_NEXT at the end of the formal solve are skipped, so an
! outer solver's finite-difference residual evaluations see the same
! outer Gauss-Seidel I_NEXT state. The reads of I_NEXT for
! compressing points are unaffected, so perturbed residuals still
! feel the frozen coupling. Set by JFNK_SOLVE_CORR_V1 around its
! coupled residual/JVP eval sweeps ([JFNK_COUPLED]=T); the default
! path leaves it .FALSE.
!
! edited by Sean Brennan (V4, 2026-10)
	LOGICAL, SAVE :: FREEZE_I_NEXT=.FALSE.
!
! KNOP_DIAG_NO_REGRID: diagnostic-only test hook (P1-T1b). When set,
! the INIT-time compression-set hysteresis check below is skipped so
! a fixed SIGMA_TRUE_IN/V profile cannot trigger a spurious
! NEW_R_GRID rebuild that deallocates and zeroes I_P/I_M_DEPTH_NEXT
! mid-sweep. Default .FALSE. leaves production behaviour unchanged;
! only the drv_knop_ray unit-test driver sets it.
!
	LOGICAL, SAVE :: KNOP_DIAG_NO_REGRID=.FALSE.
!
! FREEZE_I_PREV: diagnostic-only causal hook (P1-T1e). When set, the
! NEW_FREQ branch skips the I_*_STORE -> I_*_PREV copy, so I_*_PREV
! keeps its INIT-zeroed value for the whole sweep. Expanding cells then
! see SOURCE_PRIME = SOURCE_RAY (the Q*I_*_PREV frequency-feedback term
! is ablated), while compressing cells still read the lagged
! I_*_DEPTH_NEXT store unchanged. Used to test whether the weak
! same-slot Jacobian edges measured in P1-T1b/P1-T1d are mediated by
! the expanding I_PREV channel: if they vanish under FREEZE_I_PREV they
! are I_PREV-mediated; if they persist they route through another path.
! Default .FALSE. leaves production behaviour unchanged; only the
! drv_knop_ray unit-test driver sets it.
!
	LOGICAL, SAVE :: FREEZE_I_PREV=.FALSE.
!
! Gauss-Seidel restart/checkpoint state (added 16-Sep-2026).
!
! I_P/I_M_DEPTH_NEXT are process-local (SAVE'd module memory) and were
! previously lost on every SLURM requeue, forcing the N_LAM_RWARM
! LAMBDA warm-up in SOLVE_FOR_POPS while I_NEXT re-converged
! from zero. They are now checkpointed to the unformatted file
! FGINEXT_GS by DUMP_FG_INEXT_GS, which is called from SCR_RITE_V2 at
! every population checkpoint (always a complete GS generation, since
! the frequency sweep finishes before the population solve).
!
! I_NEXT_GS_OK : .TRUE. only when RESTORE_FG_INEXT_GS loaded a
!                  validated complete generation in THIS process.
! FG_GS_TAG_EXP : the NITSF value SCR_READ_V2 restored at startup
!                  (set by SET_FG_GS_TAG from CMFGEN_SUB); the file tag
!                  must equal it, tying the GS state to the same
!                  checkpoint event as SCRTEMP.
! FG_GS_NP/NCF : NP and NCF_IN at allocation time (saved because the
!                  dump routine, called from SCR_RITE_V2, cannot see
!                  the routine arguments).
!
! FG_GS_MAXCHG : in-sweep store drift until the per-ray refresh runs,
!                  then the max unrelaxed refresh residual normalized by
!                  max(old intensity, 1e-4 of the frequency-column peak).
!                  Reset at INIT; when no refresh runs, the in-sweep
!                  store-change metric remains as the fallback.
! FG_INEXT_CAPPED: count of I_NEXT writes this sweep that hit the
!                  NONMONO_INEXT_CAP clamp or the non-finite floor.
! FG_GS_CHG_FILE / FG_GS_CAP_FILE: the refresh max residual and capped
!                  write count recorded in the restored checkpoint file
!                  (-1 = no file). SOLVE_FOR_POPS uses them only to
!                  decide whether to skip the process warm-up; the fresh
!                  bulk census still controls every live population step.
!                  The saved max must be below GS_MATURE_TOL and the
!                  saved cap count must be zero.
!
! edited by Sean Brennan (16-Sep-2026)
	LOGICAL, SAVE :: I_NEXT_GS_OK=.FALSE.
	INTEGER, SAVE :: FG_GS_TAG_EXP=-1
	INTEGER, SAVE :: FG_GS_NP=-1
	INTEGER, SAVE :: FG_GS_NCF=-1
	REAL(KIND=LDP), SAVE :: FG_GS_MAXCHG=0.0_LDP
	INTEGER*8, SAVE :: FG_GS_NCONV=0
	INTEGER*8, SAVE :: FG_INEXT_CAPPED=0
!
! Argmax of FG_GS_MAXCHG -- (model depth K, ray LS, freq) of the
! largest relative I_NEXT store drift this sweep -- plus the last
! four sweeps' tuples and a classification. CONV_DIAG_LVL>=2 only:
! a period-2 limit cycle (alternating values at a fixed cell), a
! marginal contraction tail (stable argmax, monotone decay), and a
! boundary-carried residual read identically in the max-norm value.
!
	INTEGER, SAVE :: FG_GS_ARGK=0, FG_GS_ARGR=0, FG_GS_ARGL=0
	INTEGER, SAVE :: FG_ARG_HK(4)=0, FG_ARG_HR(4)=0, FG_ARG_HL(4)=0
	REAL(KIND=LDP), SAVE :: FG_ARG_HV(4)=0.0_LDP
	CHARACTER(LEN=6), SAVE :: FG_GS_CLS=' '
!
! Same-census cap accounting (maturity-gate fix): the sweep-store
! loop and the refresh passes visit different cell sets, so a single
! FG_INEXT_CAPPED numerator against the refresh's FG_GS_NTOT
! denominator mis-rates the cap share. FG_SW_CAPPED counts the
! sweep cap/NaN events only, FG_SW_CAPTOT counts the sweep-store
! writes evaluated (the sweep census), and FG_RF_CAPPED counts the
! refresh last-pass + commit-phase events only (audit C1, Nov-2026:
! was the all-pass sum plus the diverged-ray flag, a mixed census
! that inflated the share by the pass multiplicity). FG_INEXT_CAPPED
! keeps accumulating the total so the FGINEXT_GS checkpoint record
! is unchanged.
!
	INTEGER*8, SAVE :: FG_SW_CAPPED=0
	INTEGER*8, SAVE :: FG_SW_CAPTOT=0
	INTEGER*8, SAVE :: FG_RF_CAPPED=0
!
! Compressing-cell sink census (edited 18-Oct-2026): a ray
! point with GAM < 0 whose bracketing depths are both non-compressing
! (or which runs while HAS_COMPRESSING is false) keeps
! chi_hat = chi + |GAM|/DLN but drops the |Q|*I_NEXT source term --
! the cell absorbs without the compensating upwind feed. Counted per
! ray in FG_NOSLOT_RAY (LS-indexed so the OMP ray loop is race-free),
! summed into FG_NOSLOT_CNT once per frequency, and read once per
! great iteration by GET_FG_NOSLOT for the KN_NOSLOT census line.
!
	INTEGER*8, SAVE :: FG_NOSLOT_CNT=0
	INTEGER, ALLOCATABLE :: FG_NOSLOT_RAY(:)
!
! FG_GS_NBAD / FG_GS_NTOT: bulk convergence accounting from the last
! FG_KNOP_REFRESH_V1 pass -- number of significant cells (intensity
! above 1e-4 of the column peak) whose unrelaxed fixed-point residual
! still exceeds KN_RAY_TOL, and the total significant-cell count.
! NTOT=0 means the refresh did not run this iteration, so gates must
! fall back to the max-norm alone.
!
	INTEGER*8, SAVE :: FG_GS_NBAD=-1
	INTEGER*8, SAVE :: FG_GS_NTOT=0
	REAL(KIND=LDP), SAVE :: FG_GS_CHG_FILE=-1.0_LDP
	INTEGER, SAVE :: FG_GS_CAP_FILE=-1
!
! W1-W9 (17-Oct-2026, KNOP maturity-chain repair):
!
! FG_SW_MAXCHG / FG_SW_NCONV: the in-sweep store drift, snapshotted
! by FG_KNOP_REFRESH_V1 before it overwrites FG_GS_MAXCHG/NCONV
! with the refresh fixed-point metrics. The two semantics measure
! different things (sweep drift is what the populations experience;
! refresh residual measures lagged-map self-consistency), so the
! gate needs both -- MOM keeps the same split in MOM_SW_*.
!
! FG_GS_NDIV: rays whose refresh solve diverged (IXIT=5) on the
! last refresh. Gated on ray share, not the RESID=1.0 pin the
! diverged ray used to leave in MAXVAL(RES_LS).
!
! FG_GS_NBAD_BLK / FG_GS_NTOT_BLK: best-pass bad-cell census. For
! stall (IXIT=3) and pass-cap (IXIT=4) exits the last pass still
! carries above-tolerance cells that the gate reads as immature
! even though the ray's best pass was inside the bulk band, so the
! gate reads MIN(FG_GS_NBAD, FG_GS_NBAD_BLK) (W3).
!
! FG_DIV_HEAL: store slots zeroed by the diverged-ray heal (W2):
! a diverged ray skips its store write, so a poisoned slot value
! (non-finite or > FG_DIV_HEAL_CAP * the ray's stored column peak)
! would re-seed and re-diverge the next refresh (MOM heals the
! same class of slot each call). Zeroed slots take the seeded
! floor path on the next refresh.
!
! FG_COMMIT_REJ / FG_COMMIT_JUMP: whole-ray commit rollback (W9).
! When the max |V1-V2|/max(V2,1e-4*peak) over a ray's refreshed
! stores exceeds FG_COMMIT_JUMP the writes are skipped entirely --
! bounds the committed-near-blowup class (audit: retained delta
! 4.19E-1 -> 5.03E3) while allowing genuine factor-of-few rewrites.
!
	REAL(KIND=LDP), SAVE :: FG_SW_MAXCHG=0.0_LDP
	INTEGER*8, SAVE :: FG_SW_NCONV=0
!
! FG_GS_MAXSYM / FG_SW_MAXSYM (diagnostic, round-2 phase-2): the
! symmetric companion of the one-sided store drift. Same census and
! numerator as FG_GS_MAXCHG (|capped-fresh - stored| on the NEW_FREQ
! significant cells), but the denominator is
! MAX(|fresh|,|stored|,1e-4*ray-peak) instead of MAX(stored,floor) --
! a cell whose old and new values differ by orders of magnitude can
! never read above 1, so the one-sided metric's magnitude-blowup
! cases are distinguishable from true order-unity churn. Same W4
! split: FG_GS_MAXSYM accumulates in-sweep, FG_SW_MAXSYM snapshots it
! before the refresh residual overwrites FG_GS_MAXCHG. Diagnostic
! only -- it never enters a convergence gate. FG_GS_SYMK/R/L/C
! carry its argmax (depth, ray, frequency, channel 1=P 2=M);
! FG_SW_SYMK/R/L/C hold the same cell at snapshot time.
!
	REAL(KIND=LDP), SAVE :: FG_GS_MAXSYM=0.0_LDP
	REAL(KIND=LDP), SAVE :: FG_SW_MAXSYM=0.0_LDP
	INTEGER, SAVE :: FG_GS_SYMK=0, FG_GS_SYMR=0, FG_GS_SYML=0
	INTEGER, SAVE :: FG_GS_SYMC=0
	INTEGER, SAVE :: FG_SW_SYMK=0, FG_SW_SYMR=0, FG_SW_SYML=0
	INTEGER, SAVE :: FG_SW_SYMC=0
	INTEGER, SAVE :: FG_GS_NDIV=0
	INTEGER*8, SAVE :: FG_GS_NBAD_BLK=-1
	INTEGER*8, SAVE :: FG_GS_NTOT_BLK=0
!
! FG_GS_NSTAL / FG_GS_NPLAT split the bulk bad-cell census by exit
! class: stall/cap rays (IXIT=3,4) are still slow-converging, plateau
! rays (IXIT=6) stopped improving entirely. The two feed different
! unsafe-share tiers in SOLVE_FOR_POPS.
!
	INTEGER*8, SAVE :: FG_GS_NSTAL=0
	INTEGER*8, SAVE :: FG_GS_NPLAT=0
	INTEGER, SAVE :: FG_DIV_HEAL=0
	INTEGER, SAVE :: FG_COMMIT_REJ=0
	REAL(KIND=LDP), SAVE :: FG_COMMIT_JUMP=50.0_LDP
	REAL(KIND=LDP), SAVE :: FG_DIV_HEAL_CAP=1.0E+6_LDP
!
! FG_COMMIT_CONV (VADAT [FG_COMMIT_CONV], default T): fail-closed
! refresh commits. When T, a ray field solve that ended on a stall,
! pass-cap or plateau exit (IXIT 3/4/6 -- residual still above
! KN_RAY_TOL) does not reach WRITE_STORE: the ray's lagged store
! keeps its pre-refresh generation instead of taking the last
! iterate of a non-converged fixed-point solve. Only the
! FG_COMMIT_JUMP bound guarded those exits, so a capped ray could
! commit a field tens of factors off the sane seed (class:
! residual 0.465 at the cap with retained delta 21). FG_NC_REJ
! counts these rejections separately from jump rejects. IXIT 0
! (exact), 1 (tol) and 2 (bulk-maturity) still commit. Default
! changed to T (edited 19-Oct-2026): fail-open was the
! wrong default for the drift class this guard was written for.
!
	LOGICAL, SAVE :: FG_COMMIT_CONV=.TRUE.
	INTEGER, SAVE :: FG_NC_REJ=0
!
! FG_COMMIT_NC (VADAT [FG_COMMIT_NC], default 0.05): per-cell bound on
! the committed change for a NON-converged ray under FG_COMMIT_CONV.
! FG_COMMIT_CONV alone skips the write on bad exits, but a bulk exit
! (IXIT=2) is classed converged even when the residual is far above
! KN_RAY_TOL, so the non-converged test keys on
! MAX(RES_M,RES_P)>KN_RAY_TOL as well as the exit code. NC>0 writes
! a capped provisional field (each cell bounded to NC times its
! retained value) instead of skipping outright: the store still
! tracks a contracting field but cannot ratchet by more than NC per
! refresh. NC=0 keeps the pure reject. committed bulk-exit
! deltas of 8-27x at residual ~0.47; the geometric ratchet was the
! luminosity amplifier.
! FG_NC_CAP counts capped commits; FG_RAY_VC records the per-ray
! verdict for the summary census and worst-ray line.
!
	REAL(KIND=LDP), SAVE :: FG_COMMIT_NC=0.05_LDP
	INTEGER, SAVE :: FG_NC_CAP=0
! Verdict codes: -1 unsolved, 0 committed, 1 jump reject,
! 2 non-converged reject, 3 capped commit, 4 diverged.
	INTEGER, ALLOCATABLE, SAVE :: FG_RAY_VC(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: FG_RAY_DCH(:)
!
! JMP_SIB_M/JMP_SIB_P (edited, OMP-race audit): immutable per-field-
! frequency sibling reference scales for the FG_JUMP_MAX floor-column
! veto. FG_KNOP_REFRESH_V1 fills them once from the retained stores
! BEFORE the parallel ray loop, so the guard no longer reads sibling
! columns while other threads are committing into them. Per frequency
! the reference is the median of the per-ray column peaks over finite
! positive slots -- a single poisoned or floor-valued ray cannot set
! (or disable) the scale for the whole ray set. -1 marks a column
! with no sane sample (true cold start; the fill stays exempt).
!
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: JMP_SIB_M(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: JMP_SIB_P(:)
!
! FG_RF_FAILED / FG_JMP_FAIL_INJ (Nov-2026 fail-safe audit):
! FG_RF_FAILED is set when the refresh cannot complete a stage it
! was asked to run (sibling-reference allocation failure, missing
! work arrays); GET_FG_GS_MATURITY folds it into RF_DCHG so the
! population gate can never read an unvalidated field as mature.
! FG_JMP_FAIL_INJ is the unit-test hook that drives the failure
! branches deterministically; it stays .FALSE. in production.
!
	LOGICAL, SAVE :: FG_RF_FAILED=.FALSE.
	LOGICAL, SAVE :: FG_JMP_FAIL_INJ=.FALSE.
!
! FG_RF_ALL_CONV (Phase 2.17): TRUE only when every production ray
! in the just-finished refresh certified KN_CS_FULL. Derived from
! the KN_CS_LS census, never from a residual magnitude, so a
! BULK_ONLY field under the maturity band cannot certify. Reset
! FALSE at refresh entry (fail closed); exported through
! GET_FG_GS_MATURITY for the final-acceptance gate.
!
	LOGICAL, SAVE :: FG_RF_ALL_CONV=.FALSE.
!
! KN_RHO_MIN_SAM (audit Issue 5): minimum pooled sample count the
! adaptive-omega P90 index needs before it is a quantile at all. The
! index (9*L+9)/10 equals L for every L < 10, so a "P90" over fewer
! than 10 samples is just the pool maximum -- one outlying ray
! swinges the whole update. Below the threshold the controller
! keeps the previous INEXT_RELAX and reports the coverage instead.
!
	INTEGER, PARAMETER :: KN_RHO_MIN_SAM=10
!
! FG_SEED_COMMIT / FG_RAY_SEEDED (edited 02-Nov-2026):
! per-ray "has committed" flag, waiving the FG_COMMIT_JUMP veto for a
! ray that has never taken a WRITE_STORE commit. The veto bounds
! near-blowup overwrites of a committed generation, but on a cold or
! foreign-seeded store the in-sweep write pre-fills the slots above
! the 1E-28 floor BEFORE the refresh runs, so the cold-start
! exemption in FG_JUMP_MAX can never fire and the veto then rejects
! exactly the converged fill it was meant to let through
!  (67/85 rays jump-rejected on the
! first refresh, fixed-point 1E2-6E2 above the cold field; the store
! then filled only by the omega~0.5 in-sweep relaxation). Each ray
! gets one unguarded commit -- its first -- with FG_COMMIT_CONV
! still gating unconverged exits, so only a converged fixed-point
! solve can land the fill. Set to 1 on a WRITE_STORE commit and on
! a validated FGINEXT_GS restore (a committed generation exists);
! left 0 after a cold or foreign-seeded start. [FG_SEED_COMMIT]=F
! restores the unconditional veto.
!
	LOGICAL, SAVE :: FG_SEED_COMMIT=.TRUE.
	INTEGER, ALLOCATABLE, SAVE :: FG_RAY_SEEDED(:)
!
! Per-ray worst-cell record: depth/freq index of the last-pass
! residual max (of the worse direction) and how many consecutive
! passes held the same cell. A persistent cell means one unstable
! mode dominates; a moving max means different cells reset the
! residual each pass. Filled for solved rays only (0 otherwise).
!
	INTEGER, ALLOCATABLE, SAVE :: FG_RAY_WI(:),FG_RAY_WL(:)
	INTEGER, ALLOCATABLE, SAVE :: FG_RAY_WS(:)
!
! FG_BULK_CONTR (VADAT [FG_BULK_CONTR], default T): require the
! same-direction residual to be contracting (RATIO_OM<=KN_RAY_STALL)
! before the bulk bad-fraction exit can fire. Without it a ray
! whose residual is flat at 0.05-0.5 with a sub-0.1% bad fraction
! exits "bulk converged" at pass 6 -- before the stall/plateau
! classifiers (which need pass>=8) ever run -- and commits under
! the converged label. 49/84 rays took this path at residual
! 0.25-0.49 during the luminosity runaway. Ordering fix; default
! changed to T (edited 19-Oct-2026); F keeps the old exit.
!
	LOGICAL, SAVE :: FG_BULK_CONTR=.TRUE.
!
! W7 (17-Oct-2026): extended per-ray pass budget for rays with
! contiguous hot-frequency runs (RES_FREQ>KN_RAY_TOL over a run).
! After the standard exits fire, a ray with a hot run continues
! restricted to the run's window +/- 2 frequencies for up to
! KN_RAY_HOTPASSES extra passes; KN_HOT_TOTAL_PASSES caps the
! refresh-wide spend so pathological farms cannot dominate.
! KN_HOT_SPENT is the running refresh-global counter.
!
	INTEGER, SAVE :: KN_RAY_HOTPASSES=120
	INTEGER, SAVE :: KN_HOT_TOTAL_PASSES=480
	INTEGER*8, SAVE :: KN_HOT_SPENT=0
!
! FG_EVAL_* snapshot block (JFNK eval bracket, audit D1). A JFNK
! residual/JVP eval runs a full production sweep whose INIT pass
! clears every maturity census above and whose frequency passes
! then accumulate eval-side values; the entry save in
! JFNK_RAD_SWEEP_V1 covered only the five relaxation scalars.
! FG_EVAL_STATE_PUSH_V1/POP_V1 bracket the eval span so production
! telemetry comes back exactly, whatever the eval left behind.
!
	REAL(KIND=LDP), SAVE :: FG_EVAL_MAXCHG,FG_EVAL_SWMX
	REAL(KIND=LDP), SAVE :: FG_EVAL_GSYM,FG_EVAL_SSYM
	INTEGER, SAVE :: FG_EVAL_SYK,FG_EVAL_SYR,FG_EVAL_SYL
	INTEGER, SAVE :: FG_EVAL_SYC,FG_EVAL_SWK,FG_EVAL_SWR
	INTEGER, SAVE :: FG_EVAL_SWL,FG_EVAL_SWC
	REAL(KIND=LDP), SAVE :: FG_EVAL_RFD,FG_EVAL_RFP,FG_EVAL_RFRES
	REAL(KIND=LDP), SAVE :: FG_EVAL_INRLX,FG_EVAL_RFPRV
	REAL(KIND=LDP), SAVE :: FG_EVAL_ARGV(4)
	REAL(KIND=LDP), SAVE :: FG_EVAL_EFRQ(1000)
	INTEGER, SAVE :: FG_EVAL_ARGK,FG_EVAL_ARGR,FG_EVAL_ARGL
	INTEGER, SAVE :: FG_EVAL_ARGHK(4),FG_EVAL_ARGHR(4)
	INTEGER, SAVE :: FG_EVAL_ARGHL(4)
	INTEGER, SAVE :: FG_EVAL_NDIV,FG_EVAL_HEAL,FG_EVAL_JREJ
	INTEGER, SAVE :: FG_EVAL_NCR,FG_EVAL_NCC,FG_EVAL_CAPF
	INTEGER, SAVE :: FG_EVAL_FRQ,FG_EVAL_ECNT
	INTEGER, SAVE :: FG_EVAL_ETYP(1000)
	INTEGER*8, SAVE :: FG_EVAL_NCNV,FG_EVAL_INCP
	INTEGER*8, SAVE :: FG_EVAL_SWCP,FG_EVAL_SWCT,FG_EVAL_RFCP
	INTEGER*8, SAVE :: FG_EVAL_NBD,FG_EVAL_NTT,FG_EVAL_SWNC
	INTEGER*8, SAVE :: FG_EVAL_NBB,FG_EVAL_NTB
	INTEGER*8, SAVE :: FG_EVAL_NST,FG_EVAL_NPL
	INTEGER*8, SAVE :: FG_EVAL_HOT,FG_EVAL_NOS
	LOGICAL, SAVE :: FG_EVAL_SRDY
! FG_EVAL_RFAC (Phase 2.18): the all-ray verdict rides the same
! push/pop boundary as the rest of the refresh census. The INIT
! reset of FG_RF_ALL_CONV fires inside an eval sweep as well, so
! without this slot the POP would leave a verified production field
! reading unverified until the next refresh.
	LOGICAL, SAVE :: FG_EVAL_RFAC
	CHARACTER(LEN=6), SAVE :: FG_EVAL_CLS
!
! W5 (17-Oct-2026): FG_ADAPT_OMEGA_V2=T prices rho_est from the
! per-pass residual sequence of the current refresh (same-map
! contraction) instead of the cross-iteration KN_RF_RESID ratio,
! which conflates source drift with map contraction.
! FG_PLATEAU_DET=T arms the plateau (|ratio-1|<0.05 x3) and the
! combined-direction stall triggers in both sweep loops.
!
	LOGICAL, SAVE :: FG_ADAPT_OMEGA_V2=.TRUE.
	LOGICAL, SAVE :: FG_PLATEAU_DET=.TRUE.
!
! WP-5 (26-Nov-2026, [KN_OMEGA_SGN], default F): signed vector-Aitken
! relaxation for the lagged I_P/I_M_DEPTH_NEXT store, in place of the
! 1/(1+rho) pool rule (KN_OMEGA_POOL_V1), which can only express
! damping (omega <= 1). Ramiere & Helfer 2015, eq (36), after Kuttler
! & Wall 2008: with the outer-map residual r_k = G(x_k) - x_k and the
! measured step dx_k = x_k - x_{k-1},
!     omega_k = -<dx_k, dr_k> / <dr_k, dr_k>
! recovers 1/(1-lam) exactly on a scalar map lam*x -- 0.526 damping
! for lam=-0.9 and 10 over-relaxation for lam=+0.9, which the legacy
! rule cannot produce. The residual is read at the sweep write sites
! (fresh field minus the per-frequency snapshot, normalized by the
! stored magnitude like the churn metric); dx is the measured store
! motion between calls, so refresh commits count in the step instead
! of corrupting an omega*r identity. Safeguards: keep the previous
! omega when <dr,dr> collapses (KN_OSGN_EPSG guard), clamp to
! [KN_OSGN_MIN, KN_OSGN_MAX] (VADAT [KN_OSGN_MIN]/[KN_OSGN_MAX]),
! halve and retry once on a non-decreasing residual then fall back to
! the legacy estimator (FG_OSGN_NRET counts the episode), and reset
! the per-slot history when the captured-coefficient fingerprint
! moves -- the map is only the same while populations are held.
! History arrays are allocated only while the flag is armed; the
! FG_ADAPT_OMEGA_V2 block stays as the unaccelerated fallback branch.
!
	LOGICAL, SAVE :: KN_OMEGA_SGN=.FALSE.
	REAL(KIND=LDP), SAVE :: KN_OSGN_MIN=0.05_LDP
	REAL(KIND=LDP), SAVE :: KN_OSGN_MAX=2.0_LDP
	REAL(KIND=LDP), PARAMETER :: KN_OSGN_EPSG=1.0E-8_LDP
!
! Per-slot Aitken history over the store grid (N_COMP,NP,NCF):
! FG_OSGN_XP/XM = store value at the last touched call (the x_k-1;
! -1 marks no valid base), FG_OSGN_RP/RM = the raw residual
! (fresh-snapshot) recorded then. FG_OSGN_C1*/C2*/CD*/T* are the
! current column's write-time capture (fresh T1, snapshot T2,
! normalization denominator, touched flag), folded into the history
! by FG_OSGN_COL_FIN. FG_OSGN_ACC holds the running dot products
! (1: <dx,dr>, 2: <dr,dr>, 3: ||r_cur||^2, 4: ||r_prev||^2) for the
! sweep in progress; FG_OSGN_CF is the column index currently being
! accumulated (0 = none pending). FG_OSGN_GEN counts completed sweep
! starts so the update consumes each residual vector once;
! FG_OSGN_FP is the captured CHI_EXT/ETA_EXT fingerprint for the
! history-reset test. FG_OSGN_W/FG_OSGN_WHYN report the last applied
! omega, the residual norms and the kernel exit for diagnostics.
!
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_XP(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_XM(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_RP(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_RM(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_C1P(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_C1M(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_C2P(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_C2M(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_DP(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FG_OSGN_DM(:,:)
	LOGICAL, ALLOCATABLE :: FG_OSGN_TP(:,:)
	LOGICAL, ALLOCATABLE :: FG_OSGN_TM(:,:)
	INTEGER, SAVE :: FG_OSGN_CF=0
	INTEGER, SAVE :: FG_OSGN_NRET=0
	REAL(KIND=LDP), SAVE :: FG_OSGN_ACC(4)=0.0_LDP
	REAL(KIND=LDP), SAVE :: FG_OSGN_FP(2)=0.0_LDP
	LOGICAL, SAVE :: FG_OSGN_FPSET=.FALSE.
	INTEGER*8, SAVE :: FG_OSGN_GEN=0
	INTEGER*8, SAVE :: FG_OSGN_GUSE=0
	REAL(KIND=LDP), SAVE :: FG_OSGN_W(3)=0.0_LDP
	INTEGER, SAVE :: FG_OSGN_WHYN=0
!
! KN_FORCING_TOL (WP-6, 26-Nov-2026, default FALSE): Eisenstat &
! Walker 1996 (SIAM J. Sci. Comput. 17, 16-32) Choice-2 forcing
! term on the refresh's inner stopping tolerance. The inner solve
! is the lagged-field refresh; the outer residual ||F|| is the
! population demand MAXCH, handed in by SET_FG_FRC_RES ahead of
! each refresh call:
!     eta_k = GAM * (||F_k|| / ||F_{k-1}||)^ALP
!     safeguard: eta_k = max(eta_k, GAM*eta_{k-1}^ALP) whenever that
!       floor exceeds 0.1; eta capped at KN_FRC_ETAMX=0.9.
! KN_RAY_TOL_EFF = clamp(eta_k*KN_FRC_TMAX/KN_FRC_ETAMX,
!   KN_FRC_TMIN, KN_FRC_TMAX), then capped at KN_FRC_CAP =
!   0.1*GS_MATURE_TOL (invariant I2: the field tolerance may not
!   loosen past a tenth of the population gate). The scale maps
!   the forcing term's [0,eta_max] band onto the allowed tolerance
!   band; the cap comes through the setter because this module
!   cannot see CONTROL_VARIABLE_MOD. KN_RAY_TOL_EFF=0 marks "unset"
!   so driver-direct solves fall back to KN_RAY_TOL; the flag-off
!   path never leaves KN_RAY_TOL. KN_FRC_FNEW/FPRV carry the last
!   two demand values, KN_FRC_ETA/RAT/SG record the last update for
!   the ITER_LEDGER frc_* columns (-1/0 = no update yet).
!
	LOGICAL, SAVE :: KN_FORCING_TOL=.FALSE.
	REAL(KIND=LDP), SAVE :: KN_FRC_GAM=0.9_LDP
	REAL(KIND=LDP), SAVE :: KN_FRC_ALP=2.0_LDP
	REAL(KIND=LDP), SAVE :: KN_FRC_TMIN=1.0E-4_LDP
	REAL(KIND=LDP), SAVE :: KN_FRC_TMAX=1.0E-2_LDP
	REAL(KIND=LDP), SAVE :: KN_FRC_CAP=0.0_LDP
	REAL(KIND=LDP), PARAMETER :: KN_FRC_ETAMX=0.9_LDP
	REAL(KIND=LDP), SAVE :: KN_RAY_TOL_EFF=0.0_LDP
	REAL(KIND=LDP), SAVE :: KN_FRC_FNEW=-1.0_LDP
	REAL(KIND=LDP), SAVE :: KN_FRC_FPRV=-1.0_LDP
	REAL(KIND=LDP), SAVE :: KN_FRC_ETA=-1.0_LDP
	REAL(KIND=LDP), SAVE :: KN_FRC_RAT=0.0_LDP
	INTEGER, SAVE :: KN_FRC_SG=0
!
! Boundary-closure audit counters. HBC = HNU_AT_OB/JNU_STORE(1)
! blows up when the boundary J hits its 1D-30 floor, and the moment
! solver's outer boundary row consumes the ratio directly. Track
! the worst |HBC|, the smallest boundary J, and the count of
! non-finite or negative closures per sweep; reported by
! DUMP_FG_INEXT_GS.
!
	REAL(KIND=LDP), SAVE :: FG_MAX_HBC=0.0_LDP
	REAL(KIND=LDP), SAVE :: FG_MIN_JBND=1.0E+30_LDP
	INTEGER*8, SAVE :: FG_N_BADHBC=0
!
! Boundary-intensity and identity counters. FG_N_NEG_BND_I counts
! floored boundary intensities (I+ or I- < 0 or non-finite at the
! outer boundary); FG_N_BND_IDENT counts frequencies where the J/K
! boundary identities (JNU = 0.5*(JPLUS+JMIN)) fail, and
! FG_MAX_BND_RES keeps the worst identity residual.
!
	INTEGER*8, SAVE :: FG_N_NEG_BND_I=0
	INTEGER*8, SAVE :: FG_N_BND_IDENT=0
	REAL(KIND=LDP), SAVE :: FG_MAX_BND_RES=0.0_LDP
!
! OBS-grid restore state (added Oct-2026). The observation-frame
! driver CMF_FLUX builds its own frequency grid (different NCF and
! spacing from the model grid that wrote FGINEXT_GS), so the checkpoint
! cannot be restored by position. SET_FG_GS_OBS_GRID (called by
! CMF_FLUX_SUB_V5 before its frequency loop) stores a copy of the OBS
! grid here; the first-call init then dispatches to
! RESTORE_FG_INEXT_OBS, which remaps the stored I_NEXT field in
! frequency instead of cold-starting it. The (KC,LS) indexing needs
! no remap: OBS reads NP from RVTJ and builds rays via the same IMPAR
! on the same R, so compressing depths and rays coincide with the
! model's.
!
	LOGICAL, SAVE :: GS_OBS_MODE=.FALSE.
	INTEGER, SAVE :: GS_NCF_OBS=0
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: GS_NU_OBS(:)
!
! Diagonal approximate Lambda operator (Olson-Auer-Buchler) extracted
! from the actual non-monotonic formal solution.
!
! For each ray LS and depth grid point I (ray node K=J_PNT(I,LS)):
!   dI_M(K)/dS'(K) = A2(K-1,LS) (K >= 2; 0 at K=1)
!   dI_P(K)/dS'(K) = A2(K,LS) (K <= NI-1)
!                  = dI_M/dS' at K=NI when I_P(NI)=I_M(NI) (non-core
!                    ray or ZERO_FLUX/PNT_SRCE inner boundary)
!                  = 0 when I_P(NI)=I_CORE
! and AV(K,LS)=0.5*(I_P+I_M), so dAV/dS' = 0.5*(dI_P/dS' + dI_M/dS').
! With S' = ETA/chi_hat + Q*I_upwind (Q proportional to 1/chi_hat):
!   dS'/dETA = 1/chi_hat and dS'/dCHI = -S'/chi_hat
! where chi_hat = CHI_RAY (= chi + |GAM|/dLOG_NU, the opacity actually
! used to build DTAU on this ray).
!
! ALO_DJDETA(K) = sum_rays JQW * dAV/dS' / chi_hat (dJ/dETA diag)
! ALO_DJDCHI(K) = sum_rays -JQW * dAV/dS' * S' / chi_hat (dJ/dCHI diag)
! LAMSTAR_DIAG(K) = sum_rays JQW * dAV/dS' (dimensionless Lambda* diag)
!
! Off-diagonal band [SOL_METH=TRI], same construction as
! FG_J_CMF_V13's ALO_*_M/P store: the inward intensity carries the
! source at ray node K-1, dI_M(K)/dS'(K-1) = A1(K-1) + A0(K-1)*A2(K-2)
! (direct response plus the response propagated through K-1), and the
! outward intensity carries S'(K+1) symmetrically. Doubling at
! I_P(NI)=I_M(NI) follows the same rule as the diagonal. The
! non-differentiable dS (Hermite-derivative) terms remain neglected.
! ALO_*_M(K) is dJ(K)/d*(K-1), ALO_*_P(K) is dJ(K)/d*(K+1) -- the
! GET_FG13_ALO_TRI convention. Ray node K+/-1 stands in for depth
! K+/-1, exact only where the ray and model grids coincide.
! Arrays are zeroed on every call (each frequency); ALO_VALID is set
! .TRUE. only after a completed INTEGRAL-method accumulation.
!
! edited by Sean Brennan
!
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: ALO_DJDETA(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: ALO_DJDCHI(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: LAMSTAR_DIAG(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: ALO_DJDETA_M(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: ALO_DJDCHI_M(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: ALO_DJDETA_P(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: ALO_DJDCHI_P(:)
	LOGICAL, SAVE :: ALO_VALID=.FALSE.
	LOGICAL, SAVE :: ALO_TRI_VALID=.FALSE.
	INTEGER, SAVE :: ALO_ND=0
!
! Per-ray captures of OMP-PRIVATE quantities needed by the serial ALO
! accumulation: chi_hat, and the direction-dependent modified source
! S'_M = S + Q*I_M^upwind (inward) / S'_P = S + Q*I_P^upwind (outward).
! Written inside the parallel ray loop (each thread owns its LS column),
! read in the serial J_LOOP afterwards.
!
	REAL(KIND=LDP), ALLOCATABLE :: ALO_CHIHAT_RAY(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: ALO_SPR_M_RAY(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: ALO_SPR_P_RAY(:,:)
!
! edited by Sean Brennan
! Dimensioned NRAY_MAX
!
	REAL(KIND=LDP), ALLOCATABLE :: EE(:)
	REAL(KIND=LDP), ALLOCATABLE :: E0(:)
	REAL(KIND=LDP), ALLOCATABLE :: E1(:)
	REAL(KIND=LDP), ALLOCATABLE :: E2(:)
	REAL(KIND=LDP), ALLOCATABLE :: E3(:)
!
	REAL(KIND=LDP), ALLOCATABLE :: SOURCE_PRIME(:)
	REAL(KIND=LDP), ALLOCATABLE :: S(:)
	REAL(KIND=LDP), ALLOCATABLE :: dS(:)
!
! Knop et al. 2009 (Paper I: A&A 496, 295; Paper II: A&A 501, 813)
! S_tilde REMOVED (07-Sep-2026): Knop's S_tilde carries the I_lambda
! proportional term 4*a_lambda*I. The removed code transplanted that
! wavelength-form term into the frequency-form scheme where its
! coefficient is wrong. See the comment above the formal solution for
! the full justification.
!
	REAL(KIND=LDP) PREVIOUS_FREQ
	REAL(KIND=LDP) VDOP_FRAC_SAV
!
	INTEGER ND_EXT
	INTEGER ND_ADD
	INTEGER NP_MAX
	INTEGER NRAY_MAX
	INTEGER IDMIN,IDMAX
!
	CHARACTER(LEN=10) OLD_SOLUTION_OPTIONS
	CHARACTER(LEN=10) SOLUTION_METHOD
	LOGICAL INSERT
	LOGICAL FIRST_TIME
	LOGICAL NEW_R_GRID
	LOGICAL WRITE_IP
	LOGICAL DIF_OR_ZF
!
	DATA VDOP_FRAC_SAV/-1001.0_LDP/ 	!Absurd value.
	DATA FIRST_TIME/.TRUE./
	DATA PREVIOUS_FREQ/0.0_LDP/
!
! Ceiling applied when I_P/I_M_DEPTH_NEXT are stored for the next
! great iteration's compressing-zone source feedback (SOURCE_PRIME
! picks up ABS(Q)*I_NEXT). Bounds the Gauss-Seidel frequency
! coupling against runaway intensities produced by badly
! unconverged population states. Read from VADAT
! (NONMONO_INEXT_CAP); default 1.0D20 leaves physical
! intensities untouched while stopping Inf/huge feedback.
!
	REAL(KIND=LDP) NONMONO_INEXT_CAP
	DATA NONMONO_INEXT_CAP/1.0E+20_LDP/
!
! Under-relaxation factor for the lagged I_NEXT Gauss-Seidel write.
! The compressing-branch upwind field is fed back into the source on
! the next great iteration; on models with strong compression the
! undamped update (straight replacement) can drive a bounded limit
! cycle or amplify the SE<->RT loop. Writing
!   I_NEXT = OLD + INEXT_RELAX*(NEW - OLD)
! damps the fixed-point map while leaving the fully-converged fixed
! point unchanged (NEW=OLD is still stationary). Cells with no
! prior value (OLD<=0) are filled directly.
!
	REAL(KIND=LDP) INEXT_RELAX
	DATA INEXT_RELAX/0.5_LDP/
!
! KN_ADAPT_RELAX (VADAT [KN_ADAPT_RELAX], default T, set by
! SET_FG_KN_ADAPT): replace the fixed write-back weight with a
! spectral-radius estimate of the outer (sweep+refresh) fixed-point
! map. rho_est is the ratio of successive refresh residual maxima
! (the dominant-mode contraction factor of the lagged map); the
! weight is omega = 1/(1+rho_est), so a non-contracting or
! sign-flipping dominant mode (rho_est >= 1) is damped to <= 1/2
! while a contracting map recovers toward the full update.
! KN_RF_RESID_PRV carries the previous call's residual maximum.
!
	LOGICAL KN_ADAPT_RELAX
	DATA KN_ADAPT_RELAX/.TRUE./
	REAL(KIND=LDP) KN_RF_RESID_PRV
	DATA KN_RF_RESID_PRV/-1.0_LDP/
!
! ----------------------------------------------------------------------
! Per-ray Knop refresh store (added Oct-2026).
!
! The original lagged design advanced the compressing-branch coupling
! one frequency bin per great iteration: at frequency k the solver
! read I_NEXT(k+1) written during the PREVIOUS sweep. With ~4e4
! frequency bins and |GAM|/dLOG_NU >> CHI inside the interaction
! shell, the red->blue information chain requires ~NCF great
! iterations to mature -- this is the structural reason the KNOP
! models never reached the 5% GS maturity gate.
!
! Knop, Hauschildt & Baron (2009b, Paper II, Sect. 3.2) instead
! converge the wavelength boundary-value problem inside the formal
! solution for a fixed source function, ordering the solution to
! follow the information flow (blue->red where GAM>=0, red->blue
! where GAM<0). This block implements that scheme as a post-sweep
! per-ray re-solve: during the main frequency sweep the solver stores
! (per frequency) the extended-grid opacity/emissivity, the
! scattering term, the frequencies and the sign-dependent dLOG_NU
! values. After the sweep, FG_KNOP_REFRESH_V1 re-solves each ray's
! full (space,frequency) intensity field with alternating-direction
! sweeps until the coupled field is converged, and writes the result
! back into I_P_DEPTH_NEXT/I_M_DEPTH_NEXT (the same in-place store),
! so the next great iteration sees a converged upwind field.
!
! FG_NU_NEXT: nu(k+1) for the current sweep call, set per frequency by
! the caller (SET_FG_NU_NEXT) so compressing cells can use the correct
! asymmetric spacing ln(nu_k/nu_{k+1}).
!
	REAL(KIND=LDP) FG_NU_NEXT
!
! FG_FREQ_MATCH: VADAT DO_NONMONO_FREQ_MATCH (default F, set by
! SET_FG_FREQ_MATCH). At compressing ray points the lagged upwind
! bin is rematched from the adjacent slot to the slot containing
! the characteristic foot, n = |GAM|*dZ/DLN bins along the ray, and
! the frequency derivative spans the matched log range. Once the
! per-cell comoving drift exceeds one bin the +1 stencil
! extrapolates the derivative -- the oscillatory-eigenvalue regime
! of Ceulemans et al. (2025, JQSRT 343). NM_RAY/DLN_RAY are
! OMP-private per-ray work arrays, filled each frequency call;
! defaults (offset 1, DLN_N_SAV) reproduce the pre-match stencil.
!
	LOGICAL FG_FREQ_MATCH
	DATA FG_FREQ_MATCH/.FALSE./
	INTEGER, ALLOCATABLE :: NM_RAY(:)
	REAL(KIND=LDP), ALLOCATABLE :: DLN_RAY(:)
!
! DO_KNOP_REFRESH: VADAT-controlled switch (default TRUE when
! DO_NONMONO_KNOP). Set by SET_FG_KNOP_REFRESH from
! RD_CONTROL_VARIABLES. FALSE reproduces the original lagged
! behaviour for A/B testing.
!
	LOGICAL DO_KNOP_REFRESH
!
! PRINT_KNOP_DEBUG: VADAT-controlled switch ([PRINT_KNOP_DEBUG],
! default FALSE) set by SET_FG_KNOP_DEBUG. Gates the verbose
! diagnostic tables (e.g. the I_NEXT depth-mapping dump, O(NP*NI)
! lines) that flood OUTGEN on fine ray grids. The checks behind
! those tables still run; anomalies print an error regardless.
!
	LOGICAL PRINT_KNOP_DEBUG
!
! Captured per-frequency sweep inputs (allocated when the compressing
! store is built; sized by the actual ND_EXT/NCF_IN of the model).
! KN_CHI_EXT/KN_ETA_EXT are the pre-chi_hat opacity/emissivity on the
! extended grid. Single precision (default REAL): the full-depth,
! full-frequency input store needs ~2*ND_EXT*NCF_IN*4 B which is
! ~300 MB for a typical model -- 4x cheaper than the equivalent
! double store and consistent with the requested memory target.
!
	REAL, ALLOCATABLE :: KN_CHI_EXT(:,:)
	REAL, ALLOCATABLE :: KN_ETA_EXT(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: KN_FREQ(:)
	REAL(KIND=LDP), ALLOCATABLE :: KN_DLN_P(:)  !ln(nu_{l-1}/nu_l) expanding (backward span)
	REAL(KIND=LDP), ALLOCATABLE :: KN_DLN_N(:)  !ln(nu_l/nu_{l+1}) compressing (forward span)
	REAL(KIND=LDP), ALLOCATABLE :: KN_DBB(:)
	REAL(KIND=LDP), ALLOCATABLE :: KN_IC(:)
!
! Monotone-cubic coefficients (log space, extended grid) for the
! captured opacities -- the same kernels the in-sweep solve applies
! via CHI_COEF/ETA_COEF. Filled by FG_KNOP_REFRESH_V1 each call.
!
	REAL(KIND=LDP), ALLOCATABLE :: KN_CHI_COEF(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE :: KN_ETA_COEF(:,:,:)
!
! Scalar state captured at grid-build time.
!
	INTEGER KN_ND,KN_NP,KN_NC,KN_NCF,KN_ND_EXT
	CHARACTER(LEN=12) KN_INNER_METH
	CHARACTER(LEN=6) KN_METHOD_SAV
! INSERT is part of the discrete operator (it selects the
! unclamped DTAU branch in the sweep), so the refresh capture
! must carry it alongside METHOD (30-Oct-2026 audit).
	LOGICAL KN_INSERT_SAV
	REAL(KIND=LDP), ALLOCATABLE :: KN_R(:),KN_P(:)
!
! Debug/audit coefficient dumps (KNOP audit phase 2). Per-(ray point,
! frequency) copies of the discrete operator as actually built by the
! production code: KN_DBG_* hold the in-sweep values (FG_J_CMF_NONMONO_V1),
! KR_DBG_* the refresh values (KNOP_RAY_SOLVE_V1). The refresh contained
! routines cannot be probed from outside, and the audit's coefficient A/B
! requires the real built coefficients rather than a re-implementation.
! Allocated only by unit-test drivers -- production leaves them
! unallocated, so the guarded write sites cost nothing there.
! KN_DBG_LS selects the ray (-1 = off).
!
	INTEGER KN_DBG_LS
        real(kind=ldp), allocatable :: kn_replay_omega(:,:)
        integer :: kn_replay_count(2)=0,kn_replay_used(2)=0
        integer :: kn_replay_ls=-1,kn_replay_refresh=-1
        integer :: kn_stage_ls=-1,kn_stage_ray=-1
        logical :: kn_stage_enabled=.false.
        logical :: kn_impose_imni=.false.
        real(kind=ldp), allocatable :: kn_impose_row(:)
        integer(kind=8) :: kn_diag_refresh=0_8
        character(len=4096) :: kn_replay_path=''
	INTEGER, ALLOCATABLE :: KN_DBG_NM(:,:),KN_DBG_KC1(:,:),
	1   KN_DBG_KC2(:,:),KR_DBG_NFM(:,:),KR_DBG_IKC1(:,:),
	2   KR_DBG_IKC2(:,:),KR_DBG_JPR1(:,:),KR_DBG_JPR2(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: KN_DBG_CHIH(:,:),KN_DBG_Q(:,:),
	1   KN_DBG_DCHR(:,:),KN_DBG_DTAU(:,:),KN_DBG_SPM(:,:),
	2   KN_DBG_SPP(:,:),KN_DBG_WX(:,:),KN_DBG_DLNM(:,:),
	3   KN_DBG_IMPR(:,:),KN_DBG_IPPR(:,:),
	4   KN_DBG_A0(:,:),KN_DBG_A1(:,:),KN_DBG_A2(:,:),
	5   KN_DBG_A3(:,:),KN_DBG_A4(:,:),KN_DBG_SR(:,:),
	4   KR_DBG_CHIH(:,:),KR_DBG_Q(:,:),KR_DBG_DCHR(:,:),
	5   KR_DBG_DTAU(:,:),KR_DBG_WX(:,:),KR_DBG_DLNM(:,:),
	6   KR_DBG_SPM(:,:),KR_DBG_SPP(:,:),KR_DBG_A0(:,:),
	7   KR_DBG_A1(:,:),KR_DBG_A2(:,:),KR_DBG_A3(:,:),KR_DBG_A4(:,:),
	8   KR_DBG_FLDM(:,:),KR_DBG_FLDP(:,:),KR_DBG_SR(:,:)
!
! KN_DBG_INEXTM/KN_DBG_INEXTP(i,l): the lagged I_NEXT value actually
! interpolated from the store for inward/outward compressing cells.
! Set to the store read inside the compressing branch only; left at the
! driver-initialised sentinel elsewhere so a gated (no-slot) cell is
! distinguishable from an active cell whose store happens to read ~0.
! Allocated only by unit-test drivers; production leaves them
! unallocated and pays nothing.
!
	REAL(KIND=LDP), ALLOCATABLE :: KN_DBG_INEXTM(:,:),KN_DBG_INEXTP(:,:)
!
! KN_DBG_NDON(i,l): donor-access counter for the expanding-frequency
! branch. Incremented inside each .GT.0 donor-read site, so a cell
! with GAM=0 can only trip it if the exact-zero guard is bypassed.
! Allocated only by unit-test drivers; production leaves it
! unallocated and pays nothing.
!
	INTEGER, ALLOCATABLE :: KN_DBG_NDON(:,:)
!
	LOGICAL KN_STORE_READY
	LOGICAL KN_RF_WARNED
!
! Convergence controls / diagnostics for the per-ray fixed-point
! iteration. KN_RAY_TOL: maximum relative overwrite change per pass
! (values below 1e-25 carry no flux and are floored in the metric).
! KN_RAY_MAXPASS: alternating-direction pass cap per direction field.
! KN_MAX_THREADS: OMP thread cap for the refresh loop -- the per-ray
! work arrays scale as NI*NCF and each thread allocates its own copy,
! so this bounds refresh memory at ~KN_MAX_THREADS*NI*NCF*8 B.
!
	REAL(KIND=LDP) KN_RAY_TOL
! KN_RAY_BULK_TOL (VADAT [KN_RAY_BULK_TOL], set by SET_FG_KN_OPTS;
! default 6.0E-2 under DO_NONMONO_KNOP, 0 = off otherwise): residual
! floor on the bulk exit (IXIT=2). The bad-fraction test alone let
! rays exit converged at residual ~5E-2 -- one capped commit step
! from the fixed point -- which pinned the refresh residual just
! above the maturity gate and ratcheted the store through
! WRITE_STORE_CAP (5.19-5.24E-2 vs tol 2E-3, 8-12
! nc-capped commits per refresh). The KNOP default sits above the
! measured 5.2E-2 floor so floored rays can still exit and commit;
! the earlier 2.5E-2 default left every such ray to stall/cap while
! the commit gate refused it. A floored bulk exit is also accepted
! at the commit gate. <=0 disables the new term.
!
	REAL(KIND=LDP) KN_RAY_BULK_TOL
	INTEGER KN_RAY_MAXPASS,KN_MAX_THREADS
	REAL(KIND=LDP) KN_RF_RESID
!
! FG_RF_DCHG: retained-field delta of the last refresh -- the
! max relative change between the in-sweep lagged store (the
! field the populations saw) and the field committed by
! WRITE_STORE, using the same per-frequency peak floor as the
! residual metrics. FG-side analogue of MOM_RF_DCHG; the
! population gate reads it when deciding whether the refresh
! actually moved the field it will gate on.
!
	REAL(KIND=LDP) FG_RF_DCHG
!
! FG_RF_PEND (audit Issue 3): max relative change the refresh
! PROPOSED but did not retain -- the FG_RAY_DCH of every ray whose
! commit was vetoed (jump-reject or non-converged reject). A ray
! whose converged field never reached the store means the retained
! field still owes that delta, so the maturity export must see it:
! GET_FG_GS_MATURITY folds this into RF_DCHG and GS_MAX_ALL then
! cannot read mature on an unretained generation.
!
	REAL(KIND=LDP) FG_RF_PEND
!
! WP-3 [KN_GATE_COMMIT_RES] (26-Nov-2026): committed-state
! verification. After WRITE_STORE / WRITE_STORE_CAP the ray runs
! one non-committing L_QP pass seeded from the store it just
! wrote; the pass max-norm accumulates into FG_RF_COMMIT_RES and
! the bad-cell census lands in the per-ray slots
! FG_NBAD_CM_RAY/FG_NTOT_CM_RAY, summed to FG_GS_NBAD_CM/
! FG_GS_NTOT_CM at refresh end. The maturity gate in
! SOLVE_FOR_POPS then reads the store it actually kept rather
! than the best-pass residual the solve reported -- a capped or
! otherwise off-fixed-point commit holds the gate instead of
! certifying on the solve's own residual. FG_GS_NTOT_CM=-1 means
! no committed census exists (flag off or nothing written), so
! the gate falls back to the legacy pre-commit metrics.
!
	LOGICAL KN_GATE_COMMIT_RES
	REAL(KIND=LDP) FG_RF_COMMIT_RES
	INTEGER*8 FG_GS_NBAD_CM,FG_GS_NTOT_CM
	INTEGER*8, ALLOCATABLE, SAVE :: FG_NBAD_CM_RAY(:)
	INTEGER*8, ALLOCATABLE, SAVE :: FG_NTOT_CM_RAY(:)
!
! WP-4 [KN_STORE_LS] (26-Nov-2026): residual-descent backtracking
! on the provisional commit. Instead of the fixed FG_COMMIT_NC
! rate limit, a non-certified ray tries store blends
! old + alpha*(fresh-old) for alpha = 1, 0.5, 0.25, 0.125 and
! accepts the first whose committed-state residual (the WP-3
! verify) beats the retained store's own. FG_COMMIT_NC is only
! the floor of the ladder; a rung at NC itself is appended when
! it falls below 0.125. If no rung descends the store keeps its
! pre-refresh generation and the ray counts as an LS rejection.
! Census: FG_LS_HIST bins the accepted alpha (1/0.5/0.25/0.125/
! NC-floor), FG_LS_REJ counts rejections, FG_LS_R0/FG_LS_R1 sum
! the baseline and accepted residuals for the refresh epilogue,
! and FG_RAY_LSA records the accepted alpha per ray (-1 never
! ran the search, -2 rejected).
!
	LOGICAL FG_STORE_LS
	INTEGER FG_LS_HIST(5),FG_LS_REJ,FG_LS_N
	REAL(KIND=LDP) FG_LS_R0,FG_LS_R1
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: FG_RAY_LSA(:)
!
! KN_RF_TOT_MB: total refresh memory budget (MB) across all OMP
! threads. Each thread in KNOP_RAY_SOLVE_V1 can hold ~80 B per
! (depth,frequency) cell (8-array coefficient pack + FLD + work), so
! the thread count is reduced when threads*budget would exceed this.
!
	REAL(KIND=LDP) KN_RF_TOT_MB
!
! KN_RAY_MAX_INS: per-interval cap on the Doppler-driven ray-point
! insertion. Unbounded INT(T1) can overflow the counter on a huge
! velocity jump and produce an arbitrarily long ray.
!
	INTEGER KN_RAY_MAX_INS
!
! KN_RAY_PACK_MB: per-thread memory cap (MB) on the pass-invariant
! coefficient pack used by KNOP_RAY_SOLVE_V1. The pack is
! 8*NI*NCF*8 B per thread; above this cap (or on allocation failure)
! the per-pass BUILD_FREQ rebuild is used instead, preserving the
! previous behaviour exactly.
!
	REAL(KIND=LDP) KN_RAY_PACK_MB
!
! KN_RAY_OMEGA: under-relaxation applied to each overwrite inside the
! refresh marches. The unrelaxed fixed-point map develops a ~-1
! eigenvalue limit cycle at isolated cells (observed: residual
! stalls at ~0.14, period-4 oscillation); damping the write leaves
! the fixed point unchanged but contracts the cycle.
!
	REAL(KIND=LDP) KN_RAY_OMEGA
!
! FG_ORD_SWEEP: VADAT [KN_RAY_ORDERED] (VADAT default F since
! WP-1; the DATA init below matched it on 30-Nov-2026 -- before
! that the .TRUE. init was a driver-poke sentinel, so non-VADAT
! drivers silently diverged from production; audit Finding B).
! Selects the ordered refresh march of
! SWEEP_FLD_ORD: rows are marched along the characteristic in space
! and the per-row wavelength direction follows sign(GAM) -- the
! physically ordered Gauss-Seidel scheme of Knop et al. (2009,
! Paper II Sec. 2). Only the spatially downwind slope corner
! (the lagged C terms of their Eqs. 31/32) and the deeper half of
! the compressing JPR interpolant stay lagged, instead of half of
! every strong coupling each alternating pass. Requires the
! coefficient pack and NI>=3; otherwise SWEEP_FLD keeps running.
! F restores the alternating scheme for A/B testing.
!
	LOGICAL FG_ORD_SWEEP
!
! FG_ORD_SWEEP_SET (KNOP ray-solver source audit, Finding B,
! 30-Nov-2026): provenance flag -- set only by SET_FG_ORD_SWEEP
! (the VADAT KN_RAY_ORDERED read or an explicit driver call;
! direct-poke drivers route through the setter). The -1
! order-mode resolution reports it, so a solve that inherited the
! DATA default is loud rather than silent. No abort: with the
! default aligned to VADAT an unset flag resolves to the
! production mode anyway, and the solve runs inside the OMP ray
! loop where a stop is inappropriate.
!
	LOGICAL FG_ORD_SWEEP_SET
!
! FG_ORD_BANNER_DONE: one-shot guard for the resolution banner in
! KNOP_RAY_SOLVE_V1 (per-ray under OpenMP; print once per
! process).
!
	LOGICAL FG_ORD_BANNER_DONE
!
! FG_ORD_MODE: VADAT [KN_RAY_ORDER_MODE] (default -1 = follow
! FG_ORD_SWEEP, set by SET_FG_ORD_MODE). Order-mode selector for
! the refresh march (WP-2): 0 = legacy ordered SWEEP_FLD_ORD,
! 1 = frequency-major alternating SWEEP_FLD, 2 = frequency-major
! with the first pass marched down the ray's dominant coupling
! sign (uniform-compressing starts descending, so the L+NFM
! donor column is always fresh; mixed and uniform-expanding rays
! keep the mode-1 ascending start), 3 = SCC/topological --
! reserved, CHECK_PARAM_CONSISTENCY stops it until mode 2 is
! measured on mixed rays. The -1 sentinel preserves the legacy
! mapping for drivers that poke FG_ORD_SWEEP directly
! (T -> mode 0, F -> mode 1); the VADAT read resolves it to a
! concrete mode before SET_FG_ORD_MODE runs.
!
	INTEGER FG_ORD_MODE
!
! FG_FRESH_DIAG: VADAT [KN_FRESH_DIAG] (default F, set by
! SET_FG_FRESH_DIAG). Per-ray per-pass census of the |Q| donor
! weight read from a not-yet-updated cell -- the quantity the
! SWEEP_FLD_ORD header comment claimed was zero. The alternating
! sweep counts a row's whole donor share stale when the pass
! direction leaves the coupled column pending (compressing on
! ascending passes, expanding on descending); the ordered march
! counts the JPR share on the unmarched side of the front (WINX
! on the I_M march). Stored in KN_FRESH_FR(pass,dir,ray) with
! dir 1=I_M, 2=I_P and printed per pass on LUER. Diagnostic
! only; the solve is unchanged.
!
	LOGICAL FG_FRESH_DIAG
	REAL(KIND=LDP), ALLOCATABLE :: KN_FRESH_FR(:,:,:)
	INTEGER, SAVE :: KN_FRESH_MAXP=0
!
! FG_ORD_AITKEN: VADAT [KN_ORD_AITKEN] (default F, set by
! SET_FG_AITKEN). When T, SWEEP_FLD_ORD applies a guarded Aitken
! delta-squared extrapolation to the field iterate at each pass
! boundary, targeting the marginally contractive (|Q|->1) cells at
! strong compressions that otherwise stall the march against the
! bulk-maturity exit. Restarted-Aitken convention: the extrapolated
! iterate replaces the pass result, so the next pass marches from
! the accelerated state. Guards: significant cells only, |delta
! ratio|<1, positive and capped output; allocation failure disables
! the acceleration for that solve silently.
!
	LOGICAL FG_ORD_AITKEN
!
! FG_ORD_AA: VADAT [KN_ORD_AA] (default F, set by SET_FG_ORD_AA).
! Safeguarded type-II Anderson acceleration of the ordered pass
! iterate inside SWEEP_FLD_ORD, mirroring the runtime-tested MOM
! refresh AA (mom_j_cmf_nonmono_v1.f): residual-weighted Gram
! system, non-affine cell exclusion, Tikhonov ridge, ||corr||>||f||
! veto, 10|f| per-cell cap, positivity fallback. FG_ORD_AA_M is
! the secant depth [KN_ORD_AA_M, default 2]; pairs kept = M+1.
! On top of the MOM guards a residual-acceptance rollback restores
! the pre-mix iterate when the next pass does not improve.
!
	LOGICAL FG_ORD_AA
	INTEGER FG_ORD_AA_M
!
! FG_ORD_P2DAMP: VADAT [KN_ORD_P2DAMP] (default F, set by
! SET_FG_ORD_P2DAMP). Per-cell period-2 collapse inside
! SWEEP_FLD_ORD: after FG_ORD_P2N [KN_ORD_P2N, default 2]
! consecutive sign flips of (VNEW-VOLD) at a significant cell, the
! commit becomes the bracket midpoint -- sqrt(VOLD*VNEW) when both
! endpoints are positive, 0.5*(VOLD+VNEW) otherwise -- which is the
! exact fixed point of a pure multiplicative lambda=-1 mode and a
! bounded step inside the bracket in general. Releases after
! FG_ORD_P2REL [KN_ORD_P2REL, default 3] flip-free passes. The
! state costs 3 B per cell as int*1 arrays, allocated per ray
! solve, so the ~80 B/cell thread budget at KN_RF_TOT_MB is
! effectively unchanged.
!
	LOGICAL FG_ORD_P2DAMP
	INTEGER FG_ORD_P2N,FG_ORD_P2REL
!
! FG_NI1_FULL: VADAT [KN_NI1_FULL] (default T since
! 26-Nov-2026, was F; set by SET_FG_NI1_FULL). Certify a
! production NI=1 ray KN_CS_FULL with reason 0 inside
! KNOP_RAY_SOLVE_V1's early-return branch instead of leaving it
! KN_CS_INV: a single-point ray has no marchable transfer
! domain, so there is nothing to converge and vacuous FULL is
! the honest class. With F the legacy INV census entry stands
! and the ray holds FG_RF_ALL_CONV FALSE through the explicit
! no-INV conjunct.
!
	LOGICAL FG_NI1_FULL
!
! FG_NI1_FULL_BANNER_DONE (KNOP ray-solver source audit, Finding
! A, 30-Nov-2026): one-shot guard for the effective-value banner
! at first use inside KNOP_RAY_SOLVE_V1 -- a driver that
! bypassed the VADAT read inherits the DATA default, and the
! banner surfaces what actually governs the solve.
!
	LOGICAL FG_NI1_FULL_BANNER_DONE
!
! KN_RAY_STALL: VADAT [KN_RAY_STALL] (default 0.98, set by
! SET_FG_STALL_LIM). Same-direction residual ratio above which a
! pass counts toward the NSTALL early exit. The 0.90 setting
! quit rays still contracting at up to 10% per pass; those rays
! held nearly all the unconverged cells in the 2.82d cold
! validation (exit census), so the default was raised toward the
! flat-pass limit after the KN_RAY_STALL=0.98 arm cut the
! unconverged fraction ~40x at matched iterations.
!
	REAL(KIND=LDP) KN_RAY_STALL
!
! Per-refresh AA counters, accumulated under OMP CRITICAL in
! SWEEP_FLD_ORD and summarised by FG_KNOP_REFRESH_V1.
!
	INTEGER*8 KN_AA_APP,KN_AA_VETO,KN_AA_REJ,KN_AA_SNG
! Per-pass convergence history of the refresh (max over rays of the
! overwrite residual at each alternating-direction pass). Diagnostic
! only; updated under OMP CRITICAL inside SWEEP_FLD.
!
	REAL(KIND=LDP), ALLOCATABLE :: KN_RES_PASS(:)
!
! Per-frequency count of (ray,field) pairs whose last completed pass
! still had an above-tolerance overwrite residual at that frequency.
! Diagnostic only; accumulated under OMP CRITICAL in
! KNOP_RAY_SOLVE_V1 and summarised by FG_KNOP_REFRESH_V1. Used to
! locate the strongly-coupled frequency runs for the block-GS
! redesign (cmfgen_obsidian/audits/BLOCK_GS_DESIGN.md).
!
	INTEGER, ALLOCATABLE :: KN_HOT_CNT(:)
!
	SAVE
!
	DATA FG_NU_NEXT /-1.0_LDP/
	DATA DO_KNOP_REFRESH /.TRUE./
	DATA PRINT_KNOP_DEBUG /.FALSE./
	DATA KN_STORE_READY /.FALSE./
	DATA KN_RF_WARNED /.FALSE./
	DATA KN_RAY_TOL /2.0E-03_LDP/
	DATA KN_RAY_BULK_TOL /0.0_LDP/
	DATA KN_RAY_OMEGA /1.0_LDP/
	DATA FG_ORD_SWEEP /.FALSE./
	DATA FG_ORD_SWEEP_SET /.FALSE./
	DATA FG_ORD_BANNER_DONE /.FALSE./
	DATA FG_ORD_MODE /-1/
	DATA FG_FRESH_DIAG /.FALSE./
	DATA FG_ORD_AITKEN /.FALSE./
	DATA FG_ORD_AA /.FALSE./
	DATA FG_ORD_AA_M /2/
	DATA FG_ORD_P2DAMP /.FALSE./
	DATA FG_ORD_P2N /2/,FG_ORD_P2REL /3/
	DATA FG_NI1_FULL /.TRUE./
	DATA FG_NI1_FULL_BANNER_DONE /.FALSE./
	DATA KN_RAY_STALL /0.98_LDP/
	DATA KN_AA_APP /0_8/,KN_AA_VETO /0_8/,KN_AA_REJ /0_8/,
	1     KN_AA_SNG /0_8/
	DATA KN_DBG_LS /-1/
	DATA KN_RAY_MAXPASS /60/
	DATA KN_MAX_THREADS /16/
	DATA KN_RAY_PACK_MB /2048.0_LDP/
	DATA KN_RF_TOT_MB /32768.0_LDP/
	DATA KN_RAY_MAX_INS /256/
	DATA KN_ND /0/,KN_NP /0/,KN_NC /0/,KN_NCF /0/,KN_ND_EXT /0/
	DATA KN_RF_RESID /0.0_LDP/
	DATA FG_RF_DCHG /0.0_LDP/
	DATA FG_RF_PEND /0.0_LDP/
!
! WP-3 committed-state gate: default T so a committed write is
! always re-measured unless VADAT opts out (KN_GATE_COMMIT_RES).
!
	DATA KN_GATE_COMMIT_RES /.TRUE./
	DATA FG_RF_COMMIT_RES /-1.0_LDP/
	DATA FG_GS_NBAD_CM /0_8/,FG_GS_NTOT_CM /-1_8/
!
! WP-4 store line search: default T so provisional commits are
! accepted by residual descent rather than the fixed NC bound;
! VADAT F (KN_STORE_LS) restores the WRITE_STORE_CAP path
! exactly.
!
	DATA FG_STORE_LS /.TRUE./
	DATA FG_LS_HIST /5*0/,FG_LS_REJ /0/,FG_LS_N /0/
	DATA FG_LS_R0 /0.0_LDP/,FG_LS_R1 /0.0_LDP/
!
! KNOP_DUMP_TOPO: diagnostic-only topology-checkpoint hook (P1-T1h).
! When set, FG_KNOP_REFRESH_V1 calls DUMP_KNOP_TOPO_V1 once, at the
! serial point just before the OpenMP ray loop (after the frozen
! KN_CHI_COEF/KN_ETA_COEF rebuild and the JMP_SIB sibling references
! are built). The dump serialises only the geometry/ray/frequency/
! dimension/configuration state needed to rebuild the fixed-opacity
! transport dependency TOPOLOGY plus store fingerprints; it omits the
! ~300 MB opacity packs because they set Jacobian weights, not the
! sparsity pattern. Default .FALSE. leaves production behaviour
! unchanged; only diagnostic drivers set it. The checkpoint is a
! topology record, not a portable offline operator checkpoint. It is
! declared last so existing module-variable offsets are preserved.
!
	LOGICAL, SAVE :: KNOP_DUMP_TOPO
	DATA KNOP_DUMP_TOPO /.FALSE./
!
! KN_FREEZE_COEF: diagnostic-only fixed-coefficient mode (failure
! isolation). When T, the KN_CHI_EXT/KN_ETA_EXT snapshots captured
! during the frequency sweep are written only on the first complete
! pass and then held fixed, so every FG_KNOP_REFRESH_V1 call rebuilds
! KN_CHI_COEF/KN_ETA_COEF from identical inputs. The main sweep still
! uses the live CHI_EXT/ETA_EXT; only the refresh's coefficient
! snapshot is pinned, which isolates the refresh fixed-point operator
! from population-opacity drift. KN_COEF_FROZEN marks that the first
! capture completed. SAVE vars reinitialise on a fresh process, so a
! warm restart captures checkpoint-consistent coefficients once and
! freezes them thereafter. Default .FALSE. preserves production
! behaviour; set via SET_FG_FREEZE_COEF ([KN_FREEZE_COEF]).
!
	LOGICAL, SAVE :: KN_FREEZE_COEF
	LOGICAL, SAVE :: KN_COEF_FROZEN
	DATA KN_FREEZE_COEF /.FALSE./
	DATA KN_COEF_FROZEN /.FALSE./
!
! KN_CENS_*: ordered-march branch census (failure isolation). Each
! ray's KNOP_RAY_SOLVE_V1 runs under OpenMP and solves the I_M
! (inward) and I_P (outward) fields through either SWEEP_FLD_ORD (when
! ORD_SWEEP = FG_ORD_SWEEP .AND. HAVE_PACK .AND. NI>=3 holds) or the
! alternating SWEEP_FLD. These counters record the branch actually
! taken per channel so branch use is auditable post hoc rather than
! inferred from the input flag. Reset once per FG_KNOP_REFRESH_V1
! call before the ray loop; accumulated with OMP atomics.
!
	INTEGER*8, SAVE :: KN_CENS_ORD_RAY
	INTEGER*8, SAVE :: KN_CENS_UNO_RAY
	INTEGER*8, SAVE :: KN_CENS_SFM
	INTEGER*8, SAVE :: KN_CENS_SFOM
	INTEGER*8, SAVE :: KN_CENS_SFP
	INTEGER*8, SAVE :: KN_CENS_SFOP
	DATA KN_CENS_ORD_RAY /0_8/,KN_CENS_UNO_RAY /0_8/
	DATA KN_CENS_SFM /0_8/,KN_CENS_SFOM /0_8/
	DATA KN_CENS_SFP /0_8/,KN_CENS_SFOP /0_8/
!
! KN_Q_RESID: diagnostic-only independent fixed-point residual
! (failure isolation, P1-T1c). When T, each ray's KNOP_RAY_SOLVE_V1
! re-applies exactly one sweep pass to a scratch copy of each
! channel's converged field after the production solve and commit
! decisions are final; the pass residual is ||T(FLD)-FLD|| for the
! map the solve ran, measured without touching the lagged store.
! Distinct from GS_MAXCHG (store-to-store drift across refreshes)
! and from RES_M/RES_P (the production solve's own last-pass
! change). KN_Q_LS carries the per-ray max over the two channels;
! FG_KNOP_REFRESH_V1 reports its max in the refresh summary.
! Default .FALSE. preserves production behaviour and cost; set via
! SET_FG_Q_RESID ([KN_Q_RESID]).
!
	LOGICAL, SAVE :: KN_Q_RESID
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_Q_LS(:)
!
! Per-ray, per-channel Q detail (diagnostic). Channel index 1 is
! the inward (M) verify pass and 2 the outward (P) pass. KN_QA_J/L
! locate the argmax cell (depth,freq) via the sweep's WRC tracker;
! KN_QA_VOLD is the pre-pass production field value, KN_QA_VN the
! post-pass scratch value and KN_QA_VM the column peak the sweep's
! VMAXF used, so floor dominance of the DCELL denominator
! MAX(VOLD,1.0E-4*VMAXF(L)) is auditable after the fact. KN_Q_LS
! stays the per-ray max over channels for distribution statistics.
!
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_QA_Q(:,:),KN_QA_VOLD(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_QA_VN(:,:),KN_QA_VM(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_QA_J(:,:),KN_QA_L(:,:)
!
! Per-ray production-solve context for the Q argmax report
! (diagnostic, same [KN_Q_RESID] scope): channel 1 is the inward
! (M) sweep and 2 the outward (P) sweep. KN_PA_RES/IX/NP/OMG hold
! RES_M/RES_P, IXIT_M/IXIT_P, NP_M/NP_P and the OMEGA_RAY value
! each sweep left at exit, so the production side of the
! stage-mismatched comparison is reported per channel instead of
! only as the RES_LS max. Each ray writes only its own LS slot.
!
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_PA_RES(:,:),KN_PA_OMG(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_PA_IX(:,:),KN_PA_NP(:,:)
!
! Six-class per-ray convergence status (Phase 2.15, 20-Nov-2026).
! IXIT remains the raw exit-code telemetry; the authoritative
! certification decision is KN_CERTIFY's class:
!
!   KN_CS_FULL  : production residual <= KN_RAY_TOL on both
!                 channels AND the independent one-pass verify
!                 residual <= KN_RAY_TOL on both channels. Only
!                 this class may take the ordinary WRITE_STORE
!                 converged path.
!   KN_CS_BULK  : a bulk exit fired under a positive
!                 KN_RAY_BULK_TOL floor (RES<=BTOL) but the strict
!                 RES<=TOL contract is unmet. Provisional store
!                 updates (WRITE_STORE_CAP) are allowed; never a
!                 converged commit.
!   KN_CS_ITLIM : iteration-limit exit.
!   KN_CS_STAG  : stall/plateau exit, or a nominal residual exit
!                 whose independent verify residual failed.
!   KN_CS_DIV   : finite numerical runaway / diverged iterate.
!   KN_CS_INV   : non-finite residual, missing or invalid verify
!                 result, unset exit code, allocation failure or
!                 missing field -- fail closed.
!
! Codes are severity-ordered so MAX over the two channels yields
! the ray status. KN_CS_LS carries the per-ray class and
! KN_CS_REA the reason code (0 ok, 1 verify failed, 2 verify
! missing/invalid, 3 non-finite residual, 4 alloc failure,
! 5 unset/inconsistent exit, 6 diverged).
!
	INTEGER, PARAMETER :: KN_CS_FULL=0,KN_CS_BULK=1,
	1   KN_CS_ITLIM=2,KN_CS_STAG=3,KN_CS_DIV=4,KN_CS_INV=5
	INTEGER, ALLOCATABLE, SAVE :: KN_CS_LS(:),KN_CS_REA(:)
!
! KN_CERT_CONV (VADAT [KN_CERT_CONV], default TRUE): require the
! independent Q verify inside the FULL_CONVERGENCE contract.
! Missing or invalid verification can then never certify. Set F
! only to reproduce pre-certification behaviour; the status is
! still recorded honestly either way.
! KN_CERT_DIAG (VADAT [KN_CERT_DIAG], default FALSE): one
! machine-readable KN-CS record per ray per refresh.
!
	LOGICAL, SAVE :: KN_CERT_CONV
	LOGICAL, SAVE :: KN_CERT_DIAG
!
! KN_QC_* cell-level Q statistics (diagnostic): every DCELL
! computed inside MARCH/SWEEP_FLD_ORD during the verify passes
! is accumulated per ray and channel (1=M inward, 2=P outward),
! so the distribution answers whether the one-pass map defect is
! localized or population-wide rather than reporting only
! per-ray maxima. KN_QC_HIST bins log10(DCELL) at 0.1 dex from
! 1e-30 to 1e10 (bins 3..402), bin 1 holds DCELL<=0 and bin 403
! holds DCELL>=1e10; reported quantiles are bin-edge estimates
! with ~+/-12% relative resolution, while KN_QC_MAX, the
! threshold counts KN_QC_NT and the cell argmax table KN_QA_*
! are exact.
! Race fix (Phase 4): the accumulation used to be gated by the
! shared module flags KN_Q_ACC/KN_Q_ACC_CH, which every OpenMP
! ray worker toggled around its own verify passes -- one ray
! could arm the gate while another was still in its production
! sweep, and the shared KN_QC_* counters were updated
! concurrently with no ordering. Accumulation is now gated
! locally by the L_QP verify-pass argument at each DCELL site
! and the channel comes from the local INWARD flag, so a
! production pass can never enter the histogram. Each worker
! writes only its own LS slice of the *_RAY arrays (LS is the
! private parallel-loop index, unique per in-flight ray); the
! serial totals KN_QC_* are reduced from them after the ray
! loop ends. KN_QS_STAT records each ray's verify outcome:
! 0 unreached, 1 evaluated, 2 diverged-skip, 3 degenerate/NI<2
! early return, 4 verify-alloc failure, 5 field not allocated,
! 6 ray-local alloc failure.
!
	INTEGER*8, ALLOCATABLE, SAVE :: KN_QC_HIST(:,:)
	INTEGER*8, ALLOCATABLE, SAVE :: KN_QC_HIST_RAY(:,:,:)
	INTEGER*8, SAVE :: KN_QC_N(2)=0_8
	INTEGER*8, ALLOCATABLE, SAVE :: KN_QC_N_RAY(:,:)
	INTEGER*8, SAVE :: KN_QC_NT(2,3)=0_8
	INTEGER*8, ALLOCATABLE, SAVE :: KN_QC_NT_RAY(:,:,:)
	REAL(KIND=LDP), SAVE :: KN_QC_MAX(2)=0.0_LDP
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_QC_MAX_RAY(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_QS_STAT(:)
!
! KN_QS_* significant-cell split of the same verify-pass DCELL
! stream (diagnostic): SIG marks cells passing the production
! significance test max(|VOLD|,|VNEW|) > 1E-4*VMAX(L). Per ray
! and channel the accumulator tracks the significant-cell max,
! sum of squares (for RMS), count, the all-cell absolute update
! max |VNEW-VOLD|, and the max DCELL over non-significant
! (floor-dominated) cells. Totals are reduced serially like the
! KN_QC_* arrays; the original unconditioned max is unchanged.
!
	INTEGER*8, ALLOCATABLE, SAVE :: KN_QS_N_RAY(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_QS_MAX_RAY(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_QS_SUM2_RAY(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_QS_ABS_RAY(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_QS_FLR_RAY(:,:)
	INTEGER*8, SAVE :: KN_QS_N(2)=0_8
	REAL(KIND=LDP), SAVE :: KN_QS_MAX(2)=0.0_LDP
	REAL(KIND=LDP), SAVE :: KN_QS_SUM2(2)=0.0_LDP
	REAL(KIND=LDP), SAVE :: KN_QS_ABS(2)=0.0_LDP
	REAL(KIND=LDP), SAVE :: KN_QS_FLR(2)=0.0_LDP
!
! KN_QC_READY gates the cell histogram end to end. It is FALSE
! until every KN_QC_* allocatable is confirmed allocated and
! zeroed in the refresh setup, and KN_Q_ACCUM returns without
! touching storage while it is FALSE, so a failed STAT=IOS2
! allocation can never produce writes to unallocated arrays or
! a fake zero histogram in the summary. L_QP keeps its own
! meaning (the verify pass) and is not reused for this.
!
	LOGICAL, SAVE :: KN_QC_READY=.FALSE.
!
! Phase-4 Q-argmax store snapshot (diagnostic, [KN_Q_RESID] only):
! the serial summary identifies the global Q argmax cell only
! after the ray loop, but the store "before" value must be read
! before the refresh's commits run. KN_QARG_* carries the
! previous refresh's argmax (ray, channel, ray point, field
! frequency); at the top of the next refresh the inverse J_PNT
! mapping is re-resolved and the committed store value at
! (COMP_DEPTH_IDX(K),LS,L-1) is saved in KN_QARG_VB. The summary
! then prints before/retained for the current argmax, which the
! frozen argmax makes the same cell on consecutive refreshes.
! Read-only: nothing here feeds back into the solve.
!
	INTEGER, SAVE :: KN_QARG_LS=0,KN_QARG_CH=0
	INTEGER, SAVE :: KN_QARG_J=0,KN_QARG_L=0
	INTEGER, SAVE :: KN_QARG_K=0,KN_QARG_KC=0
	REAL(KIND=LDP), SAVE :: KN_QARG_VB=0.0_LDP
	LOGICAL, SAVE :: KN_QARG_OK=.FALSE.
!
! KN_WATCH_CELL (diagnostic, [KN_WATCH_CELL]): per-cell commit
! telemetry for one geometry/ray/frequency target. When armed via
! SET_FG_WATCH_CELL, WRITE_STORE and WRITE_STORE_CAP capture the
! proposed/capped/retained/committed values, the DLOC denominator
! and the post-write store value at (K,LS,slot); the commit block
! in KNOP_RAY_SOLVE_V1 prints them once per channel with the ray
! verdict, per-channel exit classes (IXIT_M/IXIT_P), the
! residual-setting NXIT, pass count, and covers rejected rays
! that never reach either write routine. KN_WC_V1I rebuilds the
! post-INEXT/pre-commit-cap value from the raw field and
! KN_WC_FL records which limiter fired (bit0 NONMONO_INEXT_CAP,
! bit1 sanitize-to-floor, bit2 FG_COMMIT_NC; bit2 only set on the
! WRITE_STORE_CAP path where that limiter exists). KN_WC_BR marks
! the DLOC branch: 0 = V2>0 (denominator MAX(V2,floor) is the
! real DLOC denominator), 1 = V2<=0 (DLOC is the 0/1 floor test
! and KN_WC_DEN then holds the 1E-4*VMAX_F significance floor,
! not a DLOC denominator). Only the armed ray's thread touches
! the capture state, so the parallel ray loop is race-free; the
! print itself runs under OMP CRITICAL. Read-only: no floating
! point operation or store update is altered. Default off.
!
	LOGICAL, SAVE :: KN_WATCH_ON
	INTEGER, SAVE :: KN_WATCH_K=0,KN_WATCH_LS=0,KN_WATCH_SLOT=0
	INTEGER, SAVE :: KN_WC_CH=0
	REAL(KIND=LDP), SAVE :: KN_WC_V1R(2),KN_WC_V1C(2),KN_WC_V2(2)
	REAL(KIND=LDP), SAVE :: KN_WC_VMX(2),KN_WC_DEN(2)
	REAL(KIND=LDP), SAVE :: KN_WC_DLOC(2),KN_WC_VPOST(2)
	LOGICAL, SAVE :: KN_WC_HIT(2)
	REAL(KIND=LDP), SAVE :: KN_WC_V1I(2)
	INTEGER, SAVE :: KN_WC_FL(2),KN_WC_BR(2)
	DATA KN_WATCH_ON /.FALSE./,KN_WC_HIT /.FALSE.,.FALSE./
	DATA KN_WC_FL /0,0/,KN_WC_BR /0,0/
	DATA KN_Q_RESID /.FALSE./
	DATA KN_CERT_CONV /.TRUE./
	DATA KN_CERT_DIAG /.FALSE./
!
! KN_NOCP_PROBE (diagnostic, [KN_NOCP_PROBE], default FALSE) +
! KN_NOCP_PROBE_LS (default 83): phase-5.2 experiment on the
! no-compressing fast exit. The shortcut it bypassed was removed
! in phase 5.3R, so probe and ordinary rays now run the same
! residual-tolerance/stall/plateau/cap iteration; the flag still
! records per-pass telemetry and the commit block skips every
! I_NEXT store write for that ray (normal and capped paths) so
! the measured candidate cannot repair the latch it diagnoses.
! The ray index is validated against KN_NP at refresh start; an
! out-of-range index simply never matches a ray.
!
	LOGICAL, SAVE :: KN_NOCP_PROBE
	INTEGER, SAVE :: KN_NOCP_PROBE_LS=83
	DATA KN_NOCP_PROBE /.FALSE./
!
! KN_PSWEEP_DIAG (diagnostic, [KN_PSWEEP_DIAG], default FALSE):
! phase-5.3K full-pass field capture on the ordered ray sweeps.
! When armed, each completed pass of SWEEP_FLD_ORD snapshots the
! input field X at pass head and the output field Y at march end
! and reports the complete-map defect R_MAP = max|Y-X|/SCALE and
! RMS_MAP with the march's own column-peak normalisation
! SCALE = MAX(|X|,1E-4*VMAXF(L)), recorded separately from the
! existing local RES. KN_PSWEEP_LS selects the ray (<=0 arms all
! rays), KN_PSWEEP_PLO/PHI bound the captured pass window, and
! KN_PSWEEP_SNAP additionally writes unformatted X/Y pairs for
! offline residual reproduction, bounded by KN_PSWEEP_SNHI
! (snapshot passes 1..SNHI only, 0 = none). Records are buffered per solve
! and flushed once under CRITICAL, so armed rays on different
! threads cannot interleave or duplicate lines. All capture state
! is per-call local storage; nothing writes to production arrays,
! OMEGA_RAY, or any exit decision.
!
	LOGICAL, SAVE :: KN_PSWEEP_DIAG
	LOGICAL, SAVE :: KN_PSWEEP_SNAP
	INTEGER, SAVE :: KN_PSWEEP_SNHI=0
	INTEGER, SAVE :: KN_PSWEEP_LS=0
	INTEGER, SAVE :: KN_PSWEEP_PLO=1
	INTEGER, SAVE :: KN_PSWEEP_PHI=9999
	DATA KN_PSWEEP_DIAG /.FALSE./, KN_PSWEEP_SNAP /.FALSE./
!
! KN_RDUMP_LS / KN_RDUMP_LS2 / KN_RDUMP_LS3 (diagnostic,
! [KN_RDUMP_LS], [KN_RDUMP_LS2], [KN_RDUMP_LS3],
! default -1 = off): phase-2.22 replay-deck
! writer for the capped-ray refresh-stall audit. When LS matches
! either key, KNOP_RAY_SOLVE_V1 writes the complete
! pass-invariant input set of the ordered outward march to
! KNRDUMP_L<LS>_r<KN_DIAG_REFRESH>.bin (unformatted): the packed
! PK_* march coefficients, the GAM/WINX/JPR/IKC/DRF donor
! topology, IM_NI and the boundary constants, the seeded P
! field, and -- appended after the P sweep -- the final
! iterate and exit class. An offline driver then replays the
! exact production operator under controlled seeds and
! controller variants. Reads only; the field, stores, and
! exit decisions are unchanged. -1 leaves both keys off.
!
	INTEGER, SAVE :: KN_RDUMP_LS=-1,KN_RDUMP_LS2=-1,KN_RDUMP_LS3=-1
!
! KN_NOP_* pass telemetry (diagnostic, armed whenever
! KN_NOCP_PROBE_LS names a valid ray): per-pass records for the
! probe ray only, written by NOP_PASS inside the ray solve.
! KN_NOP_RES/AI/AL/AD/OMG/RAT are (pass,direction) with
! direction 1=inward (M), 2=outward (P); KN_NOP_CT holds five
! cumulative DCELL threshold counts (>KN_RAY_TOL, >1E-2, >1E-1,
! >1, >10) per pass. KN_NOP_NP/IX/RS carry the final per-
! direction pass count, exit class and residual. Only the armed
! ray's thread writes these arrays, so the parallel ray loop is
! race-free; the report prints serially after the solve.
!
	INTEGER, SAVE :: KN_NOP_MAXP=0
	LOGICAL, SAVE :: KN_NOP_ARM=.FALSE.,KN_NOP_OVF=.FALSE.
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_RES(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_AD(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_OMG(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_RAT(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_NOP_AI(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_NOP_AL(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_NOP_CT(:,:,:)
	LOGICAL, ALLOCATABLE, SAVE :: KN_NOP_HOT(:,:)
	INTEGER, SAVE :: KN_NOP_NREC(2)=0
	INTEGER, SAVE :: KN_NOP_NP(2)=0,KN_NOP_IX(2)=0
	REAL(KIND=LDP), SAVE :: KN_NOP_RS(2)=0.0_LDP
!
! KN_SEED_ARM (diagnostic, [KN_SEED_ARM], default -1 = off):
! phase-5.4 three-seed P-direction experiment on the probe ray.
! Armed only when KN_NOCP_PROBE is set and KN_NOCP_PROBE_LS
! names this ray: after the ordinary SEED_FLD fill of the I_P
! field the selected arm overwrites the seed --
!   0 = arm A: retained store (baseline; no seed change,
!      experiment telemetry only),
!   1 = arm B: geometry-matched same-depth sibling median per
!      store slot, filled only where the sample is non-empty,
!   2 = arm C: saved last P candidate (KN_SEED_PC from the
!      previous refresh; falls back to the retained seed with a
!      reported flag when no candidate exists yet),
!   3 = arm A/A: retained store again -- the reproducibility
!      control. Bit-identical seed to arm 0 under the same
!      checkpoint; identical trajectories across an arm-0/arm-3
!      run pair set the measurement noise floor for the A/B/C
!      comparison. Repeated arm-C refreshes are NOT independent
!      seeds: each replays the previous refresh's candidate, so
!      the trajectory chains through refreshes (PCREF/PCNP/PCIX/
!      PCRS below record the candidate's provenance).
! The I_M solve is never reseeded: it converges and its IM_NI
! hand-off is identical across arms, so the P map sees one
! varying input -- the seed. Neither the injected seed nor the
! saved candidate touches the retained store (store writes are
! already suppressed for the probe ray). KN_SEED_USED records
! the seed actually applied (0..3 plus 4 = arm-C cold-start
! fallback); KN_SEED_NMAP/NFILL count arm-B mappable and filled
! cells, KN_SEED_NUNM/NRET the unmapped pairs and the
! mappable-but-empty cells that keep the retained seed, and
! KN_SEED_DAB/RMAX/SCHG record the weighted seed distance, the
! largest single replacement and the fraction of significant
! cells actually changed. Arm B excludes the probe ray from
! its own sibling sample (leave-one-out). X_REF (= the
! retained-store seed, identical across
! arms while the store is unchanged) and the injected seed are
! written each refresh to KNSEED_P_L<LS>_a<arm>_r<ref>.bin.
!
! d_k telemetry (fixed reference, all seeds and passes):
!   d_k(n) = ||W (x_n - x_{n-k})||_2 / ||W x_ref||_2, k=1..4,
! with x_n the P iterate after pass n and the per-cell weight
! W(j,L) = 1/MAX(|x_ref(j,L)|, 1E-4*colmax(x_ref,L)) -- the
! production significance floor applied per cell, so floor
! cells and all-zero columns contribute sub-dominantly instead
! of overflowing through a 1/dead-column factor. KN_DK_HIST
! holds the last five pass
! iterates for the probe ray (ring advanced at pass end);
! KN_DK_X0 is the injected seed (x_0). Recorded into
! KN_NOP_DK(pass,dir,k); a k larger than the pass count reports
! -1 (no x_{n-k} yet). KN_NOP_J3 holds the same weighted
! |x_n-x_{n-1}| update split by depth group j=1 (outer
! endpoint), j=2, j>=3 -- the Phase-5.3A endpoint/interior
! separation for the KN_ORD_DS R=1 question. Only the probe
! ray's thread writes any of this; arrays are allocated at
! refresh setup like the other KN_NOP records.
!
	INTEGER, SAVE :: KN_SEED_ARM=-1
	INTEGER, SAVE :: KN_SEED_USED=-1
	INTEGER, SAVE :: KN_SEED_NMAP=0,KN_SEED_NFILL=0
	INTEGER, SAVE :: KN_SEED_NUNM=0,KN_SEED_NRET=0
	REAL(KIND=LDP), SAVE :: KN_SEED_DAB=-1.0_LDP
	REAL(KIND=LDP), SAVE :: KN_SEED_RMAX=-1.0_LDP
	REAL(KIND=LDP), SAVE :: KN_SEED_SCHG=-1.0_LDP
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_SEED_PC(:,:)
	LOGICAL, SAVE :: KN_SEED_PCV=.FALSE.
	INTEGER, SAVE :: KN_SEED_PCIX=-1
	INTEGER, SAVE :: KN_SEED_PCREF=-1,KN_SEED_PCNP=-1
	REAL(KIND=LDP), SAVE :: KN_SEED_PCRS=-1.0_LDP
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_DK_HIST(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_DK_X0(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_DK_XREF(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_DK_W(:,:)
	INTEGER(KIND=1), ALLOCATABLE, SAVE :: KN_DK_SGN(:,:)
	INTEGER, SAVE :: KN_DK_NDEAD=0
	REAL(KIND=LDP), SAVE :: KN_DK_EOD(2)=0.0_LDP
	LOGICAL, SAVE :: KN_DK_RDY=.FALSE.
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_DK(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_J3(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_CK(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_SGN(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_W0(:,:,:)
	INTEGER(KIND=8), ALLOCATABLE, SAVE :: KN_NOP_FP(:,:,:)
!
! Shadow cell evaluation (diagnostic, probe P passes only):
! KN_SH_SNAP holds the pass-start field; KN_SH_CELL re-evaluates
! the (j,l) update once on the live state and once on the
! snapshot, assembling its own source/secant vector instead of
! reading the SPW ring. |shadow-live - VNEW| measures assembly
! consistency (catches stale ring slots, the j=1 endpoint
! recurrence included); |shadow-snap - VNEW| is the ordered-vs-
! frozen-input (Gauss-Seidel vs Jacobi) difference -- the
! frequency-ordering measurement. The literal F00/F10/F01/F11
! factorial is not constructible: a "production endpoint on
! frozen inputs" does not exist, since the production endpoint
! is only evaluated inside the live march. The honest
! decomposition is (live vs prod) for recurrence consistency,
! (snap vs live) for ordering, each split j=1 / j=2 / j>=3.
! Accumulators are module-level because KN_SH_CELL is a sibling
! of SWEEP_FLD_ORD and cannot see its locals.
!
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_SH_SNAP(:,:)
!
! Per-group accumulators (KN_SH_CELL fills, NOP_PASS stores):
! g=1 live-vs-prod assembly consistency, g=2 full-frozen vs prod
! ordering (spatial+frequency combined -- SHADOW_FULL_ORDER_
! VS_FROZEN), g=3 isolated frequency ordering (spatial-live,
! donor-frozen -- DELTA_FREQ). Columns: 1 absmax, 2..4 j=1/2/3+
! abs max, 5 argmax j, 6 argmax l, 7 sumsq abs (RMS), 8 cell
! count, 9 normalised max, 10 sumsq normalised, 11 sumsq
! normalised over significant cells, 12 significant count.
!
	REAL(KIND=LDP), SAVE :: KN_SH_R(3,12)
!
! KN_CONT_NP (diagnostic, [KN_CONT_NP], default 0): single-
! refresh continuation length for the probe ray's P solve.
! When >0 and the probe/seed machinery is armed, the P sweep
! ignores the stall and pass-cap exits until NPO reaches
! KN_CONT_NP -- 80+ uninterrupted passes inside ONE solve, so
! OMEGA_RAY, the P2/AA histories and the SPW ring state persist
! exactly as production keeps them across passes. Arm C alone
! cannot do this: a new refresh re-seeds the field but resets
! every solve-local history (omega, P2, sign state, ring), so
! it is a chained field seed, not an uninterrupted
! continuation. Off in production; telemetry arrays are grown
! to cover the extra passes.
!
	INTEGER, SAVE :: KN_CONT_NP=0
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_NOP_SH(:,:,:)
!
! KN_JUMP_DIAG (diagnostic, [KN_JUMP_DIAG], default FALSE):
! veto-trigger attribution for FG_JUMP_MAX. Each call records the
! single cell responsible for its return value into the calling
! ray's own (LS,channel) slice, so the OpenMP ray loop needs no
! reduction and no shared scalar is ever written. Branch codes:
!   0 = no trigger recorded
!   1 = non-finite candidate (first in scan order; function
!       returns HUGE immediately)
!   2 = floor-column sibling-reference violation
!       (VMAX_S<=1E-28, REF>1E-28, V1>FG_COMMIT_JUMP*REF;
!       function returns HUGE immediately)
!   3 = ordinary retained-store jump; the cell attaining the
!       maximum ratio |V1-V2|/MAX(V2,VMAX_S/FG_COMMIT_JUMP).
!       Ties keep the first cell in scan order (strict > update).
! JVAL holds the function's return for that channel; the commit
! block prints a record only for channels whose JVAL exceeds
! FG_COMMIT_JUMP (branches 1/2 always exceed via HUGE). NSKIP
! counts model depths on the ray that fell outside the writable
! store domain (KC<1 or JP2 outside 1..NI). Read-only: the
! production scan, sanitization, VMAX_S build and return value
! are unchanged.
!
	TYPE KN_JT_REC
	  INTEGER :: BR=0,KS=0,KC=0,JP=0,L2=0,NSKIP=0
	  REAL(KIND=LDP) :: V1=0.0_LDP,V2=0.0_LDP,VMS=0.0_LDP
	  REAL(KIND=LDP) :: REF=0.0_LDP,RATIO=0.0_LDP
	  REAL(KIND=LDP) :: THR=0.0_LDP,JVAL=0.0_LDP
	  LOGICAL :: NF=.FALSE.
	END TYPE KN_JT_REC
	LOGICAL, SAVE :: KN_JUMP_DIAG
	LOGICAL, SAVE :: KN_JT_READY=.FALSE.
	INTEGER, SAVE :: KN_JT_REFRESH=0
	TYPE(KN_JT_REC), ALLOCATABLE, SAVE :: KN_JT(:,:)
	DATA KN_JUMP_DIAG /.FALSE./
!
! KN_SIB_STAT: same-depth sibling distribution record for one
! (channel, store slot), filled by KN_SIB_DEPTH_SNAP_V1 before the
! OpenMP ray loop and printed after it. N counts valid retained-
! store samples; VMIN/V10/VMED/V90/VMAX are order statistics on the
! sorted valid values; VRAY is the target ray's retained value (-1
! when absent/invalid); PCT is the percent of valid siblings
! strictly below VRAY. See the subroutine for the percentile
! convention.
!
	TYPE KN_SIB_STAT
	  INTEGER :: N=0,RANK=0
	  REAL(KIND=LDP) :: VMIN=-1.0_LDP,V10=-1.0_LDP,VMED=-1.0_LDP
	  REAL(KIND=LDP) :: V90=-1.0_LDP,VMAX=-1.0_LDP
	  REAL(KIND=LDP) :: VRAY=-1.0_LDP,PCT=-1.0_LDP
	END TYPE KN_SIB_STAT
!
! KN_CEN_*: full-store jump census (diagnostic, [KN_JUMP_DIAG]).
! FG_JUMP_MAX already visits every writable cell and forms the
! sanitized candidate V1, the retained V2 and the jump ratio VR;
! the census accumulates per-(ray,channel) counters, a coarse
! (model depth x log-frequency-band) exceed histogram and the
! KN_CEN_NTOP largest-VR records per ray. Every array is indexed
! by the calling ray, so the OpenMP ray loop stays race-free and
! no N_COMP x NP x NCF array is allocated. Read-only: the scan,
! sanitization and return value are unchanged.
!
	TYPE KN_CEN_REC
	  INTEGER :: RS=0,CH=0,KS=0,KC=0,JP=0,L2=0
	  REAL(KIND=LDP) :: V1=0.0_LDP,V2=0.0_LDP,VMS=0.0_LDP
	  REAL(KIND=LDP) :: VR=0.0_LDP,RAT=0.0_LDP
	END TYPE KN_CEN_REC
	INTEGER, SAVE :: KN_CEN_NB=32,KN_CEN_NTOP=4
	LOGICAL, SAVE :: KN_CEN_READY=.FALSE.
	INTEGER, ALLOCATABLE, SAVE :: KN_CEN_NCELL(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_CEN_NSKV(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_CEN_NFLR(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_CEN_NEXC(:,:)
	INTEGER, ALLOCATABLE, SAVE :: KN_CEN_HIST(:,:,:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: KN_CEN_JMAX(:,:)
	TYPE(KN_CEN_REC), ALLOCATABLE, SAVE :: KN_CEN_TOP(:,:,:)
!
! KN_GEO_*: geometry-conditioned sibling comparison (diagnostic,
! [KN_JUMP_DIAG]). KN_SIB_DEPTH_SNAP_V1 compares all valid rays at
! a model depth, but rays have different impact parameters and
! local direction cosines, so the all-ray median is not obviously
! the physical reference. KN_SIB_GEO_V1 keeps the per-ray samples
! for one store slot and reports the same order statistics for
! three subsets: all valid rays, the KN_GEO_NB rays nearest in
! impact parameter P, and the KN_GEO_NB rays nearest in local
! direction cosine MU=Z/R at the model-depth ray point. Geometry
! comes from the stored ray arrays: P^2=R_RAY^2-Z^2 exactly (the
! ray grid is built from P), MU=Z/R_RAY, GAM is the signed
! comoving frequency drift. Read-only.
!
	TYPE KN_GEO_SUB
	  INTEGER :: N=0,RANK=0
	  REAL(KIND=LDP) :: VMIN=-1.0_LDP,V10=-1.0_LDP,VMED=-1.0_LDP
	  REAL(KIND=LDP) :: V90=-1.0_LDP,VMAX=-1.0_LDP
	  REAL(KIND=LDP) :: VRAY=-1.0_LDP,PCT=-1.0_LDP
	END TYPE KN_GEO_SUB
	TYPE KN_GEO_REP
	  TYPE(KN_GEO_SUB) :: SUB(3)
	  REAL(KIND=LDP) :: P_T=-1.0_LDP,MU_T=-1.0_LDP,GAM_T=-1.0_LDP
	  INTEGER :: NRAW=0
	END TYPE KN_GEO_REP
	INTEGER, SAVE :: KN_GEO_NB=8
	TYPE(KN_GEO_REP), ALLOCATABLE, SAVE :: KN_GEO_REPS(:,:)
!
! KN_BADID_* (diagnostic, [KN_BADID], default FALSE): bad-cell
! identity tracking across refreshes. FG_GS_NBAD only counts the
! cells the last pass left above KN_RAY_TOL; the count alone cannot
! say whether the same cells persist (a localized contractive
! tail), churn (a moving population), or alternate (a period-2
! mode). Each (ray,directional solve) records its last-pass bad
! cells as packed ids on a per-(ray,channel) sparse list: a full
! (point x freq) bitset would cost ~77 MB per refresh and the
! candidate space is ~6e8 cells, while real bad counts run
! ~1e4-1e5, so sparse int*8 lists are orders of magnitude smaller.
! KN_BADRAY(LS,ICH) is touched only by the thread solving ray LS,
! so the parallel ray loop stays race-free; the serial epilogue
! merges the lists into a sorted unique census and compares it
! against the previous refresh's census (intersection/union ->
! Jaccard, newly bad, recovered). KN_BADID_CAP bounds any one
! channel list: a ray that would exceed it (or hits an allocation
! failure) marks its channel N=-1 and the census degrades to
! partial -- solver behaviour is never affected. The id packs
! (ray,freq,point,channel) with fixed strides so identity is
! deterministic across refreshes on a fixed ray/frequency grid.
!
	LOGICAL, SAVE :: KN_BADID_ON=.FALSE.
	INTEGER*8, PARAMETER :: KN_BADID_CAP=16000000_8
	TYPE KN_BLIST_T
	  INTEGER*8, ALLOCATABLE :: V(:)
	  INTEGER*8 :: N=0_8
	END TYPE KN_BLIST_T
	TYPE(KN_BLIST_T), ALLOCATABLE, SAVE :: KN_BADRAY(:,:)
	INTEGER*8, ALLOCATABLE, SAVE :: KN_BID_PRV(:)
	INTEGER*8, SAVE :: KN_BID_NC=0_8,KN_BID_NP=-1_8
	INTEGER*8, SAVE :: KN_BID_INT=0_8,KN_BID_NEW=0_8
	INTEGER*8, SAVE :: KN_BID_GONE=0_8,KN_BID_NUNTR=0_8
	INTEGER*8, SAVE :: KN_BID_INTC(2)=0_8,KN_BID_NCC(2)=0_8
	REAL(KIND=LDP), SAVE :: KN_BID_JAC=-1.0_LDP
!
! KN_COEF_FP*: frozen-coefficient fingerprints (diagnostic). At the
! freeze arm event the raw KN_CHI_EXT/KN_ETA_EXT snapshots are
! summed into KN_COEF_FP(1:2); each refresh then re-sums the
! rebuilt KN_CHI_COEF/KN_ETA_COEF into KN_COEF_FPR and reports the
! drift against the first refresh. Identical inputs give a
! bitwise-identical sum, so any nonzero drift proves the freeze
! leaked. KN_COEF_FP_N counts armed refreshes.
!
	REAL(KIND=LDP), SAVE :: KN_COEF_FP(2),KN_COEF_FPR(2),KN_COEF_FPB(2)
	REAL(KIND=LDP), SAVE :: KN_COEF_FP_DRIFT
	INTEGER, SAVE :: KN_COEF_FP_N
	DATA KN_COEF_FP /0.0_LDP,0.0_LDP/,KN_COEF_FPR /0.0_LDP,0.0_LDP/
	DATA KN_COEF_FPB /0.0_LDP,0.0_LDP/
	DATA KN_COEF_FP_DRIFT /0.0_LDP/,KN_COEF_FP_N /0/
!
! KN_COEF_HSH*: 64-bit standard FNV-1a checksum (see KN_FNV1A_COEF)
! over every byte of the rebuilt KN_CHI_COEF/KN_ETA_COEF, computed
! each armed refresh. Global sums (KN_COEF_FPR) can conceal local
! change through cancellation or slot permutation; the checksum
! changes on any element difference with probability ~1-2^-64 per
! refresh. KN_COEF_HSHB holds the first armed refresh's checksum;
! KN_COEF_HSH_BAD counts armed refreshes whose checksum differed
! (a changed checksum means the rebuild was not bitwise
! reproducible - a leak or nondeterminism, not a magnitude).
!
	INTEGER*8, SAVE :: KN_COEF_HSH(2),KN_COEF_HSHB(2)
	INTEGER*8, SAVE :: KN_COEF_HSH_BAD
	DATA KN_COEF_HSH /0_8,0_8/,KN_COEF_HSHB /0_8,0_8/
	DATA KN_COEF_HSH_BAD /0_8/
!
	CONTAINS

! The symmetric drift formula is shared by the two in-sweep census
! sites so both (and the unit tests) see one definition. Floor is
! the per-ray 1e-4 peak passed in by the caller -- channel-specific
! (VMAX_IP for P, VMAX_IM for M), matching the one-sided metric.

        function fg_dsym_val(fresh,stored,floor) result(dval)
        implicit none
        real(kind=ldp), intent(in) :: fresh,stored,floor
        real(kind=ldp) :: dval
        dval=abs(fresh-stored)/
     1    max(abs(fresh),abs(stored),floor)
        end function fg_dsym_val

! Single accumulation point for the symmetric maximum so the
! census sites cannot disagree on the argmax bookkeeping. Both
! sites must call it for every significant cell where the
! one-sided metric is also evaluated -- a skipped cell here is a
! skipped cell in the one-sided census too.

        subroutine fg_sym_acc(dval,k,ls,l,idir)
        implicit none
        real(kind=ldp), intent(in) :: dval
        integer, intent(in) :: k,ls,l,idir
        if(dval.gt.fg_gs_maxsym)then
            fg_gs_maxsym=dval
            fg_gs_symk=k
            fg_gs_symr=ls
            fg_gs_syml=l
            fg_gs_symc=idir
        end if
        end subroutine fg_sym_acc

! In-place heapsort for the merged bad-cell id list (KN_BADID):
! the list is INTEGER*8, so INDEXX's LDP array would lose the low
! channel/point bits above 2^53. No workspace allocation -- the
! census merge already holds one full-size buffer.

        subroutine kn_i8sort(a)
        implicit none
        integer(kind=8), intent(inout) :: a(:)
        integer(kind=8) :: n,l,ir,i,j,q
        n=size(a)
        if(n<2_8)return
        l=n/2_8+1_8
        ir=n
        do
            if(l>1_8)then
                l=l-1_8
                q=a(l)
            else
                q=a(ir)
                a(ir)=a(1)
                ir=ir-1_8
                if(ir==1_8)then
                    a(1)=q
                    return
                end if
            end if
            i=l
            j=l+l
            do while(j<=ir)
                if(j<ir .and. a(j)<a(j+1_8))j=j+1_8
                if(q<a(j))then
                    a(i)=a(j)
                    i=j
                    j=j+j
                else
                    j=ir+1_8
                end if
            end do
            a(i)=q
        end do
        end subroutine kn_i8sort

        subroutine kn_replay_fail(path,ray,pass,message)
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none
        character(len=*), intent(in) :: path,message
        integer, intent(in) :: ray,pass
        call ilf_kvb(error_unit,' FAIL:',4,
     1   (/'file   ','ray    ','pass   ','message'/),
     2   (/ilf_vs(trim(path)),ilf_vi(ray),ilf_vi(pass),
     3   ilf_vs(trim(message))/))
        error stop 227
        end subroutine kn_replay_fail

        subroutine kn_replay_load(path,ray,refresh)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        implicit none
        character(len=*), intent(in) :: path
        integer, intent(in) :: ray,refresh
        integer :: unit,ios,ir,rf,channel,direction,pass,seen(2),n
        integer :: counts(2),header_ray,header_refresh
        integer(kind=8) :: bits
        real(kind=ldp) :: proposed,applied
        character(len=4096) :: line,extra
        character(len=16) :: magic,hex
        if(allocated(kn_replay_omega))
     1    call kn_replay_fail(path,ray,0,'schedule already loaded')
        open(newunit=unit,file=path,status='old',iostat=ios)
        if(ios.ne.0)call kn_replay_fail(path,ray,0,'open failed')
        read(unit,'(a)',iostat=ios)line
        if(ios.ne.0)call kn_replay_fail(path,ray,0,'missing header')
        read(line,*,iostat=ios)magic,header_ray,header_refresh,counts
        if(ios.ne.0)call kn_replay_fail(path,ray,0,'bad header')
        if(magic.ne.'KNOMG2'.or.header_ray.ne.ray.or.
     1    header_refresh.ne.refresh.or.any(counts.lt.1).or.
     2    any(counts.gt.100000))
     3    call kn_replay_fail(path,ray,0,'header identity/count')
        allocate(kn_replay_omega(maxval(counts),2),stat=ios)
        if(ios.ne.0)call kn_replay_fail(path,ray,0,'allocation')
        seen=0
        do n=1,sum(counts)
          pass=0
          read(unit,'(a)',iostat=ios)line
          if(ios.ne.0)call kn_replay_fail(path,ray,0,'missing record')
          read(line,*,iostat=ios)rf,ir,channel,direction,pass,
     1      proposed,applied,hex
          if(ios.ne.0)call kn_replay_fail(path,ray,pass,'bad record')
          read(line,*,iostat=ios)rf,ir,channel,direction,pass,
     1      proposed,applied,hex,extra
          if(ios.ge.0)call kn_replay_fail(path,ray,pass,'extra token')
          if(ir.ne.ray.or.rf.ne.refresh)
     1      call kn_replay_fail(path,ray,pass,'record identity')
          if(channel.lt.1.or.channel.gt.2)
     1      call kn_replay_fail(path,ray,pass,'channel')
          if(direction.ne.0)
     1      call kn_replay_fail(path,ray,pass,'not ordered direction')
          if(pass.ne.seen(channel)+1.or.pass.gt.counts(channel))
     1      call kn_replay_fail(path,ray,pass,'duplicate/order/count')
          if(.not.ieee_is_finite(proposed).or.
     1       .not.ieee_is_finite(applied))
     2      call kn_replay_fail(path,ray,pass,'nonfinite omega')
          if(applied.lt.0.45_ldp.or.applied.gt.1.0_ldp)
     1      call kn_replay_fail(path,ray,pass,'omega range')
          if(len_trim(hex).ne.16)
     1      call kn_replay_fail(path,ray,pass,'omega bits width')
          read(hex,'(z16)',iostat=ios)bits
          if(ios.ne.0)call kn_replay_fail(path,ray,pass,'omega bits')
          if(transfer(applied,bits).ne.bits)
     1      call kn_replay_fail(path,ray,pass,'binary64 round trip')
          kn_replay_omega(pass,channel)=applied
          seen(channel)=pass
        end do
        if(any(seen.ne.counts))
     1    call kn_replay_fail(path,ray,0,'incomplete channel')
        read(unit,'(a)',iostat=ios)line
        if(ios.ge.0)call kn_replay_fail(path,ray,0,'extra record')
        close(unit)
        kn_replay_path=path
        kn_replay_count=counts
        kn_replay_used=0
        kn_replay_refresh=refresh
        end subroutine kn_replay_load

        subroutine kn_replay_apply(ls,channel,pass,omega)
        implicit none
        integer, intent(in) :: ls,channel,pass
        real(kind=ldp), intent(inout) :: omega
        if(.not.allocated(kn_replay_omega))return
        if(ls.ne.kn_replay_ls)return
        if(pass.ne.kn_replay_used(channel)+1.or.
     1    pass.gt.kn_replay_count(channel))
     2    call kn_replay_fail(kn_replay_path,ls,pass,
     3    'runtime pass mismatch')
        omega=kn_replay_omega(pass,channel)
        kn_replay_used(channel)=pass
        end subroutine kn_replay_apply

        subroutine kn_census_row(unit,refresh,ray,cls,reason,
     1    exit_code,nbad,residual,impact,ni,ch_res,ch_exit,
     2    ch_pass,ch_omega,production)
        implicit none
        integer, intent(in) :: unit,ray,cls,reason,exit_code,ni
        integer(kind=8), intent(in) :: refresh
        integer, intent(in) :: ch_exit(2),ch_pass(2)
        integer(kind=8), intent(in) :: nbad
        real(kind=ldp), intent(in) :: residual,impact,ch_res(2),
     1    ch_omega(2)
        logical, intent(in) :: production
        integer :: channel
        write(unit,'(5(i0,1x),i0,1x,2(es26.17e3,1x),i0,1x,
     1    2(es26.17e3,1x,i0,1x,i0,1x,es26.17e3,1x),l1)')
     2    refresh,ray,cls,reason,exit_code,nbad,residual,impact,ni,
     3    (ch_res(channel),ch_exit(channel),ch_pass(channel),
     4    ch_omega(channel),channel=1,2),production
        end subroutine kn_census_row

        logical function kn_stage_active(ls)
        implicit none
        integer, intent(in) :: ls
        kn_stage_active=(kn_stage_enabled.and.ls.eq.kn_stage_ls)
     1    .or.ls.eq.kn_rdump_ls.or.ls.eq.kn_rdump_ls2.or.
     2    ls.eq.kn_rdump_ls3
        end function kn_stage_active

        subroutine kn_stage_field(stage,ls,channel,pass,field,
     1    residual,omega)
        use iter_ledger_mod, only: ledg_n_rf
        implicit none
        character(len=*), intent(in) :: stage
        integer, intent(in) :: ls,channel,pass
        real(kind=ldp), intent(in) :: field(:,:),residual,omega
        integer :: unit,ios,ray
        character(len=64) :: path,label
        if(.not.kn_stage_active(ls))return
        ray=ls
        if(kn_stage_ray.gt.0)ray=kn_stage_ray
        write(path,'(a,i3.3,a)')'KNSTAGE_L',ray,'.bin'
        label=stage
        open(newunit=unit,file=path,form='unformatted',
     1    status='unknown',position='append',iostat=ios)
        if(ios.ne.0)call kn_replay_fail(path,ray,pass,'stage open')
        write(unit)20261127,label,kn_diag_refresh,ray,channel,pass,
     1    size(field,1),size(field,2),residual,omega
        write(unit)field
        close(unit)
        end subroutine kn_stage_field

        subroutine kn_stage_cell(stage,ls,channel,pass,row,freq,
     1    value,old,omega)
        use iter_ledger_mod, only: ledg_n_rf
        implicit none
        character(len=*), intent(in) :: stage
        integer, intent(in) :: ls,channel,pass,row,freq
        real(kind=ldp), intent(in) :: value,old,omega
        integer :: unit,ios,ray
        character(len=64) :: path
        if(.not.kn_stage_active(ls))return
        if(row.ne.min(2,ni_ray(ls)).or.
     1     freq.ne.min(18497,kn_ncf))return
        ray=ls
        if(kn_stage_ray.gt.0)ray=kn_stage_ray
        write(path,'(a,i3.3,a)')'KNCELL_L',ray,'.txt'
        open(newunit=unit,file=path,status='unknown',
     1    position='append',iostat=ios)
        if(ios.ne.0)call kn_replay_fail(path,ray,pass,'cell open')
        write(unit,'(a,1x,6(i0,1x),3(es26.17e3,1x))')
     1    stage,kn_diag_refresh,ray,channel,pass,row,freq,value,old,omega
        close(unit)
        end subroutine kn_stage_cell

        subroutine kn_omega_applied(ls,channel,pass,proposed,applied)
        use iter_ledger_mod, only: ledg_n_rf
        implicit none
        integer, intent(in) :: ls,channel,pass
        real(kind=ldp), intent(in) :: proposed,applied
        integer :: unit,ios,ray
        character(len=64) :: path
        if(.not.kn_stage_active(ls))return
        ray=ls
        if(kn_stage_ray.gt.0)ray=kn_stage_ray
        write(path,'(a,i3.3,a)')'KNAPPLY_L',ray,'.txt'
        open(newunit=unit,file=path,status='unknown',
     1    position='append',iostat=ios)
        if(ios.ne.0)call kn_replay_fail(path,ray,pass,'omega open')
        write(unit,'(5(i0,1x),2(es26.17e3,1x),z16.16)')
     1    kn_diag_refresh,ray,channel,0,pass,proposed,applied,
     2    transfer(applied,0_8)
        close(unit)
        end subroutine kn_omega_applied
!
! ==============================================================================
!
! KN_JMP_SIBREF_V1 (OMP-race audit, Issue 1): build the immutable
! sibling reference scale FG_JUMP_MAX uses for floor-column fills.
! For each field frequency the per-ray column peak is taken over the
! compressing-depth slots of every ray, and the reference is the
! median of the finite positive peaks -- the old concurrent MAX let
! one Inf sibling disable the veto for the whole ray set and raced
! the committing threads. Called once per direction before the
! parallel loop; the result must not change while the rays solve.
! -1 marks a column with no sane sample, the same cold-start
! exemption the scan had before. Lives in the module so its
! assumed-shape dummies have an explicit interface at every call
! site (refresh + test driver).
! ISTAT (Nov-2026 fail-safe audit): 0 = reference computed (per-
! column -1 entries are genuine cold starts), 1 = allocation
! failure, 2 = malformed input (REF too small). A failure is never
! reported through REF itself: REF=-1 means cold start only, so an
! alloc failure can no longer masquerade as the floor exemption.
!
	SUBROUTINE KN_JMP_SIBREF_V1(STORE,REF,ISTAT)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	REAL(KIND=LDP) STORE(:,:,:)
	REAL(KIND=LDP) REF(:)
	INTEGER ISTAT
	INTEGER LS2,RS,KS2,KC2,NOK,I2,J2
	REAL(KIND=LDP) V2,VT
	REAL(KIND=LDP), ALLOCATABLE :: VPK(:)
!
	ISTAT=0
	IF(SIZE(REF) .LT. 2)THEN
	  ISTAT=2
	  RETURN
	END IF
	REF(1)=-1.0_LDP
!
! FG_JMP_FAIL_INJ is the test-hook for the allocation-failure path
! (audit T36): with it armed the work array is never allocated and
! the routine reports ISTAT=1 exactly as a real STAT= failure
! would, without depending on exhausting machine memory.
!
	IF(FG_JMP_FAIL_INJ)THEN
	  I2=1
	ELSE
	  ALLOCATE(VPK(KN_NP),STAT=I2)
	END IF
	IF(I2 .NE. 0)THEN
	  REF=-1.0_LDP
	  ISTAT=1
	  RETURN
	END IF
	DO LS2=2,SIZE(REF)
	  NOK=0
	  DO RS=1,KN_NP
	    VT=0.0_LDP
	    DO KS2=1,KN_ND
	      KC2=COMP_DEPTH_IDX(KS2)
	      IF(KC2 .GE. 1)THEN
	        V2=STORE(KC2,RS,LS2-1)
	        IF(ABS(V2) .LE. HUGE(V2))VT=MAX(VT,V2)
	      END IF
	    END DO
! A floor-valued peak carries no committed field -- counting it would
! relax the veto exactly where it is needed (a floored ray among sane
! siblings). Only rays with a real peak set the reference scale.
	    IF(VT .GT. 1.0E-28_LDP .AND. VT .LE. HUGE(VT))THEN
	      NOK=NOK+1
	      VPK(NOK)=VT
	    END IF
	  END DO
	  IF(NOK .EQ. 0)THEN
	    REF(LS2)=-1.0_LDP
	    CYCLE
	  END IF
	  DO I2=2,NOK
	    VT=VPK(I2)
	    J2=I2-1
	    DO WHILE(J2 .GE. 1)
	      IF(VPK(J2) .LE. VT)EXIT
	      VPK(J2+1)=VPK(J2)
	      J2=J2-1
	    END DO
	    VPK(J2+1)=VT
	  END DO
	  REF(LS2)=VPK((NOK+1)/2)
	END DO
	DEALLOCATE(VPK)
	RETURN
	END SUBROUTINE KN_JMP_SIBREF_V1
!
! KN_SIB_STAT / KN_SIB_DEPTH_SNAP_V1 (diagnostic, [KN_JUMP_DIAG]):
! same-depth sibling distribution for a single veto-trigger cell.
! KN_JMP_SIBREF_V1's REF is the median of per-ray COLUMN MAXIMA over
! all compressing depths -- it cannot say whether sibling rays carry
! comparable intensity at one model depth K. This snapshot resolves
! J_PNT(K,RS) per ray, keeps only rays whose ray point is valid and
! whose retained store value is finite and positive, and reports
! order statistics on that same-depth sample. Built serially before
! the OpenMP ray loop: once the loop runs, committing rays rewrite
! the store and any in-loop read of a sibling column would race
! those writes. Read-only; no solver state is touched.
!
! Percentile convention (documented, deterministic): valid values
! are sorted ascending by insertion sort; VMIN/V10/VMED/V90/VMAX are
! nearest-rank order statistics with index CEILING(p*N) clamped to
! [1,N], except VMED which uses the upper-middle rank (N+1)/2 to
! match KN_JMP_SIBREF_V1. RANK = 1 + count of siblings strictly
! below VRAY (ties share the lower rank); PCT = 100*count_below/N.
!
	SUBROUTINE KN_SIB_DEPTH_SNAP_V1(KQ,NLO,NHI,RS_TGT,STORE,ST)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	INTEGER KQ,NLO,NHI,RS_TGT
	REAL(KIND=LDP) STORE(:,:,:)
	TYPE(KN_SIB_STAT) ST(:)
	INTEGER IS,RS,KC,NOK,JP,I2,J2,IOS,NSL
	REAL(KIND=LDP) V,VT
	REAL(KIND=LDP), ALLOCATABLE :: WRK(:)
!
	NSL=NHI-NLO+1
	DO IS=1,NSL
	  ST(IS)=KN_SIB_STAT()
	END DO
	KC=COMP_DEPTH_IDX(KQ)
	IF(KC .LT. 1 .OR. NSL .LT. 1)RETURN
	ALLOCATE(WRK(KN_NP),STAT=IOS)
	IF(IOS .NE. 0)THEN
	  DO IS=1,NSL
	    ST(IS)%N=-1
	  END DO
	  RETURN
	END IF
	DO IS=1,NSL
	  NOK=0
	  DO RS=1,KN_NP
	    JP=J_PNT(KQ,RS)
	    IF(JP .LT. 1 .OR. JP .GT. NI_RAY(RS))CYCLE
	    V=STORE(KC,RS,NLO+IS-1)
	    IF(.NOT.(ABS(V) .LE. HUGE(V)))CYCLE
	    IF(V .LE. 0.0_LDP)CYCLE
	    NOK=NOK+1
	    WRK(NOK)=V
	  END DO
	  ST(IS)%N=NOK
	  IF(NOK .EQ. 0)CYCLE
	  DO I2=2,NOK
	    VT=WRK(I2)
	    J2=I2-1
	    DO WHILE(J2 .GE. 1)
	      IF(WRK(J2) .LE. VT)EXIT
	      WRK(J2+1)=WRK(J2)
	      J2=J2-1
	    END DO
	    WRK(J2+1)=VT
	  END DO
	  ST(IS)%VMIN=WRK(1)
	  ST(IS)%VMAX=WRK(NOK)
	  ST(IS)%VMED=WRK((NOK+1)/2)
	  ST(IS)%V10=WRK(MAX(1,CEILING(0.10_LDP*NOK)))
	  ST(IS)%V90=WRK(MAX(1,CEILING(0.90_LDP*NOK)))
	  IF(RS_TGT .GE. 1 .AND. RS_TGT .LE. KN_NP)THEN
	    V=STORE(KC,RS_TGT,NLO+IS-1)
	    IF(ABS(V) .LE. HUGE(V) .AND. V .GT. 0.0_LDP)THEN
	      ST(IS)%VRAY=V
	      J2=0
	      DO I2=1,NOK
	        IF(WRK(I2) .LT. V)J2=J2+1
	      END DO
	      ST(IS)%RANK=J2+1
	      ST(IS)%PCT=100.0_LDP*J2/NOK
	    END IF
	  END IF
	END DO
	DEALLOCATE(WRK)
	RETURN
	END SUBROUTINE KN_SIB_DEPTH_SNAP_V1
!
! ----------------------------------------------------------------
! KN_GEO_STATS_V1: order statistics for one value sample, same
! convention as KN_SIB_DEPTH_SNAP_V1 (ascending insertion sort,
! nearest-rank CEILING(p*N), upper-middle median, rank = 1 +
! count strictly below the target value). VT<=0 means the target
! ray has no valid sample; rank statistics are then meaningless
! and stay at their -1/0 defaults.
! ----------------------------------------------------------------
	SUBROUTINE KN_GEO_STATS_V1(VAL,NT,VT,ST)
	REAL(KIND=LDP) VAL(:),VT,VTS
	INTEGER NT
	TYPE(KN_GEO_SUB) ST
	REAL(KIND=LDP) WRK(NT)
	INTEGER I2,J2
	ST%N=NT
	IF(NT .LT. 1)RETURN
	WRK=VAL(1:NT)
	DO I2=2,NT
	  VTS=WRK(I2); J2=I2-1
	  DO WHILE(J2 .GE. 1 .AND. WRK(J2) .GT. VTS)
	    WRK(J2+1)=WRK(J2); J2=J2-1
	  END DO
	  WRK(J2+1)=VTS
	END DO
	ST%VMIN=WRK(1)
	ST%V10=WRK(MAX(1,CEILING(0.10_LDP*NT)))
	ST%VMED=WRK((NT+1)/2)
	ST%V90=WRK(MAX(1,CEILING(0.90_LDP*NT)))
	ST%VMAX=WRK(NT)
	IF(VT .GT. 0.0_LDP)THEN
	  ST%VRAY=VT
	  J2=0
	  DO I2=1,NT
	    IF(WRK(I2) .LT. VT)J2=J2+1
	  END DO
	  ST%RANK=J2+1
	  ST%PCT=100.0_LDP*J2/NT
	END IF
	RETURN
	END SUBROUTINE KN_GEO_STATS_V1
!
! ----------------------------------------------------------------
! KN_SIB_GEO_V1: geometry-conditioned sibling comparison for one
! (model depth KQ, store slot, channel store, target ray). Keeps
! the per-ray retained values plus impact parameter P, local
! direction cosine MU and signed GAM at the KQ ray point, then
! reports order statistics for all valid rays and for the
! KN_GEO_NB nearest rays in P and in MU. P^2 = R_RAY^2 - Z^2 is
! exact on this ray grid (R_RAY was built as SQRT(Z^2+P^2)); the
! dummy P array of FG_J_CMF_NONMONO_V1 is not retained, so this
! reconstruction is the only access path. Read-only.
! ----------------------------------------------------------------
	SUBROUTINE KN_SIB_GEO_V1(KQ,SLOT,RS_TGT,STORE,REP)
	INTEGER KQ,SLOT,RS_TGT
	REAL(KIND=LDP) STORE(:,:,:)
	TYPE(KN_GEO_REP) REP
	INTEGER KC,JP,RS,NS,N1,N2,I2,J2,II
	REAL(KIND=LDP) V,PT,MUT,GT,VT
	REAL(KIND=LDP), ALLOCATABLE :: VAL(:),PG(:),PM(:),PA(:),WK(:)
	INTEGER, ALLOCATABLE :: O1(:),O2(:)
	KC=COMP_DEPTH_IDX(KQ)
	REP%NRAW=0; REP%P_T=-1.0_LDP; REP%MU_T=-1.0_LDP
	REP%GAM_T=-1.0_LDP
	IF(KC .LT. 1)RETURN
	IF(.NOT.(ALLOCATED(R_RAY) .AND. ALLOCATED(Z) .AND.
	1 ALLOCATED(GAM)))RETURN
	NS=0
	DO RS=1,SIZE(STORE,2)
	  JP=J_PNT(KQ,RS)
	  IF(JP .LT. 1 .OR. JP .GT. NI_RAY(RS))CYCLE
	  V=STORE(KC,RS,SLOT)
	  IF(.NOT.(ABS(V) .LE. HUGE(V)) .OR. V .LE. 0.0_LDP)CYCLE
	  NS=NS+1
	END DO
	IF(NS .LT. 1)RETURN
	ALLOCATE(VAL(NS),PG(NS),PM(NS),PA(NS),O1(NS),O2(NS),WK(NS))
	N1=0
	DO RS=1,SIZE(STORE,2)
	  JP=J_PNT(KQ,RS)
	  IF(JP .LT. 1 .OR. JP .GT. NI_RAY(RS))CYCLE
	  V=STORE(KC,RS,SLOT)
	  IF(.NOT.(ABS(V) .LE. HUGE(V)) .OR. V .LE. 0.0_LDP)CYCLE
	  N1=N1+1
	  VAL(N1)=V
	  PG(N1)=SQRT(MAX(R_RAY(JP,RS)**2-Z(JP,RS)**2,0.0_LDP))
	  PM(N1)=Z(JP,RS)/R_RAY(JP,RS)
	  PA(N1)=GAM(JP,RS)
	  IF(RS .EQ. RS_TGT)THEN
	    PT=PG(N1); MUT=PM(N1); GT=PA(N1)
	    REP%P_T=PT; REP%MU_T=MUT; REP%GAM_T=GT
	  END IF
	END DO
	REP%NRAW=N1
!
! Target value for the rank statistics: re-read the target ray's
! store cell directly (the fill loop keeps values only, not ray
! indices, and matching by value would be wrong on ties).
!
	V=-1.0_LDP
	IF(RS_TGT .GE. 1 .AND. RS_TGT .LE. SIZE(STORE,2))THEN
	  JP=J_PNT(KQ,RS_TGT)
	  IF(JP .GE. 1 .AND. JP .LE. NI_RAY(RS_TGT))THEN
	    VT=STORE(KC,RS_TGT,SLOT)
	    IF(ABS(VT) .LE. HUGE(VT) .AND. VT .GT. 0.0_LDP)V=VT
	  END IF
	END IF
!
! All-valid statistics; the target ray is one sample of N1,
! matching the KN_SIB_DEPTH_SNAP_V1 convention.
!
	CALL KN_GEO_STATS_V1(VAL,N1,V,REP%SUB(1))
!
! Nearest-in-P and nearest-in-MU subsets: selection sort the
! indices by |PG-P_T| / |PM-MU_T|, take the first KN_GEO_NB
! (or fewer when NS is smaller). Ties keep sample order, which is
! deterministic because the fill loop runs RS=1..NP.
!
	N2=MIN(KN_GEO_NB,N1)
	IF(N2 .GT. 0 .AND. REP%P_T .GT. -1.0_LDP)THEN
	  PA=ABS(PG-REP%P_T)
	  O1=[(I2,I2=1,N1)]
	  DO I2=2,N1
	    J2=I2-1
	    DO WHILE(J2 .GE. 1 .AND.
	1   (PA(O1(J2)) .GT. PA(O1(J2+1)) .OR.
	2    (PA(O1(J2)) .EQ. PA(O1(J2+1)) .AND.
	3     O1(J2) .GT. O1(J2+1))))
	      II=O1(J2); O1(J2)=O1(J2+1); O1(J2+1)=II; J2=J2-1
	    END DO
	  END DO
	  DO I2=1,N2
	    WK(I2)=VAL(O1(I2))
	  END DO
	  CALL KN_GEO_STATS_V1(WK,N2,V,REP%SUB(2))
	END IF
	IF(N2 .GT. 0 .AND. REP%MU_T .GT. -1.0_LDP)THEN
	  PA=ABS(PM-REP%MU_T)
	  O2=[(I2,I2=1,N1)]
	  DO I2=2,N1
	    J2=I2-1
	    DO WHILE(J2 .GE. 1 .AND.
	1   (PA(O2(J2)) .GT. PA(O2(J2+1)) .OR.
	2    (PA(O2(J2)) .EQ. PA(O2(J2+1)) .AND.
	3     O2(J2) .GT. O2(J2+1))))
	      II=O2(J2); O2(J2)=O2(J2+1); O2(J2+1)=II; J2=J2-1
	    END DO
	  END DO
	  DO I2=1,N2
	    WK(I2)=VAL(O2(I2))
	  END DO
	  CALL KN_GEO_STATS_V1(WK,N2,V,REP%SUB(3))
	END IF
	DEALLOCATE(VAL,PG,PM,PA,O1,O2,WK)
	RETURN
	END SUBROUTINE KN_SIB_GEO_V1
!
! ==============================================================================
!
! KN_PROD_RESID_V1 ([KN_NOCP_PROBE] MODE 1 isolation, 20-Nov-2026):
! the residual pool the global controller reads. The diagnostic
! probe ray keeps its RES_LS entry and its own telemetry, but it
! must not feed KN_RF_RESID -- its seed-dependent solve would
! otherwise set the maturity gate input for rays it cannot commit.
! XRAY is the armed probe index (0 = no probe). Three cases, in
! order: (A) any non-diverged production ray -> its max residual,
! the old MAXVAL(RES,MASK=NDV==0) when XRAY=0; (B) production
! rays exist but all diverged -> max over production residuals
! only, still probe-free; (C) no production ray at all -> fixed
! sentinel 1.0, never MAXVAL(RES). The probe's value can never
! reach the controller: 1.0 is the established fail-closed
! residual sentinel (unsolved/diverged rays report 1.0), sits
! above GS_MATURE_TOL and GS_UNSAFE_TOL so the gate cannot read
! mature, and is positive so the KN_RF_RESID>0 guard still lets
! the omega pool run -- where an empty production pool retains
! OMEGA_PREV via the KN_RHO_MIN_SAM path. KN_PROD_POOL_STAT
! reports which branch the value came from so a caller can tell
! a measured residual from the sentinel: 0 normal pool,
! 1 all-diverged fallback, 2 no-production sentinel.
!
	PURE REAL(KIND=LDP) FUNCTION KN_PROD_RESID_V1(RES,NDV,XRAY)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	REAL(KIND=LDP), INTENT(IN) :: RES(:)
	INTEGER, INTENT(IN) :: NDV(:),XRAY
	INTEGER I2,NOK
	NOK=0
	KN_PROD_RESID_V1=-HUGE(1.0_LDP)
	DO I2=1,SIZE(NDV)
	  IF(I2 .NE. XRAY .AND. NDV(I2) .EQ. 0)THEN
	    NOK=NOK+1
	    KN_PROD_RESID_V1=MAX(KN_PROD_RESID_V1,RES(I2))
	  END IF
	END DO
	IF(NOK .EQ. 0)THEN
	  DO I2=1,SIZE(NDV)
	    IF(I2 .NE. XRAY)
	1    KN_PROD_RESID_V1=MAX(KN_PROD_RESID_V1,RES(I2))
	  END DO
	END IF
	IF(KN_PROD_RESID_V1 .EQ. -HUGE(1.0_LDP))
	1  KN_PROD_RESID_V1=1.0_LDP
	END FUNCTION KN_PROD_RESID_V1
!
! KN_PROD_POOL_STAT: which branch KN_PROD_RESID_V1 takes for the
! same (NDV,XRAY) -- 0 a non-diverged production ray exists,
! 1 production rays exist but all diverged, 2 no production ray
! at all (the 1.0 sentinel case).
!
	PURE INTEGER FUNCTION KN_PROD_POOL_STAT(NDV,XRAY)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: NDV(:),XRAY
	INTEGER I2,NOK,NPR
	NOK=0; NPR=0
	DO I2=1,SIZE(NDV)
	  IF(I2 .NE. XRAY)THEN
	    NPR=NPR+1
	    IF(NDV(I2) .EQ. 0)NOK=NOK+1
	  END IF
	END DO
	KN_PROD_POOL_STAT=2
	IF(NPR .GT. 0)THEN
	  KN_PROD_POOL_STAT=1
	  IF(NOK .GT. 0)KN_PROD_POOL_STAT=0
	END IF
	END FUNCTION KN_PROD_POOL_STAT
!
! KN_PROD_OMEGA_OK (MODE 1, 20-Nov-2026): may the production
! residual pool feed the adaptive-omega controller this refresh?
! Status 2 (no production rays) must not -- KN_RF_RESID is then
! the fail-closed 1.0 sentinel, not a measured residual, so both
! the V2 rho pool and the legacy cross-refresh ratio have to keep
! their previous state (and KN_RF_RESID_PRV must not record the
! sentinel as this refresh's denominator for the next ratio).
!
	PURE LOGICAL FUNCTION KN_PROD_OMEGA_OK(ISTAT)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: ISTAT
	KN_PROD_OMEGA_OK=(ISTAT .NE. 2)
	END FUNCTION KN_PROD_OMEGA_OK
!
! KN_CERT_CH / KN_CERTIFY (Phase 2.15, 20-Nov-2026): the
! authoritative convergence classifier. Per channel, the nominal
! exits (IXIT 0/1/2) do not certify by themselves:
! RES<=KN_RAY_TOL certifies only when the independent one-pass
! verify residual Q also passes (LCERT=T); a verify pass that ran
! and failed degrades to STAGNATION with reason 1; a verify result
! that never materialised is INVALID (fail closed). RES>TOL under
! a bulk exit meets only the provisional contract (BULK_ONLY);
! any nominal exit arriving with an inconsistent residual is
! INVALID. KN_CERTIFY folds the two channels with the
! severity-ordered class codes, short-circuits diverged rays
! to DIVERGENCE, and (Phase 2.16) short-circuits rays flagged
! invalid at the detecting site to INVALID_STATE first.
!
	PURE SUBROUTINE KN_CERT_CH(IXIT,RES,Q,LCERT,ISTAT,IREA)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: IXIT
	REAL(KIND=LDP), INTENT(IN) :: RES,Q
	LOGICAL, INTENT(IN) :: LCERT
	INTEGER, INTENT(OUT) :: ISTAT,IREA
	LOGICAL LRF,LQF
	REAL(KIND=LDP) LTOL
!
! [KN_FORCING_TOL] (WP-6): KN_CERT_CH is PURE so it cannot arm the
! module sentinel -- resolve KN_RAY_TOL_EFF's unset (<=0) state to a
! local instead. A caller that reaches KN_CERTIFY without a preceding
! KNOP_RAY_SOLVE_V1 pass sees the same tolerance as the armed solve.
!
	LTOL=KN_RAY_TOL_EFF
	IF(LTOL .LE. 0.0_LDP)LTOL=KN_RAY_TOL
	LRF=(RES .EQ. RES) .AND. (ABS(RES) .LT. HUGE(RES))
	LQF=(Q .EQ. Q) .AND. (ABS(Q) .LT. HUGE(Q))
!
! RES is a max norm of |dFLD|/scale terms, so any negative value is
! not a slow-contraction report -- it is a broken residual, and a
! broken residual cannot certify (Phase 2.16, reason 3).
!
	IF(.NOT. LRF .OR. RES .LT. 0.0_LDP)THEN
	  ISTAT=KN_CS_INV; IREA=3; RETURN
	END IF
	IF(IXIT .LT. 0 .OR. IXIT .GT. 6)THEN
	  ISTAT=KN_CS_INV; IREA=5; RETURN
	END IF
	IF(IXIT .EQ. 5)THEN
	  ISTAT=KN_CS_DIV; IREA=6; RETURN
	END IF
	IF(IXIT .EQ. 4)THEN
	  ISTAT=KN_CS_ITLIM; IREA=0; RETURN
	END IF
	IF(IXIT .EQ. 3 .OR. IXIT .EQ. 6)THEN
	  ISTAT=KN_CS_STAG; IREA=0; RETURN
	END IF
	IF(RES .LE. LTOL)THEN
	  IF(.NOT. LCERT)THEN
	    ISTAT=KN_CS_FULL; IREA=0; RETURN
	  END IF
	  IF(LQF .AND. Q .GE. 0.0_LDP .AND. Q .LE. LTOL)THEN
	    ISTAT=KN_CS_FULL; IREA=0
	  ELSE IF(LQF .AND. Q .GT. 0.0_LDP)THEN
	    ISTAT=KN_CS_STAG; IREA=1
	  ELSE
	    ISTAT=KN_CS_INV; IREA=2
	  END IF
	ELSE IF(IXIT .EQ. 2 .AND. KN_RAY_BULK_TOL .GT. 0.0_LDP .AND.
	1    RES .LE. KN_RAY_BULK_TOL)THEN
!
! BULK_ONLY is provisional, not converged, but it still cannot
! stand on a verify result that is missing (-1), negative or
! non-finite when certification is on (Phase 2.16, reason 2).
! LCERT=F keeps the legacy contract: no verify is consulted.
!
	  IF(LCERT .AND. .NOT. (LQF .AND. Q .GE. 0.0_LDP))THEN
	    ISTAT=KN_CS_INV; IREA=2
	  ELSE
	    ISTAT=KN_CS_BULK; IREA=0
	  END IF
	ELSE
	  ISTAT=KN_CS_INV; IREA=5
	END IF
	END SUBROUTINE KN_CERT_CH
!
! INVR (Phase 2.16): ray-local invalid-state reason set at the site
! that detected it -- 3 invalid residual, 7 non-finite transfer
! coefficient or input field, 8 non-positive frequency span or bad
! geometry, 9 allocation failure. DIVERGED still governs containment
! (the sweeps and the 800 heal path read it unchanged); INVR carries
! the distinction so a repaired NaN/Inf coefficient classifies
! INVALID_STATE rather than genuine DIVERGENCE. Checked before the
! NDIV fold: invalid state outranks finite runaway when both are
! present. Optional so legacy callers (unit table, older call sites)
! keep the two-channel fold semantics.
!
	PURE SUBROUTINE KN_CERTIFY(IXM,IXP,RESM,RESP,QM,QP,NDIV,
	1   LCERT,ISTAT,IREA,INVR)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: IXM,IXP,NDIV
	REAL(KIND=LDP), INTENT(IN) :: RESM,RESP,QM,QP
	LOGICAL, INTENT(IN) :: LCERT
	INTEGER, INTENT(OUT) :: ISTAT,IREA
	INTEGER, OPTIONAL, INTENT(IN) :: INVR
	INTEGER ISM,ISP,IRM,IRP
!
! Nested rather than combined: Fortran does not guarantee
! short-circuit evaluation, so INVR must not be referenced before
! PRESENT confirms it exists (portability, all compilers).
!
	IF(PRESENT(INVR))THEN
	  IF(INVR .NE. 0)THEN
	    ISTAT=KN_CS_INV; IREA=INVR; RETURN
	  END IF
	END IF
	IF(NDIV .NE. 0)THEN
	  ISTAT=KN_CS_DIV; IREA=6; RETURN
	END IF
	CALL KN_CERT_CH(IXM,RESM,QM,LCERT,ISM,IRM)
	CALL KN_CERT_CH(IXP,RESP,QP,LCERT,ISP,IRP)
	IF(ISM .GE. ISP)THEN
	  ISTAT=ISM; IREA=IRM
	ELSE
	  ISTAT=ISP; IREA=IRP
	END IF
	END SUBROUTINE KN_CERTIFY
!
! KN_OMEGA_POOL_V1 (audit Issues 2 + 5): pool the non-diverged rays'
! per-direction same-map contraction ratios, take the P90 quantile
! and map it to the next INEXT_RELAX target. The ratios describe the
! INNER per-ray field solve, not the outer lagged-store map, so the
! omega = 1/(1+rho) update is a damping heuristic: it suppresses
! expansive or oscillating modes (rho >= 1 -> omega <= 1/2) without
! claiming the optimal-underrelaxation formula of a signed
! eigenvalue analysis. Below KN_RHO_MIN_SAM samples the P90 index is
! just the pool maximum, so the controller keeps OMEGA_PREV and
! reports coverage instead of letting one ray set the update.
! EXCL ([KN_NOCP_PROBE] MODE 1, optional): ray index whose samples
! are withheld from the pool while RHOM/RHOP keep their values for
! diagnostics. Absent or 0 samples every ray, exactly as before.
!
	SUBROUTINE KN_OMEGA_POOL_V1(RHOM,RHOP,NDV,OMEGA_PREV,OMEGA_NEW,
	1    NSAM,RHO_P90,RHO_MED,RHO_MX,EXCL)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	INTEGER NDV(:)
	REAL(KIND=LDP) RHOM(:),RHOP(:)
	REAL(KIND=LDP) OMEGA_PREV,OMEGA_NEW,RHO_P90,RHO_MED,RHO_MX
	INTEGER NSAM
	INTEGER, OPTIONAL, INTENT(IN) :: EXCL
	INTEGER I2,K2,NRAY,XEX
	REAL(KIND=LDP) T2
	REAL(KIND=LDP), ALLOCATABLE :: POOL(:)
!
	NRAY=SIZE(NDV)
	OMEGA_NEW=OMEGA_PREV
	NSAM=0
	RHO_P90=0.0_LDP; RHO_MED=0.0_LDP; RHO_MX=0.0_LDP
	XEX=0
	IF(PRESENT(EXCL))XEX=EXCL
	ALLOCATE(POOL(2*NRAY),STAT=I2)
	IF(I2 .NE. 0)RETURN
	DO I2=1,NRAY
	  IF(I2 .NE. XEX .AND. NDV(I2) .EQ. 0)THEN
	    IF(RHOM(I2) .GT. 0.0_LDP)THEN
	      NSAM=NSAM+1; POOL(NSAM)=RHOM(I2)
	    END IF
	    IF(RHOP(I2) .GT. 0.0_LDP)THEN
	      NSAM=NSAM+1; POOL(NSAM)=RHOP(I2)
	    END IF
	  END IF
	END DO
	IF(NSAM .GE. KN_RHO_MIN_SAM)THEN
	  DO I2=1,NSAM-1
	    DO K2=I2+1,NSAM
	      IF(POOL(K2) .LT. POOL(I2))THEN
	        T2=POOL(I2)
	        POOL(I2)=POOL(K2)
	        POOL(K2)=T2
	      END IF
	    END DO
	  END DO
	  RHO_MX=POOL(NSAM)
	  RHO_MED=POOL((NSAM+1)/2)
	  T2=POOL(MIN(NSAM,(9*NSAM+9)/10))
	  RHO_P90=MIN(MAX(T2,0.05_LDP),20.0_LDP)
	  OMEGA_NEW=0.5_LDP*OMEGA_PREV+
	1    0.5_LDP*MIN(1.0_LDP,
	2    MAX(0.05_LDP,1.0_LDP/(1.0_LDP+RHO_P90)))
	END IF
	DEALLOCATE(POOL)
	RETURN
	END SUBROUTINE KN_OMEGA_POOL_V1
!
! KN_OSGN_STEP (WP-5 kernel): one signed-Aitken omega update from the
! accumulated dot products of a residual pair. DXDR = <dx,dr>,
! DR2 = <dr,dr>, RC2 = ||r_cur||^2, RP2 = ||r_prev||^2 (all already
! slot-normalized by FG_OSGN_COL_FIN). Returns the omega to apply
! and an exit code the caller reports or falls back on:
!   ICODE 0 = denominator guard: ||dr||^2 <= EPSG*||r_cur||^2, keep
!             OMEGA_PREV (the residual barely moved, the formula
!             would divide noise).
!   ICODE 1 = residual decreased: apply -<dx,dr>/<dr,dr> clamped to
!             [OMIN,OMAX]; NRET reset.
!   ICODE 2 = residual did not decrease: first failure of the
!             episode, halve the applied omega and retry once.
!   ICODE 3 = still not decreasing after the retry: signal the
!             caller to run the unaccelerated estimator instead.
! On a scalar map G(x)=lam*x the formula returns 1/(1-lam)
! regardless of OMEGA_PREV (dr = (lam-1)*dx exactly).
!
	SUBROUTINE KN_OSGN_STEP(DXDR,DR2,RC2,RP2,OMEGA_PREV,
	1    OMIN,OMAX,EPSG,NRET,OMEGA_NEW,ICODE)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	REAL(KIND=LDP), INTENT(IN) :: DXDR,DR2,RC2,RP2
	REAL(KIND=LDP), INTENT(IN) :: OMEGA_PREV,OMIN,OMAX,EPSG
	INTEGER, INTENT(INOUT) :: NRET
	REAL(KIND=LDP), INTENT(OUT) :: OMEGA_NEW
	INTEGER, INTENT(OUT) :: ICODE
	OMEGA_NEW=OMEGA_PREV
	ICODE=0
	IF(DR2 .LE. EPSG*MAX(RC2,1.0E-300_LDP))RETURN
	IF(RC2 .LT. RP2)THEN
	  OMEGA_NEW=MIN(MAX(-DXDR/DR2,OMIN),OMAX)
	  NRET=0
	  ICODE=1
	ELSE IF(NRET .EQ. 0)THEN
	  OMEGA_NEW=MAX(OMIN,0.5_LDP*OMEGA_PREV)
	  NRET=1
	  ICODE=2
	ELSE
	  ICODE=3
	END IF
	RETURN
	END SUBROUTINE KN_OSGN_STEP
!
! FG_OSGN_COL_FIN (WP-5): fold the column buffers captured during
! this call's writes into the per-slot history and the sweep
! accumulators. For every touched slot: r_cur = (T1-T2)/DEN,
! dx = (T2-XPRV)/DEN, dr = r_cur - RPRV/DEN with DEN the write-time
! denominator (MAX(T2, 1E-4*VMAX), the churn metric's
! normalization). Slots with no valid base (XPRV<0) only re-base;
! untouched slots keep their own history so their next touch
! resumes their own sequence. Called lazily on the column
! transition inside the sweep write and once for the pending last
! column inside FG_OSGN_UPDATE.
!
	SUBROUTINE FG_OSGN_COL_FIN(ICOL)
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: ICOL
	INTEGER KC,LS,NC2,NP2
	REAL(KIND=LDP) DENV,DXV,DRV,RCV,RPV
	IF(.NOT. ALLOCATED(FG_OSGN_XP))RETURN
	NC2=SIZE(FG_OSGN_XP,1); NP2=SIZE(FG_OSGN_XP,2)
	IF(ICOL .LT. 1 .OR. ICOL .GT. SIZE(FG_OSGN_XP,3))RETURN
	DO LS=1,NP2
	  DO KC=1,NC2
	    IF(FG_OSGN_TP(KC,LS))THEN
	      DENV=MAX(FG_OSGN_DP(KC,LS),1.0E-300_LDP)
	      RCV=(FG_OSGN_C1P(KC,LS)-FG_OSGN_C2P(KC,LS))/DENV
	      IF(FG_OSGN_XP(KC,LS,ICOL) .GE. 0.0_LDP)THEN
	        DXV=(FG_OSGN_C2P(KC,LS)-FG_OSGN_XP(KC,LS,ICOL))/DENV
	        RPV=FG_OSGN_RP(KC,LS,ICOL)/DENV
	        DRV=RCV-RPV
	        FG_OSGN_ACC(1)=FG_OSGN_ACC(1)+DXV*DRV
	        FG_OSGN_ACC(2)=FG_OSGN_ACC(2)+DRV*DRV
	        FG_OSGN_ACC(3)=FG_OSGN_ACC(3)+RCV*RCV
	        FG_OSGN_ACC(4)=FG_OSGN_ACC(4)+RPV*RPV
	      END IF
	      FG_OSGN_XP(KC,LS,ICOL)=FG_OSGN_C2P(KC,LS)
	      FG_OSGN_RP(KC,LS,ICOL)=
	1        FG_OSGN_C1P(KC,LS)-FG_OSGN_C2P(KC,LS)
	    END IF
	    IF(FG_OSGN_TM(KC,LS))THEN
	      DENV=MAX(FG_OSGN_DM(KC,LS),1.0E-300_LDP)
	      RCV=(FG_OSGN_C1M(KC,LS)-FG_OSGN_C2M(KC,LS))/DENV
	      IF(FG_OSGN_XM(KC,LS,ICOL) .GE. 0.0_LDP)THEN
	        DXV=(FG_OSGN_C2M(KC,LS)-FG_OSGN_XM(KC,LS,ICOL))/DENV
	        RPV=FG_OSGN_RM(KC,LS,ICOL)/DENV
	        DRV=RCV-RPV
	        FG_OSGN_ACC(1)=FG_OSGN_ACC(1)+DXV*DRV
	        FG_OSGN_ACC(2)=FG_OSGN_ACC(2)+DRV*DRV
	        FG_OSGN_ACC(3)=FG_OSGN_ACC(3)+RCV*RCV
	        FG_OSGN_ACC(4)=FG_OSGN_ACC(4)+RPV*RPV
	      END IF
	      FG_OSGN_XM(KC,LS,ICOL)=FG_OSGN_C2M(KC,LS)
	      FG_OSGN_RM(KC,LS,ICOL)=
	1        FG_OSGN_C1M(KC,LS)-FG_OSGN_C2M(KC,LS)
	    END IF
	  END DO
	END DO
	FG_OSGN_TP=.FALSE.
	FG_OSGN_TM=.FALSE.
	RETURN
	END SUBROUTINE FG_OSGN_COL_FIN
!
! FG_OSGN_UPDATE (WP-5): the per-sweep omega decision. Finalizes the
! pending last column, ignores sweeps already consumed (FG_OSGN_GUSE),
! resets the slot history when the coefficient fingerprint moves
! (populations changed -- the map is only the same while the freeze
! holds them), then prices the next omega through KN_OSGN_STEP.
! LFALL=T tells the caller to run the unaccelerated estimator
! instead (no fresh residual, or the retry budget is spent).
!
	SUBROUTINE FG_OSGN_UPDATE(OMEGA_IN,OMEGA_OUT,LFALL,ICODE)
	IMPLICIT NONE
	REAL(KIND=LDP), INTENT(IN) :: OMEGA_IN
	REAL(KIND=LDP), INTENT(OUT) :: OMEGA_OUT
	LOGICAL, INTENT(OUT) :: LFALL
	INTEGER, INTENT(OUT) :: ICODE
	REAL(KIND=LDP) FP(2)
	LFALL=.TRUE.
	OMEGA_OUT=OMEGA_IN
	ICODE=-1
	IF(.NOT. ALLOCATED(FG_OSGN_XP))RETURN
	IF(FG_OSGN_CF .GE. 1)THEN
	  CALL FG_OSGN_COL_FIN(FG_OSGN_CF)
	  FG_OSGN_CF=0
	END IF
	IF(FG_OSGN_GEN .LE. FG_OSGN_GUSE)RETURN
	FG_OSGN_GUSE=FG_OSGN_GEN
	FP=0.0_LDP
	IF(ALLOCATED(KN_CHI_EXT))THEN
	  FP(1)=SUM(DBLE(KN_CHI_EXT(1:KN_ND_EXT,1:KN_NCF)))
	  FP(2)=SUM(DBLE(KN_ETA_EXT(1:KN_ND_EXT,1:KN_NCF)))
	END IF
	IF(FG_OSGN_FPSET .AND.
	1   (FP(1) .NE. FG_OSGN_FP(1) .OR.
	2    FP(2) .NE. FG_OSGN_FP(2)))THEN
	  FG_OSGN_XP=-1.0_LDP
	  FG_OSGN_XM=-1.0_LDP
	  FG_OSGN_RP=0.0_LDP
	  FG_OSGN_RM=0.0_LDP
	  FG_OSGN_NRET=0
! The accumulated dots mixed this sweep against pre-change history
! -- a cross-map dx -- so the update must see an empty residual.
	  FG_OSGN_ACC=0.0_LDP
	END IF
	FG_OSGN_FP=FP
	FG_OSGN_FPSET=.TRUE.
	CALL KN_OSGN_STEP(FG_OSGN_ACC(1),FG_OSGN_ACC(2),
	1    FG_OSGN_ACC(3),FG_OSGN_ACC(4),OMEGA_IN,
	2    KN_OSGN_MIN,KN_OSGN_MAX,KN_OSGN_EPSG,
	3    FG_OSGN_NRET,OMEGA_OUT,ICODE)
! The estimator prices one sweep's (dx,dr) pair; the accumulators
! are per-sweep, not a running window -- stale pairs would pin the
! contraction test on old history.
	FG_OSGN_ACC=0.0_LDP
	FG_OSGN_WHYN=ICODE
	FG_OSGN_W(1)=OMEGA_OUT
	FG_OSGN_W(2)=FG_OSGN_ACC(3)
	FG_OSGN_W(3)=FG_OSGN_ACC(4)
	LFALL=(ICODE .EQ. 3)
	RETURN
	END SUBROUTINE FG_OSGN_UPDATE
!
! FG_OSGN_ALLOC (WP-5): allocate the Aitken history arrays to the
! live store grid and clear the state. Called lazily from the sweep
! write the first time an armed run reaches a compressing column;
! the flag guards every use, so the legacy path allocates nothing.
!
	SUBROUTINE FG_OSGN_ALLOC(NC2,NP2,NF2)
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: NC2,NP2,NF2
	INTEGER IA
	IF(ALLOCATED(FG_OSGN_XP))THEN
	  IF(SIZE(FG_OSGN_XP,1) .EQ. NC2 .AND.
	1     SIZE(FG_OSGN_XP,2) .EQ. NP2 .AND.
	2     SIZE(FG_OSGN_XP,3) .EQ. NF2)RETURN
	  DEALLOCATE(FG_OSGN_XP,FG_OSGN_XM,FG_OSGN_RP,FG_OSGN_RM,
	1    FG_OSGN_C1P,FG_OSGN_C1M,FG_OSGN_C2P,FG_OSGN_C2M,
	2    FG_OSGN_DP,FG_OSGN_DM,FG_OSGN_TP,FG_OSGN_TM)
	END IF
	ALLOCATE(FG_OSGN_XP(NC2,NP2,NF2),FG_OSGN_XM(NC2,NP2,NF2),
	1    FG_OSGN_RP(NC2,NP2,NF2),FG_OSGN_RM(NC2,NP2,NF2),
	2    FG_OSGN_C1P(NC2,NP2),FG_OSGN_C1M(NC2,NP2),
	3    FG_OSGN_C2P(NC2,NP2),FG_OSGN_C2M(NC2,NP2),
	4    FG_OSGN_DP(NC2,NP2),FG_OSGN_DM(NC2,NP2),
	5    FG_OSGN_TP(NC2,NP2),FG_OSGN_TM(NC2,NP2),STAT=IA)
	IF(IA .NE. 0)THEN
	  IF(ALLOCATED(FG_OSGN_XP))DEALLOCATE(FG_OSGN_XP)
	  IF(ALLOCATED(FG_OSGN_XM))DEALLOCATE(FG_OSGN_XM)
	  IF(ALLOCATED(FG_OSGN_RP))DEALLOCATE(FG_OSGN_RP)
	  IF(ALLOCATED(FG_OSGN_RM))DEALLOCATE(FG_OSGN_RM)
	  IF(ALLOCATED(FG_OSGN_C1P))DEALLOCATE(FG_OSGN_C1P)
	  IF(ALLOCATED(FG_OSGN_C1M))DEALLOCATE(FG_OSGN_C1M)
	  IF(ALLOCATED(FG_OSGN_C2P))DEALLOCATE(FG_OSGN_C2P)
	  IF(ALLOCATED(FG_OSGN_C2M))DEALLOCATE(FG_OSGN_C2M)
	  IF(ALLOCATED(FG_OSGN_DP))DEALLOCATE(FG_OSGN_DP)
	  IF(ALLOCATED(FG_OSGN_DM))DEALLOCATE(FG_OSGN_DM)
	  IF(ALLOCATED(FG_OSGN_TP))DEALLOCATE(FG_OSGN_TP)
	  IF(ALLOCATED(FG_OSGN_TM))DEALLOCATE(FG_OSGN_TM)
	  RETURN
	END IF
	FG_OSGN_XP=-1.0_LDP
	FG_OSGN_XM=-1.0_LDP
	FG_OSGN_RP=0.0_LDP
	FG_OSGN_RM=0.0_LDP
	FG_OSGN_C1P=0.0_LDP
	FG_OSGN_C1M=0.0_LDP
	FG_OSGN_C2P=0.0_LDP
	FG_OSGN_C2M=0.0_LDP
	FG_OSGN_DP=1.0E-300_LDP
	FG_OSGN_DM=1.0E-300_LDP
	FG_OSGN_TP=.FALSE.
	FG_OSGN_TM=.FALSE.
	FG_OSGN_CF=0
	FG_OSGN_ACC=0.0_LDP
	RETURN
	END SUBROUTINE FG_OSGN_ALLOC
!
! KN_FRC_UPDATE (WP-6): one Eisenstat & Walker 1996 Choice-2
! forcing-term step (eq. 4.3) per refresh. KN_FRC_FNEW is the
! population demand handed in by SET_FG_FRC_RES since the last
! update; KN_FRC_FPRV the previous accepted value. On the first
! armed call there is no ratio, so the update only seeds FPRV and
! leaves KN_RAY_TOL_EFF at the configured KN_RAY_TOL -- the first
! refresh under the flag always runs at the WP-1 default. A
! residual that stalls or rises pushes eta toward the cap, so the
! inner solve loosens when the outer map is far from convergence
! and tightens as the demand falls (E&W Choice 2 tracks the
! contraction, not the level). KN_FRC_CAP=0 means no I2 bound was
! installed (drivers); production always receives
! 0.1*GS_MATURE_TOL through the setter.
!
	SUBROUTINE KN_FRC_UPDATE()
	IMPLICIT NONE
	REAL(KIND=LDP) ETA_NEW,SFL,CAP
!
	KN_RAY_TOL_EFF=KN_RAY_TOL
	IF(KN_FRC_FNEW .LE. 0.0_LDP)RETURN
	IF(KN_FRC_FPRV .LE. 0.0_LDP)THEN
	  KN_FRC_FPRV=KN_FRC_FNEW
	  KN_FRC_FNEW=-1.0_LDP
	  KN_FRC_ETA=-1.0_LDP
	  KN_FRC_RAT=0.0_LDP
	  KN_FRC_SG=0
	  RETURN
	END IF
!
	KN_FRC_RAT=KN_FRC_FNEW/KN_FRC_FPRV
	ETA_NEW=KN_FRC_GAM*KN_FRC_RAT**KN_FRC_ALP
	KN_FRC_SG=0
	IF(KN_FRC_ETA .GT. 0.0_LDP)THEN
	  SFL=KN_FRC_GAM*KN_FRC_ETA**KN_FRC_ALP
	  IF(SFL .GT. 1.0E-1_LDP .AND. SFL .GT. ETA_NEW)THEN
	    ETA_NEW=SFL
	    KN_FRC_SG=1
	  END IF
	END IF
	KN_FRC_ETA=MIN(ETA_NEW,KN_FRC_ETAMX)
	CAP=KN_FRC_TMAX
	IF(KN_FRC_CAP .GT. 0.0_LDP)CAP=MIN(KN_FRC_TMAX,KN_FRC_CAP)
	KN_RAY_TOL_EFF=MIN(MAX(KN_FRC_ETA*(KN_FRC_TMAX/KN_FRC_ETAMX),
	1    KN_FRC_TMIN),CAP)
	KN_FRC_FPRV=KN_FRC_FNEW
	KN_FRC_FNEW=-1.0_LDP
	RETURN
	END SUBROUTINE KN_FRC_UPDATE
!
! FG_EVAL_STATE_PUSH_V1 / FG_EVAL_STATE_POP_V1 (audit D1):
! bracket a JFNK eval sweep. The eval's INIT pass clears every
! maturity census the production sweep built up, and its
! frequency passes then accumulate eval-side residuals into the
! same module fields -- the entry save in JFNK_RAD_SWEEP_V1 only
! covered the relaxation scalars. PUSH captures the full
! telemetry set before the eval span; POP writes it back after,
! so GET_FG_GS_MATURITY and the checkpoint writers read
! production values, never eval ones. The COMMON copy covers the
! error-record census the INIT pass also clears.
!
	SUBROUTINE FG_EVAL_STATE_PUSH_V1()
	IMPLICIT NONE
	INTEGER N_ERR_MAX,FG_ERR_CNT
	PARAMETER (N_ERR_MAX=1000)
	REAL(KIND=LDP) FG_ERR_ON_FREQ
	INTEGER FG_ERR_TYPE
	COMMON /FG_J_CMF_ERR/FG_ERR_ON_FREQ(N_ERR_MAX),
	1                    FG_ERR_TYPE(N_ERR_MAX),FG_ERR_CNT
!
	FG_EVAL_MAXCHG=FG_GS_MAXCHG
	FG_EVAL_SWMX=FG_SW_MAXCHG
	FG_EVAL_RFD=FG_RF_DCHG
	FG_EVAL_RFP=FG_RF_PEND
	FG_EVAL_RFRES=KN_RF_RESID
	FG_EVAL_INRLX=INEXT_RELAX
	FG_EVAL_RFPRV=KN_RF_RESID_PRV
	FG_EVAL_ARGK=FG_GS_ARGK
	FG_EVAL_ARGR=FG_GS_ARGR
	FG_EVAL_ARGL=FG_GS_ARGL
	FG_EVAL_GSYM=FG_GS_MAXSYM
	FG_EVAL_SSYM=FG_SW_MAXSYM
	FG_EVAL_SYK=FG_GS_SYMK
	FG_EVAL_SYR=FG_GS_SYMR
	FG_EVAL_SYL=FG_GS_SYML
	FG_EVAL_SYC=FG_GS_SYMC
	FG_EVAL_SWK=FG_SW_SYMK
	FG_EVAL_SWR=FG_SW_SYMR
	FG_EVAL_SWL=FG_SW_SYML
	FG_EVAL_SWC=FG_SW_SYMC
	FG_EVAL_ARGHK=FG_ARG_HK
	FG_EVAL_ARGHR=FG_ARG_HR
	FG_EVAL_ARGHL=FG_ARG_HL
	FG_EVAL_ARGV=FG_ARG_HV
	FG_EVAL_CLS=FG_GS_CLS
	FG_EVAL_NCNV=FG_GS_NCONV
	FG_EVAL_INCP=FG_INEXT_CAPPED
	FG_EVAL_SWCP=FG_SW_CAPPED
	FG_EVAL_SWCT=FG_SW_CAPTOT
	FG_EVAL_RFCP=FG_RF_CAPPED
	FG_EVAL_NBD=FG_GS_NBAD
	FG_EVAL_NTT=FG_GS_NTOT
	FG_EVAL_SWNC=FG_SW_NCONV
	FG_EVAL_NDIV=FG_GS_NDIV
	FG_EVAL_NBB=FG_GS_NBAD_BLK
	FG_EVAL_NTB=FG_GS_NTOT_BLK
	FG_EVAL_NST=FG_GS_NSTAL
	FG_EVAL_NPL=FG_GS_NPLAT
	FG_EVAL_HEAL=FG_DIV_HEAL
	FG_EVAL_JREJ=FG_COMMIT_REJ
	FG_EVAL_NCR=FG_NC_REJ
	FG_EVAL_NCC=FG_NC_CAP
	FG_EVAL_CAPF=FG_GS_CAP_FILE
	FG_EVAL_HOT=KN_HOT_SPENT
	FG_EVAL_NOS=FG_NOSLOT_CNT
	FG_EVAL_SRDY=KN_STORE_READY
	FG_EVAL_RFAC=FG_RF_ALL_CONV
	FG_EVAL_FRQ=FREQ_IDX_ITER
	FG_EVAL_EFRQ=FG_ERR_ON_FREQ
	FG_EVAL_ETYP=FG_ERR_TYPE
	FG_EVAL_ECNT=FG_ERR_CNT
	RETURN
	END SUBROUTINE FG_EVAL_STATE_PUSH_V1
!
	SUBROUTINE FG_EVAL_STATE_POP_V1()
	IMPLICIT NONE
	INTEGER N_ERR_MAX,FG_ERR_CNT
	PARAMETER (N_ERR_MAX=1000)
	REAL(KIND=LDP) FG_ERR_ON_FREQ
	INTEGER FG_ERR_TYPE
	COMMON /FG_J_CMF_ERR/FG_ERR_ON_FREQ(N_ERR_MAX),
	1                    FG_ERR_TYPE(N_ERR_MAX),FG_ERR_CNT
!
	FG_GS_MAXCHG=FG_EVAL_MAXCHG
	FG_SW_MAXCHG=FG_EVAL_SWMX
	FG_RF_DCHG=FG_EVAL_RFD
	FG_RF_PEND=FG_EVAL_RFP
	KN_RF_RESID=FG_EVAL_RFRES
	INEXT_RELAX=FG_EVAL_INRLX
	KN_RF_RESID_PRV=FG_EVAL_RFPRV
	FG_GS_ARGK=FG_EVAL_ARGK
	FG_GS_ARGR=FG_EVAL_ARGR
	FG_GS_ARGL=FG_EVAL_ARGL
	FG_GS_MAXSYM=FG_EVAL_GSYM
	FG_SW_MAXSYM=FG_EVAL_SSYM
	FG_GS_SYMK=FG_EVAL_SYK
	FG_GS_SYMR=FG_EVAL_SYR
	FG_GS_SYML=FG_EVAL_SYL
	FG_GS_SYMC=FG_EVAL_SYC
	FG_SW_SYMK=FG_EVAL_SWK
	FG_SW_SYMR=FG_EVAL_SWR
	FG_SW_SYML=FG_EVAL_SWL
	FG_SW_SYMC=FG_EVAL_SWC
	FG_ARG_HK=FG_EVAL_ARGHK
	FG_ARG_HR=FG_EVAL_ARGHR
	FG_ARG_HL=FG_EVAL_ARGHL
	FG_ARG_HV=FG_EVAL_ARGV
	FG_GS_CLS=FG_EVAL_CLS
	FG_GS_NCONV=FG_EVAL_NCNV
	FG_INEXT_CAPPED=FG_EVAL_INCP
	FG_SW_CAPPED=FG_EVAL_SWCP
	FG_SW_CAPTOT=FG_EVAL_SWCT
	FG_RF_CAPPED=FG_EVAL_RFCP
	FG_GS_NBAD=FG_EVAL_NBD
	FG_GS_NTOT=FG_EVAL_NTT
	FG_SW_NCONV=FG_EVAL_SWNC
	FG_GS_NDIV=FG_EVAL_NDIV
	FG_GS_NBAD_BLK=FG_EVAL_NBB
	FG_GS_NTOT_BLK=FG_EVAL_NTB
	FG_GS_NSTAL=FG_EVAL_NST
	FG_GS_NPLAT=FG_EVAL_NPL
	FG_DIV_HEAL=FG_EVAL_HEAL
	FG_COMMIT_REJ=FG_EVAL_JREJ
	FG_NC_REJ=FG_EVAL_NCR
	FG_NC_CAP=FG_EVAL_NCC
	FG_GS_CAP_FILE=FG_EVAL_CAPF
	KN_HOT_SPENT=FG_EVAL_HOT
	FG_NOSLOT_CNT=FG_EVAL_NOS
	KN_STORE_READY=FG_EVAL_SRDY
	FG_RF_ALL_CONV=FG_EVAL_RFAC
	FREQ_IDX_ITER=FG_EVAL_FRQ
	FG_ERR_ON_FREQ=FG_EVAL_EFRQ
	FG_ERR_TYPE=FG_EVAL_ETYP
	FG_ERR_CNT=FG_EVAL_ECNT
	RETURN
	END SUBROUTINE FG_EVAL_STATE_POP_V1
!
! KN_DTAU_INT_V1 (Nov-2026 audit, Task 2): the non-ZERO-method
! DTAU operator -- Euler-Maclaurin-corrected trapezoid with the
! unconditional min/max clamp the SOLUTION_METHOD='INTEGRAL' sweep
! block and the refresh BUILD_FREQ must share. Both callers pass
! the same chi_hat (CHI plus its |GAM|/DLN coupling increment
! already folded in), the ray-column Z and R, and get the same
! discrete optical-depth column back; the clamp is unconditional
! because the frequency-derivative term in chi_hat cannot be
! regularised by monotonic CHI interpolation. Sharing one routine
! makes sweep/refresh parity a construction fact, not a test
! coincidence.
!
	SUBROUTINE KN_DTAU_INT_V1(NI,CHI,DCHI,Z,R,DTAU)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	INTEGER NI
	REAL(KIND=LDP) CHI(NI),DCHI(NI),Z(NI),R(NI),DTAU(NI)
	INTEGER I
	REAL(KIND=LDP) DZ
	DO I=1,NI-1
	  DZ=Z(I)-Z(I+1)
	  DTAU(I)=0.5_LDP*DZ*( CHI(I)+CHI(I+1) +
	1    DZ*( DCHI(I+1)*Z(I+1)/R(I+1) -
	1    DCHI(I)*Z(I)/R(I) )/6.0_LDP )
	  IF( CHI(I) .LT. CHI(I+1) )THEN
	    DTAU(I)=MAX(CHI(I)*DZ,DTAU(I))
	    DTAU(I)=MIN(CHI(I+1)*DZ,DTAU(I))
	  ELSE
	    DTAU(I)=MIN(CHI(I)*DZ,DTAU(I))
	    DTAU(I)=MAX(CHI(I+1)*DZ,DTAU(I))
	  END IF
	END DO
	RETURN
	END SUBROUTINE KN_DTAU_INT_V1
!
! KN_FNV1A_* : standard 64-bit FNV-1a checksum (Fowler-Noll-Vo
! specification) over the raw byte representation of array
! elements. Offset basis 0xCBF29CE484222325 and prime
! 0x100000001B3 are the published spec values; both exceed or sit
! near signed INTEGER*8 range, so the basis enters through a BOZ
! literal whose bit pattern is the spec value.
!
! Integer arithmetic: Fortran leaves integer overflow
! processor-dependent, but the FNV recurrence needs arithmetic mod
! 2^64. ifort implements two's-complement wrap for INTEGER*8, which
! supplies exactly that; production flags carry no integer-overflow
! checking that would trap it. This reliance is compiler-specific
! and is verified empirically: unit_tests/f90/drv_fnv1a.f90 runs
! the published FNV-1a test vectors through this code compiled
! with the production flags, so any change in overflow semantics
! fails the vectors loudly rather than silently.
!
! Byte coverage: each REAL(LDP) element is TRANSFERred to
! INTEGER*8 (verified 64-bit == STORAGE_SIZE of REAL(LDP) in the
! test driver) and all 8 bytes are mixed, least-significant byte
! first, via ISHFT+IAND. Every stored bit participates; no bits
! are omitted. TRANSFER exposes the processor storage order, so
! the checksum is reproducible on a given executable/platform -
! all the diagnostic requires - but is not a cross-platform
! stable hash.
!
	PURE INTEGER*8 FUNCTION KN_FNV1A_I1(B) RESULT(H)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	INTEGER(SELECTED_INT_KIND(2)), INTENT(IN) :: B(:)
	INTEGER*8 :: W
	INTEGER :: K
!
	H=INT(Z'CBF29CE484222325',8)
	DO K=1,SIZE(B)
	  W=IAND(INT(B(K),8),255_8)
	  H=IEOR(H,W)
	  H=H*1099511628211_8
	END DO
	END FUNCTION KN_FNV1A_I1
!
	PURE INTEGER*8 FUNCTION KN_FNV1A_COEF(A) RESULT(H)
	USE SET_KIND_MODULE
	IMPLICIT NONE
	REAL(KIND=LDP), INTENT(IN) :: A(:,:,:)
	INTEGER*8 :: W,ID(3)
	INTEGER :: I,J,K,L
!
	H=INT(Z'CBF29CE484222325',8)
!
! Mix the extents first so the hashed sequence is unambiguous:
! two arrays of different shapes cannot produce the same element
! stream by accident.
!
	ID(1)=INT(SIZE(A,1),8)
	ID(2)=INT(SIZE(A,2),8)
	ID(3)=INT(SIZE(A,3),8)
	DO K=1,3
	  W=ID(K)
	  CALL KN_FNV1A_MIX8(H,W)
	END DO
	DO L=1,SIZE(A,3)
	  DO J=1,SIZE(A,2)
	    DO I=1,SIZE(A,1)
	      W=TRANSFER(A(I,J,L),W)
	      CALL KN_FNV1A_MIX8(H,W)
	    END DO
	  END DO
	END DO
	END FUNCTION KN_FNV1A_COEF
!
!	SUBROUTINE KN_FNV1A_MIX8(HH,VV) : mix all 8 bytes of a 64-bit
!	word, least-significant byte first. Shared by the dimension
!	prefix and the per-element loop so the FNV step is defined once.
!
	PURE SUBROUTINE KN_FNV1A_MIX8(HH,VV)
	IMPLICIT NONE
	INTEGER*8, INTENT(INOUT) :: HH
	INTEGER*8, INTENT(IN) :: VV
	INTEGER*8 :: B
	INTEGER :: KB
!
	DO KB=0,7
	  B=IAND(ISHFT(VV,-8*KB),255_8)
	  HH=IEOR(HH,B)
	  HH=HH*1099511628211_8
	END DO
	END SUBROUTINE KN_FNV1A_MIX8
!
! KN_NOCP_PROBE_RAY (diagnostic, phase 5.2): single definition of
! "is this the armed no-compressing probe ray". True only when the
! VADAT flag is on and LS equals the armed index; an out-of-range
! index can never match a real ray, so invalid values fail safe.
! The sweep bypass and the commit no-write guard both key on this
! predicate so the two cannot drift apart.
!
	PURE LOGICAL FUNCTION KN_NOCP_PROBE_RAY(LS)
	IMPLICIT NONE
	INTEGER, INTENT(IN) :: LS
	KN_NOCP_PROBE_RAY = KN_NOCP_PROBE .AND. LS .EQ. KN_NOCP_PROBE_LS
	END FUNCTION KN_NOCP_PROBE_RAY
!
! ----------------------------------------------------------------
! KN_ORD_SPV_IMPL (diagnostic-split worker, phase 5.5): the single
! source-evaluation implementation behind both KN_ORD_SPV
! (production, L_CNT=T) and KN_ORD_SPV_SHADOW (shadow, L_CNT=F).
! Module scope gives every caller an explicit interface and lets
! the unit-test driver exercise the compiled routine directly.
! Host-scope operands arrive as arguments; module-scope operands
! (GAM, KN_DLN_N, FG_FREQ_MATCH, KN_DBG_*) are read here exactly
! as the old internal routine read them. T1L/INEXT_V are local --
! the internal version reused host scratch, which was safe only
! because those host variables are OMP-private. The donor counter
! guard is nested because Fortran does not short-circuit .AND.:
! SIZE() on an unallocated array is undefined.
! ----------------------------------------------------------------
	SUBROUTINE KN_ORD_SPV_IMPL(SR_A,Q_A,DRF_A,JPR1_A,JPR2_A,
	1   WINX_A,IKC1_A,IKC2_A,LS_A,NCF_A,FLD_A,R,L,SPV,L_CNT)
	REAL(KIND=LDP) SR_A(:,:),Q_A(:,:),DRF_A(:),WINX_A(:)
	REAL(KIND=LDP) FLD_A(:,:),SPV
	INTEGER JPR1_A(:),JPR2_A(:),IKC1_A(:),IKC2_A(:)
	INTEGER LS_A,NCF_A,R,L,NNF2
	LOGICAL L_CNT
	REAL(KIND=LDP) T1L,INEXT_V
	IF(GAM(R,LS_A) .EQ. 0.0_LDP)THEN
!
!	  Exact zero: no frequency coupling exists, so no donor may be
!	  read at all -- 0*NaN is NaN in IEEE arithmetic.
!
	  SPV=SR_A(R,L)
	ELSE IF(GAM(R,LS_A) .GT. 0.0_LDP)THEN
	  SPV=SR_A(R,L)
	  IF(L .GT. 1)THEN
	    IF(L_CNT)THEN
	      IF(ALLOCATED(KN_DBG_NDON))THEN
	        IF(LS_A .EQ. KN_DBG_LS .AND.
	1           R .LE. SIZE(KN_DBG_NDON,1) .AND.
	1           L .LE. SIZE(KN_DBG_NDON,2))THEN
	          KN_DBG_NDON(R,L)=KN_DBG_NDON(R,L)+1
	        END IF
	      END IF
	    END IF
	    SPV=SR_A(R,L)+Q_A(R,L)*FLD_A(R,L-1)
	  END IF
	ELSE
	  NNF2=1
	  IF(FG_FREQ_MATCH .AND. L .LT. NCF_A .AND.
	1     KN_DLN_N(L) .GT. 0.0_LDP)THEN
	    T1L=DRF_A(R)/KN_DLN_N(L)
	    IF(T1L .GE. DBLE(NCF_A-L))THEN
	      NNF2=NCF_A-L
	    ELSE
	      NNF2=MAX(1,CEILING(T1L))
	    END IF
	  END IF
	  IF(L+NNF2 .LE. NCF_A)THEN
	    IF(IKC1_A(R) .EQ. 1 .AND. IKC2_A(R) .EQ. 1)THEN
	      INEXT_V=(1.0_LDP-WINX_A(R))*FLD_A(JPR1_A(R),L+NNF2)+
	1             WINX_A(R)*FLD_A(JPR2_A(R),L+NNF2)
	    ELSE IF(IKC1_A(R) .EQ. 1)THEN
	      INEXT_V=FLD_A(JPR1_A(R),L+NNF2)
	    ELSE IF(IKC2_A(R) .EQ. 1)THEN
	      INEXT_V=FLD_A(JPR2_A(R),L+NNF2)
	    ELSE
	      INEXT_V=0.0_LDP
	    END IF
	    SPV=SR_A(R,L)+ABS(Q_A(R,L))*INEXT_V
	  ELSE
	    SPV=SR_A(R,L)
	  END IF
	END IF
	RETURN
	END SUBROUTINE KN_ORD_SPV_IMPL
!
!
! ----------------------------------------------------------------
! KN_P2_TRACK / KN_P2_CLEAR / KN_P2_MID -- the shared per-cell
! period-2 state machine behind KN_ORD_P2DAMP (VADAT
! [KN_ORD_P2DAMP], default F), used by all three commit sites in
! SWEEP_FLD_ORD (inward march, inner boundary row, outward march).
! edited 21-Nov-2026 (phase 2.29A): before this the tracker ran
! only on significant cells while the damped commit ran on every
! cell, so a cell leaving significance kept firing the midpoint on
! a stale classification. The caller now runs KN_P2_TRACK under
! the significance test and KN_P2_CLEAR on its ELSE branch, so an
! insignificant cell always reaches the commit with a cleared
! state and the ordinary relaxed update.
!
! State (one int*1 triple per cell, allocated per solve so each
! OMP thread owns its own copy -- no cross-thread sharing):
!
!   SGN  = sign of the last committed update delta (0 = no history)
!   FLIP = consecutive sign-reversal count; resets on any
!          non-reversal (same sign or zero delta)
!   DMP  = damped state: 0 off, 1..NREL counting flip-free passes
!          until release; a fresh reversal re-arms it to 1
!
! Transitions: SGN==0 is fresh history -- the first signed update
! records its sign without counting a flip. A reversal while
! damped re-arms DMP=1 instead of releasing, so a persistent
! alternation never escapes the bracket. The int*1 range (127) is
! safe: FLIP is capped at 100 and DMP resets by NREL+1<=101.
!
	SUBROUTINE KN_P2_TRACK(SGN_ST,FLIP_ST,DMP_ST,VOLD,VNEW,
	1   NFLIP,NREL)
	INTEGER*1 SGN_ST,FLIP_ST,DMP_ST,SGN_P
	INTEGER NFLIP,NREL
	REAL(KIND=LDP) VOLD,VNEW
	SGN_P=0_1
	IF(VNEW .GT. VOLD)SGN_P=1_1
	IF(VNEW .LT. VOLD)SGN_P=-1_1
	IF(SGN_ST .NE. 0_1 .AND. SGN_P .NE. 0_1 .AND.
	1   SGN_P .NE. SGN_ST)THEN
	  IF(FLIP_ST .LT. 100_1)FLIP_ST=FLIP_ST+1_1
	  IF(INT(FLIP_ST) .GE. NFLIP)DMP_ST=1_1
	ELSE
	  FLIP_ST=0_1
	  IF(DMP_ST .GT. 0_1)THEN
	    DMP_ST=DMP_ST+1_1
	    IF(INT(DMP_ST) .GT. NREL)DMP_ST=0_1
	  END IF
	END IF
	SGN_ST=SGN_P
	RETURN
	END
!
	SUBROUTINE KN_P2_CLEAR(SGN_ST,FLIP_ST,DMP_ST)
	INTEGER*1 SGN_ST,FLIP_ST,DMP_ST
	SGN_ST=0_1; FLIP_ST=0_1; DMP_ST=0_1
	RETURN
	END
!
! Damped-commit midpoint. For a pure multiplicative lambda=-1 mode
! the geometric mean of the flip bracket is the exact fixed point
! (F(x)/x* = x*/x); a general orbit only guarantees a bounded step
! inside the bracket, so this is a collapse heuristic, not a
! fixed-point theorem. Written as SQRT(A)*SQRT(B) rather than
! SQRT(A*B): the product form underflows below ~1E-154^2 while the
! stored field legitimately runs to ~1E-283 on floor cells (the
! ray-84 orbit of the phase-228 audit) where SQRT(A*B) would
! collapse the midpoint to zero instead of the bracket mean.
! Overflow is not reachable: NONMONO_INEXT_CAP bounds A,B <= 1E20.
!
	REAL(KIND=LDP) FUNCTION KN_P2_MID(VOLD,VNEW)
	REAL(KIND=LDP) VOLD,VNEW
	IF(VOLD .GT. 0.0_LDP .AND. VNEW .GT. 0.0_LDP)THEN
	  KN_P2_MID=SQRT(VOLD)*SQRT(VNEW)
	ELSE
	  KN_P2_MID=0.5_LDP*(VOLD+VNEW)
	END IF
	RETURN
	END
!
! KN_COMP_MASK_V1 (edited 02-Dec-2026): single source for the
! compressing-depth membership map shared by the NEW_R_GRID
! detector and the COMP_DEPTH_IDX rebuild in
! FG_J_CMF_NONMONO_V1 [DO_NONMONO_KNOP and DO_SOB_FG_KNOP routes;
! the default path never reaches this solver]. MASK(I) is the
! padded membership the detector wants at depth I: the OR over
! J in {I-1,I,I+1} of the raw candidacy REQ(J). REQ applies the
! one-sided hysteresis deadband (COMP_SIG_HYST/COMP_V_HYST)
! against CORE membership: a depth already in the set stays
! required until SIGMA_TRUE rises above -1+COMP_SIG_HYST AND V
! rises above COMP_V_HYST; a depth outside enters on the plain
! SIGMA_TRUE < -1 / V < 0 test. CORE is INTENT(INOUT): on entry
! it carries the previous unpadded candidacy (KN_COMP_CORE); on
! exit it is overwritten with the new REQ, so the hysteresis
! state survives the rebuild that replaces COMP_DEPTH_IDX. CORE
! absent (first build) reduces REQ to the strict test,
! reproducing the original pad(strict) map exactly. CORE must be
! the UNPADDED candidacy -- passing the padded COMP_DEPTH_IDX
! membership instead promotes each fringe cell to a core member
! on every rebuild and the mask creeps outward one cell per
! sweep. Running detector and rebuild on this one routine
! removes the boundary-cell disagreement that rebuilt the ray
! grid ~20x per iteration and pinned GS_SW_MAXCHG at 1.0
! (checklists/knop_solver_fix.md).
!
	SUBROUTINE KN_COMP_MASK_V1(ND,SIGMA_TRUE_IN,V,MASK,CORE)
	INTEGER, INTENT(IN) :: ND
	REAL(KIND=LDP), INTENT(IN) :: SIGMA_TRUE_IN(ND),V(ND)
	LOGICAL, INTENT(OUT) :: MASK(ND)
	LOGICAL, INTENT(INOUT), OPTIONAL :: CORE(ND)
	LOGICAL :: REQ(ND)
	LOGICAL :: L_IN_SET
	INTEGER :: I,J
	DO J=1,ND
	  L_IN_SET=.FALSE.
	  IF(PRESENT(CORE))THEN
	    IF(CORE(J))L_IN_SET=.TRUE.
	  END IF
	  IF(L_IN_SET)THEN
	    REQ(J)=SIGMA_TRUE_IN(J) .LT. -1.0_LDP+COMP_SIG_HYST .OR.
	1      V(J) .LT. COMP_V_HYST
	  ELSE
	    REQ(J)=SIGMA_TRUE_IN(J) .LT. -1.0_LDP .OR. V(J) .LT. 0.0_LDP
	  END IF
	END DO
	IF(PRESENT(CORE))CORE=REQ
	DO I=1,ND
	  MASK(I)=REQ(I)
	  IF(I .GT. 1)MASK(I)=MASK(I) .OR. REQ(I-1)
	  IF(I .LT. ND)MASK(I)=MASK(I) .OR. REQ(I+1)
	END DO
	RETURN
	END
!
	END MODULE FG_J_CMF_NONMONO_MOD_V1
!
! 
!
! Routine to compute the Eddington F, G and RSQN_ON_RSQJ Eddington factors
! for a single frequency. The transfer is done in the comoving-frame with
! first order frequency differencing. A DIFFERENCE or INTEGRAL equation
! approach can be used.
!
!The DIFFERENCE equation approach is at least 30% faster. However,
! the INTEGRAL equation approach is more stable. Because monotonic cubic
! interpolation is used for the Source function in the INTEGRAL equation
! approach, the intensities are guaranteed positive (or zero).
!
! The F, G, and RSQN_ON_RSQJ Eddington factors must be supplied.
!
! NB:
!	F = K / J
!	G= N / H
!	RSQN_ON_RSQJ(I) = RSQ_N(I)/(RSQ_J(I)+ RQS_J(I+1))
!
! where
!	RSQ_N=0.25*N(I)*(R(I)+R(I+1))**2
!
! NB: Only one of G and RSQN_ON_RSQJ is defined at a given depth. This
!     avoids having to test what mode I am using for the Eddington factors.
!
!     IF N_TYPE='G_ONLY' G is defined at all depths, and
!       RSQN_ON_RSQJ=0 at all depths.
!     IF N_TYPE='N_ON_J' RSQN_ON_RSQJ is defined at all
!       depths, and G=0 at all depths.
!     IF N_TYPE='MIXED' one of G or RSQN_ON_RSQJ is
!       non-zero, and is the value to be used in MOM_J_CMF
!
! Routine also returns I+, so that observers flux can be computed. Note because
! the outer boundary can be thick, I+ is actually I+ - I- and hence is a flux
! like variable (This I+ = 2v at outer boundary).
!
! The radiation field at the previous (bluer) frequency is stored locally.
! Coupling to this frequency is controlled by the variable INIT. If INIT is
! true, the atmosphere is treated with the assumption that V=0.
!
! INIT must be TRUE on the very first call.
!
!
	SUBROUTINE FG_J_CMF_NONMONO_V1(ETA,CHI,ESEC,V,SIGMA,R,P,
	1                  JNU,FEDD,JQW,HQW,KQW,NQW,HMIDQW,NMIDQW,
	1                  RETURNED_IN_HBC,RETURNED_OUT_HBC,IPLUS_P,
	1                  FREQ,dLOG_NU,INNER_BND_METH,DBB,IC,
	1                  VDOP_VEC,VDOP_FRAC,REXT_FAC,
	1                  METHOD,SOLUTION_OPTIONS,
	1                  THK,INIT,NEW_FREQ,NC,NP,ND,SIGMA_TRUE_IN,NCF_IN)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	USE MOD_RAY_MOM_STORE
	USE CONTROL_VARIABLE_MOD, ONLY: JFNK_IN_EVAL,CONV_DIAG_LVL
	USE ITER_LOG_FMT_MOD, ONLY: ILF_KVB,ILF_VI,ILF_VR,ILF_VL,ILF_VS
	IMPLICIT NONE
!
! Altered 05-Oct-2026: V and SIGMA_TRUE fingerprints added to the NEW_R_GRID test so a
!                         velocity update at fixed R cannot leave the ray geometry on a
!                         stale field (edited).
! Altered 29-Sep-2026: One-sided hysteresis on the compressing-depth set used by the
!                         NEW_R_GRID test; in-loop bound checks on the J_PNT/H_PNT
!                         ray-bracket searches (edited).
! Altered 19-Aug-2015: Added check that SIGMA> -1.0D0; Some code improvements (cur_hmi, 28-Jun-2015).
! Altered 30-Dec-2013: Fixed expressions for HPLUS_OB and HPLUS_IB: Change OMP schedule to dynamic.
! Altered 08-Jan-2012: Changed to V12. Added REXT_FAC to call.
! Altered 07-Jul-2011: Changed extrapolation region I to max-value of 10 (rathee than ND/6).
!                         This was done for shell model. Mayu need further changes.
! Altered 21-Apr-2011: Bug fix for HNU_AT_OB when using DIFF option (not generally sed anyway).
! Altered 14-Jan-2010: Added JPLUS_IB, JMIN_IB etc to improve computation of
!                        boundary conditions.
! Altered 14-May-2009: Altered value of IDMAX (for ETA and CHI interpolaton).
!                        IDMAX & IDMIN now stored in FG_J_CMF_MOD_V11.
! Altered 19-Jan-2009: Changed IP_DATA to IP_FG_DATA which must exist for I(p)
!                        to be output.
! Created 17-Dec-2008: Based on FG_J_CMF_V10
!
	INTEGER NC,NP,ND
	INTEGER NCF_IN			!Total number of frequencies (for Knop storage)
	REAL(KIND=LDP) ETA(ND),CHI(ND),ESEC(ND)
	REAL(KIND=LDP) V(ND),SIGMA(ND),R(ND),P(NP)
	REAL(KIND=LDP) SIGMA_TRUE_IN(ND)	!Unclamped SIGMA for non-monotonic physics
!
! NB: J,H,K,N refer to the first 4 moments of the radiation field.
!     QW denotes quadrature weight.
!
	REAL(KIND=LDP) JQW(ND,NP)
	REAL(KIND=LDP) HQW(ND,NP)
	REAL(KIND=LDP) KQW(ND,NP)
	REAL(KIND=LDP) NQW(ND,NP)
!
	REAL(KIND=LDP) HMIDQW(ND,NP)
	REAL(KIND=LDP) NMIDQW(ND,NP)
!
	REAL(KIND=LDP) JNU(ND)
	REAL(KIND=LDP) FEDD(ND)
	REAL(KIND=LDP) IPLUS_P(NP)
!
! VDOP_VEC(I) is the minimum DOPPLER width for all species at depth I. It will include
! both a turbulent, and and thermal contribution for the ionization species with the
! highest mass. VDOP_FRAC is used to set the minimum velocity step size along a ray.
!
	REAL(KIND=LDP) VDOP_VEC(ND)
	REAL(KIND=LDP) VDOP_FRAC
	REAL(KIND=LDP) REXT_FAC		!Factor to scale RMAX by if thick atmosphere.
	REAL(KIND=LDP) RETURNED_IN_HBC
	REAL(KIND=LDP) RETURNED_OUT_HBC
!
	REAL(KIND=LDP) DBB
	REAL(KIND=LDP) IC
	REAL(KIND=LDP) FREQ
	REAL(KIND=LDP) dLOG_NU
!
	CHARACTER*(*) SOLUTION_OPTIONS
	CHARACTER*6 METHOD
	CHARACTER*6 N_TYPE
	CHARACTER(LEN=*) INNER_BND_METH
!
! Use "Thick" boundary condition. at outer boundary. Only noted when INIT
! is true. All subsequent frequencies will use the same boundary condition
! independent of the passed value (Until INIT is set to TRUE again).
!
	LOGICAL THK
!
! First frequency -- no frequency coupling.

	LOGICAL INIT
!
! Upon leaving this routine the radiation field along each ray is stored. This
! will provide the blue wing information necessary for the next frequency.
! This routine may, however, be used in an iterative loop. In this case the
! "blue wing" information should remain unaltered between calls.
! NEW_FREQ indicates that a new_frequency is being passed, and hence the "blue
! wing" information should be updated.
!
	LOGICAL NEW_FREQ	
!
	INTEGER, PARAMETER :: ND_ADD_MAX=24
	INTEGER, PARAMETER :: NC_PNT_SRCE=2
!
	INTEGER, SAVE :: FREQ_CNT
	INTEGER ACCESS_F
        INTEGER LU_IP
	INTEGER IOS,REC_SIZE,UNIT_SIZE,WORD_SIZE,N_PER_REC
	INTEGER N_MAP_BAD
!
! The following arrays do not need to be stored, and hence can be created
! each time.
!
	REAL(KIND=LDP) CV_BOUND(NP)		!Outer boundary V
	REAL(KIND=LDP) I_M_IN_BND(NP)		!Inner boundary
	REAL(KIND=LDP) IBOUND(NP)		!Incident intensity on outer boundary.
!
	INTEGER N_ERR_MAX,FG_ERR_CNT
	PARAMETER (N_ERR_MAX=1000)
	REAL(KIND=LDP) FG_ERR_ON_FREQ
	INTEGER FG_ERR_TYPE
	COMMON /FG_J_CMF_ERR/FG_ERR_ON_FREQ(N_ERR_MAX),
	1                    FG_ERR_TYPE(N_ERR_MAX),FG_ERR_CNT
	LOGICAL NEG_AV_VALUE
!
! Compression-set rebuild state (edited 02-Dec-2026):
!   KN_MASK_VALID     .TRUE. when KN_COMP_MASK holds the
!                      hysteresis-aware desired membership snapshotted
!                      before the teardown deallocates COMP_DEPTH_IDX.
!   KN_STRUCTURAL_REBUILD .TRUE. when NEW_R_GRID was raised by the
!                      R/VDOP/V/SIGMA_TRUE drift checks rather than the
!                      compression-set check; the lagged GS store is
!                      then cold-started as before (the depth-indexed
!                      intensities belong to a different velocity
!                      field).
!   KN_REMAP_OK       .TRUE. when the pre-teardown snapshots needed
!                      for the store remap were all captured.
!   KN_COMP_MASK(ND)  desired padded membership from
!                      KN_COMP_MASK_V1.
!
	LOGICAL KN_MASK_VALID
	LOGICAL KN_STRUCTURAL_REBUILD
	LOGICAL KN_REMAP_OK
	LOGICAL KN_COMP_MASK(ND)
	REAL(KIND=LDP), ALLOCATABLE :: KN_IP_OLD(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE :: KN_IM_OLD(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE :: KN_SP_OLD(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: KN_SM_OLD(:,:)
	INTEGER, ALLOCATABLE :: KN_CIDX_OLD(:)
!
	INTEGER LUER,ERROR_LU
	EXTERNAL ERROR_LU
	LOGICAL KN_COUPLING_OK
	EXTERNAL KN_COUPLING_OK
	INTEGER KN_DUMP_NS
!
! Local variables.
!
	REAL(KIND=LDP), PARAMETER :: ONE=1
	INTEGER, PARAMETER :: NINS=4
!
	LOGICAL, PARAMETER :: LFALSE=.FALSE.
	LOGICAL, PARAMETER :: LTRUE=.TRUE.
!
	INTEGER NI_SMALL
	INTEGER I,J,K,K2,KC,LS
	INTEGER KC1,KC2
	INTEGER LK
	REAL(KIND=LDP) W_INEXT,INEXT_V
	REAL(KIND=LDP) DLN_C,DLN_N_SAV
	REAL(KIND=LDP) DENOM_IN,DENOM_SCL
	INTEGER NI
	INTEGER NIR_ALO
	INTEGER N_OUT_LAMSTAR
	INTEGER NP_TMP
	INTEGER NRES
	INTEGER NSIG_NEG,NSIG_NEG1
!
	REAL(KIND=LDP) DBC
	REAL(KIND=LDP) I_CORE
	REAL(KIND=LDP) T1,T2,T3,T4
	REAL(KIND=LDP) VMAX_IP(NP),VMAX_IM(NP)
	REAL(KIND=LDP) T1_DTAU
	REAL(KIND=LDP) TA2,TB2
	REAL(KIND=LDP) DELTA_Z
	REAL(KIND=LDP) ALPHA
	REAL(KIND=LDP) ESEC_POW
	REAL(KIND=LDP) BETA
	REAL(KIND=LDP) VINF
	REAL(KIND=LDP) RMAX,DEL_R_FAC
	REAL(KIND=LDP) MU,dZ,PSQ
	REAL(KIND=LDP) DEL_R
	REAL(KIND=LDP) LAM_MIN,LAM_MAX
!
! Diagonal-ALO temporaries (see module comments near ALO_DJDETA).
!
	REAL(KIND=LDP) ALO_DIM,ALO_DIP,ALO_DAV
	REAL(KIND=LDP) ALO_M,ALO_P
	REAL(KIND=LDP) LAMSTAR_MIN,LAMSTAR_MAX
!
! Change the following statement to TRUE if running on a VECTOR machine.
!
	LOGICAL, PARAMETER :: VECTOR_MACHINE=.FALSE.
	LOGICAL, PARAMETER :: DEFINE_AT_MID_POINTS=.FALSE.          !TRUE.
!
!
!
! Allocate data for moments which will be used to construct the Eddington
! factors.
!
	LUER=ERROR_LU()
!
! V4 audit fix (2026-09-07): Reset per-call diagnostic counters so the
! user can identify which iteration produced negative/NaN intensities.
! N_NEG_SIGMA is cumulative (printed once), so it is not reset here.
!
! On the first frequency of a sweep, report what the previous sweep
! accumulated and then start fresh. Reporting here (rather than per
! frequency) keeps OUTGEN small while still surfacing the counts.
! edited by Sean Brennan
!
	IF(INIT)THEN
	  IF(N_NEG_INT_SWEEP .GT. 0 .OR. N_NAN_JNU_SWEEP .GT. 0)THEN
	    WRITE(LUER,'(A)')'FG_J_CMF_NONMONO_V1: previous sweep clamps'
	    IF(N_NEG_INT_SWEEP .GT. 0)THEN
	      WRITE(LUER,'(A,I10,A,I6)')
	1         '    negative intensities=',N_NEG_INT_SWEEP,
	1         '  over N_freq=',N_SWEEP_CNT
	      WRITE(LUER,'(A)')'    (non-zero: source and generalized'//
	1         ' opacity disagree in compression zones)'
	    END IF
	    IF(N_NAN_JNU_SWEEP .GT. 0)
	1     WRITE(LUER,'(A,I10)')
	1         '    NaN/negative JNU points=',N_NAN_JNU_SWEEP
	  END IF
	  N_NEG_INT_SWEEP=0
	  N_NAN_JNU_SWEEP=0
	  N_SWEEP_CNT=0
	END IF
	N_NEG_INT=0
	N_NAN_JNU=0
	IF(INIT)THEN
	  FG_MAX_HBC=0.0_LDP
	  FG_MIN_JBND=1.0E+30_LDP
	  FG_N_BADHBC=0
	  FG_N_NEG_BND_I=0
	  FG_N_BND_IDENT=0
	  FG_MAX_BND_RES=0.0_LDP
	END IF
!
! Allocation/dimension guard for SIGMA_TRUE_IN. The caller
! (COMP_J_BLANK) passes SIGMA_TRUE. If the array is unallocated or
! smaller than ND, the unclamped sigma profile used by the
! non-monotonic chi_hat formalism would be invalid, causing
! out-of-bounds reads or garbage in compression-zone detection.
! edited by Sean Brennan (04-Sep-2026)
!
	IF(SIZE(SIGMA_TRUE_IN) .LT. ND)THEN
	  WRITE(LUER,*)
	1    'Error in FG_J_CMF_NONMONO_V1: SIGMA_TRUE_IN has size',
	1    SIZE(SIGMA_TRUE_IN),' but ND=',ND
	  WRITE(LUER,*)
	1    'The unclamped velocity-gradient profile is required for the',
	1    ' non-monotonic formal solver.'
	  WRITE(LUER,*)
	1    'Check that SIGMA_TRUE (or SIGMA_TRUE_EXT) is allocated and',
	1    ' refreshed by RECOMPUTE_SIGMA_TRUE / EXTEND_SIGMA_TRUE.'
	  STOP
	END IF
! Print once per process only: on a homologous model sigma=0 is the
! correct answer, and repeating the warning every frequency floods
! OUTGEN. The single print still flags a genuinely unpopulated
! SIGMA_TRUE on a non-monotonic model.
!
	IF(MAXVAL(ABS(SIGMA_TRUE_IN(1:ND))) .LT. 1.0E-10_LDP .AND.
	1   .NOT. SIGMA_ZERO_WARNED)THEN
	  SIGMA_ZERO_WARNED=.TRUE.
	  WRITE(LUER,*)
	1    'Warning: SIGMA_TRUE_IN is all zeros in FG_J_CMF_NONMONO_V1.'
	  WRITE(LUER,*)
	1    'The velocity-gradient profile was not populated. Re-derive',
	1    ' from R and V via RECOMPUTE_SIGMA_TRUE before formal transfer.',
	1    ' (printed once; expected for a homologous/monotonic model)'
	END IF
!
! V4 diagnostic (2026-09-09): allocate depth histogram for JNU clamping
	IF(ALLOCATED(JNU_CLAMP_DEPTH))THEN
	  IF(SIZE(JNU_CLAMP_DEPTH) .NE. ND)DEALLOCATE(JNU_CLAMP_DEPTH)
	END IF
	IF(.NOT. ALLOCATED(JNU_CLAMP_DEPTH))THEN
	  ALLOCATE(JNU_CLAMP_DEPTH(ND),STAT=IOS)
	  IF(IOS .EQ. 0)JNU_CLAMP_DEPTH=0
	END IF
!
! The MOD_RAY_MOM_STORE block was allocated once at the first call's
! ND and never resized, while ND_STORE recorded that size for
! GET_MOMS_NON_REL. A later call with a different ND (grid revision)
! wrote/zeroed out of bounds and left stale radii in R_STORE. Apply
! the same realloc-on-change pattern as the ALO block below.
!
	IF(ALLOCATED(JNU_STORE))THEN
	  IF(SIZE(JNU_STORE) .NE. ND)THEN
	    DEALLOCATE(JNU_STORE,HNU_STORE,KNU_STORE,NNU_STORE,
	1      R_STORE,GAM_REL_STORE,RMID_STORE,EXT_RMID_STORE,
	2      STAT=IOS)
	    IF(IOS .NE. 0)THEN
	      WRITE(LUER,*)'Error deallocating JNU_STORE block in'//
	1        ' FG_J_CMF_NONMONO_V1: Status=',IOS
	      STOP
	    END IF
	  END IF
	END IF
	IF(.NOT. ALLOCATED(JNU_STORE))THEN
	  ND_STORE=ND
	  ALLOCATE (JNU_STORE(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE (HNU_STORE(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE (KNU_STORE(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE (NNU_STORE(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE (R_STORE(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE (GAM_REL_STORE(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE (RMID_STORE(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE (EXT_RMID_STORE(ND+1),STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error allocating JNU_STORE block in FG_J_CMF_NONMONO_V1: Status=',IOS
	    STOP	
          END IF
	END IF
!
! Diagonal-ALO storage (Olson-Auer-Buchler operator from the formal
! solution). Allocated at the current call's ND (ND or ND_EXT for the
! extended-grid call). Zeroed on EVERY call (each frequency) so a stale
! operator can never leak between frequencies or iterations. ALO_VALID
! is set .TRUE. only when the INTEGRAL ray sweep has completed.
! edited by Sean Brennan
!
	IF(.NOT. ALLOCATED(ALO_DJDETA))THEN
	  ALLOCATE(ALO_DJDETA(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDCHI(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(LAMSTAR_DIAG(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDETA_M(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDCHI_M(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDETA_P(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDCHI_P(ND),STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error allocating ALO arrays in FG_J_CMF_NONMONO_V1: Status=',IOS
	    STOP
	  END IF
	  ALO_ND=ND
	ELSE IF(ALO_ND .NE. ND)THEN
	  DEALLOCATE(ALO_DJDETA,ALO_DJDCHI,LAMSTAR_DIAG,
	1           ALO_DJDETA_M,ALO_DJDCHI_M,
	2           ALO_DJDETA_P,ALO_DJDCHI_P,STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error deallocating ALO arrays in'//
	1      ' FG_J_CMF_NONMONO_V1: Status=',IOS
	    STOP
	  END IF
	  ALLOCATE(ALO_DJDETA(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDCHI(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(LAMSTAR_DIAG(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDETA_M(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDCHI_M(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDETA_P(ND),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE(ALO_DJDCHI_P(ND),STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error re-allocating ALO arrays in FG_J_CMF_NONMONO_V1: Status=',IOS
	    STOP
	  END IF
	  ALO_ND=ND
	END IF
	ALO_DJDETA(1:ND)=0.0_LDP
	ALO_DJDCHI(1:ND)=0.0_LDP
	LAMSTAR_DIAG(1:ND)=0.0_LDP
	ALO_DJDETA_M(1:ND)=0.0_LDP
	ALO_DJDCHI_M(1:ND)=0.0_LDP
	ALO_DJDETA_P(1:ND)=0.0_LDP
	ALO_DJDCHI_P(1:ND)=0.0_LDP
	ALO_VALID=.FALSE.
	ALO_TRI_VALID=.FALSE.
	IF(ALLOCATED(ALO_CHIHAT_RAY))THEN
	  ALO_CHIHAT_RAY=0.0_LDP
	  ALO_SPR_M_RAY=0.0_LDP
	  ALO_SPR_P_RAY=0.0_LDP
	END IF
!
! V4 audit fix (2026-09-07): reset FREEZE_I_NEXT on INIT so a leftover
! .TRUE. cannot suppress I_NEXT writes in the next formal solve.
! edited 05-Oct-2026: must NOT clear during a JFNK eval sweep.
! The driver arms FREEZE_I_NEXT once per activation (jfnk_solve_corr_v1.f)
! precisely so the perturbed-pop evals cannot advance the lagged store;
! clearing here on every INIT made the freeze a no-op -- each eval wrote
! I_NEXT at perturbed pops, so F(x) depended on eval order and the FD JVP
! inherited a drift term (~1E18 vs BA ~1E13). JFNK_IN_EVAL is set for the
! whole eval callback (cmfgen_sub.f JFNK_RAD_SWEEP_V1); outside evals the
! original stale-freeze cleanup still applies.
!
	IF(INIT)THEN
	  IF(.NOT. JFNK_IN_EVAL)FREEZE_I_NEXT=.FALSE.
! Phase 2.18: clear the all-ray verdict whenever a new formal solve
! starts. Without this a TRUE left by a verified refresh survived
! every early-return path in FG_KNOP_REFRESH_V1 (freeze, guard, I/O
! error) and could even leak across two models run in one process,
! letting a never-verified field look certified until the next
! census completed. Fail closed: the flag now means "the last
! completed refresh attempt certified all production rays".
	  FG_RF_ALL_CONV=.FALSE.
	  R_STORE(1:ND)=R(1:ND)
	  GAM_REL_STORE(1:ND)=1.0_LDP/SQRT(1.0_LDP-(V(1:ND)/2.99792458E+10_LDP)**2)
	  DO I=1,ND-1
	    RMID_STORE(I)=0.5_LDP*(R(I)+R(I+1))
	    EXT_RMID_STORE(I+1)=0.5_LDP*(R(I)+R(I+1))
	  END DO
	  EXT_RMID_STORE(1)=R(1); EXT_RMID_STORE(ND+1)=R(ND)
	END IF
!
! Check to see whether we have a new R grid, or the solution options have
! changd. This can only happen when INIT is TRUE.
!
	NEW_R_GRID=.FALSE.
!
! edited 02-Dec-2026: KN_GRID_CHECKED clears when a non-INIT
! NEW_FREQ call arrives, i.e. the sweep has moved past frequency 1
! and the next INIT belongs to a new sweep. KN_MASK_VALID,
! KN_STRUCTURAL_REBUILD and KN_REMAP_OK are per-call state for the
! compression-set snapshot/remap below.
!
	IF(.NOT. INIT .AND. NEW_FREQ)KN_GRID_CHECKED=.FALSE.
	KN_MASK_VALID=.FALSE.
	KN_STRUCTURAL_REBUILD=.FALSE.
	KN_REMAP_OK=.FALSE.
!
! edited 02-Dec-2026: KN_COMP_CORE is the persistent unpadded
! candidacy state KN_COMP_MASK_V1 reads and rewrites. Allocate it
! once at the current ND; a size change means a different grid, so
! the hysteresis memory resets with it. An all-.FALSE. core makes
! every KN_COMP_MASK_V1 call reduce to the strict test, matching
! the no-OLD_MAP first-build behaviour.
!
	IF(ALLOCATED(KN_COMP_CORE))THEN
	  IF(SIZE(KN_COMP_CORE) .NE. ND)THEN
	    DEALLOCATE(KN_COMP_CORE)
	    ALLOCATE(KN_COMP_CORE(ND),STAT=IOS)
	    IF(IOS .EQ. 0)KN_COMP_CORE=.FALSE.
	  END IF
	ELSE
	  ALLOCATE(KN_COMP_CORE(ND),STAT=IOS)
	  IF(IOS .EQ. 0)KN_COMP_CORE=.FALSE.
	END IF
	IF(.NOT. ALLOCATED(KN_COMP_CORE))THEN
	  WRITE(LUER,*)'Error allocating KN_COMP_CORE: Status=',IOS
	  STOP
	END IF
	IF(INIT .AND. .NOT. FIRST_TIME)THEN
	  DO I=1,ND
!
! Relative-tolerance grid test: an exact .NE. compare fires on
! harmless roundoff (e.g. an R grid reloaded through an ASCII
! restart), which rebuilds the whole ray geometry and re-maps the
! lagged radiation state for nothing. 1E-8 relative is far tighter
! than any physical grid change but immune to representation noise.
!
	    IF(ABS(R(I)-R_EXT(ND_ADD+I)) .GT. 1.0E-8_LDP*
	1      MAX(ABS(R(I)),ABS(R_EXT(ND_ADD+I)),1.0_LDP))THEN
	      NEW_R_GRID=.TRUE.
	      KN_STRUCTURAL_REBUILD=.TRUE.
	      J=ERROR_LU()
	      WRITE(J,*)'Warning: Updating RGRID in FG_J_CMF_NONMONO_V1'
	      EXIT
	    END IF
	  END DO
	  IF(ABS(VDOP_FRAC-VDOP_FRAC_SAV) .GT.
	1       1.0E-12_LDP*MAX(1.0_LDP,ABS(VDOP_FRAC))
	1       .OR.  OLD_SOLUTION_OPTIONS .NE. SOLUTION_OPTIONS)THEN
	    NEW_R_GRID=.TRUE.
	    KN_STRUCTURAL_REBUILD=.TRUE.
	  END IF
!
! V / SIGMA_TRUE fingerprints (05-Oct-2026). The build block copies
! V and SIGMA_TRUE_IN into the main-grid segment of V_EXT/SIGMA_EXT,
! so those arrays are already the stored record -- no extra save
! arrays are needed. A V update at fixed R (the DO_V_PARAMS wind
! revision is the known path) leaves V_COEF/SIGMA_COEF, GAM, chi_hat
! and the ray insertion spacing on the old field while neither the
! R test above nor the compression-set test below necessarily fires.
! MOM_J_CMF_NONMONO_V1 fingerprints V the same way (V_SM_SV).
! Per-cell relative test with a floor of 1.0 in the natural units
! (km/s and sigma): bit-level and ASCII-restart noise (~1E-7
! relative) does not fire, and a near-stagnation cell cannot trigger
! on roundoff.
!
	  IF(.NOT. NEW_R_GRID)THEN
	    DO I=1,ND
	      IF(ABS(V(I)-V_EXT(ND_ADD+I)) .GT. 1.0E-6_LDP*
	1        MAX(ABS(V(I)),ABS(V_EXT(ND_ADD+I)),1.0_LDP))THEN
	        NEW_R_GRID=.TRUE.
	        KN_STRUCTURAL_REBUILD=.TRUE.
	        J=ERROR_LU()
	        WRITE(J,'(A,I5,A,2ES16.8)')
	1          'Warning: V drift at depth',I,
	2          ' -- rebuilding ray grid (V vs stored):',
	3          V(I),V_EXT(ND_ADD+I)
	        EXIT
	      END IF
	      IF(ABS(SIGMA_TRUE_IN(I)-SIGMA_EXT(ND_ADD+I)) .GT.
	1        1.0E-6_LDP*MAX(ABS(SIGMA_TRUE_IN(I)),
	2        ABS(SIGMA_EXT(ND_ADD+I)),1.0_LDP))THEN
	        NEW_R_GRID=.TRUE.
	        KN_STRUCTURAL_REBUILD=.TRUE.
	        J=ERROR_LU()
	        WRITE(J,'(A,I5,A,2ES16.8)')
	1          'Warning: SIGMA_TRUE drift at depth',I,
	2          ' -- rebuilding ray grid (sigma vs stored):',
	3          SIGMA_TRUE_IN(I),SIGMA_EXT(ND_ADD+I)
	        EXIT
	      END IF
	    END DO
	  END IF
	  IF(.NOT. NEW_R_GRID .AND. .NOT. KNOP_DIAG_NO_REGRID .AND.
	1    .NOT. KN_GRID_CHECKED)THEN
!
! edited 02-Dec-2026: the detector now asks KN_COMP_MASK_V1 for the
! full desired padded membership map and compares it cell-by-cell
! against COMP_DEPTH_IDX, replacing the inline hysteresis loop. The
! hysteresis state is KN_COMP_CORE (the unpadded candidacy), NOT
! COMP_DEPTH_IDX: the padded map would promote each fringe cell to
! a core member and creep the set one cell per rebuild. The rebuild
! below constructs the new map from the same routine via the
! pre-teardown snapshot, so the two can no longer disagree on
! boundary cells inside the hysteresis band. KN_GRID_CHECKED limits
! the check to the first INIT of each sweep: V/R/SIGMA_TRUE cannot
! change inside a sweep, so a per-INIT re-check could only ever
! re-derive the same map (or, before this fix, re-fire the same
! false-positive rebuild on every ES-ALI re-entry of frequency 1).
!
	    KN_GRID_CHECKED=.TRUE.
	    IF(ALLOCATED(COMP_DEPTH_IDX))THEN
	      CALL KN_COMP_MASK_V1(ND,SIGMA_TRUE_IN,V,KN_COMP_MASK,
	1        KN_COMP_CORE)
	      DO I=1,ND
	        IF(KN_COMP_MASK(I) .NEQV. (COMP_DEPTH_IDX(I) .GT. 0))THEN
	          NEW_R_GRID=.TRUE.
	          J=ERROR_LU()
	          WRITE(J,'(A,I6,A,2ES16.8)')
	1            'FG_J_CMF_NONMONO_V1: compression set'//
	2            ' changed at depth',I,
	3            ' -- rebuilding ray grid (sigma,V)=',
	4            SIGMA_TRUE_IN(I),V(I)
	          EXIT
	        END IF
	      END DO
	    ELSE
	      CALL KN_COMP_MASK_V1(ND,SIGMA_TRUE_IN,V,KN_COMP_MASK,
	1        KN_COMP_CORE)
	      IF(ANY(KN_COMP_MASK))THEN
	        NEW_R_GRID=.TRUE.
	        J=ERROR_LU()
	        WRITE(J,'(A,I6)')'FG_J_CMF_NONMONO_V1: compression set'//
	1          ' appeared -- rebuilding ray grid; members=',
	2          COUNT(KN_COMP_MASK)
	      END IF
	    END IF
	  END IF
	END IF
!
! edited 02-Dec-2026: snapshot the hysteresis-aware compression mask
! and (for compression-set-only rebuilds) the lagged GS store BEFORE
! the teardown below deallocates COMP_DEPTH_IDX and
! I_P/I_M_DEPTH_NEXT. The rebuild constructs the new map from the
! same KN_COMP_MASK_V1 routine the detector just used; building it
! from the strict predicate instead is what made the two disagree
! on band-edge cells and churn the grid every call. KN_STRUCTURAL_
! REBUILD stays .FALSE. only when the compression-set check alone
! raised NEW_R_GRID, so the store remap never carries intensities
! computed on a different R/V/SIGMA field.
!
	IF(NEW_R_GRID .AND. ALLOCATED(R_EXT))THEN
	  KN_MASK_VALID=.TRUE.
	  CALL KN_COMP_MASK_V1(ND,SIGMA_TRUE_IN,V,KN_COMP_MASK,
	1    KN_COMP_CORE)
	  IF(.NOT. KN_STRUCTURAL_REBUILD .AND.
	1    ALLOCATED(I_P_DEPTH_NEXT) .AND.
	2    ALLOCATED(I_M_DEPTH_NEXT) .AND.
	3    ALLOCATED(SNP_P) .AND. ALLOCATED(SNP_M) .AND.
	4    ALLOCATED(COMP_DEPTH_IDX))THEN
	    ALLOCATE(KN_IP_OLD,SOURCE=I_P_DEPTH_NEXT,STAT=IOS)
	    IF(IOS .EQ. 0)ALLOCATE(KN_IM_OLD,SOURCE=I_M_DEPTH_NEXT,
	1      STAT=IOS)
	    IF(IOS .EQ. 0)ALLOCATE(KN_SP_OLD,SOURCE=SNP_P,STAT=IOS)
	    IF(IOS .EQ. 0)ALLOCATE(KN_SM_OLD,SOURCE=SNP_M,STAT=IOS)
	    IF(IOS .EQ. 0)THEN
	      ALLOCATE(KN_CIDX_OLD(ND),STAT=IOS)
	      IF(IOS .EQ. 0)KN_CIDX_OLD=COMP_DEPTH_IDX
	    END IF
	    KN_REMAP_OK=ALLOCATED(KN_IP_OLD) .AND. ALLOCATED(KN_IM_OLD)
	1      .AND. ALLOCATED(KN_SP_OLD) .AND. ALLOCATED(KN_SM_OLD)
	2      .AND. ALLOCATED(KN_CIDX_OLD)
	    IF(.NOT. KN_REMAP_OK)THEN
	      IF(ALLOCATED(KN_IP_OLD))DEALLOCATE(KN_IP_OLD)
	      IF(ALLOCATED(KN_IM_OLD))DEALLOCATE(KN_IM_OLD)
	      IF(ALLOCATED(KN_SP_OLD))DEALLOCATE(KN_SP_OLD)
	      IF(ALLOCATED(KN_SM_OLD))DEALLOCATE(KN_SM_OLD)
	      IF(ALLOCATED(KN_CIDX_OLD))DEALLOCATE(KN_CIDX_OLD)
	    END IF
	  END IF
	END IF
	
! Deallocate all allocated rays if we are using a diferent solution technique.
! This option will only be used when testing, since in CMFGEN we will always use
! the same atmospheric structure.
!
	IF( ALLOCATED(R_EXT) .AND. NEW_R_GRID)THEN
	  DEALLOCATE ( R_EXT )
	  DEALLOCATE ( LOG_R_EXT )
	  DEALLOCATE ( V_EXT )
	  DEALLOCATE ( Z_EXT )
	  DEALLOCATE ( SIGMA_EXT )
	  DEALLOCATE ( ETA_EXT )
	  DEALLOCATE ( CHI_EXT )
	  IF(ALLOCATED(LOG_ETA_EXT))DEALLOCATE ( LOG_ETA_EXT )
	  IF(ALLOCATED(LOG_CHI_EXT))DEALLOCATE ( LOG_CHI_EXT )
!
	  IF(ALLOCATED(Z))DEALLOCATE ( Z )
	  IF(ALLOCATED(RAY_PNT))DEALLOCATE ( RAY_PNT )
	  IF(ALLOCATED(R_RAY))DEALLOCATE ( R_RAY )
	  IF(ALLOCATED(NI_RAY))DEALLOCATE ( NI_RAY )
	  IF(ALLOCATED(J_PNT))DEALLOCATE ( J_PNT )
	  IF(ALLOCATED(H_PNT))DEALLOCATE ( H_PNT )
	  IF(ALLOCATED(V_COEF))DEALLOCATE ( V_COEF )
	  IF(ALLOCATED(SIGMA_COEF))DEALLOCATE ( SIGMA_COEF )
	  IF(ALLOCATED(ETA_COEF))DEALLOCATE ( ETA_COEF )
	  IF(ALLOCATED(CHI_COEF))DEALLOCATE ( CHI_COEF )
	  IF(ALLOCATED(V_RAY))DEALLOCATE ( V_RAY )
	  IF(ALLOCATED(SIGMA_RAY))DEALLOCATE ( SIGMA_RAY )
	  IF(ALLOCATED(ETA_RAY))DEALLOCATE ( ETA_RAY )
	  IF(ALLOCATED(CHI_RAY))DEALLOCATE ( CHI_RAY )
	  IF(ALLOCATED(dCHIdR_RAY))DEALLOCATE ( dCHIdR_RAY )
	  IF(ALLOCATED(SOURCE_RAY))DEALLOCATE ( SOURCE_RAY )
	  IF(ALLOCATED(GAM_MAG))DEALLOCATE ( GAM_MAG )
	  IF(ALLOCATED(dGAMdR))DEALLOCATE ( dGAMdR )
	  IF(ALLOCATED(dCHIdR))DEALLOCATE ( dCHIdR )
	  IF(ALLOCATED(Q))DEALLOCATE ( Q )
!
! NM_RAY/DLN_RAY (GS I_NEXT slot-match store) sit in the unconditional
! allocation block but were missing here, so any grid rebuild died on
! re-ALLOCATE with STAT=151 (already allocated). Their contents index
! the old ray grid, so they are invalid on rebuild regardless.
!
	  IF(ALLOCATED(NM_RAY))DEALLOCATE ( NM_RAY )
	  IF(ALLOCATED(DLN_RAY))DEALLOCATE ( DLN_RAY )
	  IF(ALLOCATED(MAX_LS))DEALLOCATE ( MAX_LS )
	  IF(ALLOCATED(AV))DEALLOCATE ( AV )
	  IF(ALLOCATED(CV))DEALLOCATE ( CV )
	  IF(ALLOCATED(DTAU))DEALLOCATE ( DTAU )
	  IF(ALLOCATED(GAM))DEALLOCATE ( GAM )
!
! These arrays are only used when using the DIFFERENCE apporach.
!
	  IF( ALLOCATED(AV_PREV) )THEN
	    DEALLOCATE ( AV_PREV )
	    DEALLOCATE ( AV_STORE )
	    DEALLOCATE ( PAR_AV )
	    DEALLOCATE ( CV_PREV )
	    DEALLOCATE ( CV_STORE )
	    DEALLOCATE ( GAMH )
!
	    DEALLOCATE ( TA )
	    DEALLOCATE ( TB )
	    DEALLOCATE ( TC )
	    DEALLOCATE ( GB )
	    DEALLOCATE ( H )
	    DEALLOCATE ( OLDCHI )
	    DEALLOCATE ( OLDCHI_STORE )
!
	    DEALLOCATE ( XM )
	    DEALLOCATE ( U )
	    DEALLOCATE ( VB )
	    DEALLOCATE ( VC )
	    DEALLOCATE ( QH )
	    DEALLOCATE ( DIV )
	  END IF
!
! These arrays are only used when using the INTEGERAL apporach.
!
	  IF( ALLOCATED(I_P) )THEN
	    DEALLOCATE ( I_P )
	    DEALLOCATE ( I_M )
!
	    DEALLOCATE ( I_P_PREV )
	    DEALLOCATE ( I_P_STORE )
	    DEALLOCATE ( I_M_PREV )
	    DEALLOCATE ( I_M_STORE )
!
	    DEALLOCATE ( A0 )
	    DEALLOCATE ( A1 )
	    DEALLOCATE ( A2 )
	    DEALLOCATE ( A3 )
	    DEALLOCATE ( A4 )
!
	    DEALLOCATE (EE)
	    DEALLOCATE (E0)
	    DEALLOCATE (E1)
	    DEALLOCATE (E2)
	    DEALLOCATE (E3)
!
	    DEALLOCATE (SOURCE_PRIME)
	    DEALLOCATE (S)
	    DEALLOCATE (dS)
	    IF(ALLOCATED(ALO_CHIHAT_RAY))DEALLOCATE ( ALO_CHIHAT_RAY )
	    IF(ALLOCATED(ALO_SPR_M_RAY))DEALLOCATE ( ALO_SPR_M_RAY )
	    IF(ALLOCATED(ALO_SPR_P_RAY))DEALLOCATE ( ALO_SPR_P_RAY )
!
! Bug fix, not flag-gated: FG_NOSLOT_RAY is allocated in the INTEGRAL
! block below but was missing from this rebuild teardown, so the
! re-ALLOCATE after a compression-set change STOPped with
! "Error allocating INTEGRAL block ... Status=151" (array already
! allocated).  Seen on the SN_A_*_amr OBS runs (09-Nov-2026).
!
	    IF(ALLOCATED(FG_NOSLOT_RAY))DEALLOCATE ( FG_NOSLOT_RAY )
!
! edited by Sean Brennan
	    IF(ALLOCATED(I_P_DEPTH_NEXT))DEALLOCATE ( I_P_DEPTH_NEXT )
	    IF(ALLOCATED(I_M_DEPTH_NEXT))DEALLOCATE ( I_M_DEPTH_NEXT )
	    IF(ALLOCATED(SNP_P))DEALLOCATE ( SNP_P )
	    IF(ALLOCATED(SNP_M))DEALLOCATE ( SNP_M )
	    IF(ALLOCATED(FG_RAY_SEEDED))DEALLOCATE ( FG_RAY_SEEDED )
	    SNP_FREQ=-1
	    IF(ALLOCATED(COMP_DEPTH_IDX))DEALLOCATE ( COMP_DEPTH_IDX )
!
! Per-ray Knop refresh store: invalid on any grid rebuild.
!
	    IF(ALLOCATED(KN_CHI_EXT))DEALLOCATE ( KN_CHI_EXT )
	    IF(ALLOCATED(KN_ETA_EXT))DEALLOCATE ( KN_ETA_EXT )
	    IF(ALLOCATED(KN_FREQ))DEALLOCATE ( KN_FREQ )
	    IF(ALLOCATED(KN_DLN_P))DEALLOCATE ( KN_DLN_P )
	    IF(ALLOCATED(KN_DLN_N))DEALLOCATE ( KN_DLN_N )
	    IF(ALLOCATED(KN_DBB))DEALLOCATE ( KN_DBB )
	    IF(ALLOCATED(KN_IC))DEALLOCATE ( KN_IC )
	    IF(ALLOCATED(KN_CHI_COEF))DEALLOCATE ( KN_CHI_COEF )
	    IF(ALLOCATED(KN_ETA_COEF))DEALLOCATE ( KN_ETA_COEF )
	    IF(ALLOCATED(KN_R))DEALLOCATE ( KN_R )
	    IF(ALLOCATED(KN_P))DEALLOCATE ( KN_P )
	    KN_STORE_READY=.FALSE.
!
! WP-5 [KN_OMEGA_SGN]: the Aitken history is grid-shaped -- drop it
! with the store. The lazy alloc in the sweep write rebuilds it on
! the new grid when the flag is armed.
!
	    IF(ALLOCATED(FG_OSGN_XP))DEALLOCATE(FG_OSGN_XP)
	    IF(ALLOCATED(FG_OSGN_XM))DEALLOCATE(FG_OSGN_XM)
	    IF(ALLOCATED(FG_OSGN_RP))DEALLOCATE(FG_OSGN_RP)
	    IF(ALLOCATED(FG_OSGN_RM))DEALLOCATE(FG_OSGN_RM)
	    IF(ALLOCATED(FG_OSGN_C1P))DEALLOCATE(FG_OSGN_C1P)
	    IF(ALLOCATED(FG_OSGN_C1M))DEALLOCATE(FG_OSGN_C1M)
	    IF(ALLOCATED(FG_OSGN_C2P))DEALLOCATE(FG_OSGN_C2P)
	    IF(ALLOCATED(FG_OSGN_C2M))DEALLOCATE(FG_OSGN_C2M)
	    IF(ALLOCATED(FG_OSGN_DP))DEALLOCATE(FG_OSGN_DP)
	    IF(ALLOCATED(FG_OSGN_DM))DEALLOCATE(FG_OSGN_DM)
	    IF(ALLOCATED(FG_OSGN_TP))DEALLOCATE(FG_OSGN_TP)
	    IF(ALLOCATED(FG_OSGN_TM))DEALLOCATE(FG_OSGN_TM)
	    FG_OSGN_CF=0
	    FG_OSGN_ACC=0.0_LDP
	    FG_OSGN_NRET=0
	    FG_OSGN_FPSET=.FALSE.
	    FG_OSGN_GEN=0
	    FG_OSGN_GUSE=0
! Re-arm the I_NEXT mapping diagnostic: the ray geometry and
! COMP_DEPTH_IDX are about to be rebuilt for the new grid.
	    INEXT_MAP_PRINTED=.FALSE.
		  END IF
	END IF
	VDOP_FRAC_SAV=VDOP_FRAC
!
! 
!
! Set up the revised grid to improve computational accuracy. Unles we are
! carrying out tests, these need only be constructed once.
!
	IF(FIRST_TIME .OR. .NOT. ALLOCATED(R_EXT) )THEN
!
	  OLD_SOLUTION_OPTIONS=SOLUTION_OPTIONS
	  IF(SOLUTION_OPTIONS .EQ. 'DIFF/INS')THEN
	    SOLUTION_METHOD='DIFFERENCE'
	    INSERT=.TRUE.
	  ELSE IF(SOLUTION_OPTIONS(1:4) .EQ. 'DIFF')THEN
	    SOLUTION_METHOD='DIFFERENCE'
	    INSERT=.FALSE.
	  ELSE IF(SOLUTION_OPTIONS .EQ. 'INT/INS')THEN
	    SOLUTION_METHOD='INTEGRAL'
	    INSERT=.TRUE.
	  ELSE IF(SOLUTION_OPTIONS(1:3) .EQ. 'INT')THEN
	    SOLUTION_METHOD='INTEGRAL'
	    INSERT=.FALSE.
	  ELSE
	    J=ERROR_LU()
	    WRITE(J,*)'Error in FG_J_CMF_NONMONO_V1: Invalid solution option'
	    WRITE(J,*)SOLUTION_OPTIONS
	    STOP
	  END IF
	  IF(SOLUTION_METHOD .EQ. 'DIFFERENCE')THEN
	    J=ERROR_LU()
	    WRITE(J,*)'Error in FG_J_CMF_NONMONO_V1:'
	    WRITE(J,*)'The DIFFERENCE method lacks sign-dependent upwinding.'
	    WRITE(J,*)'Use INT or INT/INS for non-monotonic transfer.'
	    STOP
	  END IF
!
	  IF(INNER_BND_METH .NE. 'DIFFUSION' .AND.
	1     INNER_BND_METH .NE. 'ZERO_FLUX' .AND.
	1     INNER_BND_METH .NE. 'PNT_SRCE' .AND.
	1     INNER_BND_METH .NE. 'SCHUSTER')THEN
	    J=ERROR_LU()
	    WRITE(J,*)'Error in FG_J_CMF_NONMONO_V1: Invalid inner boundary condition'
	    WRITE(J,*)INNER_BND_METH
	    STOP
	  END IF
!
          ND_ADD=0
          IF(THK)ND_ADD=ND_ADD_MAX
          ND_EXT=ND+ND_ADD
!
	  ALLOCATE ( R_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( LOG_R_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( V_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( Z_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( SIGMA_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( ETA_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( CHI_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( LOG_ETA_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( LOG_CHI_EXT(ND_EXT),STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error allocating R_EXT block in FG_J_CMF_NONMONO_V1: Status=',IOS
	    STOP	
          END IF
!
! Compute the extended R grid, excluding inserted points.
!
	  DO I=1,ND
	    R_EXT(ND_ADD+I)=R(I)
	  END DO
	  IF(THK)THEN
	    IF(REXT_FAC .GT. 1.0_LDP .AND. REXT_FAC .LT. 10.0_LDP)THEN
	       RMAX=REXT_FAC*R(1)
	    ELSE IF(V(ND) .LT. 10.0_LDP .AND. R(1)/R(ND) .GE. 9.99_LDP)THEN
	      RMAX=10.0_LDP*R(1)		!Stellar wind
	    ELSE IF(V(ND) .GT. 10.0_LDP .OR. V(1) .GT. 2.0E+04_LDP)THEN
	      RMAX=1.5_LDP*R(1)		!SN model
	    ELSE
	      RMAX=MIN(10.0_LDP,SQRT(R(1)/R(ND)))*R(1)
	    END IF
	    ALPHA=R(1)+(R(1)-R(2))
	    DEL_R_FAC=EXP( LOG(RMAX/ALPHA)/(ND_ADD-3) )
	    R_EXT(1)=RMAX
	    R_EXT(4)=RMAX/DEL_R_FAC
	    R_EXT(2)=R_EXT(1)-0.1_LDP*(R_EXT(1)-R_EXT(4))
	    R_EXT(3)=R_EXT(1)-0.4_LDP*(R_EXT(1)-R_EXT(4))
	    DO I=5,ND_ADD-1
	      R_EXT(I)=R_EXT(I-1)/DEL_R_FAC
	    END DO
	    R_EXT(ND_ADD)=ALPHA
	  END IF
!
! Compute VEXT and R_EXT. We assume a BETA velocity law at large R.
!
	  V_EXT(ND_ADD+1:ND_EXT)=V(1:ND)
!
! Use the TRUE (unclamped) SIGMA for the main-grid portion of the extended
! grid. This is the single point where the true negative SIGMA values
! (shocks, velocity reversals) enter the formal solver's physics. All
! downstream quantities (SIGMA_COEF, SIGMA_RAY, GAM, T2, resonance scan)
! are derived from SIGMA_EXT and therefore automatically use the
! true values. The SIGMA dummy is used only for the outer beta-law
! extension (THK block).
!
! edited by Sean Brennan
	  SIGMA_EXT(ND_ADD+1:ND_EXT)=SIGMA_TRUE_IN(1:ND)
	  IF(THK)THEN
!
! 05-Oct-2026: SIGMA is NOT re-clamped under
! DO_NONMONO_KNOP, so a shock/inversion reaching the outer edge
! (sigma(1) < -1) would give BETA < 0 and V_EXT would diverge as
! R_EXT -> RMAX. The beta law only makes sense for a coasting
! outer flow; floor the exponent source at -0.999, which limits the
! extension to nearly constant V -- the least-wrong extrapolation
! when the outer edge is in compression. Warn so the user knows the
! thick boundary rests on an approximation.
!
	    T1=MAX(SIGMA(1),-0.999_LDP)
	    IF(SIGMA(1) .LT. -0.999_LDP .OR. V(1) .LE. 0.0_LDP)THEN
	      J=ERROR_LU()
	      WRITE(J,'(A)')'Warning: non-monotonic outer edge in'
	1      //' FG_J_CMF_NONMONO_V1 THK extension'
	      WRITE(J,'(A,2ES16.8)')'  SIGMA(1),V(1)=',SIGMA(1),V(1)
	      WRITE(J,'(A)')'  beta-law extension floored at sigma=-0.999'
	1      //' (near-constant V beyond R(1))'
	    END IF
	    BETA=(T1+1.0_LDP)*(R(1)/R(ND)-1.0_LDP)
            VINF=V(1)/(1-R(ND)/R(1))**BETA
	    DO I=1,ND_ADD
	      V_EXT(I)=VINF*(1.0_LDP-R_EXT(ND_EXT)/R_EXT(I))**BETA
	      SIGMA_EXT(I)=BETA/(R_EXT(I)/R_EXT(ND_EXT)-1.0_LDP)-1.0_LDP
	    END DO
	    J=ERROR_LU()
	    WRITE(J,'(A)')' '
	    WRITE(J,*)'Using thick boundary condition in FG_J_CMF_NONMONO_V1'
	    WRITE(J,'(2(A,ES16.8,3X))')' R(1)=',R(1),'RMAX=',RMAX
	    WRITE(J,'(2(A,ES16.8,3X))')' V(1)=',V(1),'VMAX=',V_EXT(1)
	  END IF
!
! Define zone used to extrapolate opacities and emissivities.
!
	  IF(ND_ADD .NE. 0)THEN
	    IDMIN=1
	    T1=R_EXT(1)/R(1)
	    IF(T1 .LT. R(1)/R(ND/3))THEN
	      T1=MIN(3.0_LDP,T1)
	      DO I=1,ND
	        IF(R(1)/R(I) .GT. T1)THEN
	          IDMAX=MAX(4,I)
	          EXIT
	        END IF
	      END DO
	      IDMAX=MIN(IDMAX,ND/6)
	    ELSE
!	      IDMAX=ND/6
	      IDMAX=MIN(10,ND/6)
	    END IF
	    WRITE(6,'(A,I4,A)')' Using depth 1 and',IDMAX,' to extrapolate opacities'
	  END IF
!
! Work out the maximim number of points per ray. This will allow us to allocate
! the require memory.
!
	  NRAY_MAX=0
	  DO LS=1,NP
	    NI_SMALL=ND_EXT-(LS-NC-1)
	    IF(LS .LE. NC+1)NI_SMALL=ND_EXT
!
	    DO I=1,NI_SMALL
	      IF(R_EXT(I) .EQ. P(LS))THEN
	        Z_EXT(I)=0.0_LDP
	      ELSE
	        Z_EXT(I)=SQRT(R_EXT(I)*R_EXT(I)-P(LS)*P(LS))
	      END IF
	   END DO
!
	    K=1
	    T2=VDOP_FRAC*MINVAL(VDOP_VEC(1:NI_SMALL-ND_ADD))
	    IF(.NOT.(T2 .GT. 0.0_LDP))THEN
	      LUER=ERROR_LU()
	      WRITE(LUER,*)'FG_J_CMF_NONMONO_V1: invalid Doppler grid'
	1     ,' scale T2=',T2,' (VDOP_FRAC=',VDOP_FRAC,')'
	      STOP
	    END IF
	    DO I=1,NI_SMALL-1
	      T1=ABS(Z_EXT(I)*V_EXT(I)/R_EXT(I)-Z_EXT(I+1)*V_EXT(I+1)/R_EXT(I+1))/T2
	      IF(.NOT. THK .AND. NI_SMALL .EQ. 2)T1=MAX(2.01_LDP,T1)
	      IF(T1 .GT. KN_RAY_MAX_INS)T1=REAL(KN_RAY_MAX_INS,KIND=LDP)
	      IF(T1 .GT. 1.0_LDP)K=K+INT(T1)
	      K=K+1
	    END DO
            NRAY_MAX=MAX(NRAY_MAX,K)
	  END DO
	  J=ERROR_LU()
	  WRITE(J,'(A,I6)')' Maximum number of points along ray in FG_J_CMF_NONMONO_V1 is',NRAY_MAX
!
	  ALLOCATE ( Z(NRAY_MAX,NP),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( RAY_PNT(NRAY_MAX,NP),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( R_RAY(NRAY_MAX,NP),STAT=IOS)
	  IF(IOS .EQ. 0)ALLOCATE ( NI_RAY(NP),STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error allocating Z block in FG_J_CMF_NONMONO_V1: Status=',IOS
	    STOP	
          END IF
!
! 
!
! Define the grid along each ray. NB: RAY_PNT is used to indicate the
! interpolation interval on the original (EXT) grid.
!
	  DO LS=1,NP
	    NI_SMALL=ND_EXT-(LS-NC-1)
	    IF(LS .LE. NC+1)NI_SMALL=ND_EXT
!
	    DO I=1,NI_SMALL
	      IF(R_EXT(I) .EQ. P(LS))THEN
	        Z_EXT(I)=0.0_LDP
	      ELSE
	        Z_EXT(I)=SQRT(R_EXT(I)*R_EXT(I)-P(LS)*P(LS))
	      END IF
	    END DO
!
	    K=1
	    Z(1,LS)=Z_EXT(1)
	    RAY_PNT(1,LS)=1
	    T2=VDOP_FRAC*MINVAL(VDOP_VEC(1:NI_SMALL-ND_ADD))
	    DO I=1,NI_SMALL-1
	      T1=ABS(Z_EXT(I)*V_EXT(I)/R_EXT(I)-Z_EXT(I+1)*V_EXT(I+1)/R_EXT(I+1))/T2
	      IF(.NOT. THK .AND. NI_SMALL .EQ. 2)T1=MAX(2.01_LDP,T1)
	      IF(T1 .GT. KN_RAY_MAX_INS)T1=REAL(KN_RAY_MAX_INS,KIND=LDP)
	      IF(T1 .GT. 1.0_LDP)THEN
	        DELTA_Z=(Z_EXT(I+1)-Z_EXT(I))/(INT(T1)+1)
	        DO J=1,INT(T1)
	          K=K+1
	          Z(K,LS)=Z(K-1,LS)+DELTA_Z
	          RAY_PNT(K,LS)=I
	        END DO
	      END IF
	      K=K+1
	      Z(K,LS)=Z_EXT(I+1)
	      RAY_PNT(K,LS)=I
	    END DO
	    NI_RAY(LS)=K
!
	    PSQ=P(LS)*P(LS)
	    R_RAY(1,LS)=R_EXT(1)
	    DO I=2,NI_RAY(LS)
	      R_RAY(I,LS)=SQRT(Z(I,LS)*Z(I,LS)+PSQ)
	    END DO
	    R_RAY(NI_RAY(LS),LS)=R_EXT(NI_SMALL)
!
	  END DO
!
! 
!
! J_PNT and H_PNT are used to indicate the postion of J(I) amd H(I) along the ray
! so that J and H can be computed on our regular radius grid.
!
	  ALLOCATE ( J_PNT(ND,NP),STAT=IOS); J_PNT(:,:)=0
	  IF(IOS .EQ. 0)ALLOCATE ( H_PNT(ND,NP),STAT=IOS); H_PNT(:,:)=0
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error allocating J_PNT block in FG_J_CMF_NONMONO_V1: Status=',IOS
	    STOP	
          END IF
!
! LS=NP with only 1 depth point must be treated separately.
!
	  NP_TMP=NP; IF(NI_RAY(NP) .EQ. 1)NP_TMP=NP-1
	  DO LS=1,NP_TMP
	    NI_SMALL=ND-(LS-NC-1);   IF(LS .LE. NC+1)NI_SMALL=ND
	    K=1
	    DO I=1,NI_SMALL
!
! edited 29-Sep-2026: bound the march in-loop. The ray
! grid here is hand-built with inserted variable-density points, so
! a depth that brackets no R_RAY interval (endpoint roundoff) would
! otherwise walk K past NI_RAY(LS) and read out of bounds -- an
! undiagnosed hang rather than a crash in an unchecked build.
!
	      DO WHILE(J_PNT(I,LS) .EQ. 0)
	        IF(R(I) .LE. R_RAY(K,LS) .AND. R(I) .GE. R_RAY(K+1,LS))THEN
	          IF( (R_RAY(K,LS)-R(I)) .LT. (R(I)-R_RAY(K+1,LS)) )THEN
	            J_PNT(I,LS)=K
	          ELSE
	            J_PNT(I,LS)=K+1
	          END IF
	        ELSE
	          K=K+1
	          IF(K+1 .GT. NI_RAY(LS))THEN
	            WRITE(LUER,*)'Error setting J_PNT in'//
	1            ' FG_J_CMF_NONMONO_V1 -- no ray bracket for depth'
	            WRITE(LUER,*)'Depth=',I,'Ray=',LS,'R(I)=',R(I)
	            WRITE(LUER,*)'R_RAY(1,LS)=',R_RAY(1,LS),
	1            'R_RAY(NI,LS)=',R_RAY(NI_RAY(LS),LS)
	            STOP
	          END IF
	        END IF
	      END DO
	    END DO
	  END DO
	  IF(NI_RAY(NP) .EQ. 1)J_PNT(1,NP)=1
!
	  DO I=1,ND
	    DO LS=1,NP-I+1
	      K=J_PNT(I,LS)
	      IF(J_PNT(I,LS) .LT. 1 .OR. J_PNT(I,LS) .GT. NI_RAY(LS))THEN
	        WRITE(LUER,*)'Error setting J_PNT in FG_J_CMF_NONMONO_V1 -- invalid values'
	        WRITE(LUER,*)'Depth=',I,'Ray=',LS,'J_PNT value=',J_PNT(I,LS)
	        WRITE(LUER,*)'NP=',NP,'R(1)=',R(1),'R_RAY(1,LS)=',R_RAY(1,LS)
	        WRITE(LUER,*)'NI_SMALL=',NI_SMALL
	        STOP
	      ELSE IF( ABS(R_RAY(K,LS)-R(I))/R(I) .GT. 1.0E-12_LDP)THEN
	        WRITE(LUER,*)'Error setting J_PNT in FG_JCMF_V12 -- invalid values'
	        WRITE(LUER,*)'Fractional difference is',ABS(R_RAY(K,LS)-R(I))/R(I)
	        WRITE(LUER,*)'Depth=',I,'Ray=',LS,'J_PNT value=',J_PNT(I,LS)
	        STOP
	      END IF
	    END DO
	  END DO
!
	  IF( SOLUTION_METHOD .EQ. 'INTEGRAL')THEN
!
! CV is defined on the nodes. Need to interpolate to the midpoint of R.
!
	    DO LS=1,NP
	      NI_SMALL=ND-(LS-NC-1);   IF(LS .LE. NC+1)NI_SMALL=ND
	      K=1
	      DO I=1,NI_SMALL-1
	        DO WHILE(H_PNT(I,LS) .EQ. 0)
	          T1=0.5_LDP*(R(I)+R(I+1))
	          IF(T1 .LE. R_RAY(K,LS) .AND. T1 .GE. R_RAY(K+1,LS))THEN
	            H_PNT(I,LS)=K
	          ELSE
	            K=K+1
	            IF(K+1 .GT. NI_RAY(LS))THEN
	              WRITE(LUER,*)'Error setting H_PNT in'//
	1              ' FG_J_CMF_NONMONO_V1 -- no ray bracket for midpoint'
	              WRITE(LUER,*)'Depth=',I,'Ray=',LS,'T1=',T1
	              WRITE(LUER,*)'R_RAY(1,LS)=',R_RAY(1,LS),
	1              'R_RAY(NI,LS)=',R_RAY(NI_RAY(LS),LS)
	              STOP
	            END IF
	          END IF
	        END DO
	      END DO
	    END DO
	  ELSE
!
! CV is defined at the mid-points, but these don't, in general, correspond to
! the midpoints of the R grid.
!
	    DO LS=1,NP
	      K=1
	      DO I=1,ND-1
	        DO WHILE(H_PNT(I,LS) .EQ. 0)
	          T1=0.5_LDP*(R(I)+R(I+1))
	          IF(T1 .LE. 0.5_LDP*(R_RAY(K,LS)+R_RAY(K+1,LS)) .AND. T1 .GE. 0.5_LDP*(R_RAY(K+1,LS)+R_RAY(K+2,LS)) )THEN
	            H_PNT(I,LS)=K
	          ELSE
	            K=K+1
	            IF(K+2 .GT. NI_RAY(LS))THEN
	              WRITE(LUER,*)'Error setting H_PNT in'//
	1              ' FG_J_CMF_NONMONO_V1 -- no ray bracket for midpoint'
	              WRITE(LUER,*)'Depth=',I,'Ray=',LS,'T1=',T1
	              WRITE(LUER,*)'R_RAY(1,LS)=',R_RAY(1,LS),
	1              'R_RAY(NI,LS)=',R_RAY(NI_RAY(LS),LS)
	              STOP
	            END IF
	          END IF
	        END DO
	      END DO
	    END DO
	  END IF
!
! 
!
	  ALLOCATE ( V_COEF(ND_EXT,4),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( SIGMA_COEF(ND_EXT,4),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( ETA_COEF(ND_EXT,4),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( CHI_COEF(ND_EXT,4),STAT=IOS )
!
!***************************************************************************
!***************************************************************************
!
	  IF(IOS .EQ. 0)ALLOCATE ( V_RAY(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( SIGMA_RAY(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( ETA_RAY(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( CHI_RAY(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( dCHIdR_RAY(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( SOURCE_RAY(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( GAM_MAG(NRAY_MAX,NP),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( dGAMdR(NRAY_MAX,NP),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( dCHIdR(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( Q(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( NM_RAY(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( DLN_RAY(NRAY_MAX),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( MAX_LS(NRAY_MAX),STAT=IOS )
!
	  IF(IOS .EQ. 0)ALLOCATE ( AV(NRAY_MAX,NP),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( CV(NRAY_MAX,NP),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( DTAU(NRAY_MAX,NP),STAT=IOS )
	  IF(IOS .EQ. 0)ALLOCATE ( GAM(NRAY_MAX,NP),STAT=IOS )
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error allocating V_RAY etc in FG_J_CMF_NONMONO_V1: Status=',IOS
	    STOP	
          END IF
!
!***************************************************************************
!***************************************************************************
!
! Allocation of variables required by both DIFFERENCE solution approach.
!
	  IF(SOLUTION_METHOD .EQ. 'DIFFERENCE')THEN
	    ALLOCATE ( AV_PREV(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( AV_STORE(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( PAR_AV(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( CV_PREV(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( CV_STORE(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( GAMH(NRAY_MAX,NP),STAT=IOS )
!
	    IF(IOS .EQ. 0)ALLOCATE ( TA(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( TB(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( TC(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( GB(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( H(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( OLDCHI(NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( OLDCHI_STORE(NP),STAT=IOS )
!
	    IF(IOS .EQ. 0)ALLOCATE ( XM(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( U(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( VB(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( VC(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( QH(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( DIV(NRAY_MAX),STAT=IOS )
	    IF(IOS .NE. 0)THEN
	      WRITE(LUER,*)'Error allocating DIFFERENCE block in FG_J_CMF_NONMONO_V1: Status=',IOS
	      STOP	
            END IF
	  END IF
!
!***************************************************************************
!***************************************************************************
!
! Allocation of variables required by INTEGRAL solution.
!
	  IF(SOLUTION_METHOD .EQ. 'INTEGRAL')THEN
!
!   Check whether the input model has any compressing points (SIGMA < -1).
!   If not, skip the large (ND,NP,NCF) Gauss-Seidel arrays entirely.
!
! edited by Sean Brennan
! GAM=(V/R)(1+sigma*mu^2): V<0 makes GAM<0 at every mu regardless of
! sigma, so backflow cells need the same GS store as sigma<-1 cells.
!
! edited 02-Dec-2026: the membership map now comes from
! KN_COMP_MASK_V1, the same routine the NEW_R_GRID detector uses.
! On a rebuild KN_MASK_VALID carries the pre-teardown snapshot
! (hysteresis-aware, evaluated against KN_COMP_CORE); on a first
! build the core is all .FALSE. and the routine reduces to the
! original strict pad(strict) map, so the default construction
! is bit-identical to before. The mask already includes the
! one-cell padding the old code applied around each strict point.
!
	    IF(.NOT. KN_MASK_VALID)THEN
	      CALL KN_COMP_MASK_V1(ND,SIGMA_TRUE_IN,V,KN_COMP_MASK,
	1        KN_COMP_CORE)
	    END IF
	    KN_MASK_VALID=.FALSE.
	    HAS_COMPRESSING=ANY(KN_COMP_MASK(1:ND))
	    N_COMP=0
	    IF(HAS_COMPRESSING)THEN
	      ALLOCATE(COMP_DEPTH_IDX(ND),STAT=IOS)
	      IF(IOS .NE. 0)THEN
	        WRITE(LUER,*)'Error allocating COMP_DEPTH_IDX: Status=',IOS
	        STOP
	      END IF
	      COMP_DEPTH_IDX=0
	      DO I=1,ND
	        IF(KN_COMP_MASK(I))THEN
	          N_COMP=N_COMP+1
	          COMP_DEPTH_IDX(I)=N_COMP
	        END IF
	      END DO
	      WRITE(LUER,'(A)')'FG_J_CMF_NONMONO_V1: Gauss-Seidel storage'
	      WRITE(LUER,'(A,I6,A,I6)')
	1       '    compressing points=',N_COMP,'  of ND=',ND
	      WRITE(LUER,'(A)')
	1       '    sparse in-place write (Opt A+B, no CURR arrays)'
	    ELSE
	      WRITE(LUER,'(A)')
	1       'FG_J_CMF_NONMONO_V1: no compressing points — GS storage skipped'
	    END IF
!
	    ALLOCATE (I_P(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (I_M(NRAY_MAX,NP),STAT=IOS )
!
	    IF(IOS .EQ. 0)ALLOCATE ( I_P_PREV(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( I_P_STORE(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( I_M_PREV(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( I_M_STORE(NRAY_MAX,NP),STAT=IOS )
!
	    IF(IOS .EQ. 0)ALLOCATE ( A0(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( A1(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( A2(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( A3(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE ( A4(NRAY_MAX,NP),STAT=IOS )
!
	    IF(IOS .EQ. 0)ALLOCATE (EE(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (E0(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (E1(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (E2(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (E3(NRAY_MAX),STAT=IOS )
!
	    IF(IOS .EQ. 0)ALLOCATE (SOURCE_PRIME(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (S(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (dS(NRAY_MAX),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (ALO_CHIHAT_RAY(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (ALO_SPR_M_RAY(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (ALO_SPR_P_RAY(NRAY_MAX,NP),STAT=IOS )
	    IF(IOS .EQ. 0)ALLOCATE (FG_NOSLOT_RAY(NP),STAT=IOS )
	    IF(IOS .EQ. 0)FG_NOSLOT_RAY=0
!
! Optimized Knop et al. 2009 depth-point intensity storage.
! Sparse depth storage (Opt A): only N_COMP compressing depths.
! In-place write (Opt B): write directly to NEXT, no CURR arrays.
! Memory: 2 * N_COMP * NP * NCF_IN * 8 bytes.
!
! edited by Sean Brennan
	    IF(IOS .EQ. 0 .AND. HAS_COMPRESSING)THEN
	      ALLOCATE (I_P_DEPTH_NEXT(N_COMP,NP,NCF_IN),STAT=IOS )
	      IF(IOS .EQ. 0)I_P_DEPTH_NEXT=0.0_LDP
	      IF(IOS .EQ. 0)ALLOCATE (I_M_DEPTH_NEXT(N_COMP,NP,NCF_IN),STAT=IOS )
	      IF(IOS .EQ. 0)I_M_DEPTH_NEXT=0.0_LDP
	      IF(IOS .EQ. 0)ALLOCATE (SNP_P(N_COMP,NP),
	1          SNP_M(N_COMP,NP),STAT=IOS )
	      IF(IOS .EQ. 0)ALLOCATE (FG_RAY_SEEDED(NP),STAT=IOS )
	      IF(IOS .EQ. 0)THEN
	        SNP_P=0.0_LDP
	        SNP_M=0.0_LDP
	        FG_RAY_SEEDED=0
	      END IF
	    END IF
!
! Per-ray Knop refresh store (Oct-2026): captured per-frequency
! sweep inputs used by FG_KNOP_REFRESH_V1 to converge the lagged
! compressing-branch coupling after each frequency sweep. Same
! lifetime as the compressing store it feeds.
!
	    IF(IOS .EQ. 0 .AND. HAS_COMPRESSING)THEN
	      ALLOCATE (KN_CHI_EXT(ND_EXT,NCF_IN),
	1       KN_ETA_EXT(ND_EXT,NCF_IN),
	2       KN_FREQ(NCF_IN),
	3       KN_DLN_P(NCF_IN),KN_DLN_N(NCF_IN),
	4       KN_DBB(NCF_IN),KN_IC(NCF_IN),
	5       KN_CHI_COEF(ND_EXT,4,NCF_IN),
	6       KN_ETA_COEF(ND_EXT,4,NCF_IN),
	7       KN_R(ND),KN_P(NP),STAT=IOS)
	      IF(IOS .EQ. 0)THEN
	        KN_CHI_EXT=0.0; KN_ETA_EXT=0.0
	        KN_FREQ=0.0_LDP
	        KN_DLN_P=1.0_LDP; KN_DLN_N=1.0_LDP
	        KN_DBB=0.0_LDP; KN_IC=0.0_LDP
	        KN_CHI_COEF=0.0_LDP; KN_ETA_COEF=0.0_LDP
	        KN_R(1:ND)=R(1:ND); KN_P(1:NP)=P(1:NP)
	        KN_ND=ND; KN_NP=NP; KN_NC=NC; KN_NCF=NCF_IN
	        KN_ND_EXT=ND_EXT
	        KN_INNER_METH=INNER_BND_METH
	        KN_METHOD_SAV=METHOD
	        KN_INSERT_SAV=INSERT
	      END IF
	    END IF
		    IF(IOS .NE. 0)THEN
	      WRITE(LUER,*)'Error allocating INTEGRAL block in FG_J_CMF_NONMONO_V1: Status=',IOS
	      STOP	
            END IF
!
! GS restart (16-Sep-2026): save dims for the checkpoint dump
! (SCR_RITE_V2 cannot see NP/NCF_IN), then attempt to restore a
! validated complete I_NEXT generation from FGINEXT_GS. On any
! validation failure the arrays stay zeroed (cold start) and
! I_NEXT_GS_OK stays .FALSE., so the N_LAM_RWARM LAMBDA warm-up in
! SOLVE_FOR_POPS still applies as the fallback.
!
	    FG_GS_NP=NP
	    FG_GS_NCF=NCF_IN
	    IF(GS_OBS_MODE)THEN
	      CALL RESTORE_FG_INEXT_OBS(R,V,SIGMA,ND,NP,GS_NU_OBS,NCF_IN)
	    ELSE
	      CALL RESTORE_FG_INEXT_GS(R,V,SIGMA,ND,NP,NCF_IN)
	    END IF
!
! edited 02-Dec-2026: carry the lagged GS store across a
! compression-set-only rebuild instead of cold-starting it.
! KN_REMAP_OK is set only when NEW_R_GRID came from the
! compression-set check alone (R/V/SIGMA_TRUE/VDOP untouched),
! so the ray geometry and depth grid are identical and the stored
! intensities remain the correct lagged state -- only the sparse
! depth indexing changed. Each surviving member depth K receives
! the old store slot KN_CIDX_OLD(K); depths that newly entered the
! set stay zeroed and rebuild through the normal sweeps. This runs
! AFTER RESTORE_FG_INEXT_GS on purpose: that routine zeroes
! I_P/I_M_DEPTH_NEXT whenever its COMP_DEPTH_IDX fingerprint
! rejects the checkpoint, which is exactly the set-change case
! this remap covers; when the fingerprint does pass the maps are
! identical and the copy is a self-assignment no-op. Without this
! every genuine rebuild re-zeroed the field and pinned
! GS_SW_MAXCHG at 1.0 until the store re-matured.
!
	    IF(KN_REMAP_OK)THEN
	      IF(ALLOCATED(I_P_DEPTH_NEXT))THEN
	        DO I=1,ND
	          IF(COMP_DEPTH_IDX(I) .GT. 0 .AND.
	1          KN_CIDX_OLD(I) .GT. 0)THEN
	            I_P_DEPTH_NEXT(COMP_DEPTH_IDX(I),:,:)=
	1          KN_IP_OLD(KN_CIDX_OLD(I),:,:)
	            I_M_DEPTH_NEXT(COMP_DEPTH_IDX(I),:,:)=
	1          KN_IM_OLD(KN_CIDX_OLD(I),:,:)
	            SNP_P(COMP_DEPTH_IDX(I),:)=
	1          KN_SP_OLD(KN_CIDX_OLD(I),:)
	            SNP_M(COMP_DEPTH_IDX(I),:)=
	1          KN_SM_OLD(KN_CIDX_OLD(I),:)
	          END IF
	        END DO
	      END IF
	      DEALLOCATE(KN_IP_OLD,KN_IM_OLD,KN_SP_OLD,KN_SM_OLD,
	1      KN_CIDX_OLD)
	      KN_REMAP_OK=.FALSE.
	    END IF
!
	  END IF
!
	  FIRST_TIME=.FALSE.
	ELSE
	  IF(OLD_SOLUTION_OPTIONS .NE. SOLUTION_OPTIONS)THEN
	    J=ERROR_LU()
	    WRITE(J,*)'Error in FG_J_CMF_NONMONO_V1'
	    WRITE(J,*)'Can''t switch SOLUTION_OPTIONS while runing code'
	    WRITE(J,*)'New setting:',SOLUTION_OPTIONS
	    WRITE(J,*)'Old setting:',OLD_SOLUTION_OPTIONS
	    STOP
	  END IF
	END IF
!
!
!
	NEG_AV_VALUE=.FALSE.
!
! Perform initializations.
!
	IF(INIT)THEN
!
! Insert extra points into radius grid. Not all points will be used along a ray.
! We only insert additional points in the interval between Z(NI)=0 and Z(NI-1),
! and between Z(NI-1) and Z(NI-2).
!
	  FG_ERR_ON_FREQ(:)=0.0_LDP
	  FG_ERR_TYPE(:)=0
	  FG_ERR_CNT=0
	  IF(SOLUTION_METHOD .EQ. 'DIFFERENCE')THEN
	    AV_PREV(:,:)=0.0_LDP
	    CV_PREV(:,:)=0.0_LDP
          ELSE IF(SOLUTION_METHOD .EQ. 'INTEGRAL')THEN
	    I_P_PREV(:,:)=0.0_LDP
	    I_M_PREV(:,:)=0.0_LDP
!
! Optimized Knop et al. 2009: in-place write to NEXT (Optimization B).
! No CURR arrays and no INIT copy/zero needed. The NEXT arrays already
! contain the intensities from the previous great iteration (written
! in-place during the sweep). On the first iteration, NEXT is zero
! (allocated + zeroed), so compressing points get SOURCE_PRIME = SOURCE
! (cold start), identical to the original behaviour.
!
! edited by Sean Brennan
	    FREQ_IDX_ITER=0
	    FG_GS_MAXCHG=0.0_LDP
	    FG_GS_ARGK=0;  FG_GS_ARGR=0;  FG_GS_ARGL=0
	    FG_GS_MAXSYM=0.0_LDP
	    FG_GS_SYMK=0;  FG_GS_SYMR=0;  FG_GS_SYML=0;  FG_GS_SYMC=0
	    FG_GS_NCONV=0
	    FG_INEXT_CAPPED=0
	    FG_SW_CAPPED=0
	    FG_SW_CAPTOT=0
	    FG_RF_CAPPED=0
	    FG_GS_NBAD=-1
	    FG_GS_NTOT=0
!
! W1-W9 resets (17-Oct-2026): every counter the maturity gate reads
! must clear at sweep entry so a single bad iteration cannot veto
! the release path forever.
!
	    FG_SW_MAXCHG=0.0_LDP
	    FG_SW_NCONV=0
	    FG_SW_MAXSYM=0.0_LDP
	    FG_SW_SYMK=0;  FG_SW_SYMR=0;  FG_SW_SYML=0;  FG_SW_SYMC=0
!
! FG_RF_DCHG clears here too: it is only rewritten inside
! FG_KNOP_REFRESH_V1, so a refresh-skipped iteration would
! otherwise report last iteration's retained delta through
! GET_FG_GS_MATURITY (MOM_RF_DCHG is cleared the same way).
!
	    FG_RF_DCHG=0.0_LDP
	    FG_RF_PEND=0.0_LDP
	    FG_GS_NDIV=0
	    FG_GS_NBAD_BLK=-1
	    FG_GS_NTOT_BLK=0
	    FG_GS_NSTAL=0
	    FG_GS_NPLAT=0
	    FG_DIV_HEAL=0
	    FG_COMMIT_REJ=0
	    FG_NC_REJ=0
	    FG_NC_CAP=0
	    KN_HOT_SPENT=0
	    KN_STORE_READY=.FALSE.
	    FG_NOSLOT_CNT=0
	  END IF
!
	  LOG_R_EXT(1:ND_EXT)=LOG(R_EXT(1:ND_EXT))
	  CALL MON_INT_FUNS_V2(V_COEF,V_EXT,LOG_R_EXT,ND_EXT)
	  CALL MON_INT_FUNS_V2(SIGMA_COEF,SIGMA_EXT,LOG_R_EXT,ND_EXT)
!
! Non-monotonic velocity laws (shocks, cold dense shells, reverse shocks)
! routinely give SIGMA = dlnV/dlnR - 1 < -1 in compression zones. This is
! EXPECTED when DO_NONMONO_KNOP is active and is not an error. We count the
! offending depths for diagnostics but do not stop or warn per-point.
!
	  N_NEG_SIGMA=0
	  DO I=1,ND
	    IF(SIGMA_TRUE_IN(I) .LT. -1.0_LDP)N_NEG_SIGMA=N_NEG_SIGMA+1
	  END DO
	  IF(N_NEG_SIGMA .GT. 0 .AND. INIT .AND. .NOT. DIAG_PRINTED)THEN
	    WRITE(LUER,'(A,I6,A)')'FG_J_CMF_NONMONO_V1: ',N_NEG_SIGMA,
	1       ' depths have SIGMA < -1 (non-monotonic flow handled).'
	  END IF
	
	  DO LS=1,NP
!
! The check on SIGMA is to allow for the possibility of a non-monotonic velcoity law in the
! region where V is small, and hece where SIGAMA is unimportant.
!
	    DO I=1,NI_RAY(LS)
	      K=RAY_PNT(I,LS)
	      T1=LOG(R_RAY(I,LS)/R_EXT(K))
	      V_RAY(I)=((V_COEF(K,1)*T1+V_COEF(K,2))*T1+V_COEF(K,3))*T1+V_COEF(K,4)
	      SIGMA_RAY(I)=((SIGMA_COEF(K,1)*T1+SIGMA_COEF(K,2))*T1+SIGMA_COEF(K,3))*T1+SIGMA_COEF(K,4)
!
!        No SIGMA_RAY clamp: the Knop et al. 2009 formalism handles
!        arbitrary negative SIGMA by keeping chi_hat = chi + |GAM|/dLOG_NU
!        (always positive opacity) and moving the velocity-coupling
!        term into the modified source S' = SOURCE + Q*I_upwind.
!        The signed GAM (1+SIGMA*MU^2) enters the source term via Q,
!        not the opacity. GAM_MAG = |GAM| is used to construct chi_hat
!        (line: Q=GAM_MAG/dLOG_NU; CHI_RAY=CHI_RAY+Q) and for resonance
!        counting. SIGMA_RAY is derived from SIGMA_EXT, which is
!        populated from the unclamped SIGMA_TRUE_IN, so non-monotonic
!        velocity fields (sigma < -1) are correctly handled.
! edited by Sean Brennan
	    END DO
!
!
! Compute GAMMA for a NON-MONOTONIC velocity field.
!
! T2 = 1 + SIGMA*MU^2 is the comoving-frame frequency gradient along the ray
!     (= d(mu*V)/dz up to the V/R prefactor). In a monotonic wind T2 > 0.
!     In compression zones (SIGMA < -1, |MU| large) T2 < 0: the flow is
!     converging, the Sobolev resonance is approached from the opposite
!     direction, and the naive Sobolev optical depth CHIL*R/V/T2 goes
!     negative.
!
! Non-monotonic handling (replaces the Dessart+2015 softened-|T2| guard and
! the SIGMA >= -0.999 clamps used in FG_J_CMF_V13):
!
!   * GAM(I,LS) = T1 * T2 (TRUE SIGNED value; retained so the
!                                    source-function integration can account
!                                    for ray direction relative to the flow)
!   * GAM_MAG(I,LS) = |T1| * |T2| (magnitude; always >= 0; used to
!                                    construct chi_hat and for DTAU guards.
!                                    ABS(T1) is required so V < 0 is safe.)
!   * SIGN(1,GAM(I,LS)) gives the local expanding/compressing direction.
!
! No |T2| floor is applied here. At a true frequency turning point (T2=0),
! GAM=0 and GAM_MAG=0, so the velocity contribution to chi_hat correctly
! vanishes. Division by zero is prevented downstream by the chi_hat floor
! (CHI_RAY >= 1.0E-30) and the DTAU zero-guard, not by flooring T2.
! edited by Sean Brennan
!
	NI=NI_RAY(LS)
	DO I=1,NI_RAY(LS)
	  MU=Z(I,LS)/R_RAY(I,LS)
	  T1=3.33564E-06_LDP*V_RAY(I)/R_RAY(I,LS)
	  T2=1.0_LDP+SIGMA_RAY(I)*(MU**2)
	  GAM(I,LS)=T1*T2
	  GAM_MAG(I,LS)=ABS(T1)*ABS(T2)
	END DO
!
! Compute dGAMdR for the INTEGRAL solution method.
!
! This matches FG_J_CMF_V13 lines 975-989, but uses the TRUE (unclamped)
! SIGMA_RAY so the derivative reflects the real velocity gradient.
!
! dGAMdR enters the Euler-Maclaurin correction in DTAU via:
!   dCHIdR_RAY += SIGN(1,GAM) * dGAMdR / dLOG_NU
!
! SIGN(1,GAM) gives the correct sign for d|GAM|/dR:
!   GAM >= 0 (expanding): d|GAM|/dR = +dGAM/dR
!   GAM < 0 (compressing): d|GAM|/dR = -dGAM/dR
!
! This makes non-monotonic regions consistent with V13 in monotonic
! regions (where SIGN(1,GAM) = +1 and d|GAM|/dR = dGAM/dR, identical
! to V13). The DTAU clamping handles any cusps at velocity turning
! points where d|GAM|/dR is discontinuous.
!
	IF(SOLUTION_METHOD .EQ. 'INTEGRAL' .AND. NI_RAY(LS) .NE. 1)THEN
	  DO I=1,NI_RAY(LS)
	    MU=Z(I,LS)/R_RAY(I,LS)
	    T1=3.33564E-06_LDP*V_RAY(I)/R_RAY(I,LS)
	    dGAMdR(I,LS)=GAM(I,LS)*SIGMA_RAY(I)/R_RAY(I,LS)
	    J=MAX(I-1,1); K=MIN(NI,I+1)
!
! A degenerate ray (duplicate radii after insertion) can make the
! spacing identically zero; skipping the central difference leaves
! the sigma-scaled and curvature terms, which are still defined.
!
	    T4=R_RAY(J,LS)-R_RAY(K,LS)
	    IF(ABS(T4) .GT. 1.0E-30_LDP*R_RAY(I,LS))THEN
	      dGAMdR(I,LS)=dGAMdR(I,LS)+T1*(MU**2)*
	1       (SIGMA_RAY(J)-SIGMA_RAY(K))/T4
	    END IF
!
! Ray-curvature term: MU=Z/R varies along the ray even for fixed impact
! parameter. dMU/dR = (1-MU^2)/(MU*R), so
!   T1 * d(SIGMA*MU^2)/dR gets an extra T1 * SIGMA * 2*MU * dMU/dR
!                             = T1 * 2*SIGMA*(1-MU^2)/R.
! This term was missing (audit 2026-09-07, finding #15). It is required
! so that d(chi_hat)/dR used in the Euler-Maclaurin DTAU correction is the
! true derivative of |GAM| along the ray.
! edited (10-Sep-2026)
!
	    dGAMdR(I,LS)=dGAMdR(I,LS)+
	1       T1*2.0_LDP*SIGMA_RAY(I)*(1.0_LDP-MU**2)/R_RAY(I,LS)
	  END DO
	END IF
!
! Multi-root resonance scan (diagnostic + directionality bookkeeping).
!
! For a non-monotonic v(r) the comoving frequency nu_cm(r) = nu_obs*(1-V/c)
! can cross a given rest frequency multiple times along a ray. We bracket
! every zone [I,I+1] where T2 changes sign (i.e. where d(nu_cm)/ds vanishes)
! -- these are the resonance turning points. No interpolation is performed
! here; the piecewise short-characteristics integration below naturally
! sums the source-function contribution over each monotonic sub-interval
! because DTAU is built from chi_hat = chi + |GAM|/dLOG_NU (always > 0)
! and the signed GAM enters only the source-function advection term
! Q*I_upwind (I_PREV for GAM>=0, I_NEXT for GAM<0). The count is
! recorded for diagnostics so the
! user can verify that multiple resonances were present and handled.
! edited by Sean Brennan
!
	IF(NI_RAY(LS) .GT. 1 .AND. INIT .AND. .NOT. DIAG_PRINTED)THEN
	  NRES=0
	  DO I=1,NI_RAY(LS)-1
	    TA2=1.0_LDP+SIGMA_RAY(I)*(Z(I,LS)/R_RAY(I,LS))**2
	    TB2=1.0_LDP+SIGMA_RAY(I+1)*(Z(I+1,LS)/R_RAY(I+1,LS))**2
	    IF(TA2*TB2 .LE. 0.0_LDP)NRES=NRES+1
	  END DO
	  IF(NRES .GT. 1)N_RAYS_MULTI=N_RAYS_MULTI+1
	  IF(NRES .GT. NRES_MAX)NRES_MAX=NRES
	  IF(NRES_MIN .EQ. 0 .OR. NRES .LT. NRES_MIN)NRES_MIN=NRES
	END IF
!
! Half-point GAMH for the DIFFERENCE solution method.
!
! We use the TRUE SIGMA_RAY (no -0.999 clamp) so the derivative reflects the
! real compression gradient. GAMH is computed directly from SIGMA_RAY at
! the half-point and then clamped to non-negative (IF GAMH<0: GAMH=-GAMH)
! so the resulting DTAU increments stay non-negative. GAM_MAG is not used
! here; GAMH has its own absolute-value clamp.
!
	IF(SOLUTION_METHOD .EQ. 'DIFFERENCE')THEN
	  DO I=1,NI_RAY(LS)-1
	    MU=(Z(I,LS)+Z(I+1,LS))/(R_RAY(I,LS)+R_RAY(I+1,LS))
	    T1=SIGMA_RAY(I)
	    T2=SIGMA_RAY(I+1)
	    GAMH(I,LS)=(V_RAY(I+1)+V_RAY(I))*3.33564E-06_LDP*
	1                   (  1.0_LDP+0.5_LDP*(MU**2)*
	1                   (T1+T2)  )/
	1                   (R_RAY(I,LS)+R_RAY(I+1,LS))
!
!	    Enforce non-negative |GAMH| magnitude for the optical-depth
!	    increment while preserving the sign for directionality.
!
	    IF(GAMH(I,LS) .LT. 0.0_LDP)GAMH(I,LS)=-GAMH(I,LS)
	  END DO
	  GAMH(NI,LS)=0.0_LDP
	END IF
!
	END DO		!LS Loop
!
! Print multi-root resonance summary (once per run) and mark diagnostics done.
!
! edited by Sean Brennan
	IF(INIT .AND. .NOT. DIAG_PRINTED)THEN
!
!	    Knop et al. 2009 diagnostics: sigma and chi_hat statistics.
!	    chi_hat = chi + |GAM|/dLOG_NU is always positive by construction.
!	    sigma values are the unclamped SIGMA_TRUE_IN from the hydro model.
!
! edited by Sean Brennan
	  T1=MINVAL(SIGMA_TRUE_IN(1:ND))
	  T2=MAXVAL(SIGMA_TRUE_IN(1:ND))
	  NSIG_NEG=0
	  NSIG_NEG1=0
	  DO I=1,ND
	    IF(SIGMA_TRUE_IN(I) .LT. 0.0_LDP)NSIG_NEG=NSIG_NEG+1
	    IF(SIGMA_TRUE_IN(I) .LT. -1.0_LDP)NSIG_NEG1=NSIG_NEG1+1
	  END DO
	  WRITE(LUER,'(A)')'FG_J_CMF_NONMONO_V1: non-monotonic formal solver'
	  IF(N_RAYS_MULTI .GT. 0)THEN
	    CALL ILF_KVB(LUER,' MULTI-ROOT:',3,
	1     (/'rays        ','min turn pts','max turn pts'/),
	2     (/ILF_VI(N_RAYS_MULTI),ILF_VI(NRES_MIN),
	3     ILF_VI(NRES_MAX)/))
	  ELSE
	    WRITE(LUER,'(A)')'    no multi-root resonances detected'
	  END IF
	  WRITE(LUER,'(A,ES12.4,A,ES12.4)')
	1     '    sigma_min=',T1,'  sigma_max=',T2
	  WRITE(LUER,'(A,I6,A,I6)')
	1     '    N(sigma<0)=',NSIG_NEG,'  N(sigma<-1)=',NSIG_NEG1
	  WRITE(LUER,'(A)')
	1     '    chi_hat = chi + |GAM|/dLOG_NU (Knop Paper I Eq 7)'
	  WRITE(LUER,'(A)')
	1     '    signed Q = (GAM/dLOG_NU)/chi_hat in S_hat (Eq 9)'
	  WRITE(LUER,'(A)')
	1     '    no S_tilde (nu-form 3a_nu*I dropped by CMFGEN convention)'
	  WRITE(LUER,'(A)')
	1     '    upwind: I_PREV (GAM>=0) / I_NEXT (GAM<0, lagged GS)'
	  DIAG_PRINTED=.TRUE.
	END IF
!
! edited by Sean Brennan
! Determine maximum ray index having I points. Used in the
! vector section of the DIFFERENCE approach.
!
	  DO I=1,NRAY_MAX
	    DO LS=1,NP
	      IF(NI_RAY(LS) .GE. I)MAX_LS(I)=LS
	    END DO
	  END DO
!
	ELSE IF(NEW_FREQ)THEN
	  FREQ_IDX_ITER=FREQ_IDX_ITER+1
          IF(SOLUTION_METHOD .EQ. 'DIFFERENCE')THEN
	    OLDCHI(1:NP)=OLDCHI_STORE(1:NP)
	    AV_PREV(:,:)=AV_STORE(:,:)
	    CV_PREV(:,:)=CV_STORE(:,:)
	  ELSE IF(SOLUTION_METHOD .EQ. 'INTEGRAL')THEN
	    IF(.NOT. FREEZE_I_PREV)THEN
	      I_P_PREV(:,:)=I_P_STORE(:,:)
	      I_M_PREV(:,:)=I_M_STORE(:,:)
	    END IF
	  END IF
	  IF(FREQ .GE. PREVIOUS_FREQ)THEN
	    WRITE(ERROR_LU(),*)'Error in FG_J_CMF_NONMONO_V1'
	    WRITE(ERROR_LU(),*)'Frequencies must be monotonically decreasng'
	    STOP
	  END IF
	ELSE IF(FREQ .NE. PREVIOUS_FREQ)THEN
	   WRITE(ERROR_LU(),*)'Error in FG_J_CMF_NONMONO_V1'
	   WRITE(ERROR_LU(),*)
	1      'Frequencies must not change if NEW_FREQ=.FALSE.'
	   STOP
	END IF
	PREVIOUS_FREQ=FREQ
!
! 
!
	CALL TUNE(1,'FG_BIG_SEC')
!
! Compute CHI_EXT, and ETA_EXT. CHI_EXT could be saved, as it doesn't change
! during the iteration procedure. ETA does however change (since it depends
! of J) and thus ETA_EXT must be re-computed on each entry.
!
! The first checks whether we may have negative line opacities due
! to stimulated emission. In such a case we simply assume an 1/r^2
! extrapolation.
!
! We also interpolate in ESEC, since ESEC (in the absence of negative
! absorption) provides a lower bound to the opacity. NB: When CHI is much
! larger then ESEC its variation with r dominates, and it is possible to
! extrapolate CHI below ESEC.
!
	CALL TUNE(1,'FG_CHI_BEG')
	IF(ND_ADD .NE. 0)THEN
	  IF(CHI(IDMIN) .LE. ESEC(IDMIN) .OR. CHI(IDMAX) .LE. ESEC(IDMAX))THEN
	    ESEC_POW=LOG(ESEC(IDMAX)/ESEC(IDMIN))/LOG(R(IDMIN)/R(IDMAX))
	    IF(ESEC_POW .LT. 2.0_LDP)ESEC_POW=2.0_LDP
	    DO I=1,ND_ADD
	      CHI_EXT(I)=CHI(IDMIN)*(R(IDMIN)/R_EXT(I))**ESEC_POW
	      dCHIdR(I)= -ESEC_POW*CHI_EXT(I)/R_EXT(I)
	    END DO
	  ELSE
	    ALPHA=LOG( (CHI(IDMAX)-ESEC(IDMAX)) / (CHI(IDMIN)-ESEC(IDMIN)) )
	1          /LOG(R(IDMIN)/R(IDMAX))
	    IF(ALPHA .LT. 2.0_LDP)ALPHA=2.0_LDP
	    ESEC_POW=LOG(ESEC(IDMAX)/ESEC(IDMIN))/LOG(R(IDMIN)/R(IDMAX))
	    IF(ESEC_POW .LT. 2.0_LDP)ESEC_POW=2.0_LDP
   	    DO I=1,ND_ADD
	      T1=(CHI(IDMIN)-ESEC(IDMIN))*(R(IDMIN)/R_EXT(I))**ALPHA
	      T2=ESEC(IDMIN)*(R(IDMIN)/R_EXT(I))**ESEC_POW
	      CHI_EXT(I)=T1+T2
	      dCHIdR(I)=(-ALPHA*T1-ESEC_POW*T2)/R_EXT(I)
	    END DO
	  END IF
	  DO I=ND_ADD+1,ND_EXT
	    CHI_EXT(I)=CHI(I-ND_ADD)
	  END DO
!
! We limit alpha to 3.5 to avoid excess envelope emission. If alpha were
! 3 we would get a logarithmic flux divergence as we increase the volume.
!
	  ALPHA=LOG(ETA(IDMAX)/ETA(IDMIN))/LOG(R(IDMIN)/R(IDMAX))
	  IF(ALPHA .LT. 3.5_LDP)ALPHA=3.5_LDP
	  DO I=1,ND_ADD
	    ETA_EXT(I)=ETA(IDMIN)*(R(IDMIN)/R_EXT(I))**ALPHA
	    IF(ETA_EXT(I) .LE. 1.0E-280_LDP)ETA_EXT(I)=1.0E-280_LDP
	  END DO
	  DO I=ND_ADD+1,ND_EXT
	    ETA_EXT(I)=ETA(I-ND_ADD)
	  END DO
	ELSE
	  CHI_EXT(1:ND)=CHI(1:ND)		!NB: In this can ND=ND_EXT
	  ETA_EXT(1:ND)=ETA(1:ND)
	END IF
!
	LOG_CHI_EXT(1:ND_EXT)=LOG(CHI_EXT(1:ND_EXT))
	CALL MON_INT_FUNS_V2(CHI_COEF,LOG_CHI_EXT,LOG_R_EXT,ND_EXT)
	LOG_ETA_EXT(1:ND_EXT)=LOG(ETA_EXT(1:ND_EXT))
	CALL MON_INT_FUNS_V2(ETA_COEF,LOG_ETA_EXT,LOG_R_EXT,ND_EXT)
	CALL TUNE(2,'FG_CHI_BEG')
!
! Per-ray Knop refresh: capture this frequency's sweep inputs.
! FREQ_IDX_ITER is 0 during the first frequency of the sweep (the
! INIT branch resets it and skips the NEW_FREQ increment), so during
! frequency k it equals k-1 and the lagged I_NEXT store holds
! frequency s+1 in slot s. The KN_* capture arrays instead use
! slot s = frequency s (LK=FREQ_IDX_ITER+1), the convention the
! refresh worker iterates over; the shift back to the lagged-store
! layout happens only inside SEED_FLD/WRITE_STORE. The
! sign-dependent dLOG_NU columns give expanding cells the backward
! spacing ln(nu_{k-1}/nu_k) = dLOG_NU and compressing cells the
! forward spacing ln(nu_k/nu_{k+1}); FG_NU_NEXT is nu(k+1) set by
! SET_FG_NU_NEXT before each call. KN_STORE_READY is armed once
! the last frequency of the sweep is captured.
!
	  IF(ALLOCATED(KN_CHI_EXT))THEN
	    LK=FREQ_IDX_ITER+1
	    IF(LK .GE. 1 .AND. LK .LE. KN_NCF)THEN
!
! KN_FREEZE_COEF (diagnostic): once the first complete coefficient
! snapshot is captured, hold KN_CHI_EXT/KN_ETA_EXT fixed so every
! refresh rebuilds identical KN_CHI_COEF/KN_ETA_COEF. The frequency/
! spacing captures below are geometry, not matter state, and stay
! live so KN_STORE_READY and the refresh indexing are unaffected.
!
	      IF(.NOT. KN_COEF_FROZEN)THEN
	        KN_CHI_EXT(1:ND_EXT,LK)=CHI_EXT(1:ND_EXT)
	        KN_ETA_EXT(1:ND_EXT,LK)=ETA_EXT(1:ND_EXT)
	      END IF
	      KN_FREQ(LK)=FREQ
	      KN_DLN_P(LK)=dLOG_NU
	      IF(FG_NU_NEXT .GT. 0.0_LDP .AND.
	1         FG_NU_NEXT .LT. FREQ)THEN
	        KN_DLN_N(LK)=LOG(FREQ/FG_NU_NEXT)
	      ELSE
	        KN_DLN_N(LK)=dLOG_NU
	      END IF
	      KN_DBB(LK)=DBB
	      KN_IC(LK)=IC
	      IF(LK .EQ. KN_NCF)THEN
	        KN_STORE_READY=.TRUE.
	        IF(KN_FREEZE_COEF .AND. .NOT. KN_COEF_FROZEN)THEN
	          KN_COEF_FROZEN=.TRUE.
!
! Fingerprint the raw snapshots at the arm event: every slot
! 1..KN_NCF was captured this pass, so the sums are complete and
! deterministic. The refresh compares its rebuilt-coefficient
! sums against the first armed refresh to prove the freeze held.
!
	          KN_COEF_FP(1)=SUM(DBLE(KN_CHI_EXT(1:ND_EXT,1:KN_NCF)))
	          KN_COEF_FP(2)=SUM(DBLE(KN_ETA_EXT(1:ND_EXT,1:KN_NCF)))
	          KN_COEF_FP_N=0
	          KN_COEF_FP_DRIFT=0.0_LDP
	        END IF
	      END IF
	    END IF
	  END IF
!
	JPLUS_IB=0.0_LDP; HPLUS_IB=0.0_LDP; KPLUS_IB=0.0_LDP; NPLUS_IB=0.0_LDP
	JMIN_IB=0.0_LDP;  HMIN_IB=0.0_LDP; KMIN_IB=0.0_LDP;   NMIN_IB=0.0_LDP
	JPLUS_OB=0.0_LDP;  HPLUS_OB=0.0_LDP; KPLUS_OB=0.0_LDP; NPLUS_OB=0.0_LDP
	JMIN_OB=0.0_LDP;   HMIN_OB=0.0_LDP;  KMIN_OB=0.0_LDP;  NMIN_OB=0.0_LDP
!
! 
!***************************************************************************
!***************************************************************************
!
	IF(SOLUTION_METHOD .EQ. 'DIFFERENCE')THEN
!
! Zero AV and CV matrices.
!
	  AV(:,:)=0.0_LDP
	  CV(:,:)=0.0_LDP
!
!	  CALL TUNE(1,'LS_LOOP')
!
	  DO LS=1,NP
	    NI=NI_RAY(LS)
!
! NB: dCHIdR = LOG(CHI)/LOG(R) * CHI/R
!
	    DO I=1,NI_RAY(LS)
	      K=RAY_PNT(I,LS)
	      IF(R_RAY(I,LS) .EQ. R_EXT(K))THEN
	        CHI_RAY(I)=CHI_EXT(K)
	        ETA_RAY(I)=ETA_EXT(K)
	        dCHIdR_RAY(I)=CHI_COEF(K,3)*CHI_RAY(I)/R_RAY(I,LS)
	      ELSE
	        T1=LOG(R_RAY(I,LS)/R_EXT(K))
	        T2=((CHI_COEF(K,1)*T1+CHI_COEF(K,2))*T1+CHI_COEF(K,3))*T1+CHI_COEF(K,4)
	        CHI_RAY(I)=EXP(T2)
	        T2=((ETA_COEF(K,1)*T1+ETA_COEF(K,2))*T1+ETA_COEF(K,3))*T1+ETA_COEF(K,4)
	        ETA_RAY(I)=EXP(T2)
	        T2=(3.0_LDP*CHI_COEF(K,1)*T1+2.0_LDP*CHI_COEF(K,2))*T1+CHI_COEF(K,3)
	        dCHIdR_RAY(I)=T2*CHI_RAY(I)/R_RAY(I,LS)
	       END IF
	     END DO
!
	    SOURCE_RAY(1:NI)=ETA_RAY(1:NI)/CHI_RAY(1:NI)
!
! Even in the THK case we assume that the intensity incident on the
! outer boundary is zero. In THK case we effectively get IBOUND not
! equal zero at the model atmosphere boundary as a consequence of the
! extension.
!
	    IBOUND(LS)=0.0_LDP
!
! 
! By setting PF(1)=0 when evaluating SOURCE we ensure a pure continuum
! calculation for the first frequency.
!
	    IF(INIT)THEN
	      DO I=1,NI
	        Q(I)=0.0_LDP
	        QH(I)=0.0_LDP
	      END DO
	      OLDCHI(LS)=CHI_RAY(NI)
	    ELSE IF(NEW_FREQ)THEN
	      DO I=1,NI-1
	        IF(CHI_RAY(I) .LT. 1.0E-30_LDP)CHI_RAY(I)=1.0E-30_LDP
	        QH(I)=GAMH(I,LS)*2.0_LDP/((CHI_RAY(I)+CHI_RAY(I+1))*dLOG_NU)
	        Q(I)=GAM(I,LS)/(CHI_RAY(I)*dLOG_NU)
	      END DO
	      QH(NI)=0.0_LDP
	      IF(CHI_RAY(NI) .LT. 1.0E-30_LDP)CHI_RAY(NI)=1.0E-30_LDP
	      Q(NI)=GAM(NI,LS)/(CHI_RAY(NI)*dLOG_NU)
	    END IF
!
	    IF(LS .LE. NC)THEN
	      OLDCHI_STORE(LS)=CHI_RAY(NI)
	      DIF_OR_ZF=.FALSE.
	      IF(INNER_BND_METH .EQ. 'DIFFUSION')THEN
	        T1=0.0_LDP
	        IF(.NOT. INIT)T1=GAM(NI,LS)/(CHI_RAY(NI)*dLOG_NU)	     !Q(NI)
	        DBC=DBB*SQRT(R(ND)*R(ND)-P(LS)*P(LS))/R(ND)/CHI_RAY(NI)
	1            *(1.0_LDP+T1*(1.0_LDP-CHI_RAY(NI)/OLDCHI(LS)))
	        DIF_OR_ZF=.TRUE.
	      ELSE IF(INNER_BND_METH .EQ. 'PNT_SRCE')THEN
	        DIF_OR_ZF=.TRUE.
	        DBC=0.0_LDP
	        IF(NC .LE. NC_PNT_SRCE)DBC=IC
	      ELSE IF(INNER_BND_METH .EQ. 'ZERO_FLUX')THEN
	        DIF_OR_ZF=.TRUE.
	        DBC=0.0_LDP
	      END IF
	    END IF
!
	    IF(NEW_FREQ)THEN
!
! Compute the optical depth increments. This code is from TAU, and NORDTAU. We
! check that the Euler-Mauclarin correction is not too large. This is mainly
! done to prevent negative optical depths. The check is not necessary when
! we re using monotonic interpolation.
!
	      IF(METHOD .EQ. 'ZERO')THEN
	        DO I=1,NI-1
	          dZ=Z(I,LS)-Z(I+1,LS)
	          DTAU(I,LS)=0.5_LDP*(CHI_RAY(I)+CHI_RAY(I+1))*dZ
	        END DO
	      ELSE IF(INSERT .OR. METHOD(4:6) .EQ. 'MON')THEN
	        DO I=1,NI-1
	          dZ=Z(I,LS)-Z(I+1,LS)
	          DTAU(I,LS)=0.5_LDP*dZ*( CHI_RAY(I)+CHI_RAY(I+1) +
	1            dZ*( dCHIdR_RAY(I+1)*Z(I+1,LS)/R_RAY(I+1,LS) -
	1            dCHIdR_RAY(I)*Z(I,LS)/R_RAY(I,LS) )/6.0_LDP )
	        END DO
	      ELSE
	        DO I=1,NI-1
	          dZ=Z(I,LS)-Z(I+1,LS)
	          DTAU(I,LS)=0.5_LDP*dZ*( CHI_RAY(I)+CHI_RAY(I+1) +
	1            dZ*( dCHIdR_RAY(I+1)*Z(I+1,LS)/R_RAY(I+1,LS) -
	1            dCHIdR_RAY(I)*Z(I,LS)/R_RAY(I,LS) )/6.0_LDP )
	          IF( CHI_RAY(I) .LT. CHI_RAY(I+1) )THEN
	            DTAU(I,LS)=MAX(CHI_RAY(I)*dZ,DTAU(I,LS))
	            DTAU(I,LS)=MIN(CHI_RAY(I+1)*dZ,DTAU(I,LS))
	          ELSE
	            DTAU(I,LS)=MIN(CHI_RAY(I)*dZ,DTAU(I,LS))
	            DTAU(I,LS)=MAX(CHI_RAY(I+1)*dZ,DTAU(I,LS))
	          END IF
	       END DO
	      END IF
!
	      CALL TUVGHD_RH(TA(1,LS),TB(1,LS),TC(1,LS),
	1            U,VB,VC,GB(1,LS),H(1,LS),XM,
	1            Q,QH,DTAU(1,LS),SOURCE_RAY,DIF_OR_ZF,DBC,IC,LS,NC,NI)
	      XM(1)=-IBOUND(LS)
!
! Update PAR_AV matrix. U, VC, VC, AV_PREV, and CV_PREV do not change on
! successive calls with the same frequency. Thus PAR_AV can be used on
! successive calls with the same frequency.
!
	      PAR_AV(1,LS)=U(1)*AV_PREV(1,LS)
	      DO I=2,NI-1
	         PAR_AV(I,LS)=U(I)*AV_PREV(I,LS)-
	1             (VB(I)*CV_PREV(I-1,LS)+VC(I)*CV_PREV(I,LS))
	      END DO
	      PAR_AV(NI,LS)=U(NI)*AV_PREV(NI,LS)-VB(NI)*CV_PREV(NI-1,LS)
!
	      TC(NI,LS)=0.0_LDP				!As used.
	      DIV(1)=1.0_LDP/(TC(1,LS)+TB(1,LS))
	      TC(1,LS)=TC(1,LS)*DIV(1)
	      TB(1,LS)=TB(1,LS)*DIV(1)
	      DO I=2,NI
	        DIV(I)=1.0_LDP/(TA(I,LS)*TB(I-1,LS)+TB(I,LS)+TC(I,LS))
	        TB(I,LS)=(TA(I,LS)*TB(I-1,LS)+TB(I,LS))*DIV(I)
	        TC(I,LS)=TC(I,LS)*DIV(I)
	      END DO
	      TB(1:NI,LS)=DIV(1:NI)
	    ELSE
!
	      XM(1)=0.0_LDP
	      DO I=2,NI-1
	        XM(I)=-0.5_LDP*SOURCE_RAY(I)*(DTAU(I-1,LS)+DTAU(I,LS))
	      END DO
!
	      IF(LS .GT. NC)THEN
	        XM(NI)=0.5_LDP*DTAU(NI-1,LS)*SOURCE_RAY(NI)
	      ELSE IF(INNER_BND_METH .EQ. 'DIFFUSION')THEN
	        XM(NI)=DBC
	      ELSE IF(INNER_BND_METH .EQ. 'PNT_SRCE')THEN
	        XM(NI)=DBC
	      ELSE IF(INNER_BND_METH .EQ. 'ZERO_FLUX')THEN
	        XM(NI)=0.0_LDP
	      ELSE IF(INNER_BND_METH .EQ. 'SCHUSTER')THEN
	        XM(NI)=IC
	     END IF
!
	    END IF
!
! Update AV matrix.
!
	    DO I=1,NI
	      AV(I,LS)=XM(I)+PAR_AV(I,LS)
	    END DO
!
	  END DO				!LS
!
! 
!
! Solve for the radiation field along ray for this frequency.
!
	  IF(VECTOR_MACHINE)THEN
!
! This section is for a VECTOR machine. Loop over inner index is outer
! loop to remove a dependency. This is inefficient on scaler machines
! as array is not accessed sequentially.
!
!
! Forward substitution.
!
	    AV(1,1:NP)=AV(1,1:NP)*TB(1,1:NP)
	    DO I=2,NRAY_MAX
	      DO LS=1,MAX_LS(I)
	        IF(I .LE. NI_RAY(LS))
	1           AV(I,LS)=(AV(I,LS)+TA(I,LS)*AV(I-1,LS))*TB(I,LS)
	      END DO
	    END DO
C
C Backward substitution.
C
	    DO LS=1,NP
	      AV(NI_RAY(LS),LS)=-AV(NI_RAY(LS),LS)
	    END DO
	    DO I=NRAY_MAX,1,-1
	      DO LS=1,MAX_LS(I)
	        IF(I .LT. NI_RAY(LS))
	1          AV(I,LS)=TC(I,LS)*AV(I+1,LS)-AV(I,LS)
	      END DO
	    END DO
	  ELSE
C
C This section of code is for a scaler machine where the dependence
C on a previous computation does not matter. More efficient than previous
C code as array is accessed in correct manner.
C
C Forward substitution.
C
	    DO LS=1,NP
	      AV(1,LS)=AV(1,LS)*TB(1,LS)
	      DO I=2,NI_RAY(LS)
	        AV(I,LS)=(AV(I,LS)+TA(I,LS)*AV(I-1,LS))*TB(I,LS)
	      END DO
	    END DO
C
C Backward substitution.
C
	    DO LS=1,NP
	      AV(NI_RAY(LS),LS)=-AV(NI_RAY(LS),LS)
	      DO I=NI_RAY(LS)-1,1,-1
	        AV(I,LS)=TC(I,LS)*AV(I+1,LS)-AV(I,LS)
	      END DO
	    END DO
	  END IF
!	  CALL TUNE(2,'LS_LOOP')
!
!
!
! Verify validity of AV values. If these go negative, we set them +ve
! but a factor of 10 smaller. We also ensure that the AV are not
! extremely close to zero by comparing with neighboring AV values.
! The CV (fluxes) are computed using the revised values.
!
	  DO LS=1,NP
	   NI=NI_RAY(LS)
!
	    K=2
	    DO I=1,NI
	      T1=1.0E-08_LDP*ABS(AV(K,LS))
	      IF(AV(I,LS) .LE. T1)THEN
	        AV(I,LS)=MAX(0.01_LDP*ABS(AV(I,LS)),T1)
	        NEG_AV_VALUE=.TRUE.
	      ELSE
	        K=K+1
	      END IF
	      IF(I .EQ. 1)K=1
	    END DO
!
! Update C vector (i.e. flux variable).
!
	    DO I=1,NI_RAY(LS)-1
	      CV(I,LS)=GB(I,LS)*(AV(I,LS)-AV(I+1,LS))+H(I,LS)*CV_PREV(I,LS)
	    END DO
!
! Note that V=AV(1)-IBOUND.
!
	    IF(ND_ADD .EQ. 0)THEN
	      CV_BOUND(LS)=AV(1,LS)-IBOUND(LS)
	    ELSE IF(LS .EQ. NP)THEN
	      CV_BOUND(LS)=0.0_LDP
	    ELSE
!
! J_PNT(1,LS)=1 is the common case -- R(1) sits on the outermost ray
! point -- so the unbounded average below read CV(0,LS), an
! out-of-bounds element that silently skewed every boundary moment
! under THK_CONT. CV is only filled on intervals 1:NI_RAY-1, so the
! interpolation falls back to the nearest valid interval at both ends.
!
	      K=J_PNT(1,LS)
	      IF(K .LT. 1 .OR. K .GT. NI_RAY(LS))THEN
	        WRITE(LUER,*)'Invalid outer J_PNT:',LS,K,NI_RAY(LS)
	        STOP
	      END IF
	      IF(K .LE. 1)THEN
	        CV_BOUND(LS)=CV(1,LS)
	      ELSE IF(K .GE. NI_RAY(LS)-1)THEN
	        CV_BOUND(LS)=CV(NI_RAY(LS)-1,LS)
	      ELSE
	        CV_BOUND(LS)=0.5_LDP*(CV(K-1,LS)+CV(K+1,LS))
	      END IF
	    END IF
	    I_M_IN_BND(LS)=AV(NI,LS)-(AV(NI,LS)-AV(NI-1,LS))/DTAU(NI-1,LS)
	  END DO
!
	  AV_STORE(:,:)=AV(:,:)
	  CV_STORE(:,:)=CV(:,:)
!
	END IF			!Solution method
!
!************************************************************************
!************************************************************************
!
	CALL TUNE(1,'FG_SOL_INT')
	IF(SOLUTION_METHOD .EQ. 'INTEGRAL')THEN
!
! Forward logarithmic spacing ln(nu_k/nu_{k+1}) for the compressing
! upwind coupling: a per-frequency scalar, hoisted out of the ray
! loops where it was re-evaluated per point (3 LOG calls per
! compressing ray point). FG_NU_NEXT is set per call by
! SET_FG_NU_NEXT; falls back to dLOG_NU when unavailable.
!
	DLN_N_SAV=dLOG_NU
	IF(FG_NU_NEXT .GT. 0.0_LDP .AND. FG_NU_NEXT .LT. FREQ)
	1   DLN_N_SAV=LOG(FREQ/FG_NU_NEXT)
!
! Enter loop to perform integration along each ray.
!
!$OMP PARALLEL DO SCHEDULE(DYNAMIC)
!$OMP1 PRIVATE(SOURCE_PRIME,SOURCE_RAY,CHI_RAY,ETA_RAY,dCHIdR_RAY,Q,
!$OMP& EE,E0,E1,E2,E3,S,dS,T1,T2,T1_DTAU,I_CORE,dZ,NI,I,K,K2,KC,
!$OMP& KC1,KC2,W_INEXT,INEXT_V,DLN_C,NM_RAY,DLN_RAY,J)
!
	  DO LS=1,NP
!
	    FG_NOSLOT_RAY(LS)=0
	    IF(NI_RAY(LS) .EQ. 1)THEN
	      I_P(1,LS)=0.0_LDP
	      I_M(1,LS)=0.0_LDP
	      NI=1
	      GOTO 1000
	    END IF
!
! NB: dCHIdR = LOG(CHI)/LOG(R) * CHI/R
!
!	    CALL TUNE(1,'FG_CHI_Q')
	    NI=NI_RAY(LS)
	    DO I=1,NI_RAY(LS)
	      K=RAY_PNT(I,LS)
	      IF(R_RAY(I,LS) .EQ. R_EXT(K))THEN
	        CHI_RAY(I)=CHI_EXT(K)
	        ETA_RAY(I)=ETA_EXT(K)
	        dCHIdR_RAY(I)=CHI_COEF(K,3)*CHI_RAY(I)/R_RAY(I,LS)
	      ELSE
	        T1=LOG(R_RAY(I,LS)/R_EXT(K))
	        T2=((CHI_COEF(K,1)*T1+CHI_COEF(K,2))*T1+CHI_COEF(K,3))*T1+CHI_COEF(K,4)
	        CHI_RAY(I)=EXP(T2)
	        T2=((ETA_COEF(K,1)*T1+ETA_COEF(K,2))*T1+ETA_COEF(K,3))*T1+ETA_COEF(K,4)
	        ETA_RAY(I)=EXP(T2)
	        T2=(3.0_LDP*CHI_COEF(K,1)*T1+2.0_LDP*CHI_COEF(K,2))*T1+CHI_COEF(K,3)
	        dCHIdR_RAY(I)=T2*CHI_RAY(I)/R_RAY(I,LS)
	      END IF
	    END DO
!
! By setting PF(1)=0 when evaluating SOURCE we ensure a pure continuum
! calculation for the first frequency.
!
!        Knop, Hauschildt & Baron 2009 formalism:
!          Paper I: A&A 496, 295-298 (arXiv:0902.1876)
!          Paper II: A&A 501, 813-820 (arXiv:0909.4264)
!        The wavelength boundary-value problem and the sign-dependent
!        local upwind discretisation originate in
!          Baron & Hauschildt 2004, A&A 427, 987-1000
!          (arXiv:astro-ph/0408212)
!        which Paper II itself calls "Paper I"; throughout this file
!        Paper I/II always means the two Knop et al. 2009 papers above.
!
!        The scheme is the fully implicit xi=1 member of the
!        Hauschildt & Baron (2004) xi-mixed discretisation: Paper I
!        found xi=1 required for alternating velocity fields.
!
!        CMFGEN uses the FREQUENCY (log-nu) comoving-frame formulation.
!        The transfer equation along a ray is:
!
!          dI/ds = eta - chi*I + GAM * dI/d(ln nu)
!
!        where GAM = (V/R)*(1 + SIGMA*MU^2) is the signed comoving-frame
!        frequency gradient (V in km/s, R in cm, 3.33564E-06 converts
!        to cgs). The frequency derivative is discretised as:
!
!          GAM * (I_upwind - I_local) / dLOG_NU
!
!        Splitting into implicit (opacity) and explicit (source) parts:
!
!          chi_hat = chi + |GAM|/dLOG_NU (generalized opacity, always > 0)
!          Q = (GAM/dLOG_NU) / chi_hat (dimensionless, SIGNED)
!          S' = eta/chi_hat + Q * I_upwind
!
!        so the transfer equation becomes dI/dtau_hat = I - S',
!        with tau_hat = chi_hat * dz. chi_hat absorbs the IMPLICIT
!        part of the coupling (the I_local term), while Q*I_upwind
!        handles the EXPLICIT part (coupling to the upwind frequency).
!
!        IMPORTANT: Knop's Paper I is written in the WAVELENGTH
!        formulation where the transfer equation has an additional
!        explicit 4*a*I term (a = V/(cR)) from spherical divergence:
!          dI/ds = eta - chi*I - 4*a*I - a * d(lambda*I)/d(lambda)
!        In that formulation, removing 4*a from the opacity requires
!        adding it back as an explicit source S_tilde = 4*a*I/chi_hat
!        (Paper I Eq 10).
!
!        Status of the 4*a*I term in the frequency formulation:
!        Knop's 4*a_lambda*I is the intensity-proportional part of the
!        comoving-frequency coupling exposed by the d(lambda*I)/d(lambda)
!        split. It does NOT vanish for I_nu -- only the invariant
!        intensity I_nu/nu^3 (Chen et al. 2007, Eq 10) is free of a
!        proportional term. The exact O(v/c) ray equation for I_nu is
!          dI/ds = eta - chi*I - a_nu*(dI/d(ln nu) - 3*I )
!        with a_nu = d(ln nu)/ds = -a_lambda. Written Knop-style the
!        same coupling is +4*a_nu*I - a_nu*d(nu*I)/dnu; for the
!        dI/d(ln nu) split used here the nu-form '4aI' coefficient is 3.
!
!        CMFGEN's convention drops it on the ray: the equation solved
!        here and in stock FG_J_CMF_V13 is
!          dI/ds = eta - chi*I + GAM * dI/d(ln nu)
!        with GAM = (V/cR)(1 + SIGMA*mu^2) the signed O(v/c)
!        frequency-drift coefficient. This is the inherited CMFGEN
!        truncation, not an omission introduced by this routine; for
!        GAM > 0 this file reduces to V13 exactly. At the moment level
!        the dilution physics enters through the advection terms of
!        MOM_J_DDT ((1/c r^3) D(r^3 J)/Dt contains 3*v*J/(c r), the
!        exact sigma=0 counterpart) and through the relativistic
!        coefficient structure of MOM_JREL (the gamma^2*(sigma+1)-1
!        coefficients, the H-moment aberration term, and the
!        INCL_ADVEC_TERMS pieces folded into CHI_J). The
!        (1+SIGMA*K_ON_J) factors are the angular weight of the drift
!        coefficient (1+SIGMA*mu^2); they belong to the derivative
!        term, not to the proportional term.
!
!        The S_tilde removed on 07-Sep-2026 transplanted the lambda-form
!        4*a*I into this nu-form scheme: the literal '4' is specific to
!        the d(lambda*I)/d(lambda) split and the term double-counted
!        the retained drift coupling, so the removal was correct. If
!        exact Chen/Knop consistency is ever required, the term to add
!        is +3*a_nu*I with the same sign-aware split as the drift term
!        (absorption-side in expansion, source-side in compression);
!        it would change results vs stock V13 and is deliberately not
!        added here.
!        (Sean Brennan, 07-Sep-2026; justification expanded
!         09-Oct-2026 after external review)
!
!        In non-monotonic flows GAM can be negative. The Knop fix
!        (Paper I Eq 7) is to use |GAM| in the opacity (keeping it
!        positive) while retaining the SIGNED GAM in the source via Q.
!
!        For expanding flow (GAM > 0): chi_hat = chi + GAM/dLOG_NU,
!        Q > 0 -- identical to V13. Upwind frequency = previous (I_PREV).
!        For compressing flow (GAM < 0): chi_hat = chi + |GAM|/dLOG_NU
!        (larger than chi), Q < 0 (signed). Upwind frequency = NEXT
!        (I_NEXT), because the comoving frequency reverses direction.
!
!        The sign-dependent upwind is the KEY difference from V13:
!        compressing points couple to I_NEXT (the next lower frequency),
!        not I_PREV. Since CMFGEN sweeps frequencies in decreasing
!        order, I_NEXT is not yet computed in the current sweep. I_NEXT
!        therefore comes from the PREVIOUS great iteration, stored at
!        depth grid points (I_P_DEPTH_NEXT, I_M_DEPTH_NEXT) -- a
!        Gauss-Seidel lag across great iterations. This lagged coupling
!        is a CMFGEN adaptation; Paper II converges the same wavelength
!        boundary-value problem inside the formal solution with its
!        physically guided GS stepping (Sect. 3.2, Eqs 25-28), which
!        FG_KNOP_REFRESH_V1 implements as the post-sweep re-solve.
!
!        On the first great iteration, I_NEXT = 0, so compressing
!        points get S' = S (no coupling). This is the cold-start
!        approximation; subsequent iterations refine I_NEXT.
!
!        No Q-splitting or Q limiter is needed -- the implicit
!        absorption into chi_hat provides natural stability, and the
!        signed Q with correct upwind direction provides the correct
!        physics. An intensity floor (I >= 1.0E-30) is applied after
!        the short-characteristics integration to catch unphysical
!        negative/NaN overshoot from the explicit source term in
!        extreme compression zones.
!
!        GAM_MAG(I,LS) = |GAM(I,LS)| is already computed above.
! edited by Sean Brennan (07-Sep-2026)
!
!        Compressing cells (GAM<0) couple to the NEXT (redder)
!        frequency, so the frequency derivative spanning (k,k+1) must
!        use the forward spacing ln(nu_k/nu_{k+1}), not the backward
!        dLOG_NU = ln(nu_{k-1}/nu_k). At line edges the grid spacing
!        changes by ~10x and the wrong spacing mis-weights the Knop
!        coupling there. FG_NU_NEXT (nu_{k+1}) is set per call by
!        SET_FG_NU_NEXT; when unavailable the old dLOG_NU is used.
!        (Oct-2026 asymmetric-spacing fix)
!
!        Matched frequency offsets (VADAT DO_NONMONO_FREQ_MATCH):
!        the compressing upwind is rematched from the adjacent slot
!        to the slot containing the characteristic foot, n =
!        |GAM|*dZ/DLN bins along the ray, and the frequency
!        derivative spans the matched log range ln(nu_k/nu_{k+n}).
!        Defaults reproduce the pre-match stencil: slot +1 and the
!        forward spacing DLN_N_SAV. Set before the INIT split so the
!        bluest frequency can use the same stencil -- at INIT only
!        compressing cells consume it (expanding cells have no bluer
!        upwind and keep Q=0).
!
	      DO I=1,NI
	        NM_RAY(I)=1
	        DLN_RAY(I)=DLN_N_SAV
	      END DO
!        FREQ_IDX_ITER+1 < NCF_IN: the compressing upwind is the
!        redder slot, so the last real frequency has nothing to
!        rematch to (slot NCF_IN is the phantom).
!
	      IF(FG_FREQ_MATCH .AND. FREQ_IDX_ITER+1 .LT. NCF_IN .AND.
	1       DLN_N_SAV .GT. 0.0_LDP)THEN
	        DO I=1,NI
	          IF(GAM(I,LS) .LT. 0.0_LDP)THEN
	            IF(I .EQ. 1)THEN
	              T1=ABS(Z(1,LS)-Z(2,LS))
	            ELSE IF(I .EQ. NI)THEN
	              T1=ABS(Z(NI-1,LS)-Z(NI,LS))
	            ELSE
	              T1=0.5_LDP*(ABS(Z(I-1,LS)-Z(I,LS))+
	1            ABS(Z(I,LS)-Z(I+1,LS)))
	            END IF
	            T2=GAM_MAG(I,LS)*T1/DLN_N_SAV
!
! Cap K2 at the last REAL lagged-store slot. During frequency k the
! store index FREQ_IDX_ITER+K2 holds nu_{k+K2} (slot s = frequency
! s+1), so the largest usable offset is NCF_IN-FREQ_IDX_ITER-1: slot
! NCF_IN is a force-zeroed phantom beyond the last frequency.
! (Oct-2026 matched-span fix)
!
	            IF(T2 .GE. DBLE(NCF_IN-FREQ_IDX_ITER-1))THEN
	              K2=NCF_IN-FREQ_IDX_ITER-1
	            ELSE
!
! CEILING keeps the characteristic foot inside the matched
! stencil; NINT could round down and leave the residual
! extrapolating up to half a bin past the foot.
!
	              K2=MAX(1,CEILING(T2))
	            END IF
	            NM_RAY(I)=K2
	            DLN_RAY(I)=K2*DLN_N_SAV
!
! KN_FREQ is indexed by frequency (slot s = frequency s), while the
! lagged I_NEXT store is shifted by one (slot s = frequency s+1).
! The upwind read uses store slot FREQ_IDX_ITER+K2 = frequency
! k+K2, so the matched log span must close on KN_FREQ index
! FREQ_IDX_ITER+1+K2 -- the same bin MATCH_FREQ uses in the refresh
! worker (its NFM offset L+NNF in KN_ indexing). The previous
! FREQ_IDX_ITER+K2 index measured the span to nu_{k+K2-1}, so the
! in-sweep frequency derivative and the refresh operator disagreed
! by one bin. (Oct-2026 matched-span fix)
!
	            IF(ALLOCATED(KN_FREQ) .AND.
	1           FREQ_IDX_ITER+1+K2 .LE. NCF_IN)THEN
	              IF(KN_FREQ(FREQ_IDX_ITER+1+K2) .GT. 0.0_LDP .AND.
	1             KN_FREQ(FREQ_IDX_ITER+1+K2) .LT. FREQ)
	1           DLN_RAY(I)=
	1             LOG(FREQ/KN_FREQ(FREQ_IDX_ITER+1+K2))
	            END IF
	          END IF
	        END DO
	      END IF
!
	    IF(INIT)THEN
	      Q(1:NI)=0.0_LDP
!        INIT path: guard chi and eta against non-finite values from
!        interpolation. The .NOT.(|x| <= HUGE) test catches +Inf,
!        which the old x /= x and x < 1e-30 tests both missed.
! edited by Sean Brennan (04-Sep-2026)
	      DO I=1,NI
	        IF(.NOT.(ABS(CHI_RAY(I)) .LE. HUGE(CHI_RAY(I))) .OR.
	1          CHI_RAY(I) .LT. 1.0E-30_LDP)CHI_RAY(I)=1.0E-30_LDP
	        IF(.NOT.(ABS(ETA_RAY(I)) .LE. HUGE(ETA_RAY(I))))
	1          ETA_RAY(I)=0.0_LDP
	        IF(.NOT.(ABS(GAM(I,LS)) .LE. HUGE(GAM(I,LS))))
	1          GAM(I,LS)=0.0_LDP
	        IF(.NOT.(ABS(GAM_MAG(I,LS)) .LE. HUGE(GAM_MAG(I,LS))))
	1          GAM_MAG(I,LS)=0.0_LDP
	        IF(.NOT.(ABS(dGAMdR(I,LS)) .LE. HUGE(dGAMdR(I,LS))))
	1          dGAMdR(I,LS)=0.0_LDP
	      END DO
!
!        Compressing cells at the bluest frequency: the upwind bin is
!        the REDDER lagged slot (store slot 1 = frequency 2), which
!        exists -- only expanding cells have no upwind here (blue-edge
!        inflow is zero). Forcing Q=0 on compressing cells drops the
!        advective coupling at the band edge and leaves photons unable
!        to leave the bluest bin; apply the same chi_hat/Q treatment
!        as interior frequencies. On the first great iteration the
!        lagged store is zero, so the coupling acts as pure outflow --
!        the same cold-start approximation the interior bins use.
!        NM_RAY/DLN_RAY are set above the INIT split, so the update is
!        valid without the HAS_COMPRESSING store census.
!
!        KN_COUPLING_OK drops the coupling entirely where no donor
!        slot can exist (the mask-gap case of the no-slot source
!        branch); keeping only the implicit outflow there created a
!        sink the discretisation never wrote down.
!
	      DO I=1,NI
	        IF(GAM(I,LS) .LT. 0.0_LDP .AND.
	1          KN_COUPLING_OK(I,LS,NM_RAY(I),NCF_IN,ND))THEN
	          DLN_C=DLN_RAY(I)
	          IF(.NOT.(DLN_C .GT. 0.0_LDP))DLN_C=1.0E-30_LDP
	          T1=GAM_MAG(I,LS)/DLN_C
	          CHI_RAY(I)=CHI_RAY(I)+T1
	          dCHIdR_RAY(I)=dCHIdR_RAY(I)-dGAMdR(I,LS)/DLN_C
	        END IF
	      END DO
!        Post-update guards on the compressing increments: a cubic-
!        overshoot GAM<0 can drive chi_hat to +Inf (uncaught by the
!        entry test above) and leave DTAU infinite downstream.
	      DO I=1,NI
	        IF(.NOT.(ABS(CHI_RAY(I)) .LE. HUGE(CHI_RAY(I))) .OR.
	1          CHI_RAY(I) .LT. 1.0E-30_LDP)CHI_RAY(I)=1.0E-30_LDP
	        IF(.NOT.(ABS(dCHIdR_RAY(I)) .LE. HUGE(dCHIdR_RAY(I))))
	1          dCHIdR_RAY(I)=0.0_LDP
	      END DO
	      DO I=1,NI
	        IF(GAM(I,LS) .LT. 0.0_LDP)THEN
	          Q(I)=0.0_LDP
	          IF(KN_COUPLING_OK(I,LS,NM_RAY(I),NCF_IN,ND))THEN
	            DLN_C=DLN_RAY(I)
	            IF(.NOT.(DLN_C .GT. 0.0_LDP))DLN_C=1.0E-30_LDP
	            Q(I)=GAM(I,LS)/(DLN_C*CHI_RAY(I))
	          END IF
	        END IF
	      END DO
	      SOURCE_RAY(1:NI)=ETA_RAY(1:NI)/CHI_RAY(1:NI)
!        Final belt-and-suspenders guard, matching the ELSE branch.
	      DO I=1,NI
	        IF(.NOT.(ABS(Q(I)) .LE. HUGE(Q(I))))Q(I)=0.0_LDP
	        IF(.NOT.(ABS(SOURCE_RAY(I)) .LE. HUGE(SOURCE_RAY(I))))
	1          SOURCE_RAY(I)=0.0_LDP
	      END DO
	    ELSE
!        Generalized opacity: chi_hat = chi + |GAM|/dLOG_NU (always > 0)
!        NM_RAY/DLN_RAY are set above the INIT split.
! edited by Sean Brennan
!
	      DO I=1,NI
	        DLN_C=dLOG_NU
	        IF(GAM(I,LS) .LT. 0.0_LDP)DLN_C=DLN_RAY(I)
!
! DLN_C is a log-frequency spacing; a degenerate grid (duplicate
! frequencies) or an unseeded DLN_RAY slot can make it zero or
! negative, and 1/DLN_C would then poison chi_hat. Flooring it
! keeps chi_hat well above CHI_RAY -- locally opaque, the safe
! failure direction.
!
! KN_COUPLING_OK (audit 10-Nov-2026): a compressing point whose
! bracketing depths hold no lagged slot cannot supply the explicit
! upwind inflow, so the implicit outflow is dropped with it --
! both sides of the coupling or neither. Boundary points whose
! matched foot lands off-grid keep the outflow (KN_COUPLING_OK
! returns T there).
!
	        IF(.NOT.(DLN_C .GT. 0.0_LDP))DLN_C=1.0E-30_LDP
	        IF(KN_COUPLING_OK(I,LS,NM_RAY(I),NCF_IN,ND))THEN
	          Q(I)=GAM_MAG(I,LS)/DLN_C
	          CHI_RAY(I)=CHI_RAY(I)+Q(I)
	        END IF
	      END DO
!        Guard: ensure chi_hat is strictly positive to avoid 0/0 NaN.
!        At low-opacity boundary points both chi and |GAM| can vanish.
!
!        CRITICAL: The .LT. test alone does NOT catch NaN. In IEEE-754,
!        NaN .LT. x is always FALSE, so a NaN chi_hat would pass through
!        this guard, making Q, SOURCE_RAY, and DTAU all NaN.
!        The NaN then propagates into the SE rates and STEQ.
!        The .NOT.(|x| <= HUGE) test catches NaN and Inf.
!
! edited by Sean Brennan (04-Sep-2026)
	      DO I=1,NI
	        IF(.NOT. (ABS(CHI_RAY(I)) .LE. HUGE(CHI_RAY(I))) .OR.
	1          CHI_RAY(I) .LT. 1.0E-30_LDP)THEN
!
! Phase 2 first-occurrence diagnostic for chi_hat failure.
! Edited 30-Sep-2026: the test now runs BEFORE the clamp so the
! reported CHI_RAY is the raw failure -- the unconditional clamp
! previously sat above this branch and made it unreachable. The
! .NOT.(|x| <= HUGE) test also catches Inf, which x /= x misses.
!$OMP CRITICAL(FIRST_FAIL_CRIT)
                IF(.NOT. FIRST_FAIL_FOUND)THEN
                  FIRST_FAIL_FOUND=.TRUE.
                  FIRST_FAIL_TYPE=4
                  J=ERROR_LU()
                  WRITE(J,'(/,A)')' ================== PHASE 2: FIRST NUMERICAL FAILURE (chi_hat) ================='
                  WRITE(J,*)"Type: chi_hat NaN or < 1e-30 (before clamping)"
                  WRITE(J,"(A,I8)")"  Freq index: ",FREQ_IDX_ITER
                  WRITE(J,"(A,ES16.8)")"  Frequency: ",FREQ
                  WRITE(J,"(A,I6)")"  Ray (LS): ",LS
                  WRITE(J,"(A,I6)")"  Ray point (I): ",I
                  WRITE(J,"(A,ES16.8)")"  CHI_RAY (chi_hat, pre-clamp): ",CHI_RAY(I)
                  WRITE(J,"(A,ES16.8)")"  GAM: ",GAM(I,LS)
                  WRITE(J,"(A,ES16.8)")"  GAM_MAG: ",GAM_MAG(I,LS)
                  WRITE(J,"(A,ES16.8)")"  dLOG_NU: ",dLOG_NU
                  WRITE(J,"(A,ES16.8)")"  R_RAY: ",R_RAY(I,LS)
                  WRITE(J,"(A,ES16.8)")"  V_RAY: ",V_RAY(I)
                  WRITE(J,"(A,ES16.8)")"  SIGMA_RAY: ",SIGMA_RAY(I)
                  WRITE(J,"(A,ES16.8)")"  ETA_RAY: ",ETA_RAY(I)
                  WRITE(J,'(/,A)')' ========================== END PHASE 2 FIRST FAILURE =========================='
                END IF
!$OMP END CRITICAL(FIRST_FAIL_CRIT)
	          CHI_RAY(I)=1.0E-30_LDP
	        END IF
	      END DO
!        Update dCHIdR_RAY to include the derivative of chi_hat.
!        d(chi_hat)/dR = dchi/dR + d|GAM|/dR / dLOG_NU
!        d|GAM|/dR = SIGN(1,GAM)*dGAM/dR.
!        This matches V13 where GAM is non-negative in monotonic flow.
!        The DTAU clamping below handles any cusps at velocity turning
!        points where d|GAM|/dR is discontinuous.
!        The same KN_COUPLING_OK gate as the chi_hat term: a dropped
!        coupling has no |GAM| term to differentiate. The DLN_C floor
!        mirrors the chi_hat loop so a bad spacing cannot poison the
!        derivative while chi_hat itself was guarded.
! edited by Sean Brennan
	      DO I=1,NI
	        DLN_C=dLOG_NU
	        IF(GAM(I,LS) .LT. 0.0_LDP)DLN_C=DLN_RAY(I)
	        IF(.NOT.(DLN_C .GT. 0.0_LDP))DLN_C=1.0E-30_LDP
	        IF(KN_COUPLING_OK(I,LS,NM_RAY(I),NCF_IN,ND))dCHIdR_RAY(I)=
	1          dCHIdR_RAY(I)+
	2           SIGN(1.0_LDP,GAM(I,LS))*dGAMdR(I,LS)/DLN_C
	      END DO
!        Dimensionless signed coupling: Q = (GAM/dLOG_NU) / chi_hat
!
!        NaN/Inf guards on ETA_RAY and GAM: if the cubic interpolation
!        produced a non-finite value (extreme populations, coefficient
!        overflow), the source and Q would be non-finite too. Replace
!        with zero - a zero source contribution is physically neutral
!        (no emission, no coupling). The .NOT.(|x| <= HUGE) form is
!        required: the old x /= x test caught NaN but let an EXP
!        overflow (+Inf ETA at the boundary) through to SOURCE_RAY,
!        matching the cold-run boundary-cell failure.
!
! edited by Sean Brennan (04-Sep-2026); Inf coverage added 03-Nov-2026
	      DO I=1,NI
	        IF(.NOT.(ABS(ETA_RAY(I)) .LE. HUGE(ETA_RAY(I))))
	1          ETA_RAY(I)=0.0_LDP
	        IF(.NOT.(ABS(GAM(I,LS)) .LE. HUGE(GAM(I,LS))))
	1          GAM(I,LS)=0.0_LDP
	        IF(.NOT.(ABS(GAM_MAG(I,LS)) .LE. HUGE(GAM_MAG(I,LS))))
	1          GAM_MAG(I,LS)=0.0_LDP
	        IF(.NOT.(ABS(dGAMdR(I,LS)) .LE. HUGE(dGAMdR(I,LS))))
	1          dGAMdR(I,LS)=0.0_LDP
	        IF(.NOT.(ABS(dCHIdR_RAY(I)) .LE. HUGE(dCHIdR_RAY(I))))
	1          dCHIdR_RAY(I)=0.0_LDP
	      END DO
	      DO I=1,NI
	        DLN_C=dLOG_NU
	        IF(GAM(I,LS) .LT. 0.0_LDP)DLN_C=DLN_RAY(I)
	        IF(.NOT.(DLN_C .GT. 0.0_LDP))DLN_C=1.0E-30_LDP
	        IF(KN_COUPLING_OK(I,LS,NM_RAY(I),NCF_IN,ND))THEN
	          Q(I)=GAM(I,LS)/(DLN_C*CHI_RAY(I))
	        ELSE
	          Q(I)=0.0_LDP
	        END IF
	      END DO
	      SOURCE_RAY(1:NI)=ETA_RAY(1:NI)/CHI_RAY(1:NI)
!        Final guard: if Q or SOURCE_RAY is still non-finite (shouldn't
!        happen after the above guards, but belt-and-suspenders), zero
!        them. Same Inf coverage as above: Inf .NE. Inf is false.
	      DO I=1,NI
	        IF(.NOT.(ABS(Q(I)) .LE. HUGE(Q(I))))Q(I)=0.0_LDP
	        IF(.NOT.(ABS(SOURCE_RAY(I)) .LE. HUGE(SOURCE_RAY(I))))
	1          SOURCE_RAY(I)=0.0_LDP
	      END DO
!
! edited by Sean Brennan
	    END IF
!	    CALL TUNE(2,'FG_CHI_Q')
!
!
!
!	    CALL TUNE(1,'FG_NEW_F')
	    IF(NEW_FREQ)THEN
!
! Compute the optical depth increments. This code is from TAU, and NORDTAU. We
! check that the Euler-Mauclarin correction is not too large. This is mainly
! done to prevent negative optical depths. The check is still necessary when
! we re using monotonic interpolation, since the monotonic interpolation only
! applies to CHI. CHI_RAY contains an additional term due to the frequency
! derivative. As non relativistic, DTAU is the same for both directions.
!
	      IF(METHOD .EQ. 'ZERO')THEN
	        DO I=1,NI-1
	          dZ=Z(I,LS)-Z(I+1,LS)
	          DTAU(I,LS)=0.5_LDP*(CHI_RAY(I)+CHI_RAY(I+1))*dZ
	        END DO
	      ELSE
!        Shared with the refresh BUILD_FREQ via KN_DTAU_INT_V1
!        (Nov-2026 audit): the Euler-Maclaurin form with the
!        unconditional clamp this path has always applied; the
!        refresh now runs the identical discrete operator.
	        CALL KN_DTAU_INT_V1(NI,CHI_RAY,dCHIdR_RAY,
	1          Z(1,LS),R_RAY(1,LS),DTAU(1,LS))
	      END IF
!
!        DTAU NaN guard: ensure DTAU is non-negative and finite.
!        With the chi_hat and dCHIdR_RAY guards above, DTAU should
!        always be finite, but the Euler-Maclaurin correction can
!        still produce small negative values at discontinuities.
!
!        When the corrected DTAU is invalid (NaN or negative), fall back
!        to the guaranteed-positive trapezoidal estimate
!          0.5*(CHI_RAY(I)+CHI_RAY(I+1))*dZ
!        (the same formula used in the METHOD.EQ.'ZERO' branch) rather
!        than an arbitrary 1.0E-10 constant. CHI_RAY is floored at
!        1.0E-30 and dZ=Z(I)-Z(I+1)>0, so this fallback is always
!        positive and preserves the actual opacity magnitude of the
!        segment. At a sharp velocity-gradient reversal (large |GAM|,
!        extreme negative SIGMA) the true optical-depth increment can
!        be large via the |GAM|/dLOG_NU term; substituting a near-zero
!        constant there would falsely mark the segment as optically
!        thin and corrupt the short-characteristics intensity for the
!        rest of that ray.
! edited by Sean Brennan (04-Sep-2026)
      DO I=1,NI-1
        IF(DTAU(I,LS) .NE. DTAU(I,LS) .OR.
     1     DTAU(I,LS) .LT. 0.0_LDP)THEN
!
! Phase 2 first-occurrence diagnostic for DTAU failure.
!$OMP CRITICAL(FIRST_FAIL_CRIT)
          IF(.NOT. FIRST_FAIL_FOUND)THEN
            FIRST_FAIL_FOUND=.TRUE.
            FIRST_FAIL_TYPE=6
            J=ERROR_LU()
            WRITE(J,'(/,A)')' =================== PHASE 2: FIRST NUMERICAL FAILURE (DTAU) ==================='
            WRITE(J,*)"Type: DTAU NaN or negative (before fallback)"
            WRITE(J,"(A,I8)")"  Freq index: ",FREQ_IDX_ITER
            WRITE(J,"(A,ES16.8)")"  Frequency: ",FREQ
            WRITE(J,"(A,I6)")"  Ray (LS): ",LS
            WRITE(J,"(A,I6)")"  Ray point (I): ",I
            WRITE(J,"(A,ES16.8)")"  DTAU (pre-fallback): ",DTAU(I,LS)
            WRITE(J,"(A,ES16.8)")"  CHI_RAY(I): ",CHI_RAY(I)
            WRITE(J,"(A,ES16.8)")"  CHI_RAY(I+1): ",CHI_RAY(I+1)
            WRITE(J,"(A,ES16.8)")"  dCHIdR_RAY(I): ",dCHIdR_RAY(I)
            WRITE(J,"(A,ES16.8)")"  dCHIdR_RAY(I+1): ",dCHIdR_RAY(I+1)
            WRITE(J,"(A,ES16.8)")"  dZ: ",Z(I,LS)-Z(I+1,LS)
            WRITE(J,"(A,ES16.8)")"  GAM(I): ",GAM(I,LS)
            WRITE(J,"(A,ES16.8)")"  GAM(I+1): ",GAM(I+1,LS)
            WRITE(J,"(A,ES16.8)")"  dGAMdR(I): ",dGAMdR(I,LS)
            WRITE(J,"(A,ES16.8)")"  dLOG_NU: ",dLOG_NU
            WRITE(J,'(/,A)')' ========================== END PHASE 2 FIRST FAILURE =========================='
          END IF
!$OMP END CRITICAL(FIRST_FAIL_CRIT)
          DTAU(I,LS)=0.5_LDP*(CHI_RAY(I)+CHI_RAY(I+1))*
     1               (Z(I,LS)-Z(I+1,LS))
        END IF
      END DO
!
!        DTAU is now computed from chi_hat = chi + |GAM|/dLOG_NU, which
!        is always positive. No scaling is needed - the
!        generalized opacity already contains the implicit velocity
!        coupling. This is identical to the V13 monotonic solver but
!        with |GAM| instead of GAM in the opacity.
!
! edited by Sean Brennan
! Compute the functions used to evaluate the weighted integral over the
! polynomial fit to the source function.
!
! NB: En(I)= EXP(-DTAU) {Integral[0 to DTAU] t^n EXP(t) dt }/ DTAU^n
!
	      DO I=1,NI-1
	        T1=DTAU(I,LS)
	        EE(I)=0.0_LDP
	        IF(T1 .LT. 700.0_LDP)EE(I)=EXP(-T1)
	        IF(T1 .GE. 40.0_LDP)THEN
	        ELSE IF(T1 .GT. 0.5_LDP)THEN
	          E0(I)=1.0_LDP-EE(I)
	          E1(I)=1.0_LDP-E0(I)/T1
	          E2(I)=1.0_LDP-2.0_LDP*E1(I)/T1
	          E3(I)=1.0_LDP-3.0_LDP*E2(I)/T1
	        ELSE IF(T1 .GT. 0.1_LDP)THEN
	          E3(I)=0.25_LDP*T1*( 1.0_LDP-0.20_LDP*T1*
	1               (1.0_LDP-T1/6.0_LDP*(1.0_LDP-T1/7.0_LDP*
	1               (1.0_LDP-T1/8.0_LDP*(1.0_LDP-T1/9.0_LDP*
	1               (1.0_LDP-T1/10.0_LDP*(1.0_LDP-T1/11.0_LDP*
	1               (1.0_LDP-T1/12.0_LDP*(1.0_LDP-T1/13.0_LDP)))))))) )
	          E2(I)=T1*( 1.0_LDP-E3(I) )/3.0_LDP
	          E1(I)=T1*( 1.0_LDP-E2(I) )/2.0_LDP
	          E0(I)=T1*( 1.0_LDP-E1(I) )
	        ELSE
	          E3(I)=0.25_LDP*T1*( 1.0_LDP-0.20_LDP*T1*
	1               (1.0_LDP-T1/6.0_LDP*(1.0_LDP-T1/7.0_LDP*
	1               (1.0_LDP-T1/8.0_LDP*(1.0_LDP-T1/9.0_LDP) ))))
	          E2(I)=T1*( 1.0_LDP-E3(I) )/3.0_LDP
	          E1(I)=T1*( 1.0_LDP-E2(I) )/2.0_LDP
	          E0(I)=T1*( 1.0_LDP-E1(I) )
	        END IF
	      END DO
!
	      DO I=1,NI-1
	        T1=DTAU(I,LS)
	        IF(T1 .GE. 40.0_LDP)THEN
	          A0(I,LS)=EE(I)
	          A1(I,LS)=(6.0_LDP-12.0_LDP/T1)/T1/T1
	          A2(I,LS)=1.0_LDP-A1(I,LS)
	          A3(I,LS)=(2.0_LDP-6.0_LDP/T1)/T1
	          A4(I,LS)=(4.0_LDP-6.0_LDP/T1)/T1-1.0_LDP
	        ELSE
	          A0(I,LS)=EE(I)
	          A1(I,LS)=E0(I)-3.0_LDP*E2(I)+2.0_LDP*E3(I)
	          A2(I,LS)=3.0_LDP*E2(I)-2.0_LDP*E3(I)
	          A3(I,LS)=DTAU(I,LS)*(E1(I)-2.0_LDP*E2(I)+E3(I))
	          A4(I,LS)=DTAU(I,LS)*(E3(I)-E2(I))
	        END IF
	      END DO
!
! S_tilde correction REMOVED (Sean Brennan, 07-Sep-2026).
!
! The previous implementation included an explicit source term
!   S_tilde = 4 * Q * dLOG_NU * I_upwind
! subtracted from the formal solution, following Knop et al. 2009
! Paper I Eq 10. This is CORRECT in Knop's WAVELENGTH formulation
! where the transfer equation (Eq 1) contains an explicit 4*a*I term:
!   dI/ds = eta - chi*I - 4*a*I - a * d(lambda*I)/d(lambda)
! The 4*a*I term arises from expanding d(lambda*I)/d(lambda) and from
! relativistic aberration corrections (Chen et al. 2007). Knop's
! S_tilde compensates for removing this 4*a*I from the opacity.
!
! CMFGEN solves the FREQUENCY (log-nu) form and, by convention, drops
! the I_nu proportional term (+3*a_nu*I): the equation differenced
! here and in stock FG_J_CMF_V13 is
!   dI/ds = eta - chi*I - GAM * dI/d(ln nu)
! The I_lambda 4*a*I cannot be carried over as 4*Q*dLOG_NU*I -- wrong
! coefficient for I_nu and a double-count of the drift term. The
! proportional physics enters at the moment level via the advection
! terms (MOM_J_DDT) and the relativistic coefficient structure
! (MOM_JREL). See the full justification in the comment block above
! the outward rays formal solution.
!
! The coupling is discretised as
!   GAM * (I_upwind - I_l) / dLOG_NU
! and enters the opacity as chi_hat = chi + |GAM|/dLOG_NU and the
! source as S = eta/chi_hat + Q*I_upwind with signed Q.
!
! Adding S_tilde = 4*Q*dLOG_NU*I in the frequency formulation
! DOUBLE-COUNTS the velocity coupling. For monotonic flow (GAM > 0)
! the non-monotonic solver would NOT reduce to V13, producing
! inconsistent results. The S_tilde, ALPHA_L, and BETA_L arrays
! and their computation have been removed.
!
! edited by Sean Brennan (07-Sep-2026)
	    END IF
!
!	    CALL TUNE(2,'FG_NEW_F')
!
! ******************* INWARD DIRECTED RAYS *********************************
!
! Compute the Source function for inward directed rays, and find the
! monotonic interpolating polynomial.
!
!	    CALL TUNE(1,'FG_INT_INT')
!
!        Source function for inward directed rays.
!        Full Knop et al. 2009: sign-dependent upwind frequency.
!        Expanding (GAM >= 0): upwind = previous frequency = I_M_PREV
!          (already computed in the current decreasing-frequency sweep)
!        Compressing (GAM < 0): upwind = next frequency = I_M_DEPTH_NEXT
!          (from the previous great iteration, Gauss-Seidel approach)
!        On the first great iteration, I_M_DEPTH_NEXT is zero, so
!        compressing points get SOURCE_PRIME = SOURCE_RAY (no coupling).
!        This converges to the correct I_NEXT over CMFGEN great iterations.
!
! edited by Sean Brennan
	    DO I=1,NI
	      IF(GAM(I,LS) .EQ. 0.0_LDP)THEN
!
!	       Exact zero: no frequency coupling exists, so no donor may be
!	       read at all -- 0*NaN is NaN in IEEE arithmetic, and an
!	       untouched or stale donor slot would contaminate the source.
!
	        SOURCE_PRIME(I)=SOURCE_RAY(I)
	      ELSE IF(GAM(I,LS) .GT. 0.0_LDP)THEN
	        SOURCE_PRIME(I)=SOURCE_RAY(I)+Q(I)*I_M_PREV(I,LS)
	        IF(ALLOCATED(KN_DBG_NDON) .AND. LS .EQ. KN_DBG_LS .AND.
	1            FREQ_IDX_ITER+1 .LE. SIZE(KN_DBG_NDON,2))
	2            KN_DBG_NDON(I,FREQ_IDX_ITER+1)=
	3              KN_DBG_NDON(I,FREQ_IDX_ITER+1)+1
	      ELSE IF(HAS_COMPRESSING)THEN
	        K=RAY_PNT(I,LS)-ND_ADD
!
!	        Linear interpolation of the lagged I_NEXT between the two
!	        radial depths bracketing the ray point (audit 17-Sep-2026).
!	        The nearest-depth lookup used previously introduced a
!	        spatial discontinuity exactly where the velocity gradient is
!	        strongest. When only one bracketing depth is a compressing
!	        (stored) depth, that value is used -- the intensity at the
!	        next frequency is only stored at compressing depths, so a
!	        non-compressing neighbour has no I_NEXT to interpolate with.
!
	        KC1=0
	        KC2=0
	        IF(K .GE. 1 .AND. K .LE. ND)KC1=COMP_DEPTH_IDX(K)
	        IF(K+1 .GE. 1 .AND. K+1 .LE. ND)KC2=COMP_DEPTH_IDX(K+1)
	        IF((KC1 .GE. 1 .OR. KC2 .GE. 1) .AND.
	1       FREQ_IDX_ITER+NM_RAY(I) .GE. 1 .AND.
	2       FREQ_IDX_ITER+NM_RAY(I) .LE. NCF_IN)THEN
!
!	          GAM < 0 here, so the upwind point in frequency has already
!	          been switched to the NEXT (redder) frequency. The upwind
!	          coefficient must therefore be the MAGNITUDE |GAM|/dLOG_NU
!	          divided by chi_hat, matching the +|GAM|/dLOG_NU that
!	          CHI_RAY already carries. Using the signed Q here would
!	          flip the sign a second time and subtract the upwind
!	          intensity from the source, driving SOURCE_PRIME (and hence
!	          I) negative throughout every compression zone.
!	          edited by Sean Brennan
!
!	          NM_RAY(I) is the matched slot offset (1 = adjacent bin;
!	          DO_NONMONO_FREQ_MATCH may rematch it to the bin holding
!	          the characteristic foot).
!
	          IF(KC1 .GE. 1 .AND. KC2 .GE. 1)THEN
	            IF(ABS(R(K+1)-R(K)) .GT. 1.0E-14_LDP*
	1          MAX(ABS(R(K)),ABS(R(K+1)),R(1)))THEN
	              W_INEXT=(R_RAY(I,LS)-R(K))/(R(K+1)-R(K))
	              W_INEXT=MAX(0.0_LDP,MIN(1.0_LDP,W_INEXT))
	              INEXT_V=(1.0_LDP-W_INEXT)*
	1              I_M_DEPTH_NEXT(KC1,LS,FREQ_IDX_ITER+NM_RAY(I))+
	2              W_INEXT*I_M_DEPTH_NEXT(KC2,LS,FREQ_IDX_ITER+NM_RAY(I))
	            ELSE
	              INEXT_V=
	1              I_M_DEPTH_NEXT(KC1,LS,FREQ_IDX_ITER+NM_RAY(I))
	            END IF
	          ELSE IF(KC1 .GE. 1)THEN
	            INEXT_V=I_M_DEPTH_NEXT(KC1,LS,FREQ_IDX_ITER+NM_RAY(I))
	          ELSE
	            INEXT_V=I_M_DEPTH_NEXT(KC2,LS,FREQ_IDX_ITER+NM_RAY(I))
	          END IF
	          IF(ALLOCATED(KN_DBG_INEXTM) .AND. LS .EQ. KN_DBG_LS .AND.
	1         FREQ_IDX_ITER+1 .LE. SIZE(KN_DBG_INEXTM,2))
	2         KN_DBG_INEXTM(I,FREQ_IDX_ITER+1)=INEXT_V
	          SOURCE_PRIME(I)=SOURCE_RAY(I)+ABS(Q(I))*INEXT_V
	        ELSE
!
!	          GAM < 0 but no I_NEXT slot is available. Drop the
!	          frequency coupling entirely rather than applying it with a
!	          sign inconsistent with CHI_RAY. KN_COUPLING_OK already
!	          kept the matching |GAM|/DLN term out of CHI_RAY for this
!	          cell, so both sides of the coupling are absent together.
!
	          FG_NOSLOT_RAY(LS)=FG_NOSLOT_RAY(LS)+1
	          SOURCE_PRIME(I)=SOURCE_RAY(I)
	        END IF
	      ELSE
!	        GAM < 0 but HAS_COMPRESSING is false: the depth-grid SIGMA_TRUE
!	        never dropped below -1, so I_NEXT was not allocated, yet cubic
!	        interpolation of SIGMA_RAY can still overshoot below -1.
!	        Signed Q*I_PREV would subtract the upwind intensity (Q<0).
!	        Drop frequency coupling, matching the no-slot branch above;
!	        KN_COUPLING_OK removes the chi_hat side of it as well.
	        FG_NOSLOT_RAY(LS)=FG_NOSLOT_RAY(LS)+1
	        SOURCE_PRIME(I)=SOURCE_RAY(I)
	      END IF
	    END DO
!
! Capture chi_hat and the inward modified source S'_M for the serial
! diagonal-ALO accumulation (these are OMP-PRIVATE inside this loop).
!
	    ALO_CHIHAT_RAY(1:NI,LS)=CHI_RAY(1:NI)
	    ALO_SPR_M_RAY(1:NI,LS)=SOURCE_PRIME(1:NI)
!
! S_tilde computation REMOVED -- see comment above (frequency formulation
! has no 4*a*I term, so no explicit S_tilde source is needed).
! edited by Sean Brennan (07-Sep-2026)
	    DO I=1,NI-1
	      IF(DTAU(I,LS) .GT. 1.0E-30_LDP)THEN
	        S(I)=(SOURCE_PRIME(I+1)-SOURCE_PRIME(I))/DTAU(I,LS)
	      ELSE
	        S(I)=0.0_LDP
	      END IF
	    END DO
!
! Now compute the derivatives node I.
!
! Guard DTAU sums against zero to prevent 0/0 NaN in dS.
! In compression zones, consecutive optical-depth increments can
! both be zero at low-opacity boundary points.
!
! edited by Sean Brennan (05-Sep-2026)
	    T1_DTAU=DTAU(1,LS)+DTAU(2,LS)
	    IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	      dS(1)=0.0_LDP
	    ELSE
	      dS(1)=S(1) +(S(1)-S(2))*DTAU(1,LS)/T1_DTAU
	    END IF
	    DO I=2,NI-1
	      T1_DTAU=DTAU(I-1,LS)+DTAU(I,LS)
	      IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	        dS(I)=0.0_LDP
	      ELSE
	        dS(I)=(S(I-1)*DTAU(I,LS)+S(I)*DTAU(I-1,LS))/T1_DTAU
	      END IF
	    END DO
!
! NI=2 (allowed on the thinnest insert-free rays) has no NI-2 node;
! constant-slope extrapolation is the only defined derivative.
!
	    IF(NI .GE. 3)THEN
	      T1_DTAU=DTAU(NI-2,LS)+DTAU(NI-1,LS)
	      IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	        dS(NI)=0.0_LDP
	      ELSE
	        dS(NI)=S(NI-1)+(S(NI-1)-S(NI-2))*DTAU(NI-1,LS)/T1_DTAU
	      END IF
	    ELSE
	      dS(NI)=S(NI-1)
	    END IF
!
! Adjust first derivatives so that function is monotonic in each interval.
!
	    dS(1)=( SIGN(ONE,S(1))+SIGN(ONE,dS(1)) )*
	1                      MIN(ABS(S(1)),0.5_LDP*ABS(dS(1)))
	    DO I=2,NI-1
	      dS(I)=( SIGN(ONE,S(I-1))+SIGN(ONE,S(I)) )*
	1               MIN(ABS(S(I-1)),ABS(S(I)),0.5_LDP*ABS(dS(I)))
	    END DO
	    dS(NI)=( SIGN(ONE,S(NI-1))+SIGN(ONE,dS(NI)) )*
	1               MIN(ABS(S(NI-1)),0.5_LDP*ABS(dS(NI)))
!
            I_M(1,LS)=0.0_LDP
	    DO I=1,NI-1
	      I_M(I+1,LS)=I_M(I,LS)*A0(I,LS)+ (
	1             SOURCE_PRIME(I)*A1(I,LS)
	1        +    SOURCE_PRIME(I+1)*A2(I,LS)
	1        +    dS(I)*A3(I,LS)
	1        +    dS(I+1)*A4(I,LS) )
	    END DO
!
	    DO I=1,NI-1
	      IF(I_M(I+1,LS) .LT. 0 .OR. I_M(I+1,LS) .NE. I_M(I+1,LS))THEN
!
!	        Non-monotonic flows can drive the short-characteristics
!	        intensity slightly negative in compression zones where the
!	        source-function advection term changes sign. Enforce the
!	        physical bound I >= 0 by clamping to a small positive floor
!	        (1.0E-30) and record the event for diagnostics. This is the
!	        INT/INS safety net required by the non-monotonic solver; it
!	        does NOT alter the opacity (DTAU is non-negative since
!	        chi_hat = chi + |GAM|/dLOG_NU > 0) and only caps
!	        unphysical overshoot from the explicit source term.
!
!	        The .NE. self-comparison catches NaN (NaN /= NaN is TRUE in
!	        IEEE-754), which .LT. 0 alone misses. Without this, NaN
!	        intensities propagate into I_M_DEPTH_NEXT and contaminate
!	        the source function of subsequent great iterations, ultimately
!	        corrupting the BA matrix during FULL/BA iterations.
!
!	        Note: per-occurrence WRITE removed - it caused 20+ GB OUTGEN
!	        files. The N_NEG_INT counter is now incremented with
!	        !$OMP ATOMIC to prevent the OpenMP race condition that
!	        occurred in the parallel ray loop.
!	        The count is still tracked for end-of-run summary diagnostics.
!
!$OMP ATOMIC
! edited by Sean Brennan
	        N_NEG_INT=N_NEG_INT+1
	        I_M(I+1,LS)=1.0E-30_LDP
!
! Phase 2 first-occurrence diagnostic for I_M failure.
! Prints full context of the FIRST negative/NaN I_M value.
!$OMP CRITICAL(FIRST_FAIL_CRIT)
              IF(.NOT. FIRST_FAIL_FOUND)THEN
                FIRST_FAIL_FOUND=.TRUE.
                FIRST_FAIL_TYPE=1
                J=ERROR_LU()
                WRITE(J,'(/,A)')' ==================== PHASE 2: FIRST NUMERICAL FAILURE (I_M) ==================='
                WRITE(J,*)"Type: I_M negative or NaN (inward ray)"
                WRITE(J,"(A,I8)")"  Freq index: ",FREQ_IDX_ITER
                WRITE(J,"(A,ES16.8)")"  Frequency: ",FREQ
                WRITE(J,"(A,I6)")"  Ray (LS): ",LS
                WRITE(J,"(A,I6)")"  Ray point (I+1): ",I+1
                WRITE(J,"(A,ES16.8)")"  R_RAY: ",R_RAY(I+1,LS)
                WRITE(J,"(A,ES16.8)")"  V_RAY: ",V_RAY(I+1)
                WRITE(J,"(A,ES16.8)")"  MU: ",Z(I+1,LS)/R_RAY(I+1,LS)
                WRITE(J,"(A,ES16.8)")"  SIGMA_RAY: ",SIGMA_RAY(I+1)
                WRITE(J,"(A,ES16.8)")"  GAM: ",GAM(I+1,LS)
                WRITE(J,"(A,ES16.8)")"  GAM_MAG: ",GAM_MAG(I+1,LS)
                WRITE(J,"(A,ES16.8)")"  CHI_RAY (chi_hat): ",CHI_RAY(I+1)
                WRITE(J,"(A,ES16.8)")"  dLOG_NU: ",dLOG_NU
                WRITE(J,"(A,ES16.8)")"  Q: ",Q(I+1)
                WRITE(J,"(A,ES16.8)")"  DTAU: ",DTAU(I,LS)
                WRITE(J,"(A,ES16.8)")"  SOURCE_RAY: ",SOURCE_RAY(I+1)
                WRITE(J,"(A,ES16.8)")"  SOURCE_PRIME: ",SOURCE_PRIME(I+1)
                WRITE(J,"(A,ES16.8)")"  I_M (failed): ",I_M(I+1,LS)
                WRITE(J,"(A,ES16.8)")"  I_M(prev pt): ",I_M(I,LS)
                WRITE(J,"(A,ES16.8)")"  A0: ",A0(I,LS)
                WRITE(J,"(A,ES16.8)")"  A1: ",A1(I,LS)
                WRITE(J,"(A,ES16.8)")"  A2: ",A2(I,LS)
                WRITE(J,"(A,ES16.8)")"  A3: ",A3(I,LS)
                WRITE(J,"(A,ES16.8)")"  A4: ",A4(I,LS)
                WRITE(J,"(A,ES16.8)")"  dS(I): ",dS(I)
                WRITE(J,"(A,ES16.8)")"  dS(I+1): ",dS(I+1)
                WRITE(J,"(A,ES16.8)")"  S(I): ",S(I)
                IF(GAM(I+1,LS) .GE. 0.0_LDP)THEN
                  WRITE(J,"(A)")"  Region: EXPANDING (GAM >= 0)"
                  WRITE(J,"(A,ES16.8)")"  I_M_PREV(upwind): ",I_M_PREV(I+1,LS)
                ELSE
                  WRITE(J,"(A)")"  Region: COMPRESSING (GAM < 0)"
                  K=RAY_PNT(I+1,LS)-ND_ADD
                  IF(K .GE. 1 .AND. K .LE. ND)THEN
                    KC=COMP_DEPTH_IDX(K)
                    IF(KC .GE. 1 .AND. FREQ_IDX_ITER+1 .LE. NCF_IN)THEN
                      WRITE(J,"(A,ES16.8)")"  I_M_DEPTH_NEXT: ",I_M_DEPTH_NEXT(KC,LS,FREQ_IDX_ITER+1)
                    ELSE
                      WRITE(J,"(A)")"  I_M_DEPTH_NEXT: NOT AVAILABLE (no slot)"
                    END IF
                  ELSE
                    WRITE(J,"(A)")"  I_M_DEPTH_NEXT: NOT AVAILABLE (K out of range)"
                  END IF
                END IF
                WRITE(J,'(/,A)')' ========================== END PHASE 2 FIRST FAILURE =========================='
              END IF
!$OMP END CRITICAL(FIRST_FAIL_CRIT)
	      END IF
	    END DO
!
! Upper cap on I_M: prevent the explicit frequency coupling from
! amplifying the intensity beyond NONMONO_INEXT_CAP. In models with
! extreme velocity gradients (|SIGMA| >> 1), the cumulative growth
! factor sum(DTAU*Q) over all depths can be >> 1, making the explicit
! scheme unstable. The cap is far above any physical intensity and
! only prevents Inf/overflow. Applied after the negative/NaN clamp
! so that both bounds are enforced. The I_M_STORE cap below then
! ensures I_M_PREV (expanding-zone feedback) is also bounded.
! edited by Sean Brennan (14-Sep-2026)
	    DO I=1,NI
	      IF(I_M(I,LS) .GT. NONMONO_INEXT_CAP)I_M(I,LS)=NONMONO_INEXT_CAP
	    END DO
!
! ******************* OUTWARD DIRECTED RAYS *********************************
!
! Compute the Source function for outward directed rays, and find the
! monotonic interpolating polynomial.
!
!        Source function for outward directed rays.
!        Full Knop et al. 2009: sign-dependent upwind frequency.
!        Expanding (GAM >= 0): upwind = previous frequency = I_P_PREV
!        Compressing (GAM < 0): upwind = next frequency = I_P_DEPTH_NEXT
!          (from previous great iteration, Gauss-Seidel approach)
!
! edited by Sean Brennan
	    DO I=1,NI
	      IF(GAM(I,LS) .EQ. 0.0_LDP)THEN
!
!	       Exact zero: no frequency coupling exists, so no donor may be
!	       read at all -- 0*NaN is NaN in IEEE arithmetic, and an
!	       untouched or stale donor slot would contaminate the source.
!
	        SOURCE_PRIME(I)=SOURCE_RAY(I)
	      ELSE IF(GAM(I,LS) .GT. 0.0_LDP)THEN
	        SOURCE_PRIME(I)=SOURCE_RAY(I)+Q(I)*I_P_PREV(I,LS)
	        IF(ALLOCATED(KN_DBG_NDON) .AND. LS .EQ. KN_DBG_LS .AND.
	1            FREQ_IDX_ITER+1 .LE. SIZE(KN_DBG_NDON,2))
	2            KN_DBG_NDON(I,FREQ_IDX_ITER+1)=
	3              KN_DBG_NDON(I,FREQ_IDX_ITER+1)+1
	      ELSE IF(HAS_COMPRESSING)THEN
	        K=RAY_PNT(I,LS)-ND_ADD
!
!	        Linear interpolation of the lagged I_NEXT between the two
!	        radial depths bracketing the ray point (audit 17-Sep-2026).
!	        The nearest-depth lookup used previously introduced a
!	        spatial discontinuity exactly where the velocity gradient is
!	        strongest. When only one bracketing depth is a compressing
!	        (stored) depth, that value is used -- the intensity at the
!	        next frequency is only stored at compressing depths, so a
!	        non-compressing neighbour has no I_NEXT to interpolate with.
!
	        KC1=0
	        KC2=0
	        IF(K .GE. 1 .AND. K .LE. ND)KC1=COMP_DEPTH_IDX(K)
	        IF(K+1 .GE. 1 .AND. K+1 .LE. ND)KC2=COMP_DEPTH_IDX(K+1)
	        IF((KC1 .GE. 1 .OR. KC2 .GE. 1) .AND.
	1       FREQ_IDX_ITER+NM_RAY(I) .GE. 1 .AND.
	2       FREQ_IDX_ITER+NM_RAY(I) .LE. NCF_IN)THEN
!
!	          See the matching comment in the inward-ray block: with the
!	          upwind frequency point switched, the coefficient must be
!	          |GAM|/dLOG_NU/chi_hat, not the signed Q.
!	          edited by Sean Brennan
!
	          IF(KC1 .GE. 1 .AND. KC2 .GE. 1)THEN
	            IF(ABS(R(K+1)-R(K)) .GT. 1.0E-14_LDP*
	1          MAX(ABS(R(K)),ABS(R(K+1)),R(1)))THEN
	              W_INEXT=(R_RAY(I,LS)-R(K))/(R(K+1)-R(K))
	              W_INEXT=MAX(0.0_LDP,MIN(1.0_LDP,W_INEXT))
	              INEXT_V=(1.0_LDP-W_INEXT)*
	1              I_P_DEPTH_NEXT(KC1,LS,FREQ_IDX_ITER+NM_RAY(I))+
	2              W_INEXT*I_P_DEPTH_NEXT(KC2,LS,FREQ_IDX_ITER+NM_RAY(I))
	            ELSE
	              INEXT_V=
	1              I_P_DEPTH_NEXT(KC1,LS,FREQ_IDX_ITER+NM_RAY(I))
	            END IF
	          ELSE IF(KC1 .GE. 1)THEN
	            INEXT_V=I_P_DEPTH_NEXT(KC1,LS,FREQ_IDX_ITER+NM_RAY(I))
	          ELSE
	            INEXT_V=I_P_DEPTH_NEXT(KC2,LS,FREQ_IDX_ITER+NM_RAY(I))
	          END IF
	          IF(ALLOCATED(KN_DBG_INEXTP) .AND. LS .EQ. KN_DBG_LS .AND.
	1         FREQ_IDX_ITER+1 .LE. SIZE(KN_DBG_INEXTP,2))
	2         KN_DBG_INEXTP(I,FREQ_IDX_ITER+1)=INEXT_V
	          SOURCE_PRIME(I)=SOURCE_RAY(I)+ABS(Q(I))*INEXT_V
	        ELSE
!
!	          GAM < 0 but no I_NEXT slot is available. Drop the
!	          frequency coupling rather than applying an inconsistent sign.
!	          KN_COUPLING_OK already kept the matching |GAM|/DLN term out
!	          of CHI_RAY for this cell, so both sides are absent together.
!
	          FG_NOSLOT_RAY(LS)=FG_NOSLOT_RAY(LS)+1
	          SOURCE_PRIME(I)=SOURCE_RAY(I)
	        END IF
	      ELSE
!	        GAM < 0 without I_NEXT storage (cubic SIGMA overshoot).
!	        Drop frequency coupling rather than applying signed Q*I_PREV;
!	        KN_COUPLING_OK removes the chi_hat side of it as well.
	        FG_NOSLOT_RAY(LS)=FG_NOSLOT_RAY(LS)+1
	        SOURCE_PRIME(I)=SOURCE_RAY(I)
	      END IF
	    END DO
!
! Capture the outward modified source S'_P for the diagonal ALO.
!
	    ALO_SPR_P_RAY(1:NI,LS)=SOURCE_PRIME(1:NI)
!
! Audit dump (unit tests only): the discrete operator as built for
! this (ray, frequency), written per (I, FREQ_IDX_ITER+1) so a driver
! can compare it with the refresh's KR_DBG_* build coefficient by
! coefficient. KC1/KC2/W_INEXT are rederived from the same mask the
! SP build used rather than plumbed out of those loops; the formula
! is identical by construction. Guarded on allocation so production
! pays nothing for it.
!
	    IF(ALLOCATED(KN_DBG_CHIH) .AND. LS .EQ. KN_DBG_LS .AND.
	1      NI .LE. SIZE(KN_DBG_CHIH,1) .AND.
	2      FREQ_IDX_ITER+1 .LE. SIZE(KN_DBG_CHIH,2))THEN
	      DO I=1,NI
	        KN_DBG_CHIH(I,FREQ_IDX_ITER+1)=CHI_RAY(I)
	        KN_DBG_Q(I,FREQ_IDX_ITER+1)=Q(I)
	        KN_DBG_DCHR(I,FREQ_IDX_ITER+1)=dCHIdR_RAY(I)
	        KN_DBG_DTAU(I,FREQ_IDX_ITER+1)=DTAU(I,LS)
	        KN_DBG_SPM(I,FREQ_IDX_ITER+1)=ALO_SPR_M_RAY(I,LS)
	        KN_DBG_SPP(I,FREQ_IDX_ITER+1)=ALO_SPR_P_RAY(I,LS)
	        KN_DBG_SR(I,FREQ_IDX_ITER+1)=SOURCE_RAY(I)
	        KN_DBG_NM(I,FREQ_IDX_ITER+1)=NM_RAY(I)
	        KN_DBG_DLNM(I,FREQ_IDX_ITER+1)=DLN_RAY(I)
	        KN_DBG_IMPR(I,FREQ_IDX_ITER+1)=I_M_PREV(I,LS)
	        KN_DBG_IPPR(I,FREQ_IDX_ITER+1)=I_P_PREV(I,LS)
	        KC1=0; KC2=0
	        K=RAY_PNT(I,LS)-ND_ADD
	        IF(K .GE. 1 .AND. K .LE. ND)KC1=COMP_DEPTH_IDX(K)
	        IF(K+1 .GE. 1 .AND. K+1 .LE. ND)KC2=COMP_DEPTH_IDX(K+1)
	        KN_DBG_KC1(I,FREQ_IDX_ITER+1)=KC1
	        KN_DBG_KC2(I,FREQ_IDX_ITER+1)=KC2
	        W_INEXT=0.0_LDP
	        IF(KC1 .GE. 1 .AND. KC2 .GE. 1)THEN
	          IF(ABS(R(K+1)-R(K)) .GT. 1.0E-14_LDP*
	1          MAX(ABS(R(K)),ABS(R(K+1)),R(1)))THEN
	            W_INEXT=(R_RAY(I,LS)-R(K))/(R(K+1)-R(K))
	            W_INEXT=MAX(0.0_LDP,MIN(1.0_LDP,W_INEXT))
	          END IF
	        END IF
	        KN_DBG_WX(I,FREQ_IDX_ITER+1)=W_INEXT
	      END DO
	      DO I=1,NI-1
	        KN_DBG_A0(I,FREQ_IDX_ITER+1)=A0(I,LS)
	        KN_DBG_A1(I,FREQ_IDX_ITER+1)=A1(I,LS)
	        KN_DBG_A2(I,FREQ_IDX_ITER+1)=A2(I,LS)
	        KN_DBG_A3(I,FREQ_IDX_ITER+1)=A3(I,LS)
	        KN_DBG_A4(I,FREQ_IDX_ITER+1)=A4(I,LS)
	      END DO
	    END IF
!
! S_tilde computation REMOVED -- see comment above (frequency formulation
! has no 4*a*I term, so no explicit S_tilde source is needed).
! edited by Sean Brennan (07-Sep-2026)
	    DO I=1,NI-1
	      IF(DTAU(I,LS) .GT. 1.0E-30_LDP)THEN
	        S(I)=(SOURCE_PRIME(I+1)-SOURCE_PRIME(I))/DTAU(I,LS)
	      ELSE
	        S(I)=0.0_LDP
	      END IF
	    END DO
!
! Now compute the derivatives at node I.
!
! Guard DTAU sums against zero (same as inward sweep).
! edited by Sean Brennan (05-Sep-2026)
	    T1_DTAU=DTAU(1,LS)+DTAU(2,LS)
	    IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	      dS(1)=0.0_LDP
	    ELSE
	      dS(1)=S(1) +(S(1)-S(2))*DTAU(1,LS)/T1_DTAU
	    END IF
	    DO I=2,NI-1
	      T1_DTAU=DTAU(I-1,LS)+DTAU(I,LS)
	      IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	        dS(I)=0.0_LDP
	      ELSE
	        dS(I)=(S(I-1)*DTAU(I,LS)+S(I)*DTAU(I-1,LS))/T1_DTAU
	      END IF
	    END DO
!
! NI=2 (allowed on the thinnest insert-free rays) has no NI-2 node;
! constant-slope extrapolation is the only defined derivative.
!
	    IF(NI .GE. 3)THEN
	      T1_DTAU=DTAU(NI-2,LS)+DTAU(NI-1,LS)
	      IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	        dS(NI)=0.0_LDP
	      ELSE
	        dS(NI)=S(NI-1)+(S(NI-1)-S(NI-2))*DTAU(NI-1,LS)/T1_DTAU
	      END IF
	    ELSE
	      dS(NI)=S(NI-1)
	    END IF
!
! Adjust the first derivatives so that function is monotonic in each interval.
!
	    dS(1)=( SIGN(ONE,S(1))+SIGN(ONE,dS(1)) )*
	1                      MIN(ABS(S(1)),0.5_LDP*ABS(dS(1)))
	    DO I=2,NI-1
	      dS(I)=( SIGN(ONE,S(I-1))+SIGN(ONE,S(I)) )*
	1          MIN(ABS(S(I-1)),ABS(S(I)),0.5_LDP*ABS(dS(I)))
	    END DO
	    dS(NI)=( SIGN(ONE,S(NI-1))+SIGN(ONE,dS(NI)) )*
	1            MIN(ABS(S(NI-1)),0.5_LDP*ABS(dS(NI)))
!
	    IF(INNER_BND_METH .EQ. 'DIFFUSION' .AND. LS .LE. NC)THEN
	      I_CORE=( ETA_RAY(NI)+ DBB*SQRT(R(ND)*R(ND)-P(LS)*P(LS))/R(ND) )/CHI_RAY(NI)
	    ELSE IF(INNER_BND_METH .EQ. 'ZERO_FLUX')THEN
	      I_CORE=I_M(NI,LS)
	    ELSE IF(INNER_BND_METH .EQ. 'PNT_SRCE')THEN
	      I_CORE=I_M(NI,LS)
	      IF(LS .LE. NC_PNT_SRCE)I_CORE=IC+I_M(NI,LS)
	    ELSE
	      I_CORE=IC
	    END IF
	    IF(LS .LE. NC)THEN
	      I_P(NI,LS)=I_CORE
	    ELSE
	      I_P(NI,LS)=I_M(NI,LS)
	    END IF
	    DO I=NI-1,1,-1
	      I_P(I,LS)=I_P(I+1,LS)*A0(I,LS)+ (
	1             SOURCE_PRIME(I+1)*A1(I,LS)
	1        +    SOURCE_PRIME(I)*A2(I,LS)
	1        -    dS(I+1)*A3(I,LS)
	1        -    dS(I)*A4(I,LS) )
	    END DO
!
	    DO I=1,NI
	      IF(I_P(I,LS) .LT. 0 .OR. I_P(I,LS) .NE. I_P(I,LS))THEN
!
!	        Enforce I >= 0 for outward-directed rays (see I_M note above).
!	        The .NE. self-comparison catches NaN (NaN /= NaN is TRUE).
!$OMP ATOMIC
! edited by Sean Brennan
	        N_NEG_INT=N_NEG_INT+1
	        I_P(I,LS)=1.0E-30_LDP
!
! Phase 2 first-occurrence diagnostic for I_P failure.
!$OMP CRITICAL(FIRST_FAIL_CRIT)
              IF(.NOT. FIRST_FAIL_FOUND)THEN
                FIRST_FAIL_FOUND=.TRUE.
                FIRST_FAIL_TYPE=2
                J=ERROR_LU()
                WRITE(J,'(/,A)')' ==================== PHASE 2: FIRST NUMERICAL FAILURE (I_P) ==================='
                WRITE(J,*)"Type: I_P negative or NaN (outward ray)"
                WRITE(J,"(A,I8)")"  Freq index: ",FREQ_IDX_ITER
                WRITE(J,"(A,ES16.8)")"  Frequency: ",FREQ
                WRITE(J,"(A,I6)")"  Ray (LS): ",LS
                WRITE(J,"(A,I6)")"  Ray point (I): ",I
                WRITE(J,"(A,ES16.8)")"  R_RAY: ",R_RAY(I,LS)
                WRITE(J,"(A,ES16.8)")"  V_RAY: ",V_RAY(I)
                WRITE(J,"(A,ES16.8)")"  MU: ",Z(I,LS)/R_RAY(I,LS)
                WRITE(J,"(A,ES16.8)")"  SIGMA_RAY: ",SIGMA_RAY(I)
                WRITE(J,"(A,ES16.8)")"  GAM: ",GAM(I,LS)
                WRITE(J,"(A,ES16.8)")"  GAM_MAG: ",GAM_MAG(I,LS)
                WRITE(J,"(A,ES16.8)")"  CHI_RAY (chi_hat): ",CHI_RAY(I)
                WRITE(J,"(A,ES16.8)")"  dLOG_NU: ",dLOG_NU
                WRITE(J,"(A,ES16.8)")"  Q: ",Q(I)
                WRITE(J,"(A,ES16.8)")"  DTAU: ",DTAU(I,LS)
                WRITE(J,"(A,ES16.8)")"  SOURCE_RAY: ",SOURCE_RAY(I)
                WRITE(J,"(A,ES16.8)")"  SOURCE_PRIME: ",SOURCE_PRIME(I)
                WRITE(J,"(A,ES16.8)")"  I_P (failed): ",I_P(I,LS)
                WRITE(J,"(A,ES16.8)")"  I_P(next pt): ",I_P(I+1,LS)
                WRITE(J,"(A,ES16.8)")"  A0: ",A0(I,LS)
                WRITE(J,"(A,ES16.8)")"  A1: ",A1(I,LS)
                WRITE(J,"(A,ES16.8)")"  A2: ",A2(I,LS)
                WRITE(J,"(A,ES16.8)")"  A3: ",A3(I,LS)
                WRITE(J,"(A,ES16.8)")"  A4: ",A4(I,LS)
                WRITE(J,"(A,ES16.8)")"  dS(I): ",dS(I)
                WRITE(J,"(A,ES16.8)")"  dS(I+1): ",dS(I+1)
                WRITE(J,"(A,ES16.8)")"  S(I): ",S(I)
                IF(GAM(I,LS) .GE. 0.0_LDP)THEN
                  WRITE(J,"(A)")"  Region: EXPANDING (GAM >= 0)"
                  WRITE(J,"(A,ES16.8)")"  I_P_PREV(upwind): ",I_P_PREV(I,LS)
                ELSE
                  WRITE(J,"(A)")"  Region: COMPRESSING (GAM < 0)"
                  K=RAY_PNT(I,LS)-ND_ADD
                  IF(K .GE. 1 .AND. K .LE. ND)THEN
                    KC=COMP_DEPTH_IDX(K)
                    IF(KC .GE. 1 .AND. FREQ_IDX_ITER+1 .LE. NCF_IN)THEN
                      WRITE(J,"(A,ES16.8)")"  I_P_DEPTH_NEXT: ",I_P_DEPTH_NEXT(KC,LS,FREQ_IDX_ITER+1)
                    ELSE
                      WRITE(J,"(A)")"  I_P_DEPTH_NEXT: NOT AVAILABLE (no slot)"
                    END IF
                  ELSE
                    WRITE(J,"(A)")"  I_P_DEPTH_NEXT: NOT AVAILABLE (K out of range)"
                  END IF
                END IF
                WRITE(J,'(/,A)')' ========================== END PHASE 2 FIRST FAILURE =========================='
              END IF
!$OMP END CRITICAL(FIRST_FAIL_CRIT)
	      END IF
	    END DO
!
! Upper cap on I_P: same rationale as the I_M cap above. Prevents
! the explicit frequency coupling from amplifying the outward-directed
! intensity beyond NONMONO_INEXT_CAP in models with extreme velocity
! gradients. Applied after the negative/NaN clamp.
! edited by Sean Brennan (14-Sep-2026)
	    DO I=1,NI
	      IF(I_P(I,LS) .GT. NONMONO_INEXT_CAP)I_P(I,LS)=NONMONO_INEXT_CAP
	    END DO
C Note that V=AV(1)-IBOUND.
C
1000	    CONTINUE
	    K=J_PNT(1,LS)
	    CV_BOUND(LS)=0.5_LDP*(I_P(K,LS)-I_M(K,LS))
	    I_M_IN_BND(LS)=I_M(NI,LS)
!
!	    CALL TUNE(2,'FG_INT_INT')
	  END DO			!LS
!$OMP END PARALLEL DO
!
! Compute the mean intensity like variable U at each grid point. Used to
! compute J.
!
!$OMP PARALLEL DO PRIVATE(I)
!
	  DO LS=1,NP
	    DO I=1,NI_RAY(LS)
	      AV(I,LS)=0.5_LDP*( I_P(I,LS)+I_M(I,LS) )
	    END DO
	  END DO
!
!$OMP END PARALLEL DO
!
! We define CV on the gregular grid. We perform the interpolation onto
! the original R grid as we compute H.
!
!$OMP PARALLEL DO PRIVATE(I)
	  DO LS=1,NP
	    DO I=1,NI_RAY(LS)
	      CV(I,LS)= 0.5_LDP*( I_P(I,LS)-I_M(I,LS) )
	    END DO
	  END DO
!$OMP END PARALLEL DO
!
	  I_P_STORE(:,:)=MIN(I_P(:,:),NONMONO_INEXT_CAP)
	  I_M_STORE(:,:)=MIN(I_M(:,:),NONMONO_INEXT_CAP)
!
! Fold this frequency's compressing-cell sink count into the
! great-iteration census (serial region; the ray loop is done).
!
	  FG_NOSLOT_CNT=FG_NOSLOT_CNT+
	1          SUM(INT(FG_NOSLOT_RAY(1:NP),8))
!
! Cap the expanding-zone frequency feedback (I_M_PREV / I_P_PREV) at
! NONMONO_INEXT_CAP, matching the cap already applied to the compressing-
! zone feedback (I_M_DEPTH_NEXT / I_P_DEPTH_NEXT) below. Without this,
! the explicit frequency coupling SOURCE_PRIME = SOURCE_RAY + Q*I_M_PREV
! (expanding, GAM >= 0) amplifies the intensity exponentially across
! frequencies when the cumulative growth factor sum(DTAU*Q) >> 1, which
! occurs in models with extreme velocity gradients (|SIGMA| >> 1).
! The compressing-zone feedback was already capped; the expanding-zone
! feedback was not, creating an asymmetry that allowed runaway growth.
! The cap is far above any physical intensity (B_nu ~ 1e-6 to 1e3) and
! only prevents Inf/overflow from destabilising the SE/BA solvers.
! edited by Sean Brennan (14-Sep-2026)
!
! Store intensities at depth grid points for Knop GS iteration.
! Optimized (A+B): only store for compressing depths (COMP_DEPTH_IDX > 0),
! and write directly to NEXT (in-place, no CURR copy needed).
! J_PNT(K,LS) maps physical depth K to the nearest ray point index I.
! Only physical depths K=1..ND are stored (not the outer thick-boundary
! extension points, which are monotonic and use I_PREV upwinding).
!
! edited by Sean Brennan
! Skip the in-place I_NEXT writes when FREEZE_I_NEXT is set. The flag
! exists so a JFNK residual evaluation (JFNK_SOLVE_CORR_V1 sets it
! around the coupled eval sweep) sees the same Gauss-Seidel I_NEXT
! state as the baseline; the default path leaves it .FALSE.
!
! [KN_NOCP_PROBE] MODE 1 note (20-Nov-2026): this sweep write is
! deliberately NOT gated on L_NOPROBE. "No-commit" for the probe
! covers only the refresh-window WRITE_STORE/WRITE_STORE_CAP/
! HEAL_STORE paths (guarded below); the sweep update below reads
! the production I_P field and the retained slot snapshot, so it
! is arm-independent production state -- the probe's perturbed
! refresh iterate never reaches it. Gating it here would change
! the model, not isolate the diagnostic.
!
! NEW_FREQ snapshot (edited 02-Nov-2026): comp_j_blank
! re-enters this routine inside its J accuracy loop with
! NEW_FREQ=.FALSE. after the first call of each frequency (DO_ES_ALI
! runs ~12 calls per frequency). The stored column is snapshotted on
! the first call and EVERY call relaxes the live slot against that
! frozen snapshot, so the slot ends at
!   snapshot + INEXT_RELAX*(T1_last - snapshot)
! -- the field of the last (scattering-converged) pass, not the
! first. Nothing reads slot FREQ_IDX_ITER during its own frequency
! (the compressing upwind looks at slots >= +1), so overwriting it on
! re-entries is safe. The FG_GS_MAXCHG/FG_GS_NCONV/FG_SW_* churn
! metrics keep their one-sample-per-frequency census on the NEW_FREQ
! call only (the 19-Oct-2026 gate); a stray call with a shifted
! FREQ_IDX_ITER re-snapshots first so the base is always the
! pre-frequency value.
!
	  IF(HAS_COMPRESSING .AND.
	1   FREQ_IDX_ITER .GE. 1 .AND.
	1   FREQ_IDX_ITER .LE. NCF_IN .AND.
	1   .NOT. FREEZE_I_NEXT)THEN
! FG_GS_MAXCHG/FG_INEXT_CAPPED accumulate the last-sweep convergence
! metrics written into the GS checkpoint; a restored checkpoint that is
! complete but still changing by >50% (or that had cap/floor events)
! does not skip the restart warm-up (see SOLVE_FOR_POPS).
! This block is serial (after the ray PARALLEL DOs), so the scalar
! accumulators cannot race.
!
! Column peak per ray for the >50% churn count below. Without this
! floor a cell whose stored value sits at the 1E-30 write floor counts
! as churned whenever the fresh intensity differs at all (|T1-T2|/T2
! exceeds 0.5 for any T1 > 1.5E-30), so FG_GS_NCONV never decays and
! the KNOP maturity gate in SOLVE_FOR_POPS stays shut even when every
! significant cell is converged. The 1E-4*peak test mirrors the one
! the refresh residual applies in MARCH (VMAX_L).
! edited (28-Sep-2026)
!
	    IF(NEW_FREQ .OR. SNP_FREQ .NE. FREQ_IDX_ITER)THEN
	      SNP_FREQ=FREQ_IDX_ITER
!
! WP-5 [KN_OMEGA_SGN]: a column transition closes the previous
! column's residual capture. The wrap back to column 1 marks a new
! sweep -- bump the generation and restart the dot accumulators
! (the finalize above already folded the last column into the OLD
! sweep's sums). Lazy allocation here covers drivers and regrids;
! the flag gate keeps the legacy path allocation-free.
!
	      IF(KN_OMEGA_SGN)THEN
	        IF(.NOT. ALLOCATED(FG_OSGN_XP))
	1        CALL FG_OSGN_ALLOC(N_COMP,NP,NCF_IN)
	        IF(ALLOCATED(FG_OSGN_XP) .AND.
	1           FREQ_IDX_ITER .NE. FG_OSGN_CF)THEN
	          IF(FG_OSGN_CF .GE. 1)
	1            CALL FG_OSGN_COL_FIN(FG_OSGN_CF)
	          IF(FREQ_IDX_ITER .LT. FG_OSGN_CF .OR.
	1             FG_OSGN_CF .LE. 0)THEN
	            FG_OSGN_GEN=FG_OSGN_GEN+1
	            FG_OSGN_ACC=0.0_LDP
	          END IF
	          FG_OSGN_CF=FREQ_IDX_ITER
	        END IF
	      END IF
	      DO LS=1,NP
	        VMAX_IP(LS)=MAX(1.0E-25_LDP,
	1        MAXVAL(I_P(1:NI_RAY(LS),LS),
	2        MASK=I_P(1:NI_RAY(LS),LS) .EQ. I_P(1:NI_RAY(LS),LS)))
	        VMAX_IM(LS)=MAX(1.0E-25_LDP,
	1        MAXVAL(I_M(1:NI_RAY(LS),LS),
	2        MASK=I_M(1:NI_RAY(LS),LS) .EQ. I_M(1:NI_RAY(LS),LS)))
	      END DO
	      DO K=1,ND
	        KC=COMP_DEPTH_IDX(K)
	        IF(KC .GE. 1)THEN
	          SNP_P(KC,1:NP)=I_P_DEPTH_NEXT(KC,1:NP,FREQ_IDX_ITER)
	          SNP_M(KC,1:NP)=I_M_DEPTH_NEXT(KC,1:NP,FREQ_IDX_ITER)
	        END IF
	      END DO
	    END IF
	    IF(NEW_FREQ)KN_DUMP_NS=0
	    DO K=1,ND
	      KC=COMP_DEPTH_IDX(K)
	      IF(KC .GE. 1)THEN
	        DO LS=1,NP
	          I=J_PNT(K,LS)
	          IF(I .GE. 1 .AND. I .LE. NI_RAY(LS))THEN
	            IF(NEW_FREQ)FG_SW_CAPTOT=FG_SW_CAPTOT+1
	            IF(I_P(I,LS) .EQ. I_P(I,LS) .AND.
	1              I_P(I,LS) .GT. 0.0_LDP)THEN
	              T1=MIN(I_P(I,LS),NONMONO_INEXT_CAP)
	              IF(NEW_FREQ .AND.
	1                I_P(I,LS) .GT. NONMONO_INEXT_CAP)THEN
	                FG_INEXT_CAPPED=FG_INEXT_CAPPED+1
	                FG_SW_CAPPED=FG_SW_CAPPED+1
	              END IF
	            ELSE
	              T1=1.0E-30_LDP
	              IF(NEW_FREQ .AND.
	1                .NOT. (I_P(I,LS) .EQ. I_P(I,LS)))THEN
	                FG_INEXT_CAPPED=FG_INEXT_CAPPED+1
	                FG_SW_CAPPED=FG_SW_CAPPED+1
	              END IF
	            END IF
	            T2=SNP_P(KC,LS)
	            IF(NEW_FREQ)THEN
!
! MAXCHG denominators are floored at the ray peak (same contract as
! MOM_GS_MAXCHG): a stored cell ~1E-300 vs a fresh 1E-38 reports
! relchg ~1E262 on a cell the NCONV gate already deems
! insignificant, and GS_MAX_ALL=MAX(...) then pins the maturity
! gate at GS_UNSAFE_TOL forever. ran with
! sweep drift=1.5E263 from exactly this.
!
	              IF(T2 .GT. 0.0_LDP)THEN
	                IF(ABS(T1-T2)/T2 .GT. 0.5_LDP .AND.
	1                  MAX(T1,T2) .GT. 1.0E-4_LDP*VMAX_IP(LS))
	2                  FG_GS_NCONV=FG_GS_NCONV+1
	                T4=ABS(T1-T2)/MAX(T2,1.0E-4_LDP*VMAX_IP(LS))
	                IF(T4 .GT. FG_GS_MAXCHG)THEN
	                  FG_GS_MAXCHG=T4
	                  FG_GS_ARGK=K;  FG_GS_ARGR=LS
	                  FG_GS_ARGL=FREQ_IDX_ITER
	                END IF
	                CALL FG_SYM_ACC(FG_DSYM_VAL(T1,T2,
	1            1.0E-4_LDP*VMAX_IP(LS)),K,LS,FREQ_IDX_ITER,1)
!
! KNSTOR: fixed-point diagnostic for the lagged I_NEXT store. A
! cell whose freshly solved intensity still differs from the stored
! value by >25% after relaxation cycles is part of the residual
! floor that holds the field above GS_UNSAFE_TOL.
!
	                IF(PRINT_KNOP_DEBUG .AND. ABS(T1-T2)/T2 .GT.
	1                 0.25_LDP .AND.
	2                 MAX(T1,T2) .GT. 1.0E-4_LDP*VMAX_IP(LS) .AND.
	3                 KN_DUMP_NS .LT. 2000)THEN
	                  KN_DUMP_NS=KN_DUMP_NS+1
	                  WRITE(LUER,'(A,I6,A,I4,A,I4,A,I5,4(A,ES11.4))')
	1                 ' KNSTOR P f=',FREQ_IDX_ITER,' r=',LS,' k=',K,
	2                 ' i=',I,' st=',T2,' sv=',T1,' rel=',
	3                 ABS(T1-T2)/T2,' sig=',SIGMA_TRUE_IN(K)
	                END IF
	              ELSE IF(T1 .GT. 1.0E-4_LDP*VMAX_IP(LS))THEN
	                FG_GS_NCONV=FG_GS_NCONV+1
	                IF(FG_GS_MAXCHG .LT. 1.0_LDP)THEN
	                  FG_GS_MAXCHG=1.0_LDP
	                  FG_GS_ARGK=K;  FG_GS_ARGR=LS
	                  FG_GS_ARGL=FREQ_IDX_ITER
	                END IF
!
! The one-sided metric pins this branch at 1; the true symmetric
! value distinguishes a bounded store sign flip from a magnitude
! blowup (T2<=0 can give D_sym>1).
!
	                CALL FG_SYM_ACC(FG_DSYM_VAL(T1,T2,
	1            1.0E-4_LDP*VMAX_IP(LS)),K,LS,FREQ_IDX_ITER,1)
	              END IF
	            END IF
	            IF(T2 .GT. 0.0_LDP)THEN
	              I_P_DEPTH_NEXT(KC,LS,FREQ_IDX_ITER)=
	1              T2+INEXT_RELAX*(T1-T2)
	            ELSE
	              I_P_DEPTH_NEXT(KC,LS,FREQ_IDX_ITER)=T1
	            END IF
!
! WP-5 [KN_OMEGA_SGN]: capture this slot's residual sample -- fresh
! T1, snapshot T2, and the churn normalization -- for the Aitken
! residual vector. Re-entries overwrite, so the column buffers hold
! the last (scattering-converged) pass's sample, matching the
! slot's committed value. T2=0 slots write T1 unrelaxed -- omega
! never acted there, so their T1 is a map output, not a defect;
! they are skipped.
!
	            IF(KN_OMEGA_SGN .AND. ALLOCATED(FG_OSGN_C1P) .AND.
	1            T2 .GT. 0.0_LDP)THEN
	              FG_OSGN_C1P(KC,LS)=T1
	              FG_OSGN_C2P(KC,LS)=T2
	              FG_OSGN_DP(KC,LS)=
	1              MAX(T2,1.0E-4_LDP*VMAX_IP(LS))
	              FG_OSGN_TP(KC,LS)=.TRUE.
	            END IF
	            IF(NEW_FREQ)FG_SW_CAPTOT=FG_SW_CAPTOT+1
	            IF(I_M(I,LS) .EQ. I_M(I,LS) .AND.
	1              I_M(I,LS) .GT. 0.0_LDP)THEN
	              T1=MIN(I_M(I,LS),NONMONO_INEXT_CAP)
	              IF(NEW_FREQ .AND.
	1                I_M(I,LS) .GT. NONMONO_INEXT_CAP)THEN
	                FG_INEXT_CAPPED=FG_INEXT_CAPPED+1
	                FG_SW_CAPPED=FG_SW_CAPPED+1
	              END IF
	            ELSE
	              T1=1.0E-30_LDP
	              IF(NEW_FREQ .AND.
	1                .NOT. (I_M(I,LS) .EQ. I_M(I,LS)))THEN
	                FG_INEXT_CAPPED=FG_INEXT_CAPPED+1
	                FG_SW_CAPPED=FG_SW_CAPPED+1
	              END IF
	            END IF
	            T2=SNP_M(KC,LS)
	            IF(NEW_FREQ)THEN
	              IF(T2 .GT. 0.0_LDP)THEN
	                IF(ABS(T1-T2)/T2 .GT. 0.5_LDP .AND.
	1                  MAX(T1,T2) .GT. 1.0E-4_LDP*VMAX_IM(LS))
	2                  FG_GS_NCONV=FG_GS_NCONV+1
	                T4=ABS(T1-T2)/MAX(T2,1.0E-4_LDP*VMAX_IM(LS))
	                IF(T4 .GT. FG_GS_MAXCHG)THEN
	                  FG_GS_MAXCHG=T4
	                  FG_GS_ARGK=K;  FG_GS_ARGR=LS
	                  FG_GS_ARGL=FREQ_IDX_ITER
	                END IF
	                CALL FG_SYM_ACC(FG_DSYM_VAL(T1,T2,
	1            1.0E-4_LDP*VMAX_IM(LS)),K,LS,FREQ_IDX_ITER,2)
	                IF(PRINT_KNOP_DEBUG .AND. ABS(T1-T2)/T2 .GT.
	1                 0.25_LDP .AND.
	2                 MAX(T1,T2) .GT. 1.0E-4_LDP*VMAX_IM(LS) .AND.
	3                 KN_DUMP_NS .LT. 2000)THEN
	                  KN_DUMP_NS=KN_DUMP_NS+1
	                  WRITE(LUER,'(A,I6,A,I4,A,I4,A,I5,4(A,ES11.4))')
	1                 ' KNSTOR M f=',FREQ_IDX_ITER,' r=',LS,' k=',K,
	2                 ' i=',I,' st=',T2,' sv=',T1,' rel=',
	3                 ABS(T1-T2)/T2,' sig=',SIGMA_TRUE_IN(K)
	                END IF
	              ELSE IF(T1 .GT. 1.0E-4_LDP*VMAX_IM(LS))THEN
	                FG_GS_NCONV=FG_GS_NCONV+1
	                IF(FG_GS_MAXCHG .LT. 1.0_LDP)THEN
	                  FG_GS_MAXCHG=1.0_LDP
	                  FG_GS_ARGK=K;  FG_GS_ARGR=LS
	                  FG_GS_ARGL=FREQ_IDX_ITER
	                END IF
!
! Same P-side branch note: true symmetric value, not the 1-pin.
!
	                CALL FG_SYM_ACC(FG_DSYM_VAL(T1,T2,
	1            1.0E-4_LDP*VMAX_IM(LS)),K,LS,FREQ_IDX_ITER,2)
	              END IF
	            END IF
	            IF(T2 .GT. 0.0_LDP)THEN
	              I_M_DEPTH_NEXT(KC,LS,FREQ_IDX_ITER)=
	1              T2+INEXT_RELAX*(T1-T2)
	            ELSE
	              I_M_DEPTH_NEXT(KC,LS,FREQ_IDX_ITER)=T1
	            END IF
!
! WP-5 [KN_OMEGA_SGN]: same residual capture for the M channel --
! the Aitken vector concatenates both directions' slots. Same T2=0
! skip as the P channel.
!
	            IF(KN_OMEGA_SGN .AND. ALLOCATED(FG_OSGN_C1M) .AND.
	1            T2 .GT. 0.0_LDP)THEN
	              FG_OSGN_C1M(KC,LS)=T1
	              FG_OSGN_C2M(KC,LS)=T2
	              FG_OSGN_DM(KC,LS)=
	1              MAX(T2,1.0E-4_LDP*VMAX_IM(LS))
	              FG_OSGN_TM(KC,LS)=.TRUE.
	            END IF
	          END IF
	        END DO
	      END IF
	    END DO
	  END IF
!
! Code-audit diagnostic (15-Sep-2026): check the I_NEXT depth mapping
! once per grid definition, on the first frequency of a sweep. The
! mapping itself is verified unconditionally -- a non-finite ray radius
! or coupling coefficient at a compressing-slot point reports an ERROR.
! No radius-vs-depth equality test: most ray points sit between depth
! nodes and the read side interpolates between the bracketing depths
! (KC1/KC2), so R_RAY!=R(K2) is normal. The full table (O(NP*NI)
! lines) only prints when PRINT_KNOP_DEBUG=T; on fine ray grids it
! floods OUTGEN otherwise.
!
	  IF(HAS_COMPRESSING .AND. FREQ_IDX_ITER .EQ. 1 .AND.
	1   .NOT. INEXT_MAP_PRINTED)THEN
	    INEXT_MAP_PRINTED=.TRUE.
	    J=ERROR_LU()
	    N_MAP_BAD=0
	    IF(PRINT_KNOP_DEBUG)THEN
	      WRITE(J,'(/,A)')
	1     ' ============ I_NEXT depth-mapping diagnostic (first freq of sweep) ============'
	      WRITE(J,'(A)')
	1     'Read-side map (ray point -> sparse I_NEXT slot):'
	    END IF
	    DO LS=1,NP
	      IF(PRINT_KNOP_DEBUG)THEN
	        WRITE(J,'(A,I6,A,I6)')'  Ray LS=',LS,'  NI_RAY=',NI_RAY(LS)
	        WRITE(J,'(A)')
	1       '      I  RAY_PNT      K     K2     KC'//
	1       '       R_RAY(I)       R(K2)          GAM'
	      END IF
	      DO I=1,NI_RAY(LS)
	        K=RAY_PNT(I,LS)-ND_ADD
	        K2=K
	        IF(K .GE. 1 .AND. K .LT. ND)THEN
	          IF(ABS(R_RAY(I,LS)-R(K+1)) .LT.
	1             ABS(R_RAY(I,LS)-R(K)))K2=K+1
	        END IF
	        KC=0
	        IF(K2 .GE. 1 .AND. K2 .LE. ND)KC=COMP_DEPTH_IDX(K2)
	        IF(KC .GE. 1)THEN
	          IF(.NOT.(ABS(R_RAY(I,LS)) .LE. HUGE(1.0_LDP)) .OR.
	1           .NOT.(ABS(GAM(I,LS)) .LE. HUGE(1.0_LDP)))
	2             N_MAP_BAD=N_MAP_BAD+1
	          IF(PRINT_KNOP_DEBUG)WRITE(J,'(5I7,3ES15.6)')
	1              I,RAY_PNT(I,LS),K,K2,KC,R_RAY(I,LS),R(K2),GAM(I,LS)
	        END IF
	      END DO
	    END DO
	    IF(PRINT_KNOP_DEBUG)THEN
	      WRITE(J,'(A)')
	1     'Write-side map (depth K -> J_PNT ray point), LS=1 and LS=NP:'
	      WRITE(J,'(A)')
	1     '      K     KC     LS    J_PNT'//
	1     '       R(K)           R_RAY(J_PNT)'
	      DO K=1,ND
	        KC=COMP_DEPTH_IDX(K)
	        IF(KC .GE. 1)THEN
	          DO LS=1,NP,MAX(1,NP-1)
	            I=J_PNT(K,LS)
	            IF(I .GE. 1 .AND. I .LE. NI_RAY(LS))THEN
	              WRITE(J,'(4I7,2ES15.6)')K,KC,LS,I,R(K),R_RAY(I,LS)
	            END IF
	          END DO
	        END IF
	      END DO
	      WRITE(J,'(/,A)')' ===================== END I_NEXT depth-mapping diagnostic ====================='
	    END IF
	    IF(N_MAP_BAD .GT. 0)THEN
	      WRITE(J,'(A,I8,A)')
	1     'ERROR: I_NEXT depth-mapping found',N_MAP_BAD,
	2     ' anomalous ray point(s): NaN/Inf in R_RAY or GAM'
	      FLUSH(J)
	    END IF
	  END IF
!
! edited by Sean Brennan
!	  IF(NEW_FREQ)THEN
!	     WRITE(117,*)FREQ
!	     DO LS=1,NP
!	       WRITE(117,'(5ES15.6)')P(LS),I_M_PREV(1,LS),I_P_PREV(1,LS), I_M_PREV(2,LS),I_P_PREV(2,LS)
!	     END DO
!	  END IF
!
	END IF				!Solution method
	CALL TUNE(2,'FG_SOL_INT')
!
!
!***************************************************************************
!***************************************************************************
!
!
! Zero boundary conditions.
!
	HBC=0.0_LDP			!H/J at model outer boundary.
	NBC=0.0_LDP			!N/J at model outer boundary.
	IN_HBC=0.0_LDP
!
! Initialize intensity matrices.
!
	JNU_STORE(:)=0.0_LDP			!1:ND
	HNU_STORE(:)=0.0_LDP
	KNU_STORE(:)=0.0_LDP
	NNU_STORE(:)=0.0_LDP
!
! J and K are always evaluated on the nodes.
!
	CALL TUNE(1,'J_LOOP')
	DO LS=1,NP
	  DO I=1,MIN(ND,ND-(LS-NC-1))
	    K=J_PNT(I,LS)
	    JNU_STORE(I)=JNU_STORE(I)+JQW(I,LS)*AV(K,LS)
	    KNU_STORE(I)=KNU_STORE(I)+KQW(I,LS)*AV(K,LS)
	  END DO
	END DO
!
! Diagonal Olson-Auer-Buchler approximate Lambda operator from the
! actual formal solution. Loop bounds, weights JQW(I,LS) and the
! J_PNT depth->ray mapping are IDENTICAL to the JNU_STORE accumulation
! above, so ALO_DJD* are exactly dJ/dETA and dJ/dCHI diagonal
! sensitivities of the computed JNU_STORE.
!
! For ray node K on ray LS:
!   dI_M(K)/dS'(K) = A2(K-1,LS) (K>=2; 0 at the outer boundary K=1)
!   dI_P(K)/dS'(K) = A2(K,LS) (K<=NI-1)
!   at K=NI: non-core rays (LS>NC) and ZERO_FLUX/PNT_SRCE boundaries
!     have I_P(NI)=I_M(NI), so dI_P/dS' = dI_M/dS' = A2(NI-1,LS);
!     core rays with DIFFUSION/RAY inner boundary have I_P(NI)=I_CORE
!     (independent of S'), so dI_P/dS' = 0.
! AV(K,LS)=0.5*(I_P+I_M) => dAV/dS' = 0.5*(dI_P/dS' + dI_M/dS').
! With S'_dir = ETA/chi_hat + Q_dir*I_upwind and both terms proportional
! to 1/chi_hat: dS'_dir/dETA = 1/chi_hat and dS'_dir/dCHI = -S'_dir/chi_hat
! (dir = M,P; the inward and outward modified sources differ because
! their upwind intensities I_M_PREV / I_P_PREV differ).
!
! chi_hat, S'_M and S'_P are OMP-PRIVATE inside the ray loop; the
! per-ray captures ALO_CHIHAT_RAY / ALO_SPR_M_RAY / ALO_SPR_P_RAY are
! written there (each thread owns its LS column) and read here.
!
! This block runs in the serial J_LOOP, so no OpenMP race exists.
! Only accumulated when the INTEGRAL sweep actually ran (AV valid);
! SOLUTION_METHOD guards are inherited via ALO_VALID below.
!
! edited by Sean Brennan
!
	IF(SOLUTION_METHOD .EQ. 'INTEGRAL' .AND.
	1   ALLOCATED(ALO_CHIHAT_RAY))THEN
	  DO LS=1,NP
	    NIR_ALO=NI_RAY(LS)
	    DO I=1,MIN(ND,ND-(LS-NC-1))
	      K=J_PNT(I,LS)
	      IF(K .GE. 1 .AND. K .LE. NIR_ALO)THEN
	        ALO_DIM=0.0_LDP
	        IF(K .GE. 2)ALO_DIM=A2(K-1,LS)
	        ALO_DIP=0.0_LDP
	        IF(K .LE. NIR_ALO-1)THEN
	          ALO_DIP=A2(K,LS)
	        ELSE IF(K .EQ. NIR_ALO .AND.
	1           (LS .GT. NC .OR.
	1            INNER_BND_METH .EQ. 'ZERO_FLUX' .OR.
	1            INNER_BND_METH .EQ. 'PNT_SRCE'))THEN
	          ALO_DIP=ALO_DIM
	        END IF
	        ALO_DAV=0.5_LDP*(ALO_DIP+ALO_DIM)
	        LAMSTAR_DIAG(I)=LAMSTAR_DIAG(I)+JQW(I,LS)*ALO_DAV
	        IF(ALO_CHIHAT_RAY(K,LS) .GT. 0.0_LDP)THEN
	          ALO_DJDETA(I)=ALO_DJDETA(I)+
	1             JQW(I,LS)*ALO_DAV/ALO_CHIHAT_RAY(K,LS)
	          ALO_DJDCHI(I)=ALO_DJDCHI(I)-
	1             JQW(I,LS)*0.5_LDP*
	1             (ALO_DIP*ALO_SPR_P_RAY(K,LS)+
	1              ALO_DIM*ALO_SPR_M_RAY(K,LS))/ALO_CHIHAT_RAY(K,LS)
	        END IF
!
! Tridiagonal off-diagonals [SOL_METH=TRI], ported from
! FG_J_CMF_V13 (this solver's recurrence is identical:
! I_M(I+1)=I_M(I)*A0+S'(I)*A1+S'(I+1)*A2 and the mirror for I_P).
! The inward I_M(K) carries the source at ray node K-1 (mapped to
! depth I-1): dI_M(K)/dS'(K-1) = A1(K-1) plus the term propagated
! through I_M(K-1), A0(K-1)*dI_M(K-1)/dS'(K-1) = A0(K-1)*A2(K-2).
! At the innermost node of a reflected ray (LS>NC) or a
! ZERO_FLUX/PNT_SRCE inner boundary, I_P=I_M so the response
! doubles -- same doubling the diagonal applies.  For a DIFFUSION
! inner boundary I_P(NI)=I_CORE is independent of S', so the
! outward half contributes nothing there.
!
	        IF(K .GE. 2)THEN
	          ALO_M=A1(K-1,LS)
	          IF(K .GE. 3)ALO_M=ALO_M+A0(K-1,LS)*A2(K-2,LS)
	          IF(K .EQ. NIR_ALO .AND.
	1             (LS .GT. NC .OR.
	1              INNER_BND_METH .EQ. 'ZERO_FLUX' .OR.
	1              INNER_BND_METH .EQ. 'PNT_SRCE'))THEN
	            ALO_M=ALO_M
	          ELSE
	            ALO_M=0.5_LDP*ALO_M
	          END IF
	          IF(ALO_CHIHAT_RAY(K-1,LS) .GT. 0.0_LDP)THEN
	            ALO_DJDETA_M(I)=ALO_DJDETA_M(I)+
	1               JQW(I,LS)*ALO_M/ALO_CHIHAT_RAY(K-1,LS)
	            ALO_DJDCHI_M(I)=ALO_DJDCHI_M(I)-
	1               JQW(I,LS)*ALO_M*ALO_SPR_M_RAY(K-1,LS)/
	1               ALO_CHIHAT_RAY(K-1,LS)
	          END IF
	        END IF
!
! The outward I_P(K) carries the source at ray node K+1 (mapped to
! depth I+1): dI_P(K)/dS'(K+1) = A1(K) plus the propagated
! A0(K)*dI_P(K+1)/dS'(K+1) = A0(K)*A2(K+1).  At K=NI-1 the
! propagated part uses the inner-node response: A2(NI-1) when
! I_P(NI)=I_M(NI) (reflected rays and ZERO_FLUX/PNT_SRCE), zero
! under DIFFUSION (I_CORE independent of S').
!
	        IF(K .LE. NIR_ALO-1)THEN
	          ALO_P=A1(K,LS)
	          IF(K .LE. NIR_ALO-2)THEN
	            ALO_P=ALO_P+A0(K,LS)*A2(K+1,LS)
	          ELSE IF(LS .GT. NC .OR.
	1             INNER_BND_METH .EQ. 'ZERO_FLUX' .OR.
	1             INNER_BND_METH .EQ. 'PNT_SRCE')THEN
	            ALO_P=ALO_P+A0(K,LS)*A2(K,LS)
	          END IF
	          ALO_P=0.5_LDP*ALO_P
	          IF(ALO_CHIHAT_RAY(K+1,LS) .GT. 0.0_LDP)THEN
	            ALO_DJDETA_P(I)=ALO_DJDETA_P(I)+
	1               JQW(I,LS)*ALO_P/ALO_CHIHAT_RAY(K+1,LS)
	            ALO_DJDCHI_P(I)=ALO_DJDCHI_P(I)-
	1               JQW(I,LS)*ALO_P*ALO_SPR_P_RAY(K+1,LS)/
	1               ALO_CHIHAT_RAY(K+1,LS)
	          END IF
	        END IF
	      END IF
	    END DO
	  END DO
	  ALO_VALID=.TRUE.
	  ALO_TRI_VALID=.TRUE.
!
	  IF(INIT)THEN
	    LAMSTAR_MIN=LAMSTAR_DIAG(1)
	    LAMSTAR_MAX=LAMSTAR_DIAG(1)
	    N_OUT_LAMSTAR=0
	    DO I=1,ND
	      LAMSTAR_MIN=MIN(LAMSTAR_MIN,LAMSTAR_DIAG(I))
	      LAMSTAR_MAX=MAX(LAMSTAR_MAX,LAMSTAR_DIAG(I))
	      IF(LAMSTAR_DIAG(I) .LE. 0.0_LDP .OR.
	1         LAMSTAR_DIAG(I) .GT. 1.0_LDP)N_OUT_LAMSTAR=N_OUT_LAMSTAR+1
	    END DO
	    IF(N_OUT_LAMSTAR .GT. 0)THEN
	      CALL ILF_KVB(LUER,' LAMSTAR_DIAG:',3,
	1     (/'min          ','max          ','outside (0,1]'/),
	2     (/ILF_VR(LAMSTAR_MIN,4),ILF_VR(LAMSTAR_MAX,4),
	3     ILF_VI(N_OUT_LAMSTAR)/))
	    END IF
	  END IF
	END IF
!
! This procedure works for the INTEGRAL or DIFFERENCE approach.
!
	DO LS=1,NP
	  K=J_PNT(1,LS)
!
! T1/T2 are the outward/inward boundary intensities I+ = AV + CV_BOUND
! and I- = AV - CV_BOUND. A negative value is unphysical -- the
! formal solution produced a moment decomposition that cannot be a
! real intensity pair -- so the floor is now counted in
! FG_N_NEG_BND_I rather than silently absorbed into JMIN_OB.
! .NOT.(.GE.0) also traps NaN/Inf from a corrupted AV or CV_BOUND.
!
	  T1=AV(K,LS)+CV_BOUND(LS)
	  IF(.NOT.(T1 .GE. 0.0_LDP))THEN
	    FG_N_NEG_BND_I=FG_N_NEG_BND_I+1
	    T1=0.0_LDP
	  END IF
	  T2=AV(K,LS)-CV_BOUND(LS)
	  IF(.NOT.(T2 .GE. 0.0_LDP))THEN
	    FG_N_NEG_BND_I=FG_N_NEG_BND_I+1
	    T2=0.0_LDP
	  END IF
	  JPLUS_OB=JPLUS_OB+JQW(1,LS)*T1
	  HPLUS_OB=HPLUS_OB+HQW(1,LS)*T1
	  KPLUS_OB=KPLUS_OB+KQW(1,LS)*T1
	  NPLUS_OB=NPLUS_OB+NQW(1,LS)*T1
	  JMIN_OB=JMIN_OB+JQW(1,LS)*T2
	  HMIN_OB=HMIN_OB+HQW(1,LS)*T2
	  KMIN_OB=KMIN_OB+KQW(1,LS)*T2
	  NMIN_OB=NMIN_OB+NQW(1,LS)*T2
	END DO
!
! Boundary identity audit: since AV=(I_P+I_M)/2 is accumulated with
! the same JQW weights, JNU_STORE(1) must equal 0.5*(JPLUS+JMIN) and
! KNU_STORE(1) likewise. Any residual means a floored intensity or
! a corrupted CV_BOUND entered the sums -- counted as a boundary
! failure in FG_N_BND_IDENT. H and N are not checked this way: on
! the midpoint convention HNU_AT_OB uses H_PNT, not J_PNT, so the
! residual there measures definition, not corruption.
!
	T1=ABS(JNU_STORE(1)-0.5_LDP*(JPLUS_OB+JMIN_OB))/
	1   MAX(JNU_STORE(1),0.5_LDP*(JPLUS_OB+JMIN_OB),1.0E-300_LDP)
	T2=ABS(KNU_STORE(1)-0.5_LDP*(KPLUS_OB+KMIN_OB))/
	1   MAX(ABS(KNU_STORE(1)),0.5_LDP*(KPLUS_OB+KMIN_OB),
	2        1.0E-300_LDP)
	FG_MAX_BND_RES=MAX(FG_MAX_BND_RES,T1,T2)
	IF(T1 .GT. 1.0E-03_LDP .OR. T2 .GT. 1.0E-03_LDP)
	1   FG_N_BND_IDENT=FG_N_BND_IDENT+1
!
	DO LS=1,NC+1
	  K=J_PNT(ND,LS)
	  T1=AV(K,LS)-0.5_LDP*I_M_IN_BND(LS)
	  T2=I_M_IN_BND(LS)
	  JPLUS_IB = JPLUS_IB+JQW(ND,LS)*T1
	  HPLUS_IB = HPLUS_IB+HQW(ND,LS)*T1
	  KPLUS_IB = KPLUS_IB+KQW(ND,LS)*T1
	  NPLUS_IB = NPLUS_IB+NQW(ND,LS)*T1
	   JMIN_IB = JMIN_IB +JQW(ND,LS)*T2
	   HMIN_IB = HMIN_IB +HQW(ND,LS)*T2
	   KMIN_IB = KMIN_IB +KQW(ND,LS)*T2
	   NMIN_IB = NMIN_IB +NQW(ND,LS)*T2
	END DO
!
! Evaluate the H & N moments. These may be evaluated at the nodes,
! or at the node midpoints, depending on the solution technique.
!
! With the integral technique, H & N are evaluated at the nodes.
!
	IF(SOLUTION_METHOD .EQ. 'INTEGRAL')THEN
          IF(DEFINE_AT_MID_POINTS)THEN
	    DO LS=1,NP
	      DO I=1,MIN(ND,ND-(LS-NC-1))-1
                K=H_PNT(I,LS)
                T2=0.5_LDP*(R(I)+R(I+1))
                T1=(T2-R_RAY(K,LS))/(R_RAY(K+1,LS)-R_RAY(K,LS))
                HNU_STORE(I)=HNU_STORE(I)+HMIDQW(I,LS)*((1.0_LDP-T1)*CV(K,LS)+T1*CV(K+1,LS))
                NNU_STORE(I)=NNU_STORE(I)+NMIDQW(I,LS)*((1.0_LDP-T1)*CV(K,LS)+T1*CV(K+1,LS))
              END DO
            END DO
	    HNU_AT_OB=0.0_LDP; NNU_AT_OB=0.0_LDP
	    DO LS=1,NP
	      K=H_PNT(1,LS)
	      HNU_AT_OB=HNU_AT_OB+HQW(1,LS)*CV(K,LS)
	      NNU_AT_OB=NNU_AT_OB+NQW(1,LS)*CV(K,LS)
	    END DO
	    HN_DEF_ON_NODES=.FALSE.
	  ELSE
	    HN_DEF_ON_NODES=.TRUE.
	    DO LS=1,NP
	      DO I=1,MIN(ND,ND-(LS-NC-1))
	        K=J_PNT(I,LS)
	        HNU_STORE(I)=HNU_STORE(I)+HQW(I,LS)*CV(K,LS)
	        NNU_STORE(I)=NNU_STORE(I)+NQW(I,LS)*CV(K,LS)
	      END DO
	      IPLUS_P(LS)=2.0_LDP*CV_BOUND(LS)
	    END DO
	    HNU_AT_OB=HNU_STORE(1); NNU_AT_OB=NNU_STORE(1)
	    HNU_AT_IB=HNU_STORE(ND); NNU_AT_IB=NNU_STORE(ND)
	  END IF
	ELSE
!
! With the DIFFERENCE technique, H & N are evaluated at the midpoints
! of the nodes. We only need to interpolate when we have included
! additional points along each ray.
!
	  HN_DEF_ON_NODES=.FALSE.
	  DO LS=1,NP
	    DO I=1,MIN(ND,ND-(LS-NC-1))-1
	      K=H_PNT(I,LS)
	      T2=0.5_LDP*(R(I)+R(I+1))
	      T1=( 2.0_LDP*T2-(R_RAY(K,LS)+R_RAY(K+1,LS)) )/(R_RAY(K+2,LS)-R_RAY(K,LS))
	      HNU_STORE(I)=HNU_STORE(I)+HMIDQW(I,LS)*((1.0_LDP-T1)*CV(K,LS)+T1*CV(K+1,LS))
	      NNU_STORE(I)=NNU_STORE(I)+NMIDQW(I,LS)*((1.0_LDP-T1)*CV(K,LS)+T1*CV(K+1,LS))
	    END DO
	  END DO			!End do LS
!
	  HNU_AT_OB=0.0_LDP; NNU_AT_OB=0.0_LDP
	  DO LS=1,NP
	    HNU_AT_OB=HNU_AT_OB+CV_BOUND(LS)*HQW(1,LS)
	    NNU_AT_OB=NNU_AT_OB+CV_BOUND(LS)*NQW(1,LS)
	    IPLUS_P(LS)=2.0_LDP*CV_BOUND(LS)
	  END DO
	  IF(INNER_BND_METH .EQ. 'DIFFUSION')THEN
	    HNU_AT_IB=DBB/R(ND)/CHI_RAY(NI)/3.0_LDP
	    NNU_AT_IB=DBB/R(ND)/CHI_RAY(NI)/5.0_LDP
	  ELSE IF(INNER_BND_METH .EQ. 'PNT_SRCE')THEN
	    HNU_AT_IB=0.0_LDP; NNU_AT_IB=0.0_LDP
	    DO LS=1,NC_PNT_SRCE
	      HNU_AT_IB=HNU_AT_IB+0.5_LDP*IC*HQW(ND,LS)
	      NNU_AT_IB=NNU_AT_IB+0.5_LDP*IC*NQW(ND,LS)
	    END DO
	  ELSE IF(INNER_BND_METH .EQ. 'ZERO_FLUX')THEN
	    HNU_AT_IB=0.0_LDP
	    NNU_AT_IB=0.0_LDP
	  ELSE
	    HNU_AT_IB=0.0_LDP; NNU_AT_IB=0.0_LDP
	    DO LS=1,NC+1
	      HNU_AT_IB=HNU_AT_IB+0.5_LDP*(IC-I_M_IN_BND(LS))*HQW(ND,LS)
	      NNU_AT_IB=NNU_AT_IB+0.5_LDP*(IC-I_M_IN_BND(LS))*NQW(ND,LS)
	    END DO
	  END IF
	END IF
!
! Get boundary conditons for moment calculations.
!
	IN_HBC=0.0_LDP
	DO LS=1,NC+1
	   IN_HBC=IN_HBC + HQW(ND,LS)*I_M_IN_BND(LS)
	END DO
!
	CALL TUNE(2,'J_LOOP')
!
!
!
! Compute the boundary Eddington factors.
!
! Clamp only NaN and NEGATIVE JNU_STORE at all depths BEFORE computing
! FEDD or boundary conditions. This prevents NaN from propagating into
! FEDD (KNU/JNU) and thence into the BA matrix via VAR_MOM_J_CMF_V12.
! The .NE. self-comparison catches NaN (NaN /= NaN is TRUE in IEEE-754).
!
! ROOT-CAUSE FIX (2026-09-10): The previous condition JNU_STORE < 1.0E-30
! caught legitimately small EUV intensities (e.g. at 120 Angstrom the
! Wien tail is far below 1.0E-30 for T ~ 5000-10000 K). This produced
! ~600k false "NaN/negative JNU" clamps per sweep, all at the first
! (highest) CMF frequency, and the count INCREASED across great iterations
! because the clamped value (1.0E-30) was orders of magnitude ABOVE the
! physical intensity, feeding back an unphysical EUV boost. V13 only
! checks JNU_STORE < 0 (negative), not small positive. This change
! matches V13: only NaN and negative values are clamped; small positive
! values pass through unchanged. A separate FEDD guard below prevents
! division by a genuinely tiny JNU_STORE.
!
! edited by Sean Brennan
	DO I=1,ND
	  IF(JNU_STORE(I) .LT. 0.0_LDP .OR.
	1    JNU_STORE(I) .NE. JNU_STORE(I))THEN
!$OMP ATOMIC
! edited by Sean Brennan
	    N_NAN_JNU=N_NAN_JNU+1
	    JNU_STORE(I)=1.0E-30_LDP
!
! Phase 2 first-occurrence diagnostic for JNU failure.
! This catches NaN/negative J that propagated through the angular integration.
!$OMP CRITICAL(FIRST_FAIL_CRIT)
      IF(.NOT. FIRST_FAIL_FOUND)THEN
        FIRST_FAIL_FOUND=.TRUE.
        FIRST_FAIL_TYPE=3
        J=ERROR_LU()
        WRITE(J,'(/,A)')' ==================== PHASE 2: FIRST NUMERICAL FAILURE (JNU) ==================='
        WRITE(J,*)"Type: JNU_STORE negative or NaN (after angular integration)"
        WRITE(J,"(A,I8)")"  Freq index: ",FREQ_IDX_ITER
        WRITE(J,"(A,ES16.8)")"  Frequency: ",FREQ
        WRITE(J,"(A,I6)")"  Depth index (I): ",I
        WRITE(J,"(A,ES16.8)")"  JNU_STORE (failed): ",JNU_STORE(I)
        WRITE(J,"(A,ES16.8)")"  R: ",R(I)
        WRITE(J,"(A,ES16.8)")"  V: ",V(I)
        WRITE(J,"(A,ES16.8)")"  SIGMA_TRUE: ",SIGMA_TRUE_IN(I)
        WRITE(J,"(A,ES16.8)")"  IC (inner bnd): ",IC
        WRITE(J,"(A,ES16.8)")"  DBB: ",DBB
        WRITE(J,"(A,I6)")"  N_NEG_INT (this freq): ",N_NEG_INT
        WRITE(J,"(A,I6)")"  N_NAN_JNU (this freq): ",N_NAN_JNU
        WRITE(J,*)"  NOTE: JNU failure after I_M/I_P did NOT trigger first."
        WRITE(J,*)"  This means the angular integration produced the NaN."
        WRITE(J,'(/,A)')' ========================== END PHASE 2 FIRST FAILURE =========================='
      END IF
!$OMP END CRITICAL(FIRST_FAIL_CRIT)
! V4 diagnostic (2026-09-09): accumulate depth histogram
	    IF(ALLOCATED(JNU_CLAMP_DEPTH))JNU_CLAMP_DEPTH(I)=JNU_CLAMP_DEPTH(I)+1
! Sample frequency values (first 10000 events only)
	    IF(JNU_CLAMP_FREQ_CNT .LT. JNU_CLAMP_FREQ_MAX)THEN
	      JNU_CLAMP_FREQ_CNT=JNU_CLAMP_FREQ_CNT+1
	      JNU_CLAMP_FREQ_VALS(JNU_CLAMP_FREQ_CNT)=FREQ
	      JNU_CLAMP_FREQ_LAMS(JNU_CLAMP_FREQ_CNT)=2.99792458E+18_LDP/FREQ/1.0E+15_LDP
	    END IF
	  END IF
	END DO
!
! edited by Sean Brennan
! Boundary-closure audit. Two distinct quantities share the name
! HBC: (i) the measured closure HNU_AT_OB/JNU_STORE(1), computed on
! the floored boundary J below and passed through to HBC_CMF so
! HFLUX_AT_OB keeps reporting the measured flux; (ii) the validated
! closure the moment solver's boundary row uses (HBC_ROW), where a
! negative or NaN value is replaced by the physical H(1)=0 closure
! and counted in MOM_BND_HBC_FL. Flooring J first means the
! reported HBC can be finite-but-huge or negative when the formal
! solution underflows; FG_N_BADHBC counts those cases. The
! asymmetry is deliberate: the raw value is an observable
! diagnostic, the floored value is the operator input.
!
	FG_MIN_JBND=MIN(FG_MIN_JBND,JNU_STORE(1))
	IF(JNU_STORE(1) .LT. 1.0E-30_LDP)JNU_STORE(1)=1.0E-30_LDP
!
! Inner-boundary Eddington IN_HBC = <mu*I_in>/(2*J(ND)-IC). The old
! guard floored only |denom| < 1e-30, which is scale-blind: a small
! but nonzero signed denominator (J(ND) ~ IC/2 cancellation) produced
! an arbitrarily large or negative IN_HBC that then entered
! TB_NM(ND)=F/DTAU+IN_HBC and XM_NM(ND)=R^2*IC*(0.25+0.5*IN_HBC) in
! the moment solver. Floor the denominator relative to the terms
! forming it, and validate the ratio into the physical range [0,1]
! (|mu| <= 1); an unusable measurement falls back to 0.5, the
! hemispheric mean of |mu| for incident radiation -- the same
! degenerate-Eddington-replaced-by-physical-closure policy as the
! MOM HBC_ROW floor. The .NOT.(.GE.) tests also catch NaN.
! (Oct-2026 IN_HBC guard fix)
!
	DENOM_IN=2.0_LDP*JNU_STORE(ND)-IC
	DENOM_SCL=MAX(ABS(IC),2.0_LDP*JNU_STORE(ND),1.0E-30_LDP)
	IF(ABS(DENOM_IN) .LT. 1.0E-6_LDP*DENOM_SCL)THEN
	  IN_HBC=0.5_LDP
	ELSE
	  IN_HBC=IN_HBC/DENOM_IN
	END IF
	IF(.NOT.(IN_HBC .GE. 0.0_LDP))IN_HBC=0.5_LDP
	IF(.NOT.(IN_HBC .LE. 1.0_LDP))IN_HBC=0.5_LDP
	HBC=HNU_AT_OB/JNU_STORE(1)
	NBC=NNU_AT_OB/JNU_STORE(1)
	IF(.NOT. (ABS(HBC) .LE. HUGE(HBC)))THEN
	  FG_N_BADHBC=FG_N_BADHBC+1
	ELSE
	  FG_MAX_HBC=MAX(FG_MAX_HBC,ABS(HBC))
	  IF(HBC .LT. 0.0_LDP)FG_N_BADHBC=FG_N_BADHBC+1
	END IF
	RETURNED_OUT_HBC=HBC
	RETURNED_IN_HBC=IN_HBC
!
! Compute the Eddington factor, F. This required in CMFGEN to
! compute the K moment (from J computed by MOM_J_CMF).
!
! FEDD guard (2026-09-10): With the per-depth clamp removed (only NaN
! and negative are clamped now), JNU_STORE can be arbitrarily small at
! EUV frequencies. KNU_STORE and JNU_STORE should be the same order
! of magnitude (both ~0 at EUV), so FEDD = KNU/JNU should be ~1/3.
! But if JNU_STORE is exactly zero or sub-tiny while KNU is not, FEDD
! could blow up. Guard: if JNU_STORE < 1.0E-30, set FEDD = 1/3
! (isotropic limit) and JNU = 1.0E-30 for downstream consumers.
! This matches V13's boundary floor philosophy without the per-depth
! clamp that caused the false EUV cascade.
!
! edited by Sean Brennan
!
	DO I=1,ND
	  IF(JNU_STORE(I) .LT. 1.0E-30_LDP)THEN
	    JNU(I)=1.0E-30_LDP
	    FEDD(I)=1.0_LDP/3.0_LDP
	  ELSE
	    JNU(I)=JNU_STORE(I)
	    FEDD(I)=KNU_STORE(I)/JNU_STORE(I)
	  END IF
	END DO
!
! Store frequencies at which errors occurred, and give an indication of the
! error.
!
	DO J=1,N_ERR_MAX
	  IF(.NOT. NEG_AV_VALUE)EXIT
	  IF(FG_ERR_ON_FREQ(J) .EQ. FREQ)THEN
	    FG_ERR_TYPE(J)=FG_ERR_TYPE(J)+1
	    NEG_AV_VALUE=.FALSE.
	  ELSE IF(J .EQ. FG_ERR_CNT+1)THEN
	    FG_ERR_CNT=J
	    FG_ERR_TYPE(J)=1
	    FG_ERR_ON_FREQ(J)=FREQ
	    NEG_AV_VALUE=.FALSE.
	  END IF
	END DO
!
! This will only output IP_FG_DATA if a file IP_FG_DATA exists.
! This is only for debugging purposes.
!
        ACCESS_F=5
	LU_IP=56
        IF(INIT)THEN
	  INQUIRE(FILE='IP_FG_DATA',EXIST=WRITE_IP)
	  IF(WRITE_IP)THEN
	    CALL DIR_ACC_PARS(REC_SIZE,UNIT_SIZE,WORD_SIZE,N_PER_REC)
            I=WORD_SIZE*(NP+1)/UNIT_SIZE
            CALL WRITE_DIRECT_INFO_V3(NP,I,'20-Aug-2000','IP_FG_DATA',LU_IP)
            OPEN(UNIT=LU_IP,FILE='IP_FG_DATA',FORM='UNFORMATTED',
	1         ACCESS='DIRECT',STATUS='UNKNOWN',RECL=I,IOSTAT=IOS)
!
! A failed direct-access open left WRITE_IP armed: every later
! REC write then hits an unopened unit on the production path.
! Fail closed instead -- IP_FG_DATA is an opt-in diagnostic file,
! so disabling it costs nothing.
!
	    IF(IOS .NE. 0)THEN
	      WRITE_IP=.FALSE.
	      WRITE(LUER,'(A,I8)')'IP_FG_DATA open failed, IOSTAT=',IOS
	    END IF
	    IF(WRITE_IP)THEN
	      FREQ_CNT=0
              WRITE(LU_IP,REC=3)ACCESS_F,FREQ_CNT,NP
              WRITE(LU_IP,REC=ACCESS_F)(P(I),I=1,NP)
	    END IF
	  END IF
	END IF
        IF(WRITE_IP)THEN
	  T1=0.0_LDP
          IF(FREQ_CNT .NE. 0)READ(LU_IP,REC=ACCESS_F+FREQ_CNT)(IBOUND(LS),LS=1,NP),T1
	  IF(T1 .NE. FREQ)FREQ_CNT=FREQ_CNT+1
          WRITE(LU_IP,REC=3)ACCESS_F,FREQ_CNT,NP
          WRITE(LU_IP,REC=ACCESS_F+FREQ_CNT)(CV_BOUND(LS),LS=1,NP),FREQ
        END IF
	CALL TUNE(2,'FG_BIG_SEC')
!
! Roll this frequency's clamp counts into the sweep totals so they are
! reported on the next INIT (see the block near the top of the routine).
! edited by Sean Brennan
!
	N_NEG_INT_SWEEP=N_NEG_INT_SWEEP+N_NEG_INT
	N_NAN_JNU_SWEEP=N_NAN_JNU_SWEEP+N_NAN_JNU
	N_SWEEP_CNT=N_SWEEP_CNT+1
!
! V4 diagnostic (2026-09-09): Write depth histogram and frequency samples
! to JNU_CLAMP_DIAG.txt after the first sweep of the first great iteration.
! This is a one-shot diagnostic - it writes once and never again.
! edited by Sean Brennan
! W18: gated on CONV_DIAG_LVL>=1 -- this write ran unconditionally on
! the production path on every cold start. IOSTAT checked so a
! failing open never wedges the sweep.
	IF(CONV_DIAG_LVL .GE. 1 .AND.
	1   JNU_CLAMP_DIAG_WRITTEN .EQ. 0 .AND. N_SWEEP_CNT .GE. NCF_IN)THEN
	  JNU_CLAMP_DIAG_WRITTEN=1
	  OPEN(UNIT=999,FILE='JNU_CLAMP_DIAG.txt',STATUS='REPLACE',
	1   ACTION='WRITE',IOSTAT=IOS)
	  IF(IOS .NE. 0)GOTO 9998
	  WRITE(999,'(A)')' ========== JNU Clamp Diagnostic (first sweep, first great iteration) =========='
	  WRITE(999,'(A,I8,A,I6,A)')'Total clamped: ',N_NAN_JNU_SWEEP,' over ',N_SWEEP_CNT,' frequencies'
	  WRITE(999,*)
	  WRITE(999,'(A)')' ---------- Depth histogram (depth, count, fraction of frequencies) ------------'
	  IF(ALLOCATED(JNU_CLAMP_DEPTH))THEN
	    DO I=1,ND
	      IF(JNU_CLAMP_DEPTH(I) .GT. 0)THEN
	        WRITE(999,'(I6,I8,F10.4)')I,JNU_CLAMP_DEPTH(I),
	1           DBLE(JNU_CLAMP_DEPTH(I))/DBLE(N_SWEEP_CNT)
	      END IF
	    END DO
	  END IF
	  WRITE(999,*)
	  WRITE(999,'(A,I6,A)')' ---------- Frequency samples (first ',JNU_CLAMP_FREQ_CNT,' events) ----------------------------'
	  WRITE(999,'(A)')'  Freq(10^15 Hz)   Lambda(Ang)   Depth_index'
	  DO I=1,MIN(JNU_CLAMP_FREQ_CNT,100)
	    WRITE(999,'(ES14.6,ES14.2)')JNU_CLAMP_FREQ_VALS(I),JNU_CLAMP_FREQ_LAMS(I)
	  END DO
	  WRITE(999,*)
	  WRITE(999,'(A)')' ------------------- Frequency histogram (binned by lambda) --------------------'
	  WRITE(999,'(A)')'  Lambda range (Ang)    Count'
	  DO I=1,20
	    LAM_MIN=120.0_LDP*10.0_LDP**(I*0.3_LDP)
	    LAM_MAX=120.0_LDP*10.0_LDP**((I+1)*0.3_LDP)
	    KC=0
	    DO J=1,JNU_CLAMP_FREQ_CNT
	      IF(JNU_CLAMP_FREQ_LAMS(J) .GE. LAM_MIN .AND.
	1         JNU_CLAMP_FREQ_LAMS(J) .LT. LAM_MAX)KC=KC+1
	    END DO
	    IF(KC .GT. 0)WRITE(999,'(F10.1,A,F10.1,I8)')LAM_MIN,' -',LAM_MAX,KC
	  END DO
	  CLOSE(999)
	  WRITE(LUER,'(A)')'JNU_CLAMP_DIAG.txt written (one-shot diagnostic)'
	END IF
	GOTO 9997
9998	WRITE(LUER,'(A)')'JNU_CLAMP_DIAG.txt open failed -- diagnostic skipped'
!
9997	CONTINUE
	RETURN
	END
!
! ==============================================================================
!  Compressing-branch coupling gate (audit fix, 10-Nov-2026).
!
!  Whether the +|GAM|/dln(nu) frequency coupling stays in the discrete
!  operator for a GAM<0 ray point. Before this gate existed the code
!  kept the implicit outflow in chi_hat while the source dropped the
!  explicit upwind inflow whenever the lagged donor slot was missing,
!  which put a sink into the equation that the discretisation never
!  wrote down. The coupling is kept only when the donor read in the
!  SOURCE_PRIME build can actually return a value, so both sides of
!  the coupling are present or absent together. A point with no donor
!  falls back to the plain chi operator (the field is taken locally
!  flat in frequency), the only consistent closure left.
!
!  Two cases keep the term. (a) FREQ_IDX_ITER+NM2 beyond the last
!  stored slot is a real red-edge boundary: outflow only, inflow
!  zero -- unreachable while NM_RAY is capped on-grid, kept for
!  safety. (b) a COMP_DEPTH_IDX slot on either bracketing depth.
!  HAS_COMPRESSING=F means no sparse store exists at all, so every
!  compressing point reverts.
!
!  GAM, RAY_PNT, COMP_DEPTH_IDX, FREQ_IDX_ITER, ND_ADD and
!  HAS_COMPRESSING are shared module state inside the OMP ray loop;
!  NM_RAY is OMP-private and ND/NCF_IN are routine arguments there, so
!  the caller passes those values in. [DO_NONMONO_KNOP] only.
! ==============================================================================
!
	LOGICAL FUNCTION KN_COUPLING_OK(I2,LS,NM2,NCF2,ND2)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	IMPLICIT NONE
	INTEGER I2,LS,NM2,NCF2,ND2,K2
	KN_COUPLING_OK=.TRUE.
	IF(GAM(I2,LS) .GE. 0.0_LDP)RETURN
	IF(FREQ_IDX_ITER+NM2 .GT. NCF2)RETURN
	KN_COUPLING_OK=.FALSE.
	IF(.NOT. HAS_COMPRESSING)RETURN
	K2=RAY_PNT(I2,LS)-ND_ADD
	IF(K2 .GE. 1 .AND. K2 .LE. ND2)THEN
	  IF(COMP_DEPTH_IDX(K2) .GE. 1)KN_COUPLING_OK=.TRUE.
	END IF
	IF(K2+1 .GE. 1 .AND. K2+1 .LE. ND2)THEN
	  IF(COMP_DEPTH_IDX(K2+1) .GE. 1)KN_COUPLING_OK=.TRUE.
	END IF
	RETURN
	END
!
! ==============================================================================
!  Gauss-Seidel I_NEXT restart/checkpoint routines (added 16-Sep-2026).
!
!  The in-place GS arrays I_P/I_M_DEPTH_NEXT hold a COMPLETE generation only
!  between frequency sweeps. They are checkpointed at every SCR_RITE_V2 call
!  (which always runs after the population solve, i.e. long after the sweep
!  completed), tagged with the NITSF value written to the POINT files. On
!  restart, SCR_READ_V2 returns that same NITSF and CMFGEN_SUB passes it to
!  SET_FG_GS_TAG, so a file is accepted only if it was written by the same
!  checkpoint event the population restart used.
!
!  File FGINEXT_GS (unformatted sequential):
!    rec 1: MAGIC, VERSION, TAG
!    rec 2: N_COMP, NP, NCF_IN, ND
!    rec 3-5: R(1:ND), V(1:ND), SIGMA(1:ND)
!    rec 6: COMP_DEPTH_IDX(1:ND)
!    rec 7: FG_GS_MAXCHG, FG_INEXT_CAPPED,
!           [appended W1-W9]: FG_GS_NDIV, FG_COMMIT_REJ, FG_DIV_HEAL,
!           FG_SW_MAXCHG, FG_SW_NCONV, FG_RF_DCHG
!           (prefix-compatible: readers pulling the original two
!           fields still succeed on the longer record)
!    rec 8: KN_FREQ(1:NCF_IN) (VERSION >= 3 only; the writer's
!           frequency grid -- needed so the OBS driver, which builds a
!           different grid, can remap I_NEXT in frequency)
!    rec 9: I_P_DEPTH_NEXT (N_COMP*NP*NCF_IN values; rec 8-10 skipped
!           if N_COMP=0)
!    rec 10: I_M_DEPTH_NEXT
!    rec 11: -MAGIC
!  Any read/validation failure leaves the arrays zeroed and I_NEXT_GS_OK
!  .FALSE. -> existing N_LAM_RWARM LAMBDA warm-up remains the fallback.
! ==============================================================================
!
	SUBROUTINE SET_FG_GS_TAG(N)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_GS_TAG_EXP
	IMPLICIT NONE
	INTEGER N
	FG_GS_TAG_EXP=N
	RETURN
	END
!
	SUBROUTINE SET_FG_GS_OBS_GRID(NU,NCF)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: GS_OBS_MODE,GS_NCF_OBS,GS_NU_OBS
	IMPLICIT NONE
	INTEGER NCF
	REAL(KIND=LDP) NU(NCF)
!
! Called by CMF_FLUX_SUB_V5 once its frequency grid is final and before
! the formal-solve loop starts. The OBS grid differs from the model
! grid that wrote FGINEXT_GS, so the solver's first-call init must use
! RESTORE_FG_INEXT_OBS (frequency remap) instead of the positional
! RESTORE_FG_INEXT_GS. NU is copied; the caller's array stays live.
!
	IF(ALLOCATED(GS_NU_OBS))DEALLOCATE(GS_NU_OBS)
	ALLOCATE(GS_NU_OBS(NCF))
	GS_NU_OBS(1:NCF)=NU(1:NCF)
	GS_NCF_OBS=NCF
	GS_OBS_MODE=.TRUE.
	RETURN
	END
!
! Return the restored-checkpoint maturity state for the N_LAM_RWARM
! warm-up decision in SOLVE_FOR_POPS. Kept as a subroutine (not a
! module USE) because new_main/mod_subs compiles before plane/ in the
! library build order, so module visibility is not available there.
!
!   GS_OK : a validated FGINEXT_GS generation was restored
!   CHG_FILE : last-sweep max relative change recorded in the file
!              (-1 when no checkpoint was read)
!   CAP_FILE : capped/non-finite write count recorded in the file
!
	SUBROUTINE GET_FG_GS_MATURITY(GS_OK,CHG_FILE,CAP_FILE,
	1                             MAXCHG,CAPPED,NBAD,NTOT,NCONV,
	2                             NDIV,NRAY,NBAD_BLK,
	3                             SW_MAXCHG,SW_NCONV,RF_DCHG,
	4                             NBAD_STAL,NBAD_PLAT,
	5                             SW_CAPPED,SW_CAPTOT,RF_CAPPED,
	6                             RF_ALLCONV,COMMIT_RES,NBAD_CM,
	7                             NTOT_CM)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     I_NEXT_GS_OK,FG_GS_CHG_FILE,FG_GS_CAP_FILE,
	2     FG_GS_MAXCHG,FG_INEXT_CAPPED,FG_GS_NBAD,FG_GS_NTOT,
	3     FG_GS_NCONV,FG_GS_NP,FG_GS_NDIV,FG_GS_NBAD_BLK,
	4     FG_SW_MAXCHG,FG_SW_NCONV,FG_RF_DCHG,FG_RF_PEND,
	5     FG_GS_NSTAL,FG_GS_NPLAT,FG_RF_FAILED,
	6     FG_SW_CAPPED,FG_SW_CAPTOT,FG_RF_CAPPED,
	7     FG_RF_ALL_CONV,FG_RF_COMMIT_RES,FG_GS_NBAD_CM,
	8     FG_GS_NTOT_CM
	IMPLICIT NONE
	LOGICAL GS_OK
	REAL(KIND=LDP) CHG_FILE,MAXCHG,SW_MAXCHG,RF_DCHG
	INTEGER CAP_FILE,CAPPED,NDIV,NRAY
	INTEGER*8 NBAD,NTOT,NCONV,NBAD_BLK,SW_NCONV
	INTEGER*8 NBAD_STAL,NBAD_PLAT
	INTEGER*8 SW_CAPPED,SW_CAPTOT,RF_CAPPED
!
! WP-3 [KN_GATE_COMMIT_RES] appended fields (26-Nov-2026):
! COMMIT_RES is the committed-state verify max-norm (-1 when no
! ray committed or the flag is off); NBAD_CM/NTOT_CM are the
! actually-written bad-cell census and its coverage (NTOT_CM=-1:
! no census -- the gate falls back to the legacy metrics).
!
	REAL(KIND=LDP) COMMIT_RES
	INTEGER*8 NBAD_CM,NTOT_CM
! RF_ALLCONV (Phase 2.17): the last completed refresh's all-ray
! verdict; the caller folds it into the final-acceptance gate so a
! provisional field can never certify as a converged solution.
	LOGICAL RF_ALLCONV
	GS_OK=I_NEXT_GS_OK
	CHG_FILE=FG_GS_CHG_FILE
	CAP_FILE=FG_GS_CAP_FILE
	MAXCHG=FG_GS_MAXCHG
	CAPPED=FG_INEXT_CAPPED
	NBAD=FG_GS_NBAD
	NTOT=FG_GS_NTOT
	NCONV=FG_GS_NCONV
!
! W1-W9 (17-Oct-2026): appended transfer fields -- the diverged-ray
! count (share-gated in SOLVE_FOR_POPS), the solved-ray count for
! that share, the best-pass bad census (W3 bulk floor), and the
! sweep-semantics drift the refresh used to clobber (W4).
!
	NDIV=FG_GS_NDIV
	NRAY=FG_GS_NP
	NBAD_BLK=FG_GS_NBAD_BLK
	SW_MAXCHG=FG_SW_MAXCHG
	SW_NCONV=FG_SW_NCONV
! A converged ray whose commit was vetoed still owes the retained
! field its proposed delta, so RF_DCHG exports committed-or-pending
! (audit Issue 3): GS_MAX_ALL cannot read mature while an accepted
! fixed point sits unwritten in a rejected verdict.
!
	RF_DCHG=MAX(FG_RF_DCHG,FG_RF_PEND)
!
! Fail closed on an aborted refresh (Nov-2026 audit): an allocation
! failure in the sibling-reference stage left the retained field
! unvalidated. Export a residual of 1.0 -- a real "not refreshed"
! state, above every tolerance -- so GS_MAX_ALL can never read
! mature on a field that was never built.
!
	IF(FG_RF_FAILED)RF_DCHG=MAX(RF_DCHG,1.0_LDP)
	NBAD_STAL=FG_GS_NSTAL
	NBAD_PLAT=FG_GS_NPLAT
!
! Same-census cap fields: sweep-only caps against sweep-store
! writes, refresh-only caps against the refresh significant-cell
! total. SOLVE_FOR_POPS picks the pair matching whichever side
! ran this iteration.
!
	SW_CAPPED=FG_SW_CAPPED
	SW_CAPTOT=FG_SW_CAPTOT
	RF_CAPPED=FG_RF_CAPPED
	RF_ALLCONV=FG_RF_ALL_CONV
	COMMIT_RES=FG_RF_COMMIT_RES
	NBAD_CM=FG_GS_NBAD_CM
	NTOT_CM=FG_GS_NTOT_CM
	RETURN
	END
!
! GET_FG_GS_RELAX: read-back for the GS_DRIFT_DIAG line in
! SOLVE_FOR_POPS -- the adaptive sweep-write factor, the
! cross-iteration residual history that drives it, and the
! in-sweep drift argmax cell. Diagnostic only; exports solver
! state unchanged.
!
	SUBROUTINE GET_FG_GS_RELAX(OMEGA,RESID_PRV,ARGK,ARGR,ARGL)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     INEXT_RELAX,KN_RF_RESID_PRV,
	2     FG_GS_ARGK,FG_GS_ARGR,FG_GS_ARGL
	IMPLICIT NONE
	REAL(KIND=LDP) OMEGA,RESID_PRV
	INTEGER ARGK,ARGR,ARGL
	OMEGA=INEXT_RELAX
	RESID_PRV=KN_RF_RESID_PRV
	ARGK=FG_GS_ARGK
	ARGR=FG_GS_ARGR
	ARGL=FG_GS_ARGL
	RETURN
	END
!
! GET_FG_SW_SYM: read-back of the snapshot symmetric sweep drift
! and its argmax cell (depth, ray, frequency, channel 1=P 2=M).
! Diagnostic only; never enters a convergence gate.
!
	SUBROUTINE GET_FG_SW_SYM(SYM,ARGK,ARGR,ARGL,ARGC)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     FG_SW_MAXSYM,FG_SW_SYMK,FG_SW_SYMR,FG_SW_SYML,
	2     FG_SW_SYMC
	IMPLICIT NONE
	REAL(KIND=LDP) SYM
	INTEGER ARGK,ARGR,ARGL,ARGC
	SYM=FG_SW_MAXSYM
	ARGK=FG_SW_SYMK
	ARGR=FG_SW_SYMR
	ARGL=FG_SW_SYML
	ARGC=FG_SW_SYMC
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_BADID_MERGE_V1 (diagnostic, [KN_BADID]): serial merge of the
! per-(ray,channel) last-pass bad-cell id lists into one sorted
! unique census, then a two-pointer diff against the previous
! refresh's census. Reports ncur/nprev/intersection/newly bad/
! recovered/Jaccard plus the per-channel (M=inward, P=outward)
! split, so a persistent residual floor (Jaccard -> 1, same cells)
! is separable from a churning or alternating population. A ray
! whose list could not be built (growth/alloc failure) counts in
! the untracked column and the census is reported partial rather
! than wrong. Runs once per refresh in the serial epilogue.
! ----------------------------------------------------------------
	SUBROUTINE KN_BADID_MERGE_V1(NBD,MASK,NRAY,LU)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     KN_BADRAY,KN_BID_PRV,KN_BID_NC,KN_BID_NP,
	2     KN_BID_INT,KN_BID_NEW,KN_BID_GONE,KN_BID_NUNTR,
	3     KN_BID_INTC,KN_BID_NCC,KN_BID_JAC,KN_I8SORT
	IMPLICIT NONE
	INTEGER NRAY
	INTEGER*8 NBD(NRAY)
	LOGICAL MASK(NRAY)
	INTEGER LU
	INTEGER*8 NT8,OFF8,NU8,I8,J8,CBIT
	INTEGER LSQ,CHQ,IOSQ
	INTEGER*8, ALLOCATABLE :: ALLQ(:)
	NT8=0_8
	KN_BID_NUNTR=0_8
	DO LSQ=1,NRAY
	  IF(.NOT. MASK(LSQ))CYCLE
	  IF(KN_BADRAY(LSQ,1)%N .LT. 0_8 .OR.
	1     KN_BADRAY(LSQ,2)%N .LT. 0_8)THEN
	    KN_BID_NUNTR=KN_BID_NUNTR+1_8
	  ELSE
	    NT8=NT8+KN_BADRAY(LSQ,1)%N+KN_BADRAY(LSQ,2)%N
	  END IF
	END DO
	KN_BID_NC=NT8
	ALLOCATE(ALLQ(MAX(NT8,1_8)),STAT=IOSQ)
	IF(IOSQ .NE. 0)THEN
	  KN_BID_JAC=-1.0_LDP
	  WRITE(LU,'(A,I14)')
	1   '    bad-cell id: merge alloc failed, cells=',NT8
	  RETURN
	END IF
	OFF8=0_8
	DO LSQ=1,NRAY
	  IF(.NOT. MASK(LSQ))CYCLE
	  IF(KN_BADRAY(LSQ,1)%N .LT. 0_8 .OR.
	1     KN_BADRAY(LSQ,2)%N .LT. 0_8)CYCLE
	  DO CHQ=1,2
	    IF(KN_BADRAY(LSQ,CHQ)%N .GT. 0_8)THEN
	      ALLQ(OFF8+1_8:OFF8+KN_BADRAY(LSQ,CHQ)%N)=
	1       KN_BADRAY(LSQ,CHQ)%V(1:KN_BADRAY(LSQ,CHQ)%N)
	      OFF8=OFF8+KN_BADRAY(LSQ,CHQ)%N
	    END IF
	  END DO
	END DO
	CALL KN_I8SORT(ALLQ(1:OFF8))
!
! In-place dedup: a cell is appended once per pass per channel,
! but the AA-reject rebuild and defensive passes could double a
! slot -- the set compare below requires uniqueness.
!
	NU8=0_8
	DO I8=1,OFF8
	  IF(NU8 .EQ. 0_8 .OR. ALLQ(I8) .NE. ALLQ(NU8))THEN
	    NU8=NU8+1_8
	    ALLQ(NU8)=ALLQ(I8)
	  END IF
	END DO
	KN_BID_INT=0_8; KN_BID_NEW=0_8; KN_BID_GONE=0_8
	KN_BID_INTC=0_8; KN_BID_NCC=0_8
	I8=1_8; J8=1_8
	DO WHILE(I8 .LE. NU8 .OR. J8 .LE. KN_BID_NP)
!
! Fortran .OR. does not short-circuit: guard every KN_BID_PRV(J8)
! read behind an explicit J8 bound so an empty previous census
! never indexes the unallocated array.
!
	  IF(I8 .LE. NU8)THEN
	    IF(J8 .LE. KN_BID_NP)THEN
	      IF(ALLQ(I8) .LT. KN_BID_PRV(J8))THEN
	        CBIT=MOD(ALLQ(I8),2_8)+1_8
	        KN_BID_NEW=KN_BID_NEW+1_8
	        KN_BID_NCC(CBIT)=KN_BID_NCC(CBIT)+1_8
	        I8=I8+1_8
	      ELSE IF(ALLQ(I8) .EQ. KN_BID_PRV(J8))THEN
	        CBIT=MOD(ALLQ(I8),2_8)+1_8
	        KN_BID_INT=KN_BID_INT+1_8
	        KN_BID_INTC(CBIT)=KN_BID_INTC(CBIT)+1_8
	        KN_BID_NCC(CBIT)=KN_BID_NCC(CBIT)+1_8
	        I8=I8+1_8
	        J8=J8+1_8
	      ELSE
	        KN_BID_GONE=KN_BID_GONE+1_8
	        J8=J8+1_8
	      END IF
	    ELSE
	      CBIT=MOD(ALLQ(I8),2_8)+1_8
	      KN_BID_NEW=KN_BID_NEW+1_8
	      KN_BID_NCC(CBIT)=KN_BID_NCC(CBIT)+1_8
	      I8=I8+1_8
	    END IF
	  ELSE
	    KN_BID_GONE=KN_BID_GONE+1_8
	    J8=J8+1_8
	  END IF
	END DO
	IF(KN_BID_NP .LT. 0_8)THEN
	  KN_BID_JAC=-1.0_LDP
	ELSE IF(NU8+KN_BID_NP-KN_BID_INT .GT. 0_8)THEN
	  KN_BID_JAC=DBLE(KN_BID_INT)/
	1   DBLE(NU8+KN_BID_NP-KN_BID_INT)
	ELSE
	  KN_BID_JAC=1.0_LDP
	END IF
	WRITE(LU,'(A,I14,4(A,I14),A,F8.5)')'    bad-cell id: cur=',
	1  NU8,' prev=',MAX(KN_BID_NP,0_8),' inter=',KN_BID_INT,
	2  ' new=',KN_BID_NEW,' gone=',KN_BID_GONE,
	3  ' jac=',KN_BID_JAC
	WRITE(LU,'(A,I14,3(A,I14),A,I4)')
	1  '    bad-cell ch: Mcur=',KN_BID_NCC(1),
	2  ' Mint=',KN_BID_INTC(1),' Pcur=',KN_BID_NCC(2),
	3  ' Pint=',KN_BID_INTC(2),' untracked rays=',
	4  KN_BID_NUNTR
	IF(ALLOCATED(KN_BID_PRV))DEALLOCATE(KN_BID_PRV)
	ALLOCATE(KN_BID_PRV(NU8),STAT=IOSQ)
	IF(IOSQ .EQ. 0)THEN
	  KN_BID_PRV(1:NU8)=ALLQ(1:NU8)
	  KN_BID_NP=NU8
	ELSE
	  KN_BID_NP=-1_8
	END IF
	DEALLOCATE(ALLQ)
	RETURN
	END
!
	SUBROUTINE GET_FG_NOSLOT(CNT)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_NOSLOT_CNT
	IMPLICIT NONE
	INTEGER*8 CNT
	CNT=FG_NOSLOT_CNT
	RETURN
	END
!
! GET_FG_SWEEP_CLAMPS (Dec-2026): read-back of the sweep-side clamp
! and dropped-slot censuses for the SOLVE_FOR_POPS maturity gate
! (KN_GATE_CLAMPS). The _SWEEP counters accumulate inside
! FG_J_CMF_NONMONO_V1 across an iteration's frequency calls and are
! only reset at the next INIT, so at gate time they still carry the
! just-finished sweep's totals; FG_NOSLOT_CNT covers compression
! cells that lost their matched slot on the last sweep. A clamped
! point is by construction not the discrete equation's answer, so a
! nonzero census marks a provably-dirty field. Diagnostic only;
! exports solver state unchanged. edited by Sean Brennan
!
	SUBROUTINE GET_FG_SWEEP_CLAMPS(NNEG,NNANJ,NOSLOT)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     N_NEG_INT_SWEEP,N_NAN_JNU_SWEEP,FG_NOSLOT_CNT
	IMPLICIT NONE
	INTEGER NNEG,NNANJ
	INTEGER*8 NOSLOT
	NNEG=N_NEG_INT_SWEEP
	NNANJ=N_NAN_JNU_SWEEP
	NOSLOT=FG_NOSLOT_CNT
	RETURN
	END
!
! GET_FG_GS_CLS: read-back of the argmax-jitter classification for
! the SOLVE_FOR_POPS settle-tolerance gate (GS_SETTLE_TOL).
!
	SUBROUTINE GET_FG_GS_CLS(CLS)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_GS_CLS
	IMPLICIT NONE
	CHARACTER(LEN=*) CLS
	CLS=FG_GS_CLS
	RETURN
	END
!
	SUBROUTINE GET_FG_ALO_DIAG(DJDCHI,DJDETA,N,VALID)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     ALO_DJDCHI,ALO_DJDETA,ALO_VALID,ALO_ND
	IMPLICIT NONE
	INTEGER N
	REAL(KIND=LDP) DJDCHI(N),DJDETA(N)
	LOGICAL VALID
!
! Accessor for the diagonal approximate-Lambda derivatives (dJ/dCHI,
! dJ/dETA at same depth) stored by FG_J_CMF_NONMONO_V1 for the current
! frequency. Needed by DO_VAR_CONT's fixed-J branch in new_main, which
! compiles before plane and so cannot USE the module directly.
!
	VALID=.FALSE.
	IF(ALLOCATED(ALO_DJDCHI) .AND. ALLOCATED(ALO_DJDETA))THEN
	  IF(ALO_VALID .AND. ALO_ND .EQ. N)THEN
	    DJDCHI(1:N)=ALO_DJDCHI(1:N)
	    DJDETA(1:N)=ALO_DJDETA(1:N)
	    VALID=.TRUE.
	  END IF
	END IF
	RETURN
	END
!
! GET_FG_ALO_TRI: off-diagonal approximate-Lambda entries stored by
! FG_J_CMF_NONMONO_V1. DJD*_M(K) holds dJ(K)/d*(K-1), DJD*_P(K)
! holds dJ(K)/d*(K+1) -- the GET_FG13_ALO_TRI convention, so
! DO_VAR_CONT fills TX(K,K-1) and TX(K,K+1) identically on every
! route. VALID=F until an INTEGRAL-method sweep has stored them on
! an N-point grid.
!
	SUBROUTINE GET_FG_ALO_TRI(DJDCHI_M,DJDETA_M,DJDCHI_P,
	1                         DJDETA_P,N,VALID)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     ALO_DJDCHI_M,ALO_DJDETA_M,ALO_DJDCHI_P,ALO_DJDETA_P,
	2     ALO_TRI_VALID,ALO_ND
	IMPLICIT NONE
	INTEGER N
	REAL(KIND=LDP) DJDCHI_M(N),DJDETA_M(N)
	REAL(KIND=LDP) DJDCHI_P(N),DJDETA_P(N)
	LOGICAL VALID
	VALID=.FALSE.
	IF(ALLOCATED(ALO_DJDCHI_M) .AND.
	1   ALLOCATED(ALO_DJDETA_P))THEN
	  IF(ALO_TRI_VALID .AND. ALO_ND .EQ. N)THEN
	    DJDCHI_M(1:N)=ALO_DJDCHI_M(1:N)
	    DJDETA_M(1:N)=ALO_DJDETA_M(1:N)
	    DJDCHI_P(1:N)=ALO_DJDCHI_P(1:N)
	    DJDETA_P(1:N)=ALO_DJDETA_P(1:N)
	    VALID=.TRUE.
	  END IF
	END IF
	RETURN
	END
!
	SUBROUTINE DUMP_FG_INEXT_GS(NITSF,R,V,SIGMA,ND,LU)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	USE CONTROL_VARIABLE_MOD, ONLY: CONV_DIAG_LVL
	USE IFPORT
	IMPLICIT NONE
	INTEGER NITSF,ND,LU
	REAL(KIND=LDP) R(ND),V(ND),SIGMA(ND)
	INTEGER IOS,I,K,LUER,ERROR_LU
	INTEGER, PARAMETER :: MAGIC=20260916, VER=3
	LOGICAL REN_OK
	EXTERNAL ERROR_LU
!
! Skip entirely when the arrays are not allocated. This covers the
! startup SCR_RITE (before the first formal solve): writing a header
! there would clobber a still-valid checkpoint file before the restore
! in the first FG call could read it. With no compressing depths the
! arrays are never allocated and no file is ever written; the restore
! then reports "no checkpoint" and the warm-up behaves as before.
!
	IF(.NOT. ALLOCATED(I_P_DEPTH_NEXT) .OR.
	1   .NOT. ALLOCATED(I_M_DEPTH_NEXT))RETURN
!
! Report the per-sweep Gauss-Seidel convergence of the I_NEXT coupling
! arrays (Knop et al. 2009 Paper II pathway): the largest relative
! change written this sweep plus the count of capped/bad writes
! (sweep write-back plus any refresh clamp/divergence events). This
! report must not contain the literal string "NaN": submit_cmfgen.sh's
! check_outgen_for_fatal treats it as a crash signature and would
! veto every requeue.
!
	LUER=ERROR_LU()
!
! Argmax-jitter history (CONV_DIAG_LVL>=2): the last four sweeps'
! (depth,ray,freq,value) tuples classify the drift floor. Values
! alternating direction at a fixed cell mark a period-2 limit cycle
! of the composite map; a stable monotone argmax marks a marginal
! contraction tail (under-relaxation slows it but cannot shrink it);
! a stable argmax at a boundary depth points at the HBC/NBC closure.
!
	FG_ARG_HK(1:3)=FG_ARG_HK(2:4);  FG_ARG_HK(4)=FG_GS_ARGK
	FG_ARG_HR(1:3)=FG_ARG_HR(2:4);  FG_ARG_HR(4)=FG_GS_ARGR
	FG_ARG_HL(1:3)=FG_ARG_HL(2:4);  FG_ARG_HL(4)=FG_GS_ARGL
	FG_ARG_HV(1:3)=FG_ARG_HV(2:4);  FG_ARG_HV(4)=FG_GS_MAXCHG
	FG_GS_CLS=' '
	IF(FG_ARG_HK(4) .GT. 0 .AND. FG_ARG_HK(4) .EQ. FG_ARG_HK(3)
	1     .AND. FG_ARG_HR(4) .EQ. FG_ARG_HR(3) .AND.
	2     FG_ARG_HL(4) .EQ. FG_ARG_HL(3))THEN
	  IF(FG_ARG_HK(2) .GT. 0 .AND.
	1      ((FG_ARG_HV(4) .GT. FG_ARG_HV(3) .AND.
	2        FG_ARG_HV(3) .LT. FG_ARG_HV(2)) .OR.
	3       (FG_ARG_HV(4) .LT. FG_ARG_HV(3) .AND.
	4        FG_ARG_HV(3) .GT. FG_ARG_HV(2))))THEN
	    FG_GS_CLS='cycle'
	  ELSE IF(FG_ARG_HV(4) .LE. FG_ARG_HV(3))THEN
	    FG_GS_CLS='margnl'
	  END IF
	END IF
	IF(FG_GS_CLS .EQ. ' ' .AND. FG_ARG_HK(4) .GT. 0 .AND.
	1     FG_ARG_HK(4) .EQ. FG_ARG_HK(3) .AND.
	2     (FG_ARG_HK(4) .LE. 2 .OR. FG_ARG_HK(4) .GE. ND-1))
	3     FG_GS_CLS='bndry'
!
	WRITE(LUER,'(/,A)')' --------------------------------- KNOP STORE ----------------------------------'
	WRITE(LUER,'(A)')'  I_NEXT sweep update:'
	WRITE(LUER,'(A,ES12.4)')
	1  '    max rel. change=',FG_GS_MAXCHG
	IF(CONV_DIAG_LVL .GE. 2)WRITE(LUER,
	1  '(A,4(2X,A,I4,A,I4,A,I4,A,ES9.2),2X,A)')
	2  '    argmax history (d,r,f)=v:',
	3  ('(',FG_ARG_HK(K),',',FG_ARG_HR(K),',',FG_ARG_HL(K),')=',
	4   FG_ARG_HV(K),K=1,4),FG_GS_CLS
	WRITE(LUER,'(A,I10)')'    cap/bad writes=',FG_INEXT_CAPPED
	WRITE(LUER,'(A,I10)')'    cells>50%=',FG_GS_NCONV
	CALL ILF_KVB(LUER,' DIV-HEAL:',3,
	1   (/'div rays    ','healed slots','commit rejs '/),
	2   (/ILF_VI(FG_GS_NDIV),ILF_VI(FG_DIV_HEAL),
	3   ILF_VI(FG_COMMIT_REJ+FG_NC_REJ)/))
	WRITE(LUER,'(A,I6)')'    NCF=',FG_GS_NCF
	WRITE(LUER,'(A,ES12.4)')'    max |HBC|=',FG_MAX_HBC
	WRITE(LUER,'(A,ES12.4)')'    min boundary J=',FG_MIN_JBND
	WRITE(LUER,'(A,I10)')'    bad HBC closures=',FG_N_BADHBC
	WRITE(LUER,'(A,I10)')'    floored bnd I+/-=',FG_N_NEG_BND_I
	WRITE(LUER,'(A,I10,A,ES10.2)')'    bnd J/K identity fails=',
	1   FG_N_BND_IDENT,'  max res=',FG_MAX_BND_RES
	WRITE(LUER,'(A)')' -------------------------------------------------------------------------------'
!
! Format version 2 (16-Sep-2026): the fingerprint is the FULL R, V,
! SIGMA and COMP_DEPTH_IDX vectors, not just endpoints/sums -- two
! different velocity structures can share endpoints and checksums while
! the Sigma < -1 regions that define the GS coupling move, so endpoint
! matching was not sufficient to tie the stored I_NEXT to this grid.
!
! Format version 3 (Oct-2026): adds the writer's frequency grid KN_FREQ
! between the metrics record and the intensity records. The
! observation-frame driver (cmf_flux) builds a different frequency grid
! than the model run, so RESTORE_FG_INEXT_OBS needs the model NU array
! to remap the stored I_NEXT field in frequency. KN_FREQ precedes the
! intensity records so the OBS restore can read the grid first and
! then stream each intensity array: read, remap, deallocate, keeping
! the transient footprint to one array.
!
! The file is written to FGINEXT_GS.tmp and atomically renamed onto
! FGINEXT_GS so a kill mid-write cannot destroy the previous valid
! checkpoint (STATUS='REPLACE' truncated the old file first).
!
	OPEN(UNIT=LU,FILE='FGINEXT_GS.tmp',FORM='UNFORMATTED',
	1     STATUS='REPLACE',IOSTAT=IOS)
	IF(IOS .NE. 0)RETURN
	WRITE(LU,IOSTAT=IOS)MAGIC,VER,NITSF
	IF(IOS .EQ. 0)WRITE(LU,IOSTAT=IOS)N_COMP,FG_GS_NP,FG_GS_NCF,ND
	IF(IOS .EQ. 0)WRITE(LU,IOSTAT=IOS)(R(I),I=1,ND)
	IF(IOS .EQ. 0)WRITE(LU,IOSTAT=IOS)(V(I),I=1,ND)
	IF(IOS .EQ. 0)WRITE(LU,IOSTAT=IOS)(SIGMA(I),I=1,ND)
	IF(IOS .EQ. 0)THEN
	  IF(ALLOCATED(COMP_DEPTH_IDX))THEN
	    WRITE(LU,IOSTAT=IOS)(COMP_DEPTH_IDX(I),I=1,ND)
	  ELSE
	    WRITE(LU,IOSTAT=IOS)(0,I=1,ND)
	  END IF
	END IF
	IF(IOS .EQ. 0)WRITE(LU,IOSTAT=IOS)FG_GS_MAXCHG,
	1     INT(MIN(FG_INEXT_CAPPED,2147483647_8),4),
	2     FG_GS_NDIV,FG_COMMIT_REJ,FG_DIV_HEAL,
	3     FG_SW_MAXCHG,FG_SW_NCONV,FG_RF_DCHG
	IF(IOS .EQ. 0 .AND. N_COMP .GT. 0)THEN
	  WRITE(LU,IOSTAT=IOS)KN_FREQ
	  IF(IOS .EQ. 0)WRITE(LU,IOSTAT=IOS)I_P_DEPTH_NEXT
	  IF(IOS .EQ. 0)WRITE(LU,IOSTAT=IOS)I_M_DEPTH_NEXT
	END IF
	IF(IOS .EQ. 0)WRITE(LU,IOSTAT=IOS)-MAGIC
	CLOSE(LU)
!
! Only rename onto the live name if every record was written; a torn
! .tmp file is simply left behind and the old checkpoint stays valid.
!
	IF(IOS .EQ. 0)THEN
	  REN_OK=RENAMEFILEQQ('FGINEXT_GS.tmp','FGINEXT_GS')
	END IF
	RETURN
	END
!
	SUBROUTINE RESTORE_FG_INEXT_GS(R,V,SIGMA,ND,NP,NCF_IN)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	USE CONTROL_VARIABLE_MOD, ONLY: GS_FOREIGN_SEED
	IMPLICIT NONE
	INTEGER ND,NP,NCF_IN
	REAL(KIND=LDP) R(ND),V(ND),SIGMA(ND)
	INTEGER IOS,LUER,ERROR_LU
	INTEGER MAG,VER,TAG
	INTEGER N_COMP_F,NP_F,NCF_F,ND_F,ENDM,I
	INTEGER, PARAMETER :: MAGIC=20260916, VER_MIN=2, VER_MAX=3
	REAL(KIND=LDP), ALLOCATABLE :: R_F(:),V_F(:),SG_F(:)
	INTEGER, ALLOCATABLE :: CMP_F(:)
	EXTERNAL ERROR_LU
	LOGICAL FILE_THERE
	LOGICAL SEED_FOREIGN
!
	LUER=ERROR_LU()
	I_NEXT_GS_OK=.FALSE.
	SEED_FOREIGN=.FALSE.
	FG_GS_CHG_FILE=-1.0_LDP
	FG_GS_CAP_FILE=-1
!
	WRITE(LUER,'(A)')'GS RESTART STATE (FG_J_CMF_NONMONO_V1):'
!
! Hard invariant: NEWMOD (or any state where SCR_READ_V2 did not return
! a positive NITSF) never restores GS state. This cannot rely on the
! tag check alone: a stale file from a different model could carry any
! tag, so the cold-start case exits before the file is even opened.
!
	IF(FG_GS_TAG_EXP .LE. 0)THEN
	  WRITE(LUER,'(A)')'  cold start (NITSF<=0): no GS restore'
	  WRITE(LUER,'(A)')'  FALLING BACK TO LAMBDA REBUILD (I_NEXT=0)'
	  RETURN
	END IF
!
	INQUIRE(FILE='FGINEXT_GS',EXIST=FILE_THERE)
	IF(.NOT. FILE_THERE)THEN
	  WRITE(LUER,'(A)')'  I_NEXT checkpoint present: NO'
	  WRITE(LUER,'(A)')'  FALLING BACK TO LAMBDA REBUILD (I_NEXT=0)'
	  RETURN
	END IF
	WRITE(LUER,'(A)')'  I_NEXT checkpoint present: YES'
!
	OPEN(UNIT=291,FILE='FGINEXT_GS',FORM='UNFORMATTED',
	1     STATUS='OLD',ACTION='READ',IOSTAT=IOS)
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)MAG,VER,TAG
	IF(IOS .NE. 0 .OR. MAG .NE. MAGIC .OR.
	1   VER .LT. VER_MIN .OR. VER .GT. VER_MAX)GOTO 900
	READ(291,IOSTAT=IOS)N_COMP_F,NP_F,NCF_F,ND_F
	IF(IOS .NE. 0)GOTO 900
!
! Validate: generation tag must equal the NITSF SCR_READ_V2 restored
! (ties this file to the same checkpoint event as SCRTEMP), and the
! dimensions must match before the grid fingerprint is read.
!
	WRITE(LUER,'(A,I8)')'  GS tag (checkpoint iter): ',TAG
	WRITE(LUER,'(A,I8)')'  expected tag (NITSF):     ',FG_GS_TAG_EXP
	IF(TAG .NE. FG_GS_TAG_EXP)THEN
	  IF(GS_FOREIGN_SEED)THEN
! Tag mismatches only when the file came from a different run of the
! same model (foreign warm transplant) or from an earlier checkpoint
! generation than SCRTEMP. The R/V/SIGMA/COMP_DEPTH_IDX fingerprint
! below still gates physical compatibility, and the seed is kept
! immature (SEED_FOREIGN clears I_NEXT_GS_OK at the success point)
! so the warm-up re-converges the lagged map before any BA step.
	    WRITE(LUER,'(A)')'  tag mismatch: accepting file as'//
	1   ' foreign seed (GS_FOREIGN_SEED=T); field stays immature'
	    SEED_FOREIGN=.TRUE.
	  ELSE
	    WRITE(LUER,'(A)')'  I_NEXT valid: NO (stale/foreign checkpoint)'
	    GOTO 800
	  END IF
	END IF
	IF(N_COMP_F .NE. N_COMP .OR. NP_F .NE. NP .OR.
	1   NCF_F .NE. NCF_IN .OR. ND_F .NE. ND)THEN
	  WRITE(LUER,'(A)')'  I_NEXT valid: NO (dimension mismatch)'
	  WRITE(LUER,'(A,4I8)')'   file: N_COMP,NP,NCF,ND =',
	1                     N_COMP_F,NP_F,NCF_F,ND_F
	  WRITE(LUER,'(A,4I8)')'   run :                  =',
	1                     N_COMP,NP,NCF_IN,ND
	  GOTO 800
	END IF
!
! Full-grid fingerprint: every element of R, V and SIGMA must be
! identical to the file's, then the entire COMP_DEPTH_IDX map. This
! guarantees I_NEXT(KC,LS,K) refers to the same physical depth, ray and
! frequency after the requeue -- endpoint/checksum matching cannot.
! Each unformatted READ consumes a whole record, so the file vectors
! are read into matching-shape locals, not elementwise.
!
	ALLOCATE(R_F(ND),V_F(ND),SG_F(ND),CMP_F(ND),STAT=IOS)
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)R_F
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)V_F
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)SG_F
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)CMP_F
	IF(IOS .NE. 0)GOTO 900
	IF(ANY(R_F .NE. R) .OR. ANY(V_F .NE. V) .OR.
	1   ANY(SG_F .NE. SIGMA))GOTO 810
	IF(ALLOCATED(COMP_DEPTH_IDX))THEN
	  IF(ANY(CMP_F .NE. COMP_DEPTH_IDX))GOTO 820
	ELSE
	  IF(ANY(CMP_F .NE. 0))GOTO 820
	END IF
	DEALLOCATE(R_F,V_F,SG_F,CMP_F)
!
! Last-sweep convergence metrics recorded at dump time.
!
	READ(291,IOSTAT=IOS)FG_GS_CHG_FILE,FG_GS_CAP_FILE
	IF(IOS .NE. 0)GOTO 900
!
! VERSION >= 3 files carry the writer's frequency grid ahead of the
! intensity records. On this path the grid must equal the run grid
! (same NCF enforced above), so it is read only to keep the stream
! aligned; a non-positive or non-monotone grid marks the file corrupt.
!
	IF(VER .GE. 3 .AND. N_COMP .GT. 0)THEN
	  ALLOCATE(R_F(NCF_F),STAT=IOS)
	  IF(IOS .NE. 0)GOTO 900
	  READ(291,IOSTAT=IOS)R_F
	  IF(IOS .NE. 0)GOTO 900
	  IF(ANY(R_F .LE. 0.0_LDP) .OR.
	1   ANY(R_F(2:NCF_F) .GE. R_F(1:NCF_F-1)))GOTO 830
	  DEALLOCATE(R_F)
	END IF
!
! Validated header. Read the two arrays (they share one file/write so
! they are always the same GS generation), then the end marker.
!
	IF(N_COMP .GT. 0)THEN
	  IF(.NOT. ALLOCATED(I_P_DEPTH_NEXT))GOTO 900
	  READ(291,IOSTAT=IOS)I_P_DEPTH_NEXT
	  IF(IOS .NE. 0)GOTO 900
	  READ(291,IOSTAT=IOS)I_M_DEPTH_NEXT
	  IF(IOS .NE. 0)GOTO 900
	END IF
	READ(291,IOSTAT=IOS)ENDM
	IF(IOS .NE. 0 .OR. ENDM .NE. -MAGIC)GOTO 900
!
! Value validation (audit 17-Sep-2026): a structurally intact file can
! still carry a corrupted field -- the convergence metric must be
! finite and non-negative, the cap/floor count non-negative, and the
! restored intensities finite and non-negative everywhere. Any
! violation rejects the whole generation: the next compressing-
! frequency solve would otherwise read the corrupted values as
! explicit upwind source terms.
!
	IF(.NOT.(ABS(FG_GS_CHG_FILE) .LE. HUGE(1.0_LDP)) .OR.
	1   FG_GS_CHG_FILE .LT. 0.0_LDP .OR.
	1   FG_GS_CAP_FILE .LT. 0)GOTO 830
	IF(N_COMP .GT. 0)THEN
	  IF(ANY(.NOT.(ABS(I_P_DEPTH_NEXT) .LE. HUGE(1.0_LDP))) .OR.
	1     ANY(.NOT.(ABS(I_M_DEPTH_NEXT) .LE. HUGE(1.0_LDP))) .OR.
	1     ANY(I_P_DEPTH_NEXT .LT. 0.0_LDP) .OR.
	1     ANY(I_M_DEPTH_NEXT .LT. 0.0_LDP))GOTO 830
	END IF
	CLOSE(291)
!
	I_NEXT_GS_OK=.NOT. SEED_FOREIGN
!
! A validated generation counts as committed for the per-ray
! seed-fill veto waiver ([FG_SEED_COMMIT]); a foreign seed stays
! unseeded so its fill still gets the one unguarded commit.
!
	IF(I_NEXT_GS_OK .AND. ALLOCATED(FG_RAY_SEEDED))
	1  FG_RAY_SEEDED=1
	WRITE(LUER,'(A)')'  I_NEXT valid: YES'
	WRITE(LUER,'(A,I8,A)')
	1 '  RESTORED COMPLETE I_NEXT GENERATION (tag=',TAG,')'
	IF(SEED_FOREIGN)WRITE(LUER,'(A)')
	1 '  foreign seed: NOT treated as a validated generation'//
	2   ' (I_NEXT_GS_OK=F; LAMBDA warm-up applies)'
	WRITE(LUER,'(A,I6,A,3I8)')'  N_COMP=',N_COMP,
	1 '  NP,NCF,ND=',NP,NCF_IN,ND
	WRITE(LUER,'(A,ES10.3,A,I6)')
	1 '  last-sweep max change=',FG_GS_CHG_FILE,
	1 '  cap/floor events=',FG_GS_CAP_FILE
	RETURN
!
! File unreadable/torn mid-record: treated as invalid.
!
900	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (read/format failure)'
	GOTO 800
810	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (grid fingerprint mismatch)'
	GOTO 800
820	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (COMP_DEPTH map mismatch)'
	GOTO 800
830	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (non-finite/negative data)'
800	CONTINUE
	INQUIRE(UNIT=291,OPENED=FILE_THERE)
	IF(FILE_THERE)CLOSE(291)
	I_NEXT_GS_OK=.FALSE.
	FG_GS_CHG_FILE=-1.0_LDP
	FG_GS_CAP_FILE=-1
	IF(ALLOCATED(I_P_DEPTH_NEXT))I_P_DEPTH_NEXT=0.0_LDP
	IF(ALLOCATED(I_M_DEPTH_NEXT))I_M_DEPTH_NEXT=0.0_LDP
	IF(ALLOCATED(FG_RAY_SEEDED))FG_RAY_SEEDED=0
	WRITE(LUER,'(A)')'  FALLING BACK TO LAMBDA REBUILD (I_NEXT=0)'
	RETURN
	END
!
! ------------------------------------------------------------------------------
! In-run rollback restore (30-Sep-2026).
!
! RESTORE_FG_INEXT_GS is gated on FG_GS_TAG_EXP, the NITSF restored at
! job start, so it can only run at INIT. The resacc rejection in
! SOLVEBA needs the same restore mid-run: when a BA step is rolled
! back, the lagged I_NEXT field in memory was solved on the post-step
! (rejected) populations, and re-solving from that seed can leave the
! GS basin entirely -- pops rollback alone left
! se_res2 growing 439 -> 2e7 at held pops. At the reject point the
! FGINEXT_GS on disk still holds the generation checkpointed at the
! end of the step's own iteration, i.e. the field solved on the
! pre-step populations the rollback restores -- the consistent pair.
!
! The NITSF tag check is meaningless mid-run (the file was written by
! this process), so this variant skips it and relies on the same
! R/V/SIGMA/COMP_DEPTH_IDX fingerprint the INIT restore uses. A
! foreign or init-rejected FGINEXT_GS with matching dimensions can
! survive in the run directory (the INIT path rejects without
! deleting), and a velocity/grid revision between the last dump and
! the rollback is exactly the case the fingerprint exists to catch:
! accepting the file would pair the restored populations with a
! field solved on a different velocity structure.
!
! On failure the in-memory field is left untouched: a stale field
! after a pops rollback is no worse than the pops-only rollback the
! caller falls back to, while zeroing it (as the INIT path does)
! would guarantee a cold rebuild.
!
	SUBROUTINE RESTORE_FG_INEXT_LATEST(OK)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	USE MOD_CMFGEN, ONLY: R,V,SIGMA
	IMPLICIT NONE
	LOGICAL OK
	INTEGER IOS,LUER,ERROR_LU
	LOGICAL LFRQ_OK
	INTEGER MAG,VER,TAG
	INTEGER N_COMP_F,NP_F,NCF_F,ND_F,ENDM
	INTEGER, PARAMETER :: MAGIC=20260916, VER_MIN=2, VER_MAX=3
	REAL(KIND=LDP), ALLOCATABLE :: WRK(:)
	INTEGER, ALLOCATABLE :: IWRK(:)
	EXTERNAL ERROR_LU
	LOGICAL FILE_THERE
!
	OK=.FALSE.
	LUER=ERROR_LU()
!
	IF(.NOT. ALLOCATED(I_P_DEPTH_NEXT) .OR.
	1   .NOT. ALLOCATED(I_M_DEPTH_NEXT))RETURN
	INQUIRE(FILE='FGINEXT_GS',EXIST=FILE_THERE)
	IF(.NOT. FILE_THERE)RETURN
!
	OPEN(UNIT=291,FILE='FGINEXT_GS',FORM='UNFORMATTED',
	1     STATUS='OLD',ACTION='READ',IOSTAT=IOS)
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)MAG,VER,TAG
	IF(IOS .NE. 0 .OR. MAG .NE. MAGIC .OR.
	1   VER .LT. VER_MIN .OR. VER .GT. VER_MAX)GOTO 900
	READ(291,IOSTAT=IOS)N_COMP_F,NP_F,NCF_F,ND_F
	IF(IOS .NE. 0)GOTO 900
	IF(N_COMP_F .NE. N_COMP .OR. NP_F .NE. FG_GS_NP .OR.
	1   NCF_F .NE. FG_GS_NCF .OR. ND_F .NE. KN_ND)GOTO 900
!
	ALLOCATE(WRK(ND_F),IWRK(ND_F),STAT=IOS)
	IF(IOS .NE. 0)GOTO 900
!
! Fingerprint records: each must equal the live grid exactly (the
! file holds a verbatim copy of the model arrays, so bitwise equality
! is the right test). MOD_CMFGEN R/V/SIGMA are the arrays CMFGEN_SUB
! passes to SCR_RITE_V2, which is what DUMP_FG_INEXT_GS wrote.
!
	IF(.NOT. ALLOCATED(R) .OR. .NOT. ALLOCATED(V) .OR.
	1   .NOT. ALLOCATED(SIGMA))GOTO 920
	IF(SIZE(R) .NE. ND_F .OR. SIZE(V) .NE. ND_F .OR.
	1   SIZE(SIGMA) .NE. ND_F)GOTO 920
	READ(291,IOSTAT=IOS)WRK
	IF(IOS .NE. 0)GOTO 910
	IF(ANY(WRK .NE. R))GOTO 920
	READ(291,IOSTAT=IOS)WRK
	IF(IOS .NE. 0)GOTO 910
	IF(ANY(WRK .NE. V))GOTO 920
	READ(291,IOSTAT=IOS)WRK
	IF(IOS .NE. 0)GOTO 910
	IF(ANY(WRK .NE. SIGMA))GOTO 920
	READ(291,IOSTAT=IOS)IWRK
	IF(IOS .NE. 0)GOTO 910
	IF(ALLOCATED(COMP_DEPTH_IDX))THEN
	  IF(ANY(IWRK .NE. COMP_DEPTH_IDX))GOTO 930
	ELSE
	  IF(ANY(IWRK .NE. 0))GOTO 930
	END IF
	DEALLOCATE(WRK,IWRK)
!
	READ(291,IOSTAT=IOS)FG_GS_CHG_FILE,FG_GS_CAP_FILE
	IF(IOS .NE. 0)GOTO 900
!
	IF(VER .GE. 3 .AND. N_COMP .GT. 0)THEN
	  ALLOCATE(WRK(NCF_F),STAT=IOS)
	  IF(IOS .NE. 0)GOTO 900
	  READ(291,IOSTAT=IOS)WRK
	  IF(IOS .NE. 0)THEN
	    DEALLOCATE(WRK)
	    GOTO 900
	  END IF
	  LFRQ_OK=ALLOCATED(KN_FREQ)
	  IF(LFRQ_OK)LFRQ_OK=(SIZE(KN_FREQ) .EQ. NCF_F)
	  IF(LFRQ_OK)LFRQ_OK=.NOT. ANY(WRK .NE. KN_FREQ)
	  IF(.NOT. LFRQ_OK)THEN
	    DEALLOCATE(WRK)
	    GOTO 920
	  END IF
	  DEALLOCATE(WRK)
	END IF
!
	IF(N_COMP .GT. 0)THEN
	  READ(291,IOSTAT=IOS)I_P_DEPTH_NEXT
	  IF(IOS .NE. 0)GOTO 900
	  READ(291,IOSTAT=IOS)I_M_DEPTH_NEXT
	  IF(IOS .NE. 0)GOTO 900
	END IF
	READ(291,IOSTAT=IOS)ENDM
	IF(IOS .NE. 0 .OR. ENDM .NE. -MAGIC)GOTO 900
!
! Value audit (edited 19-Oct-2026): replicate the INIT-path
! check from RESTORE_FG_INEXT_GS. This path previously accepted any
! fingerprint-matching record, so a corrupt but dimensionally valid
! FGINEXT_GS (or an init-rejected stale file with matching dims)
! could re-seed the sweep after a BA rollback -- exactly the failure
! the INIT audit exists to prevent. On rejection the in-memory
! field is left untouched and the caller falls back, as on the other
! failure exits.
!
	IF(.NOT.(ABS(FG_GS_CHG_FILE) .LE. HUGE(1.0_LDP)) .OR.
	1   FG_GS_CHG_FILE .LT. 0.0_LDP .OR.
	1   FG_GS_CAP_FILE .LT. 0)GOTO 940
	IF(N_COMP .GT. 0)THEN
	  IF(ANY(.NOT.(ABS(I_P_DEPTH_NEXT) .LE. HUGE(1.0_LDP))) .OR.
	1     ANY(.NOT.(ABS(I_M_DEPTH_NEXT) .LE. HUGE(1.0_LDP))) .OR.
	1     ANY(I_P_DEPTH_NEXT .LT. 0.0_LDP) .OR.
	1     ANY(I_M_DEPTH_NEXT .LT. 0.0_LDP))GOTO 940
	END IF
!
	CLOSE(291)
	I_NEXT_GS_OK=.TRUE.
	OK=.TRUE.
	WRITE(LUER,'(A,I8)')
	1  '  I_NEXT rollback restore accepted (tag=',TAG
	RETURN
!
900	CONTINUE
	INQUIRE(UNIT=291,OPENED=FILE_THERE)
	IF(FILE_THERE)CLOSE(291)
	WRITE(LUER,'(A)')
	1  '  I_NEXT rollback restore failed -- keeping in-memory field'
	RETURN
910	CONTINUE
	DEALLOCATE(WRK,IWRK)
	GOTO 900
920	CONTINUE
	WRITE(LUER,'(A)')
	1  '  I_NEXT rollback restore rejected: grid fingerprint mismatch'
	IF(ALLOCATED(WRK))DEALLOCATE(WRK)
	IF(ALLOCATED(IWRK))DEALLOCATE(IWRK)
	GOTO 900
930	CONTINUE
	WRITE(LUER,'(A)')
	1  '  I_NEXT rollback restore rejected: COMP_DEPTH map mismatch'
	IF(ALLOCATED(WRK))DEALLOCATE(WRK)
	IF(ALLOCATED(IWRK))DEALLOCATE(IWRK)
	GOTO 900
940	CONTINUE
	WRITE(LUER,'(A)')
	1  '  I_NEXT rollback restore rejected: non-finite/negative data'
	IF(ALLOCATED(WRK))DEALLOCATE(WRK)
	IF(ALLOCATED(IWRK))DEALLOCATE(IWRK)
	GOTO 900
	END
!
! ------------------------------------------------------------------------------
! Observation-frame restore (Oct-2026).
!
! cmf_flux builds its own frequency grid, so the FGINEXT_GS checkpoint
! (written on the model grid) cannot be restored by position. This
! routine remaps the stored I_NEXT field in frequency onto the OBS grid
! NU_OBS. Store convention: slot s holds the field of frequency s+1
! on the caller's grid, so OBS slot s is filled with the file field at
! NU_OBS(s+1); slot NCF_IN is never read by the sweep and is zeroed.
! The (KC,LS) indices carry over unchanged: cmf_flux takes NP from RVTJ
! and builds rays via the same IMPAR on the same R, so rays and
! compressing depths coincide with the model's; the R/V/SIGMA/
! COMP_DEPTH_IDX fingerprint below enforces it.
!
! Interpolation is linear in log(I) vs log(nu) between bracketing file
! frequencies, clamped to the file edge values outside the file grid --
! the same log-space convention BUILD_FREQ uses when interpolating
! lagged intensities onto a ray.
!
! Requires a VERSION >= 3 checkpoint (frequency-grid record); older
! files are rejected loudly rather than silently cold-starting. A
! failed restore leaves I_NEXT zeroed, i.e. the same cold start the
! OBS path had before this routine existed.
!
	SUBROUTINE RESTORE_FG_INEXT_OBS(R,V,SIGMA,ND,NP,NU_OBS,NCF_IN)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	IMPLICIT NONE
	INTEGER ND,NP,NCF_IN
	REAL(KIND=LDP) R(ND),V(ND),SIGMA(ND),NU_OBS(NCF_IN)
	INTEGER IOS,LUER,ERROR_LU
	INTEGER MAG,VER,TAG
	INTEGER N_COMP_F,NP_F,NCF_F,ND_F,ENDM
	INTEGER KC,LS,IS,JF
	INTEGER, PARAMETER :: MAGIC=20260916, VER_MIN=3
	REAL(KIND=LDP), ALLOCATABLE :: R_F(:),V_F(:),SG_F(:),NU_F(:)
	REAL(KIND=LDP), ALLOCATABLE :: I_F(:,:,:)
	INTEGER, ALLOCATABLE :: CMP_F(:)
	REAL(KIND=LDP) TGT,W
	REAL(KIND=LDP), PARAMETER :: I_FLOOR=1.0E-40_LDP
	REAL(KIND=LDP), PARAMETER :: FP_TOL=1.0E-6_LDP
	EXTERNAL ERROR_LU
	LOGICAL FILE_THERE
	CHARACTER(LEN=20) FNAME
!
	LUER=ERROR_LU()
	I_NEXT_GS_OK=.FALSE.
	FG_GS_CHG_FILE=-1.0_LDP
	FG_GS_CAP_FILE=-1
!
	WRITE(LUER,'(A)')'GS RESTART STATE (FG_J_CMF_NONMONO_V1, OBS grid):'
!
	IF(SIZE(NU_OBS) .NE. GS_NCF_OBS .OR. NCF_IN .LT. 2)GOTO 840
	IF(NU_OBS(1) .LE. NU_OBS(NCF_IN) .OR.
	1   ANY(NU_OBS .LE. 0.0_LDP))GOTO 840
!
! batobs.sh runs in the model's obs/ subdirectory and reads the parent
! run directory's files (../RVTJ), so try both locations.
!
	FNAME='FGINEXT_GS'
	INQUIRE(FILE=FNAME,EXIST=FILE_THERE)
	IF(.NOT. FILE_THERE)THEN
	  FNAME='../FGINEXT_GS'
	  INQUIRE(FILE=FNAME,EXIST=FILE_THERE)
	END IF
	IF(.NOT. FILE_THERE)THEN
	  WRITE(LUER,'(A)')'  I_NEXT checkpoint present: NO'
	  GOTO 800
	END IF
	WRITE(LUER,'(A,A)')'  I_NEXT checkpoint present: YES  ',FNAME
!
	OPEN(UNIT=291,FILE=FNAME,FORM='UNFORMATTED',
	1     STATUS='OLD',ACTION='READ',IOSTAT=IOS)
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)MAG,VER,TAG
	IF(IOS .NE. 0 .OR. MAG .NE. MAGIC)GOTO 900
	IF(VER .LT. VER_MIN)THEN
	  WRITE(LUER,'(A,I2,A)')'  I_NEXT valid: NO (VERSION=',VER,
	1   ' has no frequency grid; rerun FINAL once to rewrite it)'
	  GOTO 800
	END IF
	READ(291,IOSTAT=IOS)N_COMP_F,NP_F,NCF_F,ND_F
	IF(IOS .NE. 0)GOTO 900
!
! No NITSF tag exists in cmf_flux (SCR_READ_V2 is not called); the
! R/V/SIGMA/COMP_DEPTH_IDX fingerprint ties the file to this model
! instead. NCF_F is expected to differ -- it sizes the file arrays.
!
	WRITE(LUER,'(A,I8)')'  GS tag (checkpoint iter): ',TAG
	IF(N_COMP_F .NE. N_COMP .OR. NP_F .NE. NP .OR.
	1   ND_F .NE. ND)THEN
	  WRITE(LUER,'(A)')'  I_NEXT valid: NO (dimension mismatch)'
	  WRITE(LUER,'(A,4I8)')'   file: N_COMP,NP,NCF,ND =',
	1                     N_COMP_F,NP_F,NCF_F,ND_F
	  WRITE(LUER,'(A,4I8)')'   run :                  =',
	1                     N_COMP,NP,NCF_IN,ND
	  GOTO 800
	END IF
!
	ALLOCATE(R_F(ND),V_F(ND),SG_F(ND),CMP_F(ND),STAT=IOS)
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)R_F
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)V_F
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)SG_F
	IF(IOS .NE. 0)GOTO 900
	READ(291,IOSTAT=IOS)CMP_F
	IF(IOS .NE. 0)GOTO 900
!
! This path re-reads R/V/SIGMA from RVTJ, which is ASCII (~11
! significant digits): the values differ from the binary checkpoint's
! by round-trip error, so a bitwise fingerprint can never match here.
! Compare within a relative tolerance scaled by each vector's own
! maximum instead -- far above round-trip (~1e-11) yet far below any
! real grid change. The integer COMP_DEPTH_IDX map stays exact.
!
	IF(ANY(ABS(R_F-R) .GT. FP_TOL*MAXVAL(ABS(R))) .OR.
	1   ANY(ABS(V_F-V) .GT. FP_TOL*MAXVAL(ABS(V))) .OR.
	2   ANY(ABS(SG_F-SIGMA) .GT. FP_TOL*MAXVAL(ABS(SIGMA))))THEN
	  WRITE(LUER,'(A,3ES10.2)')'  max scaled grid diff (R,V,SIG):',
	1    MAXVAL(ABS(R_F-R))/MAXVAL(ABS(R)),
	2    MAXVAL(ABS(V_F-V))/MAXVAL(ABS(V)),
	3    MAXVAL(ABS(SG_F-SIGMA))/MAXVAL(ABS(SIGMA))
	  GOTO 810
	END IF
	IF(ALLOCATED(COMP_DEPTH_IDX))THEN
	  IF(ANY(CMP_F .NE. COMP_DEPTH_IDX))GOTO 820
	ELSE
	  IF(ANY(CMP_F .NE. 0))GOTO 820
	END IF
	DEALLOCATE(R_F,V_F,SG_F,CMP_F)
!
	READ(291,IOSTAT=IOS)FG_GS_CHG_FILE,FG_GS_CAP_FILE
	IF(IOS .NE. 0)GOTO 900
	IF(.NOT.(ABS(FG_GS_CHG_FILE) .LE. HUGE(1.0_LDP)) .OR.
	1   FG_GS_CHG_FILE .LT. 0.0_LDP .OR.
	2   FG_GS_CAP_FILE .LT. 0)GOTO 830
!
	IF(N_COMP .GT. 0)THEN
	  ALLOCATE(NU_F(NCF_F),STAT=IOS)
	  IF(IOS .NE. 0)GOTO 900
	  READ(291,IOSTAT=IOS)NU_F
	  IF(IOS .NE. 0)GOTO 900
	  IF(.NOT. ANY(ABS(NU_F) .LE. HUGE(1.0_LDP)) .OR.
	1     ANY(NU_F .LE. 0.0_LDP) .OR.
	2     ANY(NU_F(2:NCF_F) .GE. NU_F(1:NCF_F-1)))GOTO 830
	  IF(.NOT. ALLOCATED(I_P_DEPTH_NEXT) .OR.
	1     .NOT. ALLOCATED(I_M_DEPTH_NEXT))GOTO 900
	  ALLOCATE(I_F(N_COMP,NP,NCF_F),STAT=IOS)
	  IF(IOS .NE. 0)GOTO 900
!
! Stream each intensity array: read, validate, remap, free. Reading
! both at once would double the transient footprint.
!
	  READ(291,IOSTAT=IOS)I_F
	  IF(IOS .NE. 0)GOTO 900
	  IF(ANY(.NOT.(ABS(I_F) .LE. HUGE(1.0_LDP))) .OR.
	1     ANY(I_F .LT. 0.0_LDP))GOTO 830
!$OMP PARALLEL DO PRIVATE(LS,KC,IS,JF,TGT,W) SCHEDULE(STATIC)
	  DO LS=1,NP
	    DO KC=1,N_COMP
	      JF=1
	      DO IS=1,NCF_IN-1
	        TGT=NU_OBS(IS+1)
	        IF(TGT .GE. NU_F(1))THEN
	          I_P_DEPTH_NEXT(KC,LS,IS)=I_F(KC,LS,1)
	        ELSE
	          DO WHILE(JF .LT. NCF_F)
	            IF(NU_F(JF+1) .LE. TGT)EXIT
	            JF=JF+1
	          END DO
	          IF(JF .GE. NCF_F)THEN
	            I_P_DEPTH_NEXT(KC,LS,IS)=I_F(KC,LS,NCF_F)
	          ELSE
	            W=LOG(NU_F(JF)/TGT)/LOG(NU_F(JF)/NU_F(JF+1))
	            I_P_DEPTH_NEXT(KC,LS,IS)=EXP(
	1             (1.0_LDP-W)*LOG(MAX(I_F(KC,LS,JF),I_FLOOR))+
	2             W*LOG(MAX(I_F(KC,LS,JF+1),I_FLOOR)))
	          END IF
	        END IF
	      END DO
	      I_P_DEPTH_NEXT(KC,LS,NCF_IN)=0.0_LDP
	    END DO
	  END DO
!$OMP END PARALLEL DO
!
	  READ(291,IOSTAT=IOS)I_F
	  IF(IOS .NE. 0)GOTO 900
	  IF(ANY(.NOT.(ABS(I_F) .LE. HUGE(1.0_LDP))) .OR.
	1     ANY(I_F .LT. 0.0_LDP))GOTO 830
!$OMP PARALLEL DO PRIVATE(LS,KC,IS,JF,TGT,W) SCHEDULE(STATIC)
	  DO LS=1,NP
	    DO KC=1,N_COMP
	      JF=1
	      DO IS=1,NCF_IN-1
	        TGT=NU_OBS(IS+1)
	        IF(TGT .GE. NU_F(1))THEN
	          I_M_DEPTH_NEXT(KC,LS,IS)=I_F(KC,LS,1)
	        ELSE
	          DO WHILE(JF .LT. NCF_F)
	            IF(NU_F(JF+1) .LE. TGT)EXIT
	            JF=JF+1
	          END DO
	          IF(JF .GE. NCF_F)THEN
	            I_M_DEPTH_NEXT(KC,LS,IS)=I_F(KC,LS,NCF_F)
	          ELSE
	            W=LOG(NU_F(JF)/TGT)/LOG(NU_F(JF)/NU_F(JF+1))
	            I_M_DEPTH_NEXT(KC,LS,IS)=EXP(
	1             (1.0_LDP-W)*LOG(MAX(I_F(KC,LS,JF),I_FLOOR))+
	2             W*LOG(MAX(I_F(KC,LS,JF+1),I_FLOOR)))
	          END IF
	        END IF
	      END DO
	      I_M_DEPTH_NEXT(KC,LS,NCF_IN)=0.0_LDP
	    END DO
	  END DO
!$OMP END PARALLEL DO
	  DEALLOCATE(I_F,NU_F)
	END IF
	READ(291,IOSTAT=IOS)ENDM
	IF(IOS .NE. 0 .OR. ENDM .NE. -MAGIC)GOTO 900
	CLOSE(291)
!
	I_NEXT_GS_OK=.TRUE.
	WRITE(LUER,'(A)')'  I_NEXT valid: YES'
	WRITE(LUER,'(A,I8,A)')
	1 '  RESTORED COMPLETE I_NEXT GENERATION (tag=',TAG,')'
	CALL ILF_KVB(LUER,' OBS-REMAP:',3,
	1   (/'N_COMP  ','file NCF','OBS NCF '/),
	2   (/ILF_VI(N_COMP),ILF_VI(NCF_F),ILF_VI(NCF_IN)/))
	WRITE(LUER,'(A,ES10.3,A,I6)')
	1 '  last-sweep max change=',FG_GS_CHG_FILE,
	1 '  cap/floor events=',FG_GS_CAP_FILE
	RETURN
!
! File unreadable/torn mid-record: treated as invalid.
!
900	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (read/format failure)'
	GOTO 800
810	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (grid fingerprint mismatch)'
	GOTO 800
820	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (COMP_DEPTH map mismatch)'
	GOTO 800
830	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (non-finite/negative data)'
	GOTO 800
840	CONTINUE
	WRITE(LUER,'(A)')'  I_NEXT valid: NO (bad OBS frequency grid)'
800	CONTINUE
	INQUIRE(UNIT=291,OPENED=FILE_THERE)
	IF(FILE_THERE)CLOSE(291)
	I_NEXT_GS_OK=.FALSE.
	FG_GS_CHG_FILE=-1.0_LDP
	FG_GS_CAP_FILE=-1
	IF(ALLOCATED(I_P_DEPTH_NEXT))I_P_DEPTH_NEXT=0.0_LDP
	IF(ALLOCATED(I_M_DEPTH_NEXT))I_M_DEPTH_NEXT=0.0_LDP
	IF(ALLOCATED(I_F))DEALLOCATE(I_F)
	IF(ALLOCATED(NU_F))DEALLOCATE(NU_F)
	WRITE(LUER,'(A)')'  FALLING BACK TO COLD START (I_NEXT=0)'
	RETURN
	END
!
! ==============================================================================
!
! Per-ray Knop refresh routines (Oct-2026).
!
! FG_KNOP_REFRESH_V1 is called once per great iteration from CMFGEN_SUB
! after the frequency sweep completes (and only when DO_NONMONO_KNOP
! is set). For every ray LS it re-solves the full (space,frequency)
! intensity field on the opacities captured during the sweep
! (KN_CHI_EXT/KN_ETA_EXT), iterating alternating-direction frequency
! sweeps: ascending frequency index gives expanding cells (GAM>=0) a
! fresh upwind at l-1, descending gives compressing cells (GAM<0) a
! fresh upwind at l+1 -- the Paper-II ordering that follows the
! information flow along each characteristic. The converged field is
! written back to I_P_DEPTH_NEXT/I_M_DEPTH_NEXT through the same
! under-relaxed in-place write the sweep uses, so the next great
! iteration's compressing cells see a converged upwind field rather
! than one advanced a single frequency bin.
!
! SET_FG_NU_NEXT passes nu(k+1) to the solver each call so the
! compressing branch uses the correct asymmetric dLOG_NU.
!
! ==============================================================================
!
	SUBROUTINE SET_FG_NU_NEXT(NU_NEXT)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_NU_NEXT
	IMPLICIT NONE
	REAL(KIND=LDP) NU_NEXT
	FG_NU_NEXT=NU_NEXT
	RETURN
	END
!
	SUBROUTINE SET_FG_KNOP_REFRESH(DO_RF)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: DO_KNOP_REFRESH
	IMPLICIT NONE
	LOGICAL DO_RF
	DO_KNOP_REFRESH=DO_RF
	RETURN
	END
!
! OBS-exe hook (10-Nov-2026): cmf_flux does not read VADAT, so the
! refresh memory budget is set from the CMF_KN_RF_MB environment
! variable at the OBS-grid registration site.  OBS grids are ~6x
! finer than the population grid, so the per-thread ~80 B/cell
! worker pack can exceed the 32 GB default and force the refresh
! serial; population-path callers keep the DATA default.  MB<=0
! leaves the budget unchanged.
!
	SUBROUTINE SET_FG_RF_MB(MB)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_RF_TOT_MB
	IMPLICIT NONE
	REAL(KIND=LDP) MB
	IF(MB .GT. 0.0_LDP)KN_RF_TOT_MB=MB
	RETURN
	END
!
	SUBROUTINE SET_FG_KNOP_DEBUG(DO_DBG)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: PRINT_KNOP_DEBUG
	IMPLICIT NONE
	LOGICAL DO_DBG
	PRINT_KNOP_DEBUG=DO_DBG
	RETURN
	END
!
	SUBROUTINE SET_FG_FREQ_MATCH(DO_MATCH)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_FREQ_MATCH
	IMPLICIT NONE
	LOGICAL DO_MATCH
	FG_FREQ_MATCH=DO_MATCH
	RETURN
	END
!
! SET_FG_ORD_SWEEP: push the KN_RAY_ORDERED flag and record that
! it was explicitly set (FG_ORD_SWEEP_SET) for the -1 order-mode
! resolution provenance banner (audit Finding B, 30-Nov-2026).
!
	SUBROUTINE SET_FG_ORD_SWEEP(DO_ORD)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_ORD_SWEEP,FG_ORD_SWEEP_SET
	IMPLICIT NONE
	LOGICAL DO_ORD
	FG_ORD_SWEEP=DO_ORD
	FG_ORD_SWEEP_SET=.TRUE.
	RETURN
	END
!
! SET_FG_ORD_MODE: push the resolved WP-2 order mode (0 ordered,
! 1 alternating, 2 seeded alternating, 3 reserved). The VADAT
! read resolves the -1 sentinel before calling, so the value
! stored here is always concrete; drivers that never call this
! keep -1 and the solve resolves it from FG_ORD_SWEEP.
!
	SUBROUTINE SET_FG_ORD_MODE(MODE_IN)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_ORD_MODE
	IMPLICIT NONE
	INTEGER MODE_IN
	FG_ORD_MODE=MODE_IN
	RETURN
	END
!
! SET_FG_FRESH_DIAG: arm the WP-2 per-pass stale-donor census.
! Storage is allocated by FG_KNOP_REFRESH_V1 (KN_FRESH_MAXP rows
! per direction, -1 where a pass never ran).
!
	SUBROUTINE SET_FG_FRESH_DIAG(DO_FR)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_FRESH_DIAG
	IMPLICIT NONE
	LOGICAL DO_FR
	FG_FRESH_DIAG=DO_FR
	RETURN
	END
!
! SET_FG_GATE_COMMIT_RES: arm the WP-3 committed-state verify
! (default T). F keeps the legacy path -- the maturity gate then
! reads the pre-commit residual as before.
!
	SUBROUTINE SET_FG_GATE_COMMIT_RES(DO_G)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_GATE_COMMIT_RES
	IMPLICIT NONE
	LOGICAL DO_G
	KN_GATE_COMMIT_RES=DO_G
	RETURN
	END
!
	SUBROUTINE SET_FG_STORE_LS(DO_LS)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_STORE_LS
	IMPLICIT NONE
	LOGICAL DO_LS
	FG_STORE_LS=DO_LS
	RETURN
	END
!
	SUBROUTINE SET_FG_FREEZE_COEF(DO_FZ)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_FREEZE_COEF
	IMPLICIT NONE
	LOGICAL DO_FZ
	KN_FREEZE_COEF=DO_FZ
	RETURN
	END
!
	SUBROUTINE SET_FG_Q_RESID(DO_Q)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_Q_RESID
	IMPLICIT NONE
	LOGICAL DO_Q
	KN_Q_RESID=DO_Q
	RETURN
	END
!
	SUBROUTINE SET_FG_CERT_CONV(DO_C)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_CERT_CONV
	IMPLICIT NONE
	LOGICAL DO_C
	KN_CERT_CONV=DO_C
	RETURN
	END
!
	SUBROUTINE SET_FG_CERT_DIAG(DO_D)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_CERT_DIAG
	IMPLICIT NONE
	LOGICAL DO_D
	KN_CERT_DIAG=DO_D
	RETURN
	END
!
	SUBROUTINE SET_FG_JUMP_DIAG(DO_J)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_JUMP_DIAG
	IMPLICIT NONE
	LOGICAL DO_J
	KN_JUMP_DIAG=DO_J
	RETURN
	END
!
! SET_FG_BADID / GET_FG_BADID (diagnostic, [KN_BADID]): switch and
! read-back for the cross-refresh bad-cell identity census. The
! setter also resets the comparison state when the flag turns off,
! so an off->on sequence starts a fresh census rather than diffing
! against a stale stored set.
!
	SUBROUTINE SET_FG_BADID(DO_B)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_BADID_ON,KN_BID_NP,
	1     KN_BID_NC,KN_BID_INT,KN_BID_NEW,KN_BID_GONE,
	2     KN_BID_JAC,KN_BID_PRV,KN_BADRAY,KN_BID_NUNTR,
	3     KN_BID_INTC,KN_BID_NCC
	IMPLICIT NONE
	LOGICAL DO_B
	INTEGER I,J
	KN_BADID_ON=DO_B
	IF(.NOT. DO_B)THEN
	  IF(ALLOCATED(KN_BADRAY))THEN
	    DO I=1,SIZE(KN_BADRAY,1)
	      DO J=1,SIZE(KN_BADRAY,2)
	        IF(ALLOCATED(KN_BADRAY(I,J)%V))
	1           DEALLOCATE(KN_BADRAY(I,J)%V)
	      END DO
	    END DO
	    DEALLOCATE(KN_BADRAY)
	  END IF
	  IF(ALLOCATED(KN_BID_PRV))DEALLOCATE(KN_BID_PRV)
	  KN_BID_NP=-1_8
	  KN_BID_NC=0_8
	  KN_BID_INT=0_8; KN_BID_NEW=0_8; KN_BID_GONE=0_8
	  KN_BID_NUNTR=0_8
	  KN_BID_INTC=0_8; KN_BID_NCC=0_8
	  KN_BID_JAC=-1.0_LDP
	END IF
	RETURN
	END
!
	SUBROUTINE GET_FG_BADID(NCUR,NPRV,NINT,NNEW,NGONE,JAC,
	1                        NCC,NIC,NUNTR)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_BID_NC,KN_BID_NP,
	1     KN_BID_INT,KN_BID_NEW,KN_BID_GONE,KN_BID_JAC,
	2     KN_BID_NCC,KN_BID_INTC,KN_BID_NUNTR
	IMPLICIT NONE
	INTEGER*8 NCUR,NPRV,NINT,NNEW,NGONE
	INTEGER*8 NCC(2),NIC(2),NUNTR
	REAL(KIND=LDP) JAC
	NCUR=KN_BID_NC
	NPRV=KN_BID_NP
	NINT=KN_BID_INT
	NNEW=KN_BID_NEW
	NGONE=KN_BID_GONE
	JAC=KN_BID_JAC
	NCC=KN_BID_NCC
	NIC=KN_BID_INTC
	NUNTR=KN_BID_NUNTR
	RETURN
	END
!
! SET_FG_WATCH_CELL (diagnostic, [KN_WATCH_CELL]): arm the
! per-cell commit telemetry on geometry index KW, ray LS and
! store slot SLOT (field frequency = slot+1 for slot>=1; the
! printed argmax f is FREQ_IDX_ITER = field-1 = slot). K<=0
! disables. Read-only capture; no numerical state touched.
!
	SUBROUTINE SET_FG_WATCH_CELL(KW,LSW,SLOTW)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_WATCH_ON,KN_WATCH_K,
	1   KN_WATCH_LS,KN_WATCH_SLOT
	IMPLICIT NONE
	INTEGER KW,LSW,SLOTW
	KN_WATCH_K=KW; KN_WATCH_LS=LSW; KN_WATCH_SLOT=SLOTW
	KN_WATCH_ON=KW .GT. 0 .AND. LSW .GT. 0 .AND. SLOTW .GE. 0
	RETURN
	END
!
! SET_FG_NOCP_PROBE (diagnostic, [KN_NOCP_PROBE]/[KN_NOCP_PROBE_LS]):
! arm the no-compressing fast-exit probe for one ray. LS_P<=0 is
! stored verbatim; KN_NOCP_PROBE_RAY can then never match a real
! ray, so a bad index fails safe instead of probing the wrong ray.
!
	SUBROUTINE SET_FG_NOCP_PROBE(DO_P,LS_P)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1   KN_NOCP_PROBE,KN_NOCP_PROBE_LS
	IMPLICIT NONE
	LOGICAL DO_P
	INTEGER LS_P
	KN_NOCP_PROBE=DO_P
	KN_NOCP_PROBE_LS=LS_P
	RETURN
	END
!
! SET_FG_PSWEEP_DIAG (diagnostic, [KN_PSWEEP_*]): arm the
! phase-5.3K full-pass capture. The pass window is clamped at
! entry so a reversed pair fails closed (empty window captures
! nothing) instead of recording from a bad bound.
!
	SUBROUTINE SET_FG_PSWEEP_DIAG(DO_P,LS_P,PLO_P,PHI_P,SNAP_P,
	1   SNHI_P)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1   KN_PSWEEP_DIAG,KN_PSWEEP_LS,KN_PSWEEP_PLO,KN_PSWEEP_PHI,
	2   KN_PSWEEP_SNAP,KN_PSWEEP_SNHI
	IMPLICIT NONE
	LOGICAL DO_P,SNAP_P
	INTEGER LS_P,PLO_P,PHI_P,SNHI_P
	KN_PSWEEP_DIAG=DO_P
	KN_PSWEEP_LS=LS_P
	KN_PSWEEP_PLO=MAX(1,PLO_P)
	KN_PSWEEP_PHI=MAX(KN_PSWEEP_PLO,PHI_P)
	KN_PSWEEP_SNAP=SNAP_P
	KN_PSWEEP_SNHI=MAX(0,SNHI_P)
	RETURN
	END
!
! SET_FG_SEED_ARM (diagnostic, [KN_SEED_ARM]): arm the
! phase-5.4 three-seed P-direction experiment. Values outside
! -1..3 fail closed to off; the experiment still requires
! KN_NOCP_PROBE armed for the same ray before any seed is
! touched.
!
	SUBROUTINE SET_FG_SEED_ARM(ARM_P)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_SEED_ARM
	IMPLICIT NONE
	INTEGER ARM_P
	KN_SEED_ARM=ARM_P
	IF(KN_SEED_ARM .LT. -1 .OR. KN_SEED_ARM .GT. 3)
	1   KN_SEED_ARM=-1
	RETURN
	END
!
	SUBROUTINE SET_FG_CONT_NP(NP_P)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_CONT_NP
	IMPLICIT NONE
	INTEGER NP_P
	KN_CONT_NP=MAX(0,NP_P)
	RETURN
	END
!
! SET_FG_RDUMP_LS (diagnostic, [KN_RDUMP_LS]/[KN_RDUMP_LS2]/
! [KN_RDUMP_LS3]): arms the phase-2.22 replay-deck writer for up
! to three named rays. Non-positive values leave that key off.
! The dump is read-only; it cannot change the solve.
!
	SUBROUTINE SET_FG_RDUMP_LS(L1_P,L2_P,L3_P)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_RDUMP_LS,KN_RDUMP_LS2
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_RDUMP_LS3
	IMPLICIT NONE
	INTEGER L1_P,L2_P,L3_P
	KN_RDUMP_LS=L1_P
	KN_RDUMP_LS2=L2_P
	KN_RDUMP_LS3=L3_P
	RETURN
	END
!
	SUBROUTINE SET_FG_AITKEN(DO_AIT)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_ORD_AITKEN
	IMPLICIT NONE
	LOGICAL DO_AIT
	FG_ORD_AITKEN=DO_AIT
	RETURN
	END
!
	SUBROUTINE SET_FG_ORD_AA(DO_AA,AA_M)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_ORD_AA,FG_ORD_AA_M
	IMPLICIT NONE
	LOGICAL DO_AA
	INTEGER AA_M
	FG_ORD_AA=DO_AA
	FG_ORD_AA_M=MAX(1,MIN(AA_M,8))
	RETURN
	END
!
	SUBROUTINE SET_FG_ORD_P2DAMP(DO_P2,N_P2,REL_P2)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     FG_ORD_P2DAMP,FG_ORD_P2N,FG_ORD_P2REL
	IMPLICIT NONE
	LOGICAL DO_P2
	INTEGER N_P2,REL_P2
	FG_ORD_P2DAMP=DO_P2
	FG_ORD_P2N=MAX(1,MIN(N_P2,100))
	FG_ORD_P2REL=MAX(1,MIN(REL_P2,100))
	RETURN
	END
!
	SUBROUTINE SET_FG_NI1_FULL(DO_NI1)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_NI1_FULL
	IMPLICIT NONE
	LOGICAL DO_NI1
	FG_NI1_FULL=DO_NI1
	RETURN
	END
!
	SUBROUTINE SET_FG_STALL_LIM(T)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_RAY_STALL
	IMPLICIT NONE
	REAL(KIND=LDP) T
	KN_RAY_STALL=MIN(MAX(T,0.5_LDP),0.999_LDP)
	RETURN
	END
!
! SET_FG_KN_OPTS: runtime wiring for the previously compile-time
! FG refresh knobs KN_RAY_TOL, KN_RAY_MAXPASS, the lagged-store
! relaxation factor INEXT_RELAX and the bulk-exit residual floor
! KN_RAY_BULK_TOL (edited 20-Oct-2026).
!
	SUBROUTINE SET_FG_KN_OPTS(TOL,MAXP,RLX,BTOL)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     KN_RAY_TOL,KN_RAY_MAXPASS,INEXT_RELAX,KN_RAY_BULK_TOL
	IMPLICIT NONE
	REAL(KIND=LDP) TOL,RLX,BTOL
	INTEGER MAXP
	KN_RAY_TOL=MAX(TOL,1.0E-12_LDP)
	KN_RAY_MAXPASS=MAX(MAXP,1)
	INEXT_RELAX=MIN(MAX(RLX,1.0E-3_LDP),1.0_LDP)
	KN_RAY_BULK_TOL=MAX(BTOL,0.0_LDP)
	RETURN
	END
!
	SUBROUTINE SET_FG_KN_ADAPT(DO_AD)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_ADAPT_RELAX
	IMPLICIT NONE
	LOGICAL DO_AD
	KN_ADAPT_RELAX=DO_AD
	RETURN
	END
!
! W1-W9 setters (17-Oct-2026): VADAT wiring for the
! maturity-chain-repair knobs. Same clamp-in-setter pattern as
! SET_FG_KN_OPTS.
!
	SUBROUTINE SET_FG_OMEGA_V2(DO_V2,DO_PLAT)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     FG_ADAPT_OMEGA_V2,FG_PLATEAU_DET
	IMPLICIT NONE
	LOGICAL DO_V2,DO_PLAT
	FG_ADAPT_OMEGA_V2=DO_V2
	FG_PLATEAU_DET=DO_PLAT
	RETURN
	END
!
! WP-5 (26-Nov-2026): VADAT wiring for KN_OMEGA_SGN -- the signed
! vector-Aitken store relaxation. mod_subs cannot USE the FG
! module (build order), so the flag and the clamp bounds go
! through these external setters.
!
	SUBROUTINE SET_FG_OMEGA_SGN(DO_SG)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_OMEGA_SGN
	IMPLICIT NONE
	LOGICAL DO_SG
	KN_OMEGA_SGN=DO_SG
	RETURN
	END
!
	SUBROUTINE SET_FG_OSGN_LIMS(OMIN,OMAX)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     KN_OSGN_MIN,KN_OSGN_MAX
	IMPLICIT NONE
	REAL(KIND=LDP) OMIN,OMAX
	KN_OSGN_MIN=MAX(OMIN,1.0E-3_LDP)
	KN_OSGN_MAX=MAX(OMAX,KN_OSGN_MIN)
	RETURN
	END
!
! WP-6 (26-Nov-2026): VADAT wiring for KN_FORCING_TOL -- the
! Eisenstat-Walker Choice-2 forcing term on the refresh's inner
! tolerance. SET_FG_FORCING_TOL installs the flag and the knobs;
! CAP carries 0.1*GS_MATURE_TOL (I2 bound) because the FG module
! cannot see CONTROL_VARIABLE_MOD. SET_FG_FRC_RES hands in the
! last population demand ahead of each refresh call;
! GET_FG_FRC exports the last update for the ITER_LEDGER frc_*
! columns (ETA=-1, TOL=KN_RAY_TOL when nothing has run yet).
!
	SUBROUTINE SET_FG_FORCING_TOL(LARM,GAM,ALP,TMIN,TMAX,CAP)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     KN_FORCING_TOL,KN_FRC_GAM,KN_FRC_ALP,KN_FRC_TMIN,
	2     KN_FRC_TMAX,KN_FRC_CAP
	IMPLICIT NONE
	LOGICAL LARM
	REAL(KIND=LDP) GAM,ALP,TMIN,TMAX,CAP
	KN_FORCING_TOL=LARM
	KN_FRC_GAM=MIN(MAX(GAM,0.0_LDP),1.0_LDP)
	KN_FRC_ALP=MIN(MAX(ALP,1.0_LDP),2.0_LDP)
	KN_FRC_TMIN=MAX(TMIN,1.0E-12_LDP)
	KN_FRC_TMAX=MAX(TMAX,KN_FRC_TMIN)
	KN_FRC_CAP=MAX(CAP,0.0_LDP)
	RETURN
	END
!
	SUBROUTINE SET_FG_FRC_RES(R)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_FRC_FNEW
	IMPLICIT NONE
	REAL(KIND=LDP) R
	KN_FRC_FNEW=R
	RETURN
	END
!
	SUBROUTINE GET_FG_FRC(ETA,RAT,SG,TOL)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     KN_FRC_ETA,KN_FRC_RAT,KN_FRC_SG,KN_RAY_TOL_EFF,KN_RAY_TOL
	IMPLICIT NONE
	REAL(KIND=LDP) ETA,RAT,TOL
	INTEGER SG
	ETA=KN_FRC_ETA
	RAT=KN_FRC_RAT
	SG=KN_FRC_SG
	TOL=KN_RAY_TOL_EFF
	IF(TOL .LE. 0.0_LDP)TOL=KN_RAY_TOL
	RETURN
	END
!
	SUBROUTINE SET_FG_HOTPASS(NRAY_P,NTOT_P)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     KN_RAY_HOTPASSES,KN_HOT_TOTAL_PASSES
	IMPLICIT NONE
	INTEGER NRAY_P,NTOT_P
	KN_RAY_HOTPASSES=MAX(0,NRAY_P)
	KN_HOT_TOTAL_PASSES=MAX(0,NTOT_P)
	RETURN
	END
!
	SUBROUTINE SET_FG_COMMIT(JCAP,HCAP,DO_CC,NCAPC,BCON)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1     FG_COMMIT_JUMP,FG_DIV_HEAL_CAP,FG_COMMIT_CONV,
	2     FG_COMMIT_NC,FG_BULK_CONTR
	IMPLICIT NONE
	REAL(KIND=LDP) JCAP,HCAP,NCAPC
	LOGICAL DO_CC,BCON
	FG_COMMIT_JUMP=MAX(JCAP,1.0_LDP)
	FG_DIV_HEAL_CAP=MAX(HCAP,1.0_LDP)
	FG_COMMIT_CONV=DO_CC
	FG_COMMIT_NC=MAX(NCAPC,0.0_LDP)
	FG_BULK_CONTR=BCON
	RETURN
	END
!
! [FG_SEED_COMMIT] setter (02-Nov-2026): see the FG_RAY_SEEDED
! declaration in the module -- T waives the commit-jump veto until a
! ray's first WRITE_STORE commit.
!
	SUBROUTINE SET_FG_SEED_COMMIT(DO_SC)
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY: FG_SEED_COMMIT
	IMPLICIT NONE
	LOGICAL DO_SC
	FG_SEED_COMMIT=DO_SC
	RETURN
	END
!
	! ----------------------------------------------------------------------
	! DUMP_KNOP_TOPO_V1 (P1-T1h): compact production topology checkpoint.
	! Diagnostic-only. Serialises the minimum state needed to rebuild the
	! fixed-opacity transport dependency TOPOLOGY -- ray/depth geometry,
	! frequency grid and matching inputs, dimensions, configuration and
	! store fingerprints -- WITHOUT the ~300 MB opacity packs
	! (KN_CHI_COEF/KN_ETA_COEF/KN_CHI_EXT/KN_ETA_EXT are deliberately
	! excluded: they set Jacobian weights, not the sparsity pattern).
	!
	! This is a TOPOLOGY checkpoint, not a portable offline transport
	! checkpoint: it cannot reproduce the operator outside the live run.
	! Format follows DUMP_FG_INEXT_GS: unformatted sequential,
	! magic+version+kind tag, .tmp -> atomic rename, IOSTAT checks.
	! Read back with scipy.io.FortranFile (one record per item).
	! ----------------------------------------------------------------------
	SUBROUTINE DUMP_KNOP_TOPO_V1(N_TH)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	USE IFPORT
	IMPLICIT NONE
	INTEGER LU,IOS,ITAG,N_TH
	INTEGER, PARAMETER :: MAGIC=20261120, VER=1, KTOPO=1
	INTEGER ICNF(11), LCFG(17)
	REAL(KIND=LDP) RCF(11), FPW(10)
	INTEGER APRS_I,APRS_R
	!
	! Bail out (writing nothing) when the core topology arrays are not
	! built; the caller treats a missing KNOP_TOPO file as 'no checkpoint'.
	!
	IF(.NOT. ALLOCATED(GAM) .OR. .NOT. ALLOCATED(Z) .OR.
	1   .NOT. ALLOCATED(R_RAY) .OR. .NOT. ALLOCATED(J_PNT) .OR.
	2   .NOT. ALLOCATED(RAY_PNT) .OR. .NOT. ALLOCATED(NI_RAY) .OR.
	3   .NOT. ALLOCATED(KN_FREQ) .OR. .NOT. ALLOCATED(KN_R) .OR.
	4   .NOT. ALLOCATED(KN_P))RETURN
	!
	! ---- header: magic, format version, checkpoint-kind tag ----
	!
	OPEN(NEWUNIT=LU,FILE='KNOP_TOPO.tmp',FORM='UNFORMATTED',
	1   STATUS='REPLACE',IOSTAT=IOS)
	IF(IOS .NE. 0)RETURN
	WRITE(LU,IOSTAT=IOS)MAGIC,VER,KTOPO
	!
	! ---- precision metadata (kind params a reader needs to decode) --
	!
	ITAG=KIND(0.0_LDP)
	WRITE(LU,IOSTAT=IOS)ITAG,KIND(0.0),KIND(0)
	!
	! ---- dimensions ----
	!
	WRITE(LU,IOSTAT=IOS)KN_ND,KN_NP,KN_NC,KN_NCF,KN_ND_EXT,
	1   N_COMP,UBOUND(RAY_PNT,1)
	!
	! ---- integer configuration ----
	!
	ICNF(1)=KN_RAY_MAXPASS
	ICNF(2)=KN_MAX_THREADS
	ICNF(3)=KN_RAY_MAX_INS
	ICNF(4)=FG_ORD_AA_M
	ICNF(5)=FG_ORD_P2N
	ICNF(6)=FG_ORD_P2REL
	ICNF(7)=KN_RAY_HOTPASSES
	ICNF(8)=KN_HOT_TOTAL_PASSES
	ICNF(9)=FREQ_IDX_ITER
	ICNF(10)=ND_ADD
	ICNF(11)=N_TH
	WRITE(LU,IOSTAT=IOS)ICNF
	!
	! ---- real configuration (LDP) ----
	!
	RCF(1)=INEXT_RELAX
	RCF(2)=KN_RAY_TOL_EFF
	RCF(3)=KN_RAY_BULK_TOL
	RCF(4)=KN_RAY_OMEGA
	RCF(5)=KN_RAY_STALL
	RCF(6)=KN_RF_TOT_MB
	RCF(7)=KN_RAY_PACK_MB
	RCF(8)=FG_COMMIT_JUMP
	RCF(9)=FG_COMMIT_NC
	RCF(10)=FG_DIV_HEAL_CAP
	RCF(11)=NONMONO_INEXT_CAP
	WRITE(LU,IOSTAT=IOS)RCF
	!
	! ---- logical configuration, packed 0/1 ----
	!
	LCFG(1)=MERGE(1,0,DO_KNOP_REFRESH)
	LCFG(2)=MERGE(1,0,FREEZE_I_NEXT)
	LCFG(3)=MERGE(1,0,FREEZE_I_PREV)
	LCFG(4)=MERGE(1,0,HAS_COMPRESSING)
	LCFG(5)=MERGE(1,0,KN_STORE_READY)
	LCFG(6)=MERGE(1,0,KN_ADAPT_RELAX)
	LCFG(7)=MERGE(1,0,FG_FREQ_MATCH)
	LCFG(8)=MERGE(1,0,FG_ORD_SWEEP)
	LCFG(9)=MERGE(1,0,FG_ORD_AITKEN)
	LCFG(10)=MERGE(1,0,FG_ORD_AA)
	LCFG(11)=MERGE(1,0,FG_ORD_P2DAMP)
	LCFG(12)=MERGE(1,0,FG_COMMIT_CONV)
	LCFG(13)=MERGE(1,0,FG_SEED_COMMIT)
	LCFG(14)=MERGE(1,0,FG_BULK_CONTR)
	LCFG(15)=MERGE(1,0,FG_PLATEAU_DET)
	LCFG(16)=MERGE(1,0,KN_INSERT_SAV)
	LCFG(17)=MERGE(1,0,PRINT_KNOP_DEBUG)
	WRITE(LU,IOSTAT=IOS)LCFG
	!
	! ---- character configuration ----
	!
	WRITE(LU,IOSTAT=IOS)SOLUTION_METHOD
	WRITE(LU,IOSTAT=IOS)KN_INNER_METH
	WRITE(LU,IOSTAT=IOS)KN_METHOD_SAV
	!
	! ---- array presence masks (bit per array, fixed write order) --
	! APRS_I bits: 0 COMP_DEPTH_IDX,1 J_PNT,2 RAY_PNT,3 NI_RAY,
	!   4 MAX_LS,5 NM_RAY.  APRS_R bits: 0 GAM,1 GAM_MAG,2 dGAMdR,
	!   3 R_RAY,4 Z,5 DLN_RAY,6 KN_FREQ,7 KN_DLN_P,8 KN_DLN_N,
	!   9 KN_DBB,10 KN_IC,11 KN_R,12 KN_P.
	!
	APRS_I=0; APRS_R=0
	IF(ALLOCATED(COMP_DEPTH_IDX))APRS_I=IBSET(APRS_I,0)
	IF(ALLOCATED(J_PNT))APRS_I=IBSET(APRS_I,1)
	IF(ALLOCATED(RAY_PNT))APRS_I=IBSET(APRS_I,2)
	IF(ALLOCATED(NI_RAY))APRS_I=IBSET(APRS_I,3)
	IF(ALLOCATED(MAX_LS))APRS_I=IBSET(APRS_I,4)
	IF(ALLOCATED(NM_RAY))APRS_I=IBSET(APRS_I,5)
	IF(ALLOCATED(GAM))APRS_R=IBSET(APRS_R,0)
	IF(ALLOCATED(GAM_MAG))APRS_R=IBSET(APRS_R,1)
	IF(ALLOCATED(dGAMdR))APRS_R=IBSET(APRS_R,2)
	IF(ALLOCATED(R_RAY))APRS_R=IBSET(APRS_R,3)
	IF(ALLOCATED(Z))APRS_R=IBSET(APRS_R,4)
	IF(ALLOCATED(DLN_RAY))APRS_R=IBSET(APRS_R,5)
	IF(ALLOCATED(KN_FREQ))APRS_R=IBSET(APRS_R,6)
	IF(ALLOCATED(KN_DLN_P))APRS_R=IBSET(APRS_R,7)
	IF(ALLOCATED(KN_DLN_N))APRS_R=IBSET(APRS_R,8)
	IF(ALLOCATED(KN_DBB))APRS_R=IBSET(APRS_R,9)
	IF(ALLOCATED(KN_IC))APRS_R=IBSET(APRS_R,10)
	IF(ALLOCATED(KN_R))APRS_R=IBSET(APRS_R,11)
	IF(ALLOCATED(KN_P))APRS_R=IBSET(APRS_R,12)
	WRITE(LU,IOSTAT=IOS)APRS_I,APRS_R
	!
	! ---- integer arrays, fixed order ----
	!
	IF(BTEST(APRS_I,0))WRITE(LU,IOSTAT=IOS)COMP_DEPTH_IDX
	IF(BTEST(APRS_I,1))WRITE(LU,IOSTAT=IOS)J_PNT
	IF(BTEST(APRS_I,2))WRITE(LU,IOSTAT=IOS)RAY_PNT
	IF(BTEST(APRS_I,3))WRITE(LU,IOSTAT=IOS)NI_RAY
	IF(BTEST(APRS_I,4))WRITE(LU,IOSTAT=IOS)MAX_LS
	IF(BTEST(APRS_I,5))WRITE(LU,IOSTAT=IOS)NM_RAY
	!
	! ---- real arrays (LDP), fixed order ----
	!
	IF(BTEST(APRS_R,0))WRITE(LU,IOSTAT=IOS)GAM
	IF(BTEST(APRS_R,1))WRITE(LU,IOSTAT=IOS)GAM_MAG
	IF(BTEST(APRS_R,2))WRITE(LU,IOSTAT=IOS)dGAMdR
	IF(BTEST(APRS_R,3))WRITE(LU,IOSTAT=IOS)R_RAY
	IF(BTEST(APRS_R,4))WRITE(LU,IOSTAT=IOS)Z
	IF(BTEST(APRS_R,5))WRITE(LU,IOSTAT=IOS)DLN_RAY
	IF(BTEST(APRS_R,6))WRITE(LU,IOSTAT=IOS)KN_FREQ
	IF(BTEST(APRS_R,7))WRITE(LU,IOSTAT=IOS)KN_DLN_P
	IF(BTEST(APRS_R,8))WRITE(LU,IOSTAT=IOS)KN_DLN_N
	IF(BTEST(APRS_R,9))WRITE(LU,IOSTAT=IOS)KN_DBB
	IF(BTEST(APRS_R,10))WRITE(LU,IOSTAT=IOS)KN_IC
	IF(BTEST(APRS_R,11))WRITE(LU,IOSTAT=IOS)KN_R
	IF(BTEST(APRS_R,12))WRITE(LU,IOSTAT=IOS)KN_P
	!
	! ---- input store fingerprints (values NOT serialised) ---------
	! Per channel: sum, sum|x|, sum x^2, max|x|, count nonzero. A
	! missing store writes -1 sentinels so the reader can tell an
	! absent store from a zeroed one.
	!
	FPW=0.0_LDP
	IF(ALLOCATED(I_P_DEPTH_NEXT))THEN
	  FPW(1)=SUM(I_P_DEPTH_NEXT)
	  FPW(2)=SUM(ABS(I_P_DEPTH_NEXT))
	  FPW(3)=SUM(I_P_DEPTH_NEXT*I_P_DEPTH_NEXT)
	  FPW(4)=MAXVAL(ABS(I_P_DEPTH_NEXT))
	  FPW(5)=DBLE(COUNT(I_P_DEPTH_NEXT .NE. 0.0_LDP))
	ELSE
	  FPW(1:5)=-1.0_LDP
	END IF
	IF(ALLOCATED(I_M_DEPTH_NEXT))THEN
	  FPW(6)=SUM(I_M_DEPTH_NEXT)
	  FPW(7)=SUM(ABS(I_M_DEPTH_NEXT))
	  FPW(8)=SUM(I_M_DEPTH_NEXT*I_M_DEPTH_NEXT)
	  FPW(9)=MAXVAL(ABS(I_M_DEPTH_NEXT))
	  FPW(10)=DBLE(COUNT(I_M_DEPTH_NEXT .NE. 0.0_LDP))
	ELSE
	  FPW(6:10)=-1.0_LDP
	END IF
	WRITE(LU,IOSTAT=IOS)FPW
	!
	! ---- end marker ----
	!
	WRITE(LU,IOSTAT=IOS)-MAGIC
	CLOSE(LU)
	!
	! Atomic rename only on a clean write; a torn .tmp is left behind
	! and any previous valid checkpoint stays in place.
	!
	IF(IOS .EQ. 0)THEN
	  ITAG=RENAMEFILEQQ('KNOP_TOPO.tmp','KNOP_TOPO')
	END IF
	RETURN
	END SUBROUTINE DUMP_KNOP_TOPO_V1
!
	SUBROUTINE FG_KNOP_REFRESH_V1()
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	USE CONTROL_VARIABLE_MOD, ONLY: CONV_DIAG_LVL
	USE ITER_LEDGER_MOD
	IMPLICIT NONE
!
	INTEGER LUER,ERROR_LU
	EXTERNAL ERROR_LU
	INTEGER OMP_GET_MAX_THREADS
	REAL(KIND=LDP) OMP_GET_WTIME
	EXTERNAL OMP_GET_MAX_THREADS,OMP_GET_WTIME
!
	INTEGER LS,L,I,J,K,IOS,IOS2,N_TH
	INTEGER IQ_R,IQ_C,IQ_W,IQ_N,IQ_K
	INTEGER IQ_B1,IQ_B2,IQ_B3
	INTEGER IQ_KM,IQ_NM,IQ_SLOT,IQ_KC2
	INTEGER KN_NACT,KN_NFULL,KN_NINV,KN_CCLS(0:5)
	LOGICAL IQ_WRT,IQ_SAME
	REAL(KIND=LDP) IQ_VB,IQ_VA
	INTEGER*8 IQ_C1
	TYPE(KN_SIB_STAT) KN_SIB_M(5),KN_SIB_P(5),KN_ST
	TYPE(KN_GEO_SUB) KN_GS
	TYPE(KN_CEN_REC), ALLOCATABLE :: KN_CEN_ALL(:)
	TYPE(KN_CEN_REC) KN_CEN_TMP
	CHARACTER(LEN=6) KN_GEO_LAB(3)
	INTEGER, ALLOCATABLE :: KN_CEN_H2(:,:)
	INTEGER KN_SIB_CH,KN_SIB_IS,KN_SIB_IK
	INTEGER KN_CEN_I,KN_CEN_J,KN_CEN_K,KN_CEN_NALL
	INTEGER KN_CEN_NREJ,KN_CEN_NZ,KN_CEN_IT2
	REAL(KIND=LDP) T0,T1_W,T2,IQ_T,IQ_A
	REAL(KIND=LDP), ALLOCATABLE :: QS_TMP(:)
	REAL(KIND=LDP), ALLOCATABLE :: RES_LS(:)
	INTEGER, ALLOCATABLE :: NST_LS(:),NPS_LS(:),NCP_LS(:)
	INTEGER, ALLOCATABLE :: NNG_LS(:),NDV_LS(:),NMX_LS(:)
	INTEGER, ALLOCATABLE :: NXT_LS(:)
	INTEGER*8, ALLOCATABLE :: NBD_LS(:),NTT_LS(:),NMT_LS(:),NCM_LS(:)
	INTEGER*8, ALLOCATABLE :: NP2_LS(:)
	INTEGER*8, ALLOCATABLE :: NBB_LS(:),NTB_LS(:)
	INTEGER*8, ALLOCATABLE :: NCL_LS(:),NNL_LS(:)
	REAL(KIND=LDP), ALLOCATABLE :: LG_WRK(:)
	REAL(KIND=LDP), ALLOCATABLE :: RHO_M_LS(:),RHO_P_LS(:)
	REAL(KIND=LDP) KN_NOP_SM0,KN_NOP_SP0,KN_NOP_SM1,KN_NOP_SP1
	REAL(KIND=LDP) RHO_H(4),RHO_MX
	INTEGER KN_PROD_XRAY,KN_PROD_IST
! FN_D/U_D/IOS_D: unit scratch for the per-ray census sidecar
! (phase 2.27, diagnostic only).
	CHARACTER(LEN=42) FN_D
	INTEGER U_D,IOS_D
	LOGICAL, ALLOCATABLE :: KN_PROD_MASK(:)
	LOGICAL, SAVE :: F1_NOSLOT_NOTE=.FALSE.
! L_OS_FB/L_OS_IC: WP-5 KN_OMEGA_SGN update result -- fall back to
! the unaccelerated estimator, and the kernel exit code.
	LOGICAL L_OS_FB
	INTEGER L_OS_IC
!
! Per-exit-class census of the ray solves (-1 = unsolved early
! return, 0-5 as coded in KNOP_RAY_SOLVE_V1). The residual max
! alone cannot say WHY rays stop short of KN_RAY_TOL: the bulk and
! stall exits both stop above tolerance while the population-release
! gate still counts their leftover bad cells, so the census shows
! which stop rule actually limits refresh maturity.
!
	INTEGER NX_CNT(-2:6)
	INTEGER*8 NX_BAD(-2:6)
	REAL(KIND=LDP) NX_RMX(-2:6)
!
	LUER=ERROR_LU()
	IF(.NOT. DO_KNOP_REFRESH)RETURN
	IF(FREEZE_I_NEXT)RETURN
	IF(.NOT. HAS_COMPRESSING)RETURN
	IF(.NOT. ALLOCATED(I_P_DEPTH_NEXT))RETURN
	IF(.NOT. KN_STORE_READY)THEN
	  IF(.NOT. KN_RF_WARNED)THEN
	    WRITE(LUER,'(A,I8,A,I8,A)')'FG_KNOP_REFRESH: capture store'
	1      //' not armed (FREQ_IDX_ITER=',FREQ_IDX_ITER,
	2      ', NCF=',KN_NCF,') -- refresh skipped'
	    KN_RF_WARNED=.TRUE.
	  END IF
	  RETURN
	END IF
! FREQ_IDX_ITER is 0-based during the sweep (INIT skips the NEW_FREQ
! increment), so a complete sweep ends at KN_NCF-1.
	IF(FREQ_IDX_ITER .NE. KN_NCF-1)THEN
	  IF(.NOT. KN_RF_WARNED)THEN
	    WRITE(LUER,'(A,I8,A,I8,A)')'FG_KNOP_REFRESH: incomplete sweep'
	1      //' (FREQ_IDX_ITER=',FREQ_IDX_ITER,', NCF=',KN_NCF,
	2      ') -- refresh skipped'
	    KN_RF_WARNED=.TRUE.
	  END IF
	  RETURN
	END IF
	IF(SOLUTION_METHOD .NE. 'INTEGRAL')THEN
	  IF(.NOT. KN_RF_WARNED)THEN
	    WRITE(LUER,'(A)')'FG_KNOP_REFRESH: SOLUTION_METHOD is not'
	1      //' INTEGRAL -- refresh disabled'
	    KN_RF_WARNED=.TRUE.
	  END IF
	  RETURN
	END IF
!
! [KN_FORCING_TOL] (WP-6): re-price the inner stopping tolerance
! from the outer-residual ratio before the ray loop reads it.
! Disarmed resets KN_RAY_TOL_EFF to the configured KN_RAY_TOL, so
! every tolerance read below is identical to the pre-WP-6 path.
!
	KN_RAY_TOL_EFF=KN_RAY_TOL
	IF(KN_FORCING_TOL)CALL KN_FRC_UPDATE()
!
        if(kn_rdump_ls.ge.0.or.kn_rdump_ls2.ge.0.or.
     1    kn_rdump_ls3.ge.0)kn_diag_refresh=kn_diag_refresh+1_8
        do ls=1,kn_np
          if(.not.kn_stage_active(ls))cycle
          call kn_stage_field('REFRESH_START',ls,1,0,
     1      i_p_depth_next(:,ls,:),0.0_ldp,inext_relax)
          call kn_stage_field('REFRESH_START',ls,2,0,
     1      i_m_depth_next(:,ls,:),0.0_ldp,inext_relax)
        end do
!
! Monotone-cubic coefficients (log space, extended grid) for the
! captured per-frequency opacity/emissivity. Same kernels as the
! in-sweep CHI_COEF/ETA_COEF build.
!
	ALLOCATE(LG_WRK(KN_ND_EXT),STAT=IOS)
	IF(IOS .NE. 0)RETURN
	DO L=1,KN_NCF
	  DO I=1,KN_ND_EXT
	    LG_WRK(I)=LOG(MAX(DBLE(KN_CHI_EXT(I,L)),1.0E-300_LDP))
	  END DO
	  CALL MON_INT_FUNS_V2(KN_CHI_COEF(1,1,L),LG_WRK,LOG_R_EXT,
	1    KN_ND_EXT)
	  DO I=1,KN_ND_EXT
	    LG_WRK(I)=LOG(MAX(DBLE(KN_ETA_EXT(I,L)),1.0E-300_LDP))
	  END DO
	  CALL MON_INT_FUNS_V2(KN_ETA_COEF(1,1,L),LG_WRK,LOG_R_EXT,
	1    KN_ND_EXT)
	END DO
	DEALLOCATE(LG_WRK)
!
! Frozen-coefficient fingerprint (diagnostic): re-sum the rebuilt
! interpolation coefficients and track the drift against the first
! armed refresh. KN_FREEZE_COEF pins KN_CHI_EXT/KN_ETA_EXT, so the
! sums must be bitwise identical every refresh; any nonzero drift
! means a live coefficient leaked into the refresh operator.
!
	IF(KN_COEF_FROZEN)THEN
	  KN_COEF_FP_N=KN_COEF_FP_N+1
	  KN_COEF_FPR(1)=SUM(KN_CHI_COEF(1:KN_ND_EXT,1:4,1:KN_NCF))
	  KN_COEF_FPR(2)=SUM(KN_ETA_COEF(1:KN_ND_EXT,1:4,1:KN_NCF))
	  IF(KN_COEF_FP_N .EQ. 1)KN_COEF_FPB=KN_COEF_FPR
	  KN_COEF_FP_DRIFT=MAX(KN_COEF_FP_DRIFT,
	1    MAX(ABS(KN_COEF_FPR(1)-KN_COEF_FPB(1)),
	2        ABS(KN_COEF_FPR(2)-KN_COEF_FPB(2))))
!
! Element-wise checksum: standard 64-bit FNV-1a over every byte of
! the rebuilt KN_CHI_COEF/KN_ETA_COEF bit patterns (module
! procedures KN_FNV1A_COEF/KN_FNV1A_MIX8). A local change anywhere
! flips the hash even when the global sums above cancel it.
! Baseline is the first armed refresh; KN_COEF_HSH_BAD counts
! mismatches.
!
	  KN_COEF_HSH(1)=KN_FNV1A_COEF(KN_CHI_COEF)
	  KN_COEF_HSH(2)=KN_FNV1A_COEF(KN_ETA_COEF)
	  IF(KN_COEF_FP_N .EQ. 1)KN_COEF_HSHB=KN_COEF_HSH
	  IF(KN_COEF_HSH(1) .NE. KN_COEF_HSHB(1) .OR.
	1    KN_COEF_HSH(2) .NE. KN_COEF_HSHB(2))
	1    KN_COEF_HSH_BAD=KN_COEF_HSH_BAD+1_8
	END IF
!
	ALLOCATE(RES_LS(KN_NP),NST_LS(KN_NP),NPS_LS(KN_NP),
	1   NCP_LS(KN_NP),NNG_LS(KN_NP),NBD_LS(KN_NP),NTT_LS(KN_NP),
	2   NDV_LS(KN_NP),NMX_LS(KN_NP),NMT_LS(KN_NP),NCM_LS(KN_NP),
	3   NXT_LS(KN_NP),NP2_LS(KN_NP),NBB_LS(KN_NP),NTB_LS(KN_NP),
	4   RHO_M_LS(KN_NP),RHO_P_LS(KN_NP),
	5   NCL_LS(KN_NP),NNL_LS(KN_NP),KN_PROD_MASK(KN_NP),
	6   STAT=IOS)
	IF(IOS .NE. 0)RETURN
!
! The authoritative per-ray status survives the refresh epilogue:
! callers read KN_CS_LS/KN_CS_REA after the routine returns, so
! these live outside the scratch deallocate like FG_RAY_VC does.
!
	IF(ALLOCATED(KN_CS_LS))DEALLOCATE(KN_CS_LS,KN_CS_REA)
	ALLOCATE(KN_CS_LS(KN_NP),KN_CS_REA(KN_NP),STAT=IOS2)
	IF(IOS2 .NE. 0)RETURN
!
! KN_Q_RESID (diagnostic): per-ray scratch for the independent
! fixed-point residual; each ray owns its LS slot so the parallel
! loop needs no reduction. -1 marks rays that never reported.
!
	IF(KN_Q_RESID)THEN
	  IF(ALLOCATED(KN_Q_LS))DEALLOCATE(KN_Q_LS)
	  ALLOCATE(KN_Q_LS(KN_NP),STAT=IOS2)
	  IF(IOS2 .EQ. 0)KN_Q_LS=-1.0_LDP
	  ALLOCATE(KN_QA_Q(KN_NP,2),KN_QA_VOLD(KN_NP,2),
	1   KN_QA_VN(KN_NP,2),KN_QA_VM(KN_NP,2),
	2   KN_QA_J(KN_NP,2),KN_QA_L(KN_NP,2),STAT=IOS2)
	  IF(IOS2 .EQ. 0)THEN
	    KN_QA_Q=-1.0_LDP; KN_QA_VOLD=-1.0_LDP
	    KN_QA_VN=-1.0_LDP; KN_QA_VM=-1.0_LDP
	    KN_QA_J=0; KN_QA_L=0
	  END IF
!
! Cell-level accumulators: per-refresh fresh census. KN_QS_STAT
! marks each ray's verify outcome (0 = never reached the verify
! block); the KN_QC_*_RAY arrays collect every verify-pass DCELL
! per ray so each OpenMP worker writes only its own LS slice,
! and the channel totals are reduced serially after the ray
! loop. The flat KN_QC_* arrays keep the summary code unchanged.
!
	  KN_QC_READY=.FALSE.
	  ALLOCATE(KN_QS_STAT(KN_NP),KN_QC_HIST(2,403),
	1   KN_QC_HIST_RAY(KN_NP,2,403),KN_QC_N_RAY(KN_NP,2),
	2   KN_QC_NT_RAY(KN_NP,2,3),KN_QC_MAX_RAY(KN_NP,2),
	3   KN_QS_N_RAY(KN_NP,2),KN_QS_MAX_RAY(KN_NP,2),
	4   KN_QS_SUM2_RAY(KN_NP,2),KN_QS_ABS_RAY(KN_NP,2),
	5   KN_QS_FLR_RAY(KN_NP,2),STAT=IOS2)
	  IF(IOS2 .EQ. 0)THEN
	    KN_QS_STAT=0
	    KN_QC_HIST=0_8; KN_QC_HIST_RAY=0_8
	    KN_QC_N=0_8; KN_QC_N_RAY=0_8
	    KN_QC_NT=0_8; KN_QC_NT_RAY=0_8
	    KN_QC_MAX=0.0_LDP; KN_QC_MAX_RAY=0.0_LDP
	    KN_QS_N=0_8; KN_QS_N_RAY=0_8
	    KN_QS_MAX=0.0_LDP; KN_QS_MAX_RAY=0.0_LDP
	    KN_QS_SUM2=0.0_LDP; KN_QS_SUM2_RAY=0.0_LDP
	    KN_QS_ABS=0.0_LDP; KN_QS_ABS_RAY=0.0_LDP
	    KN_QS_FLR=0.0_LDP; KN_QS_FLR_RAY=0.0_LDP
	  END IF
!
! Readiness requires every array the accumulator and the serial
! reduction touch, not just a clean STAT: a partial allocation
! must leave the histogram off while the Q residual sweep runs
! unchanged. KN_QC_N/KN_QC_NT/KN_QC_MAX are SAVED scalars and
! need no allocation check.
!
	  IF(IOS2 .EQ. 0 .AND. ALLOCATED(KN_QC_HIST) .AND.
	1   ALLOCATED(KN_QC_HIST_RAY) .AND.
	2   ALLOCATED(KN_QC_N_RAY) .AND. ALLOCATED(KN_QC_NT_RAY)
	3   .AND. ALLOCATED(KN_QC_MAX_RAY) .AND.
	4   ALLOCATED(KN_QS_N_RAY) .AND. ALLOCATED(KN_QS_MAX_RAY)
	5   .AND. ALLOCATED(KN_QS_SUM2_RAY) .AND.
	6   ALLOCATED(KN_QS_ABS_RAY) .AND. ALLOCATED(KN_QS_FLR_RAY))
	1   THEN
	    KN_QC_READY=.TRUE.
	  ELSE
	    KN_QC_N=0_8; KN_QC_NT=0_8; KN_QC_MAX=0.0_LDP
	    KN_QS_N=0_8; KN_QS_MAX=0.0_LDP; KN_QS_SUM2=0.0_LDP
	    KN_QS_ABS=0.0_LDP; KN_QS_FLR=0.0_LDP
	    WRITE(LUER,'(A)')'    KN_QC cell histogram unavailable:'//
	1   ' allocation failed; Q residual unaffected'
	  END IF
	END IF
!
! KN_PA_* hold the per-ray per-channel solve results that
! kn_census_row writes to KNRAY_CENSUS_r*.txt. The capture keys
! (KN_RDUMP_LS*) drive that writer even when KN_Q_RESID is off,
! so allocating only inside the Q block left uninitialised
! channel columns in every census record (the 4.2E-322 garbage
! seen in the refresh-249 ray-83 row). Allocate when either
! consumer can run; fill sites stay ALLOCATED-guarded.
!
	IF(KN_Q_RESID .OR. KN_RDUMP_LS .GE. 0 .OR.
	1   KN_RDUMP_LS2 .GE. 0 .OR. KN_RDUMP_LS3 .GE. 0)THEN
	  IF(.NOT. ALLOCATED(KN_PA_RES))
	1   ALLOCATE(KN_PA_RES(KN_NP,2),KN_PA_OMG(KN_NP,2),
	2     KN_PA_IX(KN_NP,2),KN_PA_NP(KN_NP,2),STAT=IOS2)
	  IF(ALLOCATED(KN_PA_RES))THEN
	    KN_PA_RES=-1.0_LDP; KN_PA_OMG=-1.0_LDP
	    KN_PA_IX=-1; KN_PA_NP=-1
	  END IF
	END IF
!
! KN_JUMP_DIAG (diagnostic): per-ray/per-channel veto-trigger
! records, one slice per OpenMP worker. KN_JT_READY stays FALSE
! on allocation failure so FG_JUMP_MAX simply skips recording;
! the commit decision is unaffected either way.
!
	KN_JT_REFRESH=KN_JT_REFRESH+1
	IF(KN_JUMP_DIAG)THEN
	  KN_JT_READY=.FALSE.
	  IF(ALLOCATED(KN_JT))DEALLOCATE(KN_JT)
	  ALLOCATE(KN_JT(KN_NP,2),STAT=IOS2)
	  IF(IOS2 .EQ. 0 .AND. ALLOCATED(KN_JT))KN_JT_READY=.TRUE.
!
! KN_CEN (diagnostic): full-store jump census storage. Same
! gate and failure semantics as KN_JT -- KN_CEN_READY stays
! FALSE unless every array allocated and zeroed, and
! FG_JUMP_MAX skips all census writes while it is FALSE.
!
	  KN_CEN_READY=.FALSE.
	  IF(ALLOCATED(KN_CEN_NCELL))DEALLOCATE(KN_CEN_NCELL)
	  IF(ALLOCATED(KN_CEN_NSKV))DEALLOCATE(KN_CEN_NSKV)
	  IF(ALLOCATED(KN_CEN_NFLR))DEALLOCATE(KN_CEN_NFLR)
	  IF(ALLOCATED(KN_CEN_NEXC))DEALLOCATE(KN_CEN_NEXC)
	  IF(ALLOCATED(KN_CEN_HIST))DEALLOCATE(KN_CEN_HIST)
	  IF(ALLOCATED(KN_CEN_JMAX))DEALLOCATE(KN_CEN_JMAX)
	  IF(ALLOCATED(KN_CEN_TOP))DEALLOCATE(KN_CEN_TOP)
	  ALLOCATE(KN_CEN_NCELL(KN_NP,2),KN_CEN_NSKV(KN_NP,2),
	1   KN_CEN_NFLR(KN_NP,2),KN_CEN_NEXC(KN_NP,2),
	2   KN_CEN_JMAX(KN_NP,2),KN_CEN_HIST(KN_NP,2,KN_ND,KN_CEN_NB),
	3   KN_CEN_TOP(KN_NP,2,KN_CEN_NTOP),STAT=IOS2)
	  IF(IOS2 .EQ. 0)THEN
	    KN_CEN_NCELL=0; KN_CEN_NSKV=0; KN_CEN_NFLR=0
	    KN_CEN_NEXC=0; KN_CEN_HIST=0
	    KN_CEN_JMAX=0.0_LDP
	    DO KN_CEN_I=1,KN_NP
	      DO KN_CEN_J=1,2
	        DO KN_CEN_K=1,KN_CEN_NTOP
	          KN_CEN_TOP(KN_CEN_I,KN_CEN_J,KN_CEN_K)=KN_CEN_REC()
	        END DO
	      END DO
	    END DO
	    KN_CEN_READY=ALLOCATED(KN_CEN_NCELL) .AND.
	1   ALLOCATED(KN_CEN_NSKV) .AND. ALLOCATED(KN_CEN_NFLR) .AND.
	2   ALLOCATED(KN_CEN_NEXC) .AND. ALLOCATED(KN_CEN_HIST) .AND.
	3   ALLOCATED(KN_CEN_JMAX) .AND. ALLOCATED(KN_CEN_TOP)
	  END IF
	ELSE
	  KN_CEN_READY=.FALSE.
	END IF
	IF(KN_JUMP_DIAG)WRITE(LUER,'(A,L1,A,L1,A,I6)')
	1 '  KN-JT diag flag=',KN_JUMP_DIAG,
	2 ' ready=',KN_JT_READY,' refresh=',KN_JT_REFRESH
	RES_LS=0.0_LDP
	RHO_M_LS=0.0_LDP; RHO_P_LS=0.0_LDP
	NCL_LS=0_8; NNL_LS=0_8
	NST_LS=0; NPS_LS=0; NCP_LS=0; NNG_LS=0; NBD_LS=0; NTT_LS=0
	NDV_LS=0; NMX_LS=1; NMT_LS=0; NCM_LS=0; NXT_LS=-1; NP2_LS=0_8
! Rays that return before the classifier ran (NI<2, NCF<2,
! allocation failure) stay fail-closed.
	KN_CS_LS=KN_CS_INV; KN_CS_REA=5
! Fail closed until the post-solve census below proves every
! production ray certified FULL on this refresh; an aborted or
! incomplete refresh can never leave TRUE behind.
	FG_RF_ALL_CONV=.FALSE.
	NBB_LS=0_8; NTB_LS=0_8
	KN_AA_APP=0_8; KN_AA_VETO=0_8; KN_AA_REJ=0_8; KN_AA_SNG=0_8
	FG_RF_DCHG=0.0_LDP
	FG_RF_PEND=0.0_LDP
	FG_RF_FAILED=.FALSE.
	KN_HOT_SPENT=0
!
! KN_BADID (diagnostic): clear every ray-channel list at refresh
! top so the lists can only hold THIS refresh's last-pass cells.
! Buffers persist across refreshes to avoid reallocating; a ray
! that never solves this refresh leaves an empty list (matching
! NBD_LS=0), a ray whose list growth failed leaves N=-1. When the
! flag is off the whole structure is dropped -- zero cost on the
! default path.
!
	IF(ALLOCATED(KN_BADRAY) .AND. SIZE(KN_BADRAY,1) .NE. KN_NP)
	1   DEALLOCATE(KN_BADRAY)
	IF(KN_BADID_ON)THEN
	  IF(.NOT. ALLOCATED(KN_BADRAY))
	1     ALLOCATE(KN_BADRAY(KN_NP,2),STAT=IOS)
	  IF(ALLOCATED(KN_BADRAY))KN_BADRAY%N=0_8
	ELSE IF(ALLOCATED(KN_BADRAY))THEN
	  DO I=1,KN_NP
	    DO J=1,2
	      IF(ALLOCATED(KN_BADRAY(I,J)%V))
	1         DEALLOCATE(KN_BADRAY(I,J)%V)
	    END DO
	  END DO
	  DEALLOCATE(KN_BADRAY)
	END IF
!
! Per-ray commit verdict/delta: each thread writes only its own LS
! slot inside KNOP_RAY_SOLVE_V1. -1 marks rays that never reached
! the commit decision (unsolved/alloc-fail).
!
	IF(ALLOCATED(FG_RAY_VC))DEALLOCATE(FG_RAY_VC)
	IF(ALLOCATED(FG_RAY_DCH))DEALLOCATE(FG_RAY_DCH)
	ALLOCATE(FG_RAY_VC(KN_NP),FG_RAY_DCH(KN_NP),STAT=IOS)
	IF(IOS .EQ. 0)THEN
	  FG_RAY_VC=-1
	  FG_RAY_DCH=0.0_LDP
	END IF
!
! WP-3 committed census [KN_GATE_COMMIT_RES]: per-ray slots the
! post-commit verify pass fills. -1 marks rays whose commit was
! vetoed or that never reached the commit decision -- the
! actually-written census sums only slots >= 0.
!
	IF(ALLOCATED(FG_NBAD_CM_RAY))DEALLOCATE(FG_NBAD_CM_RAY)
	IF(ALLOCATED(FG_NTOT_CM_RAY))DEALLOCATE(FG_NTOT_CM_RAY)
	ALLOCATE(FG_NBAD_CM_RAY(KN_NP),FG_NTOT_CM_RAY(KN_NP),STAT=IOS)
	IF(IOS .EQ. 0)THEN
	  FG_NBAD_CM_RAY=-1_8
	  FG_NTOT_CM_RAY=-1_8
	END IF
	FG_RF_COMMIT_RES=-1.0_LDP
	FG_GS_NBAD_CM=0_8
	FG_GS_NTOT_CM=MERGE(0_8,-1_8,KN_GATE_COMMIT_RES)
!
! WP-4 line-search census [KN_STORE_LS]: per-refresh totals plus
! per-ray accepted alpha. -1 marks rays that never ran the
! search (certified, probe, or LS disarmed), -2 marks an LS
! rejection where no rung descended.
!
	FG_LS_HIST=0
	FG_LS_REJ=0
	FG_LS_N=0
	FG_LS_R0=0.0_LDP
	FG_LS_R1=0.0_LDP
	IF(ALLOCATED(FG_RAY_LSA))DEALLOCATE(FG_RAY_LSA)
	ALLOCATE(FG_RAY_LSA(KN_NP),STAT=IOS)
	IF(IOS .EQ. 0)FG_RAY_LSA=-1.0_LDP
	IF(ALLOCATED(FG_RAY_WI))DEALLOCATE(FG_RAY_WI)
	IF(ALLOCATED(FG_RAY_WL))DEALLOCATE(FG_RAY_WL)
	IF(ALLOCATED(FG_RAY_WS))DEALLOCATE(FG_RAY_WS)
	ALLOCATE(FG_RAY_WI(KN_NP),FG_RAY_WL(KN_NP),FG_RAY_WS(KN_NP),
	1   STAT=IOS)
	IF(IOS .EQ. 0)THEN
	  FG_RAY_WI=0
	  FG_RAY_WL=0
	  FG_RAY_WS=0
	END IF
!
	IF(ALLOCATED(KN_RES_PASS))DEALLOCATE(KN_RES_PASS)
	ALLOCATE(KN_RES_PASS(2*(KN_RAY_MAXPASS+KN_RAY_HOTPASSES)),
	1   STAT=IOS)
	IF(IOS .NE. 0)THEN
	  FG_RF_FAILED=.TRUE.
	  RETURN
	END IF
	KN_RES_PASS=0.0_LDP
!
! KN_NOCP_PROBE (diagnostic, phase 5.2): arm the per-pass
! telemetry only when the VADAT flag names a ray inside this
! model's ray set. An out-of-range index leaves the probe
! disarmed, so no ray can ever match it. The probe ray's thread
! is the only writer of the (pass,direction) arrays; every other
! ray keeps the production fast exit and commit policy.
!
	KN_NOP_ARM=.FALSE.
	IF(ALLOCATED(KN_NOP_RES))DEALLOCATE(KN_NOP_RES)
	IF(ALLOCATED(KN_NOP_AD))DEALLOCATE(KN_NOP_AD)
	IF(ALLOCATED(KN_NOP_OMG))DEALLOCATE(KN_NOP_OMG)
	IF(ALLOCATED(KN_NOP_RAT))DEALLOCATE(KN_NOP_RAT)
	IF(ALLOCATED(KN_NOP_AI))DEALLOCATE(KN_NOP_AI)
	IF(ALLOCATED(KN_NOP_AL))DEALLOCATE(KN_NOP_AL)
	IF(ALLOCATED(KN_NOP_DK))DEALLOCATE(KN_NOP_DK)
	IF(ALLOCATED(KN_NOP_J3))DEALLOCATE(KN_NOP_J3)
	IF(ALLOCATED(KN_NOP_CK))DEALLOCATE(KN_NOP_CK)
	IF(ALLOCATED(KN_NOP_SGN))DEALLOCATE(KN_NOP_SGN)
	IF(ALLOCATED(KN_NOP_W0))DEALLOCATE(KN_NOP_W0)
	IF(ALLOCATED(KN_NOP_FP))DEALLOCATE(KN_NOP_FP)
	IF(ALLOCATED(KN_NOP_SH))DEALLOCATE(KN_NOP_SH)
	IF(ALLOCATED(KN_NOP_CT))DEALLOCATE(KN_NOP_CT)
	IF(ALLOCATED(KN_NOP_HOT))DEALLOCATE(KN_NOP_HOT)
	IF(KN_NOCP_PROBE .AND. KN_NOCP_PROBE_LS .GE. 1 .AND.
	1   KN_NOCP_PROBE_LS .LE. KN_NP)THEN
	  KN_NOP_MAXP=MAX(KN_RAY_MAXPASS+KN_RAY_HOTPASSES+16,
	1   KN_CONT_NP+16)
	  ALLOCATE(KN_NOP_RES(KN_NOP_MAXP,2),KN_NOP_AD(KN_NOP_MAXP,2),
	1   KN_NOP_OMG(KN_NOP_MAXP,2),KN_NOP_RAT(KN_NOP_MAXP,2),
	2   KN_NOP_AI(KN_NOP_MAXP,2),KN_NOP_AL(KN_NOP_MAXP,2),
	3   KN_NOP_CT(KN_NOP_MAXP,2,5),KN_NOP_HOT(KN_NOP_MAXP,2),
	4   KN_NOP_DK(KN_NOP_MAXP,2,4),KN_NOP_J3(KN_NOP_MAXP,2,3),
	5   KN_NOP_CK(KN_NOP_MAXP,2,4),KN_NOP_SGN(KN_NOP_MAXP,2),
	6   KN_NOP_W0(KN_NOP_MAXP,2,2),KN_NOP_FP(KN_NOP_MAXP,2,6),
	7   KN_NOP_SH(KN_NOP_MAXP,2,36),STAT=IOS)
	  IF(IOS .EQ. 0)THEN
	    KN_NOP_RES=0.0_LDP; KN_NOP_AD=0.0_LDP
	    KN_NOP_OMG=0.0_LDP; KN_NOP_RAT=-1.0_LDP
	    KN_NOP_AI=0; KN_NOP_AL=0; KN_NOP_CT=0; KN_NOP_HOT=.FALSE.
	    KN_NOP_DK=-1.0_LDP; KN_NOP_J3=0.0_LDP
	    KN_NOP_CK=-2.0_LDP; KN_NOP_SGN=-1.0_LDP
	    KN_NOP_W0=0.0_LDP; KN_NOP_FP=0_8; KN_NOP_SH=0.0_LDP
	    KN_NOP_ARM=.TRUE.
	  END IF
	END IF
!
! KN_NOCP_PROBE store checksums (diagnostic): the probe ray must
! not write I_M_DEPTH_NEXT or I_P_DEPTH_NEXT through any path
! (commit, capped commit, heal). The retained-generation sums for
! the target ray are taken before and after the parallel loop;
! a nonzero delta means a write escaped the guard.
!
	IF(KN_NOP_ARM .AND. ALLOCATED(I_M_DEPTH_NEXT) .AND.
	1   ALLOCATED(I_P_DEPTH_NEXT))THEN
	  KN_NOP_SM0=SUM(I_M_DEPTH_NEXT(:,KN_NOCP_PROBE_LS,:))
	  KN_NOP_SP0=SUM(I_P_DEPTH_NEXT(:,KN_NOCP_PROBE_LS,:))
	ELSE
	  KN_NOP_SM0=-1.0_LDP; KN_NOP_SP0=-1.0_LDP
	END IF
!
! KN_FRESH_FR (WP-2 diagnostic): per-pass stale share of the |Q|
! donor weight, indexed (pass, dir, ray) with dir 1=I_M, 2=I_P.
! -1 marks a pass that never ran so tests can tell a real zero
! from no data. Sized like the NOP arrays so the whole
! maxpass+hotpass envelope fits. Disarmed runs deallocate so the
! flag alone controls the footprint.
!
	IF(ALLOCATED(KN_FRESH_FR))DEALLOCATE(KN_FRESH_FR)
	IF(FG_FRESH_DIAG)THEN
	  KN_FRESH_MAXP=MAX(KN_RAY_MAXPASS+KN_RAY_HOTPASSES+16,
	1   KN_CONT_NP+16)
	  ALLOCATE(KN_FRESH_FR(KN_FRESH_MAXP,2,KN_NP),STAT=IOS)
	  IF(IOS .EQ. 0)KN_FRESH_FR=-1.0_LDP
	END IF
!
	IF(ALLOCATED(KN_HOT_CNT))DEALLOCATE(KN_HOT_CNT)
	ALLOCATE(KN_HOT_CNT(KN_NCF),STAT=IOS)
	IF(IOS .EQ. 0)KN_HOT_CNT=0
!
! Snapshot the sibling reference scales for the FG_JUMP_MAX floor
! veto before the parallel loop: every KNOP_RAY_SOLVE_V1 thread then
! reads the same frozen values instead of racing sibling columns that
! other threads are committing into (OMP-race audit, Issue 1).
!
	IF(ALLOCATED(JMP_SIB_M))DEALLOCATE(JMP_SIB_M)
	IF(ALLOCATED(JMP_SIB_P))DEALLOCATE(JMP_SIB_P)
	ALLOCATE(JMP_SIB_M(KN_NCF),JMP_SIB_P(KN_NCF),STAT=IOS)
	IF(FG_JMP_FAIL_INJ)IOS=1
	IF(IOS .NE. 0)THEN
!
! Fail closed (Nov-2026 audit): a refresh that cannot allocate its
! sibling references did not run -- it must mark the field as
! unvalidated, not return silently and let small sweep metrics
! release the populations against a stale store.
!
	  FG_RF_FAILED=.TRUE.
	  WRITE(LUER,'(A)')'  KN-refresh aborted: JMP_SIB '//
	1    'allocation failed; field flagged unvalidated'
	  RETURN
	END IF
	CALL KN_JMP_SIBREF_V1(I_M_DEPTH_NEXT,JMP_SIB_M,IOS)
	CALL KN_JMP_SIBREF_V1(I_P_DEPTH_NEXT,JMP_SIB_P,IOS2)
	IF(IOS .NE. 0 .OR. IOS2 .NE. 0)THEN
	  FG_RF_FAILED=.TRUE.
	  WRITE(LUER,'(A,2I3)')'  KN-refresh aborted: sibling '//
	1    'reference failed (',IOS,',',IOS2,')'
	  RETURN
	END IF
!
! KN_SIB_DEPTH (diagnostic, [KN_JUMP_DIAG]): same-depth sibling
! snapshot for the ray-83 veto trigger measured in the isolation
! results -- model depth K=2, store slots 1434..1438 (field
! L=1435..1439), target ray 83, both channels. KN_JMP_SIBREF_V1's
! REF is a median of per-ray column maxima and cannot classify a
! same-depth anomaly; this snapshot resolves J_PNT(K,RS) per ray
! on the retained store BEFORE the parallel loop commits any ray.
! Reading sibling columns inside the loop would race those writes.
! Read-only; no solver state is touched.
!
	IF(KN_JUMP_DIAG .AND. ALLOCATED(J_PNT) .AND.
	1   ALLOCATED(COMP_DEPTH_IDX) .AND.
	2   ALLOCATED(I_P_DEPTH_NEXT) .AND.
	3   ALLOCATED(I_M_DEPTH_NEXT))THEN
	  CALL KN_SIB_DEPTH_SNAP_V1(2,1434,1438,83,
	1    I_M_DEPTH_NEXT,KN_SIB_M)
	  CALL KN_SIB_DEPTH_SNAP_V1(2,1434,1438,83,
	1    I_P_DEPTH_NEXT,KN_SIB_P)
!
! KN_GEO (diagnostic, same gate): geometry-conditioned sibling
! reps for the veto band -- store slots 1436..1438 (field
! L=1437..1439), both channels, same target ray and depth.
! Allocated once; the reps are overwritten each refresh before
! the loop, matching the KN_SIB_* lifetime.
!
	  IF(.NOT. ALLOCATED(KN_GEO_REPS))
	1   ALLOCATE(KN_GEO_REPS(2,3))
	  DO KN_SIB_IS=1,3
	    CALL KN_SIB_GEO_V1(2,1435+KN_SIB_IS,83,
	1     I_M_DEPTH_NEXT,KN_GEO_REPS(1,KN_SIB_IS))
	    CALL KN_SIB_GEO_V1(2,1435+KN_SIB_IS,83,
	1     I_P_DEPTH_NEXT,KN_GEO_REPS(2,KN_SIB_IS))
	  END DO
	END IF
!
! One ray per thread: each thread owns column LS of the shared module
! arrays (GAM, RAY_PNT, I_*_DEPTH_NEXT), so no atomics are needed.
! KN_MAX_THREADS bounds the per-thread NI*NCF work-array memory.
!
	N_TH=OMP_GET_MAX_THREADS()
	IF(N_TH .GT. KN_MAX_THREADS)N_TH=KN_MAX_THREADS
!
! Global memory budget: KN_MAX_THREADS alone bounds memory only when
! NI*NCF is fixed; scale threads down so N_TH*(~80 B per cell) stays
! under KN_RF_TOT_MB. MAXVAL(NI_RAY) is the largest per-ray NI.
!
	T2=80.0_LDP*MAXVAL(NI_RAY(1:KN_NP))*KN_NCF/1.0E+6_LDP
	IF(T2 .GT. 0.0_LDP)THEN
	  N_TH=MIN(N_TH,MAX(1,INT(KN_RF_TOT_MB/T2)))
	END IF
!
! P1-T1h topology checkpoint: serial point. KN_CHI_COEF/KN_ETA_COEF
! are frozen and JMP_SIB references are built; N_TH is final. Runs
! once per refresh, before any ray work, so the dump reflects the
! exact input topology the ray loop is about to see. Diagnostic-only
! (KNOP_DUMP_TOPO, default .FALSE.); a failed/absent dump never
! perturbs the solve.
!
	IF(KNOP_DUMP_TOPO)CALL DUMP_KNOP_TOPO_V1(N_TH)
!
! Ordered-march branch census: zero the per-refresh counters before
! the parallel ray loop; KNOP_RAY_SOLVE_V1 accumulates them.
!
	KN_CENS_ORD_RAY=0_8; KN_CENS_UNO_RAY=0_8
	KN_CENS_SFM=0_8; KN_CENS_SFOM=0_8
	KN_CENS_SFP=0_8; KN_CENS_SFOP=0_8
!
! Phase-4 Q-argmax store snapshot: re-resolve last refresh's
! argmax cell through J_PNT/COMP_DEPTH_IDX and save the
! committed store value before this refresh's commits run.
! First writable model-depth match wins, matching the report
! block's selection rule. Read-only; VB stays -1 when the cell
! has no writable store location.
!
	IF(KN_Q_RESID .AND. KN_QARG_OK .AND.
	1   ALLOCATED(J_PNT) .AND. ALLOCATED(COMP_DEPTH_IDX) .AND.
	2   ALLOCATED(I_M_DEPTH_NEXT) .AND. ALLOCATED(I_P_DEPTH_NEXT)
	3   .AND. KN_QARG_LS .GE. 1 .AND. KN_QARG_LS .LE. SIZE(J_PNT,2))THEN
	  KN_QARG_VB=-1.0_LDP
	  DO IQ_KM=1,SIZE(J_PNT,1)
	    IF(J_PNT(IQ_KM,KN_QARG_LS) .EQ. KN_QARG_J .AND.
	1   IQ_KM .LE. SIZE(COMP_DEPTH_IDX) .AND.
	2   COMP_DEPTH_IDX(IQ_KM) .GT. 0 .AND. KN_QARG_VB .LT. 0.0_LDP
	3   .AND. KN_QARG_L .GE. 2 .AND.
	4   KN_QARG_L-1 .LE. SIZE(I_M_DEPTH_NEXT,3))THEN
	      KN_QARG_K=IQ_KM; KN_QARG_KC=COMP_DEPTH_IDX(IQ_KM)
	      IF(KN_QARG_CH .EQ. 1)THEN
	        KN_QARG_VB=I_M_DEPTH_NEXT(KN_QARG_KC,KN_QARG_LS,
	1       KN_QARG_L-1)
	      ELSE
	        KN_QARG_VB=I_P_DEPTH_NEXT(KN_QARG_KC,KN_QARG_LS,
	1       KN_QARG_L-1)
	      END IF
	    END IF
	  END DO
	END IF
	T0=OMP_GET_WTIME()
!$OMP PARALLEL DO NUM_THREADS(N_TH) SCHEDULE(DYNAMIC)
!$OMP& DEFAULT(SHARED) PRIVATE(LS)
	DO LS=1,KN_NP
	  CALL KNOP_RAY_SOLVE_V1(LS,RES_LS(LS),NST_LS(LS),
	1    NPS_LS(LS),NCP_LS(LS),NNG_LS(LS),NBD_LS(LS),NTT_LS(LS),
	2    NDV_LS(LS),NMT_LS(LS),NCM_LS(LS),NMX_LS(LS),NXT_LS(LS),
	3    NP2_LS(LS),NBB_LS(LS),NTB_LS(LS),
	4    RHO_M_LS(LS),RHO_P_LS(LS),NCL_LS(LS),NNL_LS(LS))
	END DO
!$OMP END PARALLEL DO
!
! KN_NOCP_PROBE store verification (diagnostic): print the
! retained-generation checksums for the probe ray taken before
! and after the solve. Identical sums prove no commit, capped
! commit or heal wrote the target ray's store slices; the ray's
! KN-NOP pass report carries the measured candidate instead.
!
	IF(KN_NOP_ARM .AND. KN_NOP_SM0 .GE. 0.0_LDP .AND.
	1   ALLOCATED(I_M_DEPTH_NEXT) .AND. ALLOCATED(I_P_DEPTH_NEXT))
	1   THEN
	  KN_NOP_SM1=SUM(I_M_DEPTH_NEXT(:,KN_NOCP_PROBE_LS,:))
	  KN_NOP_SP1=SUM(I_P_DEPTH_NEXT(:,KN_NOCP_PROBE_LS,:))
	  WRITE(LUER,'(A,I4,A,2ES16.8,A,2ES16.8,A,2ES10.3)')
	1   '  KN-NOP store ray=',KN_NOCP_PROBE_LS,
	2   ' before M/P=',KN_NOP_SM0,KN_NOP_SP0,
	3   ' after M/P=',KN_NOP_SM1,KN_NOP_SP1,
	4   ' delta M/P=',KN_NOP_SM1-KN_NOP_SM0,
	5   KN_NOP_SP1-KN_NOP_SP0
	END IF
!
! KN_SEED_ARM summary (diagnostic): which seed the probe P solve
! actually ran from this refresh, arm-B fill coverage and the
! arm-C provenance flag, printed next to the store checksums so
! seed identity and unchanged-store evidence stay together.
!
	IF(KN_NOP_ARM .AND. KN_SEED_ARM .GE. 0 .AND. KN_DK_RDY)THEN
	  CALL ILF_KVB(LUER,' KN-SEED:',6,
	1   (/'ray     ','arm     ','used    ','sib fill',
	2   'sib map ','pcix    '/),
	3   (/ILF_VI(KN_NOCP_PROBE_LS),ILF_VI(KN_SEED_ARM),
	4   ILF_VI(KN_SEED_USED),ILF_VI(KN_SEED_NFILL),
	5   ILF_VI(KN_SEED_NMAP),ILF_VI(KN_SEED_PCIX)/))
	  CALL ILF_KVB(LUER,' KN-SEED-2:',9,
	1   (/'unmapped','retained','dead    ','pcref   ',
	2   'pcnp    ','dab     ','rmax    ','pcrs    ',
	3   'schg    '/),
	4   (/ILF_VI(KN_SEED_NUNM),ILF_VI(KN_SEED_NRET),
	5   ILF_VI(KN_DK_NDEAD),ILF_VI(KN_SEED_PCREF),
	6   ILF_VI(KN_SEED_PCNP),ILF_VR(KN_SEED_DAB,3),
	7   ILF_VR(KN_SEED_RMAX,3),ILF_VR(KN_SEED_PCRS,3),
	8   ILF_VR(KN_SEED_SCHG,4)/))
	  CALL ILF_KVB(LUER,' KN-SEED-3:',2,
	1   (/'eod even','eod odd '/),
	2   (/ILF_VR(KN_DK_EOD(1),3),ILF_VR(KN_DK_EOD(2),3)/))
	END IF
!
! Reduce the per-ray Q cell statistics into the channel totals.
! Every in-flight ray wrote only its own LS slice, so the sums
! and maxima are exact once the loop is joined; rays that never
! reached a verify pass contribute zeros.
!
	IF(KN_QC_READY)THEN
	  KN_QC_N=SUM(KN_QC_N_RAY,DIM=1)
	  KN_QC_NT=SUM(KN_QC_NT_RAY,DIM=1)
	  KN_QC_HIST=SUM(KN_QC_HIST_RAY,DIM=1)
	  DO J=1,2
	    KN_QC_MAX(J)=MAXVAL(KN_QC_MAX_RAY(:,J))
	    KN_QS_N(J)=SUM(KN_QS_N_RAY(:,J))
	    KN_QS_MAX(J)=MAXVAL(KN_QS_MAX_RAY(:,J))
	    KN_QS_SUM2(J)=SUM(KN_QS_SUM2_RAY(:,J))
	    KN_QS_ABS(J)=MAXVAL(KN_QS_ABS_RAY(:,J))
	    KN_QS_FLR(J)=MAXVAL(KN_QS_FLR_RAY(:,J))
	  END DO
	END IF
!
! KN_SIB_DEPTH report (diagnostic): the same-depth sibling
! distributions captured before the ray loop. N is the count of
! rays with a valid J_PNT(K,.) ray point and a finite positive
! retained value; order stats follow the documented nearest-rank
! convention. JMP_SIB_* are labelled explicitly: they are the
! median of per-ray column maxima over ALL compressing depths,
! not the same-depth median reported here.
!
	IF(KN_JUMP_DIAG)THEN
	  WRITE(LUER,'(A,I4,A,I4,A,I5,A,I5)')
	1   '  KN-SIB K=',2,' ray=',83,' slots L=',1435,'..',1439
	  DO KN_SIB_CH=1,2
	    DO KN_SIB_IS=1,5
	      IF(KN_SIB_CH .EQ. 1)THEN
	        KN_ST=KN_SIB_M(KN_SIB_IS)
	      ELSE
	        KN_ST=KN_SIB_P(KN_SIB_IS)
	      END IF
	      WRITE(LUER,'(A,I1,A,I4,A,I5,A,6ES12.5)')
	1       '    ch',KN_SIB_CH,' L=',KN_SIB_IS+1434,
	2       ' n=',KN_ST%N,' min,p10,med,p90,max,ray83=',
	3       KN_ST%VMIN,KN_ST%V10,KN_ST%VMED,KN_ST%V90,
	4       KN_ST%VMAX,KN_ST%VRAY
	      WRITE(LUER,'(A,I1,A,I4,A,I4,A,ES12.5,A,ES12.5)')
	1       '    ch',KN_SIB_CH,' L=',KN_SIB_IS+1434,
	2       ' rank=',KN_ST%RANK,' pct=',KN_ST%PCT,
	3       ' ref-colmax-med=',
	4       MERGE(JMP_SIB_M(KN_SIB_IS+1434),
	5            JMP_SIB_P(KN_SIB_IS+1434),KN_SIB_CH .EQ. 1)
	    END DO
	  END DO
!
! Candidate-scale context: when the ray-83 P-channel record exists
! (KN_JT is written during the loop and survives until the next
! refresh's reallocation), report the veto candidate against the
! same-depth P median and the ray's own retained value.
!
	  IF(KN_JT_READY .AND. 83 .LE. KN_NP .AND.
	1   KN_JT(83,2)%BR .GT. 0)THEN
	    KN_SIB_IK=KN_JT(83,2)%L2-1434
	    IF(KN_SIB_IK .GE. 1 .AND. KN_SIB_IK .LE. 5 .AND.
	1     KN_SIB_P(KN_SIB_IK)%VMED .GT. 0.0_LDP)THEN
	      WRITE(LUER,'(A,I5,A,4ES12.5)')
	1       '    KN-SIB ray83 ch2 trigger L=',KN_JT(83,2)%L2,
	2       ' v1,medP,v1/medP,v1/v2=',
	3       KN_JT(83,2)%V1,KN_SIB_P(KN_SIB_IK)%VMED,
	4       KN_JT(83,2)%V1/KN_SIB_P(KN_SIB_IK)%VMED,
	5       KN_JT(83,2)%V1/KN_JT(83,2)%V2
	    END IF
	  END IF
	END IF
!
! KN-GEO report (diagnostic): geometry-conditioned sibling stats
! for the veto band, captured before the ray loop. SUB(1)=all
! valid rays, SUB(2)=KN_GEO_NB nearest in impact parameter,
! SUB(3)=KN_GEO_NB nearest in local direction cosine MU=Z/R.
!
	IF(KN_JUMP_DIAG .AND. ALLOCATED(KN_GEO_REPS))THEN
	  KN_GEO_LAB(1)='all   '; KN_GEO_LAB(2)='nearP '
	  KN_GEO_LAB(3)='nearMU'
	  DO KN_SIB_CH=1,2
	    DO KN_SIB_IS=1,3
	      WRITE(LUER,'(A,I1,A,I5,A,I5,A,I4,A,3ES12.5)')
	1       '  KN-GEO ch',KN_SIB_CH,' slot=',1435+KN_SIB_IS,
	2       ' L=',1436+KN_SIB_IS,
	3       ' nraw=',KN_GEO_REPS(KN_SIB_CH,KN_SIB_IS)%NRAW,
	4       ' p_t,mu_t,gam_t=',
	5       KN_GEO_REPS(KN_SIB_CH,KN_SIB_IS)%P_T,
	6       KN_GEO_REPS(KN_SIB_CH,KN_SIB_IS)%MU_T,
	7       KN_GEO_REPS(KN_SIB_CH,KN_SIB_IS)%GAM_T
	      DO KN_SIB_IK=1,3
	        KN_GS=KN_GEO_REPS(KN_SIB_CH,KN_SIB_IS)%SUB(KN_SIB_IK)
	        WRITE(LUER,'(A,A6,A,I4,A,6ES12.5)')
	1       '    ',KN_GEO_LAB(KN_SIB_IK),' n=',KN_GS%N,
	2       ' min,p10,med,p90,max,ray83=',
	3       KN_GS%VMIN,KN_GS%V10,KN_GS%VMED,KN_GS%V90,
	4       KN_GS%VMAX,KN_GS%VRAY
	        WRITE(LUER,'(A,A6,A,I4,A,ES12.5)')
	1       '    ',KN_GEO_LAB(KN_SIB_IK),' rank=',
	2       KN_GS%RANK,' pct=',KN_GS%PCT
	      END DO
	    END DO
	  END DO
	END IF
!
! KN-CEN report (diagnostic): the full-store jump census. Cell
! counts cover every writable (KC>=1, valid JP) cell the veto
! scan examined; exceed counts use the same VR>FG_COMMIT_JUMP
! bound as the veto. The top list merges each ray's KN_CEN_NTOP
! records and sorts by VR descending (ties keep gather order:
! ray, then channel, then record slot -- deterministic). The
! region map sums exceed cells over (ray,channel) into
! (model depth, log-frequency band); band IB covers field
! frequencies in (NCF**((IB-1)/NB), NCF**(IB/NB)].
!
	IF(KN_CEN_READY)THEN
	  KN_CEN_NREJ=COUNT(MAXVAL(KN_CEN_JMAX,DIM=2)
	1   .GT. FG_COMMIT_JUMP)
	  WRITE(LUER,'(A,I6,A,I6)')
	1   '  KN-CEN refresh=',KN_JT_REFRESH,
	2   ' rays rejected(jump)=',KN_CEN_NREJ
	  DO KN_SIB_CH=1,2
	    WRITE(LUER,'(A,I1,A,4I12)')
	1     '    ch',KN_SIB_CH,' cells,skv,floor,exceed=',
	2     SUM(KN_CEN_NCELL(:,KN_SIB_CH)),
	3     SUM(KN_CEN_NSKV(:,KN_SIB_CH)),
	4     SUM(KN_CEN_NFLR(:,KN_SIB_CH)),
	5     SUM(KN_CEN_NEXC(:,KN_SIB_CH))
	  END DO
	  KN_CEN_NALL=KN_NP*2*KN_CEN_NTOP
	  ALLOCATE(KN_CEN_ALL(KN_CEN_NALL),KN_CEN_H2(KN_ND,KN_CEN_NB))
	  KN_CEN_NZ=0
	  DO KN_CEN_I=1,KN_NP
	    DO KN_CEN_J=1,2
	      DO KN_CEN_K=1,KN_CEN_NTOP
	        IF(KN_CEN_TOP(KN_CEN_I,KN_CEN_J,KN_CEN_K)%VR
	1       .GT. 0.0_LDP)THEN
	          KN_CEN_NZ=KN_CEN_NZ+1
	          KN_CEN_ALL(KN_CEN_NZ)=
	1         KN_CEN_TOP(KN_CEN_I,KN_CEN_J,KN_CEN_K)
	        END IF
	      END DO
	    END DO
	  END DO
	  DO KN_CEN_I=2,KN_CEN_NZ
	    KN_CEN_TMP=KN_CEN_ALL(KN_CEN_I)
	    KN_CEN_J=KN_CEN_I-1
	    DO WHILE(KN_CEN_J .GE. 1 .AND.
	1   KN_CEN_ALL(KN_CEN_J)%VR .LT. KN_CEN_TMP%VR)
	      KN_CEN_ALL(KN_CEN_J+1)=KN_CEN_ALL(KN_CEN_J)
	      KN_CEN_J=KN_CEN_J-1
	    END DO
	    KN_CEN_ALL(KN_CEN_J+1)=KN_CEN_TMP
	  END DO
	  DO KN_CEN_I=1,MIN(16,KN_CEN_NZ)
	    WRITE(LUER,'(A,I3,A,I4,A,I2,3I6,A,5ES12.5)')
	1     '    KN-CEN top ray=',KN_CEN_ALL(KN_CEN_I)%RS,
	2     ' ch=',KN_CEN_ALL(KN_CEN_I)%CH,
	3     ' ks,kc,jp,l2=',KN_CEN_ALL(KN_CEN_I)%KS,
	4     KN_CEN_ALL(KN_CEN_I)%KC,KN_CEN_ALL(KN_CEN_I)%JP,
	5     KN_CEN_ALL(KN_CEN_I)%L2,
	6     ' v1,v2,vms,vr,rat=',KN_CEN_ALL(KN_CEN_I)%V1,
	7     KN_CEN_ALL(KN_CEN_I)%V2,KN_CEN_ALL(KN_CEN_I)%VMS,
	8     KN_CEN_ALL(KN_CEN_I)%VR,KN_CEN_ALL(KN_CEN_I)%RAT
	  END DO
	  KN_CEN_H2=0
	  DO KN_CEN_K=1,KN_ND
	    DO KN_CEN_I=1,KN_CEN_NB
	      KN_CEN_H2(KN_CEN_K,KN_CEN_I)=
	1     SUM(KN_CEN_HIST(:,1,KN_CEN_K,KN_CEN_I))+
	2     SUM(KN_CEN_HIST(:,2,KN_CEN_K,KN_CEN_I))
	    END DO
	  END DO
	  DO KN_CEN_K=1,KN_ND
	    KN_CEN_NALL=SUM(KN_CEN_H2(KN_CEN_K,:))
	    IF(KN_CEN_NALL .GT. 0)THEN
	      WRITE(LUER,'(A,I4,A,I8)')
	1     '    KN-CEN map K=',KN_CEN_K,' exceed=',KN_CEN_NALL
	      DO KN_CEN_I=1,KN_CEN_NB
	        IF(KN_CEN_H2(KN_CEN_K,KN_CEN_I) .GT. 0)THEN
	          WRITE(LUER,'(A,I4,A,I8)')
	1         '      b',KN_CEN_I,'x',KN_CEN_H2(KN_CEN_K,KN_CEN_I)
	        END IF
	      END DO
	    END IF
	  END DO
	  DEALLOCATE(KN_CEN_ALL,KN_CEN_H2)
	END IF
	T1_W=OMP_GET_WTIME()-T0
!
! The per-ray residual replaces the one-bin-lag GS metric: a converged
! refresh means the compressing-branch field the next sweep reads is
! a fixed point of the wavelength coupling for the current source
! function, so the SE update may proceed immediately.
!
! W2 (17-Oct-2026): diverged rays report RESID=1.0 so a lone
! runaway cannot pin the max-norm backstop -- one diverged ray out
! of hundreds used to hold GS_MAXCHG=1.0 > GS_UNSAFE_TOL on every
! iteration. They are counted in FG_GS_NDIV and share-gated in
! SOLVE_FOR_POPS instead; the backstop still sees every
! non-diverged residual.
!
! MODE 1 probe isolation ([KN_NOCP_PROBE], 20-Nov-2026): every
! global pool below is built on KN_PROD_MASK, which excludes only
! the armed diagnostic ray (KN_NOCP_PROBE_RAY). The probe keeps
! solving, keeps its RES_LS/RHO_*_LS/census entries and all KN-NOP
! telemetry; it no longer feeds the residual maximum, the omega
! pool, the share censuses or the commit counters the controller
! reads. Its ordinary frequency-sweep store writes are NOT probe
! activity -- they use the production I_P field and stay included
! (see the sweep block comment near FG_GS_MAXCHG).
!
	KN_PROD_XRAY=0
	DO LS=1,KN_NP
	  KN_PROD_MASK(LS)=.NOT. KN_NOCP_PROBE_RAY(LS)
	  IF(.NOT. KN_PROD_MASK(LS))KN_PROD_XRAY=LS
	END DO
	KN_PROD_IST=KN_PROD_POOL_STAT(NDV_LS,KN_PROD_XRAY)
	KN_RF_RESID=KN_PROD_RESID_V1(RES_LS,NDV_LS,KN_PROD_XRAY)
	IF(KN_PROD_IST .EQ. 2)WRITE(LUER,'(A)')
	1  '    KN-PROD resid: no production rays -- fail-closed 1.0'
!
! Adaptive under-relaxation of the lagged store (KN_ADAPT_RELAX,
! default T): the residual maxima of successive refresh calls are the
! dominant-mode contraction factors rho_est of the outer
! sweep+refresh fixed-point map. omega = 1/(1+rho_est) damps an
! expansive or sign-flipping mode (rho_est >= 1) to <= 1/2 and lets a
! contracting map recover toward the undamped write. INEXT_RELAX is
! smoothed over calls so one noisy residual cannot swing it; the
! [0.05,1] clamp keeps the update causal (bounded damping) and
! prevents a collapsed residual from disabling relaxation forever.
! VADAT INEXT_RELAX then acts as the seed value. Oct-2026.
!
! W5 (17-Oct-2026, [FG_ADAPT_OMEGA_V2], default T): the old
! cross-iteration ratio miskeys omega -- the refresh residual drifts
! with the populations' source update, so a converging field can
! read rho_est~1 whether the map oscillates (wants omega~0.5) or
! contracts marginally (wants omega~1).
!
! A1 (FG_FIELD_DRIFT_AUDIT): the first same-map fix read the
! KN_RES_PASS max-envelope -- its successive slots are maxima over
! different ray/direction subsets as rays exit, enter hot mode or
! diverge, so their ratios are not contraction factors of any one
! map. RHO_M_LS/RHO_P_LS now carry each field solve's own median
! post-transient same-direction pass ratio (the inner map's
! asymptotic rate), and the omega update reads the 90th percentile
! of that pool: the dominant (slowest/oscillating) mode the
! lagged-store damping must counter, without the subset mixing or
! the single-ray sensitivity of a plain max. KN_RES_PASS is still
! filled below for telemetry only. F restores the cross-iteration
! estimate.
!
! MODE 1 (20-Nov-2026): an empty production pool reports the
! fail-closed 1.0 sentinel. That value must not enter omega
! adaptation on either path -- V2's pool has no production
! samples anyway, but the legacy cross-refresh ratio would read
! it as a measured residual and also write it into
! KN_RF_RESID_PRV as the next denominator. KN_PROD_OMEGA_OK
! keeps the whole block off for status 2 only; status 0/1 keep
! the existing behaviour exactly.
!
	IF(KN_ADAPT_RELAX .AND. KN_RF_RESID .GT. 0.0_LDP .AND.
	1   KN_PROD_OMEGA_OK(KN_PROD_IST))THEN
!
! WP-5 [KN_OMEGA_SGN]: signed-Aitken omega from the outer store-map
! residual sequence measured inside the sweep write. On LFALL the
! retry budget is spent or no fresh sweep arrived, and control
! drops to the unaccelerated estimator below.
!
	  L_OS_FB=.FALSE.
	  IF(KN_OMEGA_SGN)THEN
	    CALL FG_OSGN_UPDATE(INEXT_RELAX,T2,L_OS_FB,L_OS_IC)
	    IF(.NOT. L_OS_FB)THEN
	      INEXT_RELAX=T2
	      IF(CONV_DIAG_LVL .GE. 2)THEN
	        CALL ILF_KVB(LUER,' OMEGA-SGN:',4,
	1        (/'icode','|r_cur|^2','|r_prev|^2','applied omega'/),
	2        (/ILF_VI(FG_OSGN_WHYN),ILF_VR(FG_OSGN_W(2),3),
	3        ILF_VR(FG_OSGN_W(3),3),ILF_VR(INEXT_RELAX,3)/))
	      END IF
	    END IF
	  END IF
	  IF(.NOT. KN_OMEGA_SGN .OR. L_OS_FB)THEN
	  IF(FG_ADAPT_OMEGA_V2)THEN
	    CALL KN_OMEGA_POOL_V1(RHO_M_LS,RHO_P_LS,NDV_LS,
	1      INEXT_RELAX,T2,L,RHO_H(2),RHO_H(1),RHO_MX,
	2      KN_PROD_XRAY)
	    IF(CONV_DIAG_LVL .GE. 2)THEN
	      IF(L .GE. KN_RHO_MIN_SAM)THEN
	        CALL ILF_KVB(LUER,' OMEGA-EST:',5,
	1        (/'rho_p90','rho_med','rho_max','n_ray',
	2        'applied omega'/),
	3        (/ILF_VR(RHO_H(2),3),ILF_VR(RHO_H(1),3),
	4        ILF_VR(RHO_MX,3),ILF_VI(L),ILF_VR(T2,3)/))
	      ELSE
	        CALL ILF_KVB(LUER,' OMEGA-EST:',3,
	1        (/'n_ray','min_sam','retained omega'/),
	2        (/ILF_VI(L),ILF_VI(KN_RHO_MIN_SAM),
	3        ILF_VR(INEXT_RELAX,3)/))
	      END IF
	    END IF
	    INEXT_RELAX=T2
	  ELSE IF(KN_RF_RESID_PRV .GT. 0.0_LDP)THEN
	    T2=KN_RF_RESID/KN_RF_RESID_PRV
	    T2=MIN(MAX(T2,0.0_LDP),50.0_LDP)
	    INEXT_RELAX=0.5_LDP*INEXT_RELAX+
	1      0.5_LDP*MIN(1.0_LDP,MAX(0.05_LDP,1.0_LDP/(1.0_LDP+T2)))
	  END IF
	  END IF
	  KN_RF_RESID_PRV=KN_RF_RESID
	END IF
!
! W4 (17-Oct-2026): keep both metric semantics. The sweep churn
! (fresh solve vs stored field -- what the populations saw) is
! snapshotted into FG_SW_* before FG_GS_* takes the refresh
! fixed-point values; SOLVE_FOR_POPS now reads both. MOM keeps
! the identical split in MOM_SW_*.
!
	FG_SW_MAXCHG=FG_GS_MAXCHG
	FG_SW_NCONV=FG_GS_NCONV
	FG_SW_MAXSYM=FG_GS_MAXSYM
	FG_SW_SYMK=FG_GS_SYMK;  FG_SW_SYMR=FG_GS_SYMR
	FG_SW_SYML=FG_GS_SYML;  FG_SW_SYMC=FG_GS_SYMC
	FG_GS_MAXCHG=KN_RF_RESID
	FG_GS_NCONV=SUM(NST_LS,MASK=KN_PROD_MASK)
!
! C1 (Nov-2026): same-census cap numerator. NCP_LS/NNG_LS accumulate
! cap/floor events over EVERY pass of the field solve while the
! gate divides by the last-pass cell census FG_GS_NTOT, so a ray
! that ran 30 passes reported ~30x its last-pass events. NCL_LS/
! NNL_LS carry only the last pass plus the commit-phase events --
! one event per retained cell, the units the gate divides by.
! FG_INEXT_CAPPED keeps the cumulative all-pass accounting for
! checkpoint comparability; NDV stays out of the numerator here
! (the gate tiers diverged rays separately via FG_GS_NDIV).
!
	FG_RF_CAPPED=SUM(NCL_LS,MASK=KN_PROD_MASK)+
	1  SUM(NNL_LS,MASK=KN_PROD_MASK)
	FG_INEXT_CAPPED=FG_INEXT_CAPPED+
	1  SUM(NCP_LS,MASK=KN_PROD_MASK)+SUM(NNG_LS,MASK=KN_PROD_MASK)+
	2  SUM(NDV_LS,MASK=KN_PROD_MASK)
	FG_GS_NDIV=SUM(NDV_LS,MASK=KN_PROD_MASK)
	FG_GS_NBAD=SUM(NBD_LS,MASK=KN_PROD_MASK)
	FG_GS_NTOT=SUM(NTT_LS,MASK=KN_PROD_MASK)
	FG_GS_NBAD_BLK=SUM(NBB_LS,MASK=KN_PROD_MASK)
	FG_GS_NTOT_BLK=SUM(NTB_LS,MASK=KN_PROD_MASK)
!
! WP-3 committed census: the post-commit verify fills
! FG_NBAD_CM_RAY only on rays whose WRITE_STORE /
! WRITE_STORE_CAP actually ran; vetoed or unsolved rays keep -1
! and fall out of the sum, so the gate reads only cells the
! refresh really wrote.
!
	IF(KN_GATE_COMMIT_RES .AND. ALLOCATED(FG_NBAD_CM_RAY))THEN
	  FG_GS_NBAD_CM=SUM(FG_NBAD_CM_RAY,
	1    MASK=FG_NBAD_CM_RAY .GE. 0_8)
	  FG_GS_NTOT_CM=SUM(FG_NTOT_CM_RAY,
	1    MASK=FG_NTOT_CM_RAY .GE. 0_8)
	END IF
	WRITE(LUER,'(/,A)')' --------------------------------- KNOP FIELD ----------------------------------'
	WRITE(LUER,'(A)')'  KNOP I_NEXT refresh (lagged coupling):'
	WRITE(LUER,'(A,ES12.4,A,ES9.1,A)')
	1  '    residual max=',KN_RF_RESID,'  (tol',KN_RAY_TOL_EFF,')'
	WRITE(LUER,'(A,I6)')'    passes<=',MAXVAL(NPS_LS)
! T-06 ledger: total per-ray passes this refresh fed to the
! ITER_LEDGER np_rf column (audit F-22/F-24).
	IF(LEDG_ACTIVE)LEDG_NP_RF=LEDG_NP_RF+SUM(NPS_LS)
	WRITE(LUER,'(A,I8)')'    diverged rays=',
	1  SUM(NDV_LS,MASK=KN_PROD_MASK)
	WRITE(LUER,'(A,I8)')'    clamp events=',
	1  SUM(NNG_LS,MASK=KN_PROD_MASK)
	IF(KN_PROD_XRAY .GT. 0)CALL ILF_KVB(LUER,' KN-PROBE:',4,
	1  (/'ray  ','resid','div  ','nbad'/),
	2  (/ILF_VI(KN_PROD_XRAY),ILF_VR(RES_LS(KN_PROD_XRAY),3),
	3  ILF_VI(NDV_LS(KN_PROD_XRAY)),ILF_VI(INT(NBD_LS(KN_PROD_XRAY)))/))
	WRITE(LUER,'(A,I14)')'    same-census cap/floor=',FG_RF_CAPPED
	WRITE(LUER,'(A,I14,A,I14,A,ES9.2)')
	1  '    unconverged cells=',FG_GS_NBAD,' of',FG_GS_NTOT,
	2  '   frac=',DBLE(FG_GS_NBAD)/MAX(1_8,FG_GS_NTOT)
!
! Bad-cell identity census (diagnostic, [KN_BADID]): merge the
! per-ray last-pass lists over the same production mask NBD_LS
! summed into FG_GS_NBAD, sort/dedup, and diff against last
! refresh's census. Answers whether the unresolved cells are the
! same cells every refresh (a persistent residual floor) or a
! churning population. Serial section -- the lists are complete
! once the parallel ray loop joined.
!
	IF(KN_BADID_ON .AND. ALLOCATED(KN_BADRAY))
	1   CALL KN_BADID_MERGE_V1(NBD_LS,KN_PROD_MASK,KN_NP,LUER)
	WRITE(LUER,'(A,I14)')'    store cells>50%=',FG_GS_NCONV
!
! Sweep-semantics drift pair on one line (round-2 phase-2):
! fg_sw_one is the stored-field-relative max, fg_sw_sym the
! max-magnitude-relative companion. fg_sw_one>>fg_sw_sym means the
! worst cell changed by orders of magnitude (a one-sided
! magnitude ratio), not that the field churned by that factor.
!
	WRITE(LUER,'(A,ES12.4,A,ES12.4)')
	1  '    sweep drift: fg_sw_one=',FG_SW_MAXCHG,
	2  ' fg_sw_sym=',FG_SW_MAXSYM
	IF(FG_SW_SYMR .GT. 0)CALL ILF_KVB(LUER,' FG-SW-SYM:',4,
	1  (/'argmax k','r      ','f      ','ch     '/),
	2  (/ILF_VI(FG_SW_SYMK),ILF_VI(FG_SW_SYMR),
	3  ILF_VI(FG_SW_SYML),ILF_VI(FG_SW_SYMC)/))
	WRITE(LUER,'(A,I14,A,I14)')
	1  '    best-pass bad cells=',FG_GS_NBAD_BLK,' of',
	2  FG_GS_NTOT_BLK
	IF(FG_LS_N .GT. 0 .OR. FG_LS_REJ .GT. 0)THEN
	  WRITE(LUER,'(A,5I7,A,I7)')
	1    '    store_ls alpha 1/.5/.25/.125/nc:',
	2    FG_LS_HIST(1),FG_LS_HIST(2),FG_LS_HIST(3),
	3    FG_LS_HIST(4),FG_LS_HIST(5),'  rej=',FG_LS_REJ
	  IF(FG_LS_N .GT. 0)WRITE(LUER,'(A,2ES12.4)')
	1    '    store_ls res before/after:',
	2    FG_LS_R0/FG_LS_N,FG_LS_R1/FG_LS_N
	END IF
	CALL ILF_KVB(LUER,' HEAL:',4,
	1  (/'healed slots  ','commit rejects','nc rejects    ',
	2  'nc capped     '/),
	3  (/ILF_VI(FG_DIV_HEAL),ILF_VI(FG_COMMIT_REJ),
	4  ILF_VI(FG_NC_REJ),ILF_VI(FG_NC_CAP)/))
	IF(KN_HOT_SPENT .GT. 0)WRITE(LUER,'(A,I8,A,I6)')
	1  '    hot-pass budget spent=',INT(MIN(KN_HOT_SPENT,2**30_8)),
	2  '  cap=',KN_HOT_TOTAL_PASSES
	WRITE(LUER,'(A,F9.1,A)')'    t=',T1_W,' s'
	WRITE(LUER,'(A,ES12.4,A,ES12.4)')
	1  '    retained-field delta: max=',FG_RF_DCHG,
	2  ' pending=',FG_RF_PEND
	IF(KN_ADAPT_RELAX)WRITE(LUER,'(A,ES10.3)')
	1  '    adaptive INEXT_RELAX: omega=',INEXT_RELAX
!
! Ray exit census: which stop rule ended each field solve (codes in
! KNOP_RAY_SOLVE_V1). Stall and cap exits leave above-tolerance
! cells that the release gate still reads as immature, so their
! counts and bad-cell share decide whether the stall criterion or
! the pass cap is the refresh bottleneck.
!
! The probe keeps its exit-class and max-residual telemetry but not
! its bad cells: NX_BAD feeds FG_GS_NSTAL/NPLAT below and those are
! gate inputs (GS_NBAD_STAL/PLAT shares), so they are production
! only under MODE 1.
!
	NX_CNT=0; NX_BAD=0; NX_RMX=0.0_LDP
	DO LS=1,KN_NP
	  NX_CNT(NXT_LS(LS))=NX_CNT(NXT_LS(LS))+1
	  IF(KN_PROD_MASK(LS))
	1    NX_BAD(NXT_LS(LS))=NX_BAD(NXT_LS(LS))+NBD_LS(LS)
	  NX_RMX(NXT_LS(LS))=MAX(NX_RMX(NXT_LS(LS)),RES_LS(LS))
	END DO
!
! Bug fix (30-Oct-2026 audit): FG_GS_NSTAL/NPLAT were set from
! NX_BAD BEFORE this census filled it, so the stall/plateau share
! the release gate reads (GET_FG_GS_MATURITY GS_NBAD_STAL/PLAT)
! was always zero. Not flag-gated: the counters were dead code,
! never a working gate input. Stall and cap exits count
! together (both are still-contracting stop rules); plateau is
! the IXIT=6 class.
!
	FG_GS_NSTAL=NX_BAD(3)+NX_BAD(4)
	FG_GS_NPLAT=NX_BAD(6)
	WRITE(LUER,'(A,I5,6(A,I5))')
	1  '    ray exits: exact=',NX_CNT(0),' tol=',NX_CNT(1),
	2  ' bulk=',NX_CNT(2),' stall=',NX_CNT(3),' cap=',NX_CNT(4),
	3  ' div=',NX_CNT(5),' plat=',NX_CNT(6)
!
! Certification census (Phase 2.15): the authoritative
! six-class status the commit gate consumed. Probe excluded --
! it never enters a production commit decision.
!
! WP-1 invariant I4 (26-Nov-2026): the all-ray census counts only
! rays that carry a transfer domain -- NI_RAY >= 2, a marchable
! interval. A vacuous NI=1 ray is not work: under KN_NI1_FULL=T
! it certifies FULL outside the denominator instead of inflating
! NFULL past NACT, and under F its INV no longer silently sits in
! a count it could never leave. The certification classes keep
! the wider production mask so every solved ray's status is still
! visible in CERT, while KN_NINV counts every production INV --
! domain or not -- so an early return left INV (reachable only
! for genuinely invalid geometry, or KN_NI1_FULL=F on an NI=1
! ray) still fails the all-ray verdict closed.
!
	KN_NACT=COUNT(KN_PROD_MASK .AND. (NI_RAY .GE. 2))
	KN_NFULL=COUNT(KN_CS_LS .EQ. KN_CS_FULL .AND. KN_PROD_MASK
	1   .AND. (NI_RAY .GE. 2))
	KN_NINV=COUNT(KN_CS_LS .EQ. KN_CS_INV .AND. KN_PROD_MASK)
	KN_CCLS(0)=KN_NFULL
	KN_CCLS(1)=COUNT(KN_CS_LS .EQ. KN_CS_BULK .AND. KN_PROD_MASK)
	KN_CCLS(2)=COUNT(KN_CS_LS .EQ. KN_CS_ITLIM .AND. KN_PROD_MASK)
	KN_CCLS(3)=COUNT(KN_CS_LS .EQ. KN_CS_STAG .AND. KN_PROD_MASK)
	KN_CCLS(4)=COUNT(KN_CS_LS .EQ. KN_CS_DIV .AND. KN_PROD_MASK)
	KN_CCLS(5)=KN_NINV
	CALL ILF_KVB(LUER,' CERT:',6,
	1  (/'full ','bulk ','itlim','stag ','div  ','inv  '/),
	2  (/ILF_VI(KN_CCLS(0)),ILF_VI(KN_CCLS(1)),
	3  ILF_VI(KN_CCLS(2)),ILF_VI(KN_CCLS(3)),
	4  ILF_VI(KN_CCLS(4)),ILF_VI(KN_CCLS(5))/))
!
! All-ray verdict (Phase 2.17): TRUE only when every production
! ray certified FULL this refresh. An incomplete census (rays
! still INV) or a failed refresh stage reads FALSE.
! WP-1 (26-Nov-2026): the no-INV conjunct is explicit. INV rays
! without a transfer domain (NI_RAY < 2 under KN_NI1_FULL=F, or
! NI_RAY=0/invalid geometry) fall outside NACT, so the
! NFULL==NACT test alone cannot see them -- KN_NINV counts them
! directly and fails the verdict closed.
!
	FG_RF_ALL_CONV=(.NOT. FG_RF_FAILED) .AND.
	1   (KN_NFULL .EQ. KN_NACT) .AND. KN_NACT .GT. 0 .AND.
	2   KN_NINV .EQ. 0
	WRITE(LUER,'(A,L2,A,I5,A,I5,A,I5)')
	1  '    rf_all_conv=',FG_RF_ALL_CONV,' full=',KN_NFULL,
	2  ' active=',KN_NACT,' inv=',KN_NINV
!
! Phase 2.27 (diagnostic, observational only): per-ray certification
! table for the KN_RDUMP_LS* capture runs. The OUTGEN census prints
! aggregate counts only; the audit needs every ray's KN_CS class,
! exit code, residual and per-channel context to test whether
! 81P/82P are outliers or a class. Gated on the same armed-ray
! keys so ordinary production runs write nothing and stay
! byte-identical.
!
	IF(KN_RDUMP_LS .GE. 0 .OR. KN_RDUMP_LS2 .GE. 0 .OR.
	1   KN_RDUMP_LS3 .GE. 0)THEN
	  WRITE(FN_D,'(A,I0,A)')'KNRAY_CENSUS_r',
	1   KN_DIAG_REFRESH,'.txt'
	  OPEN(NEWUNIT=U_D,FILE=FN_D,FORM='FORMATTED',
	1   STATUS='UNKNOWN',POSITION='APPEND',IOSTAT=IOS_D)
	  IF(IOS_D .EQ. 0)THEN
	    DO LS=1,KN_NP
              call kn_census_row(u_d,kn_diag_refresh,ls,kn_cs_ls(ls),
     1          kn_cs_rea(ls),nxt_ls(ls),nbd_ls(ls),res_ls(ls),
     2          kn_p(ls),ni_ray(ls),kn_pa_res(ls,:),kn_pa_ix(ls,:),
     3          kn_pa_np(ls,:),kn_pa_omg(ls,:),kn_prod_mask(ls))
	    END DO
	    CLOSE(U_D)
	  END IF
	END IF
!
! Floored bulk exits are now distinguishable from the stall/cap
! stop rules by their residual ceiling (edited,
! 20-Oct-2026): a bulk count with maxres <= KN_RAY_BULK_TOL is
! converged-class, anything above it failed the floor and exited
! through a different class instead.
!
	IF(NX_CNT(2) .GT. 0)
	1  WRITE(LUER,'(A,ES10.3,A,ES10.3)')
	2  '    bulk rays: maxres=',NX_RMX(2),
	3  '  floor=',KN_RAY_BULK_TOL
	IF(NX_CNT(3)+NX_CNT(4)+NX_CNT(6) .GT. 0)THEN
	  WRITE(LUER,'(A,ES10.3,A,I14)')
	1    '    stall/cap rays: maxres=',
	2    MAX(NX_RMX(3),MAX(NX_RMX(4),NX_RMX(6))),
	3    ' bad cells=',NX_BAD(3)+NX_BAD(4)
	END IF
	IF(NX_CNT(-1) .GT. 0)THEN
	  WRITE(LUER,'(A,I5)')'    ray exits: unsolved=',NX_CNT(-1)
	END IF
	IF(NX_CNT(-2) .GT. 0)THEN
	  WRITE(LUER,'(A,I5)')'    ray exits: FAILED build=',NX_CNT(-2)
	END IF
	IF(FG_ORD_AA)THEN
	  CALL ILF_KVB(LUER,' AA:',4,
	1    (/'applied   ','vetoed    ','rejected  ','solve-fail'/),
	2    (/ILF_VI(INT(KN_AA_APP)),ILF_VI(INT(KN_AA_VETO)),
	3    ILF_VI(INT(KN_AA_REJ)),ILF_VI(INT(KN_AA_SNG))/))
	END IF
	IF(FG_ORD_P2DAMP)THEN
	  WRITE(LUER,'(A,I14)')
	1    '    p2damped writes=',SUM(NP2_LS)
	END IF
!
! Ordered-march branch census: the effective per-ray branch actually
! executed this refresh (ORD_SWEEP folds FG_ORD_SWEEP, HAVE_PACK,
! NI>=3 and the SPW alloc fallback), plus per-channel solve counts so
! SWEEP_FLD vs SWEEP_FLD_ORD use is auditable rather than inferred
! from the KN_RAY_ORDERED input flag.
!
	WRITE(LUER,'(2(A,I8))')
	1  '    march census: ord rays=',KN_CENS_ORD_RAY,
	2  '  unordered rays=',KN_CENS_UNO_RAY
	WRITE(LUER,'(A,4I10)')
	1  '    solves M ord, M uno, P ord, P uno=',
	2  KN_CENS_SFOM,KN_CENS_SFM,KN_CENS_SFOP,KN_CENS_SFP
!
! KN_Q_RESID (diagnostic): the independent fixed-point residual --
! max over rays of the one-pass map application on each channel's
! converged field. Compare against the refresh residual above
! (solver's own last-pass change) and the retained-field delta
! (store-to-store drift): a large q with small refresh residual
! means the committed field is not a fixed point of the map.
!
	IF(KN_Q_RESID .AND. ALLOCATED(KN_Q_LS))THEN
	  T2=MAXVAL(KN_Q_LS)
	  WRITE(LUER,'(A,ES12.5,A,I8)')
	1    '    independent q residual max=',T2,
	2    '  rays reported=',COUNT(KN_Q_LS .GE. 0.0_LDP)
!
! Ray census: KN_QS_STAT separates evaluated rays (1) from
! diverged skips (2), degenerate/NI<2 early returns (3),
! verify-alloc failures (4), missing-field skips (5), ray-local
! alloc failures (6) and rays that never reached the verify
! block (0). "rays reported" above counts KN_Q_LS>=0, which is
! the evaluated set; this census says why the rest did not
! report instead of folding them into the -1 sentinel pool.
!
	  IF(ALLOCATED(KN_QS_STAT))THEN
	    WRITE(LUER,'(A,A,7(I8))')
	1    '    q ray census eval,div,ni<2,allocF,nofld,rayalloc,',
	2    'unreached=',
	3    COUNT(KN_QS_STAT .EQ. 1),COUNT(KN_QS_STAT .EQ. 2),
	4    COUNT(KN_QS_STAT .EQ. 3),COUNT(KN_QS_STAT .EQ. 4),
	5    COUNT(KN_QS_STAT .EQ. 5),COUNT(KN_QS_STAT .EQ. 6),
	6    COUNT(KN_QS_STAT .EQ. 0)
	  END IF
!
! Q argmax attribution: global max over the per-ray per-channel
! table, its depth/frequency cell, the pre/post-pass values and
! column peak there, the production worst ray for comparison,
! and the per-ray max distribution. The denominator audit shows
! whether the max sits on a floor-dominated cell
! (VOLD < 1e-4*VMAXF) rather than a significant-intensity cell.
!
	  IF(ALLOCATED(KN_QA_Q))THEN
	    IQ_T=-1.0_LDP; IQ_R=0; IQ_C=0
	    DO I=1,SIZE(KN_QA_Q,1)
	      DO J=1,2
	        IF(KN_QA_Q(I,J) .GT. IQ_T)THEN
	          IQ_T=KN_QA_Q(I,J); IQ_R=I; IQ_C=J
	        END IF
	      END DO
	    END DO
	    IF(IQ_R .GT. 0)THEN
	      IQ_W=MAXLOC(RES_LS,DIM=1)
!
! Coincidence classification (diagnostic): the Q argmax cell is
! (ray IQ_R, channel IQ_C, ray-local depth KN_QA_J, field
! frequency KN_QA_L). The production refresh residual argmax is
! ray IQ_W with per-ray worst cell (FG_RAY_WI,FG_RAY_WL) in the
! same depth/freq index space; the production residual does not
! record a channel, so channel coincidence is reported as n/a.
! Same ray alone is NOT coincidence.
!
	      IF(IQ_W .LE. 0 .OR. RES_LS(IQ_W) .LE. 0.0_LDP)THEN
	        WRITE(LUER,'(A,I4,A,I1,A,A)')
	1        '    q argmax ray=',IQ_R,' ch=',IQ_C,
	2        ' prod-coincidence=NO-VALID-PROD-ARGMAX'
	      ELSE IF(ALLOCATED(FG_RAY_WI) .AND. ALLOCATED(FG_RAY_WL)
	1     .AND. IQ_R .EQ. IQ_W .AND.
	2     KN_QA_J(IQ_R,IQ_C) .EQ. FG_RAY_WI(IQ_W) .AND.
	3     KN_QA_L(IQ_R,IQ_C) .EQ. FG_RAY_WL(IQ_W))THEN
	        WRITE(LUER,'(A,I4,A,I1,A,ES11.3,A,I6)')
	1        '    q argmax ray=',IQ_R,' ch=',IQ_C,
	2        ' prod-coincidence=SAME-RAY-SAME-CELL prod resid=',
	3        RES_LS(IQ_W),' passes=',NPS_LS(IQ_R)
	      ELSE IF(IQ_R .EQ. IQ_W)THEN
	        WRITE(LUER,'(A,I4,A,I1,A,I6,I6,A,I6,I6,A,ES11.3,A,I6)')
	1        '    q argmax ray=',IQ_R,' ch=',IQ_C,
	2        ' prod-coincidence=SAME-RAY-DIFF-CELL q(j,l)=',
	3        KN_QA_J(IQ_R,IQ_C),KN_QA_L(IQ_R,IQ_C),
	4        ' prod(j,l)=',FG_RAY_WI(IQ_W),FG_RAY_WL(IQ_W),
	5        ' resid=',RES_LS(IQ_W),' passes=',NPS_LS(IQ_R)
	      ELSE
	        WRITE(LUER,'(A,I4,A,I1,A,I6,I6,A,I6,I6,I6,A,ES11.3,A,I6)')
	1        '    q argmax ray=',IQ_R,' ch=',IQ_C,
	2        ' prod-coincidence=DIFF-RAY q(j,l)=',
	3        KN_QA_J(IQ_R,IQ_C),KN_QA_L(IQ_R,IQ_C),
	4        ' prod ray,j,l=',IQ_W,FG_RAY_WI(IQ_W),
	5        FG_RAY_WL(IQ_W),' resid=',RES_LS(IQ_W),
	6        ' passes=',NPS_LS(IQ_R)
	      END IF
!
! Cycle/GS-argmax comparison: the store-drift argmax
! (FG_GS_ARGK model-depth K, FG_GS_ARGR ray, FG_GS_ARGL
! zero-based FREQ_IDX_ITER) is compared against the Q argmax cell
! (ray IQ_R, ray-local depth KN_QA_J, field freq KN_QA_L). The
! depth spaces differ: J_PNT(model_depth,ray) returns the ray
! point whose radius equals R(model_depth) to 1e-12, so the GS
! cell maps to ray-local index J_PNT(FG_GS_ARGK,IQ_R); equality
! with KN_QA_J is exact cell coincidence. A Q argmax sitting on
! an inserted (non-model-depth) ray point can never match, which
! is correct - it is a different physical location. The freq
! spaces also differ by one: FG_GS_ARGL is the 0-based sweep
! index while KN_QA_L is the 1-based field index. FG_GS_CLS is
! the argmax-trajectory class of the store residual.
!
	      IF(ALLOCATED(J_PNT) .AND. FG_GS_ARGK .GE. 1 .AND.
	1     FG_GS_ARGK .LE. SIZE(J_PNT,1) .AND.
	2     IQ_R .LE. SIZE(J_PNT,2))THEN
	        IQ_K=J_PNT(FG_GS_ARGK,IQ_R)
	      ELSE
	        IQ_K=-1
	      END IF
	      CALL ILF_KVB(LUER,' Q-ARGMAX:',7,
	1      (/'gs-cell-match','gs-cls       ','gs-argmax k  ',
	2      'gs-argmax r  ','gs-argmax f  ','qmap k       ',
	3      'qmap f       '/),
	4      (/ILF_VL(IQ_K .GT. 0 .AND. FG_GS_ARGR .EQ. IQ_R .AND.
	5      IQ_K .EQ. KN_QA_J(IQ_R,IQ_C) .AND.
	6      FG_GS_ARGL .EQ. KN_QA_L(IQ_R,IQ_C)-1),
	7      ILF_VS(FG_GS_CLS(1:3)),ILF_VI(FG_GS_ARGK),
	8      ILF_VI(FG_GS_ARGR),ILF_VI(FG_GS_ARGL),ILF_VI(IQ_K),
	9      ILF_VI(KN_QA_L(IQ_R,IQ_C)-1)/))
	      CALL ILF_KVB(LUER,' Q-ARGMAX-V:',6,
	1      (/'j        ','l        ','vold     ','vnew     ',
	2      'vmaxraw  ','vmaxf    '/),
	3      (/ILF_VI(KN_QA_J(IQ_R,IQ_C)),ILF_VI(KN_QA_L(IQ_R,IQ_C)),
	4      ILF_VR(KN_QA_VOLD(IQ_R,IQ_C),5),
	5      ILF_VR(KN_QA_VN(IQ_R,IQ_C),5),ILF_VR(KN_QA_VM(IQ_R,IQ_C),5),
	6      ILF_VR(MAX(KN_QA_VM(IQ_R,IQ_C),1.0E-25_LDP),5)/))
	      CALL ILF_KVB(LUER,' Q-ARGMAX-D:',2,
	1      (/'denom    ','floor-dom'/),
	2      (/ILF_VR(MAX(KN_QA_VOLD(IQ_R,IQ_C),1.0E-4_LDP*
	3      MAX(KN_QA_VM(IQ_R,IQ_C),1.0E-25_LDP)),5),
	4      ILF_VL(KN_QA_VOLD(IQ_R,IQ_C) .LT. 1.0E-4_LDP*
	5      MAX(KN_QA_VM(IQ_R,IQ_C),1.0E-25_LDP))/))
	      WRITE(LUER,'(A,ES12.5)')'    exact-defect=',IQ_T
!
! Production-side context for the same ray (Task-2 audit): the
! ray's own last-pass residual, exit class and pass count, the
! boundary flag of the argmax cell, and the absolute update
! normalized by the column peak so floor-dominated cells can be
! judged by physical magnitude rather than the denominator alone.
!
	      CALL ILF_KVB(LUER,' KN-PROD:',5,
	1      (/'resid','ixit','npas','bnd','dv/vmaxf'/),
	2      (/ILF_VR(RES_LS(IQ_R),3),ILF_VI(NXT_LS(IQ_R)),
	3      ILF_VI(NPS_LS(IQ_R)),
	4      ILF_VL((IQ_C .EQ. 2 .AND. KN_QA_J(IQ_R,IQ_C) .EQ.
	5      NI_RAY(IQ_R)) .OR.
	6      (IQ_C .EQ. 1 .AND. KN_QA_J(IQ_R,IQ_C) .EQ. 1)),
	7      ILF_VR(ABS(KN_QA_VN(IQ_R,IQ_C)
	8      -KN_QA_VOLD(IQ_R,IQ_C))/
	9      MAX(KN_QA_VM(IQ_R,IQ_C),1.0E-25_LDP),3)/))
!
! Per-channel production context for the same ray (Task-2
! audit): KN_PA_* hold each direction's own terminal residual,
! exit class, pass count and adapted OMEGA_RAY, sampled before
! the Q verify passes ran. Channel 1 is inward (M), 2 outward
! (P); -1 marks a direction that never completed.
!
	      IF(ALLOCATED(KN_PA_RES))THEN
	        WRITE(LUER,'(A,ES11.3,1X,I3,1X,I5,1X,ES10.3)')
	1        '    prod M res/ixit/npas/omega=',KN_PA_RES(IQ_R,1),
	2        KN_PA_IX(IQ_R,1),KN_PA_NP(IQ_R,1),KN_PA_OMG(IQ_R,1)
	        WRITE(LUER,'(A,ES11.3,1X,I3,1X,I5,1X,ES10.3)')
	1        '    prod P res/ixit/npas/omega=',KN_PA_RES(IQ_R,2),
	2        KN_PA_IX(IQ_R,2),KN_PA_NP(IQ_R,2),KN_PA_OMG(IQ_R,2)
	      END IF
	      WRITE(LUER,'(A,2(1X,ES11.3))')
	1      '    q ray chmax M/P=',KN_QA_Q(IQ_R,1),KN_QA_Q(IQ_R,2)
!
! Sibling-reference scale at the Q argmax frequency (audit
! Layer C): the jump veto reads JMP_SIB_M for the inward field
! and JMP_SIB_P for the outward field at the 1-based field index
! KN_QA_L, and only consults it on floor-dominated columns.
!
	      IF(ALLOCATED(JMP_SIB_M) .AND. ALLOCATED(JMP_SIB_P) .AND.
	1     KN_QA_L(IQ_R,IQ_C) .GE. 1 .AND.
	2     KN_QA_L(IQ_R,IQ_C) .LE. KN_NCF)THEN
	        IF(IQ_C .EQ. 1)THEN
	          WRITE(LUER,'(A,ES13.5)')
	1        '    sibref@qargmax=',JMP_SIB_M(KN_QA_L(IQ_R,IQ_C))
	        ELSE
	          WRITE(LUER,'(A,ES13.5)')
	1        '    sibref@qargmax=',JMP_SIB_P(KN_QA_L(IQ_R,IQ_C))
	        END IF
	      END IF
!
! Phase-4 write-eligibility audit: invert J_PNT for the Q
! argmax ray point. J_PNT(K,LS) maps model depth K to its
! nearest ray point on ray LS, so the argmax ray point j is
! store-writable only when some model depth K satisfies
! J_PNT(K,IQ_R)=j AND COMP_DEPTH_IDX(K)>0; the writer then
! commits STORE(KC,IQ_R,L-1) for 1-based field index L. Every
! matching K is listed. A writable cell also gets the retained
! store value read back now (post-commit) and the pre-refresh
! snapshot when the argmax cell is unchanged across refreshes.
!
	      IF(ALLOCATED(J_PNT) .AND. ALLOCATED(COMP_DEPTH_IDX) .AND.
	1     ALLOCATED(I_M_DEPTH_NEXT) .AND.
	2     ALLOCATED(I_P_DEPTH_NEXT))THEN
	        IQ_NM=0; IQ_WRT=.FALSE.; IQ_K=-1; IQ_KC2=-1
	        IQ_SLOT=KN_QA_L(IQ_R,IQ_C)-1
	        DO IQ_KM=1,SIZE(J_PNT,1)
	          IF(J_PNT(IQ_KM,IQ_R) .EQ. KN_QA_J(IQ_R,IQ_C) .AND.
	1       IQ_KM .LE. SIZE(COMP_DEPTH_IDX))THEN
	            IQ_NM=IQ_NM+1
	            WRITE(LUER,'(A,I6,1X,I6,1X,I6,1X,L1)')
	1          '    qmap2 K/jpn/cdi/ok=',IQ_KM,
	2          J_PNT(IQ_KM,IQ_R),COMP_DEPTH_IDX(IQ_KM),
	3          COMP_DEPTH_IDX(IQ_KM) .GT. 0
	            IF(.NOT. IQ_WRT .AND.
	1         COMP_DEPTH_IDX(IQ_KM) .GT. 0)THEN
	              IQ_WRT=.TRUE.; IQ_K=IQ_KM
	              IQ_KC2=COMP_DEPTH_IDX(IQ_KM)
	            END IF
	          END IF
	        END DO
	        IF(IQ_NM .EQ. 0)THEN
	          WRITE(LUER,'(A)')'    qmap2 class=A '
	1        //'no model depth maps to the q argmax ray point'
	        ELSE IF(.NOT. IQ_WRT)THEN
	          WRITE(LUER,'(A,I6)')'    qmap2 class=B nmatch=',
	1        IQ_NM
	        ELSE
	          WRITE(LUER,'(A,I6,1X,I6,1X,I6,1X,L1)')
	1        '    qmap2 class=C nmatch/firstK/cdi/ok=',IQ_NM,
	2        IQ_K,IQ_KC2,.TRUE.
	          IF(ALLOCATED(RAY_PNT) .AND. ALLOCATED(R_RAY) .AND.
	1       ALLOCATED(KN_R) .AND.
	2       KN_QA_J(IQ_R,IQ_C) .GE. 1 .AND.
	3       KN_QA_J(IQ_R,IQ_C) .LE. SIZE(RAY_PNT,1) .AND.
	4       IQ_R .LE. SIZE(RAY_PNT,2) .AND.
	5       KN_QA_J(IQ_R,IQ_C) .LE. SIZE(R_RAY,1) .AND.
	6       IQ_R .LE. SIZE(R_RAY,2) .AND.
	7       IQ_K .LE. SIZE(KN_R))THEN
	            WRITE(LUER,'(A,ES13.5,1X,ES13.5,1X,ES13.5)')
	1          '    qmap2 rray/r/k=',
	2          REAL(RAY_PNT(KN_QA_J(IQ_R,IQ_C),IQ_R),LDP),
	3          R_RAY(KN_QA_J(IQ_R,IQ_C),IQ_R),KN_R(IQ_K)
	          END IF
	          IQ_VA=-1.0_LDP
	          IF(IQ_SLOT .GE. 1 .AND.
	1       IQ_SLOT .LE. SIZE(I_M_DEPTH_NEXT,3))THEN
	            IF(IQ_C .EQ. 1)THEN
	              IQ_VA=I_M_DEPTH_NEXT(IQ_KC2,IQ_R,IQ_SLOT)
	            ELSE
	              IQ_VA=I_P_DEPTH_NEXT(IQ_KC2,IQ_R,IQ_SLOT)
	            END IF
	          END IF
	          IF(KN_QARG_OK .AND. KN_QARG_LS .EQ. IQ_R .AND.
	1       KN_QARG_CH .EQ. IQ_C .AND.
	2       KN_QARG_J .EQ. KN_QA_J(IQ_R,IQ_C) .AND.
	3       KN_QARG_L .EQ. KN_QA_L(IQ_R,IQ_C) .AND.
	4       KN_QARG_KC .EQ. IQ_KC2)THEN
	            IQ_VB=KN_QARG_VB
	          ELSE
	            IQ_VB=-1.0_LDP
	          END IF
	          IF(ALLOCATED(FG_RAY_VC))THEN
	            IQ_NM=FG_RAY_VC(IQ_R)
	          ELSE
	            IQ_NM=-1
	          END IF
	          WRITE(LUER,'(A,I6,1X,I6,1X,2(ES13.5))')
	1        '    qstore slot/kc/retained/before=',
	2        IQ_SLOT,IQ_KC2,IQ_VA,IQ_VB
	          IQ_SAME=KN_QARG_OK .AND. IQ_VB .GE. 0.0_LDP .AND.
	1         KN_QARG_LS .EQ. IQ_R .AND. KN_QARG_CH .EQ. IQ_C .AND.
	2         KN_QARG_J .EQ. KN_QA_J(IQ_R,IQ_C) .AND.
	3         KN_QARG_L .EQ. KN_QA_L(IQ_R,IQ_C) .AND.
	4         KN_QARG_KC .EQ. IQ_KC2
	          WRITE(LUER,'(A,ES13.5,1X,I3,1X,L1)')
	1        '    qstore delta/vc/same=',
	2        MERGE(IQ_VA-IQ_VB,-1.0_LDP,IQ_SAME),IQ_NM,IQ_SAME
	        END IF
	        KN_QARG_LS=IQ_R; KN_QARG_CH=IQ_C
	        KN_QARG_J=KN_QA_J(IQ_R,IQ_C)
	        KN_QARG_L=KN_QA_L(IQ_R,IQ_C)
	        KN_QARG_K=IQ_K; KN_QARG_KC=IQ_KC2
	        KN_QARG_VB=IQ_VA
	        KN_QARG_OK=.TRUE.
	      END IF
	    END IF
	    ALLOCATE(QS_TMP(COUNT(KN_Q_LS .GE. 0.0_LDP)),STAT=IOS2)
	    IF(IOS2 .EQ. 0 .AND. SIZE(QS_TMP) .GT. 0)THEN
!
! Per-ray maximum distribution: KN_Q_LS holds one value per ray
! (max over channels and cells of that ray's one-pass defect).
! This is NOT a cell-level distribution; the -1 sentinel for
! unreported rays is excluded before sorting so the quantiles
! describe only evaluated rays. The cell-level distribution is
! reported separately from KN_QC_HIST below.
!
	      IQ_N=0
	      DO I=1,SIZE(KN_Q_LS)
	        IF(KN_Q_LS(I) .GE. 0.0_LDP)THEN
	          IQ_N=IQ_N+1; QS_TMP(IQ_N)=KN_Q_LS(I)
	        END IF
	      END DO
	      DO I=2,IQ_N
	        IQ_A=QS_TMP(I); J=I-1
	        DO WHILE(J .GE. 1 .AND. QS_TMP(J) .GT. IQ_A)
	          QS_TMP(J+1)=QS_TMP(J); J=J-1
	        END DO
	        QS_TMP(J+1)=IQ_A
	      END DO
	      CALL ILF_KVB(LUER,' Q-DIST:',8,
	1      (/'pmax   ','p50    ','p95    ','p99    ',
	2      'n>1e-2 ','n>1e-1 ','n>1    ','nrays  '/),
	3      (/ILF_VR(QS_TMP(IQ_N),3),
	4      ILF_VR(QS_TMP(MAX(1,(IQ_N+1)/2)),3),
	5      ILF_VR(QS_TMP(MAX(1,(95*IQ_N+99)/100)),3),
	6      ILF_VR(QS_TMP(MAX(1,(99*IQ_N+99)/100)),3),
	7      ILF_VI(COUNT(QS_TMP(1:IQ_N) .GT. 1.0E-2_LDP)),
	8      ILF_VI(COUNT(QS_TMP(1:IQ_N) .GT. 1.0E-1_LDP)),
	9      ILF_VI(COUNT(QS_TMP(1:IQ_N) .GT. 1.0_LDP)),ILF_VI(IQ_N)/))
	      DEALLOCATE(QS_TMP)
	    END IF
!
! Cell-level distribution (diagnostic): every DCELL computed in
! MARCH during the verify passes, accumulated per channel into
! KN_QC_HIST (0.1 dex bins, bin centres reported; threshold
! counts and max are exact). p50/p95/p99 are bin-edge estimates
! with ~+/-0.05 dex resolution; ch=1 is the inward (M) pass,
! ch=2 the outward (P) pass.
!
	    IF(KN_QC_READY)THEN
	      DO J=1,2
	        IF(KN_QC_N(J) .GT. 0_8)THEN
!
! Single cumulative scan per channel: first bin whose cumulative
! count reaches each quantile target (50/95/99 percent of the
! evaluated samples). Bin centres are reported via KN_Q_BINREP;
! the resolution is one 0.1-dex bin (~+/-12% relative).
!
	          IQ_C1=0_8; IQ_B1=0; IQ_B2=0; IQ_B3=0
	          DO I=1,403
	            IQ_C1=IQ_C1+KN_QC_HIST(J,I)
	            IF(IQ_B1 .EQ. 0 .AND. IQ_C1*2 .GE. KN_QC_N(J))
	1           IQ_B1=I
	            IF(IQ_B2 .EQ. 0 .AND. IQ_C1*20 .GE. KN_QC_N(J)*19)
	1           IQ_B2=I
	            IF(IQ_B3 .EQ. 0 .AND. IQ_C1*100 .GE. KN_QC_N(J)*99)
	1           IQ_B3=I
	            IF(IQ_B1 .GT. 0 .AND. IQ_B2 .GT. 0 .AND.
	1           IQ_B3 .GT. 0)EXIT
	          END DO
	          WRITE(LUER,'(A,I1,A,I8,A,ES12.5,A,3(ES11.3),A,3(I8))')
	1        '    q cells ch=',J,' samples=',KN_QC_N(J),
	2        ' max=',KN_QC_MAX(J),
	3        ' p50,p95,p99=',
	4        KN_Q_BINREP(IQ_B1),KN_Q_BINREP(IQ_B2),
	5        KN_Q_BINREP(IQ_B3),
	6        ' n>1e-2,1e-1,1=',
	7        KN_QC_NT(J,1),KN_QC_NT(J,2),KN_QC_NT(J,3)
	        END IF
	      END DO
!
! Significant-cell split (diagnostic): nsig counts cells passing
! the production significance test; sigmax/rms cover only those,
! absmax is the all-cell |VNEW-VOLD| maximum, flrmax the DCELL
! maximum over floor-dominated cells. The unconditioned q max
! above is unchanged for comparison.
!
	      DO J=1,2
	        WRITE(LUER,'(A,I1,A,I8,A,4ES12.5)')
	1      '    q sig ch=',J,' nsig=',KN_QS_N(J),
	2      ' sigmax,rms,absmax,flrmax=',
	3      KN_QS_MAX(J),
	4      SQRT(KN_QS_SUM2(J)/MAX(KN_QS_N(J),1_8)),
	5      KN_QS_ABS(J),KN_QS_FLR(J)
	      END DO
	    ELSE
!
! Allocation failed at setup: say so explicitly rather than
! letting the zero-initialised globals read as a measured
! empty histogram. The per-ray Q residual above is unaffected.
!
	      WRITE(LUER,'(A)')'    q cells unavailable: histogram'//
	1     ' allocation failed'
	    END IF
	  END IF
	  END IF
!
! Frozen-coefficient fingerprint (diagnostic): the raw snapshot
! sums captured at the freeze arm and the rebuilt-coefficient drift
! accumulated since the first armed refresh. Drift must stay 0.0;
! any nonzero value means live coefficients leaked into the
! refresh operator despite KN_FREEZE_COEF.
!
	IF(KN_COEF_FROZEN)THEN
	  CALL ILF_KVB(LUER,' COEF-FP:',4,
	1    (/'fp raw 1       ','fp raw 2       ','rebuilt drift  ',
	2    'armed refreshes'/),
	3    (/ILF_VR(KN_COEF_FP(1),8),ILF_VR(KN_COEF_FP(2),8),
	4    ILF_VR(KN_COEF_FP_DRIFT,3),ILF_VI(KN_COEF_FP_N)/))
	  WRITE(LUER,'(A,2(I20),A,I8)')
	1    '    coef hash chi,eta=',KN_COEF_HSH(1),KN_COEF_HSH(2),
	2    ' mismatched refreshes=',KN_COEF_HSH_BAD
	END IF
!
! Temporary DO_NONMONO_KNOP diagnostic table. The formal refresh can
! appear converged in aggregate while one ray remains tied to a long
! compressing-frequency stencil. Report that ray and how often the
! frequency matcher selected more than the adjacent upwind bin.
!
	LS=MAXLOC(RES_LS,DIM=1)
	WRITE(LUER,'(A,I6,A,I6)')
	1  ' FG-KNOP worst ray=',LS,' ni=',NI_RAY(LS)
	WRITE(LUER,'(A,ES11.3,A,I4)')
	1  '    residual=',RES_LS(LS),' passes=',NPS_LS(LS)
	IF(FG_ORD_P2DAMP)WRITE(LUER,'(A,I14)')
	1  '    p2damped=',NP2_LS(LS)
	WRITE(LUER,'(A,I14,A,I14)')
	1  '    matched/compress=',SUM(NMT_LS),'/',SUM(NCM_LS)
	WRITE(LUER,'(A,I6)')'    max offset=',MAXVAL(NMX_LS)
!
! Slot-layout limitation (edited 19-Oct-2026): the lagged
! store holds frequency l in slot l-1, so the refreshed frequency-1
! field computed in KNOP_RAY_SOLVE_V1 has no slot and is never
! written back (WRITE_STORE loops LS2=2..NCF). Both band edges
! therefore carry zero lagged memory across generations -- exactly
! where the compressing coupling is strongest. Informational only;
! the slot convention itself is unchanged.
!
	IF(.NOT. F1_NOSLOT_NOTE)THEN
	  F1_NOSLOT_NOTE=.TRUE.
	  WRITE(LUER,'(A)')'    note: freq-1 field computed but not'//
	1   ' stored (no lagged-memory slot at either band edge)'
	END IF
!
! Commit census + worst-ray verdict (17-Oct-2026): the exit census
! alone cannot show whether an above-tolerance ray's field reached
! the store. Verdict codes: 0 committed, 1 jump reject, 2
! non-converged reject, 3 capped commit (FG_COMMIT_NC), 4 diverged,
! -1 unsolved. The worst ray's own exit class, verdict and
! retained delta identify which acceptance channel carries the
! largest residual.
!
	IF(ALLOCATED(FG_RAY_VC))THEN
!
! Audit Issue 3: pending delta of unretained verdicts. A jump or
! non-converged rejection holds its proposed field delta in
! FG_RAY_DCH but writes nothing to the store; that delta is what
! the retained field still owes, so it must reach the maturity
! export (RF_DCHG) or GS_MAX_ALL can read mature on an old store.
! MODE 1 ([KN_NOCP_PROBE]): the probe's veto/reject verdicts are
! would-be decisions on a suppressed commit -- they keep their
! FG_RAY_VC/FG_RAY_DCH telemetry but cannot hold a production debt.
!
	  FG_RF_PEND=MAX(0.0_LDP,
	1    MAXVAL(FG_RAY_DCH,
	2    MASK=((FG_RAY_VC .EQ. 1) .OR. (FG_RAY_VC .EQ. 2)) .AND.
	3    KN_PROD_MASK))
	  WRITE(LUER,'(6(A,I5),A,I5,A,I5,A)')
	1    '    commit verdicts: committed=',COUNT(FG_RAY_VC.EQ.0),
	2    '  jump-rej=',COUNT(FG_RAY_VC.EQ.1),
	3    '  nc-rej=',COUNT(FG_RAY_VC.EQ.2),
	4    '  capped=',COUNT(FG_RAY_VC.EQ.3),
	5    '  div=',COUNT(FG_RAY_VC.EQ.4),
	6    '  unsolved=',COUNT(FG_RAY_VC.EQ.-1),
	7    '  worst=(ixit',NXT_LS(LS),',v',FG_RAY_VC(LS),')'
	  CALL ILF_KVB(LUER,' RAY-DELTA:',3,
	1    (/'commit        ','max           ','committed-max'/),
	2    (/ILF_VR(FG_RAY_DCH(LS),3),ILF_VR(MAXVAL(FG_RAY_DCH),3),
	3    ILF_VR(MAX(0.0_LDP,MAXVAL(FG_RAY_DCH,
	4    MASK=FG_RAY_VC.EQ.0)),3)/))
	  WRITE(LUER,'(A,ES11.3)')
	1    '    pending-ray delta: max=',FG_RF_PEND
	END IF
	IF(ALLOCATED(FG_RAY_WI))THEN
	  CALL ILF_KVB(LUER,' WORST-CELL:',4,
	1    (/'i               ','l               ',
	2    'same-cell passes','max same        '/),
	3    (/ILF_VI(FG_RAY_WI(LS)),ILF_VI(FG_RAY_WL(LS)),
	4    ILF_VI(FG_RAY_WS(LS)),ILF_VI(MAXVAL(FG_RAY_WS))/))
	END IF
!
! Per-pass convergence history (max over rays). I_M and I_P sweeps
! share the array; pass counts can differ between the two fields, so
! the trailing zeros are trimmed on print. The pass list and the
! individual hot-frequency runs are debug-only; the one-line count
! stays in OUTGEN.
!
	IF(ALLOCATED(KN_RES_PASS))THEN
	  J=SIZE(KN_RES_PASS)
	  DO WHILE(J .GT. 0)
	    IF(KN_RES_PASS(J) .GT. 0.0_LDP)EXIT
	    J=J-1
	  END DO
	  IF(J .GT. 0 .AND. PRINT_KNOP_DEBUG)THEN
	    WRITE(LUER,'(/,A)')' ------------------------------- RAY CONVERGENCE -------------------------------'
	    WRITE(LUER,'(A)')
	1   '    ray convergence (per-pass max residual):'
	    DO I=1,J,8
	      WRITE(LUER,'(8(1X,ES10.3))')
	1        KN_RES_PASS(I:MIN(J,I+7))
	    END DO
	  END IF
	  DEALLOCATE(KN_RES_PASS)
	END IF
!
! Hot-frequency runs: contiguous stretches of KN_HOT_CNT>0 are the
! block-GS candidates (cmfgen_obsidian/audits/BLOCK_GS_DESIGN.md). A contiguous run
! means the marginal |Q|/(chi+|Q|) links form a solvable block;
! scattered hits mean the residual floor is distributed and the
! block structure buys little.
!
	IF(ALLOCATED(KN_HOT_CNT))THEN
	  L=COUNT(KN_HOT_CNT(1:KN_NCF) .GT. 0)
	  J=0
	  I=1
	  DO WHILE(I .LE. KN_NCF)
	    IF(KN_HOT_CNT(I) .GT. 0)THEN
	      J=J+1
	      LS=I
	      DO WHILE(I .LT. KN_NCF)
	        IF(KN_HOT_CNT(I+1) .LE. 0)EXIT
	        I=I+1
	      END DO
	      IF(J .LE. 12 .AND. PRINT_KNOP_DEBUG)THEN
	        IF(J .EQ. 1)WRITE(LUER,'(/,A)')
	1        ' ------------------------------- HOT FREQUENCIES -------------------------------'
	        WRITE(LUER,'(A,I3,A,I8,A,I8,A,ES10.3,A,ES10.3,A,I5)')
	1        '    hot run',J,': L=',LS,'-',I,
	2        '  nu=',KN_FREQ(LS),'-',KN_FREQ(I),
	3        '  max rays=',MAXVAL(KN_HOT_CNT(LS:I))
	      END IF
	    END IF
	    I=I+1
	  END DO
	  WRITE(LUER,'(A,I8,A,I5,A)')'    hot frequencies:',L,
	1    ' in',J,' contiguous runs (block-GS candidates)'
	  DEALLOCATE(KN_HOT_CNT)
	END IF
	DEALLOCATE(RES_LS,NST_LS,NPS_LS,NCP_LS,NNG_LS,NBD_LS,NTT_LS,
	1   NDV_LS,NMX_LS,NMT_LS,NCM_LS,NXT_LS,NP2_LS,
	2   NBB_LS,NTB_LS,RHO_M_LS,RHO_P_LS,NCL_LS,NNL_LS,KN_PROD_MASK)
	IF(ALLOCATED(KN_NOP_RES))DEALLOCATE(KN_NOP_RES)
	IF(ALLOCATED(KN_NOP_AD))DEALLOCATE(KN_NOP_AD)
	IF(ALLOCATED(KN_NOP_OMG))DEALLOCATE(KN_NOP_OMG)
	IF(ALLOCATED(KN_NOP_RAT))DEALLOCATE(KN_NOP_RAT)
	IF(ALLOCATED(KN_NOP_AI))DEALLOCATE(KN_NOP_AI)
	IF(ALLOCATED(KN_NOP_AL))DEALLOCATE(KN_NOP_AL)
	IF(ALLOCATED(KN_NOP_CT))DEALLOCATE(KN_NOP_CT)
	IF(ALLOCATED(KN_NOP_HOT))DEALLOCATE(KN_NOP_HOT)
	IF(ALLOCATED(KN_NOP_DK))DEALLOCATE(KN_NOP_DK)
	IF(ALLOCATED(KN_NOP_J3))DEALLOCATE(KN_NOP_J3)
	IF(ALLOCATED(KN_NOP_CK))DEALLOCATE(KN_NOP_CK)
	IF(ALLOCATED(KN_NOP_SGN))DEALLOCATE(KN_NOP_SGN)
	IF(ALLOCATED(KN_NOP_W0))DEALLOCATE(KN_NOP_W0)
	IF(ALLOCATED(KN_NOP_FP))DEALLOCATE(KN_NOP_FP)
	IF(ALLOCATED(KN_NOP_SH))DEALLOCATE(KN_NOP_SH)
	IF(ALLOCATED(KN_SH_SNAP))DEALLOCATE(KN_SH_SNAP)
	IF(ALLOCATED(KN_Q_LS))DEALLOCATE(KN_Q_LS)
	IF(ALLOCATED(KN_QA_Q))DEALLOCATE(KN_QA_Q,KN_QA_VOLD,KN_QA_VN,
	1  KN_QA_VM,KN_QA_J,KN_QA_L)
	IF(ALLOCATED(KN_PA_RES))DEALLOCATE(KN_PA_RES,KN_PA_OMG,
	1  KN_PA_IX,KN_PA_NP)
	IF(ALLOCATED(KN_QS_STAT))DEALLOCATE(KN_QS_STAT)
	IF(ALLOCATED(KN_QC_HIST))DEALLOCATE(KN_QC_HIST)
	IF(ALLOCATED(KN_QC_HIST_RAY))DEALLOCATE(KN_QC_HIST_RAY)
	IF(ALLOCATED(KN_QC_N_RAY))DEALLOCATE(KN_QC_N_RAY)
	IF(ALLOCATED(KN_QC_NT_RAY))DEALLOCATE(KN_QC_NT_RAY)
	IF(ALLOCATED(KN_QC_MAX_RAY))DEALLOCATE(KN_QC_MAX_RAY)
	IF(ALLOCATED(KN_QS_N_RAY))DEALLOCATE(KN_QS_N_RAY)
	IF(ALLOCATED(KN_QS_MAX_RAY))DEALLOCATE(KN_QS_MAX_RAY)
	IF(ALLOCATED(KN_QS_SUM2_RAY))DEALLOCATE(KN_QS_SUM2_RAY)
	IF(ALLOCATED(KN_QS_ABS_RAY))DEALLOCATE(KN_QS_ABS_RAY)
	IF(ALLOCATED(KN_QS_FLR_RAY))DEALLOCATE(KN_QS_FLR_RAY)
	KN_QC_READY=.FALSE.
	IF(ALLOCATED(KN_JT))DEALLOCATE(KN_JT)
	KN_JT_READY=.FALSE.
	IF(ALLOCATED(KN_CEN_NCELL))DEALLOCATE(KN_CEN_NCELL)
	IF(ALLOCATED(KN_CEN_NSKV))DEALLOCATE(KN_CEN_NSKV)
	IF(ALLOCATED(KN_CEN_NFLR))DEALLOCATE(KN_CEN_NFLR)
	IF(ALLOCATED(KN_CEN_NEXC))DEALLOCATE(KN_CEN_NEXC)
	IF(ALLOCATED(KN_CEN_HIST))DEALLOCATE(KN_CEN_HIST)
	IF(ALLOCATED(KN_CEN_JMAX))DEALLOCATE(KN_CEN_JMAX)
	IF(ALLOCATED(KN_CEN_TOP))DEALLOCATE(KN_CEN_TOP)
	KN_CEN_READY=.FALSE.
	IF(ALLOCATED(KN_GEO_REPS))DEALLOCATE(KN_GEO_REPS)
	RETURN
!
! ----------------------------------------------------------------
! KN_Q_BINREP (diagnostic): representative value of a KN_QC_HIST
! bin index for the cell-level quantile report. Bins 3..402 are
! 0.1-dex log bins; the centre of bin IB is
! 10**(-29.95+(IB-3)*0.1). Edge bins report their boundary value:
! bin 1 -> 0 (DCELL<=0 or NaN excluded upstream), bin 2 -> 1e-30
! (underflow side), bin 403 -> 1e10 (saturated side).
! ----------------------------------------------------------------
	CONTAINS
	REAL(KIND=LDP) FUNCTION KN_Q_BINREP(IB)
	INTEGER IB
	IF(IB .LE. 1)THEN
	  KN_Q_BINREP=0.0_LDP
	ELSE IF(IB .EQ. 2)THEN
	  KN_Q_BINREP=1.0E-30_LDP
	ELSE IF(IB .GE. 403)THEN
	  KN_Q_BINREP=1.0E10_LDP
	ELSE
	  KN_Q_BINREP=10.0_LDP**(-29.95_LDP+(IB-3)*0.1_LDP)
	END IF
	RETURN
	END
	END
!
! ==============================================================================
!
! KNOP_RAY_SOLVE_V1: fixed-point solve of the coupled wavelength
! transfer problem for a single ray, using the sweep-captured
! opacities and the same short-characteristics discretisation as the
! in-sweep INTEGRAL path. The field arrays are local to this routine
! (per-thread under the OMP loop in FG_KNOP_REFRESH_V1).
!
! ==============================================================================
!
	SUBROUTINE KNOP_RAY_SOLVE_V1(LS,RESID,NSTORE,NPASS,NCAP,NNEG,
	1   NBAD,NTOT,NDIV,NMATCH,NCOMP,NMAX,NXIT,NP2,NBBLK,NTBLK,
	2   RHO_M,RHO_P,NCAP_LST,NNG_LST)
	USE SET_KIND_MODULE
	USE FG_J_CMF_NONMONO_MOD_V1
	IMPLICIT NONE
!
	INTEGER LS,NSTORE,NPASS,NCAP,NNEG,NDIV,NMAX,NXIT
	INTEGER*8 NBAD,NTOT,NMATCH,NCOMP,NP2,NBBLK,NTBLK
	INTEGER*8 NCAP_LST,NNG_LST
	REAL(KIND=LDP) RESID,RHO_M,RHO_P
!
! NBBLK/NTBLK (W3, 17-Oct-2026): best-pass bad-cell census summed
! over the two field solves. For stall/cap exits the last-pass
! NBAD still counts every above-tolerance cell, so the gate reads
! MIN(GS_NBAD, GS_NBAD_BLK) -- the best pass is the closest the
! fixed-point map actually reached.
!
! W_LO/W_HI/NHOT (W7, 17-Oct-2026): hot-pass extension state. When
! a stall or cap exit fires with residual left only inside a
! contiguous hot-frequency run, the sweep continues restricted to
! that window (+/-2) for up to KN_RAY_HOTPASSES extra passes;
! KN_HOT_SPENT bounds the refresh-wide spend.
!
	INTEGER W_LO,W_HI,NHOT
!
! SGN_ACC/SGN_PRV/NOSC_FL (W6, 17-Oct-2026): the KN_SGN_SUM sign-flip
! detector ported to the alternating SWEEP_FLD path -- MARCH adds the
! signed per-cell update into the host-scope SGN_ACC.
!
	REAL(KIND=LDP) SGN_ACC,SGN_PRV
	INTEGER NOSC_FL
!
	INTEGER, PARAMETER :: NC_PNT_SRCE_L=2
!
	INTEGER LUER,ERROR_LU
	EXTERNAL ERROR_LU
	INTEGER KN_DUMP_N
	INTEGER NI,NCF
	INTEGER I,J,K,KC,L,JPT,IOS
	INTEGER, ALLOCATABLE :: IKC1(:),IKC2(:),JPR1(:),JPR2(:),IGRD(:)
	INTEGER NGRD
!
! Per-pass clamp census (audit C1): the maturity gate's cap share
! divides FG_RF_CAPPED by the LAST-pass significant-cell census
! (NTT_LS), so the numerator must carry the same census: clamp and
! negative-floor events of the final pass of each direction's solve
! plus the commit-phase caps in WRITE_STORE/WRITE_STORE_CAP.
! NCP_P/NNG_P reset at each pass top (MARCH and the ordered loop
! bump them beside the cumulative NCAP/NNEG); the sweep tails
! capture them per direction; the commit writers bump NCP_C.
! NCAP_LST/NNG_LST then bound the gate's share by the cells that
! are actually capped on the committed field, not by transient
! events of passes that were superseded.
!
	INTEGER*8 NCP_P,NNG_P,NCL_M,NNL_M,NCL_P,NNL_P,NCP_C
	REAL(KIND=LDP), ALLOCATABLE :: WINX(:),IM_NI(:),T1V(:)
	REAL(KIND=LDP), ALLOCATABLE :: FLD(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: FLD_P(:,:)
!
! KN_Q_RESID scratch (diagnostic): FLD_Q is the copy the one-pass
! verify map runs on; the SV slots hold the host-shared sweep
! outputs that a verify pass would otherwise overwrite before the
! ray's result args are finalised.
!
	REAL(KIND=LDP), ALLOCATABLE :: FLD_Q(:,:)
	REAL(KIND=LDP) RES_Q,Q_M,Q_P,RHOS_SV(2)
	INTEGER NP_Q,IXQ_Q,NPCS_SV,NNGS_SV
	INTEGER*8 NB_Q,NT_Q
	INTEGER*8 NB_BQ,NT_BQ,NPT2_SV,NCLS_SV(4)
	INTEGER WRC_SV(8)
	LOGICAL LDVS_SV,LCES_SV
!
! WP-3 [KN_GATE_COMMIT_RES]: L_WRITTEN marks the branches that
! actually wrote the store (capped or full commit); QM_CM/QP_CM
! carry the committed-state verify residual, NB_CM/NT_CM its
! bad-cell census.
!
	LOGICAL L_WRITTEN
	REAL(KIND=LDP) QM_CM,QP_CM
	INTEGER*8 NB_CM,NT_CM
!
! WP-4 [KN_STORE_LS]: candidate store columns and the ladder
! state for the residual-descent search. ST_M/ST_P are thread
! locals -- the solve runs inside the ray loop so no shared
! storage is touched. R_LS0 is the retained store's committed
! residual, R_LS1 the accepted rung's.
!
	LOGICAL L_LS_ACC
	REAL(KIND=LDP) R_LS0,R_LS1,A_LS
	REAL(KIND=LDP), ALLOCATABLE :: ST_M(:,:),ST_P(:,:)
	INTEGER IL_LS,IB_LS,IOS_LS
	REAL(KIND=LDP) LS_LAD(5)
! INVS_SV: INVR is saved across the verify scratch sweep alongside
! DIVERGED (Phase 2.16) -- a coefficient fault hit only on the
! independent re-solve must not mark the production state invalid.
	INTEGER INVS_SV
!
! RES_FREQ(L): per-frequency max overwrite residual of the last
! completed pass, accumulated inside MARCH. Stage-1 instrumentation
! for the block-GS redesign (cmfgen_obsidian/audits/BLOCK_GS_DESIGN.md): the global
! max residual cannot show whether the marginal cells sit on a
! contiguous frequency run (a block) or are scattered -- the
! near-unity |Q|/(chi+|Q|) links live at frequencies whose line
! cores overlap the compression ramp. Folded into the module-level
! KN_HOT_CNT histogram once per completed field solve.
!
	REAL(KIND=LDP), ALLOCATABLE :: RES_FREQ(:)
	REAL(KIND=LDP), ALLOCATABLE :: CHI_L(:),ETA_L(:),DCHR_L(:),
	1   Q_L(:),SR_L(:),SP_L(:),S_L(:),DS_L(:),DTAU_L(:),
	2   A0L(:),A1L(:),A2L(:),A3L(:),A4L(:),
	3   EEL(:),E0L(:),E1L(:),E2L(:),E3L(:)
!
! Matched-frequency work arrays (DO_NONMONO_FREQ_MATCH): per-ray
! drift in ln(nu) units DRF_L = |GAM|*ds, refilled per frequency
! into NFM_L (slot offset) and DLNM_L (log span). MATCH_FREQ
! fills both; defaults keep the +1 slot / KN_DLN_N(L) span.
!
	INTEGER, ALLOCATABLE :: NFM_L(:)
	REAL(KIND=LDP), ALLOCATABLE :: DLNM_L(:),DRF_L(:)
!
! Pass-invariant per-frequency coefficient pack (see the build block
! below): the BUILD_FREQ outputs depend only on the captured
! opacities and static ray geometry, never on the iterated field, so
! they are built once per ray and replayed each pass for both
! direction fields. 8*NI*NCF*8 B plus the two NCF scalars.
!
	REAL(KIND=LDP), ALLOCATABLE :: PK_DTAU(:,:),PK_A0(:,:),
	1   PK_A1(:,:),PK_A2(:,:),PK_A3(:,:),PK_A4(:,:),
	2   PK_SR(:,:),PK_Q(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: PK_ETANI(:),PK_CHINI(:)
!
! SPW: 4-deep ring of the modified source S' used by the ordered
! march (SWEEP_FLD_ORD). A march step touches four consecutive rows
! only, so MOD(row,4) slots never collide.
!
	REAL(KIND=LDP), ALLOCATABLE :: SPW(:,:)
!
	REAL(KIND=LDP) RES_M,RES_P,DLN,T1,T2,DZ,T1_DTAU,I_CORE
	REAL(KIND=LDP) DCH_M,DCH_P
	REAL(KIND=LDP) VNEW,VOLD,INEXT_V
	REAL(KIND=LDP) OMEGA_RAY,RES_PREV(2),RATIO_OM
!
! Worst-cell tracking (17-Oct-2026): MARCH records the (depth,freq)
! cell holding the running max residual; SWEEP_FLD counts how many
! consecutive passes keep the same worst cell. A persistent cell
! identifies a single unstable mode; a moving max identifies
! different cells resetting the residual each pass.
!
	INTEGER WRC_I,WRC_L,WRC_PI,WRC_PL,WRC_SAME
	INTEGER WRC_IM,WRC_LM,WRC_SM
!
! KN_NOCP_PROBE host state (diagnostic, phase 5.2): L_NOPROBE is
! the per-ray predicate result; NOP_CC accumulates the five
! per-pass DCELL threshold counts inside the same significance
! gate NBAD_CUR uses; NOP_OMG_SNAP holds the OMEGA_RAY value a
! pass started with (the pass-end damping has already rewritten
! OMEGA_RAY by the time NOP_PASS runs); WRC_ADEL is the absolute
! update at the current worst cell; NOP_VC keeps the would-be
! commit verdict after FG_RAY_VC is overwritten with the probe
! code.
!
	REAL(KIND=LDP) WRC_ADEL
	INTEGER NOP_CC(5)
	REAL(KIND=LDP) NOP_OMG_SNAP
	LOGICAL L_NOPROBE,L_SEED,NOP_RAT_FRESH
	INTEGER NOP_VC,JJ
	REAL(KIND=LDP) DCELL
	INTEGER*8 NBAD_CUR,NTOT_CUR,NB_M,NB_P,NT_M,NT_P
	INTEGER*8 NP2_CNT
	INTEGER IDIR
	INTEGER NP_M,NP_P
! Exit census of the two field solves: 0 exact (no compressing
! cells), 1 residual tol, 2 bulk bad-fraction, 3 same-direction
! stall, 4 pass cap, 5 diverged. NXIT reports the field that sets
! the ray residual, so the summary shows which stop rule limits the
! refresh -- the stall and cap exits leave cells above KN_RAY_TOL
! that the population-release gate still counts as immature.
!
	INTEGER IXIT_M,IXIT_P
! Authoritative certification status/reason this ray leaves with
! (Phase 2.15); set where the classifier ran or in the diverged
! heal path, kept for the post-finalise KN-CS record.
	INTEGER ICLS,IREA,IDEC
! INVR (Phase 2.16): ray-local invalid-state reason, set at the
! detecting site (BUILD_FREQ coefficient/span guards, alloc
! failures, non-finite or negative sweep residuals) alongside the
! DIVERGED containment flag. Sticky for the rest of the ray solve:
! once the operator or residual is invalid no later pass can
! certify it. 0 = no invalid state.
	INTEGER INVR
	INTEGER*8 NB_BM,NT_BM,NB_BP,NT_BP
	LOGICAL HAS_CP,CLEAN_EXIT,DIVERGED,HAVE_PACK,ORD_SWEEP
!
! WP-2 order-mode state. MODE_EFF is the per-ray resolved
! march mode (FG_ORD_MODE, or the FG_ORD_SWEEP mapping when the
! -1 sentinel survives); LST_ASC seeds the first-pass direction
! under mode 2. L_PASS_ASC lets SRC_PRIME see the current pass
! direction for the fresh census. FR_TOT/FR_ST accumulate the
! donor weight and its stale share across a pass; the
! SWEEP_FLD/SWEEP_FLD_ORD routines reset them per pass and store
! FR_ST/FR_TOT in KN_FRESH_FR.
!
	INTEGER MODE_EFF
	LOGICAL LST_ASC,L_PASS_ASC
	REAL(KIND=LDP) FR_TOT,FR_ST
	LOGICAL L_HOT_OVER,L_UNSEED
	REAL(KIND=LDP) JUMP
!
	RESID=0.0_LDP
! [KN_FORCING_TOL] (WP-6): the refresh head sets KN_RAY_TOL_EFF
! each call; drivers reaching this solve directly leave it unset
! (0), in which case the configured KN_RAY_TOL is the operative
! tolerance -- same value, no forcing state needed.
!
	IF(KN_RAY_TOL_EFF .LE. 0.0_LDP)KN_RAY_TOL_EFF=KN_RAY_TOL
! NCAP/NNEG are separate census channels (edited,
! 19-Oct-2026): NNEG counts only the negative/NaN floor writes,
! while the NONMONO_INEXT_CAP hits count into NCAP -- they were
! previously folded into NNEG, inflating the NNG_LS "clamped"
! telemetry with cap events.
!
	NSTORE=0; NPASS=0; NCAP=0; NNEG=0; NDIV=0; NMAX=1
	ICLS=KN_CS_INV; IREA=5
	Q_M=-1.0_LDP; Q_P=-1.0_LDP
	NBAD=0; NTOT=0; NB_M=0; NB_P=0; NT_M=0; NT_P=0
	NMATCH=0; NCOMP=0
	NXIT=-1; IXIT_M=-1; IXIT_P=-1
	RES_M=0.0_LDP; RES_P=0.0_LDP; NP_M=0; NP_P=0
	RHO_M=0.0_LDP; RHO_P=0.0_LDP
	NCL_M=0_8; NNL_M=0_8; NCL_P=0_8; NNL_P=0_8
	NCP_P=0_8; NNG_P=0_8; NCP_C=0_8
	NCAP_LST=0_8; NNG_LST=0_8
	NBBLK=0_8; NTBLK=0_8; NB_BM=0_8; NT_BM=0_8
	NB_BP=0_8; NT_BP=0_8
	NP2=0_8; NP2_CNT=0_8
	DIVERGED=.FALSE.; INVR=0
	DCH_M=0.0_LDP; DCH_P=0.0_LDP
	W_LO=0; W_HI=0; NHOT=0
	SGN_ACC=0.0_LDP; SGN_PRV=0.0_LDP; NOSC_FL=0
	L_NOPROBE=KN_NOCP_PROBE_RAY(LS)
	L_SEED=L_NOPROBE .AND. KN_SEED_ARM .GE. 0
	NOP_CC=0; NOP_VC=-1; NOP_OMG_SNAP=0.0_LDP
	WRC_ADEL=0.0_LDP
	IF(L_NOPROBE)THEN
	  KN_NOP_NREC=0; KN_NOP_OVF=.FALSE.
	END IF
	LUER=ERROR_LU()
!
! KNOP ray-solver source audit, Finding A (30-Nov-2026): surface
! the effective NI1_FULL once per process. A driver that bypassed
! the VADAT read inherits the module DATA default; the banner
! keeps that choice loud. CRITICAL -- the refresh's ray loop is
! parallel.
!
!$OMP CRITICAL(NI1_BANNER_CRIT)
	IF(.NOT. FG_NI1_FULL_BANNER_DONE)THEN
	  FG_NI1_FULL_BANNER_DONE=.TRUE.
	  IF(FG_NI1_FULL)THEN
	    WRITE(LUER,'(A)')'  KNOP: NI1_FULL=T (default since'//
	1    ' 26-Nov-2026; VADAT KN_NI1_FULL) - NI=1 rays'//
	2    ' certify vacuous FULL'
	  ELSE
	    WRITE(LUER,'(A)')'  KNOP: NI1_FULL=F (VADAT'//
	1    ' KN_NI1_FULL or driver override) - NI=1 rays'//
	2    ' stay INV in the census'
	  END IF
	END IF
!$OMP END CRITICAL(NI1_BANNER_CRIT)
	KN_DUMP_N=0
	NI=NI_RAY(LS)
	NCF=KN_NCF
!
! Unsolved-ray classes (audit Issue 4): a ray with no points or too
! few frequency bins is a construction failure -- it never produced
! a field, so it must fail closed: a residual of 1.0 keeps the
! refresh residual immature and blocks the population release on a
! field that was never built. NI=1 is a legitimate single-point
! geometry (no march is possible, but no transfer domain exists
! either) and stays in the plain unsolved census with RESID=0 --
! or, under FG_NI1_FULL [KN_NI1_FULL, default T since
! 26-Nov-2026, settable off via the VADAT key], certifies
! vacuous KN_CS_FULL with reason 0: nothing on the ray can
! converge, so nothing on it can hold the all-ray verdict down.
!
! NI .GT. SIZE(R_RAY,1) (Phase 2.20): a corrupt NI_RAY cannot be
! caught by the big ALLOCATE alone -- Linux overcommit lets a
! multi-hundred-GB virtual alloc succeed, and the geometry loop
! below then reads R_RAY/RAY_PNT out of bounds and segfaults.
! The array extent is the only honest bound on a ray's point
! count, so out-of-extent NI fails closed here.
!
	IF(NI .LT. 1 .OR. NI .GT. SIZE(R_RAY,1) .OR. NCF .LT. 2)THEN
	  NXIT=-2
	  RESID=1.0_LDP
! Phase 2.16: record the invalid geometry in the authoritative
! status before the early return (reason 8).
	  IF(ALLOCATED(KN_CS_LS))KN_CS_LS(LS)=KN_CS_INV
	  IF(ALLOCATED(KN_CS_REA))KN_CS_REA(LS)=8
	  IF(KN_Q_RESID .AND. ALLOCATED(KN_QS_STAT))KN_QS_STAT(LS)=3
	  RETURN
	END IF
	IF(NI .EQ. 1)THEN
! [KN_NI1_FULL] vacuous certification: with the flag on the
! degenerate ray leaves INV and reads FULL/0, so it stops
! holding FG_RF_ALL_CONV FALSE on geometry it cannot march.
! With the flag off the INV census entry stands -- the legacy
! behavior that permanently blocks the all-ray verdict.
	  IF(FG_NI1_FULL)THEN
	    IF(ALLOCATED(KN_CS_LS))KN_CS_LS(LS)=KN_CS_FULL
	    IF(ALLOCATED(KN_CS_REA))KN_CS_REA(LS)=0
	  END IF
	  IF(KN_Q_RESID .AND. ALLOCATED(KN_QS_STAT))KN_QS_STAT(LS)=3
	  RETURN
	END IF
!
	ALLOCATE(CHI_L(NI),ETA_L(NI),DCHR_L(NI),Q_L(NI),SR_L(NI),
	1   SP_L(NI),S_L(NI),DS_L(NI),DTAU_L(NI),
	2   A0L(NI),A1L(NI),A2L(NI),A3L(NI),A4L(NI),
	3   EEL(NI),E0L(NI),E1L(NI),E2L(NI),E3L(NI),
	4   IKC1(NI),IKC2(NI),JPR1(NI),JPR2(NI),WINX(NI),T1V(NI),
	5   IGRD(NI),IM_NI(NCF),RES_FREQ(NCF),
	6   NFM_L(NI),DLNM_L(NI),DRF_L(NI),STAT=IOS)
	IF(IOS .NE. 0)THEN
	  WRITE(LUER,'(A,I5,A,I6,A,I8)')
	1   '  FG-KNOP refresh alloc failed: ray LS=',LS,
	2   ' NI=',NI,' bytes~',27_8*NI+3_8*NCF
	  RESID=1.0_LDP
! Phase 2.16: allocation failure is an invalid state (reason 9).
	  IF(ALLOCATED(KN_CS_LS))KN_CS_LS(LS)=KN_CS_INV
	  IF(ALLOCATED(KN_CS_REA))KN_CS_REA(LS)=9
	  IF(KN_Q_RESID .AND. ALLOCATED(KN_QS_STAT))KN_QS_STAT(LS)=6
	  RETURN
	END IF
	RES_FREQ=0.0_LDP
!
! Per-ray-point compressing lookup, identical logic to the in-sweep
! I_NEXT read: ray point I sits between depth-grid points K and K+1
! (K=RAY_PNT-ND_ADD); only depths flagged compressing carry an I_NEXT
! slot. JPR* are the ray points J_PNT maps those depths to, so the
! upwind interpolant reads the ray's own field at exactly the points
! the in-sweep code reads the sparse store.
!
	HAS_CP=.FALSE.
	NGRD=0
	DO I=1,NI
	  IKC1(I)=0; IKC2(I)=0; JPR1(I)=0; JPR2(I)=0
	  WINX(I)=0.0_LDP
	  K=RAY_PNT(I,LS)-ND_ADD
	  IF(K .GE. 1 .AND. K .LE. KN_ND)THEN
	    IF(COMP_DEPTH_IDX(K) .GE. 1)THEN
	      JPT=J_PNT(K,LS)
	      IF(JPT .GE. 1 .AND. JPT .LE. NI)THEN
	        IKC1(I)=1; JPR1(I)=JPT
	      END IF
	    END IF
	  END IF
	  IF(K+1 .GE. 1 .AND. K+1 .LE. KN_ND)THEN
	    IF(COMP_DEPTH_IDX(K+1) .GE. 1)THEN
	      JPT=J_PNT(K+1,LS)
	      IF(JPT .GE. 1 .AND. JPT .LE. NI)THEN
	        IKC2(I)=1; JPR2(I)=JPT
	      END IF
	    END IF
	  END IF
	  IF(IKC1(I) .EQ. 1 .AND. IKC2(I) .EQ. 1)THEN
	    IF(KN_R(K+1) .NE. KN_R(K))THEN
	      WINX(I)=(R_RAY(I,LS)-KN_R(K))/(KN_R(K+1)-KN_R(K))
	      WINX(I)=MAX(0.0_LDP,MIN(1.0_LDP,WINX(I)))
	    END IF
	  END IF
	  IF(R_RAY(I,LS) .EQ. R_EXT(RAY_PNT(I,LS)))THEN
	    NGRD=NGRD+1; IGRD(NGRD)=I
	  END IF
	  IF(GAM(I,LS) .LT. 0.0_LDP .AND.
	1     (IKC1(I) .EQ. 1 .OR. IKC2(I) .EQ. 1))HAS_CP=.TRUE.
!
! Per-point comoving frequency drift across the local cell, used by
! MATCH_FREQ to rematch the compressing upwind slot (offset 1 =
! adjacent bin). ds is the symmetric Z cell, same convention as
! the in-sweep NM_RAY fill.
!
	  IF(I .EQ. 1)THEN
	    DRF_L(I)=ABS(Z(1,LS)-Z(2,LS))
	  ELSE IF(I .EQ. NI)THEN
	    DRF_L(I)=ABS(Z(NI-1,LS)-Z(NI,LS))
	  ELSE
	    DRF_L(I)=0.5_LDP*(ABS(Z(I-1,LS)-Z(I,LS))+
	1       ABS(Z(I,LS)-Z(I+1,LS)))
	  END IF
	  DRF_L(I)=ABS(GAM(I,LS))*DRF_L(I)
	END DO
!
! Build the pass-invariant coefficient pack once per ray. Every
! quantity BUILD_FREQ produces (cubic opacity evals, chi_hat, Q, SR,
! DCHR, DTAU, the E/A short-characteristics coefficients) depends only
! on the captured opacities and static ray geometry -- never on the
! iterated field -- so replaying it each pass is bit-identical to the
! previous per-pass rebuild while removing ~70% of the per-pass cost.
! The pack is shared by the I_M and I_P solves, whose per-frequency
! coefficients are identical.
!
! Fallback: when the pack does not fit within KN_RAY_PACK_MB per
! thread or the allocation fails, SWEEP_FLD keeps calling BUILD_FREQ
! inside the pass loop (previous behaviour, unchanged).
!
	HAVE_PACK=.FALSE.
	IF(64.0_LDP*NI*NCF .LE. 1.0E6_LDP*KN_RAY_PACK_MB)THEN
	  ALLOCATE(PK_DTAU(NI,NCF),PK_A0(NI,NCF),PK_A1(NI,NCF),
	1     PK_A2(NI,NCF),PK_A3(NI,NCF),PK_A4(NI,NCF),
	2     PK_SR(NI,NCF),PK_Q(NI,NCF),
	3     PK_ETANI(NCF),PK_CHINI(NCF),STAT=IOS)
	  HAVE_PACK=(IOS .EQ. 0)
	  IF(.NOT. HAVE_PACK)THEN
	    IF(ALLOCATED(PK_DTAU))DEALLOCATE(PK_DTAU)
	    IF(ALLOCATED(PK_A0))DEALLOCATE(PK_A0)
	    IF(ALLOCATED(PK_A1))DEALLOCATE(PK_A1)
	    IF(ALLOCATED(PK_A2))DEALLOCATE(PK_A2)
	    IF(ALLOCATED(PK_A3))DEALLOCATE(PK_A3)
	    IF(ALLOCATED(PK_A4))DEALLOCATE(PK_A4)
	    IF(ALLOCATED(PK_SR))DEALLOCATE(PK_SR)
	    IF(ALLOCATED(PK_Q))DEALLOCATE(PK_Q)
	    IF(ALLOCATED(PK_ETANI))DEALLOCATE(PK_ETANI)
	    IF(ALLOCATED(PK_CHINI))DEALLOCATE(PK_CHINI)
	  END IF
	END IF
	IF(HAVE_PACK)THEN
	  DO L=1,NCF
	    CALL BUILD_FREQ(L)
!
! A non-finite coefficient build already flagged DIVERGED inside
! BUILD_FREQ; leave the pack half-filled, take the diverged-ray exit
! so no repaired operator is committed.
!
	    IF(DIVERGED)EXIT
	    NCOMP=NCOMP+INT(COUNT(GAM(1:NI,LS) .LT. 0.0_LDP),8)
	    NMATCH=NMATCH+INT(COUNT(NFM_L(1:NI) .GT. 1),8)
	    NMAX=MAX(NMAX,MAXVAL(NFM_L(1:NI)))
	    PK_DTAU(1:NI,L)=DTAU_L(1:NI)
	    PK_A0(1:NI,L)=A0L(1:NI)
	    PK_A1(1:NI,L)=A1L(1:NI)
	    PK_A2(1:NI,L)=A2L(1:NI)
	    PK_A3(1:NI,L)=A3L(1:NI)
	    PK_A4(1:NI,L)=A4L(1:NI)
	    PK_SR(1:NI,L)=SR_L(1:NI)
	    PK_Q(1:NI,L)=Q_L(1:NI)
	    PK_ETANI(L)=ETA_L(NI)
	    PK_CHINI(L)=CHI_L(NI)
	  END DO
	  IF(DIVERGED)THEN
	    NDIV=1
	    GOTO 800
	  END IF
	END IF
!
! WP-2 order-mode resolution. FG_ORD_MODE=-1 is the sentinel:
! resolve it from FG_ORD_SWEEP so drivers that poke the legacy
! flag keep their behaviour (T -> mode 0, F -> mode 1). A
! concrete VADAT mode wins over the legacy flag because
! rd_control_variables pushes it through SET_FG_ORD_MODE before
! the solve runs. Mode 2 marches the first pass down the ray's
! dominant coupling sign: a uniform-compressing ray (some GAM<0,
! none >0) starts descending so its L+NFM donor column is fresh
! on pass 1; every other ray keeps the mode-1 ascending start,
! which reduces mode 2 to mode 1 exactly on expanding-only rays.
!
	MODE_EFF=FG_ORD_MODE
	IF(MODE_EFF .LT. 0)THEN
	  MODE_EFF=MERGE(0,1,FG_ORD_SWEEP)
!
! KNOP ray-solver source audit, Finding B (30-Nov-2026): report
! the resolved mode and the flag's provenance once per process.
! FG_ORD_SWEEP_SET marks an explicit push through SET_FG_ORD_SWEEP
! (VADAT KN_RAY_ORDERED or a driver call); F means the DATA
! default is in effect. With the default aligned to the VADAT
! default, an unset flag still resolves to the production mode --
! the banner makes it loud, not fatal.
!
!$OMP CRITICAL(ORD_BANNER_CRIT)
	  IF(.NOT. FG_ORD_BANNER_DONE)THEN
	    FG_ORD_BANNER_DONE=.TRUE.
	    IF(FG_ORD_SWEEP_SET)THEN
	      WRITE(LUER,'(A,I1,A,L1,A)')
	1     '  KNOP: order-mode sentinel resolved to mode ',MODE_EFF,
	2     ' from FG_ORD_SWEEP=',FG_ORD_SWEEP,
	3     ' (explicitly set)'
	    ELSE
	      WRITE(LUER,'(A,I1,A,L1,A)')
	1     '  KNOP: order-mode sentinel resolved to mode ',MODE_EFF,
	2     ' from FG_ORD_SWEEP=',FG_ORD_SWEEP,
	3     ' (module DATA default; never set via KN_RAY_ORDERED'//
	4     ' or SET_FG_ORD_SWEEP)'
	    END IF
	  END IF
!$OMP END CRITICAL(ORD_BANNER_CRIT)
	END IF
	LST_ASC=.TRUE.
	IF(MODE_EFF .EQ. 2)LST_ASC=.NOT.
	1  (ANY(GAM(1:NI,LS) .LT. 0.0_LDP) .AND.
	2   .NOT. ANY(GAM(1:NI,LS) .GT. 0.0_LDP))
!
! The ordered march (KN_RAY_ORDERED) indexes the pack per (row,
! frequency), so it needs the pack and at least three rows for the
! slope endpoints; otherwise the alternating passes run unchanged.
!
	ORD_SWEEP=(MODE_EFF .EQ. 0) .AND. HAVE_PACK .AND. NI .GE. 3
! An all-expanding ray couples each frequency bin to its
! lower-frequency donor only, so the ordered spatial march
! contributes nothing the frequency-major pass lacks; the
! lagged source preview it adds was observed to hold the
! residual at a fixed level on production rays 81/82
! (refresh-250 decks, job 13557757). Restrict the ordered
! march to rays with a compressing cell (GAM < 0), where the
! higher-frequency donor genuinely enters the discretisation.
! Coefficients, SIGMA_TRUE and all thresholds are unchanged.
!
	IF(ORD_SWEEP)ORD_SWEEP=ANY(GAM(1:NI,LS) .LT. 0.0_LDP)
	IF(ORD_SWEEP)THEN
	  ALLOCATE(SPW(NCF,4),STAT=IOS)
	  IF(IOS .NE. 0)ORD_SWEEP=.FALSE.
	END IF
!
! Ordered-march branch census: record the effective per-ray branch
! actually taken (ORD_SWEEP already folds FG_ORD_SWEEP, HAVE_PACK and
! the NI>=3 floor, plus the SPW allocation fallback above) so the
! refresh summary can report real branch usage rather than the input
! flag. Atomic because rays run under OpenMP.
!
	IF(ORD_SWEEP)THEN
!$OMP ATOMIC
	  KN_CENS_ORD_RAY=KN_CENS_ORD_RAY+1_8
	ELSE
!$OMP ATOMIC
	  KN_CENS_UNO_RAY=KN_CENS_UNO_RAY+1_8
	END IF
!
! ---------------- I_M (inward) field ----------------
!
	ALLOCATE(FLD(NI,NCF),STAT=IOS)
	IF(IOS .NE. 0)THEN
	  WRITE(LUER,'(A,I5)')'  FG-KNOP refresh alloc failed: FLD, LS=',LS
	  RESID=1.0_LDP
! Phase 2.16: allocation failure is an invalid state (reason 9);
! the 900 path skips the classify point so record it here.
	  INVR=9
	  IF(ALLOCATED(KN_CS_LS))KN_CS_LS(LS)=KN_CS_INV
	  IF(ALLOCATED(KN_CS_REA))KN_CS_REA(LS)=9
	  GOTO 900
	END IF
	FLD(1:NI,1:NCF)=0.0_LDP
	CALL SEED_FLD(FLD,I_M_DEPTH_NEXT)
        call kn_stage_field('REFRESH_START_SEED_VIEW',ls,2,0,fld,
     1    0.0_ldp,kn_ray_omega)
        call kn_stage_field('NEXT_REFRESH_SEED',ls,2,0,fld,
     1    0.0_ldp,kn_ray_omega)
        call kn_stage_field('RAY_SOLVE_START',ls,2,0,fld,
     1    0.0_ldp,kn_ray_omega)
	W_LO=0; W_HI=0; NHOT=0
	IF(ORD_SWEEP)THEN
	  CALL SWEEP_FLD_ORD(FLD,.TRUE.,RES_M,NP_M,NB_M,NT_M,IXIT_M,
	1     NB_BM,NT_BM,.FALSE.)
!$OMP ATOMIC
	  KN_CENS_SFOM=KN_CENS_SFOM+1_8
	ELSE
	  CALL SWEEP_FLD(FLD,.TRUE.,RES_M,NP_M,NB_M,NT_M,IXIT_M,
	1     NB_BM,NT_BM,.FALSE.)
!$OMP ATOMIC
	  KN_CENS_SFM=KN_CENS_SFM+1_8
	END IF
!
! Worst-cell record of the I_M sweep; the I_P sweep below overwrites
! the shared WRC_* host variables, so keep the direction that ends
! with the larger residual.
!
	WRC_IM=WRC_I; WRC_LM=WRC_L; WRC_SM=WRC_SAME
!
! Production-context capture (diagnostic): OMEGA_RAY here is the
! inward sweep's terminal adapted value; the outward sweep below
! resets it at its own head, so the per-channel record must be
! taken before that call. Read-only w.r.t. the solve.
!
	IF(ALLOCATED(KN_PA_RES))THEN
	  KN_PA_RES(LS,1)=RES_M; KN_PA_IX(LS,1)=IXIT_M
	  KN_PA_NP(LS,1)=NP_M; KN_PA_OMG(LS,1)=OMEGA_RAY
	END IF
	IF(DIVERGED)THEN
!
!	  Diverged I_M: the runaway field must not reach the store, and
!	  I_P's inner boundary reads IM_NI from this field, so the I_P
!	  solve is meaningless too. Both stores keep their pre-refresh
!	  (in-sweep) state for this ray.
!
	  NDIV=1
	  DEALLOCATE(FLD)
	  GOTO 800
	END IF
	IM_NI(1:NCF)=FLD(NI,1:NCF)
!
! M boundary record (diagnostic, phase 2.27E): the live IM_NI the P
! sweep is about to consume, with this channel's exit/controller
! state. The deck already serializes IM_NI; this row lets replay
! compare its recomputed M endpoint against the production value at
! the identical stage. Channel 2 = M, consistent with KN_PA.
!
	call kn_stage_field('M_SOLVE_END',ls,2,np_m,fld(ni:ni,1:ncf),
     1    res_m,omega_ray)
!
! Imposed-M experiment (diagnostic, phase 2.27G/E2): the replay
! driver arms KN_IMPOSE_IMNI to substitute the deck boundary row for
! the recomputed one, isolating the P march from the M gap. The
! stage row above still records the recomputed value. Off in
! production.
!
	IF(KN_IMPOSE_IMNI)IM_NI(1:NCF)=KN_IMPOSE_ROW(1:NCF)
!
! Fold this field's last-pass residuals into the hot-frequency
! histogram before the I_P solve overwrites RES_FREQ.
!
	IF(ALLOCATED(KN_HOT_CNT))THEN
!$OMP CRITICAL (KN_HOT_UPD)
	  DO L=1,NCF
	    IF(RES_FREQ(L) .GT. KN_RAY_TOL_EFF)KN_HOT_CNT(L)=KN_HOT_CNT(L)+1
	  END DO
!$OMP END CRITICAL (KN_HOT_UPD)
	END IF
!
! ---------------- I_P (outward) field ----------------
!
! The I_M store is committed only after the I_P solve also succeeds:
! writing I_M first left the stores at different refresh generations
! on an I_P divergence, so the next great iteration would read a
! mixed-generation Gauss-Seidel state. FLD keeps the I_M result
! buffered; FLD_P carries the I_P solve.
!
	ALLOCATE(FLD_P(NI,NCF),STAT=IOS)
	IF(IOS .NE. 0)THEN
	  WRITE(LUER,'(A,I5)')'  FG-KNOP refresh alloc failed: FLD_P, LS=',LS
	  RESID=1.0_LDP
! Phase 2.16: allocation failure is an invalid state (reason 9).
	  INVR=9
	  IF(ALLOCATED(KN_CS_LS))KN_CS_LS(LS)=KN_CS_INV
	  IF(ALLOCATED(KN_CS_REA))KN_CS_REA(LS)=9
	  DEALLOCATE(FLD)
	  GOTO 900
	END IF
	FLD_P(1:NI,1:NCF)=0.0_LDP
	CALL SEED_FLD(FLD_P,I_P_DEPTH_NEXT)
        call kn_stage_field('NEXT_REFRESH_SEED',ls,1,0,fld_p,
     1    0.0_ldp,kn_ray_omega)
        call kn_stage_field('RAY_SOLVE_START',ls,1,0,fld_p,
     1    0.0_ldp,kn_ray_omega)
!
! KN_SEED_ARM (diagnostic, phase 5.4): the retained-store seed
! just written is also x_ref for the fixed-reference d_k metric;
! the armed arm may overwrite FLD_P below. Telemetry and archive
! only -- the store and every solver input are unchanged.
!
	IF(L_SEED)CALL KN_SEED_SETUP_P(FLD_P,I_P_DEPTH_NEXT)
!
! KN_RDUMP_LS/LS2/LS3 (diagnostic, phase 2.22): capture the exact
! input deck the ordered P march is about to consume, plus the
! seeded field -- the replay driver re-runs this ray offline.
!
	IF(LS .EQ. KN_RDUMP_LS .OR. LS .EQ. KN_RDUMP_LS2 .OR.
	1   LS .EQ. KN_RDUMP_LS3)CALL KN_RAY_DUMP(1)
	W_LO=0; W_HI=0; NHOT=0
	IF(ORD_SWEEP)THEN
	  CALL SWEEP_FLD_ORD(FLD_P,.FALSE.,RES_P,NP_P,NB_P,NT_P,IXIT_P,
	1     NB_BP,NT_BP,.FALSE.)
!$OMP ATOMIC
	  KN_CENS_SFOP=KN_CENS_SFOP+1_8
	ELSE
	  CALL SWEEP_FLD(FLD_P,.FALSE.,RES_P,NP_P,NB_P,NT_P,IXIT_P,
	1     NB_BP,NT_BP,.FALSE.)
!$OMP ATOMIC
	  KN_CENS_SFP=KN_CENS_SFP+1_8
	END IF
!
! Same production-context capture for the outward sweep; taken
! before the divergence branch so a diverged P still records its
! last completed pass state.
!
	IF(ALLOCATED(KN_PA_RES))THEN
	  KN_PA_RES(LS,2)=RES_P; KN_PA_IX(LS,2)=IXIT_P
	  KN_PA_NP(LS,2)=NP_P; KN_PA_OMG(LS,2)=OMEGA_RAY
	END IF
!
! Second half of the KN_RDUMP deck: the final P iterate and the
! exit/controller state, before any seed-save or store logic can
! touch FLD_P.
!
	IF(LS .EQ. KN_RDUMP_LS .OR. LS .EQ. KN_RDUMP_LS2 .OR.
	1   LS .EQ. KN_RDUMP_LS3)CALL KN_RAY_DUMP(2)
        call kn_stage_field('FLDP_END_DUMP',ls,1,np_p,fld_p,
     1    res_p,omega_ray)
!
! KN_SEED_ARM arm C (diagnostic): archive this ray's last P
! iterate as the next refresh's seed. Saved whatever the exit
! class -- KN_SEED_PCIX keeps it for provenance -- so a
! diverged trajectory still seeds the next arm honestly.
!
	IF(L_SEED)THEN
	  KN_SEED_PCIX=IXIT_P
	  CALL KN_SEED_SAVE_P(FLD_P,RES_P,NP_P)
	END IF
	IF(DIVERGED)THEN
	  NDIV=1
	ELSE
	  IF(ALLOCATED(KN_HOT_CNT))THEN
!$OMP CRITICAL (KN_HOT_UPD)
	    DO L=1,NCF
	      IF(RES_FREQ(L) .GT. KN_RAY_TOL_EFF)KN_HOT_CNT(L)=
	1         KN_HOT_CNT(L)+1
	    END DO
!$OMP END CRITICAL (KN_HOT_UPD)
	  END IF
!
! KN_Q_RESID / KN_CERT_CONV: independent fixed-point residual,
! now evaluated BEFORE the commit decision (Phase 2.15,
! 20-Nov-2026). With OMEGA_RAY<1 the committed field is not the
! raw map output, so the production RES understates the true
! fixed-point gap; re-apply exactly one sweep pass to a scratch
! copy of each channel's field and record that pass residual.
! The L_QP hook inside SWEEP_FLD/SWEEP_FLD_ORD exits after the
! first completed pass, so the verify costs one pass per channel
! and never reaches the store. Host-shared sweep outputs a
! verify pass would overwrite (clamp census, worst-cell record,
! rho export, p2damp count, exit flags) are saved and restored,
! so the production residuals, flags and counters the commit
! gate reads below still carry the production solve's values.
! Under KN_CERT_CONV the verify result is a certificate input:
! a nominal exit without a valid Q cannot certify (see
! KN_CERT_CH). KN_Q_RESID alone keeps the original diagnostic
! role -- run the verify and keep KN_Q_LS/KN_QS_STAT telemetry
! without letting it gate the commit.
!
	IF(ALLOCATED(KN_QS_STAT))THEN
	  IF(NDIV .NE. 0)THEN
	    KN_QS_STAT(LS)=2
	  ELSE IF(.NOT. (ALLOCATED(FLD) .AND. ALLOCATED(FLD_P)))THEN
	    KN_QS_STAT(LS)=5
	  END IF
	END IF
	IF((KN_CERT_CONV .OR. KN_Q_RESID) .AND. NDIV .EQ. 0 .AND.
	1   ALLOCATED(FLD) .AND. ALLOCATED(FLD_P))THEN
	  LDVS_SV=DIVERGED; LCES_SV=CLEAN_EXIT; INVS_SV=INVR
	  WRC_SV(1)=WRC_I; WRC_SV(2)=WRC_L; WRC_SV(3)=WRC_PI
	  WRC_SV(4)=WRC_PL; WRC_SV(5)=WRC_SAME
	  WRC_SV(6)=WRC_IM; WRC_SV(7)=WRC_LM; WRC_SV(8)=WRC_SM
	  NCLS_SV(1)=NCL_M; NCLS_SV(2)=NNL_M
	  NCLS_SV(3)=NCL_P; NCLS_SV(4)=NNL_P
	  NPCS_SV=NCAP; NNGS_SV=NNEG; NPT2_SV=NP2_CNT
	  RHOS_SV(1)=RHO_M; RHOS_SV(2)=RHO_P
	  ALLOCATE(FLD_Q(NI,NCF),STAT=IOS)
	  IF(IOS .EQ. 0)THEN
	    FLD_Q=FLD
        call kn_stage_field('VERIFY_START',ls,2,0,fld_q,
     1    res_m,omega_ray)
!
! KN_QC accumulation needs no arming here: the L_QP argument on
! these two verify calls already gates every DCELL site, and the
! channel comes from each site's local INWARD flag (T -> M, F ->
! P), so production passes can never enter the histogram and no
! shared per-ray state is touched.
!
	    IF(ORD_SWEEP)THEN
	      CALL SWEEP_FLD_ORD(FLD_Q,.TRUE.,RES_Q,NP_Q,NB_Q,NT_Q,
	1       IXQ_Q,NB_BQ,NT_BQ,.TRUE.)
	    ELSE
	      CALL SWEEP_FLD(FLD_Q,.TRUE.,RES_Q,NP_Q,NB_Q,NT_Q,
	1       IXQ_Q,NB_BQ,NT_BQ,.TRUE.)
	    END IF
	    Q_M=RES_Q
        call kn_stage_field('VERIFY_END',ls,2,np_q,fld_q,
     1    res_q,omega_ray)
!
! Argmax capture for the M (inward) verify pass: WRC_I/WRC_L hold
! the sweep's last new-max (depth,freq); FLD still carries the
! pre-pass production values and VMAXF(L) is reconstructed from
! the same column max the sweep used on entry.
!
	    IF(ALLOCATED(KN_QA_Q) .AND. RES_Q .GT. 0.0_LDP .AND.
	1     WRC_I .GT. 0 .AND. WRC_L .GE. 1 .AND.
	2     WRC_L .LE. NCF)THEN
	      KN_QA_J(LS,1)=WRC_I; KN_QA_L(LS,1)=WRC_L
	      KN_QA_Q(LS,1)=Q_M
	      KN_QA_VOLD(LS,1)=FLD(WRC_I,WRC_L)
	      KN_QA_VN(LS,1)=FLD_Q(WRC_I,WRC_L)
! VMAX_RAW: store the unfloored column max; the 1e-25 floor is
! applied at report time so a floor-dominated peak is visible.
	      KN_QA_VM(LS,1)=MAXVAL(FLD(1:NI,WRC_L))
	    END IF
	    FLD_Q=FLD_P
        call kn_stage_field('VERIFY_START',ls,1,0,fld_q,
     1    res_p,omega_ray)
	    IF(ORD_SWEEP)THEN
	      CALL SWEEP_FLD_ORD(FLD_Q,.FALSE.,RES_Q,NP_Q,NB_Q,NT_Q,
	1       IXQ_Q,NB_BQ,NT_BQ,.TRUE.)
	    ELSE
	      CALL SWEEP_FLD(FLD_Q,.FALSE.,RES_Q,NP_Q,NB_Q,NT_Q,
	1       IXQ_Q,NB_BQ,NT_BQ,.TRUE.)
	    END IF
	    Q_P=RES_Q
        call kn_stage_field('VERIFY_END',ls,1,np_q,fld_q,
     1    res_q,omega_ray)
!
! Same argmax capture for the P (outward) verify pass; WRC_I/WRC_L
! now carry the P sweep's argmax because it ran last.
!
	    IF(ALLOCATED(KN_QA_Q) .AND. RES_Q .GT. 0.0_LDP .AND.
	1     WRC_I .GT. 0 .AND. WRC_L .GE. 1 .AND.
	2     WRC_L .LE. NCF)THEN
	      KN_QA_J(LS,2)=WRC_I; KN_QA_L(LS,2)=WRC_L
	      KN_QA_Q(LS,2)=Q_P
	      KN_QA_VOLD(LS,2)=FLD_P(WRC_I,WRC_L)
	      KN_QA_VN(LS,2)=FLD_Q(WRC_I,WRC_L)
	      KN_QA_VM(LS,2)=MAXVAL(FLD_P(1:NI,WRC_L))
	    END IF
	    DEALLOCATE(FLD_Q)
	    IF(ALLOCATED(KN_Q_LS))KN_Q_LS(LS)=MAX(Q_M,Q_P)
	    IF(ALLOCATED(KN_QS_STAT))KN_QS_STAT(LS)=1
	  ELSE IF(ALLOCATED(KN_QS_STAT))THEN
	    KN_QS_STAT(LS)=4
	  END IF
	  DIVERGED=LDVS_SV; CLEAN_EXIT=LCES_SV; INVR=INVS_SV
	  WRC_I=WRC_SV(1); WRC_L=WRC_SV(2); WRC_PI=WRC_SV(3)
	  WRC_PL=WRC_SV(4); WRC_SAME=WRC_SV(5)
	  WRC_IM=WRC_SV(6); WRC_LM=WRC_SV(7); WRC_SM=WRC_SV(8)
	  NCL_M=NCLS_SV(1); NNL_M=NCLS_SV(2)
	  NCL_P=NCLS_SV(3); NNL_P=NCLS_SV(4)
	  NCAP=NPCS_SV; NNEG=NNGS_SV; NP2_CNT=NPT2_SV
	  RHO_M=RHOS_SV(1); RHO_P=RHOS_SV(2)
	END IF
!
! Authoritative classification (Phase 2.15): folds the two
! channels' exit codes, production residuals and verify residuals
! into the six-class status the commit gate consumes. Q_M/Q_P
! stay at -1 when the verify did not run, which the classifier
! reads as missing verification under KN_CERT_CONV.
!
	CALL KN_CERTIFY(IXIT_M,IXIT_P,RES_M,RES_P,Q_M,Q_P,
	1   NDIV,KN_CERT_CONV,ICLS,IREA,INVR)
	IF(ALLOCATED(KN_CS_LS))KN_CS_LS(LS)=ICLS
	IF(ALLOCATED(KN_CS_REA))KN_CS_REA(LS)=IREA
        call kn_stage_field('CERTIFICATION',ls,2,np_m,fld,
     1    q_m,real(icls,ldp))
        call kn_stage_field('CERTIFICATION',ls,1,np_p,fld_p,
     1    q_p,real(icls,ldp))
!
! W9 (17-Oct-2026, [FG_COMMIT_JUMP], default 50.0): whole-ray
! commit guard. A runaway pass that stayed below the divergence
! threshold would once commit a near-blowup into the store (audit:
! retained delta 4.19E-1 -> 5.03E3). Reject the commit when the
! max |V1-V2|/max(V2,1e-4*peak) over either store exceeds
! FG_COMMIT_JUMP; the pre-refresh slot values stay in place, so
! the next refresh re-seeds from the committed (sane) field.
! Genuine factor-of-few rewrites still pass. Direct slot fills
! (cells the store left at the floor) are excluded -- those are
! seeds, not overwrites.
!
!
! Per-ray seed-fill waiver (edited 02-Nov-2026,
! [FG_SEED_COMMIT], default T): a ray that has never taken a
! WRITE_STORE commit skips the jump veto for its first commit --
! see the FG_RAY_SEEDED declaration. JUMP stays 0 so the
! FG_COMMIT_CONV branch below still decides on exit quality.
!
	  JUMP=0.0_LDP
	  L_UNSEED=.FALSE.
	  L_WRITTEN=.FALSE.
	  IF(FG_SEED_COMMIT .AND. ALLOCATED(FG_RAY_SEEDED))
	1    L_UNSEED=(FG_RAY_SEEDED(LS) .EQ. 0)
	  IF(.NOT. L_UNSEED)JUMP=
	1    MAX(FG_JUMP_MAX(FLD,I_M_DEPTH_NEXT,JMP_SIB_M,1),
	2        FG_JUMP_MAX(FLD_P,I_P_DEPTH_NEXT,JMP_SIB_P,2))
	  IF(JUMP .GT. FG_COMMIT_JUMP)THEN
! MODE 1 ([KN_NOCP_PROBE]): the probe's veto verdict stays on
! FG_RAY_VC below, but a suppressed commit must not move the
! production rejection counter.
!$OMP CRITICAL (FG_REJ_UPD)
	    IF(.NOT. L_NOPROBE)FG_COMMIT_REJ=FG_COMMIT_REJ+1
!$OMP END CRITICAL (FG_REJ_UPD)
	    IF(ALLOCATED(FG_RAY_VC))FG_RAY_VC(LS)=1
	    IF(ALLOCATED(FG_RAY_DCH))FG_RAY_DCH(LS)=JUMP
!
! KN_JUMP_DIAG (diagnostic): one compact record per channel
! that individually exceeds the veto bound. BR<=2 records are
! HUGE returns and always fire; BR=3 fires only when its ratio
! beat FG_COMMIT_JUMP. Each thread prints only its own ray.
!
	    IF(KN_JUMP_DIAG .AND. KN_JT_READY)THEN
!$OMP CRITICAL (KN_JT_UPD)
	      DO J=1,2
	        IF(KN_JT(LS,J)%BR .GT. 0 .AND.
	1       (KN_JT(LS,J)%BR .LE. 2 .OR.
	2        KN_JT(LS,J)%JVAL .GT. FG_COMMIT_JUMP))THEN
	          WRITE(LUER,'(A,I4,A,I2,A,I6,A,I4,A,4I6,A,I6)')
	1        '  KN-JT ray=',LS,' ch=',J,' ref=',KN_JT_REFRESH,
	2        ' br=',KN_JT(LS,J)%BR,' ks,kc,jp,l2=',
	3        KN_JT(LS,J)%KS,KN_JT(LS,J)%KC,
	4        KN_JT(LS,J)%JP,KN_JT(LS,J)%L2,
	5        ' nskip=',KN_JT(LS,J)%NSKIP
	          WRITE(LUER,'(A,4ES12.5,A,I1,A,3ES12.5)')
	1        '    v1,v2,vms,ref=',KN_JT(LS,J)%V1,
	2        KN_JT(LS,J)%V2,KN_JT(LS,J)%VMS,KN_JT(LS,J)%REF,
	3        ' nf=',MERGE(1,0,KN_JT(LS,J)%NF),
	4        ' ratio,thr,jval=',KN_JT(LS,J)%RATIO,
	5        KN_JT(LS,J)%THR,KN_JT(LS,J)%JVAL
	        END IF
	      END DO
!$OMP END CRITICAL (KN_JT_UPD)
	    END IF
	  ELSE IF(FG_COMMIT_CONV .AND. ICLS .NE. KN_CS_FULL)THEN
!
! edited 17-Oct-2026: [FG_COMMIT_CONV] fail-closed
! commits. A stall, pass-cap or plateau exit (IXIT 3/4/6, or an
! unset code) means the fixed-point solve ended above KN_RAY_TOL;
! committing its last iterate wrote that unconverged field into
! the lagged store bounded only by the FG_COMMIT_JUMP magnitude --
! the runaway class (residual 0.465 vs tol 2E-3 committed with
! retained delta 21). The residual test also catches the bulk
! exit: IXIT=2 fires on the bad-cell fraction alone, so a ray with
! residual ~0.5 and <0.1% bad cells was still classed converged.
! edited 20-Oct-2026: a bulk exit that also clears
! [KN_RAY_BULK_TOL] counts as converged here -- the sweep already
! floored it at the residual the maturity gate's bulk rule
! accepts, so sending it to WRITE_STORE_CAP only parked the store
! one capped step from the fixed point (the 8-12 nc-capped
! commits per refresh on ). With KN_RAY_BULK_TOL<=0 the
! floor is off entirely -- the IXIT=2 exit fired on bad-fraction
! alone, so the commit test must admit it rather than require
! BTOL>0 (edited 20-Oct-2026: the two semantics were
! inconsistent, bulk exits fired and were never accepted).
! With FG_COMMIT_NC>0 the ray takes a capped provisional commit
! (per-cell change bounded by NC; the store keeps tracking a
! contracting field but cannot ratchet faster than NC/refresh).
! NC=0 skips the write: the store keeps the pre-refresh
! generation, a sane consistent seed. The residual still reports
! RES_M/RES_P, so the maturity gate reads the ray as unconverged
! either way.
!
! edited 20-Nov-2026 [Phase 2.14/2.15]: the <=0 short-circuit
! let IXIT=2 commit as converged at any residual (measured:
! RES=8.3E-3 vs TOL=2E-3, qres=2.8E-3 -- a bad-fraction subset
! is not the global fixed point). BULK_TOL now means: >0,
! residual floor the bulk rule may accept; =0, bulk exit
! disabled. The commit test now reads the six-class status from
! KN_CERTIFY, so only FULL_CONVERGENCE reaches WRITE_STORE: a
! bulk floored exit is BULK_ONLY and takes the same NC-capped
! provisional path as the other non-certified exits, a nominal
! exit whose independent verify failed or never ran cannot
! certify either.
!
! WP-4 [KN_STORE_LS]: the provisional commit is a residual-
! descent line search on the store, not the fixed NC bound. The
! retained store's committed residual is the baseline; candidate
! blends old + alpha*(fresh-old) at alpha = 1, 0.5, 0.25, 0.125
! (FG_COMMIT_NC is only the floor: rungs below it are skipped,
! and one rung at NC itself is appended when it falls under
! 0.125) are verified on the committed point and the first one
! that descends is written. No descent keeps the pre-refresh
! store and counts an LS rejection; an unmeasurable baseline
! falls back to the legacy NC path untouched.
!
	  L_LS_ACC=.FALSE.
	  R_LS0=-1.0_LDP
	  A_LS=-1.0_LDP
	  IF(FG_STORE_LS .AND. .NOT. L_NOPROBE)THEN
	    CALL KN_LS_VER(I_M_DEPTH_NEXT(:,LS,:),
	1     I_P_DEPTH_NEXT(:,LS,:),QM_CM,QP_CM,NB_CM,NT_CM)
	    R_LS0=MAX(QM_CM,QP_CM)
	    IF(R_LS0 .GE. 0.0_LDP)THEN
	      LS_LAD(1)=1.0_LDP
	      LS_LAD(2)=0.5_LDP
	      LS_LAD(3)=0.25_LDP
	      LS_LAD(4)=0.125_LDP
	      LS_LAD(5)=-1.0_LDP
	      IF(FG_COMMIT_NC .GT. 0.0_LDP .AND.
	1       FG_COMMIT_NC .LT. 0.125_LDP)LS_LAD(5)=FG_COMMIT_NC
	      ALLOCATE(ST_M(SIZE(I_M_DEPTH_NEXT,1),
	1       SIZE(I_M_DEPTH_NEXT,3)),
	2       ST_P(SIZE(I_P_DEPTH_NEXT,1),
	3       SIZE(I_P_DEPTH_NEXT,3)),STAT=IOS_LS)
	      IF(IOS_LS .EQ. 0)THEN
	        DO IL_LS=1,5
	          A_LS=LS_LAD(IL_LS)
	          IF(A_LS .LE. 0.0_LDP)CYCLE
	          IF(A_LS .LT. FG_COMMIT_NC)CYCLE
	          CALL KN_LS_BLEND(FLD,I_M_DEPTH_NEXT(:,LS,:),
	1           ST_M,A_LS,DCH_M)
	          CALL KN_LS_BLEND(FLD_P,I_P_DEPTH_NEXT(:,LS,:),
	1           ST_P,A_LS,DCH_P)
	          CALL KN_LS_VER(ST_M,ST_P,QM_CM,QP_CM,NB_CM,NT_CM)
	          R_LS1=MAX(QM_CM,QP_CM)
	          IF(R_LS1 .GE. 0.0_LDP .AND. R_LS1 .LT. R_LS0)THEN
	            I_M_DEPTH_NEXT(:,LS,:)=ST_M
	            I_P_DEPTH_NEXT(:,LS,:)=ST_P
	            L_LS_ACC=.TRUE.
	            IB_LS=IL_LS
	            EXIT
	          END IF
	        END DO
	        DEALLOCATE(ST_M,ST_P)
	      ELSE
	        R_LS0=-1.0_LDP
	      END IF
	    END IF
	  END IF
!
	  IF(L_LS_ACC)THEN
	    L_WRITTEN=.TRUE.
!$OMP CRITICAL (FG_LS_UPD)
	    FG_LS_HIST(IB_LS)=FG_LS_HIST(IB_LS)+1
	    FG_LS_N=FG_LS_N+1
	    FG_LS_R0=FG_LS_R0+R_LS0
	    FG_LS_R1=FG_LS_R1+R_LS1
	    FG_NC_CAP=FG_NC_CAP+1
!$OMP END CRITICAL (FG_LS_UPD)
!$OMP CRITICAL (FG_DCHG_UPD)
	    FG_RF_DCHG=MAX(FG_RF_DCHG,DCH_M,DCH_P)
!$OMP END CRITICAL (FG_DCHG_UPD)
	    IF(ALLOCATED(FG_RAY_VC))FG_RAY_VC(LS)=3
	    IF(ALLOCATED(FG_RAY_DCH))FG_RAY_DCH(LS)=
	1      MAX(DCH_M,DCH_P)
	    IF(ALLOCATED(FG_RAY_LSA))FG_RAY_LSA(LS)=A_LS
	  ELSE IF(FG_STORE_LS .AND. .NOT. L_NOPROBE .AND.
	1    R_LS0 .GE. 0.0_LDP)THEN
! LS rejection: every rung measured and none descended, so the
! store keeps its pre-refresh generation.
!$OMP CRITICAL (FG_LSR_UPD)
	    FG_LS_REJ=FG_LS_REJ+1
!$OMP END CRITICAL (FG_LSR_UPD)
	    IF(ALLOCATED(FG_RAY_VC))FG_RAY_VC(LS)=2
	    IF(ALLOCATED(FG_RAY_DCH))FG_RAY_DCH(LS)=JUMP
	    IF(ALLOCATED(FG_RAY_LSA))FG_RAY_LSA(LS)=-2.0_LDP
	  ELSE IF(FG_COMMIT_NC .GT. 0.0_LDP)THEN
        if(kn_stage_active(ls))then
          call kn_stage_field('COMMIT_CAP',ls,2,np_m,
     1      i_m_depth_next(:,ls,:),res_m,fg_commit_nc)
          call kn_stage_field('COMMIT_CAP',ls,1,np_p,
     1      i_p_depth_next(:,ls,:),res_p,fg_commit_nc)
        end if
	      IF(KN_WATCH_ON .AND. LS .EQ. KN_WATCH_LS)KN_WC_CH=1
	      IF(.NOT. L_NOPROBE)
	1    CALL WRITE_STORE_CAP(FLD,I_M_DEPTH_NEXT,DCH_M)
	      IF(KN_WATCH_ON .AND. LS .EQ. KN_WATCH_LS)KN_WC_CH=2
	      IF(.NOT. L_NOPROBE)
	1    CALL WRITE_STORE_CAP(FLD_P,I_P_DEPTH_NEXT,DCH_P)
! WP-3: a capped provisional commit still wrote the store, so the
! committed-state verify below must measure it.
	  L_WRITTEN=.NOT. L_NOPROBE
!$OMP CRITICAL (FG_CAP_UPD)
! MODE 1 ([KN_NOCP_PROBE]): the probe's WRITE_STORE_CAP above is
! suppressed, so it must not count as a production capped commit.
	      IF(.NOT. L_NOPROBE)FG_NC_CAP=FG_NC_CAP+1
!$OMP END CRITICAL (FG_CAP_UPD)
!$OMP CRITICAL (FG_DCHG_UPD)
	      FG_RF_DCHG=MAX(FG_RF_DCHG,DCH_M,DCH_P)
!$OMP END CRITICAL (FG_DCHG_UPD)
	      IF(ALLOCATED(FG_RAY_VC))FG_RAY_VC(LS)=3
	      IF(ALLOCATED(FG_RAY_DCH))FG_RAY_DCH(LS)=
	1        MAX(DCH_M,DCH_P)
	    ELSE
!$OMP CRITICAL (FG_NC_UPD)
! MODE 1 ([KN_NOCP_PROBE]): a suppressed commit must not count as
! a production non-converged reject either.
	      IF(.NOT. L_NOPROBE)FG_NC_REJ=FG_NC_REJ+1
!$OMP END CRITICAL (FG_NC_UPD)
	      IF(ALLOCATED(FG_RAY_VC))FG_RAY_VC(LS)=2
	      IF(ALLOCATED(FG_RAY_DCH))FG_RAY_DCH(LS)=JUMP
	    END IF
	  ELSE
	    IF(KN_WATCH_ON .AND. LS .EQ. KN_WATCH_LS)KN_WC_CH=1
	    IF(.NOT. L_NOPROBE)CALL WRITE_STORE(FLD,I_M_DEPTH_NEXT,DCH_M)
	    IF(KN_WATCH_ON .AND. LS .EQ. KN_WATCH_LS)KN_WC_CH=2
	    IF(.NOT. L_NOPROBE)CALL WRITE_STORE(FLD_P,I_P_DEPTH_NEXT,DCH_P)
! WP-3: certified full commit -- the store now holds this field,
! so the verify below measures the point the gate keeps.
	    L_WRITTEN=.NOT. L_NOPROBE
!
! First full commit of this ray -- the jump veto engages on the
! next refresh (seed-fill waiver, [FG_SEED_COMMIT]). A probe ray
! measures the candidate but must not mark itself seeded: the
! store keeps its pre-refresh generation either way.
!
	    IF(ALLOCATED(FG_RAY_SEEDED) .AND. .NOT. L_NOPROBE)
	1    FG_RAY_SEEDED(LS)=1
!$OMP CRITICAL (FG_DCHG_UPD)
	    FG_RF_DCHG=MAX(FG_RF_DCHG,DCH_M,DCH_P)
!$OMP END CRITICAL (FG_DCHG_UPD)
	    IF(ALLOCATED(FG_RAY_VC))FG_RAY_VC(LS)=0
	    IF(ALLOCATED(FG_RAY_DCH))FG_RAY_DCH(LS)=MAX(DCH_M,DCH_P)
	  END IF
	END IF
!
! WP-3 [KN_GATE_COMMIT_RES] (26-Nov-2026): re-measure the point
! the gate actually keeps. Both commit branches above wrote the
! store, so a certified solve can still leave a capped or
! otherwise off-fixed-point field in the slot the next refresh
! seeds from -- the solve's own best-pass residual cannot see
! that. One non-committing L_QP pass seeded from the just-written
! store returns the committed residual and bad-cell census; the
! refresh sums the per-ray slots into the maturity export.
! Vetoed/rejected rays (L_WRITTEN=F) wrote nothing, so they are
! not re-measured: their gate contribution stays the retained
! store plus FG_RF_PEND.
!
	IF(KN_GATE_COMMIT_RES .AND. L_WRITTEN)THEN
	  CALL KN_COMMIT_VER(QM_CM,QP_CM,NB_CM,NT_CM)
!$OMP CRITICAL (FG_CRES_UPD)
	  FG_RF_COMMIT_RES=MAX(FG_RF_COMMIT_RES,QM_CM,QP_CM)
!$OMP END CRITICAL (FG_CRES_UPD)
	  IF(ALLOCATED(FG_NBAD_CM_RAY))THEN
	    FG_NBAD_CM_RAY(LS)=NB_CM
	    FG_NTOT_CM_RAY(LS)=NT_CM
	  END IF
	END IF
!
! KN_NOCP_PROBE (diagnostic): every store write above was
! suppressed for the probe ray, so a would-be commit verdict
! (0) would falsely claim a write happened. Record the
! decision the chain reached in NOP_VC for the pass report,
! then mark the ray with the probe code 7. The jump veto
! value JUMP and the KN-JT records still show what the
! candidate would have faced.
!
	IF(L_NOPROBE)THEN
	  IF(ALLOCATED(FG_RAY_VC))THEN
	    NOP_VC=FG_RAY_VC(LS)
	    FG_RAY_VC(LS)=7
	  END IF
	END IF
!
! Audit dump: the committed full-ray fields for this solve (the
! sparse store only keeps compressing depths, so the conservation
! checker cannot reconstruct transport sums without these).
!
	IF(ALLOCATED(KR_DBG_FLDM) .AND. LS .EQ. KN_DBG_LS .AND.
	1    NI .LE. SIZE(KR_DBG_FLDM,1) .AND.
	2    NCF .LE. SIZE(KR_DBG_FLDM,2))THEN
	  KR_DBG_FLDM(1:NI,1:NCF)=FLD(1:NI,1:NCF)
	  KR_DBG_FLDP(1:NI,1:NCF)=FLD_P(1:NI,1:NCF)
	END IF
!
        if(kn_stage_active(ls))then
          call kn_stage_field('COMMIT_END',ls,2,np_m,
     1      i_m_depth_next(:,ls,:),res_m,0.0_ldp)
          call kn_stage_field('COMMIT_END',ls,1,np_p,
     1      i_p_depth_next(:,ls,:),res_p,0.0_ldp)
        end if
	DEALLOCATE(FLD,FLD_P)
!
800	CONTINUE
!
! A diverged ray reports a 100% residual so the maturity gate reads
! it as unconverged; NBAD/NTOT keep the last completed pass counts.
!
! W2 (17-Oct-2026): heal the ray's retained stores before the next
! refresh re-seeds from them. A diverged ray skips the store
! write, so a poisoned slot value (non-finite, or >FG_DIV_HEAL_CAP
! times the column median) would re-seed and re-diverge the next
! refresh -- the mechanism that once held GS_MAXCHG=1.0 forever.
! Zeroed slots take the seeded floor path, mirroring the MOM
! heal (mom_j_cmf_nonmono_v1.f).
!
	IF(NDIV .EQ. 1)THEN
!
! KN_NOCP_PROBE: the heal is also a store write; a diverged
! probe ray keeps its retained generation like every other
! suppressed write.
!
	  IF(.NOT. L_NOPROBE)THEN
	    CALL HEAL_STORE(I_M_DEPTH_NEXT)
	    CALL HEAL_STORE(I_P_DEPTH_NEXT)
	  END IF
	  RESID=1.0_LDP
	  NXIT=5
! Rays that jumped here over the classify point (divergence during
! the pack build or the M solve) still carry the authoritative
! status; the classify point itself also maps NDIV to this class.
! Phase 2.16: a detected invalid state (INVR set) outranks finite
! runaway -- the store heal above runs identically either way.
	  IF(INVR .NE. 0)THEN
	    ICLS=KN_CS_INV; IREA=INVR
	  ELSE
	    ICLS=KN_CS_DIV; IREA=6
	  END IF
	  IF(ALLOCATED(KN_CS_LS))KN_CS_LS(LS)=ICLS
	  IF(ALLOCATED(KN_CS_REA))KN_CS_REA(LS)=IREA
	  IF(ALLOCATED(FG_RAY_VC))FG_RAY_VC(LS)=4
	  IF(ALLOCATED(FG_RAY_DCH))FG_RAY_DCH(LS)=0.0_LDP
	ELSE
	  RESID=MAX(RES_M,RES_P)
	  IF(RES_M .GE. RES_P)THEN
	    NXIT=IXIT_M
	  ELSE
	    NXIT=IXIT_P
	  END IF
	END IF
!
! Export the worse direction's worst-cell record for the refresh
! summary; a diverged I_M keeps its own record since I_P never ran.
!
	IF(ALLOCATED(FG_RAY_WI))THEN
	  IF(RES_M .GE. RES_P)THEN
	    FG_RAY_WI(LS)=WRC_IM
	    FG_RAY_WL(LS)=WRC_LM
	    FG_RAY_WS(LS)=WRC_SM
	  ELSE
	    FG_RAY_WI(LS)=WRC_I
	    FG_RAY_WL(LS)=WRC_L
	    FG_RAY_WS(LS)=WRC_SAME
	  END IF
	END IF
	NPASS=MAX(NP_M,NP_P)
	NBAD=NB_M+NB_P
	NTOT=NT_M+NT_P
!
! Same-census clamp totals (audit C1): last-pass events of each
! direction's solve plus the commit-phase caps - the numerator the
! maturity gate divides by NTOT. The cumulative NCAP/NNEG keep the
! all-pass telemetry meaning.
!
	NCAP_LST=NCL_M+NCL_P+NCP_C
	NNG_LST=NNL_M+NNL_P
!
! W3 (17-Oct-2026): the best-pass census. For stall/cap exits the
! last pass still counts every above-tolerance cell, so the gate
! reads MIN(GS_NBAD, GS_NBAD_BLK) -- the best pass is what the
! fixed-point map actually reached.
!
	NBBLK=NB_BM+NB_BP
	NTBLK=NT_BM+NT_BP
!
! KN_CERT_DIAG (diagnostic, [KN_CERT_DIAG], default F): one
! machine-readable certification record per ray. cls is the
! authoritative six-class status, rea its reason code, dec the
! store decision actually taken (FG_RAY_VC semantics: 0 full
! commit, 1 jump veto, 2 retained NC=0, 3 capped provisional,
! 4 diverged, 7 probe). Placed after the result-arg finalisation
! so NXIT/RESID/NPASS carry committed values; under OMP each
! thread writes only its own ray.
!
	IF(KN_CERT_DIAG)THEN
	  IDEC=-9
	  IF(ALLOCATED(FG_RAY_VC))IDEC=FG_RAY_VC(LS)
!$OMP CRITICAL (KN_CS_UPD)
	  WRITE(LUER,'(A,I4,A,I2,A,I2,3(A,I3),3(A,ES11.4),
	1     2(A,ES11.4),2(A,ES10.3),3(A,I8),A,I2)')
	2    ' KN-CS ray=',LS,' cls=',ICLS,' rea=',IREA,
	3    ' ixm=',IXIT_M,' ixp=',IXIT_P,' nx=',NXIT,
	4    ' resm=',RES_M,' resp=',RES_P,' res=',RESID,
	5    ' qm=',Q_M,' qp=',Q_P,' tol=',KN_RAY_TOL_EFF,
	6    ' btol=',KN_RAY_BULK_TOL,' np=',NPASS,
	7    ' nbd=',NBAD,' nt=',NTOT,' dec=',IDEC
!$OMP END CRITICAL (KN_CS_UPD)
	END IF
!
! KN_WATCH_CELL (diagnostic): one record per solve for the armed
! ray - exit class, pass count, residual, geometry mapping and
! whichever channel captures fired. Placed after the result-arg
! finalisation above so NXIT/NPASS/RESID carry their committed
! values; the earlier placement printed the pre-finalisation
! sentinels (-1/0/0) on every ray, which read as an unsolved ray
! even when both sweeps had exited cleanly.
!
	IF(KN_WATCH_ON .AND. LS .EQ. KN_WATCH_LS)THEN
!$OMP CRITICAL(KN_WATCH_CRIT)
	  WRITE(LUER,'(A,3I6,1X,ES12.4)')
	1   ' KN_WATCH ray/ixit/npas/resid=',LS,NXIT,NPASS,RESID
	  WRITE(LUER,'(A,3I4)')
	1   '   exit ixitM/ixitP/nxit=',IXIT_M,IXIT_P,NXIT
	  WRITE(LUER,'(A,5I8)')
	1   '   geom K/LS/slot->KC/JP2=',KN_WATCH_K,KN_WATCH_LS,
	2   KN_WATCH_SLOT,COMP_DEPTH_IDX(KN_WATCH_K),
	3   J_PNT(KN_WATCH_K,KN_WATCH_LS)
	  IF(ALLOCATED(FG_RAY_VC))WRITE(LUER,'(A,I4)')
	1   '   verdict=',FG_RAY_VC(LS)
	  IF(ALLOCATED(FG_RAY_DCH))WRITE(LUER,'(A,ES12.4)')
	1   '   ray-dch=',FG_RAY_DCH(LS)
!
! Sibling-reference context for the jump veto (audit Layer C):
! FG_JUMP_MAX reads REF(LS2) with LS2 running 2..NCF against
! STORE(...,LS2-1), so the watch slot s maps to index s+1. The
! veto compares each proposed cell to this cross-ray median
! scale only on floor-dominated columns, so printing it shows
! whether the sibling reference can move the verdict at the
! watched cell.
!
	  IF(ALLOCATED(JMP_SIB_M) .AND. ALLOCATED(JMP_SIB_P) .AND.
	1   KN_WATCH_SLOT+1 .LE. KN_NCF)
	1   WRITE(LUER,'(A,2(1X,ES13.5))')
	2   '   sibref m/p@slot=',JMP_SIB_M(KN_WATCH_SLOT+1),
	3   JMP_SIB_P(KN_WATCH_SLOT+1)
	  DO I=1,2
	    IF(KN_WC_HIT(I))THEN
	      WRITE(LUER,'(A,I2,8(1X,ES13.5),2(1X,I4))')
	1     '   ch v1raw v1i v1cap v2 vmxf den dloc vpost=',I,
	2     KN_WC_V1R(I),KN_WC_V1I(I),KN_WC_V1C(I),KN_WC_V2(I),
	3     KN_WC_VMX(I),KN_WC_DEN(I),KN_WC_DLOC(I),KN_WC_VPOST(I)
	4     ,KN_WC_FL(I),KN_WC_BR(I)
	    END IF
	  END DO
!$OMP END CRITICAL(KN_WATCH_CRIT)
	  KN_WC_HIT=.FALSE.
	END IF
!
! KN_NOCP_PROBE report (diagnostic, phase 5.2): the armed ray's
! per-pass history for both directional solves. NP_M/NP_P are the
! per-direction pass counts; NPASS above is their maximum, not a
! total. Dir 1 is the INWARD=.TRUE. solve (RES_M/NP_M), dir 2 the
! INWARD=.FALSE. solve (RES_P/NP_P). RATM1=-1 marks a pass whose
! same-direction ratio guard did not run; OMG is the OMEGA_RAY
! the pass started with; CT columns count significant cells above
! KN_RAY_TOL, 1E-2, 1E-1, 1 and 10; AI/AL is the worst cell and
! AD its absolute update |VNEW-VOLD|. NOP_VC is the commit
! verdict the chain reached before the probe suppression
! (7 = probe code now stored in FG_RAY_VC). The refresh-level
! store checksum printed by FG_KNOP_REFRESH_V1 confirms the
! retained generation was not touched.
!
	IF(L_NOPROBE)THEN
	  KN_NOP_NP(1)=NP_M; KN_NOP_NP(2)=NP_P
	  KN_NOP_IX(1)=IXIT_M; KN_NOP_IX(2)=IXIT_P
	  KN_NOP_RS(1)=RES_M; KN_NOP_RS(2)=RES_P
	  WRITE(LUER,'(A,I4,A,2I4,A,2ES12.4)')
	1   '  KN-NOP ray probe-only ls=',LS,' npM,npP=',NP_M,NP_P,
	2   ' resM,resP=',RES_M,RES_P
	  WRITE(LUER,'(A,3I4,A,I4,A,ES12.4,A,ES12.4)')
	1   '    ixitM,ixitP,nxit=',IXIT_M,IXIT_P,NXIT,
	2   ' npass(max)=',NPASS,' resid=',RESID,' jump=',JUMP
	  WRITE(LUER,'(A)',advance='no')
	1   '    would-be verdict='
	  IF(NOP_VC .GE. 0)THEN
	    WRITE(LUER,'(I4)',advance='no') NOP_VC
	  ELSE
	    WRITE(LUER,'(A)',advance='no') ' n/a'
	  END IF
	  WRITE(LUER,'(A)')
	1   ' (7=probe suppressed; 0=commit 1=jump-veto 2=nc-rej 3=capped)'
	  DO J=1,2
	    WRITE(LUER,'(A,I2,A,I4,A)')
	1     '    dir',J,' passes recorded (sweep np=',KN_NOP_NP(J),'):'
	    DO JJ=1,KN_NOP_NREC(J)
	      WRITE(LUER,'(A,I4,A,4(1X,ES11.3))')
	1     '      p',JJ,' res/ad/omg/rat=',KN_NOP_RES(JJ,J),
	2     KN_NOP_AD(JJ,J),KN_NOP_OMG(JJ,J),KN_NOP_RAT(JJ,J)
	      WRITE(LUER,'(A,I4,1X,I5,A,5(1X,I8),A,L1)')
	1     '        j/L=',KN_NOP_AI(JJ,J),KN_NOP_AL(JJ,J),
	2     ' ct>tol/1e-2/1e-1/1/10=',KN_NOP_CT(JJ,J,1),
	3     KN_NOP_CT(JJ,J,2),KN_NOP_CT(JJ,J,3),KN_NOP_CT(JJ,J,4),
	4     KN_NOP_CT(JJ,J,5),' hot=',KN_NOP_HOT(JJ,J)
	      IF(J .EQ. 2 .AND. L_SEED)THEN
	        WRITE(LUER,'(A,4(1X,ES11.3))')
	1       '        dk1..4=',
	2       KN_NOP_DK(JJ,2,1),KN_NOP_DK(JJ,2,2),
	3       KN_NOP_DK(JJ,2,3),KN_NOP_DK(JJ,2,4)
	        WRITE(LUER,'(A,3(1X,ES11.3))')
	1       '        j1/j2/j3+=',
	2       KN_NOP_J3(JJ,2,1),KN_NOP_J3(JJ,2,2),
	3       KN_NOP_J3(JJ,2,3)
	        WRITE(LUER,'(A,4(1X,ES11.3))')
	1       '        ck1..4=',
	2       KN_NOP_CK(JJ,2,1),KN_NOP_CK(JJ,2,2),
	3       KN_NOP_CK(JJ,2,3),KN_NOP_CK(JJ,2,4)
	        WRITE(LUER,'(A,3(1X,ES11.3),A,2(1X,Z16.16))')
	1       '        sgn/w0a/w0r=',
	2       KN_NOP_SGN(JJ,2),KN_NOP_W0(JJ,2,1),
	3       KN_NOP_W0(JJ,2,2),' fp1/fp5=',
	4       KN_NOP_FP(JJ,2,1),KN_NOP_FP(JJ,2,5)
	        WRITE(LUER,'(A,4(1X,ES11.3),A,2(1X,ES11.3))')
	1       '        shC a/j1..3+=',
	2       KN_NOP_SH(JJ,2,1),KN_NOP_SH(JJ,2,2),
	3       KN_NOP_SH(JJ,2,3),KN_NOP_SH(JJ,2,4),
	4       ' nm/nr=',KN_NOP_SH(JJ,2,9),KN_NOP_SH(JJ,2,10)
	        WRITE(LUER,'(A,4(1X,ES11.3),A,I4,1X,I5,A,2(1X,ES11.3))')
	1       '        shO a/j1..3+=',KN_NOP_SH(JJ,2,13),
	2       KN_NOP_SH(JJ,2,14),KN_NOP_SH(JJ,2,15),
	3       KN_NOP_SH(JJ,2,16),' @j,l=',INT(KN_NOP_SH(JJ,2,17)),
	4       INT(KN_NOP_SH(JJ,2,18)),' nm/nr=',
	5       KN_NOP_SH(JJ,2,21),KN_NOP_SH(JJ,2,22)
	        WRITE(LUER,'(A,4(1X,ES11.3),A,I4,1X,I5,A,2(1X,ES11.3))')
	1       '        shF a/j1..3+=',KN_NOP_SH(JJ,2,25),
	2       KN_NOP_SH(JJ,2,26),KN_NOP_SH(JJ,2,27),
	3       KN_NOP_SH(JJ,2,28),' @j,l=',INT(KN_NOP_SH(JJ,2,29)),
	4       INT(KN_NOP_SH(JJ,2,30)),' nm/nr=',
	5       KN_NOP_SH(JJ,2,33),KN_NOP_SH(JJ,2,34)
	      END IF
	    END DO
	  END DO
	  IF(KN_NOP_OVF)WRITE(LUER,'(A)')
	1   '    KN-NOP WARNING: pass count exceeded telemetry cap'
	END IF
!
900	CONTINUE
	NP2=NP2_CNT
	IF(ALLOCATED(CHI_L))THEN
	  DEALLOCATE(CHI_L,ETA_L,DCHR_L,Q_L,SR_L,SP_L,S_L,DS_L,
	1    DTAU_L,A0L,A1L,A2L,A3L,A4L,EEL,E0L,E1L,E2L,E3L,
	2    IKC1,IKC2,JPR1,JPR2,WINX,T1V,IGRD,IM_NI,RES_FREQ)
	END IF
	IF(ALLOCATED(PK_DTAU))DEALLOCATE(PK_DTAU)
	IF(ALLOCATED(PK_A0))DEALLOCATE(PK_A0)
	IF(ALLOCATED(PK_A1))DEALLOCATE(PK_A1)
	IF(ALLOCATED(PK_A2))DEALLOCATE(PK_A2)
	IF(ALLOCATED(PK_A3))DEALLOCATE(PK_A3)
	IF(ALLOCATED(PK_A4))DEALLOCATE(PK_A4)
	IF(ALLOCATED(PK_SR))DEALLOCATE(PK_SR)
	IF(ALLOCATED(PK_Q))DEALLOCATE(PK_Q)
	IF(ALLOCATED(PK_ETANI))DEALLOCATE(PK_ETANI)
	IF(ALLOCATED(PK_CHINI))DEALLOCATE(PK_CHINI)
	IF(ALLOCATED(SPW))DEALLOCATE(SPW)
	IF(ALLOCATED(FLD))DEALLOCATE(FLD)
	RETURN
!
	CONTAINS
!
! ----------------------------------------------------------------
! BID_PUSH (diagnostic, [KN_BADID]): append one bad cell's packed
! identity to this (ray,channel) list. Called only from the census
! sites beside the NBAD_CUR increments, under .NOT. L_QP, so the
! list always holds the CURRENT pass's above-tolerance cells of
! the current directional solve -- matching what NBAD counts.
! ICH: 1 = INWARD (M channel), 2 = outward (P). The list grows
! on demand up to KN_BADID_CAP; growth or allocation failure
! marks the channel N=-1 (partial census) and the solve proceeds
! untouched. Runs only on the thread owning ray LS.
! ----------------------------------------------------------------
	SUBROUTINE BID_PUSH(IPT,LF,INW)
	INTEGER IPT,LF
	LOGICAL INW
	INTEGER ICH,IST
	INTEGER*8 NWL,IDP
	INTEGER*8, ALLOCATABLE :: TMP(:)
	IF(.NOT. KN_BADID_ON)RETURN
	IF(.NOT. ALLOCATED(KN_BADRAY))RETURN
	IF(IPT .LT. 1 .OR. IPT .GT. 4096 .OR.
	1   LF .LT. 1 .OR. LF .GT. 2097151)RETURN
	ICH=MERGE(1,2,INW)
	IF(KN_BADRAY(LS,ICH)%N .LT. 0_8)RETURN
	IF(.NOT. ALLOCATED(KN_BADRAY(LS,ICH)%V))THEN
	  ALLOCATE(KN_BADRAY(LS,ICH)%V(4096),STAT=IST)
	  IF(IST .NE. 0)THEN
	    KN_BADRAY(LS,ICH)%N=-1_8
	    RETURN
	  END IF
	ELSE IF(KN_BADRAY(LS,ICH)%N .GE.
	1    SIZE(KN_BADRAY(LS,ICH)%V))THEN
	  NWL=MIN(2_8*INT(SIZE(KN_BADRAY(LS,ICH)%V),8),KN_BADID_CAP)
	  IF(NWL .LE. SIZE(KN_BADRAY(LS,ICH)%V))THEN
	    KN_BADRAY(LS,ICH)%N=-1_8
	    RETURN
	  END IF
	  ALLOCATE(TMP(NWL),STAT=IST)
	  IF(IST .NE. 0)THEN
	    KN_BADRAY(LS,ICH)%N=-1_8
	    RETURN
	  END IF
	  TMP(1:KN_BADRAY(LS,ICH)%N)=
	1   KN_BADRAY(LS,ICH)%V(1:KN_BADRAY(LS,ICH)%N)
	  CALL MOVE_ALLOC(TMP,KN_BADRAY(LS,ICH)%V)
	END IF
	IF(KN_BADRAY(LS,ICH)%N .GE. KN_BADID_CAP)THEN
	  KN_BADRAY(LS,ICH)%N=-1_8
	  RETURN
	END IF
!
! Fixed-stride packing keeps the id deterministic across refreshes
! on a fixed ray/frequency grid: ray stride 2^34, frequency stride
! 2^13 (bounds above), point stride 2, channel in the low bit
! (0 = inward/M, 1 = outward/P).
!
	IDP=(LS-1_8)*17179869184_8+(LF-1_8)*8192_8+
	1   (IPT-1_8)*2_8+(ICH-1_8)
	KN_BADRAY(LS,ICH)%N=KN_BADRAY(LS,ICH)%N+1_8
	KN_BADRAY(LS,ICH)%V(KN_BADRAY(LS,ICH)%N)=IDP
	RETURN
	END SUBROUTINE BID_PUSH
!
! ----------------------------------------------------------------
! Warm-start the per-ray field from the lagged depth store. The
! in-sweep store layout is shifted: slot s holds frequency s+1
! (FREQ_IDX_ITER is 0 during the first frequency's call), while FLD
! is indexed by true frequency l. FLD(,1) has no stored counter-
! part and stays zero.
! ----------------------------------------------------------------
	SUBROUTINE SEED_FLD(FLD,STORE)
	REAL(KIND=LDP) FLD(NI,NCF)
	REAL(KIND=LDP) STORE(:,:,:)
	INTEGER KS,LS2,JP2
	DO KS=1,KN_ND
	  IF(COMP_DEPTH_IDX(KS) .GE. 1)THEN
	    JP2=J_PNT(KS,LS)
	    IF(JP2 .GE. 1 .AND. JP2 .LE. NI)THEN
	      DO LS2=2,NCF
	        FLD(JP2,LS2)=STORE(COMP_DEPTH_IDX(KS),LS,LS2-1)
	      END DO
	    END IF
	  END IF
	END DO
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_RDUMP_LS/LS2 (diagnostic, phase 2.22): write a replay deck
! for the named ray to KNRDUMP_L<LS>_r<KN_DIAG_REFRESH>.bin. PHASE=1
! (pre-P-sweep) serializes every module input KNOP_RAY_SOLVE_V1
! consumes: ray geometry, GAM profile, captured CHI/ETA cubics,
! frequency tables, boundary constants, both store columns and
! the seeded P field -- the offline driver pokes them into the
! same module globals and calls the production solve unchanged,
! so the replay runs the exact ordered march (and the whole
! controller) rather than a reimplementation. PHASE=2 appends
! the production outcome (RES_P/IXIT_P/NP_P/OMEGA_RAY, final
! iterate) as the verification record. Flag bits record which
! optional branches ran. Read-only; nothing feeds back into
! the solve.
! ----------------------------------------------------------------
	SUBROUTINE KN_RAY_DUMP(PHASE)
	USE ITER_LEDGER_MOD, ONLY: LEDG_N_RF
	INTEGER PHASE
	CHARACTER(LEN=42) FN
	INTEGER U,JJ,KK,IOS_D,IMETH_D,FBITS_D
!
	WRITE(FN,'(A,I3.3,A,I0,A)')'KNRDUMP_L',LS,'_r',
	1   KN_DIAG_REFRESH,'.bin'
	OPEN(NEWUNIT=U,FILE=FN,FORM='UNFORMATTED',STATUS='UNKNOWN',
	1   POSITION='APPEND',IOSTAT=IOS_D)
	IF(IOS_D .NE. 0)THEN
	  WRITE(LUER,'(A,I5)')'  KNRDUMP: open failed, ray',LS
	  RETURN
	END IF
	IF(PHASE .EQ. 1)THEN
	  IMETH_D=0
	  IF(KN_INNER_METH .EQ. 'DIFFUSION')IMETH_D=1
	  IF(KN_INNER_METH .EQ. 'ZERO_FLUX')IMETH_D=2
	  IF(KN_INNER_METH .EQ. 'PNT_SRCE')IMETH_D=3
	  FBITS_D=0
	  IF(FG_FREQ_MATCH)FBITS_D=IBSET(FBITS_D,0)
	  IF(FG_ORD_P2DAMP)FBITS_D=IBSET(FBITS_D,1)
	  IF(FG_ORD_SWEEP)FBITS_D=IBSET(FBITS_D,2)
	  IF(FG_ORD_AITKEN)FBITS_D=IBSET(FBITS_D,3)
	  IF(FG_ORD_AA)FBITS_D=IBSET(FBITS_D,4)
	  IF(L_NOPROBE)FBITS_D=IBSET(FBITS_D,5)
	  IF(FG_BULK_CONTR)FBITS_D=IBSET(FBITS_D,6)
	  IF(FG_ADAPT_OMEGA_V2)FBITS_D=IBSET(FBITS_D,7)
	  IF(FG_PLATEAU_DET)FBITS_D=IBSET(FBITS_D,8)
	  IF(ALLOCATED(KN_CHI_EXT))FBITS_D=IBSET(FBITS_D,9)
	  IF(FG_SEED_COMMIT)FBITS_D=IBSET(FBITS_D,10)
	  IF(ALLOCATED(FG_RAY_SEEDED))THEN
	    IF(FG_RAY_SEEDED(LS) .NE. 0)FBITS_D=IBSET(FBITS_D,11)
	  END IF
	  IF(KN_Q_RESID)FBITS_D=IBSET(FBITS_D,12)
	  IF(KN_CERT_CONV)FBITS_D=IBSET(FBITS_D,13)
	  IF(ALLOCATED(JMP_SIB_M) .AND. ALLOCATED(JMP_SIB_P))
	1   FBITS_D=IBSET(FBITS_D,14)
	  WRITE(U)20261123,LS,NI,KN_ND,KN_ND_EXT,NCF,KN_NC,N_COMP,
	1     ND_ADD,NC_PNT_SRCE_L,IMETH_D,KN_RAY_MAXPASS,KN_CONT_NP,
	2     FBITS_D,KN_NP
	  WRITE(U)KN_RAY_TOL_EFF,KN_RAY_BULK_TOL,KN_RAY_OMEGA,
	1     KN_RAY_STALL,NONMONO_INEXT_CAP,FG_COMMIT_NC,
	2     FG_COMMIT_JUMP,FG_DIV_HEAL_CAP,INEXT_RELAX,
	3     REAL(FG_ORD_P2N,LDP),REAL(FG_ORD_P2REL,LDP),
	4     REAL(KN_RAY_HOTPASSES,LDP),REAL(KN_HOT_TOTAL_PASSES,LDP)
	  WRITE(U)KN_INNER_METH
	  WRITE(U)R_EXT(1:KN_ND_EXT)
	  WRITE(U)LOG_R_EXT(1:KN_ND_EXT)
	  WRITE(U)KN_R(1:KN_ND)
	  WRITE(U)KN_P(LS)
	  WRITE(U)Z(1:NI,LS)
	  WRITE(U)R_RAY(1:NI,LS)
	  WRITE(U)RAY_PNT(1:NI,LS)
	  WRITE(U)J_PNT(1:KN_ND,LS)
	  WRITE(U)COMP_DEPTH_IDX(1:KN_ND)
	  WRITE(U)GAM(1:NI,LS)
	  WRITE(U)GAM_MAG(1:NI,LS)
	  WRITE(U)dGAMdR(1:NI,LS)
	  WRITE(U)KN_CHI_COEF(1:KN_ND_EXT,1:4,1:NCF)
	  WRITE(U)KN_ETA_COEF(1:KN_ND_EXT,1:4,1:NCF)
	  IF(ALLOCATED(KN_CHI_EXT))WRITE(U)KN_CHI_EXT(1:KN_ND_EXT,1:NCF)
	  IF(ALLOCATED(KN_ETA_EXT))WRITE(U)KN_ETA_EXT(1:KN_ND_EXT,1:NCF)
	  WRITE(U)KN_FREQ(1:NCF)
	  WRITE(U)KN_DLN_P(1:NCF)
	  WRITE(U)KN_DLN_N(1:NCF)
	  WRITE(U)KN_IC(1:NCF)
	  WRITE(U)KN_DBB(1:NCF)
	  WRITE(U)FLD(1:NI,1:NCF)
	  WRITE(U)((I_M_DEPTH_NEXT(JJ,LS,KK),JJ=1,N_COMP),
	1     KK=1,NCF-1)
	  WRITE(U)((I_P_DEPTH_NEXT(JJ,LS,KK),JJ=1,N_COMP),
	1     KK=1,NCF-1)
	  IF(ALLOCATED(JMP_SIB_M))WRITE(U)JMP_SIB_M(1:NCF)
	  IF(ALLOCATED(JMP_SIB_P))WRITE(U)JMP_SIB_P(1:NCF)
	  WRITE(U)FLD_P(1:NI,1:NCF)
	ELSE
	  WRITE(U)RES_P,NP_P,IXIT_P,OMEGA_RAY
	  WRITE(U)FLD_P(1:NI,1:NCF)
	END IF
	CLOSE(U)
	RETURN
	END
!
! Phase 2.27 (diagnostic, observational only): per-pass applied
! OMEGA_RAY history for the KN_RDUMP_LS* armed rays. Production
! adaptive relaxation evolves inside the sweep from the residual
! sequence; the v2 deck stores only the terminal value, so a replay
! cannot recover the pass-by-pass schedule the production solve
! actually applied. This sidecar text dump records (pass, channel,
! omega-used, omega-after, RES, same-direction ratio, osc counter)
! at the point the controller consumed them. Writes go to
! KNOMG_L<LS>.txt, appended per refresh; no solver state changes.
!
	SUBROUTINE KN_OMG_DUMP(LS,IDIR,NPO,OMG_USE,OMG_NEW,
	1   RES_D,RATIO_D,NOSC_D)
	USE ITER_LEDGER_MOD, ONLY: LEDG_N_RF
	INTEGER LS,IDIR,NPO,NOSC_D
	REAL(KIND=LDP) OMG_USE,OMG_NEW,RES_D,RATIO_D
	CHARACTER(LEN=42) FN
	INTEGER U,IOS_D
!
	WRITE(FN,'(A,I3.3,A)')'KNOMG_L',LS,'.txt'
	OPEN(NEWUNIT=U,FILE=FN,FORM='FORMATTED',STATUS='UNKNOWN',
	1   POSITION='APPEND',IOSTAT=IOS_D)
	IF(IOS_D .NE. 0)RETURN
	WRITE(U,'(I0,1X,I3,1X,I4,1X,I2,4(1X,ES26.17E3),1X,I3)')
	1   KN_DIAG_REFRESH,LS,NPO,IDIR,OMG_USE,OMG_NEW,RES_D,RATIO_D,NOSC_D
	CLOSE(U)
	RETURN
	END
!
! ----------------------------------------------------------------
! Alternating-direction fixed-point iteration on the coupled field.
! Odd passes ascend in frequency (fresh upwind for expanding cells),
! even passes descend (fresh upwind for compressing cells). A ray
! with no usable compressing slots is exact after the first pass.
! ----------------------------------------------------------------
	SUBROUTINE SWEEP_FLD(FLD,INWARD,RES,NPO,NB_O,NT_O,IXIT,
	1   NB_B,NT_B,L_QP)
	REAL(KIND=LDP) FLD(NI,NCF),RES
	LOGICAL INWARD,L_QP
	INTEGER NPO,LB,LE,LDI,IXIT
	INTEGER*8 NB_O,NT_O,NB_B,NT_B
	INTEGER NSTALL,NPLAT(2)
	REAL(KIND=LDP) BEST_RES
	INTEGER*8 BEST_NB,BEST_NT
	REAL(KIND=LDP) RATIO_PV(2)
! RHO_WIN/RHO_SRT: ring of post-transient same-direction residual
! ratios for this field solve, and a sort copy for the exported
! median. FG_KNOP_REFRESH_V1 medians these per-ray samples for the
! INEXT_RELAX spectral-radius estimate (audit A1): every element is
! a same-map, same-direction contraction sample, unlike the old
! KN_RES_PASS max-envelope whose successive slots compared different
! rays. Only ratios whose baseline pass cleared the seed transient
! (NPO>=5, the same floor the damping branch uses) enter.
	REAL(KIND=LDP) RHO_WIN(6),RHO_SRT(6),TW
	INTEGER NRHO,JW,KW,NP_EFF
	LOGICAL ASC,HOTMODE,L_PLAT,L_CONT,L_CONT_READY
! OMG_USED: applied relaxation for the KNOMG armed-ray history
! (phase 2.27, diagnostic only).
	REAL(KIND=LDP) OMG_USED
	NPO=0
	NSTALL=0
	NPLAT(1)=0; NPLAT(2)=0
	L_PLAT=.FALSE.
	IXIT=-1
	CLEAN_EXIT=.FALSE.
	DIVERGED=.FALSE.
	HOTMODE=.FALSE.
	RES=1.0E+30_LDP
	RES_PREV(1)=0.0_LDP; RES_PREV(2)=0.0_LDP
	RATIO_PV(1)=0.0_LDP; RATIO_PV(2)=0.0_LDP
	RATIO_OM=0.0_LDP
	NOP_RAT_FRESH=.FALSE.
	RHO_WIN=0.0_LDP
	WRC_I=0; WRC_L=0; WRC_PI=0; WRC_PL=0; WRC_SAME=0
	WRC_ADEL=0.0_LDP
!
! SGN_PRV/NOSC_FL are host variables: without this reset the first
! pass of the I_P sweep compares its sign against the I_M sweep's
! last accumulator, scoring a spurious flip and damping OMEGA_RAY
! on stale state (SWEEP_FLD_ORD already resets KN_SGN_PREV/NOSC at
! its own head).
!
	SGN_ACC=0.0_LDP; SGN_PRV=0.0_LDP; NOSC_FL=0
	OMEGA_RAY=KN_RAY_OMEGA
	BEST_RES=HUGE(RES)
	BEST_NB=0_8; BEST_NT=0_8
!
! KN_CONT_NP (diagnostic): single-refresh continuation on the
! probe P solve -- the stall and cap exits stay closed until
! NPO reaches KN_CONT_NP so every solve-local history (omega,
! sign state, ring, AA) persists uninterrupted. Off in
! production and on the M sweep.
!
	L_CONT=L_SEED .AND. KN_CONT_NP .GT. 0 .AND. .NOT. INWARD
	NP_EFF=MAX(KN_RAY_MAXPASS,MERGE(KN_CONT_NP,0,L_CONT))
	DO
	  NPO=NPO+1
!
! KN_NOCP_PROBE (diagnostic): snapshot the relaxation the pass is
! about to use; the pass-end damping rewrites OMEGA_RAY before
! NOP_PASS runs, so the used value must be taken here.
!
	  IF(L_NOPROBE)NOP_OMG_SNAP=OMEGA_RAY
	  IF(LS .EQ. KN_RDUMP_LS .OR. LS .EQ. KN_RDUMP_LS2 .OR.
	1     LS .EQ. KN_RDUMP_LS3)OMG_USED=OMEGA_RAY
!
! W7 (17-Oct-2026): hot-pass extension. When a stall or cap exit
! fires with residual left only inside a contiguous hot-frequency
! run, the sweep continues restricted to that window for up to
! KN_RAY_HOTPASSES extra passes; KN_HOT_SPENT bounds the
! refresh-wide spend.
!
	  IF(HOTMODE)THEN
	    NHOT=NHOT+1
!$OMP CRITICAL (KN_HOT_SPD)
	    KN_HOT_SPENT=KN_HOT_SPENT+1
	    L_HOT_OVER=KN_HOT_SPENT .GT. KN_HOT_TOTAL_PASSES
!$OMP END CRITICAL (KN_HOT_SPD)
	    IF(NHOT .GT. KN_RAY_HOTPASSES .OR. L_HOT_OVER)THEN
	      IXIT=4
	      EXIT
	    END IF
	  END IF
! WP-2 mode 2: the first-pass direction is seeded by LST_ASC
! instead of hardwiring ascending. On a uniform-compressing ray
! the L+NFM donor column is then already marched when the
! compressing rows read it, which is the freshness contract the
! ordered march was built for. Mode 1 keeps LST_ASC=T and the
! pass sequence is unchanged.
!
	  ASC=((MOD(NPO,2) .EQ. 1) .EQV. LST_ASC)
	  L_PASS_ASC=ASC
	  RES=0.0_LDP
	  RES_FREQ(1:NCF)=0.0_LDP
	  NBAD_CUR=0; NTOT_CUR=0
	  NCP_P=0_8; NNG_P=0_8
	  SGN_ACC=0.0_LDP
	  FR_TOT=0.0_LDP; FR_ST=0.0_LDP
!
! Identity list resets with the census it mirrors: the list always
! holds the current pass's bad cells, so at solve end it is the
! last-pass census NB_O describes. Verify passes (L_QP) never
! touch it.
!
	  IF(.NOT. L_QP .AND. KN_BADID_ON .AND.
	1    ALLOCATED(KN_BADRAY))
	2    KN_BADRAY(LS,MERGE(1,2,INWARD))%N=0_8
	  IF(ASC)THEN
	    LB=1; LE=NCF; LDI=1
	  ELSE
	    LB=NCF; LE=1; LDI=-1
	  END IF
	  DO L=LB,LE,LDI
	    IF(HOTMODE .AND. (L .LT. W_LO .OR. L .GT. W_HI))CYCLE
	    IF(HAVE_PACK)THEN
!
! Replay the pass-invariant coefficients built once per ray (same
! values BUILD_FREQ would compute; see the pack build above).
! ETA_L/CHI_L are needed at NI only, for the DIFFUSION inner
! boundary in MARCH.
!
	      DTAU_L(1:NI)=PK_DTAU(1:NI,L)
	      A0L(1:NI)=PK_A0(1:NI,L)
	      A1L(1:NI)=PK_A1(1:NI,L)
	      A2L(1:NI)=PK_A2(1:NI,L)
	      A3L(1:NI)=PK_A3(1:NI,L)
	      A4L(1:NI)=PK_A4(1:NI,L)
	      SR_L(1:NI)=PK_SR(1:NI,L)
	      Q_L(1:NI)=PK_Q(1:NI,L)
	      ETA_L(NI)=PK_ETANI(L)
	      CHI_L(NI)=PK_CHINI(L)
	    ELSE
	      CALL BUILD_FREQ(L)
!
! A non-finite coefficient build flags DIVERGED inside BUILD_FREQ --
! stop this frequency loop at once so MARCH never consumes a repaired
! operator; the exit below hands the ray the diverged-ray treatment.
!
	      IF(DIVERGED)EXIT
	    END IF
	    CALL MATCH_FREQ(L)
	    CALL SRC_PRIME(FLD,L)
!
! Audit dump: S' as applied to this direction's march on this pass.
! The last pass's values are the ones the committed field was built
! against; the ordered path builds SPV per row instead and is not
! covered here.
!
	    IF(ALLOCATED(KR_DBG_CHIH) .AND. LS .EQ. KN_DBG_LS .AND.
	1      NI .LE. SIZE(KR_DBG_CHIH,1) .AND.
	2      L .LE. SIZE(KR_DBG_CHIH,2))THEN
	      IF(INWARD)THEN
	        KR_DBG_SPM(1:NI,L)=SP_L(1:NI)
	      ELSE
	        KR_DBG_SPP(1:NI,L)=SP_L(1:NI)
	      END IF
	    END IF
	    CALL SLOPES()
	    CALL MARCH(FLD,L,INWARD,RES,L_QP)
	  END DO
	  IF(DIVERGED)THEN
	    IXIT=5
	    EXIT
	  END IF
	  NB_O=NBAD_CUR; NT_O=NTOT_CUR
!
! WP-2 fresh census: store this pass's stale share of the |Q|
! donor weight the pass read. SRC_PRIME accumulated FR_TOT/FR_ST
! along the way; the ratio is what the pass genuinely read
! cross-frequency before it was updated. -1 marks a pass that
! never ran.
!
	  IF(FG_FRESH_DIAG .AND. ALLOCATED(KN_FRESH_FR) .AND.
	1    NPO .LE. SIZE(KN_FRESH_FR,1))THEN
	    KN_FRESH_FR(NPO,MERGE(1,2,INWARD),LS)=
	1      FR_ST/MAX(FR_TOT,1.0E-30_LDP)
	    WRITE(LUER,'(A,I4,A,I2,A,I4,A,ES11.4)')
	1      '    fresh r=',LS,' d=',MERGE(1,2,INWARD),' p=',NPO,
	2      ' stale=',KN_FRESH_FR(NPO,MERGE(1,2,INWARD),LS)
	  END IF
!
! Divergence containment: a non-finite residual, or a same-direction
! blow-up (RES more than 1e3 above the best pass so far, checked once
! two passes have completed), means the iteration is diverging. Exit
! at once: the caller skips the write-back, so the runaway field never
! reaches the store. No FLD copy is kept (NI*NCF*8 B per thread).
!
! Phase 2.16 split: a non-finite or negative residual is an
! INVALID state (INVR=3) -- the pass produced a broken norm, not
! a measured contraction. A finite same-direction blow-up stays
! plain DIVERGENCE. Both still abort the sweep via DIVERGED.
!
	  IF(RES .NE. RES .OR. .NOT.(ABS(RES) .LE. HUGE(RES)) .OR.
	1     RES .LT. 0.0_LDP)THEN
	    INVR=3
	    DIVERGED=.TRUE.
	    IXIT=5
	    EXIT
	  END IF
	  IF(NPO .GE. 3 .AND. RES .GT. 1.0E+3_LDP*BEST_RES)THEN
	    DIVERGED=.TRUE.
	    IXIT=5
	    EXIT
	  END IF
!
! KN_Q_RESID verify pass (diagnostic): L_QP requests exactly one
! map application. Exit here with the completed first-pass
! residual so the caller measures ||T(FLD)-FLD|| on a scratch
! field; placing the exit before KN_RES_PASS/RHO_WIN keeps the
! verify out of the production solve's telemetry.
!
	  IF(L_QP)THEN
	    IXIT=9
	    EXIT
	  END IF
!
! KN_RES_PASS feeds the INEXT_RELAX spectral-radius estimate; a
! diverging pass's residual must not enter it (audit A3). With a NaN
! RES the MAX above was implementation-defined before this move.
!
	  IF(ALLOCATED(KN_RES_PASS) .AND. .NOT. HOTMODE)THEN
	    IF(NPO .LE. SIZE(KN_RES_PASS))THEN
!$OMP CRITICAL (KN_RES_UPD)
	      KN_RES_PASS(NPO)=MAX(KN_RES_PASS(NPO),RES)
!$OMP END CRITICAL (KN_RES_UPD)
	    END IF
	  END IF
!
! W3 (17-Oct-2026): best-pass census. The stall/cap exits below
! carry NB_O/NT_O from the last pass; the gate reads
! MIN(GS_NBAD, GS_NBAD_BLK), so track the census of the pass the
! map actually reached.
!
	  IF(RES .LT. BEST_RES)THEN
	    BEST_RES=RES
	    BEST_NB=NBAD_CUR
	    BEST_NT=NTOT_CUR
	  END IF
!
! Adaptive relaxation keyed on the SAME-DIRECTION residual history
! (pass N vs N-2): alternating-direction sweeps interleave a
! compressing-upwind pass with an expanding-upwind pass, so the raw
! pass-to-pass sequence can ooth even while each direction
! converges geometrically. OMEGA_RAY must never exceed 1 here:
! MARCH applies it inside the spatial short-characteristics
! recurrence, where each cell relaxes from the just-relaxed upwind
! value, so an omega>1 error amplification compounds per cell along
! the ray. Knop Paper II uses plain GS/Jacobi -- no over-relaxation.
! Same-direction growth signals an oscillatory (-1-eigenvalue) cycle
! -> damp; fast contraction lets omega recover toward 1 only.
!
	  IDIR=1
	  IF(.NOT. ASC)IDIR=2
	  IF(RES_PREV(IDIR) .GT. 0.0_LDP)THEN
	    RATIO_OM=RES/RES_PREV(IDIR)
	    NOP_RAT_FRESH=.TRUE.
!
! Same-direction, same-map contraction sample for the refresh-level
! estimator (audit A1). The NPO>=5 floor keeps the seed transient
! out; hot-mode passes run a window-restricted map whose ratio does
! not measure the full march, and an infinite ratio can precede the
! divergence trip, so guard it the same way the census guards RES.
!
	    IF(NPO .GE. 5 .AND. .NOT. HOTMODE .AND.
	1     ABS(RATIO_OM) .LE. HUGE(RATIO_OM))THEN
	      RHO_WIN(1:5)=RHO_WIN(2:6)
	      RHO_WIN(6)=RATIO_OM
	    END IF
!
! edited 14-Oct-2026: suppress damping while the
! same-direction baseline (pass NPO-2) is still inside the
! warm-start seed transient (passes 1-2). A transient baseline
! reads a spurious growth ratio and can drive OMEGA_RAY to the
! 0.45 floor on seeding artifacts alone, over-damping the ray for
! the whole refresh. Recovery toward 1 is left unfloored: it only
! undoes earlier damping.
!
	    IF(RATIO_OM .GT. 1.05_LDP .AND. NPO .GE. 5)THEN
	      OMEGA_RAY=MAX(0.45_LDP,OMEGA_RAY*0.7_LDP)
	    ELSE IF(RATIO_OM .LT. 0.5_LDP)THEN
	      OMEGA_RAY=MIN(1.0_LDP,OMEGA_RAY*1.15_LDP)
	    END IF
!
! W6 (17-Oct-2026): sign-flip damping ported from SWEEP_FLD_ORD --
! on a period-2 limit cycle (lambda ~ -1) the signed per-cell
! update sum flips every pass; two consecutive flips damp
! OMEGA_RAY. Marginal contraction (lambda ~ +0.99) keeps its
! sign and is left to the stall exits.
!
	    IF(SGN_PRV .NE. 0.0_LDP .AND.
	1     SGN_ACC*SGN_PRV .LT. 0.0_LDP)THEN
	      NOSC_FL=NOSC_FL+1
	    ELSE
	      NOSC_FL=0
	    END IF
	    SGN_PRV=SGN_ACC
	    IF(NOSC_FL .GE. 2 .AND. NPO .GE. 5 .AND.
	1     OMEGA_RAY .GT. 0.45_LDP)THEN
	      OMEGA_RAY=MAX(0.45_LDP,OMEGA_RAY*0.7_LDP)
	    END IF
!
! Stall detection: count consecutive same-direction comparisons with
! residual ratio above KN_RAY_STALL (VADAT, default 0.98 = <2%
! improvement). The lagged field is rebuilt from fresh opacities
! every great iteration, so polishing a slowly-contracting fixed
! point buys little -- NSTALL>=2 (four straight passes of
! stagnation) exits below once past the initial transient (NPO>=8).
! The 0.98 default keeps rays contracting at >=2%/pass alive; at
! 0.90 those rays held nearly all unconverged cells on this model.
!
	    IF(NPO .GE. 8)THEN
	      IF(RATIO_OM .GT. KN_RAY_STALL)THEN
	        NSTALL=NSTALL+1
	      ELSE
	        NSTALL=0
	      END IF
!
! W6 (17-Oct-2026, [FG_PLATEAU_DET], default T): two additions to
! the same-direction-only stall. (a) Plateau: three consecutive
! same-direction ratios in [0.95,1.05] -- flat, not contracting.
! (b) Combined-direction thrash: MAX ratio >0.98 AND the previous
! same-direction ratio >0.95 -- both directions stagnate, so the
! ray cannot polish out; exiting at pass ~10 lets W3 count the
! best pass instead of riding KN_RAY_MAXPASS.
!
	      IF(FG_PLATEAU_DET)THEN
	        IF(ABS(RATIO_OM-1.0_LDP) .LT. 0.05_LDP)THEN
	          NPLAT(IDIR)=NPLAT(IDIR)+1
	        ELSE
	          NPLAT(IDIR)=0
	        END IF
	        IF(NPLAT(IDIR) .GE. 3)THEN
	          NSTALL=MAX(NSTALL,2)
	          L_PLAT=.TRUE.
	        END IF
	        IF(RATIO_OM .GT. 0.98_LDP .AND.
	1         RATIO_PV(IDIR) .GT. 0.95_LDP)NSTALL=MAX(NSTALL,2)
	      END IF
	      RATIO_PV(IDIR)=RATIO_OM
	    END IF
	  END IF
	  RES_PREV(IDIR)=RES
	  IF(LS .EQ. KN_RDUMP_LS .OR. LS .EQ. KN_RDUMP_LS2 .OR.
	1     LS .EQ. KN_RDUMP_LS3)CALL KN_OMG_DUMP(LS,IDIR,NPO,
	2     OMG_USED,OMEGA_RAY,RES,RATIO_OM,NOSC_FL)
!
! Worst-cell persistence: if the same (depth,freq) cell held the
! pass max last pass too, one unstable mode dominates; a moving max
! means the residual is being reset by different cells each pass.
!
	  IF(WRC_I .EQ. WRC_PI .AND. WRC_L .EQ. WRC_PL .AND.
	1    WRC_I .GT. 0)THEN
	    WRC_SAME=WRC_SAME+1
	  ELSE
	    WRC_SAME=1
	  END IF
	  WRC_PI=WRC_I; WRC_PL=WRC_L
!
! KN_NOCP_PROBE (diagnostic, phase 5.2): record this completed
! pass before the exit tests. Phase 5.3R removed the forced-clean
! .NOT. HAS_CP shortcut that used to sit here: it overwrote the
! measured pass residual with RES=0/RES_FREQ=0 and exited with
! IXIT=0 after one pass, so a ray whose ordered march still moved
! (the lagged C-corner of Paper II Eqs 31-32 keeps a genuine
! cross-pass dependency even with no compressing cells) was
! committed as converged. Probe and ordinary rays now share the
! same measured exits below; L_NOPROBE only records telemetry and
! suppresses store writes.
!
	  IF(L_NOPROBE)CALL NOP_PASS(NPO,RES,INWARD,HOTMODE,FLD,L_QP)
!
! L_CONT_READY: convergence exits stay closed until the requested
! KN_CONT_NP uninterrupted passes have run -- continuation is a
! MINIMUM, not a best-effort window. Safety exits (DIVERGED,
! non-finite, alloc, boundary) are deliberately untouched.
!
	  L_CONT_READY=.NOT. L_CONT .OR. NPO .GE. KN_CONT_NP
	  IF(RES .LT. KN_RAY_TOL_EFF .AND. L_CONT_READY)THEN
	    CLEAN_EXIT=.TRUE.
	    IXIT=1
	    EXIT
	  END IF
!
! Bulk exit: once the significant-cell bad fraction is at or below
! the maturity-gate level, further passes only polish cells the gate
! ignores. Require a minimum of 6 passes so the first couple of
! sweep directions cannot exit on a partially-propagated field.
!
! [FG_BULK_CONTR]: the bulk test ignores the residual magnitude, so
! a flat noncontracting ray (RATIO_OM~1) with a sub-0.1% bad
! fraction exited "converged" at pass 6 -- before the stall and
! plateau classifiers (pass>=8) could run. committed 8-27x
! retained deltas through this door at residual 0.25-0.49. With the
! flag set the exit also requires same-direction contraction;
! noncontracting rays fall through to the stall/plateau/cap classes.
!
! [KN_RAY_BULK_TOL] (edited 20-Oct-2026): the exit is
! also floored on the residual itself -- the level the maturity
! gate's bulk rule accepts. Rays above the floor fall through to
! stall/plateau/cap, so an IXIT=2 exit now certifies the field the
! refresh commit gate writes unconverged-free.
! Edited 20-Nov-2026 [Phase 2.14]: BULK_TOL=0 now disables this
! exit instead of dropping the floor; see the ORD sweep comment.
!
	  IF(L_CONT_READY .AND. NPO .GE. 6 .AND. NT_O .GT. 0 .AND.
	1     NB_O .LE. MAX(50_8,NT_O/1000) .AND.
	2     (.NOT. FG_BULK_CONTR .OR. RATIO_OM .LE. KN_RAY_STALL)
	3     .AND. (KN_RAY_BULK_TOL .GT. 0.0_LDP .AND.
	4      RES .LE. KN_RAY_BULK_TOL))THEN
	    IXIT=2
	    EXIT
	  END IF
!
! W7 (17-Oct-2026): hot-pass extension. A stall or pass-cap exit
! with residual left only inside a contiguous hot-frequency run
! continues restricted to that window instead of exiting -- the
! marginal |Q|/(chi+|Q|) modes live on contiguous compression
! frequencies, so extra passes there cost little per pass.
!
	  IF(NSTALL .GE. 2 .AND. .NOT. L_CONT)THEN
	    IF(.NOT. HOTMODE .AND. TRY_HOT())THEN
	      HOTMODE=.TRUE.
	    ELSE
	      IXIT=3
	      IF(L_PLAT)IXIT=6
	      EXIT
	    END IF
	  END IF
	  IF(NPO .GE. NP_EFF)THEN
	    IF(.NOT. HOTMODE .AND. TRY_HOT())THEN
	      HOTMODE=.TRUE.
	    ELSE
	      IXIT=4
	      EXIT
	    END IF
	  END IF
	END DO
!
! A ray that exited cleanly (RES<TOL, or the exact single pass of a
! ray with no compressing cells) has no unconverged cells by
! definition; counting its last-pass seed transient would inflate
! the bulk bad-cell fraction the maturity gate reads.
!
	IF(CLEAN_EXIT)NB_O=0
!
! W3 (17-Oct-2026): export the best-pass census. Stall/cap exits
! carry the last-pass NB_O/NT_O; the gate takes
! MIN(GS_NBAD, GS_NBAD_BLK) so a ray whose best pass was inside the
! bulk band cannot keep the maturity gate pinned.
!
	NB_B=BEST_NB
	NT_B=BEST_NT
	IF(CLEAN_EXIT)NB_B=0_8
!
! Export the median same-direction contraction ratio for this field
! solve into the host's RHO_M/RHO_P (audit A1). A solve that exited
! inside the seed transient contributes nothing (RHO stays 0), so
! the refresh pool only ever sees asymptotic rates.
!
	NRHO=0
	DO JW=1,6
	  IF(RHO_WIN(JW) .GT. 0.0_LDP)THEN
	    NRHO=NRHO+1
	    RHO_SRT(NRHO)=RHO_WIN(JW)
	  END IF
	END DO
	IF(NRHO .GT. 0)THEN
	  DO JW=1,NRHO-1
	    DO KW=JW+1,NRHO
	      IF(RHO_SRT(KW) .LT. RHO_SRT(JW))THEN
	        TW=RHO_SRT(JW)
	        RHO_SRT(JW)=RHO_SRT(KW)
	        RHO_SRT(KW)=TW
	      END IF
	    END DO
	  END DO
	  IF(INWARD)THEN
	    RHO_M=RHO_SRT((NRHO+1)/2)
	  ELSE
	    RHO_P=RHO_SRT((NRHO+1)/2)
	  END IF
	END IF
!
! Same-census clamp export (audit C1): NCP_P/NNG_P hold this
! solve's last-pass cap/floor events; the refresh gate divides
! their sum by the last-pass cell census, so the units match.
!
	IF(INWARD)THEN
	  NCL_M=NCP_P
	  NNL_M=NNG_P
	ELSE
	  NCL_P=NCP_P
	  NNL_P=NNG_P
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! Modified source S'(r,l) for a single cell of the ordered march.
! Identical stencil to SRC_PRIME: expanding cells take the same-row
! upwind FLD(r,l-1), compressing cells take the JPR-interpolated
! upwind at l+NFM (matched slot under DO_NONMONO_FREQ_MATCH). The
! caller guarantees r is inside 1..NI and uses the ring slot of r.
! ----------------------------------------------------------------
! KN_ORD_SPV / KN_ORD_SPV_SHADOW: thin ABI-safe entry points over
! the single module-scope worker KN_ORD_SPV_IMPL. The production
! four-argument interface is preserved verbatim for all existing
! call sites; the shadow entry exists so diagnostic evaluations
! cannot contaminate the KN_DBG_NDON donor-access census. No
! OPTIONAL arguments anywhere, so no explicit-interface or
! argument-presence question can arise at any call site.
!
	SUBROUTINE KN_ORD_SPV(FLD,R,L,SPV)
	REAL(KIND=LDP) FLD(NI,NCF),SPV
	INTEGER R,L
	CALL KN_ORD_SPV_IMPL(PK_SR,PK_Q,DRF_L,JPR1,JPR2,WINX,
	1   IKC1,IKC2,LS,NCF,FLD,R,L,SPV,.TRUE.)
	RETURN
	END
!
	SUBROUTINE KN_ORD_SPV_SHADOW(FLD,R,L,SPV)
	REAL(KIND=LDP) FLD(NI,NCF),SPV
	INTEGER R,L
	CALL KN_ORD_SPV_IMPL(PK_SR,PK_Q,DRF_L,JPR1,JPR2,WINX,
	1   IKC1,IKC2,LS,NCF,FLD,R,L,SPV,.FALSE.)
	RETURN
	END
!
! ----------------------------------------------------------------
! WP-2 fresh census for one (row,frequency) donor read, called once
! per KN_ORD_SPV evaluation under FG_FRESH_DIAG. Accumulates the
! |Q| weight (FR_TOT) and the share read from a not-yet-updated
! cell (FR_ST), mirroring KN_ORD_SPV_IMPL's donor branch:
!
!   expanding row: donor is own-row L-1; the row's L order
!     ascends, so it is always fresh.
!   compressing row: donor is the JPR-interpolated L+NNF2. The
!     row's L order descends, so the own-row share is fresh. A
!     JPR on the unmarched side of the front is stale -- rows
!     above J on the I_M march (j ascends), below J on I_P
!     (j descends). For an interior compressing row JPR1=J and
!     JPR2=J+1, so the I_M stale share is the WINX weight.
!
! NNF2 is recomputed here because the ABI-frozen worker does not
! export it. Diagnostic only: FLD is never touched.
! ----------------------------------------------------------------
	SUBROUTINE KN_FRESH_ACC(JD,LD,INW)
	INTEGER JD,LD,NNF2
	LOGICAL INW
	REAL(KIND=LDP) T1F,W1,W2,QW
	IF(GAM(JD,LS) .GT. 0.0_LDP)THEN
	  IF(LD .GT. 1)FR_TOT=FR_TOT+ABS(PK_Q(JD,LD))
	  RETURN
	END IF
	IF(GAM(JD,LS) .EQ. 0.0_LDP)RETURN
	NNF2=1
	IF(FG_FREQ_MATCH .AND. LD .LT. NCF .AND.
	1   KN_DLN_N(LD) .GT. 0.0_LDP)THEN
	  T1F=DRF_L(JD)/KN_DLN_N(LD)
	  IF(T1F .GE. DBLE(NCF-LD))THEN
	    NNF2=NCF-LD
	  ELSE
	    NNF2=MAX(1,CEILING(T1F))
	  END IF
	END IF
	IF(LD+NNF2 .GT. NCF)RETURN
	W1=0.0_LDP; W2=0.0_LDP
	IF(IKC1(JD) .EQ. 1 .AND. IKC2(JD) .EQ. 1)THEN
	  W1=1.0_LDP-WINX(JD); W2=WINX(JD)
	ELSE IF(IKC1(JD) .EQ. 1)THEN
	  W1=1.0_LDP
	ELSE IF(IKC2(JD) .EQ. 1)THEN
	  W2=1.0_LDP
	ELSE
	  RETURN
	END IF
	QW=ABS(PK_Q(JD,LD))
	FR_TOT=FR_TOT+QW*(W1+W2)
	IF(JPR1(JD) .NE. JD .AND. W1 .GT. 0.0_LDP)THEN
	  IF((INW .AND. JPR1(JD) .GT. JD) .OR.
	1     (.NOT. INW .AND. JPR1(JD) .LT. JD))
	2     FR_ST=FR_ST+QW*W1
	END IF
	IF(JPR2(JD) .NE. JD .AND. W2 .GT. 0.0_LDP)THEN
	  IF((INW .AND. JPR2(JD) .GT. JD) .OR.
	1     (.NOT. INW .AND. JPR2(JD) .LT. JD))
	2     FR_ST=FR_ST+QW*W2
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_COMMIT_VER (WP-3, [KN_GATE_COMMIT_RES]): committed-state
! verification. Runs one non-committing L_QP pass per direction
! seeded from the store the commit just wrote -- the same state
! the next refresh iterates from. The pre-commit KN_Q_RESID
! verify above measures the SOLVED field; this one measures the
! field the store actually kept, so a commit clipped by
! NONMONO_INEXT_CAP or parked off the fixed point shows up as a
! committed residual the maturity gate can hold on. Save /
! restore covers the same host-shared sweep outputs as the
! pre-commit block so the production residuals and counters the
! report reads stay production values. -1 returns mark an
! unrun verify (alloc fault), which the census mask excludes.
! ----------------------------------------------------------------
	SUBROUTINE KN_COMMIT_VER(QM,QP,NB_S,NT_S)
	REAL(KIND=LDP) QM,QP
	INTEGER*8 NB_S,NT_S
	CALL KN_LS_VER(I_M_DEPTH_NEXT(:,LS,:),
	1   I_P_DEPTH_NEXT(:,LS,:),QM,QP,NB_S,NT_S)
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_LS_VER (WP-4, [KN_STORE_LS]): committed-state verify on an
! arbitrary store column pair. Same pass machinery as the WP-3
! post-commit verify -- one non-committing L_QP sweep per
! direction on the production field with store cells overwritten
! by the supplied column -- so the line search can measure a
! candidate before writing it. -1 returns mark an unrun verify
! (alloc fault).
! ----------------------------------------------------------------
	SUBROUTINE KN_LS_VER(STM,STP,QM,QP,NB_S,NT_S)
	REAL(KIND=LDP) STM(:,:),STP(:,:)
	REAL(KIND=LDP) QM,QP
	INTEGER*8 NB_S,NT_S
	INTEGER IOS_CV
	QM=-1.0_LDP; QP=-1.0_LDP; NB_S=-1_8; NT_S=-1_8
	LDVS_SV=DIVERGED; LCES_SV=CLEAN_EXIT; INVS_SV=INVR
	WRC_SV(1)=WRC_I; WRC_SV(2)=WRC_L; WRC_SV(3)=WRC_PI
	WRC_SV(4)=WRC_PL; WRC_SV(5)=WRC_SAME
	WRC_SV(6)=WRC_IM; WRC_SV(7)=WRC_LM; WRC_SV(8)=WRC_SM
	NCLS_SV(1)=NCL_M; NCLS_SV(2)=NNL_M
	NCLS_SV(3)=NCL_P; NCLS_SV(4)=NNL_P
	NPCS_SV=NCAP; NNGS_SV=NNEG; NPT2_SV=NP2_CNT
	RHOS_SV(1)=RHO_M; RHOS_SV(2)=RHO_P
	ALLOCATE(FLD_Q(NI,NCF),STAT=IOS_CV)
	IF(IOS_CV .EQ. 0)THEN
!
! FLD_Q starts from the solved field, then store cells are
! overwritten with the candidate values -- the point the
! retention would keep. Cells outside the store keep the solve's
! own values, so the census covers only cells the commit could
! touch.
!
	  FLD_Q=FLD
	  CALL KN_LS_SEED(FLD_Q,STM)
	  IF(ORD_SWEEP)THEN
	    CALL SWEEP_FLD_ORD(FLD_Q,.TRUE.,RES_Q,NP_Q,NB_Q,NT_Q,
	1     IXQ_Q,NB_BQ,NT_BQ,.TRUE.)
	  ELSE
	    CALL SWEEP_FLD(FLD_Q,.TRUE.,RES_Q,NP_Q,NB_Q,NT_Q,
	1     IXQ_Q,NB_BQ,NT_BQ,.TRUE.)
	  END IF
	  QM=RES_Q; NB_S=NB_Q; NT_S=NT_Q
	  FLD_Q=FLD_P
	  CALL KN_LS_SEED(FLD_Q,STP)
	  IF(ORD_SWEEP)THEN
	    CALL SWEEP_FLD_ORD(FLD_Q,.FALSE.,RES_Q,NP_Q,NB_Q,NT_Q,
	1     IXQ_Q,NB_BQ,NT_BQ,.TRUE.)
	  ELSE
	    CALL SWEEP_FLD(FLD_Q,.FALSE.,RES_Q,NP_Q,NB_Q,NT_Q,
	1     IXQ_Q,NB_BQ,NT_BQ,.TRUE.)
	  END IF
	  QP=RES_Q; NB_S=NB_S+NB_Q; NT_S=NT_S+NT_Q
	  DEALLOCATE(FLD_Q)
	END IF
	DIVERGED=LDVS_SV; CLEAN_EXIT=LCES_SV; INVR=INVS_SV
	WRC_I=WRC_SV(1); WRC_L=WRC_SV(2); WRC_PI=WRC_SV(3)
	WRC_PL=WRC_SV(4); WRC_SAME=WRC_SV(5)
	WRC_IM=WRC_SV(6); WRC_LM=WRC_SV(7); WRC_SM=WRC_SV(8)
	NCL_M=NCLS_SV(1); NNL_M=NCLS_SV(2)
	NCL_P=NCLS_SV(3); NNL_P=NCLS_SV(4)
	NCAP=NPCS_SV; NNEG=NNGS_SV; NP2_CNT=NPT2_SV
	RHO_M=RHOS_SV(1); RHO_P=RHOS_SV(2)
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_LS_SEED (WP-4): 2D-store-column variant of SEED_FLD -- the
! line search verifies candidate columns that do not sit in the
! production store slots yet.
! ----------------------------------------------------------------
	SUBROUTINE KN_LS_SEED(FLDQ,STC)
	REAL(KIND=LDP) FLDQ(NI,NCF)
	REAL(KIND=LDP) STC(:,:)
	INTEGER KS,LS2,JP2
	DO KS=1,KN_ND
	  IF(COMP_DEPTH_IDX(KS) .GE. 1)THEN
	    JP2=J_PNT(KS,LS)
	    IF(JP2 .GE. 1 .AND. JP2 .LE. NI)THEN
	      DO LS2=2,NCF
	        FLDQ(JP2,LS2)=STC(COMP_DEPTH_IDX(KS),LS2-1)
	      END DO
	    END IF
	  END IF
	END DO
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_LS_BLEND (WP-4, [KN_STORE_LS]): form the alpha-blend
! candidate column old + alpha*(fresh-old). The fresh value takes
! the same NONMONO_INEXT_CAP clip and non-finite floor heal as
! WRITE_STORE_CAP so a candidate can never write a value the
! production write path would reject; DMAX carries the max
! relative change for the FG_RF_DCHG fold. V2<=0 slots take the
! alpha fraction of the fresh value, matching the seed-fill
! convention that a floor slot has no base to bound from.
! ----------------------------------------------------------------
	SUBROUTINE KN_LS_BLEND(FLDQ,STO,STN,ALPHA,DMAX)
	REAL(KIND=LDP) FLDQ(NI,NCF)
	REAL(KIND=LDP) STO(:,:),STN(:,:)
	REAL(KIND=LDP) ALPHA,DMAX
	INTEGER KS,LS2,JP2
	REAL(KIND=LDP) V1,V2,DLOC
	REAL(KIND=LDP) VMAX_F(NCF)
	DO LS2=1,NCF
	  VMAX_F(LS2)=MAX(1.0E-25_LDP,
	1    MAXVAL(FLDQ(1:NI,LS2),
	2    MASK=FLDQ(1:NI,LS2) .EQ. FLDQ(1:NI,LS2)))
	END DO
	DMAX=0.0_LDP
	DO KS=1,KN_ND
	  IF(COMP_DEPTH_IDX(KS) .GE. 1)THEN
	    JP2=J_PNT(KS,LS)
	    IF(JP2 .GE. 1 .AND. JP2 .LE. NI)THEN
	      DO LS2=2,NCF
	        V1=FLDQ(JP2,LS2)
	        IF(V1 .EQ. V1 .AND. V1 .GT. 0.0_LDP)THEN
	          IF(V1 .GT. NONMONO_INEXT_CAP)V1=NONMONO_INEXT_CAP
	        ELSE
	          V1=1.0E-30_LDP
	        END IF
	        V2=STO(COMP_DEPTH_IDX(KS),LS2-1)
	        IF(V2 .GT. 0.0_LDP)THEN
	          V1=V2+ALPHA*(V1-V2)
	        ELSE
	          V1=ALPHA*V1
	        END IF
	        STN(COMP_DEPTH_IDX(KS),LS2-1)=V1
	        IF(V2 .GT. 0.0_LDP)THEN
	          DLOC=ABS(V1-V2)/MAX(V2,1.0E-4_LDP*VMAX_F(LS2))
	        ELSE IF(V1 .GT. 1.0E-4_LDP*VMAX_F(LS2))THEN
	          DLOC=1.0_LDP
	        ELSE
	          DLOC=0.0_LDP
	        END IF
	        DMAX=MAX(DMAX,DLOC)
	      END DO
	    END IF
	  END IF
	END DO
	RETURN
	END
!
! ----------------------------------------------------------------
! Fill ring slot of row R with S'(R,:) evaluated on the current FLD
! state. Used for the boundary rows and for the "preview" of the
! not-yet-marched neighbour row -- the lagged C-corner source of
! Knop et al. (2009, Paper II Eqs. 31/32).
! ----------------------------------------------------------------
	SUBROUTINE KN_ORD_SPW_FILL(FLD,R)
	REAL(KIND=LDP) FLD(NI,NCF)
	INTEGER R,L2
	DO L2=1,NCF
	  CALL KN_ORD_SPV(FLD,R,L2,T1)
	  SPW(L2,MOD(R-1,4)+1)=T1
	END DO
	RETURN
	END
!
! ----------------------------------------------------------------
! Secant slope S(r) = (S'(r+1)-S'(r))/DTAU(r) on the SPW ring,
! matching SLOPES including the thin-cell guard.
! ----------------------------------------------------------------
	REAL(KIND=LDP) FUNCTION KN_ORD_SEC(R,L)
	INTEGER R,L
	IF(PK_DTAU(R,L) .GT. 1.0E-30_LDP)THEN
	  KN_ORD_SEC=(SPW(L,MOD(R,4)+1)-SPW(L,MOD(R-1,4)+1))/
	1    PK_DTAU(R,L)
	ELSE
	  KN_ORD_SEC=0.0_LDP
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! Monotonic-parabola slope DS(r) on the SPW ring -- the SLOPES
! construction including the endpoint extrapolations and the
! sign-and-min clamps. Reads S' rows r-2..r+1 (via the secants),
! so the caller must hold those rows in the ring.
! ----------------------------------------------------------------
	REAL(KIND=LDP) FUNCTION KN_ORD_DS(R,L)
	INTEGER R,L
	REAL(KIND=LDP) SA,SB,DD,TDT
	IF(R .EQ. 1)THEN
	  SA=KN_ORD_SEC(1,L)
	  SB=KN_ORD_SEC(2,L)
	  TDT=PK_DTAU(1,L)+PK_DTAU(2,L)
	  IF(ABS(TDT) .LT. 1.0E-30_LDP)THEN
	    DD=0.0_LDP
	  ELSE
	    DD=SA+(SA-SB)*PK_DTAU(1,L)/TDT
	  END IF
	  KN_ORD_DS=(SIGN(1.0_LDP,SA)+SIGN(1.0_LDP,DD))*
	1    MIN(ABS(SA),0.5_LDP*ABS(DD))
	ELSE IF(R .EQ. NI)THEN
	  SA=KN_ORD_SEC(NI-1,L)
	  SB=KN_ORD_SEC(NI-2,L)
	  TDT=PK_DTAU(NI-2,L)+PK_DTAU(NI-1,L)
	  IF(ABS(TDT) .LT. 1.0E-30_LDP)THEN
	    DD=0.0_LDP
	  ELSE
	    DD=SA+(SA-SB)*PK_DTAU(NI-1,L)/TDT
	  END IF
	  KN_ORD_DS=(SIGN(1.0_LDP,SA)+SIGN(1.0_LDP,DD))*
	1    MIN(ABS(SA),0.5_LDP*ABS(DD))
	ELSE
	  SA=KN_ORD_SEC(R-1,L)
	  SB=KN_ORD_SEC(R,L)
	  TDT=PK_DTAU(R-1,L)+PK_DTAU(R,L)
	  IF(ABS(TDT) .LT. 1.0E-30_LDP)THEN
	    DD=0.0_LDP
	  ELSE
	    DD=(SA*PK_DTAU(R,L)+SB*PK_DTAU(R-1,L))/TDT
	  END IF
	  KN_ORD_DS=(SIGN(1.0_LDP,SA)+SIGN(1.0_LDP,SB))*
	1    MIN(ABS(SA),ABS(SB),0.5_LDP*ABS(DD))
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! Physically ordered fixed-point iteration (VADAT KN_RAY_ORDERED,
! default T): the (i,l) march of Knop et al. (2009, Paper II Sec.2).
! Rows are marched in the characteristic direction -- j ascending
! for I_M, descending for I_P -- and the frequency order inside a
! row follows sign(GAM(j)): ascending on expanding rows (fresh
! same-row upwind at l-1), descending on compressing rows (fresh
! self-mapped upwind at l+NFM when JPR falls on the row itself).
!
! The only lagged quantities are the source of the one row beyond
! the marching front -- SP(j+1) for I_M, SP(j-1) for I_P, entering
! through the parabolic slope term DS -- plus compressing
! interpolant donors JPR on the unmarched side of the front. Both
! are the corner terms Knop also leaves lagged (their C+/- coupling
! of Eqs. 31/32). WP-2 correction: the off-row JPR share of the
! main |Q| wavelength link IS a full pass stale, because that
! share reads the unmarched row's L+NFM cell -- for an interior
! compressing row JPR2=j+1 carries weight WINX, so the ordered
! march's stale fraction on the I_M pass is the WINX share of
! the compressing donor weight (measured by KN_FRESH_DIAG). The
! ordered march wins on total stale share, not on making it zero.
! The DS corner vanishes where the monotonicity clamp zeroes the
! slopes, i.e. exactly in the steep compression gradients that
! stall the alternating scheme.
!
! Same fixed point, same residual metric, same guards and exits as
! SWEEP_FLD; the pass-order alternation is dropped because the
! ordering is fixed by the characteristic, not by pass parity.
! ----------------------------------------------------------------
	SUBROUTINE SWEEP_FLD_ORD(FLD,INWARD,RES,NPO,NB_O,NT_O,IXIT,
	1   NB_B,NT_B,L_QP)
	USE ITER_LEDGER_MOD, ONLY: LEDG_N_RF
	REAL(KIND=LDP) FLD(NI,NCF),RES
	LOGICAL INWARD,L_QP
	INTEGER NPO,IXIT
	INTEGER*8 NB_O,NT_O,NB_B,NT_B
	INTEGER NSTALL,J,L,LB,LE,LDI
	INTEGER NOSC,NPLAT
	LOGICAL L_PLAT
	REAL(KIND=LDP) KN_SGN_SUM,KN_SGN_PREV
	REAL(KIND=LDP) BEST_RES
	INTEGER*8 BEST_NB,BEST_NT
	REAL(KIND=LDP) RATIO_PV
! RES_INT/RES_BND (phase 2.29A diagnostic): the ray-81 limit cycle
! lives on the outward NI boundary row (relaxed toward IM_NI), so
! the residual ledger splits that row plus the inward I=1 zero-
! incident row from the marched interior. Diagnostic only --
! RES_TOTAL=RES is still the sole convergence criterion.
	REAL(KIND=LDP) RES_INT,RES_BND
! RHO_WIN/RHO_SRT: same role as in SWEEP_FLD (audit A1) -- ring of
! post-transient consecutive-pass residual ratios and a sort copy
! for the exported median. The residual history is a single
! sequence here (baseline NPO-1), so the floor is NPO>=4.
	REAL(KIND=LDP) RHO_WIN(6),RHO_SRT(6),TW
	INTEGER NRHO,JW,KW,NP_EFF
	LOGICAL HOTMODE,L_CONT,L_SIG,L_CONT_READY
	REAL(KIND=LDP), ALLOCATABLE :: VMAXF(:)
	REAL(KIND=LDP) SPJ,DSD,DSU
! OMG_USED: applied relaxation for the KNOMG armed-ray history
! (phase 2.27, diagnostic only).
	REAL(KIND=LDP) OMG_USED
        real(kind=ldp) omega_proposed
!
! KN_PSWEEP_DIAG (phase 5.3K): per-solve capture state. PSD_X is
! the immutable pass input; PSD_REC buffers one record per
! captured pass and is flushed once under CRITICAL at solve end,
! so the parallel ray loop cannot interleave or duplicate lines.
! Everything here is local to this call, so no diagnostic state
! survives between rays or model iterations.
!
	REAL(KIND=LDP), ALLOCATABLE :: PSD_X(:,:),PSD_REC(:,:)
	LOGICAL PSD_ARM
	INTEGER PSD_N,PSD_NMAX,PSD_JMX,PSD_LMX
	INTEGER*8 PSD_NV,PSD_NFLR,PSD_NNF
	REAL(KIND=LDP) PSD_OMG0,PSD_DMAX,PSD_DABS,PSD_DRMS
	REAL(KIND=LDP) PSD_T1,PSD_T2,PSD_T3
	CHARACTER*80 PSD_FN
	CHARACTER*1 PSD_CH
!
! FG_ORD_AITKEN (VADAT [KN_ORD_AITKEN], default F): guarded Aitken
! delta-squared extrapolation of the pass iterate, aimed at the
! marginally contractive |Q|->1 compression cells that stall the
! march against the bulk-maturity exit. FLD_PRV holds the last
! committed iterate, DLT_PRV the previous pass delta; the pair of
! consecutive deltas gives the per-cell contraction ratio. Restart
! convention: the extrapolated value replaces the pass result, so
! the next pass marches from the accelerated state.
!
	REAL(KIND=LDP), ALLOCATABLE :: FLD_PRV(:,:),DLT_PRV(:,:)
	REAL(KIND=LDP) DEL_CUR,DEL_OLD,XACC
	LOGICAL DO_AIT
!
! FG_ORD_AA (VADAT [KN_ORD_AA], default F; secant depth
! [KN_ORD_AA_M], default 2): type-II Anderson acceleration of the
! pass iterate, mirroring the runtime-tested MOM refresh AA
! (mom_j_cmf_nonmono_v1.f) plus a residual-acceptance rollback.
! History pairs are (x_i, r_i=g(x_i)-x_i) where g is one relaxed
! march; slot 1 is the newest pair. Guards: residual-weighted
! Gram system, exclusion of cells outside the affine regime
! (weighted residual/secant > AA_GCAP), Tikhonov ridge,
! ||corr||>1E3||f|| veto (garbage bound only -- a marginal mode's
! correct step is ~||f||/(1-lambda)), 10|r| per-cell step cap,
! positivity/cap fallback. If the pass after an applied mix does
! not improve,
! the pre-mix iterate is restored, the history cleared, and AA
! disabled for the rest of the solve. Collection only starts at
! NPO>=4 (past the seed transient), so fast rays never pay the
! (M+1)-pair memory.
!
	REAL(KIND=LDP), ALLOCATABLE :: AA_XH(:,:,:),AA_RH(:,:,:)
	REAL(KIND=LDP) GRM_AA(8,8),WGR_AA(8,8),BRH_AA(8),WBR_AA(8)
	REAL(KIND=LDP) GAM_AA(8)
	REAL(KIND=LDP) AA_REF,FNRM,DNRM,DTR,TCOL,STEP,T3,T4
	REAL(KIND=LDP) WV,SC,XV
	INTEGER IPIV_AA(8),NH_AA,MP_AA,INFO_AA,JJ,KK
	INTEGER*8 NAA_SKIP
	REAL(KIND=LDP), PARAMETER :: AA_GCAP=1.0_LDP
	LOGICAL DO_AA,AA_PEND,AA_OFF
	EXTERNAL DGESV
!
! FG_ORD_P2DAMP (VADAT [KN_ORD_P2DAMP], default F): per-cell
! period-2 collapse for the bounded lambda~-1 modes the whole-ray
! KN_SGN_SUM detector cannot see (the run pinned
! the gate at a stable 0.53 max residual on ~20 near-floor cells
! flip-flopping ~2x/~0.5x per pass). P2_SGN holds the sign of the
! last update delta at each significant cell, P2_FLIP the
! consecutive flip count, P2_DMP the damped state (0 = off,
! 1..FG_ORD_P2REL = damped; counts flip-free passes until release).
! int*1 keeps the per-ray state at 3 B/cell; allocated per solve
! so each OMP thread owns its own copy.
!
	INTEGER*1, ALLOCATABLE :: P2_SGN(:,:),P2_FLIP(:,:),P2_DMP(:,:)
	LOGICAL DO_P2
!
	NPO=0
	NSTALL=0
	NOSC=0
	NPLAT=0
	L_PLAT=.FALSE.
	RATIO_PV=0.0_LDP
	HOTMODE=.FALSE.
	IXIT=-1
	CLEAN_EXIT=.FALSE.
	DIVERGED=.FALSE.
	RES=1.0E+30_LDP
	RES_INT=0.0_LDP; RES_BND=0.0_LDP
	RES_PREV(1)=0.0_LDP
	RES_PREV(2)=0.0_LDP
	RATIO_OM=0.0_LDP
	NOP_RAT_FRESH=.FALSE.
	RHO_WIN=0.0_LDP
	WRC_I=0; WRC_L=0; WRC_PI=0; WRC_PL=0; WRC_SAME=0
	WRC_ADEL=0.0_LDP
	KN_SGN_SUM=0.0_LDP
	KN_SGN_PREV=0.0_LDP
	OMEGA_RAY=KN_RAY_OMEGA
	BEST_RES=HUGE(RES)
	BEST_NB=0_8; BEST_NT=0_8
! See SWEEP_FLD -- continuation holds every solve-local
! history (omega, AA/P2 state, rings) intact until KN_CONT_NP.
	L_CONT=L_SEED .AND. KN_CONT_NP .GT. 0 .AND. .NOT. INWARD
	NP_EFF=MAX(KN_RAY_MAXPASS,MERGE(KN_CONT_NP,0,L_CONT))
	ALLOCATE(VMAXF(NCF),STAT=IOS)
	IF(IOS .NE. 0)THEN
	  WRITE(LUER,'(A)')'  FG-KNOP sweep alloc failed: VMAXF'
	  DIVERGED=.TRUE.; INVR=9
	  IXIT=5
	  RETURN
	END IF
!
! KN_PSWEEP_DIAG: arm this solve's capture. The X buffer is one
! full field copy, the record buffer one line per pass; an alloc
! failure drops the diagnostic and leaves the solver path
! untouched.
!
	PSD_ARM=KN_PSWEEP_DIAG .AND. .NOT. L_QP .AND.
	1   (KN_PSWEEP_LS .LE. 0 .OR. LS .EQ. KN_PSWEEP_LS)
	PSD_N=0
	IF(PSD_ARM)THEN
	  PSD_NMAX=KN_RAY_MAXPASS+KN_RAY_HOTPASSES+8
	  ALLOCATE(PSD_X(NI,NCF),STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    PSD_ARM=.FALSE.
	  ELSE
	    ALLOCATE(PSD_REC(PSD_NMAX,18),STAT=IOS)
	    IF(IOS .NE. 0)THEN
	      DEALLOCATE(PSD_X)
	      PSD_ARM=.FALSE.
	    END IF
	  END IF
	END IF
! AA supersedes the per-cell secant step; running both on the
! same iterate lets a bad Aitken jump corrupt the AA history.
!
	DO_AIT=FG_ORD_AITKEN .AND. .NOT. FG_ORD_AA
	IF(DO_AIT)THEN
	  ALLOCATE(FLD_PRV(NI,NCF),DLT_PRV(NI,NCF),STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    DO_AIT=.FALSE.
	  ELSE
	    FLD_PRV(1:NI,1:NCF)=FLD(1:NI,1:NCF)
	    DLT_PRV(1:NI,1:NCF)=0.0_LDP
	  END IF
	END IF
	DO_AA=FG_ORD_AA
	AA_PEND=.FALSE.
	AA_OFF=.FALSE.
	NH_AA=0
	AA_REF=0.0_LDP
!
	DO_P2=FG_ORD_P2DAMP
	IF(DO_P2)THEN
	  ALLOCATE(P2_SGN(NI,NCF),P2_FLIP(NI,NCF),P2_DMP(NI,NCF),
	1    STAT=IOS)
	  IF(IOS .NE. 0)THEN
	    DO_P2=.FALSE.
	  ELSE
	    P2_SGN=0_1; P2_FLIP=0_1; P2_DMP=0_1
	  END IF
	END IF
!
	DO
	  NPO=NPO+1
!
! KN_NOCP_PROBE (diagnostic): snapshot the relaxation the pass is
! about to use; the pass-end damping rewrites OMEGA_RAY before
! NOP_PASS runs, so the used value must be taken here.
!
	  IF(L_NOPROBE)NOP_OMG_SNAP=OMEGA_RAY
	  IF(LS .EQ. KN_RDUMP_LS .OR. LS .EQ. KN_RDUMP_LS2 .OR.
	1     LS .EQ. KN_RDUMP_LS3)OMG_USED=OMEGA_RAY
!
! W7 (17-Oct-2026): hot-pass extension spend accounting, same rule
! as SWEEP_FLD -- up to KN_RAY_HOTPASSES extra passes per ray,
! KN_HOT_TOTAL_PASSES per refresh.
!
	  IF(HOTMODE)THEN
	    NHOT=NHOT+1
!$OMP CRITICAL (KN_HOT_SPD)
	    KN_HOT_SPENT=KN_HOT_SPENT+1
	    L_HOT_OVER=KN_HOT_SPENT .GT. KN_HOT_TOTAL_PASSES
!$OMP END CRITICAL (KN_HOT_SPD)
	    IF(NHOT .GT. KN_RAY_HOTPASSES .OR. L_HOT_OVER)THEN
	      IXIT=4
	      EXIT
	    END IF
	  END IF
        omega_proposed=omega_ray
        if(.not.l_qp)call kn_replay_apply(ls,merge(2,1,inward),
     1    npo,omega_ray)
        omg_used=omega_ray
        if(l_noprobe)nop_omg_snap=omega_ray
        if(.not.l_qp)call kn_omega_applied(ls,merge(2,1,inward),
     1    npo,omega_proposed,omega_ray)
        call kn_stage_field('PASS_START',ls,merge(2,1,inward),
     1    npo,fld,res,omega_ray)
!
! AA history: save the pre-march iterate as the newest pair input.
! Lazy allocation at NPO>=4 keeps fast rays free of the
! (M+1)*2*NI*NCF history memory.
!
	  IF(DO_AA .AND. .NOT. AA_OFF .AND. NPO .GE. 4)THEN
	    IF(.NOT. ALLOCATED(AA_XH))THEN
	      ALLOCATE(AA_XH(NI,NCF,FG_ORD_AA_M+1),
	1        AA_RH(NI,NCF,FG_ORD_AA_M+1),STAT=IOS)
	      IF(IOS .NE. 0)DO_AA=.FALSE.
	    END IF
	    IF(ALLOCATED(AA_XH))THEN
	      DO JJ=MIN(NH_AA+1,FG_ORD_AA_M+1),2,-1
	        AA_XH(1:NI,1:NCF,JJ)=AA_XH(1:NI,1:NCF,JJ-1)
	        AA_RH(1:NI,1:NCF,JJ)=AA_RH(1:NI,1:NCF,JJ-1)
	      END DO
	      AA_XH(1:NI,1:NCF,1)=FLD(1:NI,1:NCF)
	      NH_AA=MIN(NH_AA+1,FG_ORD_AA_M+1)
	    END IF
	  END IF
	  RES=0.0_LDP
	  RES_FREQ(1:NCF)=0.0_LDP
	  NBAD_CUR=0
	  NTOT_CUR=0
	  NCP_P=0_8
	  NNG_P=0_8
	  KN_SGN_SUM=0.0_LDP
	  FR_TOT=0.0_LDP; FR_ST=0.0_LDP
!
! Same identity-list reset as SWEEP_FLD: the list mirrors the
! current pass's bad cells so the last completed pass leaves the
! census NB_O describes. Verify passes never touch it.
!
	  IF(.NOT. L_QP .AND. KN_BADID_ON .AND.
	1    ALLOCATED(KN_BADRAY))
	2    KN_BADRAY(LS,MERGE(1,2,INWARD))%N=0_8
!
! Column peaks at pass start for the significance floor, same role
! as VMAX_L in MARCH.
!
	  DO L=1,NCF
	    VMAXF(L)=MAX(MAXVAL(FLD(1:NI,L)),1.0E-25_LDP)
	  END DO
!
! KN_SEED_ARM shadow (diagnostic, probe P passes): freeze the
! pass-start field so KN_SH_CELL can evaluate frozen-input
! updates against it, and reset the per-pass shadow
! accumulators. Must run before the march overwrites FLD in
! place; the verify pass is skipped like the other iterate
! diagnostics.
!
	  IF(L_SEED .AND. .NOT. INWARD .AND. KN_DK_RDY .AND.
	1   .NOT. L_QP)THEN
	    KN_SH_SNAP(1:NI,1:NCF)=FLD(1:NI,1:NCF)
	    KN_SH_R(1:3,1:12)=0.0_LDP
	  END IF
!
! KN_PSWEEP_DIAG: snapshot the pass input before the march
! overwrites FLD in place. VMAXF just built is the pass's own
! column-peak scale, so the R_MAP normalisation reuses it rather
! than rebuilding a parallel one.
!
	  IF(PSD_ARM .AND. NPO .GE. KN_PSWEEP_PLO .AND.
	1     NPO .LE. KN_PSWEEP_PHI)THEN
	    PSD_X(1:NI,1:NCF)=FLD(1:NI,1:NCF)
	    PSD_OMG0=OMEGA_RAY
	  END IF
!
	  IF(INWARD)THEN
!
! Boundary row I=1: zero incident intensity, same residual
! accounting as MARCH. edited 19-Oct-2026: hot-window
! guard matching the interior frequency loops -- on a hot pass the
! out-of-window columns kept reprocessing this row each pass,
! polluting the NTOT_CUR/RES_FREQ bookkeeping (and re-zeroing a
! column that must hold its prior value).
!
	    DO L=1,NCF
	      IF(HOTMODE .AND. (L .LT. W_LO .OR. L .GT. W_HI))CYCLE
	      VOLD=FLD(1,L)
	      IF(VOLD .GT. 0.0_LDP)THEN
	        T1=VOLD/MAX(VOLD,1.0E-4_LDP*VMAXF(L))
	        IF(T1 .GT. RES)THEN
	          WRC_I=1
	          WRC_L=L
	          WRC_ADEL=VOLD
	        END IF
	        RES=MAX(RES,T1)
	        RES_BND=MAX(RES_BND,T1)
	        RES_FREQ(L)=MAX(RES_FREQ(L),T1)
	        IF(L_QP)CALL KN_Q_ACCUM(T1,VOLD,
	1       VOLD.GT.1.0E-4_LDP*VMAXF(L),INWARD)
	      END IF
	      FLD(1,L)=0.0_LDP
	    END DO
	    CALL KN_ORD_SPW_FILL(FLD,1)
	    DO J=2,NI
!
! Preview of row j+1 built once from its pre-march state; it is the
! only not-fresh source this step reads (inside DS(j)).
!
	      IF(J+1 .LE. NI)CALL KN_ORD_SPW_FILL(FLD,J+1)
	      IF(GAM(J,LS) .GE. 0.0_LDP)THEN
	        LB=1; LE=NCF; LDI=1
	      ELSE
	        LB=NCF; LE=1; LDI=-1
	      END IF
	      DO L=LB,LE,LDI
	        IF(HOTMODE .AND. (L .LT. W_LO .OR. L .GT. W_HI))CYCLE
	        CALL KN_ORD_SPV(FLD,J,L,SPJ)
	        IF(FG_FRESH_DIAG)CALL KN_FRESH_ACC(J,L,INWARD)
	        SPW(L,MOD(J-1,4)+1)=SPJ
	        IF(ALLOCATED(KR_DBG_CHIH) .AND. LS .EQ. KN_DBG_LS .AND.
	1          NI .LE. SIZE(KR_DBG_CHIH,1) .AND.
	2          L .LE. SIZE(KR_DBG_CHIH,2))THEN
	          IF(INWARD)THEN
	            KR_DBG_SPM(J,L)=SPJ
	          ELSE
	            KR_DBG_SPP(J,L)=SPJ
	          END IF
	        END IF
	        DSD=KN_ORD_DS(J-1,L)
	        DSU=KN_ORD_DS(J,L)
	        VNEW=FLD(J-1,L)*PK_A0(J-1,L)+
	1           (SPW(L,MOD(J-2,4)+1)*PK_A1(J-1,L)+
	2           SPJ*PK_A2(J-1,L)+
	3           DSD*PK_A3(J-1,L)+DSU*PK_A4(J-1,L))
        call kn_stage_cell('FORMAL_RESULT',ls,merge(2,1,inward),
     1    npo,j,l,vnew,fld(j,l),omega_ray)
	        IF(VNEW .LT. 0.0_LDP .OR. VNEW .NE. VNEW)THEN
	          VNEW=1.0E-30_LDP
	          NNEG=NNEG+1
	          NNG_P=NNG_P+1
	        END IF
	        IF(VNEW .GT. NONMONO_INEXT_CAP)THEN
	          VNEW=NONMONO_INEXT_CAP
	          NCAP=NCAP+1
	          NCP_P=NCP_P+1
	        END IF
	        VOLD=FLD(J,L)
	        T1=ABS(VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAXF(L))
	        IF(T1 .GT. RES)THEN
	          WRC_I=J
	          WRC_L=L
	          WRC_ADEL=ABS(VNEW-VOLD)
	        END IF
	        RES=MAX(RES,T1)
	        RES_INT=MAX(RES_INT,T1)
	        RES_FREQ(L)=MAX(RES_FREQ(L),T1)
	        IF(L_QP)CALL KN_Q_ACCUM(T1,ABS(VNEW-VOLD),
	1       MAX(VOLD,ABS(VNEW)).GT.1.0E-4_LDP*VMAXF(L),INWARD)
	        IF(MAX(VOLD,ABS(VNEW)) .GT. 1.0E-4_LDP*VMAXF(L))THEN
	          NTOT_CUR=NTOT_CUR+1
	          IF(L_NOPROBE)CALL NOP_CELL(T1)
	          KN_SGN_SUM=KN_SGN_SUM+
	1           (VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAXF(L))
	          IF(T1 .GT. KN_RAY_TOL_EFF)THEN
	            NBAD_CUR=NBAD_CUR+1
	            IF(.NOT. L_QP)CALL BID_PUSH(J,L,INWARD)
	          END IF
!
! KN_DUMP: per-cell record of late-pass residual outliers. Cells
! still changing >20% past the transient passes form the
! non-contractive set that pins the maturity gate; the record
! carries the coupling context so failing modes can be classified
! offline. Capped per ray so a pathological solve cannot flood
! the log.
!
	          IF(PRINT_KNOP_DEBUG .AND. T1 .GT. 0.2_LDP .AND.
	1           NPO .GE. 8 .AND. KN_DUMP_N .LT. 2000)THEN
	            KN_DUMP_N=KN_DUMP_N+1
	            WRITE(LUER,'(A,I4,A,I4,A,I5,A,I5,4(A,ES11.4),3(A,I4))')
	1           ' KNDUMP p=',NPO,' r=',LS,' j=',J,' l=',L,
	2           ' res=',T1,' vo=',VOLD,' vn=',VNEW,
	3           ' gam=',GAM(J,LS),' jp1=',JPR1(J),' jp2=',JPR2(J),
	4           ' nfm=',NFM_L(J)
	          END IF
!
! P2 tracking (KN_ORD_P2DAMP): the sign of this cell's update delta
! is kept across passes; a significant cell that flips
! FG_ORD_P2N times in a row rides a lambda<0 mode the bulk
! KN_SGN_SUM cannot see. P2_DMP counts flip-free passes while
! damped, so the collapse releases once the cell settles.
! Insignificant cells clear the whole P2 state on the ELSE branch
! (phase 2.29A): a stale P2_DMP otherwise kept damping an
! unmonitored cell.
!
	          IF(DO_P2)CALL KN_P2_TRACK(P2_SGN(J,L),P2_FLIP(J,L),
	1       P2_DMP(J,L),VOLD,VNEW,FG_ORD_P2N,FG_ORD_P2REL)
	        ELSE
	          IF(DO_P2)CALL KN_P2_CLEAR(P2_SGN(J,L),P2_FLIP(J,L),
	1       P2_DMP(J,L))
	        END IF
!
! Damped commit: only reachable with P2_DMP live, which now
! implies this cell passed the significance test this pass
! (phase 2.29A stale-state fix).
!
	        IF(DO_P2)THEN
	          IF(P2_DMP(J,L) .GT. 0_1)THEN
	            FLD(J,L)=KN_P2_MID(VOLD,VNEW)
	            NP2_CNT=NP2_CNT+1
	          ELSE
	            FLD(J,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	          END IF
	        ELSE
	          FLD(J,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	        END IF
        call kn_stage_cell('RELAXATION_APPLIED',ls,
     1    merge(2,1,inward),npo,j,l,fld(j,l),vold,omega_ray)
	      END DO
	    END DO
	  ELSE
!
! Inner boundary row I=NI: same options and accounting as the
! outward branch of MARCH. edited 19-Oct-2026: same
! hot-window guard as the row-1 block -- out-of-window columns
! must keep their stored values and stay out of the pass census.
!
	    DO L=1,NCF
	      IF(HOTMODE .AND. (L .LT. W_LO .OR. L .GT. W_HI))CYCLE
	      IF(KN_INNER_METH .EQ. 'DIFFUSION' .AND.
	1         LS .LE. KN_NC)THEN
	        I_CORE=(PK_ETANI(L)+KN_DBB(L)*
	1         SQRT(KN_R(KN_ND)*KN_R(KN_ND)-KN_P(LS)*KN_P(LS))
	2         /KN_R(KN_ND))/PK_CHINI(L)
	      ELSE IF(KN_INNER_METH .EQ. 'ZERO_FLUX')THEN
	        I_CORE=IM_NI(L)
	      ELSE IF(KN_INNER_METH .EQ. 'PNT_SRCE')THEN
	        I_CORE=IM_NI(L)
	        IF(LS .LE. NC_PNT_SRCE_L)I_CORE=KN_IC(L)+IM_NI(L)
	      ELSE
	        I_CORE=KN_IC(L)
	      END IF
	      IF(LS .LE. KN_NC)THEN
	        VNEW=I_CORE
	      ELSE
	        VNEW=IM_NI(L)
	      END IF
	      IF(VNEW .LT. 0.0_LDP .OR. VNEW .NE. VNEW)THEN
	        VNEW=1.0E-30_LDP
	        NNEG=NNEG+1
	        NNG_P=NNG_P+1
	      END IF
	      IF(VNEW .GT. NONMONO_INEXT_CAP)THEN
	        VNEW=NONMONO_INEXT_CAP
	        NCAP=NCAP+1
	        NCP_P=NCP_P+1
	      END IF
	      VOLD=FLD(NI,L)
	      T1=ABS(VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAXF(L))
	      IF(T1 .GT. RES)THEN
	        WRC_I=NI
	        WRC_L=L
	        WRC_ADEL=ABS(VNEW-VOLD)
	      END IF
	      RES=MAX(RES,T1)
	      RES_BND=MAX(RES_BND,T1)
	      RES_FREQ(L)=MAX(RES_FREQ(L),T1)
	      IF(L_QP)CALL KN_Q_ACCUM(T1,ABS(VNEW-VOLD),
	1     MAX(VOLD,ABS(VNEW)).GT.1.0E-4_LDP*VMAXF(L),INWARD)
	      IF(MAX(VOLD,ABS(VNEW)) .GT. 1.0E-4_LDP*VMAXF(L))THEN
	        NTOT_CUR=NTOT_CUR+1
	        IF(L_NOPROBE)CALL NOP_CELL(T1)
	        IF(T1 .GT. KN_RAY_TOL_EFF)THEN
	          NBAD_CUR=NBAD_CUR+1
	          IF(.NOT. L_QP)CALL BID_PUSH(NI,L,INWARD)
	        END IF
	        IF(DO_P2)CALL KN_P2_TRACK(P2_SGN(NI,L),P2_FLIP(NI,L),
	1       P2_DMP(NI,L),VOLD,VNEW,FG_ORD_P2N,FG_ORD_P2REL)
	      ELSE
	        IF(DO_P2)CALL KN_P2_CLEAR(P2_SGN(NI,L),P2_FLIP(NI,L),
	1       P2_DMP(NI,L))
	      END IF
	      IF(DO_P2)THEN
	        IF(P2_DMP(NI,L) .GT. 0_1)THEN
	          FLD(NI,L)=KN_P2_MID(VOLD,VNEW)
	          NP2_CNT=NP2_CNT+1
	        ELSE
	          FLD(NI,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	        END IF
	      ELSE
	        FLD(NI,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	      END IF
	    END DO
	    CALL KN_ORD_SPW_FILL(FLD,NI)
	    DO J=NI-1,1,-1
	      IF(J-1 .GE. 1)CALL KN_ORD_SPW_FILL(FLD,J-1)
	      IF(GAM(J,LS) .GE. 0.0_LDP)THEN
	        LB=1; LE=NCF; LDI=1
	      ELSE
	        LB=NCF; LE=1; LDI=-1
	      END IF
	      DO L=LB,LE,LDI
	        IF(HOTMODE .AND. (L .LT. W_LO .OR. L .GT. W_HI))CYCLE
	        CALL KN_ORD_SPV(FLD,J,L,SPJ)
	        IF(FG_FRESH_DIAG)CALL KN_FRESH_ACC(J,L,INWARD)
	        SPW(L,MOD(J-1,4)+1)=SPJ
	        IF(ALLOCATED(KR_DBG_CHIH) .AND. LS .EQ. KN_DBG_LS .AND.
	1          NI .LE. SIZE(KR_DBG_CHIH,1) .AND.
	2          L .LE. SIZE(KR_DBG_CHIH,2))THEN
	          IF(INWARD)THEN
	            KR_DBG_SPM(J,L)=SPJ
	          ELSE
	            KR_DBG_SPP(J,L)=SPJ
	          END IF
	        END IF
	        DSU=KN_ORD_DS(J+1,L)
	        DSD=KN_ORD_DS(J,L)
	        VNEW=FLD(J+1,L)*PK_A0(J,L)+
	1           (SPW(L,MOD(J,4)+1)*PK_A1(J,L)+
	2           SPJ*PK_A2(J,L)-
	3           DSU*PK_A3(J,L)-DSD*PK_A4(J,L))
        call kn_stage_cell('FORMAL_RESULT',ls,merge(2,1,inward),
     1    npo,j,l,vnew,fld(j,l),omega_ray)
	        IF(VNEW .LT. 0.0_LDP .OR. VNEW .NE. VNEW)THEN
	          VNEW=1.0E-30_LDP
	          NNEG=NNEG+1
	          NNG_P=NNG_P+1
	        END IF
	        IF(VNEW .GT. NONMONO_INEXT_CAP)THEN
	          VNEW=NONMONO_INEXT_CAP
	          NCAP=NCAP+1
	          NCP_P=NCP_P+1
	        END IF
!
! KN_SEED_ARM shadow (diagnostic): re-evaluate this update on the
! live state, on the pass-start snapshot, and spatial-live/
! frequency-frozen. DNRM/SIG reuse the production normalisation
! and significance test evaluated on VOLD=FLD(J,L) (the
! not-yet-committed value). Reads only -- the production field,
! ring and stores are untouched.
!
	        IF(L_SEED .AND. KN_DK_RDY .AND. .NOT. L_QP)THEN
	          VOLD=FLD(J,L)
	          DNRM=MAX(ABS(VOLD),1.0E-4_LDP*VMAXF(L))
	          L_SIG=MAX(ABS(VOLD),ABS(VNEW)) .GT.
	1            1.0E-4_LDP*VMAXF(L)
	          CALL KN_SH_CELL(FLD,J,L,VNEW,DNRM,L_SIG)
	        END IF
	        VOLD=FLD(J,L)
	        T1=ABS(VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAXF(L))
	        IF(T1 .GT. RES)THEN
	          WRC_I=J
	          WRC_L=L
	          WRC_ADEL=ABS(VNEW-VOLD)
	        END IF
	        RES=MAX(RES,T1)
	        RES_INT=MAX(RES_INT,T1)
	        RES_FREQ(L)=MAX(RES_FREQ(L),T1)
	        IF(L_QP)CALL KN_Q_ACCUM(T1,ABS(VNEW-VOLD),
	1       MAX(VOLD,ABS(VNEW)).GT.1.0E-4_LDP*VMAXF(L),INWARD)
	        IF(MAX(VOLD,ABS(VNEW)) .GT. 1.0E-4_LDP*VMAXF(L))THEN
	          NTOT_CUR=NTOT_CUR+1
	          IF(L_NOPROBE)CALL NOP_CELL(T1)
	          KN_SGN_SUM=KN_SGN_SUM+
	1           (VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAXF(L))
	          IF(T1 .GT. KN_RAY_TOL_EFF)THEN
	            NBAD_CUR=NBAD_CUR+1
	            IF(.NOT. L_QP)CALL BID_PUSH(J,L,INWARD)
	          END IF
	          IF(PRINT_KNOP_DEBUG .AND. T1 .GT. 0.2_LDP .AND.
	1           NPO .GE. 8 .AND. KN_DUMP_N .LT. 2000)THEN
	            KN_DUMP_N=KN_DUMP_N+1
	            WRITE(LUER,'(A,I4,A,I4,A,I5,A,I5,4(A,ES11.4),3(A,I4))')
	1           ' KNDUMP p=',NPO,' r=',LS,' j=',J,' l=',L,
	2           ' res=',T1,' vo=',VOLD,' vn=',VNEW,
	3           ' gam=',GAM(J,LS),' jp1=',JPR1(J),' jp2=',JPR2(J),
	4           ' nfm=',NFM_L(J)
	          END IF
!
! P2 tracking (KN_ORD_P2DAMP): same per-cell sign-flip test as the
! inward march above, with the same insignificant-cell clear.
!
	          IF(DO_P2)CALL KN_P2_TRACK(P2_SGN(J,L),P2_FLIP(J,L),
	1       P2_DMP(J,L),VOLD,VNEW,FG_ORD_P2N,FG_ORD_P2REL)
	        ELSE
	          IF(DO_P2)CALL KN_P2_CLEAR(P2_SGN(J,L),P2_FLIP(J,L),
	1       P2_DMP(J,L))
	        END IF
!
! Damped commit: only reachable with P2_DMP live, which now
! implies this cell passed the significance test this pass
! (phase 2.29A stale-state fix).
!
	        IF(DO_P2)THEN
	          IF(P2_DMP(J,L) .GT. 0_1)THEN
	            FLD(J,L)=KN_P2_MID(VOLD,VNEW)
	            NP2_CNT=NP2_CNT+1
	          ELSE
	            FLD(J,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	          END IF
	        ELSE
	          FLD(J,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	        END IF
        call kn_stage_cell('RELAXATION_APPLIED',ls,
     1    merge(2,1,inward),npo,j,l,fld(j,l),vold,omega_ray)
	      END DO
	    END DO
	  END IF
!
        call kn_stage_field('FIELD_UPDATE',ls,merge(2,1,inward),
     1    npo,fld,res,omega_ray)
	  NB_O=NBAD_CUR
	  NT_O=NTOT_CUR
!
! WP-2 fresh census, same convention as SWEEP_FLD: the pass's
! stale share of the |Q| donor weight, accumulated by
! KN_FRESH_ACC at each KN_ORD_SPV call.
!
	  IF(FG_FRESH_DIAG .AND. ALLOCATED(KN_FRESH_FR) .AND.
	1    NPO .LE. SIZE(KN_FRESH_FR,1))THEN
	    KN_FRESH_FR(NPO,MERGE(1,2,INWARD),LS)=
	1      FR_ST/MAX(FR_TOT,1.0E-30_LDP)
	    WRITE(LUER,'(A,I4,A,I2,A,I4,A,ES11.4)')
	1      '    fresh r=',LS,' d=',MERGE(1,2,INWARD),' p=',NPO,
	2      ' stale=',KN_FRESH_FR(NPO,MERGE(1,2,INWARD),LS)
	  END IF
!
! KN_PSWEEP_DIAG: the march is complete here (Aitken/AA and the
! exit tests still ahead), so FLD is the raw pass output Y and
! Y-X the complete relaxed-map defect for this pass. The scale is
! the production one the march residual uses: MAX(|X|,1E-4*VMAXF).
! Floor cells still count in the RMS (NFLR records their share);
! only a non-finite delta is excluded, and NNF flags that.
!
	  IF(PSD_ARM .AND. NPO .GE. KN_PSWEEP_PLO .AND.
	1     NPO .LE. KN_PSWEEP_PHI .AND. PSD_N .LT. PSD_NMAX)THEN
	    PSD_N=PSD_N+1
	    PSD_DMAX=0.0_LDP
	    PSD_DABS=0.0_LDP
	    PSD_DRMS=0.0_LDP
	    PSD_JMX=0
	    PSD_LMX=0
	    PSD_NV=0_8
	    PSD_NFLR=0_8
	    PSD_NNF=0_8
	    DO L=1,NCF
	      DO J=1,NI
	        PSD_T1=FLD(J,L)-PSD_X(J,L)
	        PSD_T3=MAX(ABS(PSD_X(J,L)),1.0E-4_LDP*VMAXF(L))
	        IF(PSD_T1 .NE. PSD_T1 .OR.
	1           ABS(PSD_T1) .GT. 0.5_LDP*HUGE(PSD_T1))THEN
	          PSD_NNF=PSD_NNF+1_8
	        ELSE
	          PSD_T2=ABS(PSD_T1)/PSD_T3
	          PSD_DRMS=PSD_DRMS+PSD_T2*PSD_T2
	          PSD_NV=PSD_NV+1_8
	          IF(PSD_T2 .GT. PSD_DMAX)THEN
	            PSD_DMAX=PSD_T2
	            PSD_DABS=ABS(PSD_T1)
	            PSD_JMX=J
	            PSD_LMX=L
	          END IF
	          IF(ABS(PSD_X(J,L)) .LT. 1.0E-4_LDP*VMAXF(L))
	1           PSD_NFLR=PSD_NFLR+1_8
	        END IF
	      END DO
	    END DO
	    IF(PSD_NV .GT. 0_8)PSD_DRMS=SQRT(PSD_DRMS/PSD_NV)
	    PSD_REC(PSD_N,1)=DBLE(NPO)
	    PSD_REC(PSD_N,2)=PSD_OMG0
	    PSD_REC(PSD_N,3)=OMEGA_RAY
	    PSD_REC(PSD_N,4)=RES
	    PSD_REC(PSD_N,5)=PSD_DMAX
	    PSD_REC(PSD_N,6)=PSD_DRMS
	    PSD_REC(PSD_N,7)=PSD_DABS
	    PSD_REC(PSD_N,8)=DBLE(PSD_JMX)
	    PSD_REC(PSD_N,9)=DBLE(PSD_LMX)
	    PSD_REC(PSD_N,10)=DBLE(NBAD_CUR)
	    PSD_REC(PSD_N,11)=DBLE(NTOT_CUR)
	    PSD_REC(PSD_N,12)=DBLE(PSD_NV)
	    PSD_REC(PSD_N,13)=DBLE(PSD_NFLR)
	    PSD_REC(PSD_N,14)=DBLE(PSD_NNF)
	    PSD_REC(PSD_N,15)=DBLE(NCP_P)
	    PSD_REC(PSD_N,16)=DBLE(NNG_P)
	    PSD_REC(PSD_N,17)=-9.0_LDP
	    PSD_REC(PSD_N,18)=-9.0_LDP
	    IF(PSD_JMX .GT. 0)THEN
	      PSD_REC(PSD_N,17)=SIGN(1.0_LDP,GAM(PSD_JMX,LS))
	      IF(PSD_JMX .LE. SIZE(NFM_L))
	1       PSD_REC(PSD_N,18)=DBLE(NFM_L(PSD_JMX))
	    END IF
	    IF(KN_PSWEEP_SNAP .AND. NPO .LE. KN_PSWEEP_SNHI)THEN
!$OMP CRITICAL (KN_PSD_IO)
	      WRITE(PSD_FN,'(A,I4.4,A,I4.4,A)')
	1      'KN_PSWEEP_XY_r',LS,'_p',NPO,'.bin'
	      OPEN(UNIT=87,FILE=PSD_FN,FORM='UNFORMATTED',
	1         STATUS='REPLACE',ACTION='WRITE',IOSTAT=IOS)
	      IF(IOS .EQ. 0)THEN
	        WRITE(87)NI,NCF,LS,NPO,INWARD
	        WRITE(87)PSD_X(1:NI,1:NCF)
	        WRITE(87)FLD(1:NI,1:NCF)
	        CLOSE(87)
	      END IF
!$OMP END CRITICAL (KN_PSD_IO)
	    END IF
	  END IF
!
! Newest history residual r_k = g(x_k)-x_k (the pass delta). On a
! rejected-mix pass the pair is discarded with the history below.
!
	  IF(DO_AA .AND. .NOT. AA_OFF .AND. ALLOCATED(AA_XH))
	1    AA_RH(1:NI,1:NCF,1)=FLD(1:NI,1:NCF)-AA_XH(1:NI,1:NCF,1)
!
! Residual acceptance for the pending AA mix: if this pass did not
! improve on the pre-mix residual, the accelerated iterate was
! harmful. Restore the pre-mix field (the slot-2 map output),
! clear the history and stop mixing this solve. Checked before
! the divergence exit so a poisoned candidate is rejected instead
! of marking the ray diverged.
!
	  IF(AA_PEND)THEN
	    AA_PEND=.FALSE.
	    IF(RES .NE. RES .OR. RES .GT. AA_REF)THEN
	      FLD(1:NI,1:NCF)=AA_XH(1:NI,1:NCF,2)+AA_RH(1:NI,1:NCF,2)
	      RES=AA_REF
	      NH_AA=0
	      AA_OFF=.TRUE.
!$OMP CRITICAL (KN_AA_UPD)
	      KN_AA_REJ=KN_AA_REJ+1
!$OMP END CRITICAL (KN_AA_UPD)
!
! edited 17-Oct-2026: NB_O/NT_O were latched from the
! rejected-mix pass above; the bulk-exit census must describe the
! restored iterate. The slot-2 history pair is exactly the accepted
! step (x_pre = AA_XH(2), g(x_pre)-x_pre = AA_RH(2)), so rebuild the
! census with the same significance floor and tolerance the march
! used. Only reachable under [KN_ORD_AA]=T (default F).
!
	      NBAD_CUR=0
	      NTOT_CUR=0
	      IF(.NOT. L_QP .AND. KN_BADID_ON .AND.
	1      ALLOCATED(KN_BADRAY))
	2      KN_BADRAY(LS,MERGE(1,2,INWARD))%N=0_8
	      DO L=1,NCF
	        DO J=1,NI
	          T1=ABS(AA_RH(J,L,2))/
	1             MAX(ABS(AA_XH(J,L,2)),1.0E-4_LDP*VMAXF(L))
	          IF(MAX(ABS(AA_XH(J,L,2)),
	1             ABS(AA_XH(J,L,2)+AA_RH(J,L,2))) .GT.
	2             1.0E-4_LDP*VMAXF(L))THEN
	            NTOT_CUR=NTOT_CUR+1
	            IF(T1 .GT. KN_RAY_TOL_EFF)THEN
	              NBAD_CUR=NBAD_CUR+1
	              IF(.NOT. L_QP)CALL BID_PUSH(J,L,INWARD)
	            END IF
	          END IF
	        END DO
	      END DO
	      NB_O=NBAD_CUR
	      NT_O=NTOT_CUR
	    END IF
	  END IF
!
! Same divergence containment, relaxation adaptation and exits as
! SWEEP_FLD. The residual history is now a single sequence (no
! direction parity), so same-direction bookkeeping reduces to the
! previous pass.
!
! Phase 2.16 split, as in SWEEP_FLD: non-finite/negative residual
! -> invalid state (INVR=3); finite blow-up -> DIVERGENCE.
!
	  IF(RES .NE. RES .OR. .NOT.(ABS(RES) .LE. HUGE(RES)) .OR.
	1     RES .LT. 0.0_LDP)THEN
	    INVR=3
	    DIVERGED=.TRUE.
	    IXIT=5
	    EXIT
	  END IF
	  IF(NPO .GE. 3 .AND. RES .GT. 1.0E+3_LDP*BEST_RES)THEN
	    DIVERGED=.TRUE.
	    IXIT=5
	    EXIT
	  END IF
!
! KN_Q_RESID verify pass (diagnostic): same one-pass exit as
! SWEEP_FLD -- L_QP stops after the first completed pass so the
! caller can measure the map residual on a scratch field without
! touching KN_RES_PASS or the RHO_WIN contraction samples.
!
	  IF(L_QP)THEN
	    IXIT=9
	    EXIT
	  END IF
!
! KN_RES_PASS feeds the INEXT_RELAX spectral-radius estimate; a
! diverging pass's residual must not enter it (audit A3).
!
	  IF(ALLOCATED(KN_RES_PASS) .AND. .NOT. HOTMODE)THEN
	    IF(NPO .LE. SIZE(KN_RES_PASS))THEN
!$OMP CRITICAL (KN_RES_UPD)
	      KN_RES_PASS(NPO)=MAX(KN_RES_PASS(NPO),RES)
!$OMP END CRITICAL (KN_RES_UPD)
	    END IF
	  END IF
!
! W3 (17-Oct-2026): best-pass census, same role as SWEEP_FLD --
! stall/cap exits carry the last-pass NB_O; the gate reads
! MIN(GS_NBAD, GS_NBAD_BLK).
!
	  IF(RES .LT. BEST_RES)THEN
	    BEST_RES=RES
	    BEST_NB=NBAD_CUR
	    BEST_NT=NTOT_CUR
	  END IF
	  IF(RES_PREV(1) .GT. 0.0_LDP)THEN
	    RATIO_OM=RES/RES_PREV(1)
	    NOP_RAT_FRESH=.TRUE.
!
! Same-map contraction sample for the refresh-level estimator
! (audit A1). Single-sequence baseline NPO-1, so the seed-transient
! floor is NPO>=4; hot-mode passes run a window-restricted map.
!
	    IF(NPO .GE. 4 .AND. .NOT. HOTMODE .AND.
	1     ABS(RATIO_OM) .LE. HUGE(RATIO_OM))THEN
	      RHO_WIN(1:5)=RHO_WIN(2:6)
	      RHO_WIN(6)=RATIO_OM
	    END IF
!
! Oscillation detector: on a period-2 limit cycle (lambda ~ -1,
! observed on the compressing hot blocks at a fluctuating ~0.4
! residual plateau) the signed per-cell residual sum flips sign
! every pass. A monotone marginal mode (lambda ~ +0.99) keeps its
! sign and is left to the stall/patience exits -- damping it would
! only slow a contracting tail.
!
	    IF(KN_SGN_PREV .NE. 0.0_LDP .AND.
	1     KN_SGN_SUM*KN_SGN_PREV .LT. 0.0_LDP)THEN
	      NOSC=NOSC+1
	    ELSE
	      NOSC=0
	    END IF
	    KN_SGN_PREV=KN_SGN_SUM
!
! phase 2.29A diagnostic split: whether the pinning residual sits
! on a boundary-assigned row or a marched interior cell.
!
	    IF(PRINT_KNOP_DEBUG)THEN
	      WRITE(LUER,'(A,I4,A,I5,A,I5,3(A,ES11.4))')
	1      ' KNPASS p=',NPO,' r=',LS,' res_i=',RES_INT,
	2      ' res_b=',RES_BND,' res=',RES
	    END IF
!
! edited 14-Oct-2026: same seed-transient floor as
! SWEEP_FLD -- here the residual history is a single sequence, so
! the baseline is NPO-1 and the floor is NPO>=4 (a baseline from
! passes 1-2 is still the seed transient). Applies to the
! growth-ratio and the sign-flip damping branches alike.
!
	    IF(RATIO_OM .GT. 1.05_LDP .AND. NPO .GE. 4)THEN
	      T4=OMEGA_RAY
	      OMEGA_RAY=MAX(0.45_LDP,OMEGA_RAY*0.7_LDP)
	    ELSE IF(RATIO_OM .LT. 0.5_LDP)THEN
	      T4=OMEGA_RAY
	      OMEGA_RAY=MIN(1.0_LDP,OMEGA_RAY*1.15_LDP)
	    ELSE IF(NOSC .GE. 2 .AND. NPO .GE. 4 .AND.
	1       OMEGA_RAY .GT. 0.45_LDP)THEN
!
! Consecutive sign flips in the flat band: a -1 mode under an
! under-relaxed update has |1-2*OMEGA|<1, so decaying OMEGA
! converges it to the same fixed point -- no clamping involved.
!
	      T4=OMEGA_RAY
	      OMEGA_RAY=MAX(0.45_LDP,OMEGA_RAY*0.7_LDP)
	    ELSE
	      T4=0.0_LDP
	    END IF
!
! An OMEGA_RAY change alters the relaxed map. Stored pass deltas
! are omega*(F(x)-x), so for the affine refresh map a rescale to
! the new omega keeps the history pairs consistent instead of
! restarting it. The same applies to the Aitken delta history
! (DLT_PRV, KN_ORD_AITKEN): an unscaled DEL_OLD/DEL_CUR pair across
! an omega change mixes two different maps, so the geometric-tail
! assumption behind the extrapolation only holds piecewise.
!
	    IF(T4 .GT. 0.0_LDP)THEN
	      IF(NH_AA .GT. 0 .AND. ALLOCATED(AA_XH))
	1        AA_RH(1:NI,1:NCF,1:NH_AA)=
	2        AA_RH(1:NI,1:NCF,1:NH_AA)*OMEGA_RAY/T4
	      IF(ALLOCATED(DLT_PRV))
	1        DLT_PRV(1:NI,1:NCF)=DLT_PRV(1:NI,1:NCF)*OMEGA_RAY/T4
	    END IF
	    IF(NPO .GE. 8)THEN
	      IF(RATIO_OM .GT. KN_RAY_STALL)THEN
	        NSTALL=NSTALL+1
	      ELSE
	        NSTALL=0
	      END IF
!
! W6 (17-Oct-2026, [FG_PLATEAU_DET], default T): ORD's residual is
! a single sequence, so the plateau test runs on consecutive
! passes: three ratios in [0.95,1.05] is flat, and two straight
! >0.95 ratios ending above 0.98 is the stagnation the same-
! direction-only counter can ride past.
!
	      IF(FG_PLATEAU_DET)THEN
	        IF(ABS(RATIO_OM-1.0_LDP) .LT. 0.05_LDP)THEN
	          NPLAT=NPLAT+1
	        ELSE
	          NPLAT=0
	        END IF
	        IF(NPLAT .GE. 3)THEN
	          NSTALL=MAX(NSTALL,2)
	          L_PLAT=.TRUE.
	        END IF
	        IF(RATIO_OM .GT. 0.98_LDP .AND.
	1         RATIO_PV .GT. 0.95_LDP)NSTALL=MAX(NSTALL,2)
	      END IF
	      RATIO_PV=RATIO_OM
	    END IF
	  END IF
	  RES_PREV(1)=RES
	  IF(LS .EQ. KN_RDUMP_LS .OR. LS .EQ. KN_RDUMP_LS2 .OR.
	1     LS .EQ. KN_RDUMP_LS3)CALL KN_OMG_DUMP(LS,
	2     MERGE(2,1,INWARD),NPO,OMG_USED,OMEGA_RAY,RES,
	3     RATIO_OM,NOSC)
	  IF(WRC_I .EQ. WRC_PI .AND. WRC_L .EQ. WRC_PL .AND.
	1    WRC_I .GT. 0)THEN
	    WRC_SAME=WRC_SAME+1
	  ELSE
	    WRC_SAME=1
	  END IF
	  WRC_PI=WRC_I; WRC_PL=WRC_L
!
! KN_NOCP_PROBE (diagnostic, phase 5.2): record this completed
! pass before the exit tests. Phase 5.3R removed the forced-clean
! .NOT. HAS_CP shortcut that used to sit here: it overwrote the
! measured pass-2 residual with RES=0/RES_FREQ=0 and exited with
! IXIT=0, so a ray whose ordered march still moved (the lagged
! C-corner of Paper II Eqs 31-32 keeps a genuine cross-pass
! dependency even with no compressing cells) was committed as
! converged. Probe and ordinary rays now share the same measured
! exits below; L_NOPROBE only records telemetry and suppresses
! store writes.
!
	  IF(L_NOPROBE)CALL NOP_PASS(NPO,RES,INWARD,HOTMODE,FLD,L_QP)
!
! L_CONT_READY: same minimum-continuation rule as SWEEP_FLD --
! convergence exits reopen only after KN_CONT_NP passes. The
! DIVERGED/non-finite exits above stay armed throughout.
!
	  L_CONT_READY=.NOT. L_CONT .OR. NPO .GE. KN_CONT_NP
	  IF(RES .LT. KN_RAY_TOL_EFF .AND. L_CONT_READY)THEN
	    CLEAN_EXIT=.TRUE.
	    IXIT=1
	    EXIT
	  END IF
! [FG_BULK_CONTR]: same ordering fix as SWEEP_FLD -- the bulk exit
! must not fire on a noncontracting pass sequence; RATIO_OM here is
! the consecutive-pass ratio. [KN_RAY_BULK_TOL] floors the exit on
! the residual here too (edited 20-Oct-2026). Edited 20-Nov-2026
! [Phase 2.14]: BULK_TOL=0 must disable this exit, not bypass the
! floor -- the <=0 short-circuit let a ray exit 'converged' at
! RES=8.3E-3 vs TOL=2E-3 (bad-fraction 41/6227) and the commit gate
! then wrote it as converged. The bad-count test is a subset
! criterion; only a positive floor documents how much residual the
! bulk rule may accept.
!
	  IF(L_CONT_READY .AND. NPO .GE. 6 .AND. NT_O .GT. 0 .AND.
	1     NB_O .LE. MAX(50_8,NT_O/1000) .AND.
	2     (.NOT. FG_BULK_CONTR .OR. RATIO_OM .LE. KN_RAY_STALL)
	3     .AND. (KN_RAY_BULK_TOL .GT. 0.0_LDP .AND.
	4      RES .LE. KN_RAY_BULK_TOL))THEN
	    IXIT=2
	    EXIT
	  END IF
!
! W7 (17-Oct-2026): hot-pass extension, same rule as SWEEP_FLD --
! a stall/cap exit with residual left only inside a contiguous
! hot-frequency run continues restricted to that window.
!
	  IF(NSTALL .GE. 2 .AND. .NOT. L_CONT)THEN
	    IF(.NOT. HOTMODE .AND. TRY_HOT())THEN
	      HOTMODE=.TRUE.
	    ELSE
	      IXIT=3
	      IF(L_PLAT)IXIT=6
	      EXIT
	    END IF
	  END IF
	  IF(NPO .GE. NP_EFF)THEN
	    IF(.NOT. HOTMODE .AND. TRY_HOT())THEN
	      HOTMODE=.TRUE.
	    ELSE
	      IXIT=4
	      EXIT
	    END IF
	  END IF
!
! Aitken delta-squared on the pass iterate (KN_ORD_AITKEN). Applied
! only to cells whose last pass still moved by more than the march
! tolerance (the above-tolerance overwrite criterion) and whose two
! consecutive deltas show local contraction |d_n|<|d_{n-1}| --
! expanding or sign-incoherent cells are skipped, and the
! extrapolated value is kept only if finite, positive and below the
! store cap. Passes 1-2 just build the delta history (the seed ->
! pass-1 transient is not a usable contraction estimate); the
! committed iterate is the extrapolated one, so the SPW ring's
! lagged corner terms read a consistent lagged state on the next
! pass either way.
!
	  IF(DO_AIT)THEN
	    DO L=1,NCF
	      DO J=1,NI
	        DEL_CUR=FLD(J,L)-FLD_PRV(J,L)
	        DEL_OLD=DLT_PRV(J,L)
	        IF(NPO .GE. 3 .AND.
	1         ABS(FLD(J,L)) .GT. 1.0E-4_LDP*VMAXF(L) .AND.
	2         ABS(DEL_CUR) .GT. KN_RAY_TOL_EFF*ABS(FLD(J,L)) .AND.
	3         ABS(DEL_CUR) .LT. ABS(DEL_OLD) .AND.
	4         ABS(DEL_CUR-DEL_OLD) .GT.
	5         1.0E-30_LDP*VMAXF(L))THEN
	          XACC=FLD(J,L)-DEL_CUR*DEL_CUR/(DEL_CUR-DEL_OLD)
	          IF(XACC .GE. 0.0_LDP .AND. XACC .EQ. XACC .AND.
	1             XACC .LE. NONMONO_INEXT_CAP)FLD(J,L)=XACC
	        END IF
	        DLT_PRV(J,L)=DEL_CUR
	        FLD_PRV(J,L)=FLD(J,L)
	      END DO
	    END DO
	  END IF
!
! Safeguarded type-II Anderson mix (KN_ORD_AA). Design follows
! the MOM refresh AA (mom_j_cmf_nonmono_v1.f): the Gram system is
! built on residuals weighted by the same normalisation as the
! march metric (1/MAX(|x|,1E-4*column peak)); cells outside the
! affine regime (weighted residual/secant > AA_GCAP) are excluded
! from the fit and keep the raw map output. A small ridge keeps
! gamma bounded on near-dependent secants; the mixed correction is
! vetoed when non-finite or >1E3||f|| (a marginal mode needs a step
! of order ||f||/(1-lambda), so the MOM-style ||corr||>||f|| bound
! would reject every useful mix); the per-cell step is capped at
! 10|r| and non-positive outputs fall back to the map output.
! An applied mix sets AA_PEND; the next pass either confirms it
! (RES<=AA_REF) or rolls back above.
!
	  IF(DO_AA .AND. .NOT. AA_OFF .AND. ALLOCATED(AA_XH) .AND.
	1     NH_AA .GE. 2)THEN
	    MP_AA=NH_AA-1
	    GRM_AA=0.0_LDP
	    BRH_AA=0.0_LDP
	    NAA_SKIP=0_8
	    DO L=1,NCF
	      TCOL=MAX(MAXVAL(ABS(FLD(1:NI,L))),1.0E-28_LDP)
	      DO J=1,NI
	        WV=1.0_LDP/MAX(ABS(AA_XH(J,L,1)),1.0E-4_LDP*TCOL)
	        SC=AA_RH(J,L,1)*WV
	        T1=ABS(SC)
	        DO JJ=1,MP_AA
	          T1=MAX(T1,ABS(AA_RH(J,L,1)-AA_RH(J,L,JJ+1))*WV)
	        END DO
	        IF(T1 .GT. AA_GCAP)THEN
	          NAA_SKIP=NAA_SKIP+1
	          CYCLE
	        END IF
	        DO JJ=1,MP_AA
	          XV=(AA_RH(J,L,1)-AA_RH(J,L,JJ+1))*WV
	          BRH_AA(JJ)=BRH_AA(JJ)+XV*SC
	          DO KK=1,JJ
	            GRM_AA(KK,JJ)=GRM_AA(KK,JJ)+
	1             XV*(AA_RH(J,L,1)-AA_RH(J,L,KK+1))*WV
	          END DO
	        END DO
	      END DO
	    END DO
	    DO JJ=1,MP_AA
	      DO KK=JJ+1,MP_AA
	        GRM_AA(JJ,KK)=GRM_AA(KK,JJ)
	      END DO
	    END DO
	    DTR=0.0_LDP
	    DO JJ=1,MP_AA
	      DTR=MAX(DTR,GRM_AA(JJ,JJ))
	    END DO
	    DTR=1.0E-8_LDP*MAX(DTR,1.0E-30_LDP)
	    DO JJ=1,MP_AA
	      GRM_AA(JJ,JJ)=GRM_AA(JJ,JJ)+DTR
	    END DO
	    WGR_AA(1:MP_AA,1:MP_AA)=GRM_AA(1:MP_AA,1:MP_AA)
	    WBR_AA(1:MP_AA)=BRH_AA(1:MP_AA)
	    IF(INT(NI,8)*INT(NCF,8)-NAA_SKIP .LT.
	1       MAX(100_8,INT(NI,8)*INT(NCF,8)/1000))THEN
	      INFO_AA=-999
	    ELSE
	      CALL DGESV(MP_AA,1,WGR_AA,8,IPIV_AA,WBR_AA,8,INFO_AA)
	    END IF
	    IF(INFO_AA .NE. 0)THEN
!$OMP CRITICAL (KN_AA_UPD)
	      KN_AA_SNG=KN_AA_SNG+1
!$OMP END CRITICAL (KN_AA_UPD)
	    ELSE
	      GAM_AA(1:MP_AA)=WBR_AA(1:MP_AA)
	      FNRM=0.0_LDP
	      DNRM=0.0_LDP
	      DO L=1,NCF
	        TCOL=MAX(MAXVAL(ABS(FLD(1:NI,L))),1.0E-28_LDP)
	        DO J=1,NI
	          WV=1.0_LDP/MAX(ABS(AA_XH(J,L,1)),1.0E-4_LDP*TCOL)
	          IF(ABS(AA_RH(J,L,1))*WV .GT. AA_GCAP)CYCLE
	          FNRM=FNRM+(AA_RH(J,L,1)*WV)**2
	          SC=0.0_LDP
	          DO JJ=1,MP_AA
	            SC=SC+GAM_AA(JJ)*(FLD(J,L)-AA_XH(J,L,JJ+1)-
	1             AA_RH(J,L,JJ+1))*WV
	          END DO
	          DNRM=DNRM+SC*SC
	        END DO
	      END DO
	      FNRM=SQRT(FNRM)
	      DNRM=SQRT(DNRM)
!
! The MOM refresh vetoes ||corr||>||f||, but that bound is wrong for
! the regime this accelerator targets here: on a cell contracting at
! rate lambda the distance to the fixed point is |r|/(1-lambda), so
! the correct AA step exceeds ||f|| by ~1/(1-lambda). The marginal
! KNOP rays measure lambda~0.98-0.99 (50-100x ||f||); the strict veto
! rejected nearly every mix on the armed sweep (vetoed ~3x applied) and
! AA could never act on the modes it was built for. The bound is
! still needed against ill-conditioned gamma garbage, so veto only
! non-finite or >1E3*||f|| corrections (lambda>0.999 -- beyond what
! KN_RAY_MAXPASS could converge anyway). The 10|r| per-cell cap and
! the residual rollback remain the real safeguards.
!
	      IF(DNRM .NE. DNRM .OR. DNRM .GT. 1.0E+3_LDP*FNRM)THEN
!$OMP CRITICAL (KN_AA_UPD)
	        KN_AA_VETO=KN_AA_VETO+1
!$OMP END CRITICAL (KN_AA_UPD)
	      ELSE
	        DO L=1,NCF
	          TCOL=MAX(MAXVAL(ABS(FLD(1:NI,L))),1.0E-28_LDP)
	          DO J=1,NI
	            WV=1.0_LDP/MAX(ABS(AA_XH(J,L,1)),1.0E-4_LDP*TCOL)
	            IF(ABS(AA_RH(J,L,1))*WV .GT. AA_GCAP)CYCLE
	            XV=0.0_LDP
	            DO JJ=1,MP_AA
	              XV=XV+GAM_AA(JJ)*(FLD(J,L)-AA_XH(J,L,JJ+1)-
	1               AA_RH(J,L,JJ+1))
	            END DO
	            T4=FLD(J,L)
	            XV=T4-XV
	            T3=1.0E+1_LDP*MAX(ABS(AA_RH(J,L,1)),
	1             1.0E-4_LDP*TCOL)
	            STEP=T4-XV
	            IF(ABS(STEP) .GT. T3)XV=T4-SIGN(T3,STEP)
	            IF(XV .LE. 0.0_LDP .AND. T4 .GT. 0.0_LDP)XV=T4
	            IF(XV .GT. NONMONO_INEXT_CAP)XV=NONMONO_INEXT_CAP
	            FLD(J,L)=XV
	          END DO
	        END DO
	        AA_PEND=.TRUE.
	        AA_REF=RES
!$OMP CRITICAL (KN_AA_UPD)
	        KN_AA_APP=KN_AA_APP+1
!$OMP END CRITICAL (KN_AA_UPD)
	      END IF
	    END IF
	  END IF
	END DO
!
! KN_PSWEEP_DIAG: flush one buffered line per captured pass under
! CRITICAL so armed rays on other threads cannot interleave. The
! solve-end NPO/IXIT are written with every record so partial
! and completed sequences are distinguishable; a failed open
! drops the diagnostic write only.
!
	IF(PSD_ARM)THEN
	  IF(INWARD)THEN
	    PSD_CH='M'
	  ELSE
	    PSD_CH='P'
	  END IF
!$OMP CRITICAL (KN_PSD_IO)
	  OPEN(UNIT=87,FILE='KN_PSWEEP_DIAG.dat',POSITION='APPEND',
	1     STATUS='UNKNOWN',ACTION='WRITE',IOSTAT=IOS)
	  IF(IOS .EQ. 0)THEN
	    DO JW=1,PSD_N
	      WRITE(87,*)'PSD',LS,PSD_CH,INT(LEDG_N_RF),NPO,IXIT,
	1       (PSD_REC(JW,KW),KW=1,18)
	    END DO
	    CLOSE(87)
	  END IF
!$OMP END CRITICAL (KN_PSD_IO)
	  DEALLOCATE(PSD_X,PSD_REC)
	END IF
!
	DEALLOCATE(VMAXF)
	IF(DO_AIT)DEALLOCATE(FLD_PRV,DLT_PRV)
	IF(DO_P2)DEALLOCATE(P2_SGN,P2_FLIP,P2_DMP)
	IF(ALLOCATED(AA_XH))DEALLOCATE(AA_XH)
	IF(ALLOCATED(AA_RH))DEALLOCATE(AA_RH)
	IF(CLEAN_EXIT)NB_O=0
!
! W3 (17-Oct-2026): export the best-pass census -- the gate takes
! MIN(GS_NBAD, GS_NBAD_BLK) for stall/cap exits.
!
	NB_B=BEST_NB
	NT_B=BEST_NT
	IF(CLEAN_EXIT)NB_B=0_8
!
! Export the median consecutive-pass contraction ratio, same role
! as the SWEEP_FLD tail (audit A1).
!
	NRHO=0
	DO JW=1,6
	  IF(RHO_WIN(JW) .GT. 0.0_LDP)THEN
	    NRHO=NRHO+1
	    RHO_SRT(NRHO)=RHO_WIN(JW)
	  END IF
	END DO
	IF(NRHO .GT. 0)THEN
	  DO JW=1,NRHO-1
	    DO KW=JW+1,NRHO
	      IF(RHO_SRT(KW) .LT. RHO_SRT(JW))THEN
	        TW=RHO_SRT(JW)
	        RHO_SRT(JW)=RHO_SRT(KW)
	        RHO_SRT(KW)=TW
	      END IF
	    END DO
	  END DO
	  IF(INWARD)THEN
	    RHO_M=RHO_SRT((NRHO+1)/2)
	  ELSE
	    RHO_P=RHO_SRT((NRHO+1)/2)
	  END IF
	END IF
!
! Same-census clamp export (audit C1): NCP_P/NNG_P hold this
! solve's last-pass cap/floor events; the refresh gate divides
! their sum by the last-pass cell census, so the units match.
!
	IF(INWARD)THEN
	  NCL_M=NCP_P
	  NNL_M=NNG_P
	ELSE
	  NCL_P=NCP_P
	  NNL_P=NNG_P
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! Rebuild the per-frequency discretisation on this ray: ray-point
! opacity/emissivity (same monotone-cubic kernels as the sweep),
! chi_hat/Q/source and the DTAU/E/A short-characteristics
! coefficients. Mirrors the in-sweep INTEGRAL branch exactly.
! ----------------------------------------------------------------
	SUBROUTINE BUILD_FREQ(L)
	INTEGER L
!
! The branch and the reused scalar temporaries in the original single
! loop created an assumed output dependence that blocked vectorisation,
! so every EXP ran scalar (verified with -qopt-report); the identical
! in-sweep loop does vectorise. Split into branch-free loops over
! T1V and the cubic evaluations. Ray points coinciding with grid
! nodes (IGRD, built once per ray) then take the tabulated values
! exactly, as before.
!
	DO I=1,NI
	  T1V(I)=LOG(R_RAY(I,LS)/R_EXT(RAY_PNT(I,LS)))
	END DO
	DO I=1,NI
	  K=RAY_PNT(I,LS)
	  CHI_L(I)=EXP(((KN_CHI_COEF(K,1,L)*T1V(I)+
	1       KN_CHI_COEF(K,2,L))*T1V(I)+KN_CHI_COEF(K,3,L))*T1V(I)+
	1       KN_CHI_COEF(K,4,L))
	  ETA_L(I)=EXP(((KN_ETA_COEF(K,1,L)*T1V(I)+
	1       KN_ETA_COEF(K,2,L))*T1V(I)+KN_ETA_COEF(K,3,L))*T1V(I)+
	1       KN_ETA_COEF(K,4,L))
	  DCHR_L(I)=(3.0_LDP*KN_CHI_COEF(K,1,L)*T1V(I)+
	1       2.0_LDP*KN_CHI_COEF(K,2,L))*T1V(I)+KN_CHI_COEF(K,3,L)
	  DCHR_L(I)=DCHR_L(I)*CHI_L(I)/R_RAY(I,LS)
	END DO
	DO JPT=1,NGRD
	  I=IGRD(JPT)
	  K=RAY_PNT(I,LS)
	  CHI_L(I)=DBLE(KN_CHI_EXT(K,L))
	  ETA_L(I)=DBLE(KN_ETA_EXT(K,L))
	  DCHR_L(I)=KN_CHI_COEF(K,3,L)*CHI_L(I)/R_RAY(I,LS)
	END DO
!
! First frequency: expanding cells keep zero blue-edge inflow
! (Q_L=0, matching the in-sweep INIT branch). Compressing cells
! instead keep their chi_hat/Q coupling to the lagged redder bin --
! the in-sweep INIT fix: forcing Q=0 there dropped the advective
! outflow from the bluest bin and left the refresh and sweep
! disagreeing at the band edge. DLNM_L comes from MATCH_FREQ(L=1)
! so the matched span applies here too.
!
	IF(L .EQ. 1)THEN
	  CALL MATCH_FREQ(L)
	  DO I=1,NI
	    IF(.NOT.(ABS(CHI_L(I)) .LE. HUGE(CHI_L(I))) .OR.
	1      CHI_L(I) .LT. 1.0E-30_LDP)THEN
	      IF(.NOT.(ABS(CHI_L(I)) .LE. HUGE(CHI_L(I))))THEN
	        DIVERGED=.TRUE.; INVR=7
	      END IF
	      CHI_L(I)=1.0E-30_LDP
	    END IF
	    IF(.NOT.(ABS(ETA_L(I)) .LE. HUGE(ETA_L(I))))THEN
	      ETA_L(I)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(GAM(I,LS)) .LE. HUGE(GAM(I,LS))))THEN
	      GAM(I,LS)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(GAM_MAG(I,LS)) .LE. HUGE(GAM_MAG(I,LS))))THEN
	      GAM_MAG(I,LS)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(dGAMdR(I,LS)) .LE. HUGE(dGAMdR(I,LS))))THEN
	      dGAMdR(I,LS)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	  END DO
	  DO I=1,NI
	    Q_L(I)=0.0_LDP
	    IF(GAM(I,LS) .LT. 0.0_LDP .AND. KN_RF_COUPLING(I,L))THEN
	      DLN=DLNM_L(I)
!
! A non-positive matched span is a degenerate frequency grid -- the
! 1/DLN term would be infinite or signed. Flag the build as failed
! the same way the value guards do; the floor only keeps the locals
! finite for the abandoned solve.
!
	      IF(.NOT.(DLN .GT. 0.0_LDP))THEN
	        DLN=1.0E-30_LDP
	        DIVERGED=.TRUE.; INVR=8
	      END IF
	      CHI_L(I)=CHI_L(I)+GAM_MAG(I,LS)/DLN
	      DCHR_L(I)=DCHR_L(I)-dGAMdR(I,LS)/DLN
	    END IF
	  END DO
	  DO I=1,NI
	    IF(.NOT.(ABS(CHI_L(I)) .LE. HUGE(CHI_L(I))) .OR.
	1      CHI_L(I) .LT. 1.0E-30_LDP)THEN
	      IF(.NOT.(ABS(CHI_L(I)) .LE. HUGE(CHI_L(I))))THEN
	        DIVERGED=.TRUE.; INVR=7
	      END IF
	      CHI_L(I)=1.0E-30_LDP
	    END IF
	    IF(.NOT.(ABS(DCHR_L(I)) .LE. HUGE(DCHR_L(I))))THEN
	      DCHR_L(I)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	  END DO
	  DO I=1,NI
	    IF(GAM(I,LS) .LT. 0.0_LDP .AND. KN_RF_COUPLING(I,L))THEN
	      DLN=DLNM_L(I)
	      IF(.NOT.(DLN .GT. 0.0_LDP))THEN
	        DLN=1.0E-30_LDP
	        DIVERGED=.TRUE.; INVR=8
	      END IF
	      Q_L(I)=GAM(I,LS)/(DLN*CHI_L(I))
	    END IF
	    SR_L(I)=ETA_L(I)/CHI_L(I)
	  END DO
	  DO I=1,NI
	    IF(.NOT.(ABS(Q_L(I)) .LE. HUGE(Q_L(I))))THEN
	      Q_L(I)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(SR_L(I)) .LE. HUGE(SR_L(I))))THEN
	      SR_L(I)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	  END DO
	ELSE
!
! The matched compressing slot/span (offset 1 and KN_DLN_N(L) when
! DO_NONMONO_FREQ_MATCH is off) is filled per frequency before the
! coefficient loops read it.
!
	  CALL MATCH_FREQ(L)
!
! KN_RF_COUPLING gates the +|GAM|/DLN term for compressing cells:
! where SRC_PRIME cannot read an upwind donor the outflow is dropped
! with the inflow, mirroring the sweep's KN_COUPLING_OK. The DLN
! floor matches the in-sweep chi_hat loop -- a non-positive span
! would otherwise poison chi_hat while its own guards passed.
!
	  DO I=1,NI
	    DLN=DLNM_L(I)
	    IF(.NOT.(DLN .GT. 0.0_LDP))THEN
	      DLN=1.0E-30_LDP
	      DIVERGED=.TRUE.; INVR=8
	    END IF
	    IF(KN_RF_COUPLING(I,L))THEN
	      Q_L(I)=GAM_MAG(I,LS)/DLN
	      CHI_L(I)=CHI_L(I)+Q_L(I)
	    END IF
	  END DO
	  DO I=1,NI
	    IF(.NOT.(ABS(CHI_L(I)) .LE. HUGE(CHI_L(I))) .OR.
	1      CHI_L(I) .LT. 1.0E-30_LDP)THEN
	      IF(.NOT.(ABS(CHI_L(I)) .LE. HUGE(CHI_L(I))))THEN
	        DIVERGED=.TRUE.; INVR=7
	      END IF
	      CHI_L(I)=1.0E-30_LDP
	    END IF
	  END DO
	  DO I=1,NI
	    DLN=DLNM_L(I)
	    IF(.NOT.(DLN .GT. 0.0_LDP))THEN
	      DLN=1.0E-30_LDP
	      DIVERGED=.TRUE.; INVR=8
	    END IF
	    IF(KN_RF_COUPLING(I,L))DCHR_L(I)=DCHR_L(I)+
	1      SIGN(1.0_LDP,GAM(I,LS))*dGAMdR(I,LS)/DLN
	  END DO
!
! Non-finite inputs mean the captured store produced an operator the
! sweep could not have solved -- flag the ray as failed (DIVERGED)
! so the refresh rejects it instead of polishing a repaired value
! into a committed field. Sub-floor finite values still take the
! documented clamps. INVR marks these as INVALID_STATE (Phase 2.16,
! reason 7/8): DIVERGED alone cannot separate a broken coefficient
! from a finite runaway, and the classifier must not report this
! ray as a genuine divergence.
!
	  DO I=1,NI
	    IF(.NOT.(ABS(ETA_L(I)) .LE. HUGE(ETA_L(I))))THEN
	      ETA_L(I)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(GAM(I,LS)) .LE. HUGE(GAM(I,LS))))THEN
	      GAM(I,LS)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(GAM_MAG(I,LS)) .LE. HUGE(GAM_MAG(I,LS))))THEN
	      GAM_MAG(I,LS)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(dGAMdR(I,LS)) .LE. HUGE(dGAMdR(I,LS))))THEN
	      dGAMdR(I,LS)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(DCHR_L(I)) .LE. HUGE(DCHR_L(I))))THEN
	      DCHR_L(I)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	  END DO
	  DO I=1,NI
	    DLN=DLNM_L(I)
	    IF(.NOT.(DLN .GT. 0.0_LDP))THEN
	      DLN=1.0E-30_LDP
	      DIVERGED=.TRUE.; INVR=8
	    END IF
	    IF(KN_RF_COUPLING(I,L))THEN
	      Q_L(I)=GAM(I,LS)/(DLN*CHI_L(I))
	    ELSE
	      Q_L(I)=0.0_LDP
	    END IF
	    SR_L(I)=ETA_L(I)/CHI_L(I)
	  END DO
	  DO I=1,NI
	    IF(.NOT.(ABS(Q_L(I)) .LE. HUGE(Q_L(I))))THEN
	      Q_L(I)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    IF(.NOT.(ABS(SR_L(I)) .LE. HUGE(SR_L(I))))THEN
	      SR_L(I)=0.0_LDP
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	  END DO
	END IF
!
	IF(KN_METHOD_SAV .EQ. 'ZERO')THEN
	  DO I=1,NI-1
	    DZ=Z(I,LS)-Z(I+1,LS)
	    DTAU_L(I)=0.5_LDP*(CHI_L(I)+CHI_L(I+1))*DZ
	  END DO
	ELSE
!
! Shared with the SOLUTION_METHOD='INTEGRAL' sweep block via
! KN_DTAU_INT_V1 (Nov-2026 audit Task 2): same Euler-Maclaurin
! form, same unconditional clamp -- the |GAM|/DLN coupling folded
! into CHI_L above cannot be regularised by monotonic CHI
! interpolation. One routine means sweep/refresh parity is a
! construction fact (audit B1 close-out).
!
	  CALL KN_DTAU_INT_V1(NI,CHI_L,DCHR_L,
	1    Z(1,LS),R_RAY(1,LS),DTAU_L)
	END IF
!
! DTAU_L(I) is the interval between depth I and I+1, so index NI
! has no interval and neither build branch writes it. Pin the
! boundary value the in-sweep dump also reports (0) so the
! refresh dump cannot carry uninitialised heap into the
! operator-parity comparison.
!
	DTAU_L(NI)=0.0_LDP
	DO I=1,NI-1
	  IF(.NOT.(ABS(DTAU_L(I)) .LE. HUGE(DTAU_L(I))) .OR.
	1    DTAU_L(I) .LT. 0.0_LDP)THEN
	    IF(.NOT.(ABS(DTAU_L(I)) .LE. HUGE(DTAU_L(I))))THEN
	      DIVERGED=.TRUE.; INVR=7
	    END IF
	    DTAU_L(I)=0.5_LDP*(CHI_L(I)+CHI_L(I+1))*
	1       (Z(I,LS)-Z(I+1,LS))
	  END IF
	END DO
!
	DO I=1,NI-1
	  T1=DTAU_L(I)
	  EEL(I)=0.0_LDP
	  IF(T1 .LT. 700.0_LDP)EEL(I)=EXP(-T1)
	  IF(T1 .GE. 40.0_LDP)THEN
	  ELSE IF(T1 .GT. 0.5_LDP)THEN
	    E0L(I)=1.0_LDP-EEL(I)
	    E1L(I)=1.0_LDP-E0L(I)/T1
	    E2L(I)=1.0_LDP-2.0_LDP*E1L(I)/T1
	    E3L(I)=1.0_LDP-3.0_LDP*E2L(I)/T1
	  ELSE IF(T1 .GT. 0.1_LDP)THEN
	    E3L(I)=0.25_LDP*T1*( 1.0_LDP-0.20_LDP*T1*
	1         (1.0_LDP-T1/6.0_LDP*(1.0_LDP-T1/7.0_LDP*
	2         (1.0_LDP-T1/8.0_LDP*(1.0_LDP-T1/9.0_LDP*
	3         (1.0_LDP-T1/10.0_LDP*(1.0_LDP-T1/11.0_LDP*
	4         (1.0_LDP-T1/12.0_LDP*(1.0_LDP-T1/13.0_LDP)))))))) )
	    E2L(I)=T1*( 1.0_LDP-E3L(I) )/3.0_LDP
	    E1L(I)=T1*( 1.0_LDP-E2L(I) )/2.0_LDP
	    E0L(I)=T1*( 1.0_LDP-E1L(I) )
	  ELSE
	    E3L(I)=0.25_LDP*T1*( 1.0_LDP-0.20_LDP*T1*
	1         (1.0_LDP-T1/6.0_LDP*(1.0_LDP-T1/7.0_LDP*
	2         (1.0_LDP-T1/8.0_LDP*(1.0_LDP-T1/9.0_LDP) ))))
	    E2L(I)=T1*( 1.0_LDP-E3L(I) )/3.0_LDP
	    E1L(I)=T1*( 1.0_LDP-E2L(I) )/2.0_LDP
	    E0L(I)=T1*( 1.0_LDP-E1L(I) )
	  END IF
	END DO
!
	DO I=1,NI-1
	  T1=DTAU_L(I)
	  IF(T1 .GE. 40.0_LDP)THEN
	    A0L(I)=EEL(I)
	    A1L(I)=(6.0_LDP-12.0_LDP/T1)/T1/T1
	    A2L(I)=1.0_LDP-A1L(I)
	    A3L(I)=(2.0_LDP-6.0_LDP/T1)/T1
	    A4L(I)=(4.0_LDP-6.0_LDP/T1)/T1-1.0_LDP
	  ELSE
	    A0L(I)=EEL(I)
	    A1L(I)=E0L(I)-3.0_LDP*E2L(I)+2.0_LDP*E3L(I)
	    A2L(I)=3.0_LDP*E2L(I)-2.0_LDP*E3L(I)
	    A3L(I)=DTAU_L(I)*(E1L(I)-2.0_LDP*E2L(I)+E3L(I))
	    A4L(I)=DTAU_L(I)*(E3L(I)-E2L(I))
	  END IF
	END DO
!
! Final belt check on the march coefficients: every A entry is a pure
! function of the (now finite) DTAU/E set, so a non-finite value here
! can only come from an overflow the per-term guards missed. Same
! fail-closed rule -- the ray reports as diverged rather than march a
! repaired operator into a commit.
!
	DO I=1,NI-1
	  IF(.NOT.(ABS(A0L(I)) .LE. HUGE(A0L(I))) .OR.
	1     .NOT.(ABS(A1L(I)) .LE. HUGE(A1L(I))) .OR.
	2     .NOT.(ABS(A2L(I)) .LE. HUGE(A2L(I))) .OR.
	3     .NOT.(ABS(A3L(I)) .LE. HUGE(A3L(I))) .OR.
	4     .NOT.(ABS(A4L(I)) .LE. HUGE(A4L(I))))THEN
	    DIVERGED=.TRUE.; INVR=7
	  END IF
	END DO
!
! Audit dump (unit tests only): the refresh-side discrete operator
! for this frequency, parallel to the sweep's KN_DBG_* dump. The
! donor geometry (IKC/JPR/WINX) is written every column -- it is
! built once per ray outside the frequency loop, so the values are
! simply repeated.
!
	IF(ALLOCATED(KR_DBG_CHIH) .AND. LS .EQ. KN_DBG_LS .AND.
	1    NI .LE. SIZE(KR_DBG_CHIH,1) .AND.
	2    L .LE. SIZE(KR_DBG_CHIH,2))THEN
	  DO I=1,NI
	    KR_DBG_CHIH(I,L)=CHI_L(I)
	    KR_DBG_Q(I,L)=Q_L(I)
	    KR_DBG_DCHR(I,L)=DCHR_L(I)
	    KR_DBG_DTAU(I,L)=DTAU_L(I)
	    KR_DBG_NFM(I,L)=NFM_L(I)
	    KR_DBG_DLNM(I,L)=DLNM_L(I)
	    KR_DBG_IKC1(I,L)=IKC1(I)
	    KR_DBG_IKC2(I,L)=IKC2(I)
	    KR_DBG_JPR1(I,L)=JPR1(I)
	    KR_DBG_JPR2(I,L)=JPR2(I)
	    KR_DBG_WX(I,L)=WINX(I)
	    KR_DBG_SR(I,L)=SR_L(I)
	  END DO
	  DO I=1,NI-1
	    KR_DBG_A0(I,L)=A0L(I)
	    KR_DBG_A1(I,L)=A1L(I)
	    KR_DBG_A2(I,L)=A2L(I)
	    KR_DBG_A3(I,L)=A3L(I)
	    KR_DBG_A4(I,L)=A4L(I)
	  END DO
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! Refresh-side mirror of the sweep's KN_COUPLING_OK gate (audit
! 10-Nov-2026): whether a compressing ray point may carry the
! +|GAM|/dln(nu) coupling in the coefficients built by BUILD_FREQ.
! The donor read in SRC_PRIME needs an IKC sparse slot and an
! on-grid matched slot; if either is absent the upwind inflow is
! dropped there, so the implicit outflow must be dropped here or the
! operator gains a sink it never discretised. A matched foot beyond
! the last frequency is a red-edge boundary instead: outflow kept,
! inflow zero. Expanding cells always keep the term.
! ----------------------------------------------------------------
	LOGICAL FUNCTION KN_RF_COUPLING(I2,L2)
	INTEGER I2,L2
	KN_RF_COUPLING=.TRUE.
	IF(GAM(I2,LS) .GE. 0.0_LDP)RETURN
	IF(L2+NFM_L(I2) .GT. NCF)RETURN
	KN_RF_COUPLING=(IKC1(I2) .EQ. 1 .OR. IKC2(I2) .EQ. 1)
	RETURN
	END
!
! ----------------------------------------------------------------
! Per-point frequency-derivative spans for frequency L. Expanding
! cells get the backward span KN_DLN_P(L) = ln(nu_{L-1}/nu_L), the
! same dLOG_NU the in-sweep solve uses for GAM>=0, so the refresh
! coefficients reproduce the sweep exactly; compressing cells get
! the forward span (matched, or +1 bin) below.
! ----------------------------------------------------------------
	SUBROUTINE MATCH_FREQ(L)
!
! DO_NONMONO_FREQ_MATCH: remap the compressing upwind slot from the
! adjacent bin to the bin containing the characteristic foot and
! widen the frequency-derivative span accordingly (Ceulemans et
! al. 2025). NFM_L = slot offset (capped on-grid, >=1);
! DLNM_L = span ln(nu_L/nu_{L+NFM}) via the captured KN_FREQ grid,
! falling back to NFM*KN_DLN_N(L). With the flag off compressing
! points keep the original +1 / KN_DLN_N(L) treatment.
!
	INTEGER L,NNF
	DO I=1,NI
	  NFM_L(I)=1
	  DLNM_L(I)=KN_DLN_P(L)
	END DO
	IF(L .GE. NCF)RETURN
	IF(FG_FREQ_MATCH .AND. KN_DLN_N(L) .GT. 0.0_LDP)THEN
	  DO I=1,NI
	    IF(GAM(I,LS) .LT. 0.0_LDP)THEN
	      T1=DRF_L(I)/KN_DLN_N(L)
	      IF(T1 .GE. DBLE(NCF-L))THEN
	        NNF=NCF-L
	      ELSE
	        NNF=MAX(1,CEILING(T1))
	      END IF
	      NFM_L(I)=NNF
	      DLNM_L(I)=NNF*KN_DLN_N(L)
	      IF(ALLOCATED(KN_FREQ))THEN
	        IF(KN_FREQ(L+NNF) .GT. 0.0_LDP .AND.
	1           KN_FREQ(L+NNF) .LT. KN_FREQ(L))
	2          DLNM_L(I)=LOG(KN_FREQ(L)/KN_FREQ(L+NNF))
	      END IF
	    END IF
	  END DO
	ELSE
	  DO I=1,NI
	    IF(GAM(I,LS) .LT. 0.0_LDP)DLNM_L(I)=KN_DLN_N(L)
	  END DO
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! Modified source function S' for frequency L. Expanding cells
! (GAM>=0) take the upwind at L-1 (fresh on ascending passes),
! compressing cells take the spatially-interpolated upwind at
! L+NFM_L(I) (matched slot; fresh on descending passes), matching
! the in-sweep I_NEXT read.
! ----------------------------------------------------------------
	SUBROUTINE SRC_PRIME(FLD,L)
	REAL(KIND=LDP) FLD(NI,NCF)
	INTEGER L
	DO I=1,NI
	  IF(GAM(I,LS) .EQ. 0.0_LDP)THEN
!
!	    Exact zero: no frequency coupling exists, so no donor may be
!	    read at all -- 0*NaN is NaN in IEEE arithmetic.
!
	    SP_L(I)=SR_L(I)
	  ELSE IF(GAM(I,LS) .GT. 0.0_LDP)THEN
	    INEXT_V=0.0_LDP
	    IF(L .GT. 1)THEN
	      INEXT_V=FLD(I,L-1)
	      IF(ALLOCATED(KN_DBG_NDON) .AND. LS .EQ. KN_DBG_LS .AND.
	1          L .LE. SIZE(KN_DBG_NDON,2))
	2          KN_DBG_NDON(I,L)=KN_DBG_NDON(I,L)+1
!
! WP-2 fresh census: the L-1 donor is fresh only when this pass
! marches ascending (L-1 was already done); on a descending pass
! the whole donor weight is stale. Only the flag gates the
! census -- the donor arithmetic is untouched.
!
	      IF(FG_FRESH_DIAG)THEN
	        FR_TOT=FR_TOT+ABS(Q_L(I))
	        IF(.NOT. L_PASS_ASC)FR_ST=FR_ST+ABS(Q_L(I))
	      END IF
	    END IF
	    SP_L(I)=SR_L(I)+Q_L(I)*INEXT_V
	  ELSE IF(L+NFM_L(I) .LE. NCF)THEN
	    IF(IKC1(I) .EQ. 1 .AND. IKC2(I) .EQ. 1)THEN
	      INEXT_V=(1.0_LDP-WINX(I))*FLD(JPR1(I),L+NFM_L(I))+
	1              WINX(I)*FLD(JPR2(I),L+NFM_L(I))
	    ELSE IF(IKC1(I) .EQ. 1)THEN
	      INEXT_V=FLD(JPR1(I),L+NFM_L(I))
	    ELSE IF(IKC2(I) .EQ. 1)THEN
	      INEXT_V=FLD(JPR2(I),L+NFM_L(I))
	    ELSE
	      INEXT_V=0.0_LDP
	    END IF
	    SP_L(I)=SR_L(I)+ABS(Q_L(I))*INEXT_V
!
! The L+NFM donor is fresh only on a descending pass (L+NFM was
! already marched); on an ascending pass the coupled column is
! still pending, so the whole donor weight is stale. Rows with
! no live JPR read nothing and contribute no weight.
!
	    IF(FG_FRESH_DIAG .AND. (IKC1(I) .EQ. 1 .OR.
	1        IKC2(I) .EQ. 1))THEN
	      FR_TOT=FR_TOT+ABS(Q_L(I))
	      IF(L_PASS_ASC)FR_ST=FR_ST+ABS(Q_L(I))
	    END IF
	  ELSE
	    SP_L(I)=SR_L(I)
	  END IF
	END DO
	RETURN
	END
!
! ----------------------------------------------------------------
! Monotonic-parabola slopes of S' in optical depth (identical to the
! in-sweep construction, including the monotonicity clamps).
! ----------------------------------------------------------------
	SUBROUTINE SLOPES()
	DO I=1,NI-1
	  IF(DTAU_L(I) .GT. 1.0E-30_LDP)THEN
	    S_L(I)=(SP_L(I+1)-SP_L(I))/DTAU_L(I)
	  ELSE
	    S_L(I)=0.0_LDP
	  END IF
	END DO
!
	S_L(NI)=0.0_LDP
	T1_DTAU=DTAU_L(1)+DTAU_L(2)
	IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	  DS_L(1)=0.0_LDP
	ELSE
	  DS_L(1)=S_L(1)+(S_L(1)-S_L(2))*DTAU_L(1)/T1_DTAU
	END IF
	DO I=2,NI-1
	  T1_DTAU=DTAU_L(I-1)+DTAU_L(I)
	  IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	    DS_L(I)=0.0_LDP
	  ELSE
	    DS_L(I)=(S_L(I-1)*DTAU_L(I)+S_L(I)*DTAU_L(I-1))/T1_DTAU
	  END IF
	END DO
	IF(NI .GT. 2)THEN
	  T1_DTAU=DTAU_L(NI-2)+DTAU_L(NI-1)
	  IF(ABS(T1_DTAU) .LT. 1.0E-30_LDP)THEN
	    DS_L(NI)=0.0_LDP
	  ELSE
	    DS_L(NI)=S_L(NI-1)+
	1        (S_L(NI-1)-S_L(NI-2))*DTAU_L(NI-1)/T1_DTAU
	  END IF
	ELSE
!
! NI=2 (thinnest insert-free rays): the in-sweep branch sets
! dS(NI)=S(NI-1) (constant-slope extrapolation); the
! refresh must use the identical stencil or the two operators
! disagree on exactly the rays NI=2 produces. Bug fix, not
! flag-gated.
!
	  DS_L(NI)=S_L(NI-1)
	END IF
!
	DS_L(1)=( SIGN(1.0_LDP,S_L(1))+SIGN(1.0_LDP,DS_L(1)) )*
	1          MIN(ABS(S_L(1)),0.5_LDP*ABS(DS_L(1)))
	DO I=2,NI-1
	  DS_L(I)=( SIGN(1.0_LDP,S_L(I-1))+SIGN(1.0_LDP,S_L(I)) )*
	1          MIN(ABS(S_L(I-1)),ABS(S_L(I)),0.5_LDP*ABS(DS_L(I)))
	END DO
	DS_L(NI)=( SIGN(1.0_LDP,S_L(NI-1))+SIGN(1.0_LDP,DS_L(NI)) )*
	1          MIN(ABS(S_L(NI-1)),0.5_LDP*ABS(DS_L(NI)))
	RETURN
	END
!
! ----------------------------------------------------------------
! Short-characteristics march for frequency L, tracking the maximum
! relative overwrite change into RES. The 1e-25 metric floor keeps
! cells with negligible intensity (< ~1e-25) from dominating the
! convergence test; the field values themselves are unchanged.
! ----------------------------------------------------------------
	SUBROUTINE MARCH(FLD,L,INWARD,RES,L_QP)
	REAL(KIND=LDP) FLD(NI,NCF),RES
	INTEGER L
	LOGICAL INWARD,L_QP
	REAL(KIND=LDP) VMAX_L,RESL
! Residual is measured relative to the larger of the cell's previous
! value and 1e-4 of the frequency-column peak: cells below ~0.01% of
! the column maximum carry no measurable flux and would otherwise pin
! the max-norm (and hence the maturity gate) at irrelevant floor
! oscillations. The bad-cell census uses this same normalized
! residual, so its fraction matches the max-norm tolerance. RESL
! mirrors the max restricted to this frequency for block-GS diagnostics.
	VMAX_L=MAX(MAXVAL(FLD(1:NI,L)),1.0E-25_LDP)
	RESL=0.0_LDP
	IF(INWARD)THEN
	  VNEW=0.0_LDP
	  VOLD=FLD(1,L)
	  IF(ABS(VNEW-VOLD) .GT. 1.0E-25_LDP*VOLD)THEN
	    DCELL=ABS(VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAX_L)
	    IF(DCELL .GT. RES)THEN
	      WRC_I=1
	      WRC_L=L
	      WRC_ADEL=ABS(VNEW-VOLD)
	    END IF
	    RES=MAX(RES,DCELL)
	    RESL=MAX(RESL,DCELL)
	    IF(L_QP)CALL KN_Q_ACCUM(DCELL,ABS(VNEW-VOLD),
	1   MAX(VOLD,ABS(VNEW)).GT.1.0E-4_LDP*VMAX_L,INWARD)
	  END IF
	  FLD(1,L)=0.0_LDP
	  DO I=1,NI-1
	    VNEW=FLD(I,L)*A0L(I)+(SP_L(I)*A1L(I)+SP_L(I+1)*A2L(I)
	1         +DS_L(I)*A3L(I)+DS_L(I+1)*A4L(I))
	    IF(VNEW .LT. 0.0_LDP .OR. VNEW .NE. VNEW)THEN
	      VNEW=1.0E-30_LDP
	      NNEG=NNEG+1
	      NNG_P=NNG_P+1
	    END IF
	    IF(VNEW .GT. NONMONO_INEXT_CAP)THEN
	      VNEW=NONMONO_INEXT_CAP
	      NCAP=NCAP+1
	      NCP_P=NCP_P+1
	    END IF
	    VOLD=FLD(I+1,L)
	    DCELL=ABS(VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAX_L)
	    IF(DCELL .GT. RES)THEN
	      WRC_I=I+1
	      WRC_L=L
	      WRC_ADEL=ABS(VNEW-VOLD)
	    END IF
	    RES=MAX(RES,DCELL)
	    RESL=MAX(RESL,DCELL)
	    IF(L_QP)CALL KN_Q_ACCUM(DCELL,ABS(VNEW-VOLD),
	1   MAX(VOLD,ABS(VNEW)).GT.1.0E-4_LDP*VMAX_L,INWARD)
	    IF(MAX(VOLD,ABS(VNEW)) .GT. 1.0E-4_LDP*VMAX_L)THEN
	      NTOT_CUR=NTOT_CUR+1
	      IF(L_NOPROBE)CALL NOP_CELL(DCELL)
!
! Signed per-cell update for the W6 sign-flip detector in
! SWEEP_FLD (same metric the ORD loop accumulates inline).
! edited 19-Oct-2026: the accumulator must carry the
! SIGNED delta -- DCELL is ABS and made SGN_ACC monotone, so the
! SGN_ACC*SGN_PRV<0 test could never fire and the unordered sweep
! had no period-2 damping.
!
	      SGN_ACC=SGN_ACC+(VNEW-VOLD)/
	1       MAX(VOLD,1.0E-4_LDP*VMAX_L)
	      IF(ABS(VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAX_L)
	1       .GT. KN_RAY_TOL_EFF)THEN
	        NBAD_CUR=NBAD_CUR+1
	        IF(.NOT. L_QP)CALL BID_PUSH(I+1,L,INWARD)
	      END IF
	    END IF
	    FLD(I+1,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	  END DO
	ELSE
	  IF(KN_INNER_METH .EQ. 'DIFFUSION' .AND. LS .LE. KN_NC)THEN
	    I_CORE=(ETA_L(NI)+KN_DBB(L)*
	1       SQRT(KN_R(KN_ND)*KN_R(KN_ND)-KN_P(LS)*KN_P(LS))
	1       /KN_R(KN_ND))/CHI_L(NI)
	  ELSE IF(KN_INNER_METH .EQ. 'ZERO_FLUX')THEN
	    I_CORE=IM_NI(L)
	  ELSE IF(KN_INNER_METH .EQ. 'PNT_SRCE')THEN
	    I_CORE=IM_NI(L)
	    IF(LS .LE. NC_PNT_SRCE_L)I_CORE=KN_IC(L)+IM_NI(L)
	  ELSE
	    I_CORE=KN_IC(L)
	  END IF
	  IF(LS .LE. KN_NC)THEN
	    VNEW=I_CORE
	  ELSE
	    VNEW=IM_NI(L)
	  END IF
	  IF(VNEW .LT. 0.0_LDP .OR. VNEW .NE. VNEW)THEN
	    VNEW=1.0E-30_LDP
	    NNEG=NNEG+1
	    NNG_P=NNG_P+1
	  END IF
	  IF(VNEW .GT. NONMONO_INEXT_CAP)THEN
	    VNEW=NONMONO_INEXT_CAP
	    NCAP=NCAP+1
	    NCP_P=NCP_P+1
	  END IF
	  VOLD=FLD(NI,L)
	  DCELL=ABS(VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAX_L)
	  IF(DCELL .GT. RES)THEN
	    WRC_I=NI
	    WRC_L=L
	    WRC_ADEL=ABS(VNEW-VOLD)
	  END IF
	  RES=MAX(RES,DCELL)
	  RESL=MAX(RESL,DCELL)
	  IF(L_QP)CALL KN_Q_ACCUM(DCELL,ABS(VNEW-VOLD),
	1 MAX(VOLD,ABS(VNEW)).GT.1.0E-4_LDP*VMAX_L,INWARD)
	  IF(MAX(VOLD,ABS(VNEW)) .GT. 1.0E-4_LDP*VMAX_L)THEN
	    NTOT_CUR=NTOT_CUR+1
	    IF(L_NOPROBE)CALL NOP_CELL(DCELL)
	    IF(DCELL .GT. KN_RAY_TOL_EFF)THEN
	      NBAD_CUR=NBAD_CUR+1
	      IF(.NOT. L_QP)CALL BID_PUSH(NI,L,INWARD)
	    END IF
	  END IF
	  FLD(NI,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	  DO I=NI-1,1,-1
	    VNEW=FLD(I+1,L)*A0L(I)+(SP_L(I+1)*A1L(I)+SP_L(I)*A2L(I)
	1         -DS_L(I+1)*A3L(I)-DS_L(I)*A4L(I))
	    IF(VNEW .LT. 0.0_LDP .OR. VNEW .NE. VNEW)THEN
	      VNEW=1.0E-30_LDP
	      NNEG=NNEG+1
	      NNG_P=NNG_P+1
	    END IF
	    IF(VNEW .GT. NONMONO_INEXT_CAP)THEN
	      VNEW=NONMONO_INEXT_CAP
	      NCAP=NCAP+1
	      NCP_P=NCP_P+1
	    END IF
	    VOLD=FLD(I,L)
	    DCELL=ABS(VNEW-VOLD)/MAX(VOLD,1.0E-4_LDP*VMAX_L)
	    IF(DCELL .GT. RES)THEN
	      WRC_I=I
	      WRC_L=L
	      WRC_ADEL=ABS(VNEW-VOLD)
	    END IF
	    RES=MAX(RES,DCELL)
	    RESL=MAX(RESL,DCELL)
	    IF(L_QP)CALL KN_Q_ACCUM(DCELL,ABS(VNEW-VOLD),
	1   MAX(VOLD,ABS(VNEW)).GT.1.0E-4_LDP*VMAX_L,INWARD)
	    IF(MAX(VOLD,ABS(VNEW)) .GT. 1.0E-4_LDP*VMAX_L)THEN
	      NTOT_CUR=NTOT_CUR+1
	      IF(L_NOPROBE)CALL NOP_CELL(DCELL)
! Signed accumulation, same as the inward branch above: the
! detector needs sign alternation, not magnitude.
	      SGN_ACC=SGN_ACC+(VNEW-VOLD)/
	1       MAX(VOLD,1.0E-4_LDP*VMAX_L)
	      IF(DCELL .GT. KN_RAY_TOL_EFF)THEN
	        NBAD_CUR=NBAD_CUR+1
	        IF(.NOT. L_QP)CALL BID_PUSH(I,L,INWARD)
	      END IF
	    END IF
	    FLD(I,L)=VOLD+OMEGA_RAY*(VNEW-VOLD)
	  END DO
	END IF
	RES_FREQ(L)=RESL
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_NOCP_PROBE pass telemetry (diagnostic, phase 5.2): NOP_CELL
! accumulates the per-pass DCELL threshold census inside the same
! significance gate NBAD_CUR/NTOT_CUR use, so the counts describe
! the maturity-gate cell population rather than floor noise.
! Thresholds: KN_RAY_TOL, 1E-2, 1E-1, 1, 10 on the normalized
! residual. Called only under L_NOPROBE, so production rays pay
! one predictable branch per significant cell.
!
	SUBROUTINE NOP_CELL(T1V)
	REAL(KIND=LDP) T1V
	IF(T1V .GT. KN_RAY_TOL_EFF)NOP_CC(1)=NOP_CC(1)+1
	IF(T1V .GT. 1.0E-2_LDP)NOP_CC(2)=NOP_CC(2)+1
	IF(T1V .GT. 1.0E-1_LDP)NOP_CC(3)=NOP_CC(3)+1
	IF(T1V .GT. 1.0E+0_LDP)NOP_CC(4)=NOP_CC(4)+1
	IF(T1V .GT. 1.0E+1_LDP)NOP_CC(5)=NOP_CC(5)+1
	RETURN
	END
!
! NOP_PASS records one completed march pass for the probe ray.
! Direction index: 1 = the INWARD=.TRUE. solve that fills RES_M/
! NP_M, 2 = the INWARD=.FALSE. solve that fills RES_P/NP_P (the
! two KNOP_RAY_SOLVE_V1 sweep calls). KN_NOP_RES/AD/OMG/RAT are
! (pass,direction); KN_NOP_AI/AL the pass argmax (ray point,
! frequency); KN_NOP_CT the five threshold counts. Only the
! probe ray's thread ever calls this, so the module arrays need
! no reduction. A pass beyond KN_NOP_MAXP sets KN_NOP_OVF and
! stops recording rather than writing out of bounds.
!
	SUBROUTINE NOP_PASS(NPO_D,RES_D,INW_D,HOT_D,FLD_D,LQP_D)
	INTEGER NPO_D,NPD,JP_D,L_D,K_D,NREV,NPAIR,JB
	INTEGER(KIND=1) ISN
	INTEGER(KIND=8) HF
	REAL(KIND=LDP) RES_D,FLD_D(NI,NCF)
	REAL(KIND=LDP) DKT1,DKT2,DKJ(3)
	REAL(KIND=LDP) DXN,WDX,DXK,DN2,CM2,WA0,WA1
	REAL(KIND=LDP) DKN2(4),DKDOT(4)
	LOGICAL INW_D,HOT_D,LQP_D
	NPD=MERGE(1,2,INW_D)
	IF(NPO_D .GT. KN_NOP_MAXP)THEN
	  KN_NOP_OVF=.TRUE.
	  RETURN
	END IF
	KN_NOP_RES(NPO_D,NPD)=RES_D
	KN_NOP_AD(NPO_D,NPD)=WRC_ADEL
	KN_NOP_OMG(NPO_D,NPD)=NOP_OMG_SNAP
	KN_NOP_HOT(NPO_D,NPD)=HOT_D
!
! RATIO_OM keeps its previous value when the same-direction guard
! did not run this pass, so record -1 rather than a stale ratio.
!
	IF(NOP_RAT_FRESH)THEN
	  KN_NOP_RAT(NPO_D,NPD)=RATIO_OM
	ELSE
	  KN_NOP_RAT(NPO_D,NPD)=-1.0_LDP
	END IF
	NOP_RAT_FRESH=.FALSE.
	KN_NOP_AI(NPO_D,NPD)=WRC_I
	KN_NOP_AL(NPO_D,NPD)=WRC_L
	KN_NOP_CT(NPO_D,NPD,1:5)=NOP_CC(1:5)
	NOP_CC=0
	KN_NOP_NREC(NPD)=KN_NOP_NREC(NPD)+1
!
! KN_SEED_ARM d_k / j-split (diagnostic, probe P passes only):
! FLD_D is x_n, KN_DK_HIST(k) x_{n-k} (slots seeded with x_0 so
! d_1 is well defined from pass 1). d_k = ||W(x_n-x_{n-k})||_2 /
! ||W x_ref||_2 with the fixed per-cell weight set in
! KN_SEED_SETUP_P; k>NPO has no x_{n-k} and reports -1. The
! j-split records the same weighted |x_n-x_{n-1}| max over the
! outer endpoint row, row 2 and the interior. The verify pass
! (LQP_D) is skipped: its scratch field is not an iterate.
!
	IF(L_SEED .AND. NPD .EQ. 2 .AND. .NOT. LQP_D .AND.
	1   KN_DK_RDY)THEN
	  DKT2=0.0_LDP
	  DO L_D=1,NCF
	    DO JP_D=1,NI
	      DKT2=DKT2+(KN_DK_W(JP_D,L_D)*KN_DK_XREF(JP_D,L_D))**2
	    END DO
	  END DO
	  DKT2=SQRT(MAX(DKT2,1.0E-300_LDP))
	  DKJ=0.0_LDP
	  DO L_D=1,NCF
	    DO JP_D=1,NI
	      DKT1=ABS(FLD_D(JP_D,L_D)-KN_DK_HIST(JP_D,L_D,1))*
	1         KN_DK_W(JP_D,L_D)
	      IF(DKT1 .GT. DKJ(MIN(JP_D,3)))DKJ(MIN(JP_D,3))=DKT1
	    END DO
	  END DO
	  DO K_D=1,4
	    IF(K_D .LE. NPO_D)THEN
	      DKT1=0.0_LDP
	      DO L_D=1,NCF
	        DO JP_D=1,NI
	          DKT1=DKT1+(KN_DK_W(JP_D,L_D)*(FLD_D(JP_D,L_D)-
	1               KN_DK_HIST(JP_D,L_D,K_D)))**2
	        END DO
	      END DO
	      KN_NOP_DK(NPO_D,2,K_D)=SQRT(DKT1)/DKT2
	    ELSE
	      KN_NOP_DK(NPO_D,2,K_D)=-1.0_LDP
	    END IF
	  END DO
	  KN_NOP_J3(NPO_D,2,1:3)=DKJ(1:3)
!
! Phase-space lag correlations on the update vectors:
!   C_k(n) = <W*dX_n, W*dX_{n-k}> / (||W*dX_n|| ||W*dX_{n-k}||)
! with dX_m = x_m - x_{m-1}. History slot k holds x_{n-k} at
! call time, so dX_{n-k} = HIST(k) - HIST(k+1); the fifth slot
! exists only to close the k=4 difference. A zero norm means the
! lagged update has not happened yet (slots seeded with x_0),
! which reports -2 -- outside the valid [-1,1] range so an
! under-run pass is told apart from a measured anti-correlation.
! C_k is the period-2 discriminator d_k cannot give: a genuine
! 2-cycle has C_2 -> +1 with C_1 -> -1.
!
	  DN2=0.0_LDP
	  DKN2=0.0_LDP
	  DKDOT=0.0_LDP
	  NREV=0
	  NPAIR=0
	  WA0=0.0_LDP
	  WA1=0.0_LDP
	  DO L_D=1,NCF
	    CM2=0.0_LDP
	    DO JP_D=1,NI
	      CM2=MAX(CM2,ABS(KN_DK_XREF(JP_D,L_D)))
	    END DO
	    DO JP_D=1,NI
	      DXN=FLD_D(JP_D,L_D)-KN_DK_HIST(JP_D,L_D,1)
	      WDX=DXN*KN_DK_W(JP_D,L_D)
	      DN2=DN2+WDX*WDX
	      DO K_D=1,4
	        DXK=(KN_DK_HIST(JP_D,L_D,K_D)-
	1             KN_DK_HIST(JP_D,L_D,K_D+1))*
	2             KN_DK_W(JP_D,L_D)
	        DKN2(K_D)=DKN2(K_D)+DXK*DXK
	        DKDOT(K_D)=DKDOT(K_D)+WDX*DXK
	      END DO
!
! Update-sign bookkeeping over significant cells only: pairs
! where both passes moved the cell count a reversal when the
! sign flips. KN_DK_SGN is reseeded per refresh, so the first
! pass of a solve scores no pairs (reports -1).
!
	      IF(MAX(ABS(FLD_D(JP_D,L_D)),
	1        ABS(KN_DK_HIST(JP_D,L_D,1))) .GT.
	2        1.0E-4_LDP*CM2)THEN
	        ISN=INT(SIGN(1.0_LDP,DXN),KIND=1)
	        IF(KN_DK_SGN(JP_D,L_D) .NE. 0_1 .AND.
	1          ISN .NE. 0_1)THEN
	          NPAIR=NPAIR+1
	          IF(ISN .NE. KN_DK_SGN(JP_D,L_D))NREV=NREV+1
	        END IF
	        KN_DK_SGN(JP_D,L_D)=ISN
	      END IF
!
! W=0 (dead-column) coverage: the largest updates the weight
! throws away, absolute and relative to the previous iterate.
! Needed to show the C_k/d_k norm is not blind to a cell the
! experiment cares about.
!
	      IF(KN_DK_W(JP_D,L_D) .EQ. 0.0_LDP)THEN
	        WA0=MAX(WA0,ABS(DXN))
	        IF(ABS(KN_DK_HIST(JP_D,L_D,1)) .GT. 0.0_LDP)
	1        WA1=MAX(WA1,ABS(DXN)/
	2          ABS(KN_DK_HIST(JP_D,L_D,1)))
	      END IF
	    END DO
	  END DO
	  DO K_D=1,4
	    IF(DN2 .GT. 0.0_LDP .AND. DKN2(K_D) .GT. 0.0_LDP)THEN
	      KN_NOP_CK(NPO_D,2,K_D)=DKDOT(K_D)/
	1        SQRT(DN2*DKN2(K_D))
	    ELSE
	      KN_NOP_CK(NPO_D,2,K_D)=-2.0_LDP
	    END IF
	  END DO
	  IF(NPAIR .GT. 0)THEN
	    KN_NOP_SGN(NPO_D,2)=DBLE(NREV)/DBLE(NPAIR)
	  ELSE
	    KN_NOP_SGN(NPO_D,2)=-1.0_LDP
	  END IF
	  KN_NOP_W0(NPO_D,2,1)=WA0
	  KN_NOP_W0(NPO_D,2,2)=WA1
!
! Even/odd subsequence drift: the latest d_2 recorded on an
! even- vs odd-numbered pass. Persistent divergence between the
! two slots is the even/odd signature of a 2-cycle; both near
! equal argues against one. Slots 1=even pass, 2=odd pass.
!
	  KN_DK_EOD(MOD(NPO_D,2)+1)=KN_NOP_DK(NPO_D,2,2)
!
! Ambient-input fingerprints (probe P passes): XOR/rotate folds
! of the operator inputs the seed experiment claims are held
! constant -- IM_NI (M->P boundary), the frozen coefficient
! pack, this ray's retained I_P store column, the inner-boundary
! inputs, and the coupling structure. Recorded per pass so a
! change between passes or across arms shows as a hash change;
! inputs are pass-invariant so pass-end equals pass-start.
!
	  KN_NOP_FP(NPO_D,2,1)=KN_FPH(IM_NI(1:NCF),NCF)
	  IF(ALLOCATED(PK_A0))THEN
	    HF=KN_FPH(PK_A0,NI*NCF)
	    HF=IEOR(HF,KN_FPH(PK_SR,NI*NCF))
	    HF=ISHFTC(HF,7)
	    HF=IEOR(HF,KN_FPH(PK_Q,NI*NCF))
	    HF=ISHFTC(HF,7)
	    HF=IEOR(HF,KN_FPH(PK_DTAU,NI*NCF))
	  ELSE
	    HF=-1_8
	  END IF
	  KN_NOP_FP(NPO_D,2,2)=HF
	  IF(ALLOCATED(I_P_DEPTH_NEXT))THEN
	    KN_NOP_FP(NPO_D,2,3)=KN_FPH(I_P_DEPTH_NEXT(:,LS,:),
	1        SIZE(I_P_DEPTH_NEXT(:,LS,:)))
	  ELSE
	    KN_NOP_FP(NPO_D,2,3)=-1_8
	  END IF
	  IF(ALLOCATED(KN_IC) .AND. ALLOCATED(KN_DBB))THEN
	    HF=KN_FPH(KN_IC(1:NCF),NCF)
	    HF=IEOR(HF,KN_FPH(KN_DBB(1:NCF),NCF))
	  ELSE
	    HF=-1_8
	  END IF
	  KN_NOP_FP(NPO_D,2,4)=HF
	  IF(ALLOCATED(GAM) .AND. ALLOCATED(NFM_L))THEN
	    HF=KN_FPH(GAM(1:NI,LS),NI)
	    DO JP_D=1,NI
	      HF=IEOR(HF,INT(NFM_L(JP_D),8))
	      HF=ISHFTC(HF,13)
	    END DO
	  ELSE
	    HF=-1_8
	  END IF
	  KN_NOP_FP(NPO_D,2,5)=HF
!
! fp6: the compressing-cell donor map -- JPR rows, WINX
! interpolation weight, DRF_L donor grid and IKC indices. With
! fp5 this covers every spatial/donor structure the operator
! reads; what is NOT folded is the field itself (the iterate,
! not an input) and ambient sibling stores beyond this ray's
! own column.
!
	  HF=0_8
	  IF(ALLOCATED(JPR1) .AND. ALLOCATED(JPR2) .AND.
	1   ALLOCATED(WINX) .AND. ALLOCATED(DRF_L))THEN
	    DO JP_D=1,NI
	      HF=IEOR(HF,INT(JPR1(JP_D),8))
	      HF=ISHFTC(HF,11)
	      HF=IEOR(HF,INT(JPR2(JP_D),8))
	      HF=ISHFTC(HF,11)
	    END DO
	    HF=IEOR(HF,KN_FPH(WINX(1:NI),NI))
	    HF=IEOR(HF,KN_FPH(DRF_L(1:NI),NI))
	    IF(ALLOCATED(IKC1) .AND. ALLOCATED(IKC2))THEN
	      DO JP_D=1,NI
	        HF=IEOR(HF,INT(IKC1(JP_D),8))
	        HF=ISHFTC(HF,7)
	        HF=IEOR(HF,INT(IKC2(JP_D),8))
	        HF=ISHFTC(HF,7)
	      END DO
	    END IF
	  ELSE
	    HF=-1_8
	  END IF
	  KN_NOP_FP(NPO_D,2,6)=HF
!
! Shadow cell records accumulated by KN_SH_CELL during this
! pass's march. Three groups of 12 slots: g=1 assembly
! consistency |VSL-VNEW|, g=2 full-frozen ordering |VSS-VNEW|,
! g=3 isolated frequency ordering |VSL-VSH|. Within a group:
! 1 absmax, 2-4 j=1/2/3+ abs max, 5-6 argmax (j,l), 7 abs RMS,
! 8 cell count, 9 normalised max, 10 normalised RMS, 11
! significant-cell normalised RMS, 12 significant count.
!
	  DO K_D=1,3
	    JB=12*(K_D-1)
	    KN_NOP_SH(NPO_D,2,JB+1)=KN_SH_R(K_D,1)
	    KN_NOP_SH(NPO_D,2,JB+2)=KN_SH_R(K_D,2)
	    KN_NOP_SH(NPO_D,2,JB+3)=KN_SH_R(K_D,3)
	    KN_NOP_SH(NPO_D,2,JB+4)=KN_SH_R(K_D,4)
	    KN_NOP_SH(NPO_D,2,JB+5)=KN_SH_R(K_D,5)
	    KN_NOP_SH(NPO_D,2,JB+6)=KN_SH_R(K_D,6)
	    KN_NOP_SH(NPO_D,2,JB+8)=KN_SH_R(K_D,8)
	    KN_NOP_SH(NPO_D,2,JB+9)=KN_SH_R(K_D,9)
	    KN_NOP_SH(NPO_D,2,JB+12)=KN_SH_R(K_D,12)
	    IF(KN_SH_R(K_D,8) .GT. 0.0_LDP)THEN
	      KN_NOP_SH(NPO_D,2,JB+7)=SQRT(KN_SH_R(K_D,7)/
	1        KN_SH_R(K_D,8))
	      KN_NOP_SH(NPO_D,2,JB+10)=SQRT(KN_SH_R(K_D,10)/
	1        KN_SH_R(K_D,8))
	    ELSE
	      KN_NOP_SH(NPO_D,2,JB+7)=0.0_LDP
	      KN_NOP_SH(NPO_D,2,JB+10)=0.0_LDP
	    END IF
	    IF(KN_SH_R(K_D,12) .GT. 0.0_LDP)THEN
	      KN_NOP_SH(NPO_D,2,JB+11)=SQRT(KN_SH_R(K_D,11)/
	1        KN_SH_R(K_D,12))
	    ELSE
	      KN_NOP_SH(NPO_D,2,JB+11)=0.0_LDP
	    END IF
	  END DO
	  IF(NPO_D .GT. 1)THEN
	    KN_DK_HIST(1:NI,1:NCF,5)=KN_DK_HIST(1:NI,1:NCF,4)
	    KN_DK_HIST(1:NI,1:NCF,4)=KN_DK_HIST(1:NI,1:NCF,3)
	    KN_DK_HIST(1:NI,1:NCF,3)=KN_DK_HIST(1:NI,1:NCF,2)
	    KN_DK_HIST(1:NI,1:NCF,2)=KN_DK_HIST(1:NI,1:NCF,1)
	  END IF
	  KN_DK_HIST(1:NI,1:NCF,1)=FLD_D(1:NI,1:NCF)
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_FPH (diagnostic): XOR/rotate bit-fold fingerprint of a real
! array. No multiplies, so no integer overflow dependence; equal
! arrays in equal order give equal hashes, any changed element
! almost surely changes the hash. Used by the KN_NOP ambient-
! input records to prove the operator inputs match across the
! seed arms and stay constant across passes.
! ----------------------------------------------------------------
	FUNCTION KN_FPH(X,NN)
	INTEGER(KIND=8) KN_FPH
	REAL(KIND=LDP) X(*)
	INTEGER NN,KF
	INTEGER(KIND=8) HV
	HV=INT(Z'9E3779B97F4A7C15',8)
	DO KF=1,NN
	  HV=IEOR(HV,TRANSFER(X(KF),HV))
	  HV=ISHFTC(HV,17)
	END DO
	KN_FPH=HV
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_SH_EVAL (diagnostic): one (j,l) outward-cell update evaluated
! entirely on the passed field FS. Builds its own source vector
! S'(j-1..j+2) via KN_ORD_SPV on FS, its own secants from
! PK_DTAU, and replicates the three KN_ORD_DS branches (R=1
! endpoint extrapolation, R=NI endpoint, interior parabola with
! the sign-and-min clamps) plus the production update stencil
! and floor/cap. Called by KN_SH_CELL with FS=FLD (live) and
! FS=KN_SH_SNAP (frozen pass input); it never writes anything.
!
! One intentional difference from the production march: the
! ring-previewed downwind source S'(j-1) is re-evaluated at
! cell-update time, so on the live call this routine sees
! fresher values than the ring where a compressing donor points
! at an already-marched row. That difference is itself measured
! (it is the preview-lag part of the consistency record).
! ----------------------------------------------------------------
	REAL(KIND=LDP) FUNCTION KN_SH_EVAL_H(FSL,FSF,J,L)
	REAL(KIND=LDP) FSL(NI,NCF),FSF(NI,NCF)
	INTEGER J,L,KR,RS
	REAL(KIND=LDP) SV(-1:2),SCM,SC0,SCP
	REAL(KIND=LDP) SA,SB,DD,TDT,DS1,DS2,VS
!
! Two-field shadow evaluation. FSF supplies every field read
! that is a frequency-coupled donor: inside KN_ORD_SPV the only
! field arguments are FLD(R,L-1) for expanding cells and
! FLD(JPR1/2,L+NFM_L) through the WINX interpolation for
! compressing cells, so building all sources on FSF freezes the
! frequency coupling exactly -- nothing else inside SPV touches
! the field. FSL supplies the spatial inputs: the marched
! upwind term FSL(J+1,L) and, implicitly, whichever spatial
! state the caller passes (live FLD for the hybrid, or FSF
! itself for the full-frozen evaluation). KN_ORD_DS's own field
! reads are only through the source vector SV built here.
!
	SV(-1:2)=0.0_LDP
	DO KR=-1,2
	  RS=J+KR
	  IF(RS .GE. 1 .AND. RS .LE. NI)THEN
	    CALL KN_ORD_SPV_SHADOW(FSF,RS,L,SV(KR))
	  END IF
	END DO
	SCM=0.0_LDP
	SC0=0.0_LDP
	SCP=0.0_LDP
	IF(J .GT. 1 .AND. ABS(PK_DTAU(J-1,L)) .GT. 1.0E-30_LDP)
	1   SCM=(SV(0)-SV(-1))/PK_DTAU(J-1,L)
	IF(ABS(PK_DTAU(J,L)) .GT. 1.0E-30_LDP)
	1   SC0=(SV(1)-SV(0))/PK_DTAU(J,L)
	IF(J+1 .LE. NI-1 .AND. ABS(PK_DTAU(J+1,L)) .GT. 1.0E-30_LDP)
	1   SCP=(SV(2)-SV(1))/PK_DTAU(J+1,L)
!
! DS(j): the three KN_ORD_DS branches with the same secants the
! ring would hold.
!
	IF(J .EQ. 1)THEN
	  SA=SC0
	  SB=SCP
	  TDT=PK_DTAU(1,L)+PK_DTAU(2,L)
	  IF(ABS(TDT) .LT. 1.0E-30_LDP)THEN
	    DD=0.0_LDP
	  ELSE
	    DD=SA+(SA-SB)*PK_DTAU(1,L)/TDT
	  END IF
	  DS1=(SIGN(1.0_LDP,SA)+SIGN(1.0_LDP,DD))*
	1     MIN(ABS(SA),0.5_LDP*ABS(DD))
	ELSE
	  SA=SCM
	  SB=SC0
	  TDT=PK_DTAU(J-1,L)+PK_DTAU(J,L)
	  IF(ABS(TDT) .LT. 1.0E-30_LDP)THEN
	    DD=0.0_LDP
	  ELSE
	    DD=(SA*PK_DTAU(J,L)+SB*PK_DTAU(J-1,L))/TDT
	  END IF
	  DS1=(SIGN(1.0_LDP,SA)+SIGN(1.0_LDP,SB))*
	1     MIN(ABS(SA),ABS(SB),0.5_LDP*ABS(DD))
	END IF
!
! DS(j+1): interior parabola, or the NI endpoint extrapolation
! when j+1 is the inner boundary row.
!
	IF(J+1 .GE. NI)THEN
	  SA=SC0
	  SB=SCM
	  TDT=PK_DTAU(NI-2,L)+PK_DTAU(NI-1,L)
	  IF(ABS(TDT) .LT. 1.0E-30_LDP)THEN
	    DD=0.0_LDP
	  ELSE
	    DD=SA+(SA-SB)*PK_DTAU(NI-1,L)/TDT
	  END IF
	  DS2=(SIGN(1.0_LDP,SA)+SIGN(1.0_LDP,DD))*
	1     MIN(ABS(SA),0.5_LDP*ABS(DD))
	ELSE
	  SA=SC0
	  SB=SCP
	  TDT=PK_DTAU(J,L)+PK_DTAU(J+1,L)
	  IF(ABS(TDT) .LT. 1.0E-30_LDP)THEN
	    DD=0.0_LDP
	  ELSE
	    DD=(SA*PK_DTAU(J+1,L)+SB*PK_DTAU(J,L))/TDT
	  END IF
	  DS2=(SIGN(1.0_LDP,SA)+SIGN(1.0_LDP,SB))*
	1     MIN(ABS(SA),ABS(SB),0.5_LDP*ABS(DD))
	END IF
!
	VS=FSL(J+1,L)*PK_A0(J,L)+
	1   (SV(1)*PK_A1(J,L)+SV(0)*PK_A2(J,L)-
	2   DS2*PK_A3(J,L)-DS1*PK_A4(J,L))
	IF(VS .LT. 0.0_LDP .OR. VS .NE. VS)VS=1.0E-30_LDP
	IF(VS .GT. NONMONO_INEXT_CAP)VS=NONMONO_INEXT_CAP
	KN_SH_EVAL_H=VS
	RETURN
	END
!
! Backward-compatible single-field form: live and full-frozen
! evaluations pass the same field twice.
!
	REAL(KIND=LDP) FUNCTION KN_SH_EVAL(FS,J,L)
	REAL(KIND=LDP) FS(NI,NCF)
	INTEGER J,L
	KN_SH_EVAL=KN_SH_EVAL_H(FS,FS,J,L)
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_SH_CELL (diagnostic): three shadow evaluations per P cell.
!
! VSL (live): re-evaluates the update on the production state.
! |VSL-VNEW| is ENDPOINT_ASSEMBLY_CONSISTENCY -- ring bookkeeping
! and preview lag, including the j=1 endpoint reconstruction. It
! verifies implementation consistency, not mathematical
! correctness (the independent endpoint check lives in the
! drv_knop_endpoint driver).
!
! VSS (full frozen): same update evaluated entirely on the
! pass-start snapshot. |VSS-VNEW| is SHADOW_FULL_ORDER_
! VS_FROZEN -- it mixes spatial-march freshness (FLD(J+1,L))
! and frequency-donor freshness.
!
! VSH (hybrid): spatial inputs live (FSL=FLD), frequency donors
! frozen (FSF=KN_SH_SNAP). DELTA_FREQ = |VSL-VSH| isolates the
! frequency-ordering term: inside KN_ORD_SPV the only field
! arguments are FLD(R,L-1) for expanding cells and the
! FLD(JPR1/2,L+NFM_L) WINX-interpolated donor for compressing
! cells, so building sources on the snapshot freezes exactly
! the frequency coupling.
!
! All three keep the production stencil, boundary, coefficients
! and march direction; only field-read freshness differs.
! Absolute and DCELL-normalised metrics accumulate per group
! into KN_SH_R; NOP_PASS stores the slots. Read-only.
! ----------------------------------------------------------------
	SUBROUTINE KN_SH_CELL(FLD,J,L,VNEW,DNRM,SIG)
	REAL(KIND=LDP) FLD(NI,NCF),VNEW,DNRM
	INTEGER J,L,JG
	REAL(KIND=LDP) VSL,VSS,VSH
	REAL(KIND=LDP) DLV,DLS,DLF,DVN,DSN,DFN
	LOGICAL SIG
	VSL=KN_SH_EVAL(FLD,J,L)
	VSS=KN_SH_EVAL(KN_SH_SNAP,J,L)
	VSH=KN_SH_EVAL_H(FLD,KN_SH_SNAP,J,L)
	DLV=ABS(VSL-VNEW)
	DLS=ABS(VSS-VNEW)
	DLF=ABS(VSL-VSH)
	DVN=DLV/DNRM
	DSN=DLS/DNRM
	DFN=DLF/DNRM
	JG=MIN(J,3)
	CALL KN_SH_ACC(KN_SH_R(1,1),DLV,DVN,JG,J,L,SIG)
	CALL KN_SH_ACC(KN_SH_R(2,1),DLS,DSN,JG,J,L,SIG)
	CALL KN_SH_ACC(KN_SH_R(3,1),DLF,DFN,JG,J,L,SIG)
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_SH_ACC (diagnostic): fold one per-cell discrepancy into a
! group accumulator -- abs max + j-split + argmax + sums of
! squares, absolute and DCELL-normalised, with the
! significant-cell normalised sum and count kept apart.
! ----------------------------------------------------------------
	SUBROUTINE KN_SH_ACC(R,DV,DVN,JG,J,L,SIG)
	REAL(KIND=LDP) R(12),DV,DVN
	INTEGER JG,J,L
	LOGICAL SIG
	IF(DV .GT. R(1))THEN
	  R(1)=DV
	  R(5)=DBLE(J)
	  R(6)=DBLE(L)
	END IF
	R(1+JG)=MAX(R(1+JG),DV)
	R(7)=R(7)+DV*DV
	R(8)=R(8)+1.0_LDP
	R(9)=MAX(R(9),DVN)
	R(10)=R(10)+DVN*DVN
	IF(SIG)THEN
	  R(11)=R(11)+DVN*DVN
	  R(12)=R(12)+1.0_LDP
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_QC cell-level accumulator (diagnostic, [KN_Q_RESID] only):
! called from MARCH and SWEEP_FLD_ORD at each DCELL site while
! L_QP marks the verify pass. The ordered march computes its
! residuals inline (no MARCH call), so without the four gated
! sites there the production ordered census produced zero cell
! samples. Accumulates the exact per-cell normalized defect into
! the per-ray/per-channel histogram, exact threshold counts and
! exact max; the cell argmax itself is recovered at summary time
! from the KN_QA_* per-ray argmax table. A NaN DCELL is counted
! in the sample total but excluded from the distribution (every
! ordering comparison on NaN is false, so only the histogram
! needed a guard). Bins: 1 = DCELL<=0 or NaN, 2 = (0,1e-30),
! 3..402 = log10(DCELL) in [-30,10) at 0.1 dex, 403 = >=1e10.
! Race fix (Phase 4): writes go to the caller ray's own LS slice
! of the *_RAY arrays -- LS is host-associated from
! KNOP_RAY_SOLVE_V1 and unique per in-flight OpenMP iteration,
! and L_IN resolves the channel locally (inward -> 1, outward
! -> 2), so no shared mutable gate or counter is touched. The
! channel totals are reduced serially after the ray loop.
! ----------------------------------------------------------------
	SUBROUTINE KN_Q_ACCUM(DX,DABS,SIG,L_IN)
	REAL(KIND=LDP) DX,DABS
	LOGICAL SIG,L_IN
	INTEGER IB,CH
!
! Allocation-failure path: L_QP still marks the verify pass, but
! the per-ray storage exists only when the refresh setup set
! KN_QC_READY. Without the guard a failed ALLOCATE(STAT=IOS2)
! would leave these writes pointing at unallocated memory.
!
	IF(.NOT.KN_QC_READY)RETURN
	CH=1
	IF(.NOT.L_IN)CH=2
	KN_QC_N_RAY(LS,CH)=KN_QC_N_RAY(LS,CH)+1_8
	IF(DX .GT. KN_QC_MAX_RAY(LS,CH))KN_QC_MAX_RAY(LS,CH)=DX
!
! Significant-cell split: DABS is |VNEW-VOLD| and SIG is the
! production significance test evaluated at the call site. Only
! finite DX values enter the new statistics, matching the
! histogram's NaN guard.
!
	IF(DX .EQ. DX)THEN
	  IF(DABS .GT. KN_QS_ABS_RAY(LS,CH))
	1   KN_QS_ABS_RAY(LS,CH)=DABS
	  IF(SIG)THEN
	    KN_QS_N_RAY(LS,CH)=KN_QS_N_RAY(LS,CH)+1_8
	    IF(DX .GT. KN_QS_MAX_RAY(LS,CH))KN_QS_MAX_RAY(LS,CH)=DX
	    KN_QS_SUM2_RAY(LS,CH)=KN_QS_SUM2_RAY(LS,CH)+DX*DX
	  ELSE
	    IF(DX .GT. KN_QS_FLR_RAY(LS,CH))KN_QS_FLR_RAY(LS,CH)=DX
	  END IF
	END IF
	IF(DX .GT. 1.0E-2_LDP)
	1   KN_QC_NT_RAY(LS,CH,1)=KN_QC_NT_RAY(LS,CH,1)+1_8
	IF(DX .GT. 1.0E-1_LDP)
	1   KN_QC_NT_RAY(LS,CH,2)=KN_QC_NT_RAY(LS,CH,2)+1_8
	IF(DX .GT. 1.0_LDP)
	1   KN_QC_NT_RAY(LS,CH,3)=KN_QC_NT_RAY(LS,CH,3)+1_8
	IF(DX .EQ. DX)THEN
	  IF(DX .LE. 0.0_LDP)THEN
	    IB=1
	  ELSE IF(DX .LT. 1.0E-30_LDP)THEN
	    IB=2
	  ELSE IF(DX .GE. 1.0E10_LDP)THEN
	    IB=403
	  ELSE
	    IB=3+INT((LOG10(DX)+30.0_LDP)/0.1_LDP)
	    IF(IB .LT. 3)IB=3
	    IF(IB .GT. 402)IB=402
	  END IF
	  KN_QC_HIST_RAY(LS,CH,IB)=KN_QC_HIST_RAY(LS,CH,IB)+1_8
	END IF
	RETURN
	END
!
! ----------------------------------------------------------------
! Write the converged ray field back to the lagged depth store with
! the same guards the in-sweep write uses, but an UNRELAXED commit
! (W4, 17-Oct-2026): the inner march's OMEGA_RAY is the only
! under-relaxation on the refresh path. NSTORE counts cells whose
! merged change exceeded 50% (same semantics as the in-sweep
! FG_GS_NCONV); NCAP counts the cap/NaN floor events (same
! semantics as FG_INEXT_CAPPED).
! ----------------------------------------------------------------
	SUBROUTINE WRITE_STORE(FLD,STORE,DMAX)
	REAL(KIND=LDP) FLD(NI,NCF)
	REAL(KIND=LDP) STORE(:,:,:)
	REAL(KIND=LDP) DMAX
	INTEGER KS,LS2,JP2
	REAL(KIND=LDP) V1,V2,DLOC
	REAL(KIND=LDP) VMAX_F(NCF)
!
! Column peak per frequency for the >50% churn count. Without this
! floor a store cell sitting at the 1E-30 write floor counts as
! churned whenever the refreshed field differs at all (|V1-V2|/V2 is
! then >0.5 for any V1>1.5E-30), so the count never decays to zero
! and the maturity gate in SOLVE_FOR_POPS stays closed even when
! every significant cell is converged. The 1E-4*peak significance
! test is the same one MARCH applies to the residual metrics
! (VMAX_L), so NSTORE and NTOT now cover the same cell population.
! edited 28-Sep-2026
!
	DO LS2=1,NCF
	  VMAX_F(LS2)=MAX(1.0E-25_LDP,
	1    MAXVAL(FLD(1:NI,LS2),
	2    MASK=FLD(1:NI,LS2) .EQ. FLD(1:NI,LS2)))
	END DO
	DMAX=0.0_LDP
	DO KS=1,KN_ND
	  KC=COMP_DEPTH_IDX(KS)
	  IF(KC .GE. 1)THEN
	    JP2=J_PNT(KS,LS)
	    IF(JP2 .GE. 1 .AND. JP2 .LE. NI)THEN
! The in-sweep store holds frequency l in slot l-1; the refreshed
! frequency-1 field has no store slot and is not written back.
	      DO LS2=2,NCF
	        V1=FLD(JP2,LS2)
	        IF(V1 .EQ. V1 .AND. V1 .GT. 0.0_LDP)THEN
	          IF(V1 .GT. NONMONO_INEXT_CAP)THEN
	            V1=NONMONO_INEXT_CAP
	            NCAP=NCAP+1
	            NCP_C=NCP_C+1
	          END IF
	        ELSE
	          V1=1.0E-30_LDP
	          IF(.NOT. (FLD(JP2,LS2) .EQ. FLD(JP2,LS2)))THEN
	            NCAP=NCAP+1
	            NCP_C=NCP_C+1
	          END IF
	        END IF
	        V2=STORE(KC,LS,LS2-1)
	        IF(V2 .GT. 0.0_LDP)THEN
	          IF(ABS(V1-V2)/V2 .GT. 0.5_LDP .AND.
	1          MAX(V1,V2) .GT. 1.0E-4_LDP*VMAX_F(LS2))
	2          NSTORE=NSTORE+1
	        ELSE IF(V1 .GT. 1.0E-4_LDP*VMAX_F(LS2))THEN
	          NSTORE=NSTORE+1
	        END IF
! Retained-field delta uses the committed value, not the raw
! solve output -- the gate reads the store, so the metric must
! describe what the store actually holds. A cell the seed left
! at the floor (or non-finite, healed above) counts 1.0 when the
! refresh writes a significant value.
!
! W4 (17-Oct-2026): unrelaxed commit. The inner march already
! under-relaxes via OMEGA_RAY; applying INEXT_RELAX here double-
! damped every slot (effective motion ~0.22 of the map with the
! audited omega=0.5) and locked the marginal |Q|~1 modes at
! per-pass contraction ~0.995. The generation-level INEXT_RELAX
! stays on the sweep write sites only.
!
	        IF(V2 .GT. 0.0_LDP)THEN
	          DLOC=ABS(V1-V2)/MAX(V2,1.0E-4_LDP*VMAX_F(LS2))
	          STORE(KC,LS,LS2-1)=V1
	        ELSE
	          DLOC=0.0_LDP
	          IF(V1 .GT. 1.0E-4_LDP*VMAX_F(LS2))DLOC=1.0_LDP
	          STORE(KC,LS,LS2-1)=V1
	        END IF
	        DMAX=MAX(DMAX,DLOC)
	        IF(KN_WATCH_ON .AND. KN_WC_CH .GE. 1 .AND.
	1       KS .EQ. KN_WATCH_K .AND. LS .EQ. KN_WATCH_LS .AND.
	2       LS2-1 .EQ. KN_WATCH_SLOT)THEN
	          KN_WC_V1R(KN_WC_CH)=FLD(JP2,LS2)
	          KN_WC_V1C(KN_WC_CH)=V1
	          KN_WC_V2(KN_WC_CH)=V2
	          KN_WC_VMX(KN_WC_CH)=VMAX_F(LS2)
!
! KN_WATCH completeness: rebuild the post-INEXT value and the
! limiter flags from the raw field, mirroring the cap block
! above. This path has no FG_COMMIT_NC step, so bit2 stays
! clear; V1I equals V1C here by construction.
!
	          KN_WC_V1I(KN_WC_CH)=FLD(JP2,LS2)
	          KN_WC_FL(KN_WC_CH)=0
	          IF(.NOT. (FLD(JP2,LS2) .EQ. FLD(JP2,LS2) .AND.
	1         FLD(JP2,LS2) .GT. 0.0_LDP))THEN
	            KN_WC_V1I(KN_WC_CH)=1.0E-30_LDP
	            KN_WC_FL(KN_WC_CH)=KN_WC_FL(KN_WC_CH)+2
	          ELSE IF(FLD(JP2,LS2) .GT. NONMONO_INEXT_CAP)THEN
	            KN_WC_V1I(KN_WC_CH)=NONMONO_INEXT_CAP
	            KN_WC_FL(KN_WC_CH)=KN_WC_FL(KN_WC_CH)+1
	          END IF
	          KN_WC_BR(KN_WC_CH)=MERGE(0,1,V2 .GT. 0.0_LDP)
	          KN_WC_DEN(KN_WC_CH)=
	1         MAX(V2,1.0E-4_LDP*VMAX_F(LS2))
	          IF(V2 .LE. 0.0_LDP)
	1         KN_WC_DEN(KN_WC_CH)=1.0E-4_LDP*VMAX_F(LS2)
	          KN_WC_DLOC(KN_WC_CH)=DLOC
	          KN_WC_VPOST(KN_WC_CH)=STORE(KC,LS,LS2-1)
	          KN_WC_HIT(KN_WC_CH)=.TRUE.
	        END IF
	      END DO
	    END IF
	  END IF
	END DO
	RETURN
	END
!
! ----------------------------------------------------------------
! Capped provisional commit (17-Oct-2026, [FG_COMMIT_NC] under
! [FG_COMMIT_CONV]): same write-back as WRITE_STORE, but each cell's
! committed change is bounded by FG_COMMIT_NC times the retained
! value (significance floored at 1E-4 of the frequency column peak,
! matching DLOC's own normalization). A seed fill (V2 at/below the
! write floor) may inject at most NC times that significance floor
! -- an unconverged ray cannot drop a large value into an empty
! slot. NSTORE keeps its >50%-moved semantics; DMAX reports the
! capped delta actually committed.
! ----------------------------------------------------------------
	SUBROUTINE WRITE_STORE_CAP(FLD,STORE,DMAX)
	REAL(KIND=LDP) FLD(NI,NCF)
	REAL(KIND=LDP) STORE(:,:,:)
	REAL(KIND=LDP) DMAX
	INTEGER KS,LS2,JP2
	REAL(KIND=LDP) V1,V2,DLOC,DVB
	REAL(KIND=LDP) VMAX_F(NCF)
!
	DO LS2=1,NCF
	  VMAX_F(LS2)=MAX(1.0E-25_LDP,
	1    MAXVAL(FLD(1:NI,LS2),
	2    MASK=FLD(1:NI,LS2) .EQ. FLD(1:NI,LS2)))
	END DO
	DMAX=0.0_LDP
	DO KS=1,KN_ND
	  KC=COMP_DEPTH_IDX(KS)
	  IF(KC .GE. 1)THEN
	    JP2=J_PNT(KS,LS)
	    IF(JP2 .GE. 1 .AND. JP2 .LE. NI)THEN
	      DO LS2=2,NCF
	        V1=FLD(JP2,LS2)
	        IF(V1 .EQ. V1 .AND. V1 .GT. 0.0_LDP)THEN
	          IF(V1 .GT. NONMONO_INEXT_CAP)THEN
	            V1=NONMONO_INEXT_CAP
	            NCAP=NCAP+1
	            NCP_C=NCP_C+1
	          END IF
	        ELSE
	          V1=1.0E-30_LDP
	          IF(.NOT. (FLD(JP2,LS2) .EQ. FLD(JP2,LS2)))THEN
	            NCAP=NCAP+1
	            NCP_C=NCP_C+1
	          END IF
	        END IF
	        V2=STORE(KC,LS,LS2-1)
!
! Cap the committed change at FG_COMMIT_NC times the retained value
! (or the significance floor when the slot held only a seed). The
! provisional write moves the store toward the refreshed field
! without letting an unconverged iterate ratchet it by an unbounded
! factor per refresh.
!
	        DVB=FG_COMMIT_NC*MAX(V2,1.0E-4_LDP*VMAX_F(LS2))
	        IF(ABS(V1-V2) .GT. DVB)V1=V2+SIGN(DVB,V1-V2)
!
	        IF(V2 .GT. 0.0_LDP)THEN
	          IF(ABS(V1-V2)/V2 .GT. 0.5_LDP .AND.
	1          MAX(V1,V2) .GT. 1.0E-4_LDP*VMAX_F(LS2))
	2          NSTORE=NSTORE+1
	        ELSE IF(V1 .GT. 1.0E-4_LDP*VMAX_F(LS2))THEN
	          NSTORE=NSTORE+1
	        END IF
	        IF(V2 .GT. 0.0_LDP)THEN
	          DLOC=ABS(V1-V2)/MAX(V2,1.0E-4_LDP*VMAX_F(LS2))
	          STORE(KC,LS,LS2-1)=V1
	        ELSE
	          DLOC=0.0_LDP
	          IF(V1 .GT. 1.0E-4_LDP*VMAX_F(LS2))DLOC=1.0_LDP
	          STORE(KC,LS,LS2-1)=V1
	        END IF
	        DMAX=MAX(DMAX,DLOC)
	        IF(KN_WATCH_ON .AND. KN_WC_CH .GE. 1 .AND.
	1       KS .EQ. KN_WATCH_K .AND. LS .EQ. KN_WATCH_LS .AND.
	2       LS2-1 .EQ. KN_WATCH_SLOT)THEN
	          KN_WC_V1R(KN_WC_CH)=FLD(JP2,LS2)
	          KN_WC_V1C(KN_WC_CH)=V1
	          KN_WC_V2(KN_WC_CH)=V2
	          KN_WC_VMX(KN_WC_CH)=VMAX_F(LS2)
!
! KN_WATCH completeness: rebuild the post-INEXT/pre-cap value
! and the limiter flags from the raw field, mirroring the cap
! block above so the record shows which limiter fired. This
! path has no FG_COMMIT_NC step, so bit2 stays clear.
!
	          KN_WC_V1I(KN_WC_CH)=FLD(JP2,LS2)
	          KN_WC_FL(KN_WC_CH)=0
	          IF(.NOT. (FLD(JP2,LS2) .EQ. FLD(JP2,LS2) .AND.
	1         FLD(JP2,LS2) .GT. 0.0_LDP))THEN
	            KN_WC_V1I(KN_WC_CH)=1.0E-30_LDP
	            KN_WC_FL(KN_WC_CH)=KN_WC_FL(KN_WC_CH)+2
	          ELSE IF(FLD(JP2,LS2) .GT. NONMONO_INEXT_CAP)THEN
	            KN_WC_V1I(KN_WC_CH)=NONMONO_INEXT_CAP
	            KN_WC_FL(KN_WC_CH)=KN_WC_FL(KN_WC_CH)+1
	          END IF
	          KN_WC_BR(KN_WC_CH)=MERGE(0,1,V2 .GT. 0.0_LDP)
	          KN_WC_DEN(KN_WC_CH)=
	1         MAX(V2,1.0E-4_LDP*VMAX_F(LS2))
	          IF(V2 .LE. 0.0_LDP)
	1         KN_WC_DEN(KN_WC_CH)=1.0E-4_LDP*VMAX_F(LS2)
	          KN_WC_DLOC(KN_WC_CH)=DLOC
	          KN_WC_VPOST(KN_WC_CH)=STORE(KC,LS,LS2-1)
!
! This path carries the FG_COMMIT_NC provisional limiter; bit2
! records whether |V1_post-INEXT - V2| exceeded its bound. The
! test mirrors the limiter above using the rebuilt V1I.
!
	          IF(ABS(KN_WC_V1I(KN_WC_CH)-V2) .GT.
	1         FG_COMMIT_NC*MAX(V2,1.0E-4_LDP*VMAX_F(LS2)))
	2         KN_WC_FL(KN_WC_CH)=KN_WC_FL(KN_WC_CH)+4
	          KN_WC_HIT(KN_WC_CH)=.TRUE.
	        END IF
	      END DO
	    END IF
	  END IF
	END DO
	RETURN
	END
!
! ----------------------------------------------------------------
! W7 (17-Oct-2026): hot-pass extension test. Returns .TRUE. and
! sets the host-scope W_LO/W_HI window when the last-pass residual
! field is confined to a contiguous run of above-tolerance
! frequencies, the per-ray KN_RAY_HOTPASSES budget remains, and the
! refresh-wide KN_HOT_TOTAL_PASSES cap has not been reached. The
! run window is extended +/-2 frequencies to cover the upwind reads
! of the marginal cells.
! ----------------------------------------------------------------
	LOGICAL FUNCTION TRY_HOT()
	INTEGER L_H
	TRY_HOT=.FALSE.
	IF(KN_RAY_HOTPASSES .LE. 0)RETURN
	IF(KN_HOT_TOTAL_PASSES .LE. 0)RETURN
	IF(KN_HOT_SPENT .GE. KN_HOT_TOTAL_PASSES)RETURN
	W_LO=NCF
	W_HI=1
	DO L_H=1,NCF
	  IF(RES_FREQ(L_H) .GT. KN_RAY_TOL_EFF)THEN
	    W_LO=MIN(W_LO,L_H)
	    W_HI=MAX(W_HI,L_H)
	  END IF
	END DO
	IF(W_HI .LT. W_LO)RETURN
	W_LO=MAX(1,W_LO-2)
	W_HI=MIN(NCF,W_HI+2)
	TRY_HOT=.TRUE.
	RETURN
	END
!
! ----------------------------------------------------------------
! W9 (17-Oct-2026): max committed-write jump for the FG_COMMIT_JUMP
! guard. Measures max |V1-V2|/MAX(V2,column peak/FG_COMMIT_JUMP)
! over the cells the store already holds (V2>0 and finite). Fills
! into never-committed frequency columns are bounded by the
! sibling-ray peak at the same field frequency (VMAX_X); only a
! column that is at the floor for every ray (true cold start) is
! exempt, so a fresh seed can still land. The guard bounds the
! committed-near-blowup class (audit: retained delta 4.19E-1 ->
! 5.03E3) while allowing genuine factor-of-few rewrites.
! ----------------------------------------------------------------
	REAL(KIND=LDP) FUNCTION FG_JUMP_MAX(FLD,STORE,REF,ICH)
	REAL(KIND=LDP) FLD(NI,NCF)
	REAL(KIND=LDP) STORE(:,:,:)
	REAL(KIND=LDP) REF(:)
	INTEGER ICH
	INTEGER KS,LS2,JP2
	REAL(KIND=LDP) V1,V2
	REAL(KIND=LDP) VMAX_S(NCF)
	REAL(KIND=LDP) VR,JT_BEST,JT_V1S
	INTEGER JT_KS,JT_KC,JT_JP,JT_L2,JT_NSKIP
	INTEGER KN_CEN_IB,KN_CEN_IT
	LOGICAL L_DIAG,L_CEN
	FG_JUMP_MAX=0.0_LDP
!
! KN_JUMP_DIAG (diagnostic, read-only): track the cell behind the
! return value. L_DIAG is resolved once; every write targets only
! this call's own (LS,ICH) slice of KN_JT. Branch codes and the
! tie rule are documented at the KN_JT_REC declaration.
!
	L_DIAG=KN_JUMP_DIAG .AND. KN_JT_READY
	L_CEN=KN_JUMP_DIAG .AND. KN_CEN_READY
	JT_BEST=0.0_LDP; JT_V1S=0.0_LDP
	JT_KS=0; JT_KC=0; JT_JP=0; JT_L2=0; JT_NSKIP=0
!
! Store-column peak per frequency. The jump test is keyed on the
! retained store's own scale, not the new field's: a write is a
! suspicious jump only when it is both >FG_COMMIT_JUMP times the
! stored value AND larger than the whole stored column peak. The
! old 1E-4*VMAX_F floor rejected every seed-replacement write
! (floor cells hold +1E-30, not 0, so the V2<=0 skip never saw
! them) and left the store frozen at its seed for the whole run.
!
	DO LS2=1,NCF
	  VMAX_S(LS2)=0.0_LDP
	END DO
	DO KS=1,KN_ND
	  KC=COMP_DEPTH_IDX(KS)
	  IF(KC .GE. 1)THEN
	    DO LS2=2,NCF
	      V2=STORE(KC,LS,LS2-1)
	      IF(ABS(V2) .LE. HUGE(V2))VMAX_S(LS2)=MAX(VMAX_S(LS2),V2)
	    END DO
	  END IF
	END DO
	DO KS=1,KN_ND
	  KC=COMP_DEPTH_IDX(KS)
	  IF(L_DIAG .AND. KC .LT. 1)JT_NSKIP=JT_NSKIP+1
	  IF(KC .GE. 1)THEN
	    JP2=J_PNT(KS,LS)
	    IF(L_DIAG .AND.
	1   (JP2 .LT. 1 .OR. JP2 .GT. NI))JT_NSKIP=JT_NSKIP+1
	    IF(JP2 .GE. 1 .AND. JP2 .LE. NI)THEN
	      DO LS2=2,NCF
	        IF(L_CEN)KN_CEN_NCELL(LS,ICH)=
	1       KN_CEN_NCELL(LS,ICH)+1
	        V1=FLD(JP2,LS2)
	        IF(.NOT.(ABS(V1) .LE. HUGE(V1)))THEN
	          IF(L_DIAG)THEN
	            V2=STORE(KC,LS,LS2-1)
	            KN_JT(LS,ICH)%BR=1
	            KN_JT(LS,ICH)%KS=KS
	            KN_JT(LS,ICH)%KC=KC
	            KN_JT(LS,ICH)%JP=JP2
	            KN_JT(LS,ICH)%L2=LS2
	            KN_JT(LS,ICH)%V1=V1
	            KN_JT(LS,ICH)%V2=V2
	            KN_JT(LS,ICH)%VMS=VMAX_S(LS2)
	            KN_JT(LS,ICH)%REF=REF(LS2)
	            KN_JT(LS,ICH)%NF=.TRUE.
	            KN_JT(LS,ICH)%NSKIP=JT_NSKIP
	            KN_JT(LS,ICH)%JVAL=HUGE(FG_JUMP_MAX)
	          END IF
	          IF(L_CEN)KN_CEN_JMAX(LS,ICH)=HUGE(FG_JUMP_MAX)
	          FG_JUMP_MAX=HUGE(FG_JUMP_MAX)
	          RETURN
	        END IF
! WRITE_STORE floors non-positive output to 1E-30; floor-bound
! cells are ordinary events, not whole-ray veto grounds. Judge
! the value actually written.
	        V1=MAX(V1,1.0E-30_LDP)
	        V1=MIN(V1,NONMONO_INEXT_CAP)
! A frequency column whose store peak is at the write floor has no
! committed field of its own to compare against. Fills there were
! once exempt entirely, which let a converged-classified ray seed a
! column with an extreme value -- the failure channel
! (committed delta ~3E7 while JUMP stayed under the bound). Fall
! back to the sibling reference snapped before the parallel loop
! (KN_JMP_SIBREF_V1): rays sample the same atmosphere, so a
! genuine seed lands within FG_COMMIT_JUMP of the median ray
! peak. REF<=0 means no sane sibling sample (true cold start)
! and the fill stays exempt.
	        IF(VMAX_S(LS2) .LE. 1.0E-28_LDP)THEN
	          IF(L_CEN)KN_CEN_NFLR(LS,ICH)=
	1         KN_CEN_NFLR(LS,ICH)+1
	          IF(REF(LS2) .GT. 1.0E-28_LDP .AND.
	1          V1 .GT. FG_COMMIT_JUMP*REF(LS2))THEN
	            IF(L_DIAG)THEN
	              V2=STORE(KC,LS,LS2-1)
	              KN_JT(LS,ICH)%BR=2
	              KN_JT(LS,ICH)%KS=KS
	              KN_JT(LS,ICH)%KC=KC
	              KN_JT(LS,ICH)%JP=JP2
	              KN_JT(LS,ICH)%L2=LS2
	              KN_JT(LS,ICH)%V1=V1
	              KN_JT(LS,ICH)%V2=V2
	              KN_JT(LS,ICH)%VMS=VMAX_S(LS2)
	              KN_JT(LS,ICH)%REF=REF(LS2)
	              KN_JT(LS,ICH)%RATIO=V1/REF(LS2)
	              KN_JT(LS,ICH)%THR=FG_COMMIT_JUMP*REF(LS2)
	              KN_JT(LS,ICH)%NSKIP=JT_NSKIP
	              KN_JT(LS,ICH)%JVAL=HUGE(FG_JUMP_MAX)
	            END IF
	            IF(L_CEN)KN_CEN_JMAX(LS,ICH)=HUGE(FG_JUMP_MAX)
	            FG_JUMP_MAX=HUGE(FG_JUMP_MAX)
	            RETURN
	          END IF
	          CYCLE
	        END IF
	        V2=STORE(KC,LS,LS2-1)
	        IF(V2 .LE. 0.0_LDP .OR. .NOT.(ABS(V2) .LE. HUGE(V2)))THEN
	          IF(L_CEN)KN_CEN_NSKV(LS,ICH)=
	1         KN_CEN_NSKV(LS,ICH)+1
	          CYCLE
	        END IF
	        VR=ABS(V1-V2)/
	1        MAX(V2,VMAX_S(LS2)/FG_COMMIT_JUMP)
	        IF(L_DIAG .AND. VR .GT. JT_BEST)THEN
	          JT_BEST=VR; JT_V1S=V1
	          JT_KS=KS; JT_KC=KC; JT_JP=JP2; JT_L2=LS2
	        END IF
!
! KN_CEN (diagnostic): per-ray exceed counter, coarse
! (depth,log-frequency-band) histogram and the KN_CEN_NTOP
! largest-VR records. Top insertion is strict >, so the first
! cell in (KS,LS2) scan order wins ties -- the same rule the
! KN_JT trigger record uses.
!
	        IF(L_CEN)THEN
	          IF(VR .GT. FG_COMMIT_JUMP)THEN
	            KN_CEN_NEXC(LS,ICH)=KN_CEN_NEXC(LS,ICH)+1
	            KN_CEN_IB=1+INT(LOG(REAL(LS2,KIND=LDP))/
	1           LOG(REAL(NCF,KIND=LDP))*KN_CEN_NB)
	            KN_CEN_IB=MAX(1,MIN(KN_CEN_NB,KN_CEN_IB))
	            KN_CEN_HIST(LS,ICH,KS,KN_CEN_IB)=
	1           KN_CEN_HIST(LS,ICH,KS,KN_CEN_IB)+1
	          END IF
	          IF(VR .GT. KN_CEN_TOP(LS,ICH,KN_CEN_NTOP)%VR)THEN
	            KN_CEN_IT=KN_CEN_NTOP
	            DO WHILE(KN_CEN_IT .GT. 1 .AND.
	1           VR .GT. KN_CEN_TOP(LS,ICH,KN_CEN_IT-1)%VR)
	              KN_CEN_TOP(LS,ICH,KN_CEN_IT)=
	1             KN_CEN_TOP(LS,ICH,KN_CEN_IT-1)
	              KN_CEN_IT=KN_CEN_IT-1
	            END DO
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%RS=LS
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%CH=ICH
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%KS=KS
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%KC=KC
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%JP=JP2
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%L2=LS2
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%V1=V1
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%V2=V2
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%VMS=VMAX_S(LS2)
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%VR=VR
	            KN_CEN_TOP(LS,ICH,KN_CEN_IT)%RAT=V1/V2
	          END IF
	        END IF
	        FG_JUMP_MAX=MAX(FG_JUMP_MAX,VR)
	      END DO
	    END IF
	  END IF
	END DO
!
! Ordinary-jump record: the cell that set the running maximum.
! Strict > keeps the first cell in (KS,LS2) scan order on ties.
!
	IF(L_DIAG .AND. JT_BEST .GT. 0.0_LDP)THEN
	  KN_JT(LS,ICH)%BR=3
	  KN_JT(LS,ICH)%KS=JT_KS
	  KN_JT(LS,ICH)%KC=JT_KC
	  KN_JT(LS,ICH)%JP=JT_JP
	  KN_JT(LS,ICH)%L2=JT_L2
	  KN_JT(LS,ICH)%V1=JT_V1S
	  KN_JT(LS,ICH)%V2=STORE(JT_KC,LS,JT_L2-1)
	  KN_JT(LS,ICH)%VMS=VMAX_S(JT_L2)
	  KN_JT(LS,ICH)%REF=REF(JT_L2)
	  KN_JT(LS,ICH)%RATIO=JT_BEST
	  KN_JT(LS,ICH)%THR=FG_COMMIT_JUMP
	  KN_JT(LS,ICH)%JVAL=FG_JUMP_MAX
	  KN_JT(LS,ICH)%NSKIP=JT_NSKIP
	END IF
	IF(L_CEN)KN_CEN_JMAX(LS,ICH)=FG_JUMP_MAX
	RETURN
	END
!
! ----------------------------------------------------------------
! W2 (17-Oct-2026): diverged-ray store heal. A diverged ray skips
! the store write, so a poisoned slot would re-seed the next
! refresh and re-diverge -- the mechanism that held GS_MAXCHG=1.0
! for the whole run. Slots that are non-finite, non-positive, or
! above FG_DIV_HEAL_CAP times the per-depth median of the sane
! values are zeroed; the next refresh then takes the seeded floor
! path for those cells (mirrors the MOM heal).
! ----------------------------------------------------------------
	SUBROUTINE HEAL_STORE(STORE)
	REAL(KIND=LDP) STORE(:,:,:)
	INTEGER KS,LS2,KC,NV,NHL,II,JJ
	REAL(KIND=LDP) VMED,VT,VSORT(NCF)
	NHL=0
	DO KS=1,KN_ND
	  KC=COMP_DEPTH_IDX(KS)
	  IF(KC .GE. 1)THEN
	    NV=0
	    DO LS2=1,NCF-1
	      IF(STORE(KC,LS,LS2) .GT. 0.0_LDP .AND.
	1         STORE(KC,LS,LS2) .LT. HUGE(STORE))THEN
	        NV=NV+1
	        VSORT(NV)=STORE(KC,LS,LS2)
	      END IF
	    END DO
!
! Fully poisoned row (edited 19-Oct-2026): with no sane
! slot there is no median to build on; the old CYCLE left every
! NaN/negative entry in place, so SEED_FLD re-seeded NaN at residual
! 1.0 every refresh -- the failure this heal exists to break. Zero
! the whole row so the next refresh takes the seeded floor path.
!
	    IF(NV .EQ. 0)THEN
	      DO LS2=1,NCF-1
	        IF(STORE(KC,LS,LS2) .NE. 0.0_LDP)THEN
	          STORE(KC,LS,LS2)=0.0_LDP
	          NHL=NHL+1
	        END IF
	      END DO
	      CYCLE
	    END IF
!
! Median of the sane values, insertion sort -- per-depth scale
! reference for the poisoned-slot test. NCF is O(100), so the
! O(N^2) cost only lands on diverged rays.
!
	    DO II=2,NV
	      VT=VSORT(II)
	      JJ=II-1
	      DO WHILE(JJ .GE. 1)
	        IF(VSORT(JJ) .LE. VT)EXIT
	        VSORT(JJ+1)=VSORT(JJ)
	        JJ=JJ-1
	      END DO
	      VSORT(JJ+1)=VT
	    END DO
	    VMED=VSORT((NV+1)/2)
	    DO LS2=1,NCF-1
	      IF(STORE(KC,LS,LS2) .NE. 0.0_LDP .AND.
	1         (.NOT. (STORE(KC,LS,LS2) .GT. 0.0_LDP) .OR.
	2         .NOT. (STORE(KC,LS,LS2) .LT. HUGE(STORE)) .OR.
	3         STORE(KC,LS,LS2) .GT. FG_DIV_HEAL_CAP*VMED))THEN
	        STORE(KC,LS,LS2)=0.0_LDP
	        NHL=NHL+1
	      END IF
	    END DO
	  END IF
	END DO
!$OMP CRITICAL (FG_HEAL_UPD)
	FG_DIV_HEAL=FG_DIV_HEAL+NHL
!$OMP END CRITICAL (FG_HEAL_UPD)
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_SEED_SETUP_P (diagnostic, phase 5.4, [KN_SEED_ARM]): called
! once per refresh on the probe ray right after SEED_FLD fills
! the I_P field. Copies the retained seed into KN_DK_XREF (the
! fixed reference: identical across arms while the store is
! unchanged), builds the fixed per-cell weight
! W(j,L)=1/MAX(|xref(j,L)|,1E-4*colmax(xref,L)), applies the
! armed seed to FLD, seeds the pass ring with x_0
! and archives xref + x_0 to an unformatted file. Runs only on
! the probe ray's own thread (L_SEED) so no synchronization is
! needed. An allocation failure leaves the retained seed in
! place with KN_DK_RDY false -- the solve itself is untouched.
! ----------------------------------------------------------------
	SUBROUTINE KN_SEED_SETUP_P(FLD,STORE)
	REAL(KIND=LDP) FLD(NI,NCF)
	REAL(KIND=LDP) STORE(:,:,:)
	INTEGER IOS2,K,L,LUS,NCHG,NSIG
	REAL(KIND=LDP) CM,DKT,DKX
	LOGICAL DIMOK
	CHARACTER*80 SDFN
	KN_SEED_USED=KN_SEED_ARM
	KN_SEED_NMAP=0
	KN_SEED_NFILL=0
	KN_SEED_NUNM=0
	KN_SEED_NRET=0
	KN_SEED_DAB=-1.0_LDP
	KN_SEED_RMAX=-1.0_LDP
	KN_SEED_SCHG=-1.0_LDP
	KN_DK_RDY=.FALSE.
!
	DIMOK=.FALSE.
	IF(ALLOCATED(KN_DK_XREF) .AND. ALLOCATED(KN_DK_HIST) .AND.
	1   ALLOCATED(KN_DK_X0) .AND. ALLOCATED(KN_DK_W) .AND.
	2   ALLOCATED(KN_DK_SGN) .AND. ALLOCATED(KN_SH_SNAP))THEN
	  DIMOK=SIZE(KN_DK_XREF,1) .EQ. NI .AND.
	1       SIZE(KN_DK_XREF,2) .EQ. NCF .AND.
	2       SIZE(KN_DK_HIST,1) .EQ. NI .AND.
	3       SIZE(KN_DK_HIST,3) .EQ. 5 .AND.
	4       SIZE(KN_DK_W,1) .EQ. NI .AND.
	5       SIZE(KN_DK_W,2) .EQ. NCF .AND.
	6       SIZE(KN_DK_SGN,1) .EQ. NI .AND.
	7       SIZE(KN_DK_SGN,2) .EQ. NCF .AND.
	8       SIZE(KN_SH_SNAP,1) .EQ. NI .AND.
	9       SIZE(KN_SH_SNAP,2) .EQ. NCF
	END IF
	IF(.NOT. DIMOK)THEN
	  IF(ALLOCATED(KN_DK_XREF))DEALLOCATE(KN_DK_XREF)
	  IF(ALLOCATED(KN_DK_X0))DEALLOCATE(KN_DK_X0)
	  IF(ALLOCATED(KN_DK_HIST))DEALLOCATE(KN_DK_HIST)
	  IF(ALLOCATED(KN_DK_W))DEALLOCATE(KN_DK_W)
	  IF(ALLOCATED(KN_DK_SGN))DEALLOCATE(KN_DK_SGN)
	  IF(ALLOCATED(KN_SH_SNAP))DEALLOCATE(KN_SH_SNAP)
	  ALLOCATE(KN_DK_XREF(NI,NCF),KN_DK_X0(NI,NCF),
	1     KN_DK_HIST(NI,NCF,5),KN_DK_W(NI,NCF),
	2     KN_DK_SGN(NI,NCF),KN_SH_SNAP(NI,NCF),STAT=IOS2)
	  IF(IOS2 .NE. 0)RETURN
	END IF
	KN_DK_XREF(1:NI,1:NCF)=FLD(1:NI,1:NCF)
	DO L=1,NCF
	  CM=0.0_LDP
	  DO K=1,NI
	    CM=MAX(CM,ABS(KN_DK_XREF(K,L)))
	  END DO
	  DO K=1,NI
	    IF(CM .GT. 0.0_LDP)THEN
	      KN_DK_W(K,L)=1.0_LDP/
	1         MAX(ABS(KN_DK_XREF(K,L)),1.0E-4_LDP*CM)
	    ELSE
	      KN_DK_W(K,L)=0.0_LDP
	    END IF
	  END DO
	END DO
!
! Arm injection: arm A and arm A/A keep the retained seed; arm B
! overlays leave-one-out same-depth sibling medians only where a
! valid sample exists; arm C replays the previous refresh's last
! P iterate and marks the cold-start fallback when none exists.
!
	IF(KN_SEED_ARM .EQ. 1)THEN
	  CALL KN_SEED_SIB(FLD,STORE,KN_SEED_NMAP,KN_SEED_NFILL,
	1     KN_SEED_NUNM)
	ELSE IF(KN_SEED_ARM .EQ. 2)THEN
	  IF(KN_SEED_PCV .AND. ALLOCATED(KN_SEED_PC) .AND.
	1    SIZE(KN_SEED_PC,1) .EQ. NI .AND.
	2    SIZE(KN_SEED_PC,2) .EQ. NCF)THEN
	    FLD(1:NI,1:NCF)=KN_SEED_PC(1:NI,1:NCF)
	  ELSE
	    KN_SEED_USED=4
	  END IF
	END IF
!
! Seed-difference statistics vs the retained reference: the
! weighted distance uses the same per-cell weight as d_k, RMAX
! is the largest single-cell replacement, SCHG the fraction of
! significant cells the arm actually changed. Arms A and A/A
! inject nothing, so all three read zero by construction -- a
! recorded consistency check, not a computed result.
!
	KN_SEED_NRET=MAX(0,KN_SEED_NMAP-KN_SEED_NFILL)
	DKT=0.0_LDP
	DKX=0.0_LDP
	KN_SEED_RMAX=0.0_LDP
	NCHG=0
	NSIG=0
	DO L=1,NCF
	  CM=0.0_LDP
	  DO K=1,NI
	    CM=MAX(CM,ABS(KN_DK_XREF(K,L)))
	  END DO
	  DO K=1,NI
	    DKT=DKT+(KN_DK_W(K,L)*(FLD(K,L)-
	1        KN_DK_XREF(K,L)))**2
	    DKX=DKX+(KN_DK_W(K,L)*KN_DK_XREF(K,L))**2
	    KN_SEED_RMAX=MAX(KN_SEED_RMAX,
	1        ABS(FLD(K,L)-KN_DK_XREF(K,L)))
	    IF(MAX(ABS(FLD(K,L)),ABS(KN_DK_XREF(K,L))) .GT.
	1        1.0E-4_LDP*CM)THEN
	      NSIG=NSIG+1
	      IF(FLD(K,L) .NE. KN_DK_XREF(K,L))NCHG=NCHG+1
	    END IF
	  END DO
	END DO
	KN_SEED_DAB=SQRT(DKT)/SQRT(MAX(DKX,1.0E-300_LDP))
	IF(NSIG .GT. 0)KN_SEED_SCHG=DBLE(NCHG)/DBLE(NSIG)
	KN_DK_NDEAD=COUNT(KN_DK_W(1:NI,1:NCF) .EQ. 0.0_LDP)
	KN_DK_SGN(1:NI,1:NCF)=0_1
	KN_DK_EOD(1:2)=0.0_LDP
	KN_DK_X0(1:NI,1:NCF)=FLD(1:NI,1:NCF)
	KN_DK_HIST(1:NI,1:NCF,1)=FLD(1:NI,1:NCF)
	KN_DK_HIST(1:NI,1:NCF,2)=FLD(1:NI,1:NCF)
	KN_DK_HIST(1:NI,1:NCF,3)=FLD(1:NI,1:NCF)
	KN_DK_HIST(1:NI,1:NCF,4)=FLD(1:NI,1:NCF)
	KN_DK_HIST(1:NI,1:NCF,5)=FLD(1:NI,1:NCF)
	KN_DK_RDY=.TRUE.
!
!$OMP CRITICAL (KN_SEED_IO)
	WRITE(SDFN,'(A,I4.4,A,I1,A,I4.4,A)')
	1   'KNSEED_P_L',LS,'_a',KN_SEED_ARM,'_r',KN_JT_REFRESH,
	2   '.bin'
	OPEN(NEWUNIT=LUS,FILE=SDFN,FORM='UNFORMATTED',
	1     STATUS='REPLACE',ACTION='WRITE',IOSTAT=IOS2)
	IF(IOS2 .EQ. 0)THEN
	  WRITE(LUS)NI,NCF,LS,KN_SEED_ARM,KN_SEED_USED,KN_JT_REFRESH,
	1     KN_SEED_NMAP,KN_SEED_NFILL,KN_SEED_NUNM,KN_SEED_NRET,
	2     KN_SEED_PCIX,KN_SEED_PCREF,KN_SEED_PCNP,KN_DK_NDEAD
	  WRITE(LUS)KN_SEED_DAB,KN_SEED_RMAX,KN_SEED_SCHG,
	1     KN_SEED_PCRS
	  WRITE(LUS)KN_DK_XREF(1:NI,1:NCF)
	  WRITE(LUS)KN_DK_X0(1:NI,1:NCF)
	  CLOSE(LUS)
	END IF
!$OMP END CRITICAL (KN_SEED_IO)
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_SEED_SAVE_P (diagnostic): stash the probe ray's final P
! iterate as arm C's next-refresh seed. Persists across
! refreshes inside the module allocation; reallocated only when
! the ray's dimensions change (grid revision invalidates the
! old candidate implicitly by shape).
! ----------------------------------------------------------------
	SUBROUTINE KN_SEED_SAVE_P(FLD,RES_S,NP_S)
	REAL(KIND=LDP) FLD(NI,NCF)
	REAL(KIND=LDP) RES_S
	INTEGER IOS2,NP_S
	IF(ALLOCATED(KN_SEED_PC))THEN
	  IF(SIZE(KN_SEED_PC,1) .NE. NI .OR.
	1     SIZE(KN_SEED_PC,2) .NE. NCF)THEN
	    DEALLOCATE(KN_SEED_PC)
	    KN_SEED_PCV=.FALSE.
	  END IF
	END IF
	IF(.NOT. ALLOCATED(KN_SEED_PC))THEN
	  ALLOCATE(KN_SEED_PC(NI,NCF),STAT=IOS2)
	  IF(IOS2 .NE. 0)RETURN
	END IF
	KN_SEED_PC(1:NI,1:NCF)=FLD(1:NI,1:NCF)
	KN_SEED_PCREF=KN_JT_REFRESH
	KN_SEED_PCNP=NP_S
	KN_SEED_PCRS=RES_S
	KN_SEED_PCV=.TRUE.
	RETURN
	END
!
! ----------------------------------------------------------------
! KN_SEED_SIB (diagnostic, arm B): overwrite FLD(JP2,LS2) with
! the same-depth sibling median of STORE(KC,:,LS2-1) taken over
! rays with a valid J_PNT at depth KS and a finite positive
! retained value -- the KN_SIB_DEPTH_SNAP_V1 sample and
! nearest-rank convention. Cells with no mappable ray point or
! an empty sibling sample keep the retained seed, so the arm
! tests the stale-store structure without inventing values
! where the geometry gives none.
! ----------------------------------------------------------------
	SUBROUTINE KN_SEED_SIB(FLD,STORE,NMAP,NFILL,NUNM)
	REAL(KIND=LDP) FLD(NI,NCF)
	REAL(KIND=LDP) STORE(:,:,:)
	INTEGER NMAP,NFILL,NUNM
	INTEGER KS,KC,JP2,LS2,RS,NOK,I2,J2,JP,IOS2
	REAL(KIND=LDP) V,VT
	REAL(KIND=LDP), ALLOCATABLE :: WRK(:)
	NMAP=0
	NFILL=0
	NUNM=0
	ALLOCATE(WRK(KN_NP),STAT=IOS2)
	IF(IOS2 .NE. 0)RETURN
	DO KS=1,KN_ND
	  KC=COMP_DEPTH_IDX(KS)
	  IF(KC .LT. 1)THEN
	    NUNM=NUNM+NCF-1
	    CYCLE
	  END IF
	  JP2=J_PNT(KS,LS)
	  IF(JP2 .LT. 1 .OR. JP2 .GT. NI)THEN
	    NUNM=NUNM+NCF-1
	    CYCLE
	  END IF
	  DO LS2=2,NCF
	    NMAP=NMAP+1
	    NOK=0
	    DO RS=1,KN_NP
	      IF(RS .EQ. LS)CYCLE
	      JP=J_PNT(KS,RS)
	      IF(JP .LT. 1 .OR. JP .GT. NI_RAY(RS))CYCLE
	      V=STORE(KC,RS,LS2-1)
	      IF(.NOT.(ABS(V) .LE. HUGE(V)))CYCLE
	      IF(V .LE. 0.0_LDP)CYCLE
	      NOK=NOK+1
	      WRK(NOK)=V
	    END DO
	    IF(NOK .LT. 1)CYCLE
	    DO I2=2,NOK
	      VT=WRK(I2)
	      J2=I2-1
	      DO WHILE(J2 .GE. 1)
	        IF(WRK(J2) .LE. VT)EXIT
	        WRK(J2+1)=WRK(J2)
	        J2=J2-1
	      END DO
	      WRK(J2+1)=VT
	    END DO
	    FLD(JP2,LS2)=WRK((NOK+1)/2)
	    NFILL=NFILL+1
	  END DO
	END DO
	DEALLOCATE(WRK)
	RETURN
	END
!
	END
