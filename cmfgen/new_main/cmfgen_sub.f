!
! Main Subroutine to self consistently solve the equation of transfer and the
! equations of statistical equilibrium for a spherically extended atmosphere
! in the presence of outflows.
!
! At present the atmosphere considered to consist of
!      H, He, plus other species such as C, N, O and Fe.
! Eithe H or He must be present.
!
! Abundances are un-normalized relative fractional abundances (i.e. specified
! specified with respect to some arbitrary species X. Generally we have used
! He as X. If negative they are interpreted as mass-fractions.
!
! Several options are available for handeling both the lines and continuum.
! Some options have not been recently tested.
!
! Inclusion of new species is generally straightforward. Only the
! calling routine, CMFGEN, needs to modified. The main work is in
! collating the atomic data. Dynamical memory allocation is used.
!
! 
!
	SUBROUTINE CMFGEN_SUB(ND,NC,NP,NT,
	1                     NUM_BNDS,NION,DIAG_INDX,
	1                     NDMAX,NPMAX,NCF_MAX,NLINE_MAX,
	1                     TX_OFFSET,MAX_SIM,NM,NM_KI,NLF)
	USE SET_KIND_MODULE
	USE MOD_CMFGEN
	USE ANG_QW_MOD
	USE CMF_SOB_MOD
	USE CONTROL_VARIABLE_MOD
	USE OPAC_MOD
	USE STEQ_DATA_MOD
	USE MOD_LEV_DIS_BLK
	USE LINE_VEC_MOD
	USE LINE_MOD
	USE RADIATION_MOD
	USE SHOCK_POWER_MOD
	USE UPDATE_KEYWORD_INTERFACE
	USE VAR_RAD_MOD
	USE EDDFAC_REC_DEFS_MOD
	USE JFNK_CMFGEN_INT_MOD, ONLY: JFNK_SWEEP_CB,JFNK_EDD_START_REC,
	1    JFNK_N_RESIDUAL_EVALS,JFNK_N_JVP_EVALS,JFNK_N_PROBE_EVALS
	USE ITER_LEDGER_MOD
	USE LAM_HANDOFF_MOD
	USE ITER_LOG_FMT_MOD
	IMPLICIT NONE
!
! Altered 16-Oct-2026 : Stage-B trace polish admits a material hidden
!                          demand instead of holding without sweeping
!                          (edited).
! Altered 15-Oct-2026 : DO_LAM_AUTO handoff under nonmono flags requires
!                          CNT_STABLE_LAM >= N_STABLE_LAM (edited).
! Altered 05-Oct-2026 : Sized non-monotonic VINF from MAXVAL(ABS(V)) (edited).
! Altered 05-Oct-2026 : Kept the star iteration separator and added a setup subheader (edited).
! Altered 11-Aug-2024 : Fixed bug with Copper - species abbreviation incorrect (24-Jan-2025)
! Altered 02-Aug-2024 : Minor cleaning. Changed minimum valuer for RLUMST & warning output.
! Altered 17-Aug-2019 : Default for DO_T_AUTO is now TRUE. Incorporated into IBIS versions.
! Altered 16-Aug-2019 : Now output Planck mean to RVTJ.
! Altered Jul/Aug 2019: Extensive changes to treat electron energy balance equation (done on OSIRIS),
!                          and PNT srce option.
!                          Call SET_ANG_QW_V2 insted of SET_ANG_QW_V2
!                          Call STEQ_MULTI_V10 insted of STEQ_MULTI_V9
!                          Calls to EHB routines added.
! Aleterd 06-Sep-2016 : Output more R digits to MEANOPAC.
! Altered 29-Sep-2015 : Changed back to COMP_OPAC (Different TWO_PHOT in routine)
! Altered 24-Jul-2015 : Added HMI, Changed to COMP_OPAC_V2 (cur_hmi, 19-Aug-2015)
! Altered 27-Mar-2013 : dE_WORK and RAD_DECAY_LUM updated for clumping.
!                       LUWARN inserted (done earlier)
!                       LIN_PROF_SIM is now depth dependent -- code cannow handle depth dependent
!                          line profiles.
!                       Calls to AUTO_CLUMP_REV and SPECIFY_IT_CYCLE added.
! Altered 6-Dec-2013 : When removing lines from the variation set we assume a minimum terminal
!                          velocity of 300 km/s. Important for plane-parallel models with Vinf=0.
! Altered 29-Nov-2011 : Call to STEQ_CO_MOV_DERIV changed to _V3. Done to facilitae
!                         hadling of additional levels with time dependence.
! Altered 07-Nov-2011 : Now output MNL_F, MNUP_F to NETRATE and TOTRATE.
! Altered -2011 : Extensive alterations to handle low temperatures.
!                       Extensive alterations to include non-thermal ionizations
! Altered 19-Jan-2009 : SL otion inserted; rd_f_to_s_ids_v2.f now used.
! Altered 16-Feb-2006 : Changed and modified over 2 month period. Section solving for
!                         populations and performing NG acceleration etc removed to
!                         subroutine (SOLVE_FOR_POPS). Routines added to allow time
!                         variability of the statistical equilibrium equations.
!                         Currently these are only for a Hubble law flow. Relativistic
!                         terms added to COMP_OBS (now COMP_OBS_V2).
! Altered 20-Feb-2005 : Changed to use FLUX_MEAN & ROSS_MEAN which are defined in
!                         MOD_CMFGEN. Previusly used FLUXMEAN & ROSSMEAN defined in
!                         RADIATION_MOD.
!
	INTEGER ND,NC,NP,NT
	INTEGER NUM_BNDS,NION,DIAG_INDX
	INTEGER NDMAX,NPMAX
	INTEGER NCF_MAX,NLINE_MAX
	INTEGER NM,NM_KI,MAX_SIM,NLF
	INTEGER TX_OFFSET
!
	INTEGER NCF
	LOGICAL, PARAMETER :: IMPURITY_CODE=.FALSE.
!
	CHARACTER(LEN=12), PARAMETER :: PRODATE='18-Jun-2025'		!Must be changed after alterations
!
! 
!
	REAL(KIND=LDP) SOL(NT,ND)		!Temp. stor. area for ST. EQ.
	INTEGER DST,DEND
!
! Constants for opacity etc. These are set in CMFGEN.
!
	COMMON/CONSTANTS/ CHIBF,CHIFF,HDKT,TWOHCSQ
	COMMON/LINE/ OPLIN,EMLIN
	REAL(KIND=LDP) CHIBF,CHIFF,HDKT,TWOHCSQ
	REAL(KIND=LDP) OPLIN,EMLIN
!
! Internally used variables
!
	REAL(KIND=LDP) S1,REPA
	REAL(KIND=LDP) MAXCH,MAXCH_SUM
	REAL(KIND=LDP) T1,T2,T3,T4,SRAT
	REAL(KIND=LDP) FL,AMASS,FL_OLD
	REAL(KIND=LDP) FG_COUNT
	REAL(KIND=LDP) SCL_FAC
	REAL(KIND=LDP) SUM_BA
	REAL(KIND=LDP) RLUMST_BND
	REAL(KIND=LDP) LUM_FOR_TEFF
	REAL(KIND=LDP) LUM_SCL_FAC
!
	LOGICAL LST_DEPTH_ONLY
!
! REC_SIZE is the (maximum) record length in bytes.
! UNIT_SIZE is the number of bytes per unit that is used to specify
!                 the record length (thus RECL=REC_SIZ_LIM/UNIT_SIZE).
! WORD_SIZE is the number of bytes used to represent the number.
! N_PER_REC is the # of POPS numbers to be output per record.
!
 	INTEGER REC_SIZE
	INTEGER UNIT_SIZE
	INTEGER WORD_SIZE
	INTEGER N_PER_REC
!
! 
!
! Logical Unit assignments. Those indicated with a # after the are open in
!  large sections of the code. Other units generally used temprarily.
!
	INTEGER               LUER      	!Output/Error file.
	INTEGER               LUWARN	        !
	INTEGER, PARAMETER :: LUIN=7            !General input unit (closed after accesses).
	INTEGER, PARAMETER :: LUMOD=8           !Model Description file.
!
	INTEGER, PARAMETER :: LU_DC=9      	!Departure coefficient Output.
	INTEGER, PARAMETER :: LU_FLUX=10   	!Flux/Luminosity Data (OBSFLUX)
	INTEGER, PARAMETER :: LU_SE=16     	!Statistical equilibrium and Solution Arrays.
	INTEGER, PARAMETER :: LU_NET=17    	!# Line Netrate data.
	INTEGER, PARAMETER :: LU_OPAC=18   	!Rosseland mean opacity etc.
	INTEGER, PARAMETER :: LU_DR=19     	!# Downward rate (Nu. Z. A).
	INTEGER, PARAMETER :: LU_EW=20     	!# EW data.
	INTEGER, PARAMETER :: LU_REC_CHK=21	!# EW data.
	INTEGER LU_T_EHB
! For writing scratch file (SCRTEMP). Also used in reading in MODEL data.
!
	INTEGER, PARAMETER :: LUSCR=26
!
	INTEGER, PARAMETER :: LU_HT=27     !#LINEHEAT (i.e Line heating term in R.E. equation)
!
! Used for RVTJ file and POPCARB, POPNIT etc.
!
	INTEGER, PARAMETER :: LU_POP=30
!
	INTEGER, PARAMETER :: LU_IMP=34       !J and CHI for impurity calculation.
	INTEGER, PARAMETER :: LU_EDD=35       !Continuum Eddington factors.
	INTEGER, PARAMETER :: LU_JEW=36       !J for EW computation (JEW)
	INTEGER, PARAMETER :: LU_JCOMP=37     !J_COMP
	INTEGER, PARAMETER :: LU_ES=38        !ES_J_CONV
!
! Following is used output the BA matrix, and its associated
! pointer file.
!
	INTEGER, PARAMETER :: LU_BA=40
!
! For listing of transitions with TOTAL negative opacity values at some depths.
!
	INTEGER, PARAMETER :: LU_NEG=75
	INTEGER, PARAMETER :: LU_CXC=95      !Converged-exit class artifact.
!
! 
!
	INTEGER NNM				!Include cont. var in line var.
	INTEGER NL,NUP
	INTEGER MNL,MNUP
	INTEGER MNL_F,MNUP_F
        INTEGER SOB_L_SEQ,SOB_U_SEQ
	INTEGER PHOT_ID
	INTEGER DPTH_INDX
	INTEGER ROSS_PHOT_DPTH_INDX
	INTEGER VAR_INDX
	INTEGER I,J,K,L,ML,LS,LINE_INDX,NEXT_LOC
	INTEGER IREC,MATELIM
!
	CHARACTER*120 TMP_STRING
	CHARACTER*20 TMP_KEY
	REAL(KIND=LDP) SE_WIN_POP,SE_ACT_POP
	REAL(KIND=LDP) CX_MGN_ACT,CX_MGN_REL,CX_MGN_TRB
	CHARACTER*12 CX_CH_ACT,CX_CH_REL,CX_WHY_REL,CX_CLASS
	INTEGER ID,LOC_ID,ID_SAV,JJ
        INTEGER  L1,L2,U1,U2
	INTEGER IT,MNT,NIV
	INTEGER ISPEC
	INTEGER GAMMA_ADD_SLOWLY_COUNTER
!
! Main iteration loop variables.
!
	INTEGER MAIN_COUNTER,NITSF,NUM_ITS_RD,NUM_ITS_TO_DO
	LOGICAL LST_ITERATION
	LOGICAL SCRWF
	LOGICAL BA_TRACE_NEEDED,BA_TRACE_DONE,BA_DEM_EXIT_OK
	LOGICAL BA_TRACE_ACTIVE,BA_TRACE_OFF,BA_TRACE_RELEASE
	LOGICAL BA_STAGEB_ARM
	LOGICAL KN_LT_DONE
	CHARACTER(LEN=6) ARM_CAUSE
! edited 16-Oct-2026: CONV_EXIT_MET is the converged-exit
! condition evaluated before the LST_ITERATION split so the budgeted-
! final iteration gets a convergence test; CONV_EXIT_DONE makes the
! exit-reason report print once per run.
	LOGICAL CONV_EXIT_MET,CONV_EXIT_DONE
	CHARACTER*80 CONV_EXIT_WHY
!
! Wall-clock timer for the great-iteration loop. Each iteration's
! elapsed time is reported when the next iteration begins; the final
! iteration is reported just before the routine returns.
!
	REAL(KIND=LDP) T_GIT_START
	REAL(KIND=LDP) T_GIT_ELAP
	REAL(KIND=LDP) OMP_GET_WTIME
	REAL(KIND=LDP) TW
	LOGICAL GIT_CLK_SET
	EXTERNAL OMP_GET_WTIME
!
! Functions called
!
	INTEGER ICHRLEN,ERROR_LU,WARNING_LU
	REAL(KIND=LDP) DOP_PRO
	REAL(KIND=LDP) S15ADF
	REAL(KIND=LDP) LAMVACAIR
	REAL(KIND=LDP) ATOMIC_MASS_UNIT
	REAL(KIND=LDP) SPEED_OF_LIGHT
	REAL(KIND=LDP) GRAVITATIONAL_CONSTANT
	REAL(KIND=LDP) RAD_SUN
	REAL(KIND=LDP) TEFF_SUN
	REAL(KIND=LDP) MASS_SUN
	LOGICAL EQUAL
	EXTERNAL ICHRLEN,ERROR_LU,WARNING_LU,SPEED_OF_LIGHT,GRAVITATIONAL_CONSTANT
	EXTERNAL MASS_SUN,RAD_SUN,TEFF_SUN
	EXTERNAL SET_FG_GS_TAG,SET_MOM_GS_TAG,GET_FG_NOSLOT
	INTEGER*8 KN_NOSLOT_CNT
!
	INTEGER GET_DIAG
	INTEGER BNDST
	INTEGER BNDEND
	INTEGER BND_TO_FULL
!
! edited 04-Dec-2026: census for CHECK_LINE_OPAC opacity resets.
! A depth flagged NEG_OPACITY has its line opacity replaced by a
! manufactured CHIL (1.0, or 1e-4*ESEC/PROF on the non-SOB
! branch), which flips inverted populations to weak absorbers;
! upstream-sanctioned policy, but the incidence must reach OUTGEN
! rather than live only in the LST_ITERATION LU_NEG detail.
!
	INTEGER, SAVE :: NFX_NEGOP=0,NFX_NEGOP_REP=0
	INTEGER NFX_NEGOP_CALL
!
! Photoionization cross-section routines.
!
! Collisional routines.
!
	EXTERNAL OMEGA_GEN_V3
!
! Wind variablity arrays.
!
	REAL(KIND=LDP) POPS(NT,ND)		!Population for all species.
	REAL(KIND=LDP) MEAN_ATOMIC_WEIGHT	!Mean atomic weight of atoms (neutrals
!                          		! and ions) in atomic mass units.
	REAL(KIND=LDP) ABUND_SUM
!
!
! Arrays for improving on the initial T structure --- partition functions.
! Need one for each atomic species.
!
	REAL(KIND=LDP), ALLOCATABLE :: U_PAR_FN(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: PHI_PAR_FN(:,:)
	REAL(KIND=LDP), ALLOCATABLE :: Z_PAR_FN(:)
!
	REAL(KIND=LDP) TGREY(ND)
	REAL(KIND=LDP) T_SAVE(ND)
!
! Variables for scaling the line cooling rates in oder that the radiative
! equilibrium equation is more consistent with the electron heating/cooling
! equation. The scaling is done when the line frequency is with a fraction
! of SCL_LINE_HT_FAC of the tmean frequency for the super-level under
! consideration. 0.5 is presently the prefered value.
!
!	REAL(KIND=LDP) AVE_ENERGY(NT)		!Average energy of each super level
	REAL(KIND=LDP) STEQ_T_SCL(ND)
	REAL(KIND=LDP) STEQ_T_NO_SCL(ND)
! 
!
! Dielectronic recombination variables and arrays.
!
	INTEGER NMAXDIE
	PARAMETER (NMAXDIE=500)
!
	REAL(KIND=LDP) EDGEDIE(NMAXDIE)		!Ionization frequency (negative)
	REAL(KIND=LDP) EINADIE(NMAXDIE)		!Einstein A coefficient
	REAL(KIND=LDP) GUPDIE(NMAXDIE)		!Stat. weight of autoionizing level.
!
	INTEGER LEVDIE(NMAXDIE)  	!Indicates MNL of low state
	INTEGER INDXDIE(NMAXDIE)
!
! Used for species identification as INDXDIE is not unique (specied not
! present can have same index as a species thats present.)
!
	CHARACTER*10 SPECDIE(NMAXDIE)
	CHARACTER*35 DIENAME(NMAXDIE)
!
	INTEGER NDIETOT
!
! Arrays and variables used for both Dielectronic recombination, and
! the implicit recombination.
!
	INTEGER EQION,EQSPEC
	REAL(KIND=LDP) GLOW,GION
	REAL(KIND=LDP) NUST(ND)			!LTE autoionizing population.
	REAL(KIND=LDP) DION(ND)			!Ion population
	REAL(KIND=LDP), ALLOCATABLE :: DIERECOM(:,:)   !Chk for all species.
	REAL(KIND=LDP), ALLOCATABLE :: DIECOOL(:,:)    !Dielec. cooling check for all spec.
	REAL(KIND=LDP), ALLOCATABLE :: ADDRECOM(:,:)
! 
!
! Opacity/emissivity
!
	REAL(KIND=LDP) CHIL(ND)                 !Line opacity (without prof.)
	REAL(KIND=LDP) ETAL(ND)                 !Line emissivity (without prof.)
!
! Quadrature weights.
!
	REAL(KIND=LDP) FQW(NCF_MAX)		!Frequency weights
!
! Transfer equation vectors
	REAL(KIND=LDP) R_OLD(NDMAX)		!Used to store previous R grid in SN models.
!
! Line vectors
	REAL(KIND=LDP) AV(ND)
	REAL(KIND=LDP) VB(NDMAX)		!Used for error calculations
	REAL(KIND=LDP) VC(NDMAX)		!Used for error calculations
	REAL(KIND=LDP) H(ND)
	REAL(KIND=LDP) Q(ND)			!FREQ DEPENDENT.
	REAL(KIND=LDP) QH(ND)			!  " "
	REAL(KIND=LDP) GAM(ND)			!FREQ INDEPENDENT
	REAL(KIND=LDP) GAMH(ND)			!  " "
! 
!
! Arrays and variables for computation of the continuum intensity
! using Eddington factors. This is separate to the "inclusion of
! additional points".
!
	LOGICAL EDDINGTON
!
! Variables for EW's and LINE blanketing.
!
	REAL(KIND=LDP) CONT_INT,EW
	INTEGER ACCESS_JEW
	LOGICAL COMPUTE_EW,COMPUTE_JEW,COMPUTE_LAM,MID,FULL_ES
!
! ACESS_F is the current record we are writing in EDDFACTOR.
!
	INTEGER ACCESS_F
	INTEGER NDEXT,NCEXT,NPEXT
!
	REAL(KIND=LDP) CNM(NDMAX,NDMAX)		!For collisions cross-section in
	REAL(KIND=LDP) DCNM(NDMAX,NDMAX)	!STEQGEN
!
	INTEGER, PARAMETER :: N_FLUX_MEAN_BANDS=12
	REAL(KIND=LDP)     LAM_FLUX_MEAN_BAND_END(N_FLUX_MEAN_BANDS)
	REAL(KIND=LDP)     BAND_FLUX_MEAN(ND,N_FLUX_MEAN_BANDS)
	REAL(KIND=LDP)     BAND_FLUX(ND,N_FLUX_MEAN_BANDS)
	DATA LAM_FLUX_MEAN_BAND_END/100.0_LDP,150.0_LDP,200.0_LDP,227.83_LDP,258.90_LDP,300.0_LDP,504.25_LDP,911.75_LDP,
	1                         1200.0_LDP,1500.0_LDP,2000.0_LDP,1.0E+08_LDP/
!
! Continuum frequency variables and arrays.
!
	REAL(KIND=LDP) NU(NCF_MAX)		!Continuum and line frequencies
	REAL(KIND=LDP) NU_EVAL_CONT(NCF_MAX)	!Frequencies to evaluate continuum
	REAL(KIND=LDP) OBS(NCF_MAX)		!Observers spectrum
!
! Vectors and arrays used for the observed flux.
!
	INTEGER N_OBS
	REAL(KIND=LDP) OBS_FREQ(NCF_MAX)		!Since N_OBS < NCF =< NCF_MAX
	REAL(KIND=LDP) OBS_FLUX(NCF_MAX)
	LOGICAL FIRST_OBS_COMP
!
	CHARACTER TIME*20
	CHARACTER FMT*120
	CHARACTER*20 SECTION,FORMAT_DATE*20
	CHARACTER STRING*132
	CHARACTER EW_STRING*132
	CHARACTER TEMP_CHAR*132
	CHARACTER*2 FORMFEED
!
! Global vectors:
!
	REAL(KIND=LDP) AMASS_ALL(NT)
	INTEGER N_LINE_FREQ
!
	INTEGER LINES_THIS_FREQ(NCF_MAX)
!
	REAL(KIND=LDP) NU_DOP
	REAL(KIND=LDP) NU_MAX_OBS
	REAL(KIND=LDP) NU_MIN_OBS
!
	INTEGER FREQ_INDX
	INTEGER X_INDX
	INTEGER FIRST_LINE
	INTEGER LAST_LINE
	INTEGER, SAVE :: RLUMST_NAN_CNT=0
!
! Variables to limit the computation of the continuum opacities and
! emissivities.
!
	REAL(KIND=LDP) JREC(ND)
	REAL(KIND=LDP) dJRECdT(ND)
	REAL(KIND=LDP) JPHOT(ND)
	REAL(KIND=LDP) JREC_CR(ND)
	REAL(KIND=LDP) dJREC_CRdT(ND)
	REAL(KIND=LDP) JPHOT_CR(ND)
	REAL(KIND=LDP) BPHOT_CR(ND)
!
	REAL(KIND=LDP) CONT_FREQ
	LOGICAL FINAL_CONSTANT_CROSS
!
! Indicates whether APRXzV, FFXzZ etc should be zeroed.
!
	LOGICAL ZERO_REC_COOL_ARRAYS
!
! 
!
	REAL(KIND=LDP) Z_POP(NT)		!Ionic charge for each species
!
! Variables etc for computation of continuum in comoving frame.
!
	LOGICAL FIRST_FREQ
	LOGICAL RAT_TOO_BIG
	LOGICAL NEW_FREQ
!
! 
!
! X-ray variables.
! We dimension from 0 so that we can access a Null vector for the 1st included
! ioinization stage of each species.
!
	REAL(KIND=LDP) X_RECOM(ND,0:NION)			!Next X-ray recombination rate
	REAL(KIND=LDP) X_COOL(ND,0:NION)			!Next X-ray cooling
	REAL(KIND=LDP) XRAY_HEATING(ND)
!
	REAL(KIND=LDP) OBS_XRAY_LUM_0P1
	REAL(KIND=LDP) OBS_XRAY_LUM_1KEV
	REAL(KIND=LDP) GFF,XCROSS_V2
	EXTERNAL GFF,XCROSS_V2
!
	REAL(KIND=LDP) SPEC_DEN(ND,NUM_SPECIES)		!Used by ELEC_PREP
	REAL(KIND=LDP) AT_NO_VEC(ND,NUM_SPECIES)
!
	REAL(KIND=LDP) AD_COOL_V(ND)
	REAL(KIND=LDP) AD_COOL_DT(ND)
	REAL(KIND=LDP) ARTIFICIAL_HEAT_TERM(ND)
	REAL(KIND=LDP) dE_RAD_DECAY(ND)
	REAL(KIND=LDP) RAD_DECAY_LUM(ND)
	REAL(KIND=LDP) dE_WORK(ND)
	REAL(KIND=LDP) dE_SHOCK_POWER(ND)
	REAL(KIND=LDP) SHOCK_POWER_LUM(ND)
!
	LOGICAL FIRST
	LOGICAL CHK,SUCCESS
	LOGICAL BCD_OK
	CHARACTER(LEN=200) BCD_DIR,BCD_F1,BCD_F2
        LOGICAL VAR_SOB_JC
	LOGICAL NEG_OPACITY(ND),FIRST_NEG
	LOGICAL AT_LEAST_ONE_NEG_OPAC
	LOGICAL FILE_OPEN
	LOGICAL VERBOSE
	LOGICAL F_TO_S_RD_ERROR
	LOGICAL TMP_LOGICAL
!
! Inidicates approximate frequencies for which TAU at outer boundary is written
! to OUTGEN on the last iteration.
!
! They are the He2 ege, NIII/CIII egde, HeI, HI, HI(N=2).
!
	INTEGER, PARAMETER :: N_TAU_EDGE=5
	REAL(KIND=LDP) TAU_EDGE(N_TAU_EDGE)
	DATA TAU_EDGE/13.16_LDP,11.60_LDP,5.95_LDP,3.29_LDP,0.83_LDP/
!
!***********************************************************************
!
!*******************FUNCTION DEFINITIONS********************************
!
! This function takes a band-index and converts it the equivalent index
! in the full matrix. L=BND_TO_FULL(J,K) is equivalent to the statements:
!     IF(NUM_BNDS .EQ. ND)THEN L=J ELSE L=K+J-DIAG_INDX END IF
! The second indice is the equation depth.
!
	BND_TO_FULL(J,K)=(NUM_BNDS/ND)*(DIAG_INDX-K)+K+J-DIAG_INDX
!
! This function computes the index L on BA(,?,K) corresponding
! to the local depth variable (i.e that at K). It is equivalent
! to IF (NUM_BNDS .EQ. ND)THEN L=K ELSE L=DIAG END IF
!
	GET_DIAG(K)=(NUM_BNDS/ND)*(K-DIAG_INDX)+DIAG_INDX
!
! These two functions compute the start and end indices when updating
! VJ. eg. we do not wish to update VJ(1) if we are using the banded
! matrix since this refers to a variable beyond the outer atmosphere.
!
	BNDST(K)=MAX( (NUM_BNDS/ND)*(K-DIAG_INDX)+1+DIAG_INDX-K, 1 )
	BNDEND(K)=MIN( (NUM_BNDS/ND)*(K-DIAG_INDX)+ND+DIAG_INDX-K,
	1                 NUM_BNDS )
! 
!
!****************************************************************************
!
! Initialization section
!
	LUER=ERROR_LU()
	LUWARN=WARNING_LU()
	COMPUTE_LAM=.FALSE.
	COMPUTE_EW=.TRUE.
	FULL_ES=.TRUE.
	SN_MODEL=.FALSE.
	VINF=0.0_LDP				!Will be reset later
        TREAT_NON_THERMAL_ELECTRONS=.FALSE.
	INCL_RADIOACTIVE_DECAY=.FALSE.
	INC_SHOCK_POWER = .FALSE.
	ZERO_REC_COOL_ARRAYS=.TRUE.
	GAMMA_ADD_SLOWLY_COUNTER=-1
	I=12
	FORMFEED=' '//CHAR(I)
	CNT_FIX_BA=0
	MAXCH_SUM=0.0_LDP
	LST_ITERATION=.FALSE.
	CONV_EXIT_DONE=.FALSE.
	KN_LT_DONE=.FALSE.
	dE_RAD_DECAY=0.0_LDP 			!For non-SN models.
	dE_SHOCK_POWER= 0.0_LDP
	LUM_SCL_FAC=4.1274E-12_LDP              !(4*PI)**2*Dex(+20)/L(sun)
!
	DPTH_INDX=3
	DPTH_INDX=MIN(DPTH_INDX,ND)		!Thus no problem if 84 > ND
	VAR_INDX=366
	VAR_INDX=MIN(VAR_INDX,NT)
	CALL GET_VERBOSE_INFO(VERBOSE)
!
! When TRUE, FIXED_T indicated that T is to be heled fixed (at least at some
! depths) in the linearization. This variable is set automatically by the
! code depending on the magnitude of the corrections.
!
	FIXED_T=.FALSE.
!
! Set NDIETOT to zero in case no dielectronic lines are include in
! the dielectronic section.
!
	NDIETOT=0
!
! Set so that it is defined for the TEST whether to do an accurate flux
! calculation.
!
	MAXCH=100._LDP
!
! A value of 1000 is used to indicate that the last change was greater them
! VAL_DO_NG, or a NEW_MODEL.
!
! A value of 2000 indicates a continuing model. In this case LAST_NG
! take precedence. NB: NEXT_NG is reset to 1000 for a new model in the
! new model section.
!
	NEXT_NG=2000			!Initial value Indicate model just bega
!
	CALL DIR_ACC_PARS(REC_SIZE,UNIT_SIZE,WORD_SIZE,N_PER_REC)
!
! 
!
	CALL GEN_ASCI_OPEN(LU_SE,'STEQ_VALS','UNKNOWN','APPEND',' ',IZERO,IOS)
!
! Open a scratch file to record model parameters. This file will eventually
! be renamed MODEL.
!
	CALL GEN_ASCI_OPEN(LUSCR,'MODEL_SCR','UNKNOWN',' ',' ',IZERO,IOS)
	IF(IOS .NE. 0)THEN
	  WRITE(LUER,*)'Error opening MODEL_SCR in CMFGEN, IOS=',IOS
	  STOP
	END IF
	CALL SET_LINE_BUFFERING(LUSCR)
	WRITE(LUSCR,'()')
!
! Read in parameters which can change during a single model run. These
! parameters contol the number of iterations, and whether we wish to perform
! a LAMBDA iteration.
!
	  CALL GEN_ASCI_OPEN(LUIN,'IN_ITS','OLD',' ','READ',IZERO,IOS)
	  IF(IOS .NE. 0)THEN
	     WRITE(LUER,*)'Error opening IN_ITS in CMFGEN, IOS=',IOS
	     STOP
	  END IF
	  CALL RD_OPTIONS_INTO_STORE(LUIN,LUSCR)
	  CALL RD_STORE_INT(NUM_ITS_TO_DO,'NUM_ITS',L_TRUE,'Number of iterations to perform')
	  CALL RD_STORE_LOG(RD_LAMBDA,'DO_LAM_IT',L_TRUE,'Do LAMBDA iterations ?')
	  DO_LAMBDA_AUTO=.TRUE.
	  CALL RD_STORE_LOG(DO_LAMBDA_AUTO,'DO_LAM_AUTO',L_FALSE,
	1                      'Start non-lambda iterations automatically?')
	  DO_GREY_T_AUTO=.TRUE.
	  CALL RD_STORE_LOG(DO_GREY_T_AUTO,'DO_GT_AUTO',L_FALSE,
	1                      'Do a grey temperature iteration after revising USE_FIXED_J?')
	  DO_T_AUTO=.FALSE.
	  CALL RD_STORE_LOG(DO_T_AUTO,'DO_T_AUTO',L_FALSE,
	1                      'Allow temperature to vary when sufficent convergence has been obtained?')
	  SET_POPS_D2_EQ_D1=.FALSE.
	  CALL RD_STORE_LOG(SET_POPS_D2_EQ_D1,'D2_EQ_D1',L_FALSE,
	1                      'Replace pops at depth 2 with those at depth 1 for non-LAMBDA it?')
	  CALL CLEAN_RD_STORE()
	  CLOSE(UNIT=LUIN)
	NUM_ITS_RD=NUM_ITS_TO_DO
!
! These two parameters were originally read in from IN_ITS, however they
! are no longer required by program when using the BAND solution. They
! are still passed, however, to SOLVEBA.
!
	REPA=1.2_LDP
	MATELIM=1

!
! This section does the following :-
!	1) If new model read/determine the new radius scale and
! populations.
!	2) If old model, populations are read in from scratch file
! previous radius scale etc are used. Ponit1 and point2
! point to the input data record (Note : Single Record)
!
	CALL RD_CONTROL_VARIABLES(LUIN,LUSCR,LUER,NUM_BNDS)
!
! Get the Solar abundance scale that will be used when MOD_SUM is
! created.
!
	CALL RD_SOL_ABUND_SCAL(SOL_MASS_FRAC,SOL_ABUND_HSCL,AT_MASS,AT_NO,
	1            SOL_ABUND_REF_SET,L_FALSE,NUM_SPECIES)
!
! RMDOT is the density at R=10dex10 cm and V=1km/s (atomic mass units)
!
	RMDOT=RMDOT*3.02286E+23_LDP
!
! LAMBDA_ITERATION controls whether a LAMBDA iteration is performed.
! A Lambda iteration is forced if RD_LAMDA is true. FIXED_T is set true
! as the Radiative equilibrium equation is not linearized if we are
! performing a LAMBDA iteration (could be changed with effort).
! The FIX_IMPURITY option is only used in non-LAMBDA mode.
!
	LAMBDA_ITERATION=RD_LAMBDA
	IF(LAMBDA_ITERATION)THEN
	  FIX_IMPURITY=.FALSE.
          FIXED_T=.TRUE.
	ELSE
	  FIX_IMPURITY=RD_FIX_IMP
	END IF
!
! This ensures that the ITS_DONE keyword is in HYDRO_DEFAULTS.
!
	IF(DO_HYDRO .AND. .NOT. SN_MODEL)THEN
	  CALL CHECK_HYDRO_DEF(STRING,LUIN,LUER)
	END IF
!
! 
!
	IF(ACCURATE)THEN
!
! We first verify that the interpolation range is valid.
!
	  IF(END_INTERP_INDX .GT. ND)END_INTERP_INDX=ND
	  IF(DEEP .GT. ND)DEEP=MIN(5,ND)
	  NDEXT=(END_INTERP_INDX-ST_INTERP_INDX)*NPINS+ND
	  IF(NDEXT .GT. NDMAX)THEN
	    WRITE(LUER,*)' Error - NDEXT larger than NDMAX in CMFGEN'
	    WRITE(LUER,*)' Need to increase NDMAX in CMFGEN'
	    STOP
	  END IF
	  NCEXT=NC
!
! NB: The following expression guarentees that NPEXT has the same relationship
! to NDEXT and NCEXT as does NP to ND and NC.
!
	  NPEXT=NDEXT+NCEXT+(NP-ND-NC)
	  IF(NPEXT .GT. NPMAX)THEN
	    WRITE(LUER,*)' Error - NPEXT larger than NPMAX in CMFGEN'
	    WRITE(LUER,*)' Need to increase NPMAX in CMFGEN'
	    STOP
	  END IF
	ELSE
	  NDEXT=ND; NCEXT=NC; NPEXT=NP
	END IF
!
	CALL SET_RADIATION_MOD(ND,NDMAX,NPMAX)
	CALL SET_LINE_MOD(ND,NT,MAX_SIM,NM)
        CALL SET_VAR_RAD_MOD_V2(ND,NDEXT,
	1        NT,NUM_BNDS,NM,MAX_SIM,NM_KI,ACCURATE,L_TRUE)
	CALL SET_CMF_SOB_MOD(ND,NUM_BNDS,NT,NM_KI,NLF,LUER)
!
	T1=10.0_LDP/(NLF-1)
	DO ML=1,NLF
	  PF(ML)=5.0_LDP-T1*(ML-1)
	END DO
! 
!
! Read in bound-free gaunt factors for individual n states of hydrogen,
! and hydrogenic cross-sections for individual l states (n =0 to 30,
! l=0 to n-1)
!
	CALL RD_HYD_BF_DATA(LUIN,LUSCR,LUER)
!
! Read in atomic data for 2-photon transitions.
!
	CALL RD_TWO_PHOT(LUIN,INCL_TWO_PHOT)
!
! Read in data for charge exchange reactions.
!
	CALL RD_CHG_EXCH_V3(LUIN,INCL_CHG_EXCH)
!
! Read in X-ray photoionization cross-sections.
!
	CALL RD_XRAY_FITS(LUIN)
!
	IF(XRAYS .AND. .NOT. FF_XRAYS)THEN
	  CALL RD_XRAY_SPEC(T_SHOCK_1,T_SHOCK_2,LUIN)
	END IF
!
	IF(XRAYS .AND. ADD_XRAYS_SLOWLY .AND. RD_LAMBDA)THEN
	   FILL_X1_SAV=FILL_FAC_XRAYS_1
	   FILL_X2_SAV=FILL_FAC_XRAYS_2
	   FILL_FAC_XRAYS_1=FILL_FAC_X1_BEG
	   FILL_FAC_XRAYS_2=FILL_FAC_X2_BEG
	END IF
!
	IF(TREAT_NON_THERMAL_ELECTRONS .AND. (SCL_NT_CROSEC .OR. SCL_NT_ION_CROSEC))THEN
	  CALL RD_NT_CROSEC_SCLFAC_V2(LUIN,LUER)
	END IF
!
	IF(TREAT_NON_THERMAL_ELECTRONS .AND. ADD_DEC_NRG_SLOWLY .AND. RD_LAMBDA)THEN
	  DEC_NRG_SCL_FAC=DEC_NRG_SCL_FAC_BEG
	ELSE
	  DEC_NRG_SCL_FAC=1.0_LDP
	END IF
!
	CALL RD_NUC_DECAY_DATA_V2(INCL_RADIOACTIVE_DECAY,GAMRAY_TRANS,ND,LUIN)
!
	IF (INC_SHOCK_POWER .AND. ADD_SHOCK_POWER_SLOWLY .AND.  RD_LAMBDA) THEN
	  SHOCK_POWER_FAC = SHOCK_POWER_FAC_BEG
	ELSE
	  SHOCK_POWER_FAC = 1.0_LDP
	ENDIF
!
! 
!
! Read in oscillator strengths, the photoionization cross section data,
! dielectronic data, and implicit recombination data for carbon.
! Individual species are grouped together (rather than grouping all the
! oscillator reads) so that the headers of the INPUT files are grouped
! in the MODEL output file.
!
! We do this in reverse order so that GIONXzV can be correctly set.
!
! Note Well - in GENOSICL - T1 is returned with the ionization energy.
!                            T2 is returned with screened nuclear charge.
!                             I is returned with the number of transitions.
!
! RDGENDIE returns the dielectronic transitions as a line list. These lines
! are treated as individual lines.
!
! RD_XzV_PHOT_DIE associates the dielectronic transitions with the
! photoionization cross-sections. They are then handeled as part of
! the continuum cross-sections.
!
! NB: The passed GF_CUT is set to zero if the Atomic NO. of the species
!      under consideration is less than AT_NO_GF_CUT.
!
	F_TO_S_RD_ERROR=.FALSE.
	WRITE(LUWARN,'(/,A,/)')' Reading in atomic data'
	DO ISPEC=1,NUM_SPECIES
	  DO ID=SPECIES_END_ID(ISPEC),SPECIES_BEG_ID(ISPEC),-1
	    IF( ATM(ID)%XzV_PRES)THEN
	      IF( NINT(AT_NO(SPECIES_LNK(ID))) .LT. NINT(AT_NO_GF_CUT) )THEN
	        T2=0.0_LDP
	      ELSE
	        T2=GF_CUT
	      END IF
	      TMP_STRING=TRIM(ION_ID(ID))//'_F_OSCDAT'
	      CALL GENOSC_V9( ATM(ID)%AXzV_F, ATM(ID)%EDGEXzV_F, ATM(ID)%GXzV_F,ATM(ID)%XzVLEVNAME_F,
	1                 ATM(ID)%ARAD,ATM(ID)%GAM2,ATM(ID)%GAM4,ATM(ID)%OBSERVED_LEVEL,
	1                 T1, ATM(ID)%ZXzV,
	1                 ATM(ID)%XzV_OSCDATE, ATM(ID)%NXzV_F,I,
	1                 'SET_ZERO',T2,GF_LEV_CUT,MIN_NUM_TRANS,L_FALSE,L_FALSE,
	1                 LUIN,LUSCR,TMP_STRING)
	      TMP_STRING=TRIM(ION_ID(ID))//'_F_TO_S'
	      CALL RD_F_TO_S_IDS_V4( ATM(ID)%F_TO_S_XzV, ATM(ID)%INT_SEQ_XzV,
	1           ATM(ID)%XzVLEVNAME_F, ATM(ID)%NXzV_F, ATM(ID)%NXzV,
	1           LUIN,TMP_STRING,SL_OPTION,dE_OPTION,F_TO_S_RD_ERROR)
	      CALL RDPHOT_GEN_V2( ATM(ID)%EDGEXzV_F, ATM(ID)%XzVLEVNAME_F,
	1           ATM(ID)%GIONXzV_F,AT_NO(SPECIES_LNK(ID)),
	1           ATM(ID)%ZXzV, ATM(ID)%NXzV_F,
	1           ATM(ID)%XzV_ION_LEV_ID, ATM(ID)%N_XzV_PHOT,  NPHOT_MAX,
	1           ATM(ID+1)%XzV_PRES,     ATM(ID+1)%EDGEXzV_F, ATM(ID+1)%GXzV_F,
	1           ATM(ID+1)%F_TO_S_XzV,   ATM(ID+1)%XzVLEVNAME_F, ATM(ID+1)%NXzV_F,
	1           SIG_GAU_KMS,FRAC_SIG_GAU,CUT_ACCURACY,ABOVE_EDGE,
	1           XRAYS,ID,ION_ID(ID),LUIN,LUSCR)
              IF(ATM(ID+1)%XzV_PRES) ATM(ID)%GIONXzV_F= ATM(ID+1)%GXzV_F(1)
 	      IF(DIE_AS_LINE .AND. (ATM(ID)%DIE_AUTO_XzV .OR.  ATM(ID)%DIE_WI_XzV) )THEN
	        TMP_STRING='DIE'//TRIM(ION_ID(ID))
	        CALL RDGENDIE_V4( ATM(ID)%XzVLEVNAME_F, ATM(ID)%INDX_XzV,
	1             ATM(ID)%NXzV_F,
	1             EDGEDIE,EINADIE,GUPDIE,
	1             LEVDIE,INDXDIE,SPECDIE,DIENAME, ATM(ID)%GIONXzV_F,
	1             ATM(ID)%DIE_AUTO_XzV, ATM(ID)%DIE_WI_XzV,
	1             ION_ID(ID),LUIN,LUSCR,L_TRUE,TMP_STRING,NMAXDIE,NDIETOT)
	      ELSE IF( ATM(ID)%DIE_AUTO_XzV .OR.  ATM(ID)%DIE_WI_XzV)THEN
	        TMP_STRING='DIE'//TRIM(ION_ID(ID))
	        CALL RD_PHOT_DIE_V1(ID,
	1             ATM(ID)%EDGEXzV_F, ATM(ID)%XzVLEVNAME_F,
	1             ATM(ID)%NXzV_F,    ATM(ID)%GIONXzV_F,
	1             VSM_DIE_KMS, ATM(ID)%DIE_AUTO_XzV, ATM(ID)%DIE_WI_XzV,
	1             ION_ID(ID),LUIN,LUSCR,TMP_STRING)
	      END IF
!
! This is simply to get any data references that are in the collisional data file.
!
	      TMP_STRING=TRIM(ION_ID(ID))//'_COL_DATA'
	      CALL GET_COL_REF(TMP_STRING,LUIN,LUSCR)
	   END IF
	  END DO
	END DO
	IF(F_TO_S_RD_ERROR)THEN
	  WRITE(6,*)' '
	  WRITE(6,*)'There are errors reading in the super level links.'
	  WRITE(6,*)'These need to be fixed before the code can run.'
	  WRITE(6,*)'See F_TO_S_RD_ERRORS for details.'
	  WRITE(6,*)' '
	  STOP
	END IF
!
	CALL ALLOCATE_WSE_ARRAYS(ND)
!
! 
!
! We open a new MODEL file so that the information is at the head of the
! file.
!
	CALL GEN_ASCI_OPEN(LUMOD,'MODEL','UNKNOWN',' ',' ',IZERO,IOS)
	IF(IOS .NE. 0)THEN
	  WRITE(LUER,*)'Error opening MODEL in CMFGEN, IOS=',IOS
	  STOP
	END IF
	WRITE(6,'(/,A)')' Successfully opened file MODEL'
!
! Output description of model. This is done after the reading of most data
! since some of the model information is read in.
!
	  CALL DATE_TIME(TIME)
	  WRITE(LUMOD,'(//,'' Model Started on:'',15X,(A))')TIME
	  WRITE(LUMOD,
	1       '('' Main program last changed on:'',3X,(A))')PRODATE
	  WRITE(LUMOD,'()')
	  FMT='(5X,I8,5X,''!Number of depth points'')'
	  WRITE(LUMOD,FMT)ND
	  FMT='(5X,I8,5X,''!Number of core rays'')'
	  WRITE(LUMOD,FMT)NC
	  FMT='(5X,I8,5X,''!Total number of rays'')'
	  WRITE(LUMOD,FMT)NP
	  FMT='(5X,I8,5X,''!Total number of variables'')'
	  WRITE(LUMOD,FMT)NT
	  FMT='(5X,I8,5X,''!Maximum number of frequencies'')'
	  WRITE(LUMOD,FMT)NCF_MAX
	  FMT='(5X,I8,5X,''!Number of bands'')'
	  WRITE(LUMOD,FMT)NUM_BNDS
!	
	  WRITE(LUMOD,'()')
	  CALL RITE_ATMHD_V4(LUMOD)
!
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES)THEN
	      ISPEC=SPECIES_LNK(ID)
	      CALL RITE_ATMDES_V4( ATM(ID)%XzV_PRES, ATM(ID)%NXzV,
	1          ATM(ID)%ZXzV, ATM(ID)%EQXzV, ATM(ID)%XzVLEVNAME_F,
	1          ATM(ID)%NXzV_F, ATM(ID)%GIONXzV_F, ATM(ID)%N_XzV_PHOT,
	1          AT_NO(ISPEC),AT_MASS(ISPEC),ID,ISPEC,LUMOD,ION_ID(ID))
	    END IF
	  END DO
!
! Append VADAT information and atomic data headers to model file.
! Thus only have 1 model file output.
!
	  REWIND(LUSCR)
	  IOS=0
	  TEMP_CHAR=FORMFEED
	  DO WHILE(IOS .EQ. 0)
	    I=ICHRLEN(TEMP_CHAR)
	    IF(I .GT. 0)THEN
	      WRITE(LUMOD,'(A)')TEMP_CHAR(1:I)
	    ELSE
	      WRITE(LUMOD,'()')
	    END IF
	    READ(LUSCR,'(A)',IOSTAT=IOS)TEMP_CHAR
	 END DO
!
! Finished all data read, so can close LUMOD (output descriptor).
!
	CLOSE(UNIT=LUSCR,STATUS='DELETE')
	CLOSE(UNIT=LUMOD)
! 
!
! Set the vector Z_POP to contain the ionic charge for each species.
!
	DO I=1,NT
	  Z_POP(I)=0.0_LDP
	END DO
!
	DO ID=1,NUM_IONS-1
	  CALL SET_Z_POP(Z_POP, ATM(ID)%ZXzV, ATM(ID)%EQXzV,
	1              ATM(ID)%NXzV, NT, ATM(ID)%XzV_PRES)
	END DO
!
! Store atomic masses in vector of LENGTH NT for later use by line
! calculations. G_ALL and LEVEL_ID are no longer used due to the use
! of super levels.
!
	AMASS_ALL(1:NT)=0.0_LDP
	DO ID=1,NUM_IONS-1
	  IF(ATM(ID)%XzV_PRES)AMASS_ALL( ATM(ID)%EQXzV: ATM(ID)%EQXzV+ATM(ID)%NXzV-1)=
	1         AT_MASS(SPECIES_LNK(ID))
	END DO
!
! 
!
! Define the average energy of each super level. At present this is
! depth independent, which should be adequate for most models.
! This average energy is used to scale the line cooling rates in
! the radiative equilibrium equation so that is more consistent
! with the electron cooling rate. The need for this scaling
! arises when levels within a super level have a 'relatively large'
! energy separation, and the dominat rates are scattering.
!
	AVE_ENERGY(:)=0.0_LDP
	DO ID=1,NUM_IONS-1
	   CALL AVE_LEVEL_ENERGY(AVE_ENERGY, ATM(ID)%EDGEXzV_F,
	1         ATM(ID)%GXzV_F, ATM(ID)%F_TO_S_XzV, ATM(ID)%EQXzV,
	1         ATM(ID)%NXzV,   ATM(ID)%NXzV_F, NT, ATM(ID)%XzV_PRES)
	END DO
!
! 
!
! Check to see if old model. If so, read in R,V, SIGMA and POPS arrays.
! If not, set NEWMOD to .TRUE. We also check the format of the file,
! in case we are revising the R grid.
!
	NLBEGIN=0		! Initialize for lines.
	IREC=0                  ! Get last iteration
	CALL SCR_READ_V2(R,V,SIGMA,POPS,IREC,NITSF,RITE_N_TIMES,LAST_NG,
	1                 WRITE_RVSIG,NT,ND,LUSCR,NEWMOD)
!
! Seed the Gauss-Seidel I_NEXT checkpoint tag in FG_J_CMF_NONMONO_V1
! with the iteration counter restored by SCR_READ_V2. A stored dump
! is accepted only when the file tag equals this NITSF, tying the GS
! radiation state to the same checkpoint as SCRTEMP. For a new model
! NITSF=0, which no written tag can equal -> cold start.
!
! 30-Oct-2026 audit fix: the FG nonmono solver (and its FGINEXT_GS
! checkpoint) also runs under DO_SOB_FG_KNOP (comp_j_blank.f), so
! the tag must be seeded there too -- otherwise every requeue on
! that path failed the tag test and cold-started I_NEXT.
!
	IF(DO_NONMONO_KNOP .OR. DO_SOB_FG_KNOP)THEN
	  CALL SET_FG_GS_TAG(NITSF)
	END IF
!
! The MOM_J_CMF_NONMONO_V1 lagged-field checkpoint exists only on
! DO_NONMONO_SOB + USE_LAM_ES=F (25-Nov-2026: gate narrowed to
! match -- under KNOP and SOB+LAM_ES=T the MOM solver never runs,
! so seeding the tag armed a restore path with no file behind it).
! Without the tag every requeue falls back to a cold LAMBDA rebuild
! and re-pays the whole lagged-field convergence transient (SOB
! warm probe, 13-Oct-2026).
!
	IF(DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES)THEN
	  CALL SET_MOM_GS_TAG(NITSF)
	END IF
!
        IF( (REVISE_R_GRID .OR. DO_HYDRO) .AND. NEWMOD)THEN
	  WRITE_RVSIG=.TRUE.
	ELSE IF(NEWMOD)THEN
	  WRITE_RVSIG=.FALSE.
	ELSE IF(REVISE_R_GRID .OR. DO_HYDRO)THEN
	   IF(.NOT. WRITE_RVSIG)THEN
	     WRITE(LUER,*)'Error in CMFGEN_SUB with SCRTEMP'
	     WRITE(LUER,*)'Inconsistent format request: RVSIG must be writeen for each iteration'
	     WRITE(LUER,*)'Restart a fresh model or use REWRITE_SCR to correct file format'
	     STOP
	   END IF
	END IF
	IF(NEWMOD)THEN
	  WRITE(LUER,*)'Starting a new model.'
	  WRITE(LUER,*)'*_IN files will be used to start model'
	  WRITE(LUER,*)'Setting ITS_DONE keyword in HYDRO_DEFAULTS to 0'
	  IF(DO_HYDRO .AND. .NOT. SN_MODEL)THEN
            CALL UPDATE_KEYWORD(IZERO,'[ITS_DONE]','HYDRO_DEFAULTS',L_TRUE,L_TRUE,LUIN)
	  END IF
	ELSE
!
! Generally RP and RMAX will be consistent with R(ND) and R(1). However they
! will need to be reset if we have rewound a model (i.e., changed POINT1 to
! use older iterations) when computing the hyrostatic structure.
!
	  IF(.NOT. SN_HYDRO_MODEL .AND. (RP .NE. R(ND) .OR. R(1) .NE. RMAX))THEN
	    WRITE(LUER,*)'Warning: updating RP and RMAX in CMFGEN to make them consistent'
	    WRITE(LUER,*)'with values in SCRTEMP. This inconsistency should only have occured'
            WRITE(LUER,*)'if you have rewound (changd POINT1) a model with DO_HYDRO=T'
            WRITE(LUER,*)'  RP=',RP,  ' R(ND)=',R(ND)
            WRITE(LUER,*)'RMAX=',RMAX,'  R(1)=',R(1)
	    RP=R(ND)
	    RMAX=R(1)
	  END IF
	END IF
!
! Now does accurate flux calculation for a single iteration provided not a new model.
!
	IF(.NOT. NEWMOD)MAXCH=0.0_LDP
!
!		' OLD MODEL '
!
	IF(.NOT. NEWMOD)THEN
!
! Convert back from POPS array to individual matrices.
!
	  DO ID=1,NUM_IONS-1
	    CALL POPTOION(POPS, ATM(ID)%XzV, ATM(ID)%DXzV,ED,T,
	1         ATM(ID)%EQXzV, ATM(ID)%NXzV,
	1         NT,ND, ATM(ID)%XzV_PRES)
	  END DO
!
! We have now stored the revised populations back in their individual
! storage locations. For some species we have 2 atomic models. For these
! species we need to take the super-level populations and compute:
!
! 1. The LTE population off all level ls in the FULL atom.
! 2. The population off all levels in the FULL atom.
! 3. The LTE population off all super-levels.
!
! This is done by the following include statement, which is a sequence of
! calls to the routine SUP_TO_FULL.
!
! Compute the ion population at each depth.
! These are required when evaluation the occupation probabilities, and hence
! the LTE populations. Not that Z_POP is effectivy integer, thus we
! use 0.01 as check.
!
	  DO J=1,ND
	    POPION(J)=0.0_LDP
	    DO I=1,NT
	      IF(Z_POP(I) .GT. 0.01_LDP)POPION(J)=POPION(J)+POPS(I,J)
	    END DO
	  END DO
!
	  CALL SUP_TO_FULL_V4(POPS,Z_POP,DO_LEV_DISSOLUTION,ND,NT)
!	  INCLUDE 'SUP_TO_FULL_V4.INC'
!
	ELSE
!
! Compute R, V, and SIGMA separately from DC read so that can evaluate
! POPHE etc, and angle quadrature weights. These are required in NEWMODEL
! section if iterating on the initial temperature structure.
!
	  IF(VELTYPE .EQ. 1)THEN
	    CALL STARNEW(R,V,SIGMA,RMAX,RP,RN,VRP,VINF,EPPS1,GAMMA1
	1    ,RP2,RN2,VRP2,VINF2,EPPS2,GAMMA2,ND,TA,TB,TC)
	  ELSE IF(VELTYPE .EQ. 2)THEN
	    CALL STARFIN(R,V,SIGMA,RMAX,RP,RN,VRP,VINF,EPPS1,GAMMA1
	1   ,RP2,RN2,VRP2,VINF2,EPPS2,GAMMA2,ND,TA,TB,TC)
	  ELSE IF(VELTYPE .EQ. 3 .OR. VELTYPE .EQ. 6)THEN
	    CALL STARPCYG_V3(R,V,SIGMA,RMAX,RP,
	1             SCL_HT,VCORE,VPHOT,VINF1,V_BETA1,V_EPPS1,
	1             VINF2,V_BETA2,V_EPPS2,
	1             N_OB_INS,CONS_FOR_R_GRID,EXP_FOR_R_GRID,
	1             ND,TA,TB,TC,RDINR,LUIN)
          ELSE IF(VELTYPE .EQ. 4)THEN
            CALL STARRAVE(R,V,SIGMA,ND,LUIN,RMAX,RP)
         ELSE IF(VELTYPE .EQ. 7)THEN
	    CALL RD_RV_FILE_V2(R,V,SIGMA,RMAX,RP,VINF,LUIN,ND,VEL_OPTION,NUM_V_OPTS,
	1                     DO_NONMONO_SOB .OR. DO_NONMONO_KNOP)
         ELSE IF(VELTYPE .EQ. 10)THEN
	    CALL RV_SN_MODEL_V2(R,V,SIGMA,RMAX,RP,VCORE,V_BETA1,RDINR,LUIN,ND)
	 ELSE IF(VELTYPE .EQ. 11)THEN
	   CALL SET_RV_HYDRO_MODEL_V3(R,V,SIGMA,RMAX,RP,RMAX_ON_RCORE,SN_AGE_DAYS,
	1                      PURE_HUBBLE_FLOW,N_IB_INS,N_OB_INS,RDINR,ND,LUIN)
           VINF=V(1)
	 ELSE IF(VELTYPE .EQ. 12)THEN
	   CALL RV_SN_MODEL_SNIIN(R,V,SIGMA,RMAX,RP,VCORE,V_BETA1,RDINR,LUIN,ND)
	   VINF=V(1)
	 ELSE IF(VELTYPE .EQ. 13)THEN
	   CALL RV_SN_MODEL_SNHYD(R,V,SIGMA,RMAX,RP,SN_AGE_DAYS,ND,LUIN,0)
	   VINF=V(1)
	 ELSE IF(VELTYPE .EQ. 14)THEN
	   CALL RV_SN_MODEL_SNHYD(R,V,SIGMA,RMAX,RP,SN_AGE_DAYS,ND,LUIN,1)
	   VINF=V(1)
	 ELSE
	   WRITE(LUER,*)'Invalid Velocity Law'
	   STOP
	 END IF
!
	  IF(SN_HYDRO_MODEL)THEN
	    T1=RMAX/RP
	    CALL UPDATE_KEYWORD(RP,'[RSTAR]','VADAT',L_TRUE,L_FALSE,LUIN)
	    CALL UPDATE_KEYWORD(T1,'[RMAX]','VADAT',L_FALSE,L_TRUE,LUIN)
	    WRITE(LUER,*)'Updated RP and RMAX in VADAT as new SN hydro model'
	  END IF
	END IF
!
	IF(VINF .EQ. 0.0_LDP)VINF=V(1)
!
! VINF sizes the global resonance and line-storage windows. For a
! non-monotonic field the outermost cell need not contain the fastest
! gas, so use the full signed range rather than a boundary value.
!
	IF(DO_NONMONO_SOB .OR. DO_NONMONO_KNOP)THEN
	  VINF=MAXVAL(ABS(V(1:ND)))
!
! The non-monotonic treatments support repeated positive speeds, not a
! sign-changing radial flow. Optional advection, X-ray cutoff, restart,
! and observer-grid paths all still assume positive radial outflow, so
! reject V <= 0 once here rather than letting an unguarded branch fail.
!
	  IF(ANY(V(1:ND) .LE. 0.0_LDP))THEN
	    WRITE(LUER,'(A)')' Error: non-monotonic velocity field has V <= 0'
	    WRITE(LUER,'(A)')' DO_NONMONO_SOB/DO_NONMONO_KNOP require positive radial outflow'
	    WRITE(LUER,'(A,ES16.8,A,I6)')' MINVAL(V)=',MINVAL(V(1:ND)),
	1      ' at depth ',MINLOC(V(1:ND),DIM=1)
	    STOP
	  END IF
	END IF
!
! For DO_NONMONO_SOB, fill the unclamped velocity-gradient array used by
! the Sobolev line routines (Dessart, Audit & Hillier 2015).
! DO_NONMONO_KNOP also needs SIGMA_TRUE for the Knop formal solver.
! With both flags off the routine only evaluates the unclamped gradient
! on a scratch copy and warns if the input is non-monotonic.
!
	CALL RECOMPUTE_SIGMA_TRUE(SIGMA_TRUE,SIGMA,R,V,ND)
!
! 
!
! Compute CLUMP_FAC(1:ND) which allow for the possibility that the wind is
! clumped. At the sime time, we compute the vectors which give the density,
! the atom density, and the species density at each depth.
!
! This routine also computes VTURB_VEC.
!
	CALL SET_ABUND_CLUMP(MEAN_ATOMIC_WEIGHT,ABUND_SUM,LUER,ND)
!
! Compute profile frequencies such that for the adopted doppler
! velocity the profile ranges from 5 to -5 doppler widths.
! This section needs to be rewritten if we want the profile to
! vary with depth.
!
! ERF is used in computing the Sobolev incident intensity at the
! outer boundary. ERF = int from "x" to "inf" of -e(-x^2)/sqrt(pi).
! Note that ERF is not the error function. ERF is related to the
! complementary error function by ERF =-0.5D0 . erfc(X).
! S15ADF is a NAG routine which returns erfc(x).
!
! The incident Sobolev intensity is S[ 1.0-exp(tau(sob)*ERF) ]
! NB -from the definition, -1<erf<0 .
!
	T1=4.286299E-05_LDP*SQRT( TDOP/AMASS_DOP + (VTURB/12.85_LDP)**2 )
	J=0
	DO I=1,NLF
	  ERF(I)=-0.5_LDP*S15ADF(PF(I),J)
	  PF(I)=PF(I)*T1
	END DO
        VDOP_VEC(1:ND)=12.85_LDP*SQRT( TDOP/AMASS_DOP + (VTURB/12.85_LDP)**2 )
!
	IF(GLOBAL_LINE_PROF(1:4) .EQ. 'LIST')THEN
	  CALL RD_STRK_LIST(LUIN)
	END IF
!
! Compute the frequency grid for CMFGEN. Routine also allocates the vectors
! needed for the line data, sets the line data, and puts the line data into
! numerical order.
!
	CALL SET_FREQUENCY_GRID_V2(NU,FQW,LINES_THIS_FREQ,NU_EVAL_CONT,
	1               NCF,NCF_MAX,N_LINE_FREQ,ND,
	1               OBS_FREQ,OBS,N_OBS,LUIN,IMPURITY_CODE)
!
!
! 
!
	IF(ACCURATE)THEN
	  I=ND-DEEP
	  IF(INTERP_TYPE .NE. 'LOG')THEN
	    WRITE(LUER,*)'Error in CMFGEN_SUB'
	    WRITE(LUER,*)'The INTERP_TYPE currently implemented is LOG'
	    STOP
	  END IF
	  CALL REXT_COEF_V2(REXT,COEF,INDX,NDEXT,R,POS_IN_NEW_GRID,
	1         ND,NPINS,L_TRUE,I,ST_INTERP_INDX,END_INTERP_INDX)
	  TA(1:ND)=1.0_LDP	!TEXT not required, T currently zero
	  CALL EXTEND_VTSIGMA(VEXT,TEXT,SIGMAEXT,COEF,INDX,NDEXT,
	1        V,TA,SIGMA,ND)
!
          VDOP_VEC_EXT(1:NDEXT)=12.85_LDP*SQRT( TDOP/AMASS_DOP + (VTURB/12.85_LDP)**2 )
	  CALL SET_POP_FOR_TWOJ(POS_IN_NEW_GRID,EDD_CONT_REC,LU_EDD,NDEXT)
	ELSE
	  CALL SET_POP_FOR_TWOJ(POS_IN_NEW_GRID,EDD_CONT_REC,LU_EDD,ND)
	END IF
	
!
! Need to calculate impact parameters, and angular quadrature weights here
! as these may be required when setting up the initial temperature
! distribution of the atmosphere (i.e. required by JGREY).
!
	CALL SET_ANG_QW_V2(R,NC,ND,NP,REXT,NCEXT,NDEXT,NPEXT,
	1                  R_PNT_SRCE,NC_PNT_SRCE,TRAPFORJ,ACCURATE)
!
! Allocate memory for opacities.
!
        CALL INIT_OPAC_MOD(ND,NT,L_TRUE)
! 
!
!		'NEW MODEL'
!
! Read in old estimates for the departure coefficents for the new model.
! T and ED are also estimated.
!
	IF(NEWMOD)THEN
	  NITSF=0
	  IREC=0
	  LAST_NG=-1000  			!Must be -1000
	  NEXT_NG=1000				!Must be initialized to 1000
	  CALL SET_NEW_MODEL_ESTIMATES(POPS,Z_POP,NU,NU_EVAL_CONT,FQW,
	1            LUER,LUIN,NC,ND,NP,NT,NCF,N_LINE_FREQ,MAX_SIM)
	END IF
!
! VEXT and SIGMAEXT have already been computed. We need TEXT for
! convolving J with the electron scattering redistribution function.
!
	IF(ACCURATE)THEN
	  CALL EXTEND_VTSIGMA(VEXT,TEXT,SIGMAEXT,COEF,INDX,NDEXT,
	1        V,T,SIGMA,ND)
	ELSE
	  TEXT(1:ND)=T(1:ND)
	END IF
!
! 
!
! Set TSTAR which is required by TOTOPA_JILA. Its precise value is
! irrelevant (provided >0) as we always adopt the diffusion
! approximation.
!
	TSTAR=T(ND)
!
! 
! Section allows the user to read in a modified solution vector.
! Useful for assisting convergence when the model is experiencing
! difficulty converging.
!
	IF(NUM_ITS_TO_DO .EQ. 0)THEN
	  IF(RDINSOL)THEN
!
	    CALL LOCSOLUT(POPS,SOL,TA,30,NT,ND)
	    DO ID=1,NUM_IONS-1
	      CALL POPTOION(POPS, ATM(ID)%XzV, ATM(ID)%DXzV, ED,T,
	1            ATM(ID)%EQXzV, ATM(ID)%NXzV, NT,ND,
	1            ATM(ID)%XzV_PRES)
	    END DO
!
! This include block also compute the LTE populations of the FULL model atom,
! and the SUPER level model atom.
!
	    CALL SUP_TO_FULL_V4(POPS,Z_POP,DO_LEV_DISSOLUTION,ND,NT)
!	    INCLUDE 'SUP_TO_FULL_V4.INC'
	  END IF
!
! Write pointer file and output data necessary to begin a new
! iteration.
!
	  IF(RDINSOL .OR. NEWMOD)THEN
	    MAIN_COUNTER=NITSF+1
	    CALL SCR_RITE_V2(R,V,SIGMA,POPS,IREC,MAIN_COUNTER,RITE_N_TIMES,
	1                  LAST_NG,WRITE_RVSIG,NT,ND,LUSCR,SCRWF)
	    IF(SCRWF)WRITE(LUER,'(A)')
	1    'ERROR: SCR_RITE_V2 reported WRITFAIL -- SCRTEMP/POINT'//
	2    ' checkpoint is torn; a requeue resumes the LAST clean'//
	3    ' record, not this one.'
	  END IF
	  LST_ITERATION=.TRUE.
	  CALL TUNE(IONE,'GIT')
	  GOTO 9999			!End (write out POPS.)
	END IF
! 
!
! Associate charge exchange reactions with levels in the model atoms.
!
	CALL SET_CHG_LEV_ID_V4(ND,LUMOD)
	CALL VERIFY_CHG_EXCH_V3()
!
! Determine the number of important variables for each species, and
! set the links.
!
	CALL DETERMINE_NSE(NION,XRAYS)
        CALL CREATE_IV_LINKS_V2(NT,NION)
	CALL WR_LEVEL_LINKS
!
! Read in data for treating non-thermal ionization.
!
	IF(TREAT_NON_THERMAL_ELECTRONS)THEN
	  CALL READ_ARNAUD_ION_DATA(ND)
	  CALL READ_NT_OMEGA_DATA()
	END IF
!
! Allocate memory for STEQ and BA arrays.
!
        CALL SET_BA_STORAGE(NT,NUM_BNDS,ND,NION)
!
! Read in BA and STEQ arrays. We only attempt this if we have an existing
! model.
!
	CHK=.FALSE.
!
! edited 02-Oct-2026: SUCCESS must be initialized on the
! NEWMOD path -- with no prior model there is no stored BA to reuse,
! so the correct state is "read failed" which forces COMPUTE_BA=.TRUE.
! below. SUCCESS is a local left over garbage on a cold start; when it
! came up .TRUE. COMPUTE_BA stayed .FALSE., the post-continuum re-read
! at label-less IF(.NOT. COMPUTE_BA) then hit a BAMATPNT that was never
! written ("Error opening SCRATCH/BAMATPNT ... cant read BA File",
! ). Not flag-gated: stock-path bug fix, deterministic
! cold start only; the .NOT. NEWMOD read still sets SUCCESS.
!
	SUCCESS=.FALSE.
	IF(.NOT. NEWMOD)THEN
          CALL READ_BA_DATA_V3(LU_BA,NION,NUM_BNDS,ND,CHK,FIXED_T,SUCCESS,'BAMAT')
!
! edited 08-Oct-2026: a stored BAMAT is only trustworthy when
! the LU-factor cache it pairs with also exists. CMF_BLKBAND_V3 recall
! solves (BA_COMPUTED=F, WR_BA_INV=T) read CSCRATCH (DIAG) or
! BCSCRATCH+DSCRATCH (TRI) from SCRATCH_DIR and STOP when they are
! absent. Runs whose storing calls never pass through
! CMF_BLKBAND+WRITE_BCD_MAT (e.g. DO_JFNK solves, which factor via the
! JFNK path) can hold a BAMAT with no factor cache; the first recall
! after a warm restart then STOPs deterministically exit 6). Depths 1 and ND are checked so a partially written cache
! also counts as missing. Not flag-gated: every recall path fails
! identically on absent files.
!
	  IF(SUCCESS)THEN
	    CALL GET_ENVIRONMENT_VARIABLE('SCRATCH_DIR',BCD_DIR)
	    IF(LEN_TRIM(BCD_DIR) .EQ. 0)BCD_DIR='SCRATCH/'
	    IF(METH_SOL(1:3) .EQ. 'TRI')THEN
	      WRITE(BCD_F1,'(A,A,I4.4)')TRIM(BCD_DIR),'BCSCRATCH',1
	      WRITE(BCD_F2,'(A,A,I4.4)')TRIM(BCD_DIR),'DSCRATCH',ND
	    ELSE
	      WRITE(BCD_F1,'(A,A,I4.4)')TRIM(BCD_DIR),'CSCRATCH',1
	      WRITE(BCD_F2,'(A,A,I4.4)')TRIM(BCD_DIR),'CSCRATCH',ND
	    END IF
	    INQUIRE(FILE=TRIM(BCD_F1),EXIST=BCD_OK)
	    IF(BCD_OK)INQUIRE(FILE=TRIM(BCD_F2),EXIST=BCD_OK)
	    IF(.NOT. BCD_OK)THEN
	      SUCCESS=.FALSE.
	      WRITE(LUER,*)'Stored BA matrix has no BCD factor cache;'//
	1        ' forcing BA recompute on first call'
	    END IF
	  END IF
	END IF
	IF(.NOT. SUCCESS .OR. LAMBDA_ITERATION)THEN
	  NLBEGIN=0
          COMPUTE_BA=.TRUE.
	  WRBAMAT=.FALSE.
	  IF(N_ITS_TO_FIX_BA .GT. 0)WRBAMAT=.TRUE.
	ELSE IF(NLBEGIN .EQ. -999)THEN		!Indicate completed iteration
	  NLBEGIN=0				!hence BA matrix available.
	  COMPUTE_BA=COMPUTE_BARDIN
	  WRBAMAT=.FALSE.
	ELSE
	  WRBAMAT=WRBAMAT_RDIN
 	END IF
	IF(FLUX_CAL_ONLY)THEN
	   COMPUTE_BA=.FALSE.
	   WRBAMAT=.FALSE.
	   LAMBDA_ITERATION=.FALSE.
	   MAXCH=0.0_LDP
!
! For coherent electon scattering, only need 1 iteration.
!
           IF(RD_COHERENT_ES)NUM_ITS_TO_DO=1
	END IF
!
! Removed TMIN consistency check since I now use LOG(LTE pops).
!
	CALL CHECK_IONS_PRESENT(ND,NUM_IONS)
!	CALL CHECK_TMIN
!
! Temporary check
!
!	CALL WRITE_SEQ_TIME_FILE_V1(SN_AGE_DAYS,ND,LUIN)
!	CALL TST_RD_EQ_FILE(POPS,ND,NT,LUIN)
!
!************************************************************************************************
!  Running the gamma-ray code for SNe. This calculation only needs to be run one, since it
!  (generally) only depends on the total electron density.
!
!************************************************************************************************
!
	INQUIRE(FILE='GAMRAY_ENERGY_DEP',EXIST=CHK)
	IF(GAMRAY_TRANS .EQ. 'RAD_TRANS' .AND. .NOT. CHK)THEN
	  WRITE(6,'(/,A)')' Running the gamma-ray routine GAMRAY_SUB_V3'
	  CALL TUNE(IONE,'FULL_GAMMA')
	  CALL GAMRAY_SUB_V3(ND,NC,NP,P,R,V,SIGMA,VDOP_VEC,CLUMP_FAC,
	1         MU_AT_RMAX,HQW_AT_RMAX,DELV_FRAC_FG,REXT_FAC,METHOD,
	1         INSTANTANEOUS_ENERGY_DEPOSITION,SN_AGE_DAYS)
	  CALL TUNE(ITWO,'FULL_GAMMA')
	  CALL TUNE(3,' ')
	ELSE IF(GAMRAY_TRANS .EQ. 'RAD_TRANS')THEN
	  WRITE(6,'(/,A)')' Using previosuly computed GAMRAY_ENERGY_DEP file'
	END IF

! 
!
!**************************************************************************
!**************************************************************************
!
!                    MAIN ITERATION LOOP
!
!**************************************************************************
!**************************************************************************
!
! MAIN_COUNTER is an integer variable which keeps track of the TOTAL number
! of iterations performed. NB - A NG acceleration is counted as a single
! acceleration.
!
! NUM_ITS_TO_DO indicates the number of iterations left to do. For the
! last iteration this will be zero in the "2000" LOOP.
!
! LST_ITERATION is a logical variable which indicate that the current
! iteration is the last one, and hence DEBUGING and INTERPRETATION data
! should be written out. Its equivalent to NUM_ITS_TO_DO=0 in the loop.
!
	MAIN_COUNTER=NITSF			!Initialize main loop counter
	LAST_LAMBDA=NITSF
	LAST_AV=NITSF
	NEXT_AV=0
	GIT_CLK_SET=.FALSE.
!
! JFNK coupled-residual hook (V7 port): register the internal
! radiation sweep so JFNK_RESIDUAL_V1 can evaluate the fully coupled
! SE+radiation residual at perturbed populations while CMFGEN_SUB is
! suspended inside SOLVE_FOR_POPS. Only used when USE_JFNK_SOLVER=T
! and JFNK_COUPLED=T; on the default path the pointer stays null and
! nothing here is reached.
!
! Coupled residual convention (frozen field): the eval recomputes the
! continuum opacity/emissivity -> formal J -> radiative rate chain at
! the trial populations against the stored Eddington records; under
! DO_NONMONO_SOB + [JFNK_COUPLED_SOB] it also replays the
! SECTION='LINE' pass so the Sobolev line rates enter the residual
! the same way they do in the production assembly. BA/CMAT terms are
! not touched -- COMPUTE_BA is held off inside the eval. The driver
! verifies at activation entry that this eval residual reproduces the
! production-assembled STEQ residual at x=0 (JFNK-CPL consistency
! check in JFNK_SOLVE_CORR_V1) before Newton is allowed to use it.
!
	IF(USE_JFNK_SOLVER .AND. JFNK_COUPLED)THEN
	  JFNK_SWEEP_CB => JFNK_RAD_SWEEP_V1
	ELSE
	  JFNK_SWEEP_CB => NULL()
	END IF
!
20000	CONTINUE
	CALL TUNE(IONE,'GIT')
	NUM_ITS_TO_DO=NUM_ITS_TO_DO-1
	IF(NUM_ITS_TO_DO .EQ. 0)LST_ITERATION=.TRUE.
	MAIN_COUNTER=MAIN_COUNTER+1
!
! Iteration-1 f-warning suppression (SUP_FCONV_IT1): while TRUE,
! COMP_J_BLANK counts its 'Possible error converging f' warnings
! instead of printing them. Re-evaluated every iteration so mid-run
! EDDFACTOR rebuilds on later iterations still print per-frequency.
!
	FCONV_IT1_ACTIVE=(SUPPRESS_FCONV_IT1 .AND. MAIN_COUNTER .EQ. 1)
!
	IF(GIT_CLK_SET)THEN
	  T_GIT_ELAP=OMP_GET_WTIME()-T_GIT_START
	  CALL ILF_ISSUE_REPORT(LUER)
	  WRITE(LUER,'(A,I4,A,F10.1,A)')
	1    ' Time taken for iteration',MAIN_COUNTER-1,':',
	2    T_GIT_ELAP,' [s]'
!
! edited 29-Nov-2026: end-of-iteration status banner
! (ITER_LOG_FMT_MOD). Prints only on dev paths -- SOLVE_FOR_POPS
! exports the mode/BA/conv words for this counter; the stock path
! never sets them, so nothing prints and OUTGEN is unchanged.
!
	  CALL ILF_BANNER(LUER,MAIN_COUNTER-1,T_GIT_ELAP)
	END IF
	T_GIT_START=OMP_GET_WTIME()
	GIT_CLK_SET=.TRUE.
!
! T-06 iteration ledger (audit F-22/F-24): arm the per-iteration
! work counters at the top of each great iteration so COMP_J_BLANK,
! the KNOP refreshes and SOLVE_FOR_POPS can accumulate against a
! common origin; the ITER_LEDGER row is written inside
! SOLVE_FOR_POPS. Off under stock flags -- LEDG_ACTIVE stays .FALSE.
! and every instrumented site short-circuits.
!
	IF(DO_NONMONO_SOB .OR. DO_NONMONO_KNOP)
	1  CALL LEDG_ITER_RESET(OMP_GET_WTIME(),
	2    JFNK_N_RESIDUAL_EVALS,JFNK_N_JVP_EVALS,JFNK_N_PROBE_EVALS)
!
! edited 29-Nov-2026: iteration framing uses 80-col '=' rules and
! the shared section banner so every phase prints at the same
! width; the count line keeps its exact wording (scripts grep it).
! The SETUP header only appears at CONV_DIAG_LVL>=1 since level 0
! prints nothing beneath it.
!
	WRITE(LUER,'(A)')' '
	CALL ILF_RULE(LUER,'=')
	WRITE(LUER,'(A,I8)')' Current iteration count is',MAIN_COUNTER
	CALL ILF_RULE(LUER,'=')
	IF(CONV_DIAG_LVL .GE. 1)CALL ILF_SECTION(LUER,'ITERATION SETUP')
	FLUSH(LUER)
!
! Temporary diagnostic: catch a bad temperature entering the iteration
! (T(1)=NaN crashed GFF_VEC inside the DTDR opacity block).
! KNOP-path originally; extended to the SOB path after the
! sob_nonloc run hit the same NaN-T -> GFF_VEC table-index
! segfault -- the stock iteration sequence is unchanged.
!
	IF(DO_NONMONO_KNOP .OR. DO_NONMONO_SOB)THEN
	  DO I=1,ND
	    IF(.NOT. (T(I) .GT. 0.0_LDP))THEN
	      WRITE(LUER,'(A,A,I5,A,ES16.6,A,I6)')' DBG-T: bad T on entry,',
	1         ' depth',I,' T=',T(I),' MAIN_COUNTER=',MAIN_COUNTER
	      IF(KN_REPAIR_T)THEN
	        J=0
	        DO K=1,ND
	          IF(T(K) .GT. 0.0_LDP)THEN
	            IF(J.EQ.0 .OR. ABS(K-I).LT.ABS(J-I))J=K
	          END IF
	        END DO
	        IF(J.EQ.0)THEN
	          WRITE(LUER,'(A)')' KN_REPAIR_T: all depths non-finite -- stopping'
	          STOP
	        END IF
	        T(I)=T(J)
	        WRITE(LUER,'(A,I5,A,I5,A,ES16.6)')' KN_REPAIR_T: T(',I,
	1         ') rebuilt from depth',J,' T=',T(I)
	      END IF
	    END IF
	  END DO
	END IF
!
! Used as a initializing switch for COMP_OBS.
!
	FIRST_OBS_COMP=.TRUE.
!
	IF(LST_ITERATION .AND. WRITE_RATES)THEN
	  CALL GEN_ASCI_OPEN(LU_NET,'NETRATE','UNKNOWN',' ',' ',IZERO,IOS)
	  CALL GEN_ASCI_OPEN(LU_DR,'TOTRATE','UNKNOWN',' ',' ',IZERO,IOS)
	  CALL GEN_ASCI_OPEN(LU_EW,'EWDATA','UNKNOWN',' ',' ',IZERO,IOS)
	  CALL GEN_ASCI_OPEN(LU_HT,'LINEHEAT','UNKNOWN',' ',' ',IZERO,IOS)
	ELSE IF(LST_ITERATION)THEN
	  CALL GEN_ASCI_OPEN(LU_NEG,'NEG_OPAC','UNKNOWN',' ',' ',IZERO,IOS)
	  CALL SET_LINE_BUFFERING(LU_NEG)
	END IF
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  OPEN(UNIT=199,FILE='CHECK_ON_BA_UPDATE',STATUS='UNKNOWN',ACTION='WRITE')
	END IF
!
	IF(IMPURITY_CODE)THEN
	  I=WORD_SIZE*(4*ND+1)/UNIT_SIZE
	  OPEN(UNIT=LU_EDD,FILE='IMPURITYJ',FORM='UNFORMATTED',
	1      ACCESS='DIRECT',STATUS='OLD',RECL=I,IOSTAT=IOS)
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error opening IMPURITYJ in CMFGEN'
	    STOP
	  END IF
	ELSE
	
	  IF(ACCURATE .OR. EDD_CONT .OR. EDD_LINECONT)THEN
!
! NB: If not ACCURATE, NDEXT was set to ND. The +1 arises since we write
! NU on the same line as RJ. J is used to get the REC_LENGTH, while string
! will contain the date.
!
	    CALL OPEN_RW_EDDFACTOR(R,V,LANG_COORD,ND,
	1     REXT,VEXT,LANG_COORDEXT,NDEXT,
	1     ACCESS_F,NEWMOD,COMPUTE_EDDFAC,USE_FIXED_J,'EDDFACTOR',LU_EDD)
!
	  END IF
	END IF
!
! Now open file containing the electron scatterin J (i.e. the convolution of
! J with the e.s. redistribution function.)
!
! If we don't have EDDFACTOR file it is assumed that we don't have
! J_CONV also.
!
	IF(COMPUTE_EDDFAC)THEN
	  COHERENT_ES=.TRUE.
	ELSE IF(.NOT. COHERENT_ES)THEN
	   I=WORD_SIZE*(ND+1)/UNIT_SIZE
	   OPEN(UNIT=LU_ES,FILE='ES_J_CONV',FORM='UNFORMATTED',
	1       ACCESS='DIRECT',STATUS='OLD',RECL=I,IOSTAT=IOS)
	     IF(IOS .NE. 0)THEN
	        WRITE(LUER,*)'Error opening ES_J_CONV'//
	1                    ' - will compute new J'
	        COHERENT_ES=.TRUE.
	     END IF
	END IF
!
	COMPUTE_JEW=.FALSE.
	I=WORD_SIZE*(ND+1)/UNIT_SIZE
	IF(COMPUTE_EW)THEN
	  OPEN(UNIT=LU_JEW,FILE='JEW',FORM='UNFORMATTED',
	1      ACCESS='DIRECT',STATUS='OLD',RECL=I,IOSTAT=IOS)
	  IF(IOS .NE. 0)THEN
	    IF(.NOT. NEWMOD)THEN
	      WRITE(LUER,*)'Error opening JEW - will compute new JEW'
	    END IF
	    COMPUTE_JEW=.TRUE.
	  END IF
	END IF
	IF(COMPUTE_JEW)THEN
	    OPEN(UNIT=LU_JEW,FILE='JEW',FORM='UNFORMATTED',
	1      ACCESS='DIRECT',STATUS='REPLACE',RECL=I)
	END IF
! 
!
! Compute the ion population at each depth.
! These are required when evaluation the occupation probabilities.
!
	 DO J=1,ND
	    POPION(J)=0.0_LDP
	    DO I=1,NT
	      IF(Z_POP(I) .GT. 0.01_LDP)POPION(J)=POPION(J)+POPS(I,J)
	    END DO
	 END DO
!
! 
!
! This routine not only evaluates the LTE populations of both model atoms, but
! it also evaluates the dln(LTE Super level Pop)/dT.
!
	CALL EVAL_LTE_V5(DO_LEV_DISSOLUTION,ND)
!
! 
!
! Set 2-photon data with current atomic models and populations.
!
	DO ID=1,NUM_IONS-1
	  ID_SAV=ID
	  CALL SET_TWO_PHOT_V3(ION_ID(ID), ID_SAV,
	1       ATM(ID)%XzVLTE,          ATM(ID)%NXzV,
	1       ATM(ID)%XzVLTE_F_ON_S,   ATM(ID)%XzVLEVNAME_F,
	1       ATM(ID)%EDGEXzV_F,       ATM(ID)%GXzV_F,
	1       ATM(ID)%F_TO_S_XzV,      ATM(ID)%NXzV_F,  ND,
	1       ATM(ID)%ZXzV,            ATM(ID)%EQXzV,   ATM(ID)%XzV_PRES)
	END DO
!
! 
!
! Section to compute DT/DR and D(DT/DR)/D? for use in the
! diffusion approximation. DIFFW is used to store the second
! derivatives.
!
! This was based on the subroutine DTSUB. No longer a subroutine as
! too many variables need to be included.
!
! Zero variation of DTDR vector
!
	DO I=1,NT
	  DIFFW(I)=0.0_LDP
	END DO
!
! We ensure that LAST_LINE points to the first LINE that is going to
! be handled in the portion of the code that computes dTdR.
!
	LAST_LINE=0			!Updated as each line is done
	DO WHILE(LAST_LINE .LT. N_LINE_FREQ .AND.
	1             VEC_TRANS_TYPE(LAST_LINE+1)(1:4) .NE. 'BLAN')
	        LAST_LINE=LAST_LINE+1
	END DO
	DO SIM_INDX=1,MAX_SIM
	  LINE_STORAGE_USED(SIM_INDX)=.FALSE.
	END DO
!
	CALL TUNE(IONE,'DTDR')
	DTDR=0.0_LDP
	SECTION='DTDR'
	IF(IMPURITY_CODE .OR. USE_FIXED_J .OR. FLUX_CAL_ONLY .OR. (RD_LAMBDA .AND. NEWMOD .AND. .NOT. SN_MODEL))THEN
	  DTDR=(T(ND)-T(ND-1))/(R(ND-1)-R(ND))
	  DIFFW(1:NT)=0.0_LDP
	ELSE
!
! We only need to compute the opacity at the innermost depth, but to save
! programing we will compute it at all depths. As this is only done once
! per iteration, not much time will be wasted.
!
! Setting LST_DEPTH_ONLY to true limits the computation of CHI, ETA, and
! dCHI and dETA to the inner boundary only (in some cases).
!
	  LST_DEPTH_ONLY=.TRUE.
!
! RJ is used in VARCONT to compute the varaition of ETA. In this section
! we only want the variation of CHI, so we initialize its value to zero.
! This prevents a floating point exception.
!
	  RJ(1:ND)=0.0_LDP
	  CONT_FREQ=0.0_LDP
	  FL=NU(1)
	  DO ML=1,NCF
	    FREQ_INDX=ML
!
	    FL_OLD=FL
	    FL=NU(ML)
! nu(k+1) for the KNOP compressing-branch frequency spacing; MIN
! guards the reddest frequency (see NU_NEXT_FREQ in MOD_CMFGEN).
	    NU_NEXT_FREQ=NU(MIN(ML+1,NCF))
	    IF(NU_EVAL_CONT(ML) .NE. CONT_FREQ)THEN
	      COMPUTE_NEW_CROSS=.TRUE.
	      CONT_FREQ=NU_EVAL_CONT(ML)
	    ELSE
	      COMPUTE_NEW_CROSS=.FALSE.
	    END IF
!
	    CALL TUNE(IONE,'DTDR_OPAC')
	      CALL COMP_OPAC(POPS,NU_EVAL_CONT,FQW,
	1                FL,CONT_FREQ,FREQ_INDX,NCF,
	1                SECTION,ND,NT,LST_DEPTH_ONLY)
!	    INCLUDE 'OPACITIES_V4.INC'
	    CALL TUNE(ITWO,'DTDR_OPAC')
!
! 
!
! Compute variation of opacity/emissivity. Store in VCHI and VETA.
!
	    IF(.NOT. LAMBDA_ITERATION .AND. COMPUTE_BA)THEN
	      CALL TUNE(IONE,'DTDR_VOPAC')
	      CALL COMP_VAR_OPAC(POPS,RJ,FL,CONT_FREQ,FREQ_INDX,
	1                  SECTION,ND,NT,LST_DEPTH_ONLY)
	      CALL TUNE(ITWO,'DTDR_VOPAC')
	    END IF
! 
!
! Compute contribution to CHI and VCHI by lines.
!
! Section to include lines automatically with the continuum.
! Only computes line opacity at final depth point. This is used in the
! computation of dTdR.
!
! NB: Care must taken to ensure that this section remains consistent
!      with that in continuum calculation section.
!
	  CALL TUNE(IONE,'SET_LINE_OPAC')
	    CALL SET_LINE_OPAC(POPS,NU,FREQ_INDX,LAST_LINE,N_LINE_FREQ,
	1          LST_DEPTH_ONLY,LUER,ND,NT,NCF,MAX_SIM)
	  CALL TUNE(ITWO,'SET_LINE_OPAC')
!
! Add in line opacity.
!
	  DO SIM_INDX=1,MAX_SIM
	    IF(RESONANCE_ZONE(SIM_INDX))THEN
	       CHI(ND)=CHI(ND)+CHIL_MAT(ND,SIM_INDX)*LINE_PROF_SIM(ND,SIM_INDX)
	    END IF
	  END DO
!
! Now do the line variation. This presently ignores the effect of a
! temperature variation.
!
	    IF(.NOT. LAMBDA_ITERATION .AND. COMPUTE_BA)THEN
	      DO SIM_INDX=1,MAX_SIM
	        IF(RESONANCE_ZONE(SIM_INDX))THEN
	          NL=SIM_NL(SIM_INDX)
	          NUP=SIM_NUP(SIM_INDX)
	          VCHI(NL,ND)=VCHI(NL,ND)+LINE_PROF_SIM(ND,SIM_INDX)*
	1            LINE_OPAC_CON(SIM_INDX)*L_STAR_RATIO(ND,SIM_INDX)
	          VCHI(NUP,ND)=VCHI(NUP,ND)-LINE_PROF_SIM(ND,SIM_INDX)*
	1            LINE_OPAC_CON(SIM_INDX)*U_STAR_RATIO(ND,SIM_INDX)*
	1            GLDGU(SIM_INDX)
	        END IF
	      END DO
	    END IF
!
! 
!
! Update DTDR. Ordering changed to fix issues when BA not computed.
!
	    T1=HDKT*NU(ML)/T(ND)
!
! dev7, not flag-gated: for x=HDKT*nu/T << 1 (low frequencies at the
! hot inner boundary) the literal 1-EMHNUKT loses nearly all digits
! to cancellation; the series x*(1 - x/2 + x^2/6) is accurate to
! ~1E-13 relative at the 1E-4 switchover. Same fix in the two
! mean-opacity sums below.
!
	    T4=1.0_LDP-EMHNUKT(ND)
	    IF(T1 .LT. 1.0E-4_LDP)
	1      T4=T1*(1.0_LDP-0.5_LDP*T1*(1.0_LDP-T1/3.0_LDP))
	    T3=FQW(ML)*TWOHCSQ*( NU(ML)**3 )*T1*EMHNUKT(ND)/
	1         CHI(ND)/T(ND)/T4**2
	    DTDR=DTDR+T3
!
! Set TA = to the variation vector at the inner boundary.
!
	    CALL TUNE(IONE,'DTDR_VEC')
	    IF(.NOT. LAMBDA_ITERATION .AND. COMPUTE_BA)THEN
!
! Increment Parameters
!
	      T1=HDKT*NU(ML)/T(ND)
	      T4=1.0_LDP-EMHNUKT(ND)
	      IF(T1 .LT. 1.0E-4_LDP)
	1        T4=T1*(1.0_LDP-0.5_LDP*T1*(1.0_LDP-T1/3.0_LDP))
	      T3=FQW(ML)*TWOHCSQ*( NU(ML)**3 )*T1*EMHNUKT(ND)/
	1           CHI(ND)/T(ND)/T4**2
	      TA(1:NT)=VCHI(1:NT,ND)
	      DO I=1,NT-1
	        DIFFW(I)=DIFFW(I)+T3*TA(I)/CHI(ND)
	      END DO
!
! dev7: x*(1+e^-x)/(1-e^-x)-2 = x*coth(x/2)-2 ~ x^2/6 for small x,
! so the literal form cancels to noise for x <~ 1E-3; use the
! expansion there (same switch as above).
!
	      T2=T1*(1.0_LDP+EMHNUKT(ND))/T4-2.0_LDP
	      IF(T1 .LT. 1.0E-3_LDP)T2=T1*T1/6.0_LDP-T1**4/360.0_LDP
	      DIFFW(NT)=DIFFW(NT)+T3*(TA(NT)/CHI(ND)-T2/T(ND))
	    END IF
	    CALL TUNE(ITWO,'DTDR_VEC')
!
	  END DO
!
! The luminosity of the Sun is 3.826D+33 ergs/sec. For convenience
! DTDR will have the units (D+04K)/(D+10cm) .
!
	  T1=LUM*7.2685E+11_LDP/R(ND)/R(ND)
	  DTDR=T1/DTDR
	  IF(LAMBDA_ITERATION .OR. .NOT. COMPUTE_BA)THEN
	    DIFFW(1:NT)=0.0_LDP
	  ELSE
	    T1=( DTDR**2 )/T1
	    DO I=1,NT
	      DIFFW(I)=DIFFW(I)*T1
	    END DO
	  END IF
	END IF
	CALL TUNE(ITWO,'DTDR')
!
	LST_DEPTH_ONLY=.FALSE.
!
! edited 29-Nov-2026: per-iteration OUTGEN cleanup -- setup/progress
! chatter (DTDR, BA zeroing, STEQ dispatch, EDDINGTON, non-thermal
! entry, CHECK_SPEC_CONV marker) prints only at CONV_DIAG_LVL=2.
! Status lines and the ITER_SUM block keep printing at 0/1.
!
	IF(CONV_DIAG_LVL .GE. 2)
	1    WRITE(LUER,*)'The value of DTDR is :',DTDR
	WRITE(LUER,'(A)')' '
! 
!
! Zero STEQ and BA arrays.
!
	IF(CONV_DIAG_LVL .GE. 2)WRITE(6,*)'Zeroing BA matrices'
	FLUSH(UNIT=6)
	CALL TUNE(IONE,'ZBA')
!$OMP PARALLEL WORKSHARE
	FORALL (ID=1:NION)
	  SE(ID)%STEQ   =0.0_LDP
	  SE(ID)%BA     =0.0_LDP
	  SE(ID)%BA_PAR =0.0_LDP
	  SE(ID)%T_EHB =0.0_LDP
	END FORALL
!$OMP END PARALLEL WORKSHARE
	CALL TUNE(ITWO,'ZBA')
	STEQ_ED=0.0_LDP
	STEQ_T=0.0_LDP
	STEQ_T_EHB=0.0_LDP
	STEQ_T_NO_SCL=0.0_LDP
!
! STEQ_T_SCL is the scaled sibling of STEQ_T_NO_SCL (the pair is
! differenced for the SL luminosity error estimate below); it was
! never zeroed, so the diagnostic accumulated across great
! iterations and across JFNK eval sweeps. (Oct-2026)
!
	STEQ_T_SCL=0.0_LDP
        BA_ED   = 0.0_LDP
        BA_T    = 0.0_LDP
        BA_T_PAR=0.0_LDP
        BA_T_EHB    = 0.0_LDP
        BA_T_PAR_EHB=0.0_LDP
!
	IF(.NOT .ALLOCATED(DIERECOM))THEN
	  ALLOCATE (DIERECOM(ND,NION))
	  ALLOCATE (ADDRECOM(ND,NION))
	  ALLOCATE (DIECOOL(ND,NION))
	END IF
	DIERECOM(:,:)=0.0_LDP
	ADDRECOM(:,:)=0.0_LDP
	DIECOOL(:,:)=0.0_LDP
	X_RECOM(:,:)=0.0_LDP
	X_COOL(:,:)=0.0_LDP
	DIELUM(:)=0.0_LDP
	CALL TUNE(3,' ')
	IF(CONV_DIAG_LVL .GE. 2)WRITE(6,*)'Zeroed BA matrices'
	FLUSH(UNIT=6)
! 
!
! Compute the value of the S.E. equations and compute the variation
! matrix for terms that are independent of Jv .
!
! DST and DEND can be adjusted to that we can avoid reading in the entire
! diagonal of the BA array for each call to STEQ_MULTI.
!
! Assume all BA mtarix is in memory/
	DO K=1,1
	  DST=1
	  DEND=ND
!
! In this case, each depth is treated fully (i.e. for all species and
! ionization stages) before we go onto the next depth.
!
!	DO K=1,ND
!	  DST=K
!	  DEND=K
!
	  IF(CONV_DIAG_LVL .GE. 2)WRITE(6,*)'Call STEQ routines'
	  CALL TUNE(IONE,'STEQ')
          DO ID=1,NUM_IONS-1
            LOC_ID=ID
	    IF(ATM(ID)%XzV_PRES)THEN
	      TMP_STRING=TRIM(ION_ID(ID))//'_COL_DATA'
              CALL STEQ_MULTI_V10(CNM,DCNM,ED,T,
	1         ATM(ID)%XzV,            ATM(ID)%XzVLTE,         ATM(ID)%dlnXzVLTE_dlnT,
	1         AVE_ENERGY(ATM(ID)%EQXzV),
	1         ATM(ID)%NXzV,           ATM(ID)%DXzV,           ATM(ID)%XzV_F,
	1         ATM(ID)%XzVLTE_F_ON_S,  ATM(ID)%W_XzV_F,        ATM(ID)%AXzV_F,
	1         ATM(ID)%EDGEXzV_F,      ATM(ID)%GXzV_F,         ATM(ID)%XzVLEVNAME_F,
	1         ATM(ID)%NXzV_F,         ATM(ID)%F_TO_S_XzV,
	1         POP_SPECIES(1,SPECIES_LNK(ID)), ATM(ID+1)%XzV_PRES, ATM(ID)%ZXzV,
	1         LOC_ID,TMP_STRING,OMEGA_GEN_V3,
	1         ATM(ID)%EQXzV,NUM_BNDS,ND,NION,NT,
	1         COMPUTE_BA,FIXED_T,LST_ITERATION,DST,DEND)
!
! Handle states which can partially autoionize.
!
	      TMP_STRING=TRIM(ION_ID(ID))//'_AUTO_DATA'
              CALL STEQ_AUTO_V2(ED,T,
	1         ATM(ID)%XzV,        ATM(ID)%NXzV,         ATM(ID)%DXzV,
	1         ATM(ID)%XzV_F,      ATM(ID)%XzVLTE_F,     ATM(ID)%EDGEXzV_F,
	1         ATM(ID)%GXzV_F,     ATM(ID)%XzVLEVNAME_F, ATM(ID)%NXzV_F,
	1         ATM(ID)%F_TO_S_XzV, LOC_ID,
	1         DIERECOM(1,ATM(ID)%INDX_XzV),             DIECOOL(1,ATM(ID)%INDX_XzV),
	1         TMP_STRING,         NUM_BNDS,ND,COMPUTE_BA,DST,DEND)
	    END IF
	  END DO
	  CALL TUNE(ITWO,'STEQ')
!
! Update charge equation. No longer done in STEQHEII
!
          CALL STEQNE_V4(ED,NT,DIAG_INDX,ND,COMPUTE_BA,DST,DEND)
!
	END DO		!K=1,ND - DST,DEND
!
	IF(VERBOSE_OUTPUT .AND. LST_ITERATION)THEN
	  CALL GET_LU(LU_T_EHB,'Electron energy balance')
	  OPEN(UNIT=LU_T_EHB,FILE='CHECK_EHB_BALANCE',STATUS='UNKNOWN',ACTION='WRITE')
	  CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After collison terms','&',L_TRUE,LU_T_EHB)
	END IF
!
	IF(TREAT_NON_THERMAL_ELECTRONS)THEN
	  IF(CONV_DIAG_LVL .GE. 2)
	1    WRITE(6,*)
	2    'Beginning calculation of non-thermal electron spectrum: ED next'
	  CALL TUNE(IONE,'NON_THERM')
	    CALL ELECTRON_NON_THERM_SPEC(ND)
	  CALL TUNE(ITWO,'NON_THERM')
	  CALL TUNE(IONE,'SE_NON_THERM')
	    CALL SE_BA_NON_THERM_V3(dE_RAD_DECAY,dE_SHOCK_POWER,COMPUTE_BA,NT,ND,DEC_NRG_SCL_FAC)
	  CALL TUNE(ITWO,'SE_NON_THERM')
	END IF
!
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  CALL WR_ASCI_STEQ(NION,ND,'STEQ ARRAY- Collisional Terms',LU_DR)
	END IF
! 
!
! Compute the collisional cooling terms for digestion.
!
	  CALL TUNE(IONE,'COL_DIGEST')
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES)THEN
	      TMP_STRING=TRIM(ION_ID(ID))//'_COL_DATA'
	      CALL COLCOOL_SL_V5(
	1        ATM(ID)%CPRXzV, ATM(ID)%CRRXzV,  ATM(ID)%COOLXzV,CNM,DCNM,
	1        ATM(ID)%XzV,    ATM(ID)%XzVLTE,  ATM(ID)%dlnXzVLTE_dlnT,
	1        ATM(ID)%NXzV,   ATM(ID)%XzV_F,   ATM(ID)%XzVLTE_F_ON_S,
	1        ATM(ID)%AXzV_F, ATM(ID)%W_XzV_F, ATM(ID)%EDGEXzV_F,
	1        ATM(ID)%GXzV_F, ATM(ID)%XzVLEVNAME_F,
	1        ATM(ID)%F_TO_S_XzV, ATM(ID)%NXzV_F, ATM(ID)%ZXzV,
	1        ID,TMP_STRING,OMEGA_GEN_V3,ED,T,ND)
	    END IF
	  END DO
	  CALL TUNE(ITWO,'COL_DIGEST')
!
! 
!
	EDDINGTON=EDD_LINECONT
	IF(ACCURATE .OR. EDDINGTON)THEN
	  IF(COMPUTE_EDDFAC)THEN
	    WRITE(LU_EDD,REC=DIE_CONT_REC)ACCESS_F
	  ELSE
	    READ(LU_EDD,REC=DIE_CONT_REC)ACCESS_F
	  END IF
	END IF
!
	DO ML=1,NDIETOT
	  SECTION='DIELECTRONIC'
	  DO ID=1,NUM_IONS-1
	    IF(SPECDIE(ML) .EQ. ION_ID(ID))THEN
	      MNL_F=LEVDIE(ML)			!Level in full atom
	      MNL=ATM(ID)%F_TO_S_XzV(MNL_F)		!Level in small_atom atom
	      NL=MNL+ATM(ID)%EQXzV-1			!Level in pops
	      GLOW=ATM(ID)%GXzV_F(LEVDIE(ML))
	      GION=ATM(ID)%GIONXzV_F
	      EQBAL=ATM(ID)%EQXzVBAL
	      EQION=ATM(ID+1)%EQXzV
	      EQSPEC=EQ_SPECIES(SPECIES_LNK(ID))
	      FL=ATM(ID)%EDGEXzV_F(LEVDIE(ML))-EDGEDIE(ML)
	      DO K=1,ND
		LOW_OCC_PROB(K)=ATM(ID)%W_XzV_F(MNL_F,K)		!Occupation prob.
		L_STAR_RATIO(K,1)=ATM(ID)%XzVLTE_F(MNL_F,K)/ATM(ID)%XzVLTE(MNL,K)
		dL_RAT_dT(K,1)=L_STAR_RATIO(K,1)*
	1         (-1.5_LDP-HDKT*ATM(ID)%EDGEXzV_F(MNL_F)/T(K)
	1               -ATM(ID)%dlnXzVLTE_dlnT(MNL,K))/T(K)
	      END DO
	      ID_SAV=ID
	      EXIT
	    END IF
	  END DO
!
	  COMPUTE_NEW_CROSS=.TRUE.
	  CONT_FREQ=FL
!
! Determine which method will be used to compute continuum intensity.
! Present form is temporary measure for consistency with SAO.
!
	  IF(ALL_FREQ)THEN
	    THIS_FREQ_EXT=.TRUE.
	  ELSE
	    THIS_FREQ_EXT=.FALSE.
	  END IF
!
	  GLDGU(1)=GLOW/GUPDIE(ML)
	  EINA(1)=EINADIE(ML)
	  OSCIL(1)=EINA(1)*EMLIN/( GLDGU(1)*OPLIN*TWOHCSQ*(FL**2) )
!
	  DO I=1,ND
	    DION(I)=POPS(EQION,I)
	  END DO
!
! Compute the LTE population for upper autoionizing state. We multiply
! NUST by Occupation probability of the lower state to correct for the
! fact that some transitions effectively keep the atom ionized.
!
	  CALL LTEPOP(NUST,ED,DION,GUPDIE(ML),EDGEDIE(ML),T,
	1               GION,IONE,ND)
	  DO I=1,ND
	    NUST(I)=NUST(I)*LOW_OCC_PROB(I)
	  END DO
!
! Compute line opacity and emissivity.
!
	  T1=OSCIL(1)*OPLIN
	  T2=FL*EINA(1)*EMLIN
	  DO I=1,ND
	    CHIL(I)=T1*( POPS(NL,I)*L_STAR_RATIO(I,1)-GLDGU(1)*NUST(I) )
	    ETAL(I)=T2*NUST(I)
	  END DO
! 
!
	  IF(IMPURITY_CODE)THEN
!
! Obtain previously compute continuum opacities, and mean intensities.
!
	    INCLUDE 'GET_J_CHI.INC'
	  ELSE
!
! Compute continuum opacity and emissivity at the line frequency.
!
	     CALL COMP_OPAC(POPS,NU_EVAL_CONT,FQW,
	1                FL,CONT_FREQ,FREQ_INDX,NCF,
	1                SECTION,ND,NT,LST_DEPTH_ONLY)
!
! Solve for the continuous radiation field.
!
!	    INCLUDE 'COMP_JCONT_V4.INC'
            CALL COMP_J_BLANK(SECTION,EDDINGTON,FL,FREQ_INDX,FIRST_FREQ,LST_ITERATION,
	1                              MAXCH,LUER,LU_ES,LU_JCOMP,LU_EDD,ACCESS_F,
	1                              ND,NC,NP,NCF,NDEXT,NCEXT,NPEXT)
	  END IF
!
! SOURCE is used by SOBJBAR and in VARCONT. Note that SOURCE is corrupted
! (i.e. set to line source function) in CMFJBAR. Also note that SOURCEEXT
! has previously been computed (not for impurity species).
!
	  DO I=1,ND
	    SOURCE(I)=ZETA(I)+RJ(I)*THETA(I)
	  END DO
! 
!
! We define VC(I)=N* d(N* Z)/dN* and VB(I)=d(N* Z)/dNL.
!
	  T3=1.0_LDP/( TWOHCSQ*(FL**3) )
	  T2=T3/GLDGU(1)
	  DO I=1,ND
!
! edited 29-Oct-2026: same empty-upper-level guard as the
! ZNET_SIM accumulation. ETAL=T2*NUST underflows to 0 where the
! autoionizing state is empty; the net-bracket consumers all
! multiply ZNET by NUST or ETAL (both ~0 there), so bracket=1 is the
! physically consistent limit. Not flag-gated: the prior result
! was Inf/NaN. 04-Dec-2026: boundary widened from zero to the
! overflow boundary of the division, covering denormal ETAL
! (depth-14 Fe II rows, E07 4.04d).
!
	    IF(ETAL(I) .GT. RJ(I)*CHIL(I)/HUGE(1.0_LDP))THEN
	      ZNET(I)=1.0_LDP-RJ(I)*CHIL(I)/ETAL(I)
	    ELSE
	      ZNET(I)=1.0_LDP
	    END IF
	    VC(I)=(1.0_LDP+RJ(I)*T3)*NUST(I)
	    VB(I)=-RJ(I)*T2
	  END DO
!
! Evaluate contribution to statistical equilibrium equation, and
! and increment variation matrices.
! To convert cooling to ergs/cm**3/s, we use EDGEDIE(ML) and not FL for the
! electron cooling component since this is the energy spent in exciting the
! autoionizing state. Can show from statistical equilibrium equations.
! Note that EDGEDIE(ML) is negative.
!
	  T2=-1.256637E-09_LDP*EINA(1)*EMLIN*EDGEDIE(ML)
	  T3=EINA(1)*FL*EMLIN
!
	  DO K=1,ND
	    SE(ID)%STEQ(NL,K)=SE(ID)%STEQ(NL,K)+EINA(1)*NUST(K)*ZNET(K)
	    STEQ_T(K)=STEQ_T(K)-T3*NUST(K)*ZNET(K)
	    DIELUM(K)=DIELUM(K)+ETAL(K)*ZNET(K)
	    DIERECOM(K,INDXDIE(ML))=DIERECOM(K,INDXDIE(ML))+
	1          EINA(1)*NUST(K)*ZNET(K)
	    DIECOOL(K,INDXDIE(ML))=DIECOOL(K,INDXDIE(ML))+
	1          T2*NUST(K)*ZNET(K)
	  END DO
!
! KN_LUM_TRACE (29-Oct-2026, [KN_LUM_TRACE] default F): first
! non-finite STEQ_T entry. Suspects here: ETAL(K)=0 via NUST
! underflow (ZNET=1-RJ*CHIL/ETAL -> Inf, then NUST*ZNET=0*Inf) or
! a non-finite RJ from the formal solve.
!
	  IF(KN_LUM_TRACE .AND. .NOT. KN_LT_DONE)THEN
	    DO K=1,ND
	      IF(.NOT. (ABS(STEQ_T(K)) .LE. HUGE(1.0_LDP)))THEN
	        WRITE(LUER,'(A,I6,A,I4,5ES13.5)')
	1      '  KN_LUM_TRACE DIE: ML=',ML,' K=',K,
	2      NUST(K),ZNET(K),ETAL(K),CHIL(K),RJ(K)
	        KN_LT_DONE=.TRUE.
	        EXIT
	      END IF
	    END DO
	  END IF
!
! Update ionization balance equations if required.
!
	  MNUP=ATM(ID)%NXzV+1
	  DO K=1,ND
	    SE(ID)%STEQ(MNUP,K)=SE(ID)%STEQ(MNUP,K)-EINA(1)*NUST(K)*ZNET(K)
	  END DO
! 
!
! Update BA matrix - this section must be done even if we are
! performing a LAMBDA iteration. We define a LAMBDA iteration by assuming
! that the variation of J is zero.
!
	  IF(COMPUTE_BA)THEN
!
	    MNUP=ATM(ID)%NXzV+1
	    NUP=ATM(ID)%EQXzV+ATM(ID)%NXzV
	    NIV=SE(ID)%N_IV
	    DO K=1,ND
	      L=GET_DIAG(K)
	      SE(ID)%BA(MNL,MNL,L,K) =SE(ID)%BA(MNL,MNL,L,K)  +EINA(1)*VB(K)
	      SE(ID)%BA(MNL,MNUP,L,K)=SE(ID)%BA(MNL,MNUP,L,K) +EINA(1)*VC(K)/DION(K)
	      SE(ID)%BA(MNL,NIV-1,L,K)=SE(ID)%BA(MNL,NIV-1,L,K) +EINA(1)*VC(K)/ED(K)
	      SE(ID)%BA(MNL,NIV,L,K)  =SE(ID)%BA(MNL,NIV,L,K)   -
	1          EINA(1)*VC(K)*(1.5_LDP+HDKT*EDGEDIE(ML)/T(K))/T(K) +
	1          EINA(1)*VB(K)*POPS(NL,K)*dL_RAT_dT(K,1)/L_STAR_RATIO(K,1)
!
	      BA_T(NL,L,K) =BA_T(NL,L,K)-T3*VB(K)
	      BA_T(NUP,L,K) =BA_T(NUP,L,K)-T3*VC(K)/DION(K)
	      BA_T(NT-1,L,K)=BA_T(NT-1,L,K)-T3*VC(K)/ED(K)
	      BA_T(NT,L,K)  =BA_T(NT,L,K)+
	1                   T3*VC(K)*(1.5_LDP+HDKT*EDGEDIE(ML)/T(K))/T(K)
	    END DO
!
! Update ionization equation.
!
	    DO K=1,ND
	      L=GET_DIAG(K)
	      SE(ID)%BA(MNUP,MNL,L,K)  =SE(ID)%BA(MNUP,MNL,L,K)   - EINA(1)*VB(K)
	      SE(ID)%BA(MNUP,MNUP,L,K) =SE(ID)%BA(MNUP,MNUP,L,K)  - EINA(1)*VC(K)/DION(K)
	      SE(ID)%BA(MNUP,NIV-1,L,K)=SE(ID)%BA(MNUP,NIV-1,L,K) - EINA(1)*VC(K)/ED(K)
	      SE(ID)%BA(MNUP,NIV,L,K    )=SE(ID)%BA(MNUP,NIV,L,K) +
	1         EINA(1)*VC(K)*(1.5_LDP+HDKT*EDGEDIE(ML)/T(K))/T(K) -
	1         EINA(1)*VB(K)*POPS(NL,K)*dL_RAT_dT(K,1)/L_STAR_RATIO(K,1)
	    END DO
	  END IF
! 
!
! Allow for the variation of the continuous radiation field.
!
	  IF(COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION .AND.
	1                      .NOT. IMPURITY_CODE)THEN
!
	    DO I=1,ND
!
! edited 29-Oct-2026: BETAC is only used as
! NUST*BETAC and ETAL*BETAC below -- both vanish with ETAL, so 0 is
! the consistent limit where the upper state is empty. Avoids
! 0*Inf on the same empty-level restarts as the ZNET guards.
! 04-Dec-2026: boundary widened to cover denormal ETAL.
!
	      IF(ETAL(I) .GT. CHIL(I)/HUGE(1.0_LDP))THEN
	        BETAC(I)=CHIL(I)/ETAL(I)
	      ELSE
	        BETAC(I)=0.0_LDP
	      END IF
	    END DO
!
!	    INCLUDE 'VARCONT.INC'
            CALL DO_VAR_CONT(POPS,SECTION,EDDINGTON,
	1                  FL,CONT_FREQ,FREQ_INDX,FIRST_FREQ,TX_OFFSET,
	1                  ND,NC,NP,NUM_BNDS,DIAG_INDX,NT,NM,
	1                  NDEXT,NCEXT,NPEXT,MAX_SIM,NM_KI)
!
! Increment the large simultaneous perturbation matrix due to a variation
! in the continuum. This is only incremented if ZNET is not within 1% of
! 1.0, which indicates that the continuum term is important.
!
	    CALL TUNE(IONE,'DIECONTBA')
	    DO L=1,ND	  	  		  	!S.E. equation depth
	      T1=EINA(1)*NUST(L)*BETAC(L)
	      T2=ETAL(L)*BETAC(L)
	      DO K=BNDST(L),BNDEND(L)	  		!Variable depth.
	        LS=BND_TO_FULL(K,L)
   	        DO J=1,SE(ID)%N_IV	 	   		!Variable
	          JJ=SE(ID)%LNK_TO_F(J)
	          SE(ID)%BA(MNL,J,K,L)=SE(ID)%BA(MNL,J,K,L) - T1*VJ(JJ,K,L)
	          BA_T(JJ,K,L)=BA_T(JJ,K,L) + T2*VJ(JJ,K,L)
	        END DO
	      END DO
	    END DO
!
	    DO L=1,ND	  	  		  	!S.E. equation depth
	      T1=EINA(1)*NUST(L)*BETAC(L)
	      DO K=BNDST(L),BNDEND(L)	  		!Variable depth.
	        LS=BND_TO_FULL(K,L)
   	        DO J=1,NT	 	   		!Variable
	          JJ=SE(ID)%LNK_TO_F(J)
	          SE(ID)%BA(MNUP,J,K,L)=SE(ID)%BA(MNUP,J,K,L) + T1*VJ(JJ,K,L)
	        END DO
	      END DO
	    END DO
	    CALL TUNE(ITWO,'DIECONTBA')
	  END IF			!BA Matrix computed (compute_ba).
!
	  IF(LST_ITERATION .AND. WRITE_RATES)THEN
!
! Estimate the line EW using a Modified Sobolev approximation.
!
! We use TA as a temporary vector which indicates the origin
! of the line emission. Not required in this code as used only
! for display purposes. Variable after THK_CONT is true as we
! want to assume the line opacity is zero --- since dielectronic
! transition.
!
! edited 05-Nov-2026 (nonmono gap item 5): the
! dielectronic EW diagnostic must see the same unclamped velocity
! gradient the transfer solve used. SOB already passes
! SIGMA_TRUE; KNOP solves J on the unclamped gradient too, so the
! stock SIGMA (unclamped under KNOP, or a forced-monotone-cubic
! derivative after regridding) is inconsistent here. SIGMA_TRUE
! is always allocated (cmfgen.f) and filled by
! RECOMPUTE_SIGMA_TRUE under either flag.
!
	    IF(DO_NONMONO_SOB .OR. DO_NONMONO_KNOP)THEN
	      CALL SOBEW(SOURCE,CHI,CHI_SCAT,CHIL,ETAL,
	1              V,SIGMA_TRUE,R,P,AQW,HQW,TA,EW,CONT_INT,
	1              FL,DIF,DBB,IC,THK_CONT,L_TRUE,NC,NP,ND,METHOD)
	    ELSE
	      CALL SOBEW(SOURCE,CHI,CHI_SCAT,CHIL,ETAL,
	1              V,SIGMA,R,P,AQW,HQW,TA,EW,CONT_INT,
	1              FL,DIF,DBB,IC,THK_CONT,L_TRUE,NC,NP,ND,METHOD)
	    END IF
!
	    T1=LAMVACAIR(FL)			!Wavelength(Angstroms)
	    CALL EW_FORMAT(EW_STRING,DIENAME(ML),T1,CONT_INT,EW,L_TRUE)
	    L=ICHRLEN(EW_STRING)
	    WRITE(LU_NET,40002)EW_STRING(1:L)
	    WRITE(LU_DR,40002)EW_STRING(1:L)
	    WRITE(LU_EW,40005)EW_STRING(1:L)
	    WRITE(LU_HT,40002)EW_STRING(1:L)
	    WRITE(LU_NET,40009)GUPDIE(ML),FL,EINA(1)
	    WRITE(LU_DR,40009)GUPDIE(ML),FL,EINA(1)
	    WRITE(LU_HT,40009)GUPDIE(ML),FL,EINA(1)
	    WRITE(LU_NET,40003)( ZNET(I),I=1,ND )
	    WRITE(LU_DR,40003)(  ( ZNET(I)*NUST(I)*EINA(1) ),I=1,ND  )
	    WRITE(LU_HT,40003)(  ( ZNET(I)*ETAL(I) ),I=1,ND  )
40009	    FORMAT(1X,F5.0,2X,1P,2E12.4)
	    CLOSE(UNIT=LU_NET)
	    CALL GEN_ASCI_OPEN(LU_NET,'NETRATE','OLD','APPEND',' ',IZERO,IOS)
	  END IF
	END DO		!End of Dielectronic section [do ML]
                                !subsequent iterations.
! 
!***************************************************************************
!***************************************************************************
!
!                         CONTINUUM LOOP
!
!***************************************************************************
!***************************************************************************
!
	EDDINGTON=EDD_CONT
	IF(ACCURATE .OR. EDDINGTON)THEN
	  IF(COMPUTE_EDDFAC)THEN
	    WRITE(LU_EDD,REC=EDD_CONT_REC)ACCESS_F,NCF,NDEXT
	  ELSE
	    READ(LU_EDD,REC=EDD_CONT_REC)ACCESS_F
	  END IF
!
! Record the continuum-loop start cursor so the JFNK eval sweep can
! restore it: COMP_J_BLANK walks ACCESS_F to EOF and evals must start
! from the same first record as the real sweep.
!
	  JFNK_EDD_START_REC=ACCESS_F
	END IF
! edited 06-Nov-2026: label the EDDFACT cursor echo - the upstream
! list-directed write printed an unlabeled "T  15 T" line every
! iteration (print-hygiene fix, not flag-gated, no value change).
!
	IF(CONV_DIAG_LVL .GE. 2)
	1    CALL ILF_KVB(LUER,'  EDDFAC settings:',3,
	1   (/'EDDINGTON','ACCESS_F','COMPUTE_EDDFAC'/),
	2   (/ILF_VL(EDDINGTON),ILF_VI(ACCESS_F),
	3   ILF_VL(COMPUTE_EDDFAC)/))
!
! Decide whether to use an file with old J values to provide an initial
! estimate of J with incoherent electron scattering. The options
!
!             .NOT. RD_COHERENT_ES .AND. COHERENT_ES
!
! indicate that no ES_J_CONV file exists already.
! Note that TEXT and NDEXT contain T and ND when ACCURATE is FALSE.
!
	IF(USE_OLDJ_FOR_ES .AND. .NOT. RD_COHERENT_ES .AND. COHERENT_ES)THEN
	  COHERENT_ES=RD_COHERENT_ES
	  I=SIZE(VJ)
	  CALL COMP_J_CONV_V2(VJ,I,NU,TEXT,NDEXT,NCF,LUIN,'OLD_J_FILE',
	1           EDD_CONT_REC,L_FALSE,L_TRUE,LU_ES,'ES_J_CONV')
!
! Now open the file so it can be read in the CONTINUUM loop (read in
! COMP_JCONT).
!
	  OPEN(UNIT=LU_ES,FILE='ES_J_CONV',FORM='UNFORMATTED',
	1       ACCESS='DIRECT',STATUS='OLD',IOSTAT=IOS)
	    IF(IOS .NE. 0)THEN
	      WRITE(LUER,*)'Error opening ES_J_CONV'//
	1                    ' - will compute new J'
	      COHERENT_ES=.TRUE.
	    END IF
	END IF
!
! We ensure that LAST_LINE points to the first LINE that is going to
! be handled in the BLANKETING portion of the code.
!
	LAST_LINE=0			!Updated as each line is done
	DO WHILE(LAST_LINE .LT. N_LINE_FREQ .AND.
	1             VEC_TRANS_TYPE(LAST_LINE+1)(1:4) .NE. 'BLAN')
	        LAST_LINE=LAST_LINE+1
	END DO
	DO SIM_INDX=1,MAX_SIM
	  LINE_STORAGE_USED(SIM_INDX)=.FALSE.
	END DO
!
! Ensure none of the storage location for the variation of J with CHIL etc
! are being pointed at.
!
	DO SIM_INDX=1,MAX_SIM
	  LOW_POINTER(SIM_INDX)=0
	  UP_POINTER(SIM_INDX)=0
	END DO
!
	DO I=1,NM
	  VAR_IN_USE_CNT(I)=0
	  VAR_LEV_ID(I)=0
	  IMP_TRANS_VEC(I)=.FALSE.
	END DO
!
	NUM_OF_WEAK_LINES=0.0_LDP
	CONT_FREQ=0.0_LDP
!
!	DO I=1,ND
!	  IF(V(I) .LT. 1.0_LDP .AND. SIGMA(I) .LT. -1.0_LDP)THEN
!	    SIGMA(I)=0.0_LDP
!	  END IF
!	END DO
!
	ETA(1:ND)=1.0E-10_LDP; CHI(1:ND)=1.0E-10_LDP; ESEC(1:ND)=1.0E-11_LDP
	ETA_CONT(1:ND)=1.0E-10_LDP; CHI_CONT(1:ND)=1.0E-10_LDP
	ZETA(1:ND)=1.0E-10_LDP; THETA(1:ND)=0.1_LDP; CHI_SCAT(1:ND)=1.0E-10_LDP
	SOURCE(1:ND)=1.0E-10_LDP; ETA_NOSCAT(1:ND)=1.0E-10_LDP; CHI_NOSCAT(1:ND)=1.0E-10_LDP
!
! Enter loop for each continuum frequency.
!
	SUM_BA=0.0_LDP
	FL=NU(1)
	FLUSH(LUER)
	CALL TUNE(IONE,'MLCF')
	CALL TUNE(IONE,'10000')
	DO 10000 ML=1,NCF
	  FREQ_INDX=ML
	  FL=NU(ML)
! nu(k+1) for the KNOP compressing-branch frequency spacing (see above).
	  NU_NEXT_FREQ=NU(MIN(ML+1,NCF))
	  IF(ML .EQ. 1)THEN
	    FIRST_FREQ=.TRUE.
	  ELSE
	    FIRST_FREQ=.FALSE.
	  END IF
	  SECTION='CONTINUUM'
!
	  IF(NU_EVAL_CONT(ML) .NE. CONT_FREQ)THEN
	    COMPUTE_NEW_CROSS=.TRUE.
	    CONT_FREQ=NU_EVAL_CONT(ML)
	  ELSE
	    COMPUTE_NEW_CROSS=.FALSE.
	  END IF
	  FINAL_CONSTANT_CROSS=.TRUE.
	  IF(ML .EQ. NCF)THEN
	    FINAL_CONSTANT_CROSS=.TRUE.
	  ELSE
	    IF(NU_EVAL_CONT(ML+1) .EQ. CONT_FREQ)
	1                      FINAL_CONSTANT_CROSS=.FALSE.
	  END IF
!
! Compute quadrature weights for statistical equilibrium equations.
! TA is used as a work vector (dim ND)
!
	  CALL TUNE(IONE,'QUAD')
	  TMP_LOGICAL=FIXED_T .OR. LAMBDA_ITERATION
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(PHOT_ID)
!
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES .AND. COMPUTE_NEW_CROSS)THEN
	      DO J=1,ATM(ID)%N_XzV_PHOT
	       PHOT_ID=J
	       CALL QUAD_MULTI_V10(ATM(ID)%WSXzV(1,1,J), ATM(ID)%dWSXzVdT(1,1,J),
	1             ATM(ID)%WCRXzV(1,1,J),ATM(ID)%dWCRXzVdT(1,1,J),
	1             ATM(ID)%XzVLTE, ATM(ID)%dlnXzVLTE_dlnT, ATM(ID)%NXzV,
	1             ATM(ID)%XzVLTE_F_ON_S, ATM(ID)%EDGEXzV_F, ATM(ID)%NXzV_F,
	1             ATM(ID)%F_TO_S_XzV, CONT_FREQ,T,ND,
	1             COMPUTE_BA,TMP_LOGICAL,LST_ITERATION,
	1             ION_ID(ID), ATM(ID)%ZXzV, PHOT_ID, ID)
	      END DO
	    END IF
	  END DO
!$OMP END PARALLEL DO
	  CALL TUNE(ITWO,'QUAD')
!
!	  ID=1; L=71
!	  DO K=1,ATM(ID)%NXzV
!	   WRITE(314,'(ES16.8,I6,4ES14.4)')FL,K,ATM(ID)%WSXzV(K,L,1),ATM(ID)%dWSXzVdT(K,L,1),
!	1 ATM(ID)%WCRXzV(K,L,1),ATM(ID)%dWCRXzVdT(K,L,1)
!	  END DO
!
! 
!
	IF(XRAYS .AND. COMPUTE_NEW_CROSS)THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(T1)
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES .AND. ATM(ID+1)%XzV_PRES)THEN
	      T1=AT_NO(SPECIES_LNK(ID))+1-ATM(ID)%ZXzV		!Number of electrons
	      CALL QUAD_X_GEN_V5(AT_NO(SPECIES_LNK(ID)),T1,
	1           ATM(ID)%WSE_X_XzV,      ATM(ID)%WCR_X_XzV, CONT_FREQ,
	1           ATM(ID)%XzVLTE,         ATM(ID)%NXzV,
	1           ATM(ID)%XzVLTE_F_ON_S,  ATM(ID)%EDGEXzV_F,
	1           ATM(ID)%F_TO_S_XzV,     ATM(ID)%NXzV_F,
	1           ATM(ID+1)%EDGEXzV_F,    ATM(ID+1)%NXzV_F, ND)
	    END IF
	  END DO
!$OMP END PARALLEL DO
	END IF
!
! 
!
! Include lines
!
	CALL TUNE(IONE,'SET_LINE_OPAC')
        CALL SET_LINE_OPAC(POPS,NU,ML,LAST_LINE,N_LINE_FREQ,
	1         LST_DEPTH_ONLY,LUER,ND,NT,NCF,MAX_SIM)
	CALL TUNE(ITWO,'SET_LINE_OPAC')
!
	CALL INIT_LINE_OPAC_VAR_V2(LAST_LINE,LUER,ND,TX_OFFSET,MAX_SIM,NM)
!
! Determine which method will be used to compute continuum intensity.
!
	  IF(ACCURATE .AND. ALL_FREQ)THEN
	    THIS_FREQ_EXT=.TRUE.
	  ELSE IF( ACCURATE .AND. FL .GT. ACC_FREQ_END )THEN
	    THIS_FREQ_EXT=.TRUE.
	  ELSE
	    THIS_FREQ_EXT=.FALSE.
	  END IF
!
	  IF(IMPURITY_CODE)THEN
!
! Obtain previously compute continuum opacities, and mean intensities.
!
	    INCLUDE 'GET_J_CHI.INC'
	  ELSE
!
! Compute opacity and emissivity.
!
	    IF(USE_FIXED_J)THEN
	      IF(COMPUTE_NEW_CROSS)THEN
                T1=-HDKT*CONT_FREQ
                EMHNUKT_CONT(1:ND)=EXP(T1/T(1:ND))
                T1=-HDKT*FL
                EMHNUKT(1:ND)=EXP(T1/T(1:ND))
	      END IF
	    ELSE
	      CALL TUNE(IONE,'C_OPAC')
	      CALL COMP_OPAC(POPS,NU_EVAL_CONT,FQW,
	1                FL,CONT_FREQ,FREQ_INDX,NCF,
	1                SECTION,ND,NT,LST_DEPTH_ONlY)
	      CALL TUNE(ITWO,'C_OPAC')
	    END IF
!
! Since resonance zones included, we must add the line opacity and
! emissivity to the raw continuum values. We first save the pure continuum
! opacity and emissivity. These are used in carrying the variation of J from
! one frequency to the next.
!
	    CALL TUNE(IONE,'RS_ZONE')
	    DO SIM_INDX=1,MAX_SIM
	      IF(RESONANCE_ZONE(SIM_INDX))THEN
	        DO I=1,ND
	          CHI(I)=CHI(I)+CHIL_MAT(I,SIM_INDX)*LINE_PROF_SIM(I,SIM_INDX)
	          ETA(I)=ETA(I)+ETAL_MAT(I,SIM_INDX)*LINE_PROF_SIM(I,SIM_INDX)
	        END DO
	      END IF
	    END DO
	    CALL TUNE(ITWO,'RS_ZONE')
!
!	    DO I=1,ND
!	      IF(CHI(I)*R(I) .LT. 1.0D-04)THEN
!	         CHI(I)=CHI(I)-CHI_SCAT(I)
!	         CHI_SCAT(I)=1.0D-04/R(I)
!	         CHI(I)=CHI(I)+CHI_SCAT(I)
!	      END IF
!	    END DO
!
! CHECK for negative line opacities. NEG_OPAC_FAC is the factor we
! multiply the line opacities by so that the total opacity is positive.
! We do not distinguish between lines. Two different options are possible.
! The first, 'ESEC_CHK' was in use for years, and is probably the preferred
! option. The second, 'SRCE_CHK', was introduced to overcome problems in
! O Star models. In particular, in some models a negative optical depth
! could occur on some iteartions at depths where ABS(TAUL) was still very
! large (primraily in far IT transitions [e.g. H(9-8)].
!
	    AT_LEAST_ONE_NEG_OPAC=.FALSE.
	    NEG_OPACITY(1:ND)=.FALSE.
	    NEG_OPAC_FAC(1:ND)=1.0_LDP
	    IF(NEG_OPAC_OPTION .EQ. 'SRCE_CHK')THEN
	      DO I=1,ND
	        IF(CHI(I) .LT. CHI_CONT(I) .AND.
	1            CHI(I) .LT. 0.1_LDP*ETA(I)*CHI_NOSCAT(I)/ETA_CONT(I) )THEN
	          CHI(I)=0.1_LDP*ETA(I)*CHI_NOSCAT(I)/ETA_CONT(I)
	          NEG_OPACITY(I)=.TRUE.
	          NEG_OPAC_FAC(I)=0.0_LDP
	          AT_LEAST_ONE_NEG_OPAC=.TRUE.
	        ELSE IF(CHI(I) .LT. 0.1_LDP*CHI_SCAT(I))THEN
	          CHI(I)=0.1_LDP*CHI_SCAT(I)
	          NEG_OPACITY(I)=.TRUE.
	          NEG_OPAC_FAC(I)=0.0_LDP
	          AT_LEAST_ONE_NEG_OPAC=.TRUE.
	        END IF
	      END DO
	    ELSE IF(NEG_OPAC_OPTION .EQ. 'ESEC_CHK')THEN
	      DO I=1,ND
	        IF(CHI(I) .LT. 0.1_LDP*CHI_SCAT(I))THEN
	          T1=CHI(I)
	          CHI(I)=0.1_LDP*CHI_SCAT(I)
	          NEG_OPACITY(I)=.TRUE.
!	          NEG_OPAC_FAC(I)=(CHI(I)-CHI_CONT(I))/(T1-CHI_CONT(I))
	          NEG_OPAC_FAC(I)=0.0_LDP
	          AT_LEAST_ONE_NEG_OPAC=.TRUE.
	        END IF
	      END DO
	    END IF
!
! edited 18-Oct-2026: [KN_NO_GAIN; forced T under
! DO_NONMONO_KNOP since 08-Nov-2026 -- the flag only acts under
! KNOP, so non-KNOP runs are unchanged]. The NEG_OPAC floors
! above can leave CHI < CHI_SCAT,
! so the formal-solver source coefficient sum
! (CHI_SCAT+|GAM|/dLOG_NU)/(CHI+|GAM|/dLOG_NU) exceeds 1 and the
! cell amplifies photons (effective scattering albedo
! THETA=CHI_SCAT/CHI > 1). Under the lagged KNOP coupling the
! I_P/I_M_DEPTH_NEXT store recycles that gain into the next great
! iteration, so it compounds (~8.6x/iter in , all in
! the 18.6 um line region). Flooring CHI at CHI_SCAT caps every
! source coefficient sum at 1, making the lagged map non-expanding
! in the sup norm. NEG_OPACITY/NEG_OPAC_FAC are set exactly as
! the stock branch so the BA linearization sees the line opacity
! removed consistently. This also suppresses real maser
! amplification at these frequencies -- accepted, since the
! inversions sit on high-n Rydberg and intra-n far-IR levels
! (NEG_OPAC: HI n=9-18, OIV/OV/OSIX) overpopulated by the
! recombination cascade on transient iterates; at Ne~1E13-1E14
! those levels should be collisionally thermalised, so the
! inversion is an iterate artifact, not a physical maser.
!
	    IF(DO_NONMONO_KNOP .AND. KN_NO_GAIN)THEN
	      DO I=1,ND
	        IF(CHI(I) .LT. CHI_SCAT(I))THEN
	          T1=CHI_SCAT(I)/MAX(CHI(I),1.0E-30_LDP*CHI_SCAT(I))
	          IF(T1 .GT. KN_NOGAIN_RMAX)THEN
	            KN_NOGAIN_RMAX=T1; KN_NOGAIN_NU=FL
	          END IF
	          KN_NOGAIN_CNT=KN_NOGAIN_CNT+1
	          KN_NOGAIN_DMIN=MIN(KN_NOGAIN_DMIN,I)
	          KN_NOGAIN_DMAX=MAX(KN_NOGAIN_DMAX,I)
	          CHI(I)=CHI_SCAT(I)
	          NEG_OPACITY(I)=.TRUE.
	          NEG_OPAC_FAC(I)=0.0_LDP
	          AT_LEAST_ONE_NEG_OPAC=.TRUE.
	        END IF
	      END DO
	    END IF
!
	    IF(LST_ITERATION .AND. AT_LEAST_ONE_NEG_OPAC)THEN
	      WRITE(LU_NEG,'(A,1P,E14.6)')
	1         ' Neg opacity for transition for frequency ',FL
	      DO SIM_INDX=1,MAX_SIM
	        IF(RESONANCE_ZONE(SIM_INDX))THEN
	          WRITE(LU_NEG,'(1X,A)')TRANS_NAME_SIM(SIM_INDX)
	        END IF
	      END DO
	      J=0
	      K=0
	      DO I=1,ND
	       IF(NEG_OPACITY(I) .AND. K .EQ. 0)K=I
	       IF(NEG_OPACITY(I))J=I
	      END DO
	      WRITE(LU_NEG,'(A,2X,I3,5X,A,2XI3)')
	1        ' 1st depth',K,'Last depth',J
	    END IF
!
	    DO I=1,ND
	      ZETA(I)=ETA(I)/CHI(I)
	      THETA(I)=CHI_SCAT(I)/CHI(I)
	    END DO
!
	    IF(LST_ITERATION .AND. ML .NE. NCF)THEN
	      DO I=1,N_TAU_EDGE
	        IF(NU(ML) .GE. TAU_EDGE(I) .AND.
	1                       NU(ML+1) .LT. TAU_EDGE(I))THEN
	          T1=LOG(CHI_CONT(5)/CHI_CONT(1))/LOG(R(1)/R(5))
	          IF(I .EQ. 1)WRITE(LUER,'(A)')' '
	          WRITE(LUER,'(A,1P,E11.4,A,E10.3)')' Tau(Nu=',NU(ML),
	1            ') at outer boundary is:',CHI_CONT(1)*R(1)/MAX(T1-1.0D0,1.0D0)
	          IF(I .EQ. N_TAU_EDGE)WRITE(LUER,'(A)')' '
	        END IF
	      END DO
	    END IF
!
! Compute continuum intensity.
!
	    CALL TUNE(IONE,'COMP_J')
!	    INCLUDE 'COMP_JCONT_V4.INC'	
            CALL COMP_J_BLANK(SECTION,EDDINGTON,FL,FREQ_INDX,FIRST_FREQ,LST_ITERATION,
	1                              MAXCH,LUER,LU_ES,LU_JCOMP,LU_EDD,ACCESS_F,
	1                              ND,NC,NP,NCF,NDEXT,NCEXT,NPEXT)
	    CALL TUNE(ITWO,'COMP_J')
	    IF(JFNK_IN_EVAL .AND. JFNK_EVAL_BROKEN)EXIT
	  END IF
! 
!
! Increment the RADIATIVE EQUILIBRIUM equation due to radiation field at this
! frequency. The correction for non-coherent electron scattering allows
! for the fact that the electron-scattering emissivity is ESEC*RJ_ES, not
! ESEC*RJ.
!
! ETA_CONT includes all emissivity sources, including X-ray emission produced
! by mechanical or magnetic energy deposition. This should not be included
! in the radiatively equilibrium equation, hence we subtract out the
! emissivity due to mechanical processes. NB: ETA_NOSCAT does not include
! mechanical term.
!
	  DO K=1,ND
	    STEQ_T(K)=STEQ_T(K)+ FQW(ML)*(CHI_NOSCAT(K)*RJ(K) - ETA_NOSCAT(K))
	  END DO
	  IF(KN_LUM_TRACE .AND. .NOT. KN_LT_DONE)THEN
	    DO K=1,ND
	      IF(.NOT. (ABS(STEQ_T(K)) .LE. HUGE(1.0_LDP)))THEN
	        WRITE(LUER,'(A,I6,A,I4,5ES13.5)')
	1      '  KN_LUM_TRACE CONT: ML=',ML,' K=',K,
	2      FQW(ML),CHI_NOSCAT(K),RJ(K),ETA_NOSCAT(K),STEQ_T(K)
	        KN_LT_DONE=.TRUE.
	        EXIT
	      END IF
	    END DO
	  END IF
	  IF(.NOT. COHERENT_ES)THEN
	    STEQ_T(:)=STEQ_T(:)+FQW(ML)*ESEC(:)*(RJ(:)-RJ_ES(:))
	  END IF
	  IF(KN_LUM_TRACE .AND. .NOT. KN_LT_DONE)THEN
	    DO K=1,ND
	      IF(.NOT. (ABS(STEQ_T(K)) .LE. HUGE(1.0_LDP)))THEN
	        WRITE(LUER,'(A,I6,A,I4,4ES13.5)')
	1      '  KN_LUM_TRACE ES: ML=',ML,' K=',K,
	2      ESEC(K),RJ(K),RJ_ES(K),STEQ_T(K)
	        KN_LT_DONE=.TRUE.
	        EXIT
	      END IF
	    END DO
	  END IF
!
	  CALL COMP_VAR_JREC_V2(JREC,dJRECdT,JPHOT,JREC_CR,dJREC_CRdT,JPHOT_CR,BPHOT_CR,
	1       RJ,EMHNUKT,T,NU(ML),FQW(ML),TWOHCSQ,HDKT,ND,COMPUTE_NEW_CROSS)
!
! Increment the S.E. equations due to radiation field at this
! frequency.
!
! At the same time, we compute the quadrature weights associated with
! the intensity for each depth point and each equation. QFV must be zeroed
! before calling EVALSE_QWVJ. QFV is incremented - not set. Allows for
! bound-free processes to both the ground and excited states (necessary
! for CIII).
!
	IF(FINAL_CONSTANT_CROSS)THEN
	  DO ID=1,NION
	    IF(SE(ID)%XzV_PRES)THEN
	      SE(ID)%QFV_R(:,:)=0.0_LDP		!NT,ND
	      SE(ID)%QFV_P(:,:)=0.0_LDP
	      SE(ID)%QFV_R_EHB(:,:)=0.0_LDP		!NT,ND
	      SE(ID)%QFV_P_EHB(:,:)=0.0_LDP
	    END IF
	  END DO
	END IF
!
! Need to fix parallization issue with update of STEQ_T_ED inside EVALSE_QWVJ_V8
!
	IF(FINAL_CONSTANT_CROSS)THEN
	  CALL TUNE(IONE,'EVALSE')
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(ID_SAV)
	  DO ID=1,NUM_IONS-1
	    ID_SAV=ID
	    IF(ATM(ID)%XzV_PRES)THEN
	      DO J=1,ATM(ID)%N_XzV_PHOT
	        CALL EVALSE_QWVJ_V8(ID_SAV,
	1         ATM(ID)%WSXzV(1,1,J), ATM(ID)%WCRXzV(1,1,J),
	1         ATM(ID)%XzV, ATM(ID)%XzVLTE,
	1         ATM(ID)%NXzV, ATM(ID)%XzV_ION_LEV_ID(J),
	1         ATM(ID+1)%XzV, ATM(ID+1)%LOG_XzVLTE, ATM(ID+1)%NXzV,
	1         JREC,JPHOT,JREC_CR,JPHOT_CR,NT,ND)
	      END DO
	    END IF
	  END DO
!$OMP END PARALLEL DO
	  CALL TUNE(ITWO,'EVALSE')
	END IF
!
	CALL TUNE(IONE,'LOWT')
	CALL EVALSE_LOWT_V2(RJ,NU(ML),FQW(ML),COMPUTE_BA,NT,ND,FIRST_FREQ)
	CALL TUNE(ITWO,'LOWT')
!
! 
! Note that ATM(ID+2)%EQXzV is the ion equation. Since Auger ionization,
! 2 electrons are ejected.
!
	IF(XRAYS .AND. FINAL_CONSTANT_CROSS)THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(ID_SAV)
	  DO ID=1,NUM_IONS-1
	    ID_SAV=ID
	    IF(ATM(ID)%XzV_PRES .AND. ATM(ID+1)%XzV_PRES)THEN
	      CALL EVALSE_X_QWVJ_V4(ID_SAV,ATM(ID)%WSE_X_XzV,
	1          ATM(ID)%XzV,   ATM(ID)%XzVLTE,   ATM(ID)%NXzV,
	1          ATM(ID+1)%XzV, ATM(ID+1)%XzVLTE, ATM(ID+1)%NXzV, ATM(ID+2)%EQXzV,
	1          JREC,JPHOT,ND,NION)
	    END IF
	  END DO
!$OMP END PARALLEL DO
	END IF
!
! 
!
! Compute the recombination, photoionization and cooling rates.
!
	IF(LST_ITERATION .AND. FINAL_CONSTANT_CROSS)THEN ! .AND. .NOT. USE_FIXED_J)THEN
	  CALL TUNE(IONE,'PRRRCOOL')
!
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES)THEN
	      DO J=1,ATM(ID)%N_XzV_PHOT
	        CALL PRRR_SL_V6(
	1          ATM(ID)%APRXzV,        ATM(ID)%ARRXzV,
	1          ATM(ID)%BFCRXzV,      ATM(ID)%FFXzV,
	1          ATM(ID)%WSXzV(1,1,J), ATM(ID)%WCRXzV(1,1,J),
	1          ATM(ID)%XzV,          ATM(ID)%XzVLTE,
	1          ATM(ID)%NXzV,         ATM(ID)%ZXzV,
	1          ATM(ID+1)%XzV,        ATM(ID+1)%LOG_XzVLTE,
	1          ATM(ID+1)%NXzV, J,    ATM(ID)%XzV_ION_LEV_ID(J),
	1          ED,T,JREC,JPHOT,JREC_CR,JPHOT_CR,BPHOT_CR,
	1          FL,CONT_FREQ,ZERO_REC_COOL_ARRAYS,ND)
	      END DO
!	      IF(TRIM(ION_ID(ID)) .EQ. 'NI')THEN
!	        WRITE(184,'(3ES16.8,4ES14.4)')FL,CONT_FREQ,JREC(10),JPHOT(10),ATM(ID)%ARRXzV(1,10)
!	      END IF
	    END IF
!
	    IF(ATM(ID)%XzV_PRES .AND. ATM(ID+1)%XzV_PRES .AND. XRAYS)THEN
	      CALL X_RRR_COOL_V6(X_RECOM(1,ATM(ID)%INDX_XzV),
	1            X_COOL(1,ATM(ID)%INDX_XzV), ATM(ID)%WSE_X_XzV,
	1            ATM(ID)%WCR_X_XzV,
	1            ATM(ID)%XzV,        ATM(ID)%LOG_XzVLTE,     ATM(ID)%NXzV,
	1            ATM(ID+1)%XzV_F,    ATM(ID+1)%LOG_XzVLTE_F, ATM(ID+1)%NXzV_F,
	1            JREC,JPHOT,JREC_CR,JPHOT_CR,
	1            ZERO_REC_COOL_ARRAYS,ND,L_TRUE)
	    END IF
	  END DO
	  ZERO_REC_COOL_ARRAYS=.FALSE.
!
	CALL TUNE(ITWO,'PRRRCOOL')
	END IF 			!Only evaluate if last iteration.
!
	IF(LST_ITERATION .AND. .NOT. USE_FIXED_J)THEN
	  CALL PRRR_LOWT_V2(RJ,NU(ML),FQW(ML),ND,FIRST_FREQ)
	END IF
!
! 
!
! Update line net rates, and the S.E. Eq. IFF we have finished a line
! transition.
!
	CALL TUNE(IONE,'JBAR_SIM')
	DO SIM_INDX=1,MAX_SIM
	  IF(RESONANCE_ZONE(SIM_INDX))THEN
	    DO I=1,ND
!
! edited 29-Oct-2026: skip the bracket term where the line
! emissivity is exactly zero (upper level empty -- thin outer depths
! on restarts; trace: SIM=16, K=2, ML=1204). RJ*CHIL/0 = -Inf
! made ZNET_SIM infinite and the consumers' ETAL_MAT*ZNET_SIM then
! evaluated 0*(-Inf) = NaN, poisoning STEQ_T -> DEP_RAD_EQ ->
! RLUMST(ND). A resonance with no line material contributes nothing
! to the net bracket; LINE_QW_SUM and JBAR_SIM still take the weight
! since both are well defined at ETAL_MAT=0. Not flag-gated: the
! prior result was NaN, so no valid behaviour is altered.
! edited 04-Dec-2026: guard widened from ETAL_MAT=0 to the overflow
! boundary of the division itself: the bracket term is skipped when
! RJ*CHIL_MAT/ETAL_MAT would exceed HUGE, covering denormal
! emissivity (depth-14 Fe II, E07 4.04d). Below the boundary the
! accumulated bracket stays representable and ETAL_MAT*ZNET later
! recovers the finite rate.
!
	      IF(ETAL_MAT(I,SIM_INDX) .GT.
	1          RJ(I)*CHIL_MAT(I,SIM_INDX)/HUGE(1.0_LDP))
	1      ZNET_SIM(I,SIM_INDX)=ZNET_SIM(I,SIM_INDX) + LINE_QW_SIM(I,SIM_INDX)*
	2          (1.0_LDP-RJ(I)*CHIL_MAT(I,SIM_INDX)/ETAL_MAT(I,SIM_INDX))
	      JBAR_SIM(I,SIM_INDX)=JBAR_SIM(I,SIM_INDX) + LINE_QW_SIM(I,SIM_INDX)*RJ(I)
	      LINE_QW_SUM(I,SIM_INDX)=LINE_QW_SUM(I,SIM_INDX) + LINE_QW_SIM(I,SIM_INDX)
	    END DO
	  END IF
	END DO
	CALL TUNE(ITWO,'JBAR_SIM')
!
! Update the S.E. Eq. IFF we have finished a line transition (i.e. are at
! the final point of the resonance zone.)
!
! NB: The line term in the RE equations is not needed since it is included
! directly with continuum integration.
!
	DO SIM_INDX=1,MAX_SIM
	  IF( END_RES_ZONE(SIM_INDX) )THEN
            T1=FL_SIM(SIM_INDX)*EMLIN
	    NL=SIM_NL(SIM_INDX)
	    NUP=SIM_NUP(SIM_INDX)
	    I=SIM_LINE_POINTER(SIM_INDX)
	    ID=VEC_ID(I)
	    MNL_F=VEC_MNL_F(I);     MNL=ATM(ID)%F_TO_S_XzV(MNL_F)
	    MNUP_F=VEC_MNUP_F(I);   MNUP=ATM(ID)%F_TO_S_XzV(MNUP_F)
	    SCL_FAC=1.0_LDP
	    IF(SCL_LINE_COOL_RATES)THEN
	      SCL_FAC=(AVE_ENERGY(NL)-AVE_ENERGY(NUP))/FL_SIM(SIM_INDX)
	      IF(ABS(SCL_FAC-1.0_LDP) .GT. SCL_LINE_HT_FAC)SCL_FAC=1.0_LDP
	    END IF
	    DO K=1,ND					!Equation depth
	      T4=SCL_FAC
	      IF(POP_ATOM(K) .GE. SCL_LINE_DENSITY_LIMIT)T4=1.0_LDP
	      T2=EINA(SIM_INDX)*ATM(ID)%XzV_F(MNUP_F,K)*ZNET_SIM(K,SIM_INDX)
	      T3=T4*ETAL_MAT(K,SIM_INDX)*ZNET_SIM(K,SIM_INDX)
	      SE(ID)%STEQ(MNUP,K)=SE(ID)%STEQ(MNUP,K) - T2
	      SE(ID)%STEQ(MNL,K) =SE(ID)%STEQ(MNL,K) + T2
	      STEQ_T(K)=STEQ_T(K) - T3
	    END DO
	    IF(KN_LUM_TRACE .AND. .NOT. KN_LT_DONE)THEN
	      DO K=1,ND
	        IF(.NOT. (ABS(STEQ_T(K)) .LE. HUGE(1.0_LDP)))THEN
	          WRITE(LUER,'(A,I6,A,I4,A,I6,3ES13.5)')
	1        '  KN_LUM_TRACE LINE: SIM=',SIM_INDX,' K=',K,' ML=',ML,
	2        ETAL_MAT(K,SIM_INDX),ZNET_SIM(K,SIM_INDX),STEQ_T(K)
	          KN_LT_DONE=.TRUE.
	          EXIT
	        END IF
	      END DO
	    END IF
	    T2=EINA(SIM_INDX)*ATM(ID)%XzV_F(MNUP_F,5)*ZNET_SIM(5,SIM_INDX)
	  END IF
	END DO
!
! 
!
! Allow for the variation of the continuous radiation field.
!
	  IF(COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION .AND.
	1                     .NOT. IMPURITY_CODE)THEN
!
! Solve for the perturbations to J in terms of the perturbations
! to CHI and ETA.
!
	    CALL TUNE(IONE,'C_VARCONT')
!	      INCLUDE 'VARCONT.INC'
              CALL DO_VAR_CONT(POPS,SECTION,EDDINGTON,
	1                    FL,CONT_FREQ,FREQ_INDX,FIRST_FREQ,TX_OFFSET,
	1                    ND,NC,NP,NUM_BNDS,DIAG_INDX,NT,NM,
	1                    NDEXT,NCEXT,NPEXT,MAX_SIM,NM_KI)
	    CALL TUNE(ITWO,'C_VARCONT')
!
! NB: VJ, VCHI, and VETA must not be modified until we have updated the
!     BA array.
!
	  END IF
!
! 
	  IF(USE_ELEC_HEAT_BAL .AND. COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION)THEN
	    CALL BA_EHB_BF_UPDATE_V1(VJ,ETA,CHI,POPS,RJ,
	1              FL,FQW(ML),COMPUTE_NEW_CROSS,FINAL_CONSTANT_CROSS,DO_SRCE_VAR_ONLY,
	1              NION,NT,NUM_BNDS,ND,IONE,ND)
	  END IF
!
! Modify the BA matrix for terms in the statistical equilibrium
! equations which are multiplied by RJ. NB. This is not for the
! variation of RJ - rather the multiplying factors. This section
! must be done for a LAMBDA iteration.
!
	CALL UPDATE_BA_FOR_LINE(FL,FQW(ML),FREQ_INDX,
	1              POPS,JREC,dJRECdT,JPHOT,
	1              ND,NT,NUM_BNDS,NION,DIAG_INDX,
	1              TX_OFFSET,MAX_SIM,NM,NCF,NLF,
	1              LUER,FINAL_CONSTANT_CROSS,LST_ITERATION)
!
! 
!
! Free up LINE storage locations. Removal is done in 3 ways, but only 2 here.
! Recall that frequencies are ordered from highest to lowest, and that we
! integrate from blue to red.
!
! 1. Lines interact over at most 2Vinf from last point of resonance zone. Thus
!      when the current frequency is 2Vinf (converted to frequency units)
!      lower than the last frequency in the lines resonance zone it can safely
!      be removed.
!
! 2. Line is removed when the current frequency is lower by EXT_LINE_VAR*VINF
!      (converted to frequency units) than the last frequency in the resonance
!       zone. This is a control parameter, and may be used to speed up the code.
!       NB: EXT_LINE_VAR >= 0. Due to strong line overlap, it was found that
!       this method of line removal can cause issues when Vinf ~ 0 (e.g., in a
!       plane-parallel model). We thus put in a restriction of 300 km/s.
!
! 3. To make way for another line. This is only done when necessary, and is
!      done elsewhere. Only requirement is that the current frequency
!      is lower that the last frequency of the resonance zone.
!
	CALL TUNE(IONE,'CHK_L_FIN')
        T2=MAX(V(1),600.0_LDP)
        IF(DO_NONMONO_SOB .OR. DO_NONMONO_KNOP)T2=MAX(VINF,600.0_LDP)
        T1=1.0_LDP-EXT_LINE_VAR*T2/2.998E+05_LDP
	DO SIM_INDX=1,MAX_SIM
	  IF(LINE_STORAGE_USED(SIM_INDX))THEN
!
! Check whether need storage location for net rate etc. We keep the storage
! until the line levels are removed the line variation setcion.
!
	    L=SIM_LINE_POINTER(SIM_INDX)
	    IF(NU(ML) .LT. NU(LINE_END_INDX_IN_NU(L))*T1)THEN
	      SIM_LINE_POINTER(SIM_INDX)=0
              LINE_STORAGE_USED(SIM_INDX)=.FALSE.
	      LINE_LOC(L)=0
	    END IF
!
! Zero variation storage, if in use, and the storage location is not also
! being used by some other line.
!
	    IF(COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION .AND.
	1        NU(ML) .LT. NU(LINE_END_INDX_IN_NU(L))*T1 .AND.
	1                                 .NOT. WEAK_LINE(SIM_INDX))THEN
	      NL=LOW_POINTER(SIM_INDX)
	      VAR_IN_USE_CNT(NL)=VAR_IN_USE_CNT(NL)-1
	      IF(VAR_IN_USE_CNT(NL) .EQ. 0)THEN
!$OMP PARALLEL WORKSHARE
	        TX(:,:,NL)=0.0_LDP	!ND,ND,NM
	        TVX(:,:,NL)=0.0_LDP	!ND-1,ND,NM
	        dZ(NL,:,:,:)=0.0_LDP	!NM,NUM_BNDS,ND,MAX_SIM
	        VAR_LEV_ID(NL)=0
!$OMP END PARALLEL WORKSHARE
	      END IF
	      LOW_POINTER(SIM_INDX)=0
!
	      NUP=UP_POINTER(SIM_INDX)
	      VAR_IN_USE_CNT(NUP)=VAR_IN_USE_CNT(NUP)-1
	      IF(VAR_IN_USE_CNT(NUP) .EQ. 0)THEN
!$OMP PARALLEL WORKSHARE
	        TX(:,:,NUP)=0.0_LDP	!ND,ND,NM
	        TVX(:,:,NUP)=0.0_LDP	!ND-1,ND,NM
	        dZ(NUP,:,:,:)=0.0_LDP	!NM,NUM_BNDS,ND,MAX_SIM
	        VAR_LEV_ID(NUP)=0
!$OMP END PARALLEL WORKSHARE
	      END IF
	      UP_POINTER(SIM_INDX)=0
	    END IF			!Outside region of influence by line?
	  END IF			!Line is in use.
	END DO				!Loop over line
	CALL TUNE(ITWO,'CHK_L_FIN')
!
! 
!
	CALL TWO_PHOT_RATE(T,RJ,FL,FQW(ML),ND,NT)
!
! 
!
! Compute flux distribution and luminosity (in L(sun)) of star. NB: For
! NORDFLUX we always assume coherent scattering.
!
!
	CALL TUNE(IONE,'FLUX_DIST')
	IF(THIS_FREQ_EXT .AND. .NOT. CONT_VEL)THEN
!
! Since ETAEXT is not required any more, it will be used
! flux.
!
	  S1=(ETA(1)+RJ(1)*CHI_SCAT(1))/CHI(1)
	  CALL MULTVEC(SOURCEEXT,ZETAEXT,THETAEXT,RJEXT,NDEXT)
	  CALL NORDFLUX(TA,TB,TC,XM,DTAU,REXT,Z,PEXT,
	1               SOURCEEXT,CHIEXT,dCHIdR,HQWEXT,ETAEXT,
	1               S1,THK_CONT,DIF,DBB,IC,NCEXT,NDEXT,NPEXT,METHOD)
	  CALL UNGRID(SOB,ND,ETAEXT,NDEXT,POS_IN_NEW_GRID)
	  SOB(2)=ETAEXT(2)				!Special case
!
! Compute observed flux in Janskys for an object at 1 kpc .
!	(const=dex(23)*2*pi*dex(20)/(3.0856dex(21))**2 )
!
	  N_OBS=NCF
	  OBS_FREQ(ML)=FL
	  OBS_FLUX(ML)=6.599341_LDP*SOB(1)*2.0_LDP		!2 DUE TO 0.5U
	ELSE IF(CONT_VEL)THEN
!
! TA is a work vector. TB initially used for extended SOB.
!
	   IF(ACCURATE)THEN
	     CALL REGRID_H(TB,REXT,RSQHNU,HFLUX_AT_OB,HFLUX_AT_IB,NDEXT,TA)
	     DO I=1,ND
	       SOB(I)=TB(POS_IN_NEW_GRID(I))
	     END DO
	   ELSE
	     CALL REGRID_H(SOB,R,RSQHNU,HFLUX_AT_OB,HFLUX_AT_IB,ND,TA)
	   END IF
	   IF(PLANE_PARALLEL .OR. PLANE_PARALLEL_NO_V)THEN
	     SOB(1)=HFLUX_AT_OB; SOB(ND)=HFLUX_AT_IB
	     SOB(1:ND)=SOB(1:ND)*R(ND)*R(ND)
	   END IF
!
! COMP_OBS_V2 keeps SAVE'd state (OBS_INDX, NU_STORE cursor), so a
! trial IPLUS during a JFNK eval sweep would write a trial entry into
! OBS_FLUX and corrupt the storage/interpolation state the production
! pass relies on.  Skip the call under JFNK_IN_EVAL; the production
! sweep always has JFNK_IN_EVAL=F so behaviour there is unchanged.
!
	   IF(.NOT. JFNK_IN_EVAL)
	1   CALL COMP_OBS_V2(IPLUS,FL,
	1           IPLUS_STORE,NU_STORE,NST_CMF,
	1           MU_AT_RMAX,HQW_AT_RMAX,OBS_FREQ,OBS_FLUX,N_OBS,
	1           V_AT_RMAX,RMAX_OBS,'IPLUS','LIN_INT',DO_FULL_REL_OBS,
	1           FIRST_OBS_COMP,NP_OBS)
!
	ELSE
	  S1=(ETA(1)+RJ(1)*CHI_SCAT(1))/CHI(1)
	  CALL MULTVEC(SOURCE,ZETA,THETA,RJ,ND)
	  CALL NORDFLUX(TA,TB,TC,XM,DTAU,R,Z,P,SOURCE,CHI,THETA,HQW,SOB,
	1               S1,THK_CONT,DIF,DBB,IC,NC,ND,NP,METHOD)
!
! Compute observed flux in Janskys for an object at 1 kpc .
!	(const=dex(23)*2*pi*dex(20)/(3.0856dex(21))**2 )
!
	  N_OBS=NCF
	  OBS_FREQ(ML)=FL
	  OBS_FLUX(ML)=6.599341_LDP*SOB(1)*2.0_LDP		!2 DUE TO 0.5U
	END IF
!
	IF(PLANE_PARALLEL .OR. PLANE_PARALLEL_NO_V)THEN
	  H_MOM(1:ND)=SOB(1:ND)/R(ND)/R(ND)
	ELSE
	  H_MOM(1:ND)=SOB(1:ND)/R(1:ND)/R(1:ND)
	END IF
!
! Evaluate (CMF) observd X-ray luminosities.
!
	  IF(ML .EQ. 1)THEN
	    OBS_XRAY_LUM_0P1=0.0_LDP
	    OBS_XRAY_LUM_1keV=0.0_LDP
	  END IF
	  T3=4.1274E-12_LDP
	  IF(NU(ML) .GT. 241.7988_LDP)OBS_XRAY_LUM_1keV=OBS_XRAY_LUM_1keV+T3*FQW(ML)*SOB(1)
	  IF(NU(ML) .GT. 24.17988_LDP)OBS_XRAY_LUM_0P1=OBS_XRAY_LUM_0P1+T3*FQW(ML)*SOB(1)
!
! Compute the luminosity, the FLUX mean opacity, and the ROSSELAND
! mean opacities.
!
	IF(ML .EQ. 1)THEN		!Need to move to main loop imit.
	  DO I=1,ND
	    RLUMST(I)=0.0_LDP
	    J_INT(I)=0.0_LDP
	    H_INT(I)=0.0_LDP
	    DJDt_TERM(I)=0.0_LDP
	    DJDt_FLUX(I)=0.0_LDP
	    K_INT(I)=0.0_LDP
	    FLUX_MEAN(I)=0.0_LDP
	    ROSS_MEAN(I)=0.0_LDP
	    PLANCK_MEAN(I)=0.0_LDP
	    ABS_MEAN(I)=0.0_LDP
	    INT_dBdT(I)=0.0_LDP
	  END DO
	END IF
	T1=TWOHCSQ*HDKT*FQW(ML)*(NU(ML)**4)
	T3=TWOHCSQ*FQW(ML)*(NU(ML)**3)
	DO I=1,ND		              !(4*PI)**2*Dex(+20)/L(sun)
	  T2=SOB(I)*FQW(ML)*4.1274E-12_LDP
!
! edited 29-Oct-2026: temporary NaN localization. The
!  restart dies on non-finite RLUMST(ND); print
! the first few (frequency,depth) pairs whose flux went non-finite
! plus the local J/CHI/T context, capped to keep OUTGEN readable.
!
	  IF(.NOT. (T2 .LE. HUGE(1.0_LDP)) .AND.
	1     RLUMST_NAN_CNT .LT. 40)THEN
	    RLUMST_NAN_CNT=RLUMST_NAN_CNT+1
	    WRITE(LUER,'(A,I6,A,ES14.6,A,I4,A,4ES12.4)')
	1   '  RLUMST NaN: ML=',ML,' FL=',FL,' I=',I,
	2   ' SOB,RJ,CHI,T=',SOB(I),RJ(I),CHI(I),T(I)
	  END IF
	  RLUMST(I)=RLUMST(I)+T2
	  J_INT(I)=J_INT(I)+RJ(I)*FQW(ML)*4.1274E-12_LDP
	  H_INT(I)=H_INT(I)+H_MOM(I)*FQW(ML)*4.1274E-12_LDP
	  K_INT(I)=K_INT(I)+K_MOM(I)*FQW(ML)*4.1274E-12_LDP
	  DJDt_FLUX(I)=DJDt_FLUX(I)+DJDt_TERM(I)*FQW(ML)*4.1274E-12_LDP
	  FLUX_MEAN(I)=FLUX_MEAN(I)+T2*CHI(I)
	  ABS_MEAN(I)=ABS_MEAN(I)+4.1274E-12_LDP*FQW(ML)*(CHI(I)-CHI_SCAT(I))*RJ(I)
	  T4=1.0_LDP-EMHNUKT(I)
	  IF(HDKT*FL/T(I) .LT. 1.0E-4_LDP)
	1    T4=(HDKT*FL/T(I))*(1.0_LDP-0.5_LDP*(HDKT*FL/T(I))*
	2        (1.0_LDP-(HDKT*FL/T(I))/3.0_LDP))
	  T2=T1*EMHNUKT(I)/(  ( T4*T(I) )**2  )
	  INT_dBdT(I)=INT_dBdT(I)+T2
	  ROSS_MEAN(I)=ROSS_MEAN(I)+T2/MAX(CHI(I),1.0E-30_LDP)
!	  PLANCK_MEAN(I)=PLANCK_MEAN(I)+T3*CHI_NOSCAT(I)*EMHNUKT(I)/(1.0D0-EMHNUKT(I))
	  PLANCK_MEAN(I)=PLANCK_MEAN(I)+T3*(CHI(I)-CHI_SCAT(I))*EMHNUKT(I)/T4
	END DO
	T1=SPEED_OF_LIGHT()*1.0E-05_LDP
	DO J=1,N_FLUX_MEAN_BANDS
	  IF(0.01_LDP*T1/FL .LT. LAM_FLUX_MEAN_BAND_END(J))THEN
	     BAND_FLUX_MEAN(1:ND,J)=FLUX_MEAN(1:ND)
	     BAND_FLUX(1:ND,J)=RLUMST(1:ND)
	     EXIT
	  END IF
	END DO
	CALL TUNE(ITWO,'FLUX_DIST')
!
! The current opacities and emissivities are stored for the variation of the
! radiation field at the next frequency.
!
	DO I=1,ND
	  CHI_PREV(I)=CHI_CONT(I)
	  CHI_NOSCAT_PREV(I)=CHI_NOSCAT(I)
	  CHI_SCAT_PREV(I)=CHI_SCAT(I)
	  ETA_PREV(I)=ETA_CONT(I)
	END DO
!
	IF(LST_ITERATION .AND. WRITE_RATES)THEN
	  DO SIM_INDX=1,MAX_SIM
	    IF(END_RES_ZONE(SIM_INDX))THEN
	      LS=SIM_LINE_POINTER(SIM_INDX)
	      WRITE(LU_NET,'(/,1X,I6,2X,A,2X,F10.6,4(2X,I6))')
	1         LS,TRANS_NAME_SIM(SIM_INDX),VEC_FREQ(LS),
	1            VEC_NL(LS),VEC_NUP(LS),VEC_MNL_F(LS),VEC_MNUP_F(LS)
	      WRITE(LU_DR,'(/,1X,I6,2X,A,2X,F10.6,4(2X,I6))')
	1         LS,TRANS_NAME_SIM(SIM_INDX),VEC_FREQ(LS),
	1            VEC_NL(LS),VEC_NUP(LS),VEC_MNL_F(LS),VEC_MNUP_F(LS)
	      T3=(AVE_ENERGY(SIM_NL(SIM_INDX))-
	1            AVE_ENERGY(SIM_NUP(SIM_INDX)))/VEC_FREQ(LS)
	      WRITE(LU_HT,'(/,1X,I8,2X,A,2X,F10.6,2X,I6,2X,I6,ES14.5)')
	1         LS,TRANS_NAME_SIM(SIM_INDX),VEC_FREQ(LS),
	1            VEC_NL(LS),VEC_NUP(LS),T3
	      WRITE(LU_NET,'(1P,5E14.6)')(ZNET_SIM(I,SIM_INDX),I=1,ND)
	      WRITE(LU_DR,40003)((ZNET_SIM(I,SIM_INDX)*
	1                        POPS(SIM_NUP(SIM_INDX),I)*U_STAR_RATIO(I,SIM_INDX)*
	1                        EINA(SIM_INDX)),I=1,ND)
	      IF(SCL_LINE_COOL_RATES .OR. SCL_SL_LINE_OPAC)THEN
	        SCL_FAC=(AVE_ENERGY(SIM_NL(SIM_INDX))-
	1            AVE_ENERGY(SIM_NUP(SIM_INDX)))/VEC_FREQ(LS)
	        IF(ABS(SCL_FAC-1.0_LDP) .GT. SCL_LINE_HT_FAC)SCL_FAC=1.0_LDP
	      ELSE
	        SCL_FAC=1.0_LDP
	      END IF
	      T3=SCL_FAC; IF(SCL_SL_LINE_OPAC)T3=1.0_LDP
	      WRITE(LU_HT,'(1X,1P,5E12.4)')(T3*ZNET_SIM(I,SIM_INDX)*ETAL_MAT(I,SIM_INDX), I=1,ND)
!
! As these are used only for diagnostic purposes, we scale them independent of
! the density.
!
	      T3=SCL_FAC
	      IF(SCL_LINE_COOL_RATES)THEN
	        DO K=1,ND
	          T2=ETAL_MAT(K,SIM_INDX)*ZNET_SIM(K,SIM_INDX)
	          STEQ_T_SCL(K)=STEQ_T_SCL(K) - T2*T3
	          STEQ_T_NO_SCL(K)=STEQ_T_NO_SCL(K) - T2
	        END DO
	      ELSE
	        DO K=1,ND
	          T2=ETAL_MAT(K,SIM_INDX)*ZNET_SIM(K,SIM_INDX)
	          STEQ_T_SCL(K)=STEQ_T_SCL(K) - T2
	          STEQ_T_NO_SCL(K)=STEQ_T_NO_SCL(K) - T2/T3
	        END DO
	      END IF
	      WRITE(LU_HT,'(/,(1X,1P,5E12.4))')(STEQ_T_SCL(I), I=1,ND)
	      WRITE(LU_HT,'(/,(1X,1P,5E12.4))')(STEQ_T_NO_SCL(I), I=1,ND)
	    END IF
	  END DO
	END IF
!
! Needs revising.
!
!
	IF( .NOT. USE_FIXED_J .AND. (USE_ELEC_HEAT_BAL .OR. COMP_STEQ_T_EHB) )THEN
	  CALL TUNE(IONE,'FF_EB_COR')
	  IF(ML .EQ. 1)WRITE(6,*)'Free-free correction may need revising'
	  CALL  COMP_FREE_FREE_V2(CHI,ETA,VCHI,VETA,CONT_FREQ,FL,
	1           FIRST_FREQ,USE_ELEC_HEAT_BAL,COMPUTE_BA,ND,NT)
	  T1=1.0E-10_LDP*16.0_LDP*ATAN(1.0_LDP)*FQW(ML)
	  DO I=1,ND
	    STEQ_T_EHB(I)=STEQ_T_EHB(I)+T1*(CHI(I)*RJ(I)-ETA(I))
	  END DO
	  CALL TUNE(ITWO,'FF_EB_COR')
	  IF(ML .EQ. NCF .AND. LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	    CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After free-free','&',L_TRUE,LU_T_EHB)
	  END IF
	END IF
!
	IF(.NOT. USE_FIXED_J .AND. USE_ELEC_HEAT_BAL .AND. COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION)THEN
	  CALL BA_EHB_FF_UPDATE_V1(VJ,VCHI,VETA,
	1              ETA,CHI,T,POPS,RJ,
	1              FQW(ML),COMPUTE_NEW_CROSS,FINAL_CONSTANT_CROSS,DO_SRCE_VAR_ONLY,
	1              NION,NT,NUM_BNDS,ND,IONE,ND)
!
	  TB(1:ND)=BA_T_PAR_EHB(NT,1:ND)
	  DO ID=1,NUM_IONS
	    ID_SAV=ID
	    IF(ATM(ID)%XzV_PRES .AND. FINAL_CONSTANT_CROSS)THEN
	      DO J=1,ATM(ID)%N_XzV_PHOT
	        CALL VEHB_BYJ_V1(ID_SAV,
	1             ATM(ID)%WSXzV(1,1,J), ATM(ID)%dWSXzVdT(1,1,J),
	1             ATM(ID)%WCRXzV(1,1,J), ATM(ID)%dWCRXzVdT(1,1,J),
	1             ATM(ID)%XzV, ATM(ID)%XzVLTE, ATM(ID)%dlnXzVLTE_dlnT,
	1             ATM(ID)%NXzV,ATM(ID)%EQXzV,
	1             ATM(ID+1)%XzV, ATM(ID+1)%LOG_XzVLTE,
	1             ATM(ID+1)%dlnXzVLTE_dlnT, ATM(ID+1)%NXzV,
	1             ATM(ID)%XzV_ION_LEV_ID(J),ED,T,
	1             JREC,dJRECdt,JPHOT,
	1             JREC_CR,dJREC_CRdt,JPHOT_CR,
	1             FIXED_T,ND,IONE,ND,NT)
	     END DO
	   END IF
	  END DO
!
	  IF( MOD(FREQ_INDX,N_PAR) .EQ. 0 .OR. FREQ_INDX .EQ. NCF )THEN
	    BA_T_EHB(:,DIAG_INDX,:)=BA_T_EHB(:,DIAG_INDX,:)+BA_T_PAR_EHB
	    BA_T_PAR_EHB=0.0_LDP
	  END IF
!	  WRITE(294,'(I5,6ES14.4)')ML,BA_T_EHB(1:3,DIAG_INDX,75),BA_T_EHB(NT-2:NT,DIAG_INDX,75)
!	  WRITE(295,'(I5,6ES14.4)')ML,BA_T_PAR_EHB(1:3,75),BA_T_PAR_EHB(NT-2:NT,75)
!	  FLUSH(UNIT=294); FLUSH(UNIT=295)
	END IF
!
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  T1=FQW(ML)*(CHI_NOSCAT(DPTH_INDX)*RJ(DPTH_INDX) - ETA_NOSCAT(DPTH_INDX))
	  IF(MOD(FREQ_INDX,N_PAR) .EQ. 0)THEN
	    WRITE(199,'(I10,12ES18.8)')ML,FL,STEQ_T(DPTH_INDX),T1,FQW(ML)*ETA_NOSCAT(DPTH_INDX),
	1                           STEQ_T_SCL(DPTH_INDX),STEQ_T_NO_SCL(DPTH_INDX),
	1                           BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),BA_T(NT,DIAG_INDX,DPTH_INDX)
	  ELSE
	    WRITE(199,'(I10,12ES18.8)')ML,FL,STEQ_T(DPTH_INDX),T1,FQW(ML)*ETA_NOSCAT(DPTH_INDX),
	1                           STEQ_T_SCL(DPTH_INDX),STEQ_T_NO_SCL(DPTH_INDX),
	1                           BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX)+BA_T_PAR(VAR_INDX,DPTH_INDX),
	1                           BA_T(NT,DIAG_INDX,DPTH_INDX)+BA_T_PAR(NT,DPTH_INDX)
	  END IF
	END IF
!
10000	CONTINUE
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'End cont loop'
	  CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After continuum loop','&',L_TRUE,LU_T_EHB)
	END IF
	CALL TUNE(ITWO,'10000')
!
! Knop Paper-II per-ray refresh (Oct-2026): converge the lagged
! compressing-branch wavelength coupling by re-solving each ray's
! full (space,frequency) intensity field on this sweep's captured
! opacities, then write the converged field back into
! I_P/I_M_DEPTH_NEXT (same in-place store). Without this, the
! compressing-branch coupling advances only one frequency bin per
! great iteration and the GS field never matures on strongly
! non-monotonic models. The routine self-guards (no-op unless the
! KNOP path ran this sweep and a full store was captured).
!
! Gate covers DO_SOB_FG_KNOP (26-Oct-2026): SOB+LAM_ES=T routed to
! FG_J_CMF_NONMONO_V1 runs the same lagged I_NEXT store and needs
! the same within-sweep convergence.
!
	IF((DO_NONMONO_KNOP .OR. DO_SOB_FG_KNOP) .AND. DO_KNOP_REFRESH)
	1    THEN
!
! WP-6 [KN_FORCING_TOL]: hand the last population demand (the
! outer fixed-point residual in the Eisenstat-Walker reading) to
! the refresh; the update consumes it only when the flag is
! armed, so the stock path sees no change.
!
	  CALL SET_FG_FRC_RES(MAXCH)
	  TW=OMP_GET_WTIME()
	  CALL FG_KNOP_REFRESH_V1()
	  IF(LEDG_ACTIVE)THEN
	    LEDG_T_RF=LEDG_T_RF+OMP_GET_WTIME()-TW
	    LEDG_N_RF=LEDG_N_RF+1
	  END IF
	END IF
!
! Moment-path analogue (USE_LAM_ES=F): re-drive MOM_J_CMF_NONMONO_V1
! over its captured per-frequency store in alternating frequency
! order so the lagged J_NEXT_FRQ coupling converges within the sweep.
! Self-guards: no-op unless the MOM solver ran a complete sweep with
! compressing depths.
! edited 25-Nov-2026: gate narrowed to the only route with a MOM
! store -- DO_NONMONO_SOB + USE_LAM_ES=F. The old KNOP leg was a
! pre-08-Nov vestige (KNOP now forces LAM_ES=T, MOM never runs)
! and the plain SOB leg fired the armed-but-inert call every
! iteration on the production V13 route.
!
	IF(DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES .AND. DO_KNOP_REFRESH)
	1    THEN
	  TW=OMP_GET_WTIME()
	  CALL MOM_KNOP_REFRESH_V1()
	  IF(LEDG_ACTIVE)THEN
	    LEDG_T_RF=LEDG_T_RF+OMP_GET_WTIME()-TW
	    LEDG_N_RF=LEDG_N_RF+1
	  END IF
	END IF
!
	IF(CONV_DIAG_LVL .GE. 1)
	1    CALL ILF_KVI(LUER,'Number of weak lines',NUM_OF_WEAK_LINES)
!
! 
!
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  CALL WR2D_V2(STEQ_T,IONE,ND,'Before two phot','&',L_TRUE,183)
	END IF
	CALL STEQ_BA_TWO_PHOT_RATE_V3(POPS,NT,ND,
	1         DIAG_INDX,COMPUTE_BA,LUMOD,LST_ITERATION)
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'two'
	  CALL WR2D_V2(STEQ_T,IONE,ND,'After two phot','&',L_TRUE,183)
	END IF
!
! 
!
! Include influence of charge exchange reactions.
!
	DO ID=1,NUM_IONS-1
	  ID_SAV=ID
	  IF(ATM(ID)%XzV_PRES)THEN
	    CALL SET_CHG_EXCH_V4(ID_SAV, ATM(ID)%XzVLEVNAME_F,
	1       ATM(ID)%EDGEXzV_F,  ATM(ID)%GXzV_F,
	1       ATM(ID)%F_TO_S_XzV, ATM(ID)%GIONXzV_F,
	1       ATM(ID)%NXzV_F, ATM(ID)%NXzV, ND,
	1       ATM(ID)%EQXzV, EQ_SPECIES(SPECIES_LNK(ID)), T)
	  END IF
	END DO
!
	CALL STEQ_BA_CHG_EXCH_V3(POPS,T,NT,ND,DIAG_INDX,COMPUTE_BA)
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'chg_1'
	END IF
!
	DO ID=1,NUM_IONS-1
	  CALL EVAL_CHG_RATES_V3(ATM(ID)%CHG_PRXzV, ATM(ID)%CHG_RRXzV,
	1           ION_ID(ID),POPS,T,ND,NT)
	END DO
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'chg_2'
	  CALL WR2D_V2(STEQ_T,IONE,ND,'After charge','&',L_TRUE,183)
	END IF
!
! Penning
!
!    HeI(1s_2s_3Se) + H(1s_2Se) ---> HeI(1s2_1Se) + H+
!
	IF(INCL_PENNING_ION)THEN
	  CALL DO_PENNING_ION(HDKT,COMPUTE_BA,DIAG_INDX,ND)
	END IF
!
! 
!
! Output errors that have occurred in MOM_J_CMF
!
	CALL WRITE_J_CMF_ERR(MAIN_COUNTER)
!
! Allow for advection terms.
!
	IF(SN_MODEL .AND. DO_CO_MOV_DDT)THEN
          CALL STEQ_CO_MOV_DERIV_V3(POPS,ADVEC_RELAX_PARAM,LINEAR_ADV,
	1             DO_CO_MOV_DDT,LAMBDA_ITERATION,COMPUTE_BA,
	1             TIME_SEQ_NO,NUM_BNDS,ND,NT)
	  IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	    WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'SN_DDT'
	    CALL WR2D_V2(STEQ_T,IONE,ND,'After comoving derivative.','&',L_TRUE,183)
	  END IF
	ELSE
	  CALL STEQ_ADVEC_V4(ADVEC_RELAX_PARAM,LINEAR_ADV,NUM_BNDS,ND,
	1            INCL_ADVECTION,LAMBDA_ITERATION,COMPUTE_BA)
	  IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	    WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'SN_DDT'
	    CALL WR2D_V2(STEQ_T,IONE,ND,'After advection','&',L_TRUE,183)
	  END IF
	END IF
!
! Allow for adiabatic cooling, if requested.
!
	IF(SN_MODEL .AND. DO_CO_MOV_DDT)THEN
	  CALL EVAL_TEMP_DDT_V2(dE_WORK,AD_COOL_V,AD_COOL_DT,
	1                       POPS,AVE_ENERGY,HDKT,
	1                       COMPUTE_BA,INCL_ADIABATIC,
	1                       TIME_SEQ_NO,DIAG_INDX,NUM_BNDS,NT,ND)
	  WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'SN_ADD'
	ELSE IF(PLANE_PARALLEL_NO_V .OR.  PLANE_PARALLEL)THEN
	  AD_COOL_V(1:ND)=0.0_LDP; AD_COOL_DT(1:ND)=0.0_LDP
	ELSE
	  dE_WORK=0.0_LDP; TA(1:ND)=STEQ_T_EHB(1:ND)
	  CALL EVAL_ADIABATIC_V3(AD_COOL_V,AD_COOL_DT,
	1                       POPS,AVE_ENERGY,HDKT,
	1                       COMPUTE_BA,INCL_ADIABATIC,
	1                       DIAG_INDX,NUM_BNDS,NT,ND)
	  IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	    WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'Adiabatict'
	    CALL WR2D_V2(STEQ_T,IONE,ND,'After adiabatic','&',L_TRUE,183)
	    CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After adiabatic','&',L_TRUE,LU_T_EHB)
	    TA(1:ND)=STEQ_T_EHB(1:ND)-TA(1:ND)
	    CALL WR2D_V2(TA,IONE,ND,'Adiabatic term','&',L_TRUE,LU_T_EHB)
	  END IF
	END IF
!
	IF(INC_SHOCK_POWER)THEN
	  CALL EVAL_SHOCK_POWER(dE_SHOCK_POWER,ND,SHOCK_POWER_FAC)
	  STEQ_T_EHB=STEQ_T_EHB+SHOCK_POWER_FAC*dE_SHOCK_POWER
	  IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	    CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After shock power','&',L_TRUE,LU_T_EHB)
	  END IF
	END IF
!
	IF(SN_MODEL .AND. INCL_RADIOACTIVE_DECAY)THEN
	  IF(TREAT_NON_THERMAL_ELECTRONS)THEN
	    STEQ_T_EHB=STEQ_T_EHB+dE_RAD_DECAY
	  ELSE IF(SN_MODEL .AND. INCL_RADIOACTIVE_DECAY)THEN
	    CALL EVAL_RAD_DECAY_V1(dE_RAD_DECAY,NT,ND)
	  END IF
	  IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	    WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'SN_Rad_Decay'
	    CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After rad. decay','&',L_TRUE,LU_T_EHB)
	  END IF
	END IF
!
! Prevent T from becoming too small by adding a extra heating term.
!
	CALL PREVENT_LOW_T(ARTIFICIAL_HEAT_TERM,T_MIN,COMPUTE_BA,LAMBDA_ITERATION,
	1                       T_MIN_BA_EXTRAP,DIAG_INDX,NUM_BNDS,ND,NT)
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  WRITE(199,'(I10,2ES18.8,3X,A)')ML,STEQ_T(DPTH_INDX),BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),'Artificial heat'
	  CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After artificial heat','&',L_TRUE,LU_T_EHB)
	END IF
!
! Write pointer file and store BA, BA_ED and B_T matrices.
!
!	BA_T(,:,ND)=0.0D0; STEQ_T(ND)=T(ND)-T(ND-1)
!	BA_T(NT,DIAG_INDX,ND)=1.0D0
!	IF(DIAG_INDX .NE. 1)BA_T(NT,DIAG_INDX-1,ND)=-1.0D0
	IF(COMPUTE_BA .AND. WRBAMAT .AND. .NOT. FLUX_CAL_ONLY .AND. .NOT. LAMBDA_ITERATION)THEN
	  CALL TUNE(IONE,'STORE_BA')
	    CALL STORE_BA_DATA_V3(LU_BA,NION,NUM_BNDS,ND,COMPUTE_BA,FIXED_T,'BAMAT')
	  CALL TUNE(ITWO,'STORE_BA')
	END IF
!
! Store radiative equlibrium equation so we can check influence on radiation field.
!
! KN_LUM_TRACE catch-all (29-Oct-2026, [KN_LUM_TRACE] default F):
! fires only if none of the per-site scans above caught the first
! non-finite entry -- isolates contributions between the last
! instrumented site and here (artificial heat, PREVENT_LOW_T, etc.).
!
	IF(KN_LUM_TRACE)THEN
	  T1=0.0_LDP; L=1
	  DO K=1,ND
	    IF(ABS(STEQ_T(K)) .GT. T1)THEN
	      T1=ABS(STEQ_T(K)); L=K
	    END IF
	    IF(.NOT. KN_LT_DONE .AND.
	1      .NOT. (ABS(STEQ_T(K)) .LE. HUGE(1.0_LDP)))THEN
	      WRITE(LUER,'(A,I4,ES13.5)')
	1    '  KN_LUM_TRACE PRE-DEP: K=',K,STEQ_T(K)
	      KN_LT_DONE=.TRUE.
	    END IF
	  END DO
	  WRITE(LUER,'(A,I4,2ES13.5,A,4ES13.5)')
	1 '  KN_LUM_TRACE PRE-DEP max: K=',L,T1,R(L)*R(L),
	2 '  STEQ_T(1:2)=',STEQ_T(1),STEQ_T(2),T(1),T(2)
	END IF
!
	DEP_RAD_EQ(1:ND)=STEQ_T(1:ND)
! 
!
! Write out recombination, photoionization and cooling terms for digestion.
!
! Since X_RECOM (and X_COOL) were dimensioned (ND,0:NION), and since it was
! initialized, we can assume X_RECOM(1,0) is zero, and hence it can be used
! as a dummy vector for the special case when ATM(ID-1)%INDX=0.
!
! NB: For the first ionization stage of a species, ATM(ID-1)%INDX will
!     refer to the highest level of the previous ion. By convention in
!     CMFGEN this refers to a 1 level state with an INDEX of 0 (and
!     XzV_PRES for this species is FALSE).
!
	IF(LST_ITERATION)THEN  ! .AND. .NOT. USE_FIXED_J)THEN
!
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES)THEN
	      J=0
	      TC=0.0D0
	      IF(ID .NE. 1)THEN
	        J=ATM(ID-1)%INDX_XzV
	        IF(ATM(ID-1)%XzV_PRES)THEN
	          TC(1:ND)=ATM(ID-1)%NTIXzV_2E(1:ND)
	        END IF
	      END IF
	      TMP_STRING=TRIM(ION_ID(ID))//'PRRR'
	      CALL WRRECOMCHK_V5(ATM(ID)%APRXzV, ATM(ID)%ARRXzV,
	1          ATM(ID)%CPRXzV, ATM(ID)%CRRXzV,
	1          ATM(ID)%CHG_PRXzV, ATM(ID)%CHG_RRXzV, SE(ID)%STEQ_ADV,
	1          DIERECOM(1,ATM(ID)%INDX_XzV),ADDRECOM(1,ATM(ID)%INDX_XzV),
	1          X_RECOM(1,J),X_RECOM(1,ATM(ID)%INDX_XzV),
	1          ATM(ID)%NTIXzV,TC,ATM(ID)%NTIXzV_2E,
	1          R,T,ED,ATM(ID)%DXzV,TA,TB, ATM(ID)%NXzV,
	1          ND,LU_REC_CHK,TMP_STRING,ION_ID,ID)
	    END IF
	  END DO
!
! 
!
! We use TA for NETCR (the net cooling rate).
! We use TB for TOTCR (the sum[absolute cooling rates]).
!
	  DO ML=1,(ND+9)/10
	    LS=ML
	    CALL FSTCOOL_V3(R,V,T,ED,TA,TB,LS,ND,LU_REC_CHK)
	    DO ID=1,NUM_IONS-1
	      IF(ATM(ID)%XzV_PRES)THEN
	        CALL WRCOOLGEN_V3(ATM(ID)%BFCRXzV, ATM(ID)%FFXzV, ATM(ID)%COOLXzV,
	1           DIECOOL(1,ATM(ID)%INDX_XzV), X_COOL(1,ATM(ID)%INDX_XzV), ATM(ID)%NTCXzV,
	1           ATM(ID)%XzV_PRES, ATM(ID)%NXzV, ION_ID(ID),
	1           TA,TB,LS,ND,LU_REC_CHK)
	      END IF
	    END DO
!
! Output adiabatic cooling rate.
!
	    CALL WR_AD_COOL(AD_COOL_V,AD_COOL_DT,TA,TB,
	1            INCL_ADIABATIC,LS,ND,LU_REC_CHK)
!
! Output charge exchange cooling rate, radioactive heating team
! (hence option L_FALSE), and artificial heating term.
!
	    CALL WR_CHG_COOL_V3(TA,TB,LS,ND,LU_REC_CHK)
	    CALL WR_COOLING_TERM(dE_SHOCK_POWER,TA,TB,L_FALSE,
	1             'Shock Power Term',LS,ND,LU_REC_CHK)
	    CALL WR_COOLING_TERM(dE_RAD_DECAY,TA,TB,L_FALSE,
	1             'Radiative decay heating term',LS,ND,LU_REC_CHK)
            XRAY_HEATING(1:ND)=4.0E-10_LDP*3.1459_LDP*XRAY_LUM_TOT(1:ND)/CLUMP_FAC(1:ND)
	    CALL WR_COOLING_TERM(XRAY_HEATING,TA,TB,L_FALSE,
	1             'X-ray heating term',LS,ND,LU_REC_CHK)
	    CALL WR_ART_HEAT(ARTIFICIAL_HEAT_TERM,TA,TB,LS,ND,LU_REC_CHK)
!
	    CALL ENDCOOL_V3(TA,TB,LS,ND,LU_REC_CHK)
	  END DO
	END IF		!Only output if last iteration.
! 
!
	WRITE(STRING,'(I5)')MAIN_COUNTER; STRING=ADJUSTL(STRING)
	STRING=' Luminosity of star (d=1,ND)(iteration '//TRIM(STRING)//') is:'
!
! Keep the exact wording: parse_knop_iso/parse_knop_seed grep
! 'Luminosity of star' as an iteration delimiter.
!
	IF(CONV_DIAG_LVL .GE. 1)
	1    WRITE(LUER,'(A,ES18.8,A,ES18.8,A,/)')TRIM(STRING),RLUMST(1),
	2   ' (outer)',RLUMST(ND),' (inner)'
	FLUSH(LUER)
!
! edited 18-Oct-2026: [KN_NO_GAIN] per-iteration census
! of the CHI>=CHI_SCAT floor, accumulated over the frequency loop
! above. lambda uses the LAMVACAIR convention (2997.92458/nu for
! nu in 1e15 Hz); the max-ratio frequency tells which transition
! the worst amplifier sits in.
!
	IF(DO_NONMONO_KNOP .AND. KN_NO_GAIN)THEN
	  IF(KN_NOGAIN_CNT .GT. 0)THEN
	    WRITE(LUER,'(A,I9,A,I4,A,I4,A,ES11.3,A,ES11.3,A,ES11.3,A)')
	1   ' KN_NO_GAIN: floored ',KN_NOGAIN_CNT,
	2   ' cells (depths ',KN_NOGAIN_DMIN,'-',KN_NOGAIN_DMAX,
	3   '); max chi_scat/chi= ',KN_NOGAIN_RMAX,
	4   ' at nu= ',KN_NOGAIN_NU,' (1e15 Hz) lambda= ',
	5   2997.92458_LDP/KN_NOGAIN_NU,' A'
	  ELSE
	    WRITE(LUER,'(A)')' KN_NO_GAIN: floored 0 cells'
	  END IF
	  KN_NOGAIN_CNT=0; KN_NOGAIN_DMIN=ND+1; KN_NOGAIN_DMAX=0
	  KN_NOGAIN_RMAX=0.0_LDP; KN_NOGAIN_NU=0.0_LDP
	END IF
!
! edited 18-Oct-2026: KN_NOSLOT census -- compressing
! ray-points (GAM<0) that kept the chi_hat absorption term but had no
! lagged I_NEXT slot to draw the compensating source from. These
! cells act as net sinks while the fixed point is converged; a nonzero
! count is expected on the cold start and at compression-zone edges,
! but a large persistent census would flag the store depth map as
! inconsistent with the ray SIGMA field.
!
	IF(DO_NONMONO_KNOP)THEN
	  CALL GET_FG_NOSLOT(KN_NOSLOT_CNT)
	  IF(KN_NOSLOT_CNT .GT. 0)
	1   WRITE(LUER,'(A,I11,A)')' KN_NOSLOT: ',KN_NOSLOT_CNT,
	2   ' compressing cells had no I_NEXT slot (absorb-only)'
	END IF
!
	IF(RLUMST(1) .LE. 0.0_LDP)RLUMST(1)=1.0E-20_LDP
	J=0
	DO I=1,ND
	  IF( ABS(RLUMST(I)) .LT. 1.0E-10)THEN
	      RLUMST(I)= SIGN(1.0E-010_LDP,RLUMST(I)); J=J+1
	  END IF
	END DO
	IF(J .NE. 0)WRITE(LUER,*)'|RLUMST| set to 1.0E-10 at some depths'
	RLUMST_BND=RLUMST(2)		!2 is used to avoid glitch at outer boundary in some models.
!
	CALL GEN_ASCI_OPEN(LU_FLUX,'OBSFLUX','UNKNOWN',' ',' ',IZERO,IOS)
	  WRITE(STRING,'(I10)')N_OBS
	  STRING=ADJUSTL(STRING)
          STRING='Continuum Frequencies ( '//TRIM(STRING)//' )'
	  CALL WRITV_V2(OBS_FREQ,N_OBS,ISEV,TRIM(STRING),LU_FLUX)
	  CALL WRITV_V2(OBS_FLUX,N_OBS,IFOUR,'Observed intensity (Janskys)',LU_FLUX)
	  CALL WRITV(RLUMST,ND,'Luminosity',LU_FLUX)
	CLOSE(UNIT=LU_FLUX)
	CALL TUNE(ITWO,'MLCF')
!
! We don't check the last iteration, since the observed spectrum is computed wih a
! different (and more accurate routine).
!
	IF(.NOT. LAMBDA_ITERATION .AND. .NOT. LST_ITERATION .AND. .NOT. USE_FIXED_J)THEN
	  CALL CHECK_SPEC_CONV(OBS_FLUX,OBS_FREQ,T1,T2,CHK,N_OBS)
	  IF(CONV_DIAG_LVL .GE. 2)WRITE(6,*)'Exited CHECK_SPEC_CONV'
	  FLUSH(UNIT=6)
	END IF
!
! Compute ROSSELAND and FLUX mean opacities. These MEAN opacities DO NOT
! include the effect of clumping. Compute the respective optical depth scales;
! TA is used for the FLUX mean optical depth scale, TB for the ROSSELAND mean
! optical depth scale, and DTAU for the electron scattering optical depth
! scale. The optical depth scale INCLDUES the effects of clumping. TCHI is used
! as a temporary work vector.
!
! T1=4 * [STEFAN BOLTZMAN CONS] * 1.0D+16 / pi
!
	T1=7.218771E+11_LDP
	DO I=1,ND
!
! dev7, not flag-gated: J_INT and ROSS_MEAN are accumulated sums that
! can vanish where the integrand underflows at every frequency, and
! RLUMST can be zero on a dead cell. Zero denominators made these
! mean opacities Inf/NaN, which then feed TCHI and the tau scales.
! Zero output with the existing downstream checks is the honest
! result for a cell carrying no radiation field.
!
	  IF(ABS(RLUMST(I)) .GT. 1.0E-30_LDP)THEN
	    FLUX_MEAN(I)=FLUX_MEAN(I)/RLUMST(I)
	  ELSE
	    FLUX_MEAN(I)=0.0_LDP
	  END IF
	  IF(ABS(J_INT(I)) .GT. 1.0E-30_LDP)THEN
	    ABS_MEAN(I)=ABS_MEAN(I)/J_INT(I)
	  ELSE
	    ABS_MEAN(I)=0.0_LDP
	  END IF
	  IF(ROSS_MEAN(I) .GT. 1.0E-30_LDP)THEN
	    INT_dBdT(I)=INT_dBdT(I)/ROSS_MEAN(I)		!Program rosseland opac.
	    ROSS_MEAN(I)=T1*( T(I)**3 )/ROSS_MEAN(I)
	  ELSE
	    INT_dBdT(I)=0.0_LDP
	    ROSS_MEAN(I)=0.0_LDP
	  END IF
	  PLANCK_MEAN(I)=4.0_LDP*PLANCK_MEAN(I)/T1/(T(I)**4)
	END DO
	DO J=1,N_FLUX_MEAN_BANDS
	  BAND_FLUX_MEAN(:,J)=BAND_FLUX_MEAN(:,J)/RLUMST(:)
	END DO
	TCHI(1:ND)=ROSS_MEAN(1:ND)*CLUMP_FAC(1:ND)
	CALL DERIVCHI(dCHIdR,TCHI,R,ND,METHOD)
        CALL NORDTAU(TA,TCHI,R,R,dCHIdR,ND)
	TCHI(1:ND)=FLUX_MEAN(1:ND)*CLUMP_FAC(1:ND)
	IF(MINVAL(TCHI) .GT. 0)THEN
	  CALL DERIVCHI(dCHIdR,TCHI,R,ND,METHOD)
	ELSE
	  dCHIdR(1:ND)=0.0_LDP
	END IF
        CALL NORDTAU(TB,TCHI,R,R,dCHIdR,ND)
	TCHI(1:ND)=ESEC(1:ND)*CLUMP_FAC(1:ND)
	CALL DERIVCHI(dCHIdR,TCHI,R,ND,METHOD)
        CALL NORDTAU(DTAU,TCHI,R,R,dCHIdR,ND)
!
	TA(ND)=0.0_LDP
	TB(ND)=0.0_LDP
	TC(ND)=0.0_LDP
	DTAU(ND)=0.0_LDP
	ROSS_PHOT_DPTH_INDX=ND
!
	CALL GEN_ASCI_OPEN(LU_OPAC,'MEANOPAC','UNKNOWN',' ',' ',IZERO,IOS)
	  WRITE(LU_OPAC,
	1  '( ''         R          I   Tau(Ross)   /\Tau  Rat(Ross)'//
	1  ' Chi(Ross)  Chi(ross)  Chi(Flux)   Chi(es) '//
	1  '  Tau(Flux)  Tau(es)  Rat(Flux)  Rat(es)   Kappa(R)     V(km/s)'' )' )
	  IF(R(1) .GE. 1.0E+05_LDP)THEN
	    FMT='(ES17.10,I4,2ES10.3,ES10.2,4ES11.3,4ES10.2,2ES11.3)'
	  ELSE
	    FMT='( F17.10,I4,2ES10.3,ES10.2,4ES11.3,4ES10.2,2ES11.3)'
	  END IF
	  DO I=1,ND
	    IF(I .EQ. 1)THEN
	      T1=LOG(ROSS_MEAN(1)*CLUMP_FAC(1)/ROSS_MEAN(4)/CLUMP_FAC(4))/LOG(R(4)/R(1))
	      IF(T1 .LT. 2.0_LDP)T1=2.0_LDP
	      T1=ROSS_MEAN(1)*CLUMP_FAC(1)*R(1)/(T1-1.0_LDP)		!Rosseland optical depth scale
	      T2=LOG(ABS(FLUX_MEAN(1)*CLUMP_FAC(1)/FLUX_MEAN(4)/CLUMP_FAC(4)))/LOG(R(4)/R(1))
	      IF(T2 .LT. 2.0_LDP)T2=2.0_LDP
	      T2=FLUX_MEAN(1)*CLUMP_FAC(1)*R(1)/(T2-1.0_LDP)		!Flux optical depth scale
	      T3=LOG(ESEC(1)*CLUMP_FAC(1)/ESEC(4)/CLUMP_FAC(4))/LOG(R(4)/R(1))
	      IF(T3 .LT. 2.0_LDP)T3=2.0_LDP
	      T3=ESEC(1)*CLUMP_FAC(1)*R(1)/(T3-1.0_LDP)			!Electon scattering optical depth scale
	      TC(1:3)=0.0_LDP
	    ELSE
	      T1=T1+TA(I-1)                                             !Rosseland optical depth scale
	      IF(T1 .LT. 0.667_LDP)ROSS_PHOT_DPTH_INDX=I
	      T2=T2+TB(I-1)                                             !Flux optical depth scale
	      T3=T3+DTAU(I-1)                                           !Electon scattering optical depth scale
	      TC(1)=TA(I)/TA(I-1)
	      TC(2)=TB(I)/TB(I-1)
	      TC(3)=DTAU(I)/DTAU(I-1)
	    END IF
	    WRITE(LU_OPAC,FMT)R(I),I,T1,TA(I),TC(1),
	1      ROSS_MEAN(I),INT_dBdT(I),FLUX_MEAN(I),ESEC(I),
	1      T2,T3,TC(2),TC(3),1.0D-10*ROSS_MEAN(I)/DENSITY(I),V(I)
	  END DO
	  IF(T1 .LT. 30.0_LDP .AND. .NOT. SN_MODEL .AND. .NOT. USE_FIXED_J)THEN
	    WRITE(6,*)'This model does not extend sufficiently deeply to guarantee the accuracy of'
	    WRITE(6,*)' the inner boundary condition. You need to adjust you model so that the'
	    WRITE(6,*)' minimum optical depth is 50, and preferably 100'
	    IF(STOP_IF_MAJOR_WARNING)STOP
	  END IF
	  WRITE(LU_OPAC,'(//,A,A)')
	1     'NB: Mean opacities do not include effect of clumping',
	1     'NB: Optical depth scale includes effect of clumping'
	CLOSE(UNIT=LU_OPAC)
!
	IF(LST_ITERATION .AND. .NOT. RD_FIX_T)THEN
!
! Compute the grey temperature distribution and the Rosseland optical
! depth scale (returned in TA). When CHK is TRUE, the grey temperature
! distribution has been successfully computed.
!
	  CHI(1:ND)=ROSS_MEAN(1:ND)*CLUMP_FAC(1:ND)
	  TCHI(1:ND)=PLANCK_MEAN(1:ND)*CLUMP_FAC(1:ND)
	  IF(COMP_GREY_LST_IT)THEN
	    CALL COMP_GREY_V4(POPS,TGREY,TA,CHI,TCHI,CHK,LUER,NC,ND,NP,NT)
	    IF(CHK)THEN
	      WRITE(LUER,'(/,1X,A,/)')'Grey solution was successfully computed'
	    ELSE
	      WRITE(LUER,'(/,1X,A,/)')'Grey solution was NOT successfully computed'
	    END IF
	  END IF
!
	  IF(CHK .AND. COMP_GREY_LST_IT .AND. .NOT. USE_FIXED_J)THEN
	    OPEN(UNIT=LUIN,FILE='GREY_SCL_FACOUT',STATUS='UNKNOWN')
	      WRITE(LUIN,'(A)')'!'
	      WRITE(LUIN,'(A,8X,A,7X,A,7X,A,6X,A)')'!','Log(Tau)','T/T(grey)','T(10^4 K)','L'
	      WRITE(LUIN,'(A)')'!'
	      WRITE(LUIN,*)ND
	      DO I=1,ND
	        IF(TA(I) .GT. 0)THEN
	          WRITE(LUIN,'(2X,3ES16.6,4X,I3)')LOG10(TA(I)),T(I)/TGREY(I),T(I),I
	        ELSE
	          WRITE(LUER,'(A)')' Bad Roseeland optical depth scale for T/TGREY output'
	          WRITE(LUIN,'(A)')' Bad Roseeland optical depth scale for T/TGREY output'
	          EXIT
	        END IF
              END DO
	    END IF
	  CLOSE(LUIN)
	END IF
!
! Output hydrodynamical terms to allow check on radiation driving of the wind.
!
	IF(.NOT. SN_MODEL .AND. .NOT. USE_FIXED_J .AND. .NOT. PNT_SRCE_MOD)THEN
!	IF(.NOT. USE_FIXED_J)THEN
	  I=18
	  CALL HYDRO_TERMS_V5(POP_ATOM,R,V,T,SIGMA,ED,CLUMP_FAC,RLUMST,
	1                 LOGG,STARS_MASS,MEAN_ATOMIC_WEIGHT,
	1		  FLUX_MEAN,ROSS_MEAN,ESEC,
	1                 LAM_FLUX_MEAN_BAND_END,BAND_FLUX_MEAN,
	1		  PRESSURE_VTURB,PLANE_PARALLEL,PLANE_PARALLEL_NO_V,
	1                 LST_ITERATION,BAND_FLUX,N_FLUX_MEAN_BANDS,I,ND)
	END IF
!
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	     CALL WR_ASCI_STEQ(NION,ND,'STEQ ARRAY- Continuum Terms',LU_DR)
	END IF
!
! 
	CALL TUNE(IONE,'LINE LOOP')
!
! Zero LLUMST here, since total line luminosity output to OBSFLUX file
! even if the section of code is not executed.
!
	LLUMST(1:ND)=0.0_LDP
	IF(GLOBAL_LINE_SWITCH(1:5) .EQ. 'BLANK')THEN
!
! These lines have been treated with the continuum.
!
	ELSE IF(FLUX_CAL_ONLY .AND. .NOT. DO_SOBOLEV_LINES)THEN
!
! Don't waste time by computing rates and EW's for lines treated with the
! Sobolev approximation.
!
	ELSE
!
! This section of the program solves the transfer equation for
! the case of lines (SOB or CMF options).
!
	IF(OVERLAP .AND. GLOBAL_LINE_SWITCH(1:3)  .NE. 'SOB')THEN
	  WRITE(LUER,*)'WARNING in CMFGEN_SUB'
	  WRITE(LUER,*)' Overlapping lines not allowed in single line'//
	1              ' CMF calculation.'
	  WRITE(LUER,*)'Use Sobolev approx for overlapping lines.'
	  OVERLAP=.FALSE.
	END IF
!
! Set access counter for Continuum Eddington file, and for EW Jint.
!
	EDDINGTON=EDD_LINECONT
	IF(ACCURATE .OR. EDDINGTON)THEN
	  IF(COMPUTE_EDDFAC)THEN
	    WRITE(LU_EDD,REC=LINE_CONT_REC)ACCESS_F
	  ELSE
	    READ(LU_EDD,REC=LINE_CONT_REC)ACCESS_F
	  END IF
	END IF
	ACCESS_JEW=1
!
! Enter line loop.
!
	IF(NLBEGIN .LE. 0)NLBEGIN=1
	LINE_INDX=NLBEGIN
	DO WHILE (LINE_INDX .LE. N_LINE_FREQ)
!
	  IF(OVERLAP)THEN
	    TMP_MAX_SIM=MAX_SIM
	  ELSE
	    TMP_MAX_SIM=1
	    OVER_FREQ_DIF=0.0_LDP
	  END IF
!
! Determine next line (or lines), and store line parameters (eg frequency,
! Einstein A coefficient etc) in appropriate locations for the subsequent
! treatment of line.
!
! The temporary variable J [=MAX(N_LINE_FREQ,LINE_INDX+SIM_INDX) ] is used so that
! VEC_FREQ(N_LINE_FREQ+1) is not accessed (remember that the arguments of
! a "DO WHILE" can be done in any order.
!
	  SIM_INDX=0
	  J=LINE_INDX
	  SOBOLEV=.FALSE.
	  DO WHILE(LINE_INDX+SIM_INDX .LE. N_LINE_FREQ .AND.
	1      (VEC_FREQ(LINE_INDX)-VEC_FREQ(J))/VEC_FREQ(LINE_INDX)
	1          .LE. OVER_FREQ_DIF
	1          .AND. SIM_INDX .LT. TMP_MAX_SIM .AND.
	1      (VEC_TRANS_TYPE(J)(1:3) .EQ. 'CMF' .OR.
	1         VEC_TRANS_TYPE(J)(1:3) .EQ. 'SOB')    )
	    SIM_INDX=SIM_INDX+1
	    SIM_NL(SIM_INDX)=VEC_NL(LINE_INDX+SIM_INDX-1)
	    SIM_NUP(SIM_INDX)=VEC_NUP(LINE_INDX+SIM_INDX-1)
	    NL=SIM_NL(SIM_INDX)
	    NUP=SIM_NUP(SIM_INDX)
	    EINA(SIM_INDX)=VEC_EINA(LINE_INDX)
	    OSCIL(SIM_INDX)=VEC_OSCIL(LINE_INDX)
	    FL_SIM(SIM_INDX)=VEC_FREQ(LINE_INDX)
	    SIM_LINE_POINTER(SIM_INDX)=LINE_INDX
	    IF(VEC_TRANS_TYPE(LINE_INDX)(1:3) .EQ. 'SOB')SOBOLEV=.TRUE.
	    TRANS_NAME_SIM(SIM_INDX)=TRIM(VEC_SPEC(LINE_INDX))
	    AMASS_SIM(SIM_INDX)=AMASS_DOP
	    J=MIN(LINE_INDX+SIM_INDX,N_LINE_FREQ)
	  END DO
!
! Check to see that we do have a line. If not we go straight to end of
! this section. This may occur if we have treated some lines in the
! blanketing section.
!
	  NUM_SIM_LINES=SIM_INDX
	  IF(NUM_SIM_LINES .EQ. 0)THEN
	    LINE_INDX=LINE_INDX+1
	    GOTO 50000
	  END IF
!
! Determine center of blend. Used as continuum wavelength.
!
	  FL=0.0_LDP
	  DO SIM_INDX=1,NUM_SIM_LINES
	    FL=FL+FL_SIM(SIM_INDX)
	  END DO
	  FL=FL/NUM_SIM_LINES
!
	  CONT_FREQ=FL
	  COMPUTE_NEW_CROSS=.TRUE.
!
! VAR_SOB_JC indicates that the variation of Jc should be taken into account
!       when computing BA.
! NNM=4 indicates that the variation of Jc, ETAc and CHIc should be taken
!       into account when computing BA.
!
	 VAR_SOB_JC=.TRUE.
	 NNM=4
	 IF(NM_KI .LT. NNM)THEN
	   WRITE(LUER,*)'Error in CMFGEN -- NM_KI must be at least 4'
	   STOP
	 END IF
!
! Check to see if we have already completed this transition due to
! a restart of the program. We do the change here (rather than
! "do nl=nlbegin,nt" ) so as the correct record is accessed for the
! continuum eddington factor.
!
	IF(LINE_INDX .LT. NLBEGIN)THEN
	  ACCESS_F=ACCESS_F + 1
	  ACCESS_JEW=ACCESS_JEW + 1
	  GO TO 50000
	END IF
!
! As a temporary measure, we set AMASS to AMASS_DOP. This ensures
! good profile coverage for all species.
!
	AMASS=AMASS_DOP
!
! Determine method to compute continuum intensity.
!
	IF(ACCURATE .AND. ALL_FREQ)THEN
	  THIS_FREQ_EXT=.TRUE.
	ELSE IF( ACCURATE .AND. FL .GT. ACC_FREQ_END )THEN
	  THIS_FREQ_EXT=.TRUE.
	ELSE
	  THIS_FREQ_EXT=.FALSE.
	END IF
! 
!
! Compute LINE profile. This must be done here, so that we can check
! whether the TOTAL opacity (LINE+CONTINUUM) becomes negative.
! The profile is assumed to be depth independent, We normalize the
! frequency quadrature weights so that integral over the profile is one.
!
	IF(.NOT. SOBOLEV)THEN
	  CALL TRAPUNEQ(PF,LFQW,NLF)
	  T1=0.0_LDP
	  DO ML=1,NLF
	    LFQW(ML)=LFQW(ML)*FL*1.0E+15_LDP
	    PROF(ML)=DOP_PRO(PF(ML),FL,TDOP,VTURB,AMASS)
	    T1=T1+LFQW(ML)*PROF(ML)
	  END DO
!
! Now normalize frequency weights.
!
	  DO ML=1,NLF
	    LFQW(ML)=LFQW(ML)/T1
	  END DO
	END IF
! 
! Compute U_STAR_RATIO and L_STAR_RATIO which are used to switch from
! the opacity/emissivity computed with a FULL_ATOM to an equivalent form
! but written in terms of the SUPER-LEVELS.
!
! L refers to the lower level of the transition.
! U refers to the upper level of the transition.
!
! At present we must treat each species separately (for those with both FULL
! and SUPER_LEVEL model atoms).
!
	DO SIM_INDX=1,NUM_SIM_LINES
	  I=SIM_LINE_POINTER(SIM_INDX)
	  MNL_F=VEC_MNL_F(I)
	  MNUP_F=VEC_MNUP_F(I)
	  DO K=1,ND
	    L_STAR_RATIO(K,SIM_INDX)=0.0_LDP
	    U_STAR_RATIO(K,SIM_INDX)=0.0_LDP
	    dL_RAT_dT(K,SIM_INDX)=0.0_LDP
	    dU_RAT_dT(K,SIM_INDX)=0.0_LDP
	  END DO
	  DO ID=1,NUM_IONS-1
	    IF(VEC_SPEC(I) .EQ. ION_ID(ID))THEN
	      MNL=ATM(ID)%F_TO_S_XzV(MNL_F)
	      MNUP=ATM(ID)%F_TO_S_XzV(MNUP_F)
!
! T1 is used to represent b(level)/b(super level). If no interpolation of
! the b values in a super level has been performed, this ratio will be unity .
! This ratio is NOT treated in the linearization.
!
              IF(DO_NONMONO_SOB)THEN
                SOB_L_SEQ=COUNT(ATM(ID)%INT_SEQ_XzV .NE. 0 .AND.
     1            ATM(ID)%F_TO_S_XzV .EQ. MNL)
                SOB_U_SEQ=COUNT(ATM(ID)%INT_SEQ_XzV .NE. 0 .AND.
     1            ATM(ID)%F_TO_S_XzV .EQ. MNUP)
              END IF
	      DO K=1,ND
              IF(DO_NONMONO_SOB)THEN
                  L_STAR_RATIO(K,SIM_INDX)=SOB_LINE_FRACTION(
     1              ATM(ID)%XzV_F(MNL_F,K),ATM(ID)%XzV(MNL,K),
     2              ATM(ID)%XzVLTE_F_ON_S(MNL_F,K),
     3              SOB_L_SEQ)*
     4              ATM(ID)%W_XzV_F(MNUP_F,K)/ATM(ID)%W_XzV_F(MNL_F,K)
                  U_STAR_RATIO(K,SIM_INDX)=SOB_LINE_FRACTION(
     1              ATM(ID)%XzV_F(MNUP_F,K),ATM(ID)%XzV(MNUP,K),
     2              ATM(ID)%XzVLTE_F_ON_S(MNUP_F,K),
     3              SOB_U_SEQ)
                ELSE
	        T1=(ATM(ID)%XzV_F(MNL_F,K)/ATM(ID)%XzVLTE_F(MNL_F,K)) /
	1                (ATM(ID)%XzV(MNL,K)/ATM(ID)%XzVLTE(MNL,K))
	        L_STAR_RATIO(K,SIM_INDX)=T1*ATM(ID)%W_XzV_F(MNUP_F,K)*
	1             ATM(ID)%XzVLTE_F(MNL_F,K)/ATM(ID)%XzVLTE(MNL,K)/
	1             ATM(ID)%W_XzV_F(MNL_F,K)
	        T2=(ATM(ID)%XzV_F(MNUP_F,K)/ATM(ID)%XzVLTE_F(MNUP_F,K)) /
	1             (ATM(ID)%XzV(MNUP,K)/ATM(ID)%XzVLTE(MNUP,K))
	        U_STAR_RATIO(K,SIM_INDX)=T2*ATM(ID)%XzVLTE_F(MNUP_F,K)/
	1              ATM(ID)%XzVLTE(MNUP,K)
                END IF
	        dL_RAT_dT(K,SIM_INDX)=L_STAR_RATIO(K,SIM_INDX)*
	1         (-1.5_LDP-HDKT*ATM(ID)%EDGEXzV_F(MNL_F)/T(K)
	1               -ATM(ID)%dlnXzVLTE_dlnT(MNL,K))/T(K)
	        dU_RAT_dT(K,SIM_INDX)=U_STAR_RATIO(K,SIM_INDX)*
	1         (-1.5_LDP-HDKT*ATM(ID)%EDGEXzV_F(MNUP_F)/T(K)
	1               -ATM(ID)%dlnXzVLTE_dlnT(MNUP,K))/T(K)
	      END DO
	      GLDGU(SIM_INDX)=ATM(ID)%GXzV_F(MNL_F)/ATM(ID)%GXzV_F(MNUP_F)
	      TRANS_NAME_SIM(SIM_INDX)=TRIM(TRANS_NAME_SIM(SIM_INDX))//
	1           '('//TRIM(ATM(ID)%XzVLEVNAME_F(MNUP_F))//'-'//
	1                TRIM(ATM(ID)%XzVLEVNAME_F(MNL_F))//')'
	      EXIT
	    END IF
	  END DO
	END DO
!
! Compute line opacity and emissivity.
!
	DO SIM_INDX=1,NUM_SIM_LINES
	  T1=OSCIL(SIM_INDX)*OPLIN
	  T2=FL_SIM(SIM_INDX)*EINA(SIM_INDX)*EMLIN
	  NL=SIM_NL(SIM_INDX)
	  NUP=SIM_NUP(SIM_INDX)
	  DO I=1,ND
	    CHIL_MAT(I,SIM_INDX)=T1*(L_STAR_RATIO(I,SIM_INDX)*POPS(NL,I)-
	1            GLDGU(SIM_INDX)*U_STAR_RATIO(I,SIM_INDX)*POPS(NUP,I))
	    ETAL_MAT(I,SIM_INDX)=T2*POPS(NUP,I)*U_STAR_RATIO(I,SIM_INDX)
	    NEG_OPACITY(I)=.FALSE.
	  END DO
	END DO
! 
!
	  SECTION='LINE'
	  IF(IMPURITY_CODE)THEN
!
! Obtain previously computed continuum opacities, and mean intensities.
!
	    INCLUDE 'GET_J_CHI.INC'
	  ELSE
!
! Compute continuum opacity and emissivity at the line frequency.
!
!	    INCLUDE 'OPACITIES_V4.INC'
	    CALL COMP_OPAC(POPS,NU_EVAL_CONT,FQW,
	1                FL,CONT_FREQ,FREQ_INDX,NCF,
	1                SECTION,ND,NT,LST_DEPTH_ONLY)

!
! Compute continuum intensity.
!
!	    INCLUDE 'COMP_JCONT_V4.INC'	
            CALL COMP_J_BLANK(SECTION,EDDINGTON,FL,FREQ_INDX,FIRST_FREQ,LST_ITERATION,
	1                              MAXCH,LUER,LU_ES,LU_JCOMP,LU_EDD,ACCESS_F,
	1                              ND,NC,NP,NCF,NDEXT,NCEXT,NPEXT)
!
	  END IF
!
! SOURCE is used by SOBJBAR and in VARCONT. Note that SOURCE is corrupted
! (i.e. set to line source function) in CMFJBAR. Also note that SOURCEEXT
! has previously been computed.
!
	  DO I=1,ND
	    SOURCE(I)=ZETA(I)+RJ(I)*THETA(I)
	  END DO
! 
!
! Scale emissivity because of different frequencies.
!
	DO SIM_INDX=1,NUM_SIM_LINES
	  DO I=1,ND
	    T1=FL**3/(EXP(HDKT*FL/T(I))-1.0_LDP)
	    T2=FL_SIM(SIM_INDX)**3/(EXP(HDKT*FL_SIM(SIM_INDX)/T(I))-1.0_LDP)
	    BB_COR(I,SIM_INDX)=T1/T2
	  END DO
	END DO
!
! At present overlapping lines in the CMF frame is not installed. We still
! use CHIL and ETAL --- not CHIL_MAT etc.
!
	IF(SOBOLEV .OR. NUM_SIM_LINES .EQ. 1)THEN
	  DO I=1,ND
	    CHIL(I)=0.0_LDP
	    ETAL(I)=0.0_LDP
	    DO SIM_INDX=1,NUM_SIM_LINES
	      CHIL(I)=CHIL(I)+CHIL_MAT(I,SIM_INDX)
	      ETAL(I)=ETAL(I)+ETAL_MAT(I,SIM_INDX)*BB_COR(I,SIM_INDX)
	    END DO
	  END DO
	END IF
!
        IF(CHECK_LINE_OPAC .AND. SOBOLEV)THEN
	  T1=3.0E-10_LDP/FL
	  FIRST_NEG=.TRUE.
	  NFX_NEGOP_CALL=0
	  DO I=1,ND
	    T2=CHIL(I)*T1*R(I)/V(I)		!Tau(Sobolev) for dlnV/dlnr=1
	    IF(T2 .LT. -0.5_LDP)THEN
	      NEG_OPACITY(I)=.TRUE.
	      NFX_NEGOP_CALL=NFX_NEGOP_CALL+1
	      IF(LST_ITERATION)THEN
	        IF(FIRST_NEG)THEN
	          J=ICHRLEN(TRANS_NAME_SIM(1))
	          WRITE(LU_NEG,'(1X,A)')TRANS_NAME_SIM(1)(1:J)
	          FIRST_NEG=.FALSE.
	        END IF
	        WRITE(LU_NEG,2290)I,T2,ED(I)
2290	        FORMAT(1X,'I= ',I3,'  : TAU(Sob)= ',ES10.2,'  : Ne=',ES9.2)
	        WRITE(LU_NEG,*)CHIL(I),POPS(NL,I),R(I),V(I),T1
	      END IF
	      CHIL(I)=1.0_LDP	!Reset after we output its value.
	    END IF
	  END DO
!
! Note that both CHIL and CHIL_MAT are used by SOBJBAR_SIM to compute ZNET.
! The following ensures consistency. Alternative is to make positive
! only those opacities that are negative --- then need NEG_OPACITY indicator
! for each line?
!
	  DO SIM_INDX=1,NUM_SIM_LINES
	    DO I=1,ND
              IF(NEG_OPACITY(I))CHIL_MAT(I,SIM_INDX)=1.0_LDP/NUM_SIM_LINES
	    END DO
	  END DO
!
! Throttled census (first activation, then each power of ten):
! an inverted population reset to a weak absorber is a physics
! substitution; its incidence belongs in OUTGEN.
!
	  NFX_NEGOP=NFX_NEGOP+NFX_NEGOP_CALL
	  IF(NFX_NEGOP_CALL .GT. 0 .AND.
	1     DBLE(NFX_NEGOP) .GE. 10.0_LDP**NFX_NEGOP_REP)THEN
	    WRITE(LUER,'(A,I8,A,I10)')
	1     ' CHECK_LINE_OPAC: negative-opacity resets this call=',
	2     NFX_NEGOP_CALL,'  cumulative=',NFX_NEGOP
	    NFX_NEGOP_REP=NFX_NEGOP_REP+1
	  END IF
!
	ELSE IF(CHECK_LINE_OPAC)THEN
	  FIRST_NEG=.TRUE.
	  NFX_NEGOP_CALL=0
	  DO I=1,ND
	    IF( (CHIL(I)*PROF(NLF/2+1)+CHI(I))
	1            .LT. 0.2_LDP*CHI(I) )THEN
	      T2=CHIL(I)*PROF(NLF/2+1)+CHI(I)
	      CHIL(I)=1.0E-04_LDP*ESEC(I)/PROF(NLF/2+1)
	      NEG_OPACITY(I)=.TRUE.
	      NFX_NEGOP_CALL=NFX_NEGOP_CALL+1
	      IF(LST_ITERATION)THEN
	        IF(FIRST_NEG)THEN
	          J=ICHRLEN(TRANS_NAME_SIM(1))
	          WRITE(LU_NEG,'(A,4I6)')TRANS_NAME_SIM(1)(1:J),
	1                                    MNL,NL,MNUP,NUP
	          FIRST_NEG=.FALSE.
	        END IF
	        WRITE(LU_NEG,2295)I,T2/ESEC(I),ESEC(I)/CHI(I),ED(I)
2295	        FORMAT(1X,'I= ',I3,' : CHIL/ESEC=',1P,E9.2,
	1           '  : ESEC/CHI=',E9.2,'  : Ne=',E9.2)
	      END IF
	    END IF
	  END DO
!
! Same throttled census as the SOBOLEV branch above.
!
	  NFX_NEGOP=NFX_NEGOP+NFX_NEGOP_CALL
	  IF(NFX_NEGOP_CALL .GT. 0 .AND.
	1     DBLE(NFX_NEGOP) .GE. 10.0_LDP**NFX_NEGOP_REP)THEN
	    WRITE(LUER,'(A,I8,A,I10)')
	1     ' CHECK_LINE_OPAC: negative-opacity resets this call=',
	2     NFX_NEGOP_CALL,'  cumulative=',NFX_NEGOP
	    NFX_NEGOP_REP=NFX_NEGOP_REP+1
	  END IF
	END IF
!
! 
!
! Determine the net rates and the variation of the net rates with both
! upper and lower levels. NB: ATM(4)%EQXzV refers to EQHE2.
!
	IF(NL .EQ. ATM(4)%EQXzV .AND. SETZERO .AND. .NOT. OVERLAP)THEN
!
! This routine sets the rates in the He2 resonance lines to Zero.
! As the He2 continuum is thick, the n=2 level of He2 will be collisionally
! coupled to the n=1 level.
!
	  DO I=1,ND
	    ZNET(I)=0.0_LDP
	    VB(I)=0.0_LDP
	    VC(I)=0.0_LDP
	  END DO
	ELSE IF(.NOT. SOBOLEV)THEN
!
	  CALL SUB_CMF_LINE(SECTION,POPS,CHIL,ETAL,NEG_OPACITY,
	1                    FL,CONT_FREQ,AMASS,
	1                    EDDINGTON,IMPURITY_CODE,
	1                    EW,CONT_INT,COMPUTE_EW,
	1                    COMPUTE_JEW,LU_JEW,ACCESS_JEW,
	1                    NL,NUP,NT,ND,NC,NP,
	1                    NDEXT,NCEXT,NPEXT,
	1                    NLF,NNM,
	1                    DIAG_INDX,NUM_BNDS)
!
	ELSE
!
! Use the escape probability approximation for lines originating
! in all levels.
!
	  CALL SUB_SOB_LINE_V3(SECTION,POPS,CHIL,ETAL,NEG_OPACITY,
	1                    FL,CONT_FREQ,AMASS,
	1                    EDDINGTON,IMPURITY_CODE,VAR_SOB_JC,LST_ITERATION,
	1                    EW,CONT_INT,
	1                    NL,NUP,NT,ND,NC,NP,
	1                    NDEXT,NCEXT,NPEXT,
	1                    NLF,DIAG_INDX,NUM_BNDS)
!
	END IF
!
! Outpute line EW, net rate, total rate, contribution of line to the luminosisty.
!
	IF(LST_ITERATION .AND. WRITE_RATES)THEN
	  T1=LAMVACAIR(FL_SIM(1)) 		!Wavelength(Angstroms)
	  DO SIM_INDX=1,NUM_SIM_LINES
	    NUP=SIM_NUP(SIM_INDX)
	    CALL EW_FORMAT(EW_STRING,TRANS_NAME_SIM(SIM_INDX),T1,
	1                     CONT_INT,EW,SOBOLEV)
	    IF(SIM_INDX .NE. 1)THEN
	      I=INDEX(EW_STRING,'  ')
	      EW_STRING(3:I+1)=EW_STRING(1:I-1)
	      EW_STRING(2:3)='##'
	    END IF
	    L=ICHRLEN(EW_STRING)
	    WRITE(LU_NET,40002)EW_STRING(1:L)
	    WRITE(LU_DR,40002)EW_STRING(1:L)
	    WRITE(LU_EW,40005)EW_STRING(1:L)
	    WRITE(LU_HT,40002)EW_STRING(1:L)
	    WRITE(LU_NET,40003)(ZNET_SIM(I,SIM_INDX),I=1,ND)
	    WRITE(LU_DR,40003)((ZNET_SIM(I,SIM_INDX)*POPS(NUP,I)*
	1                        EINA(SIM_INDX)),I=1,ND)
	    WRITE(LU_HT,40003)
	1        (ZNET_SIM(I,SIM_INDX)*ETAL_MAT(I,SIM_INDX),I=1,ND)
	  END DO
40002	  FORMAT(//,A)
40003	  FORMAT(3X,1P,5E16.5)
40005	  FORMAT(A)
	END IF
!
! Update line luminosity.
!
	DO SIM_INDX=1,NUM_SIM_LINES
	  DO I=1,ND
	    LLUMST(I)=LLUMST(I)+ZNET_SIM(I,SIM_INDX)*ETAL_MAT(I,SIM_INDX)
	  END DO
	END DO
!
50000	CONTINUE
	LINE_INDX=LINE_INDX+NUM_SIM_LINES
	END DO 			!END NL LOOP
!
! Write pointer file and then store BA and STEQ matrices.
!
! These are the final matrices.
!
	IF(COMPUTE_BA
	1          .AND. WRBAMAT
	1          .AND. .NOT. FLUX_CAL_ONLY
	1          .AND. .NOT. LAMBDA_ITERATION)THEN
	  CALL TUNE(IONE,'BAMAT_WR')
	  CALL STORE_BA_DATA_V3(LU_BA,NION,NUM_BNDS,ND,COMPUTE_BA,FIXED_T,'BAMAT')
	  CALL TUNE(ITWO,'BAMAT_WR')
	END IF
!
! Ends check on GLOBAL_LINE.
!
			END IF
	CALL TUNE(ITWO,'LINE LOOP')
!
!
! Compute the the total line luminosity, and the total dielectronic line
! emission emitted in each shell between i and i+1.
! Not all of this flux will be received by the observer due to continuum
! absorption. The factor of 0.5 arrises from the average of R*R*ZNET in the
! shell. [ 4.1274D-12=(4pi*1.0D+20)/Lsun * 4PI ]
!
	IF(.NOT. XRAYS)THEN
	  XRAY_LUM_TOT(1:ND)=0.0_LDP
	  XRAY_LUM_0P1(1:ND)=0.0_LDP
	  XRAY_LUM_1KEV(1:ND)=0.0_LDP
	END IF
	T1=4.1274E-12_LDP
	T2=1.0E+10_LDP*T1/4.0_LDP/ACOS(-1.0_LDP)
	IF(USE_FIXED_J)THEN
	  DIELUM=1.0E-20_LDP; DEP_RAD_EQ=1.0E-20_LDP; dE_WORK=1.0E-20_LDP
	  RAD_DECAY_LUM=1.0E-20_LDP
	  XRAY_LUM_TOT=1.0E-20_LDP; XRAY_LUM_0P1=0.0_LDP; XRAY_LUM_1KEV=0.0_LDP
	END IF
!
	DO I=1,ND
	  LLUMST(I)=LLUMST(I)*R(I)*R(I)*T1
	  DIELUM(I)=DIELUM(I)*R(I)*R(I)*T1
	  DEP_RAD_EQ(I)=DEP_RAD_EQ(I)*R(I)*R(I)*T1
	  XRAY_LUM_TOT(I)=XRAY_LUM_TOT(I)*R(I)*R(I)*T1
	  XRAY_LUM_0P1(I)=XRAY_LUM_0P1(I)*R(I)*R(I)*T1
	  XRAY_LUM_1KEV(I)=XRAY_LUM_1KEV(I)*R(I)*R(I)*T1
	  dE_WORK(I)=dE_WORK(I)*R(I)*R(I)*T1*CLUMP_FAC(I)
	  RAD_DECAY_LUM(I)=dE_RAD_DECAY(I)*R(I)*R(I)*T2*CLUMP_FAC(I)		!As ergs/cm^3
	  SHOCK_POWER_LUM(I)=dE_SHOCK_POWER(I)*R(I)*R(I)*T2*CLUMP_FAC(I)
	END DO
!
	CALL LUM_FROM_ETA_V2(LLUMST,R,LUM_FROM_ETA_METHOD,ND)
	CALL LUM_FROM_ETA_V2(DIELUM,R,LUM_FROM_ETA_METHOD,ND)
	CALL LUM_FROM_ETA_V2(DEP_RAD_EQ,R,LUM_FROM_ETA_METHOD,ND)
	CALL LUM_FROM_ETA_V2(dE_WORK,R,LUM_FROM_ETA_METHOD,ND)
	CALL LUM_FROM_ETA_V2(RAD_DECAY_LUM,R,LUM_FROM_ETA_METHOD,ND)
	CALL LUM_FROM_ETA_V2(SHOCK_POWER_LUM,R,LUM_FROM_ETA_METHOD,ND)
	CALL LUM_FROM_ETA_V2(XRAY_LUM_TOT,R,LUM_FROM_ETA_METHOD,ND)
	CALL LUM_FROM_ETA_V2(XRAY_LUM_0P1,R,LUM_FROM_ETA_METHOD,ND)
	CALL LUM_FROM_ETA_V2(XRAY_LUM_1KeV,R,LUM_FROM_ETA_METHOD,ND)
!
	IF(PLANE_PARALLEL_NO_V)THEN
	  MECH_LUM(1:ND)=0.0_LDP
	ELSE IF(USE_DJDT_RTE .AND. USE_Dr4JDt)THEN
	  MECH_LUM(1:ND)=0.0_LDP
	ELSE IF(PLANE_PARALLEL)THEN
	  T1=R(ND)*R(ND)*1.0E+05_LDP/SPEED_OF_LIGHT()	!As V in km/s, c in cgs units.
	  DO I=1,ND
	    MECH_LUM(I)=T1*V(I)*(1.0_LDP+SIGMA(I))*K_INT(I)/R(I)
	  END DO
	ELSE IF(USE_J_REL .AND. INCL_REL_TERMS)THEN
	  T1=1.0E+05_LDP/SPEED_OF_LIGHT()			!As V in km/s, c in cgs units.
	  DO I=1,ND
	    T2=1.0_LDP/(1.0_LDP-(T1*V(I))**2)		!Gamma^2
	    T3=SQRT(T2)					!Gamma
!	    WRITE(205,'(3ES16.6)')T1,T2,T3
!	    WRITE(205,'(I5,3ES14.4)')I,J_INT(I),K_INT(I),T1*V(I)*RLUMST(I)/R(I)/R(I)/T3
	    MECH_LUM(I)=T1*R(I)*V(I)*T3*( J_INT(I)-K_INT(I) +
	1          T2*(SIGMA(I)+1.0_LDP)*(K_INT(I)+T1*V(I)*RLUMST(I)/R(I)/R(I)) )
	    RLUMST(I)=T3*(RLUMST(I)+T1*V(I)*J_INT(I)*R(I)*R(I))
	  END DO
	ELSE
	  T1=1.0E+05_LDP/SPEED_OF_LIGHT()	!As V in km/s, c in cgs units.
	  DO I=1,ND
	    MECH_LUM(I)=T1*R(I)*V(I)*(J_INT(I)+SIGMA(I)*K_INT(I))
	  END DO
	END IF
	CALL LUM_FROM_ETA(MECH_LUM,R,ND)
	CALL LUM_FROM_ETA(DJDT_FLUX,R,ND)
!
! Increment the continuum luminosity by the total line luminosity.
!
        T1=0.0_LDP
	T2=0.0_LDP
	DO I=1,ND-1
	  DO J=I,ND-1
	    RLUMST(I)=RLUMST(I)+LLUMST(J)+DIELUM(J)
	  END DO
          T1=T1+LLUMST(I)
	  T2=T2+DIELUM(I)
	END DO
	CALL GEN_ASCI_OPEN(LU_FLUX,'OBSFLUX','OLD','APPEND',' ',IZERO,IOS)
	  IF(IOS .NE. 0)THEN
	    WRITE(LUER,*)'Error opening OBSFLUX to output Rec emission'
	    WRITE(LUER,*)'IOS=',IOS
	  END IF
	  IF(USE_J_REL)CALL WRITV(RLUMST,ND,'Luminosity [g.r^2.H + beta.g.r^2.J]',LU_FLUX)
	  IF(SUM(DIELUM) .NE. 0.0_LDP)CALL WRITV(DIELUM,ND,
	1    'Dielectronic and Implicit Recombination Line Emission',LU_FLUX)
	  IF(SUM(LLUMST) .NE. 0.0_LDP)CALL WRITV(LLUMST,ND,'Line Emission',LU_FLUX)
	  CALL WRITV(MECH_LUM,ND,'Mechanical Luminosity',LU_FLUX)
	  IF(SUM(de_WORK) .NE. 0.0_LDP)CALL WRITV(dE_WORK,ND,'Internal/adiabatic term',LU_FLUX)
	  IF(SUM(DJDt_FLUX) .NE. 0.0_LDP)CALL WRITV(DJDt_FLUX,ND,'Flux arrising from Dr^3J/Dt term',LU_FLUX)
          IF(SUM(SHOCK_POWER_LUM) .NE. 0.0_LDP)
	1      CALL WRITV(SHOCK_POWER_LUM,ND,'Energy deposited locally by the shock',LU_FLUX)
	  IF(SUM(RAD_DECAY_LUM) .NE. 0.0_LDP)
	1     CALL WRITV(RAD_DECAY_LUM,ND,'Energy deposited locally due to radioactive decay',LU_FLUX)
	  CALL WRITV(DEP_RAD_EQ,ND,'Departure from Rad Equilibrium Correction',LU_FLUX)
	  CALL WRITV(RLUMST,ND,'Total Radiative Luminosity',LU_FLUX)
	  IF(SUM(XRAY_LUM_TOT) .NE. 0.0_LDP)CALL WRITV(XRAY_LUM_TOT,ND,'Total Shock Luminosity (Lsun)',LU_FLUX)
!
! Include the machanical luminosity imparted to the wind by the radiation
! field in the total luminosity, and subtract out radioactive energy deposition..
!
! Altered: 28_Feb-2009: Changed J to I in dE_RAD_DECAY.
! Altered: 06-Dec-2019: Normlaize in opposite directions for stars and SN.
!
	  T3=0.0_LDP
	  IF(SN_MODEL)THEN
	    DO I=1,ND-1
	      T3=T3+SHOCK_POWER_LUM(I)+RAD_DECAY_LUM(I)-MECH_LUM(I)-DJDT_FLUX(I)-dE_WORK(I)
	      RLUMST(I+1)=RLUMST(I+1) + T3
	    END DO
	  ELSE
	    DO I=ND-1,1,-1
	      T3=T3+MECH_LUM(I)+DJDT_FLUX(I)+dE_WORK(I)-RAD_DECAY_LUM(I)-SHOCK_POWER_LUM(I)
	      RLUMST(I)=RLUMST(I) + T3
	    END DO
	  END IF
	  CALL WRITV(RLUMST,ND,'Luminosity Check (not observed luminosity)',LU_FLUX)
!
	  IF(SN_MODEL)THEN
	    TA(1:ND)=RLUMST(1:ND)/RLUMST(2)
	    CALL WRITV(TA,ND,'Normalized luminosity check (normalized by L[2])',LU_FLUX)
	  ELSE
	    TA(1:ND)=RLUMST(1:ND)/RLUMST(ND)
	    CALL WRITV(TA,ND,'Normalized luminosity check (normalized by L[ND])',LU_FLUX)
	    IF(.NOT. USE_FIXED_J)THEN
	      DO I=ROSS_PHOT_DPTH_INDX,ND
	        IF(TA(I) .LT. 0.5_LDP .OR. TA(I) .GT. 2.0_LDP)THEN
	          WRITE(6,*)'You have poor flux accuracy in the inner region of the model'
	          WRITE(6,*)'You should restart you model changing the input options or input files'
	          WRITE(6,*)'Some normalized luminosities are out by a factor of 2'
	          WRITE(6,*)'You should check OBSFLUX'
	          IF(STOP_IF_MAJOR_WARNING)STOP
	        ELSE IF(TA(I) .LT. 0.8_LDP .OR. TA(I) .GT. 1.25_LDP)THEN
	          WRITE(6,*)'You have poor flux accuracy in the inner region of the model'
	          WRITE(6,*)'You may need to restart you model changing the input options or input files'
	          WRITE(6,*)'Some normalized luminosities are out by 25%'
	          WRITE(6,*)'You should check OBSFLUX'
	        END IF
	       END DO
	    END IF
      	  END IF
!
	  T3=0.0_LDP
	  IF(SN_MODEL)THEN
	    DO I=1,ND-1
	      T3=T3-DEP_RAD_EQ(I)
	      RLUMST(I+1)=RLUMST(I+1) + T3
	    END DO
	  ELSE
	    DO I=ND-1,1,-1
	      T3=T3+DEP_RAD_EQ(I)
	      RLUMST(I)=RLUMST(I) + T3
	    END DO
	  END IF
	  CALL WRITV(RLUMST,ND,'Consistency check (include dep. from rad. equil.)',LU_FLUX)
!
	  WRITE(LU_FLUX,'(A)')' '
	  WRITE(LU_FLUX,'(A,T60,1PE12.4)')'Total Line luminosity:',T1
	  WRITE(LU_FLUX,'(A,T60,1PE12.4)')
	1   'Total Dielectronic and Implicit Recombination Luminosity:',T2
	  WRITE(LU_FLUX,'(A,T60,1PE12.4)')'Total Mechanical Luminosity:',SUM(MECH_LUM)
	  WRITE(LU_FLUX,'(A,T60,1PE12.4)')'            Total DJDT_FLUX:',SUM(DJDT_FLUX)
	  WRITE(LU_FLUX,'(A,T60,1PE12.4)')'Total Rad. decay luminosity:',SUM(RAD_DECAY_LUM)
	  WRITE(LU_FLUX,'(A,T60,1PE12.4)')'              Total dE_WORK:',SUM(dE_WORK)
!
! The second XRAY flux printed is the OBSERVED XRAY luminosity. Its should be very similar
! to the earlier value for optically thin winds, and assuming that the star is not hot
! enough to act as its own source of X-rays.
!
	  T1=LUM
	  IF(SN_MODEL .AND. .NOT. USE_FIXED_J)T1=RLUMST_BND
	  WRITE(LU_FLUX,'(A,T60,ES12.4)')'Total Shock Luminosity (Lsun):',SUM(XRAY_LUM_TOT)
	  WRITE(LU_FLUX,'(A,T60,2ES12.4)')'Emitted & observed X-ray Luminosity (> 0.1 keV, Lsun) :',
	1                                     SUM(XRAY_LUM_0P1),OBS_XRAY_LUM_0P1
	  WRITE(LU_FLUX,'(A,T60,2ES12.4)')'Emitted & observed X-ray Luminosity (> 1 keV, Lsun):',
	1                                     SUM(XRAY_LUM_1KEV),OBS_XRAY_LUM_1KEV
	  WRITE(LU_FLUX,'(A,T60,2ES12.4,3X,A,ES11.4,A)')
	1                                 'Emitted & observed X-ray Luminosity (> 0.1 keV, Lstar) :',
	1                                     SUM(XRAY_LUM_0P1)/T1,OBS_XRAY_LUM_0P1/T1,
	1                                     '(Lstar[CMF]=',T1,')'
	  WRITE(LU_FLUX,'(A,T60,2ES12.4)')'Emitted & observed X-ray Luminosity (> 1 keV, Lstar):',
	1                                     SUM(XRAY_LUM_1KEV)/T1,OBS_XRAY_LUM_1KEV/T1
	CLOSE(UNIT=LU_FLUX)
!
! Quick and dirty way of ensuring people don't take notic of OBSFLUX when USE_FIXED_J is TRUE.
!
	IF(USE_FIXED_J)THEN
	  CALL GEN_ASCI_OPEN(LU_FLUX,'OBSFLUX','OLD',' ',' ',IZERO,IOS)
	  WRITE(LU_FLUX,'(///,A)')'THIS FILE IS USELESS WHEN USE_FIXED_J is TRUE'
	  CLOSE(UNIT=LU_FLUX)
	END IF
!
! Because of the use of SL's, it is possible that a error in Luminosity
! can occur at depth, particulary in SN models where line escape is
! enhanced because of the velocity field. TA provides an estimate of
! this error. This error is not relevant in the outer regions.
!
	IF(LST_ITERATION .AND. WRITE_RATES)THEN
	  DO I=1,ND
	    TA(I)=4.1274E-12_LDP*(STEQ_T_NO_SCL(I)-STEQ_T_SCL(I))*R(I)*R(I)
	  END DO
	  CALL LUM_FROM_ETA(TA,R,ND)
	  WRITE(LU_HT,'(//,A)')' Estimated error in L due to use of SLs'
	  WRITE(LU_HT,'(/,(1X,1P,5E12.4))')(TA(I), I=1,ND)
	END IF
!
! Output R, V and the Langrangian coordiante to the EDDACTOR file.
! If we adjust R, these values are consistent with the old grid --
! not the current grid.
!
          CALL OUT_RV_TO_EDDFACTOR(R,V,LANG_COORD,ND,
	1        REXT,VEXT,LANG_COORDEXT,NDEXT,
	1        ACCESS_F,'EDDFACTOR',LU_EDD)
!
! Insure Eddington factor file is closed, and indicate all f's successfully
! computed. If COMPUTE_EDDFAC is true we can safely write to record 5
! as file must have new format.
!
	T1=1.0_LDP
	IF(COMPUTE_EDDFAC)WRITE(LU_EDD,REC=FINISH_REC)T1
!
! One-line summary of the iteration-1 f-convergence warnings counted
! in COMP_J_BLANK (SUP_FCONV_IT1). The max residual shows whether
! the suppressed set was marginal (~ACC_F) or real.
!
	IF(FCONV_SUPPRESSED_CNT .GT. 0)THEN
	  WRITE(TMP_STRING,'(A,I6,A,1P,E10.3)')
	1    'Possible error converging f:',FCONV_SUPPRESSED_CNT,
	2    ' warnings suppressed on iteration 1; max T1=',
	3    FCONV_SUPPRESSED_MAX
	  CALL ILF_TAG(LUER,'WARN','F-ITER',TRIM(TMP_STRING))
	END IF
	FCONV_SUPPRESSED_CNT=0
	FCONV_SUPPRESSED_MAX=0.0_LDP
!
! Total f-iteration cap exits for this great iteration, all iterations
! (the suppressed iteration-1 subset is included in this count). A
! nonzero census means some frequencies left an unconverged
! electron-scattering source in the rates used by the SE solve.
!
	IF(FCONV_CAP_CNT .GT. 0)THEN
	  WRITE(TMP_STRING,'(A,I6,A,1P,E10.3)')
	1    'f-iteration cap exits this iteration:',FCONV_CAP_CNT,
	2    '  max |dF| at exit=',FCONV_CAP_T1
	  CALL ILF_TAG(LUER,'WARN','F-ITER',TRIM(TMP_STRING))
	END IF
!
! edited 25-Nov-2026: save the census for the converged-exit gate
! before the per-iteration reset. A nonzero saved count means the
! rates the SE solve just consumed still carry an unconverged
! electron-scattering source, so CONV_EXIT_MET must not release on
! this iteration. FCONV_SUPPRESSED_CNT is deliberately not saved:
! the suppressed iteration-1 warnings are a subset of this census,
! and the gate measures the physical event (a capped exit), not
! the print policy.
!
	FCONV_CAP_IT_CNT=FCONV_CAP_CNT
	FCONV_CAP_IT_T1=FCONV_CAP_T1
	FCONV_CAP_CNT=0
	FCONV_CAP_T1=0.0_LDP
	FLUSH(UNIT=LU_EDD)
	IF(.NOT. COHERENT_ES)CLOSE(UNIT=LU_ES)
	COMPUTE_JEW=.FALSE.
	COMPUTE_EDDFAC=.FALSE.
!
! IF we are doing a FLUX computation only we do not corrupt the SCTRMEP file
! or the BA matrix. We also do not output th populations. This can be done
! quickly by setting FLUX_CAL_ONLY=.FALSE. and putting N_ITS=0.
!
	IF(FLUX_CAL_ONLY .AND. RD_COHERENT_ES)THEN
	   WRITE(LUER,*)'Stopping CMFGEN as finished FLUX calculation.'
	   WRITE(LUER,*)'For a FLUX calculation we do 1 iteration only'
	   STOP
!
! Compute the convolution of J with the electron redistribution function.
! May need to compute a flux spectrum sveral times in order for e.s.
! redistributon to be correctly allowed for.
! RD_NU and ALLOW_UNEQUAL_FREQ are both set to FALSE. Note that TEXT and NDEXT
! contain T and ND when ACCURATE is FALSE.
!
	 ELSE IF(FLUX_CAL_ONLY .AND. .NOT. RD_COHERENT_ES)THEN
	   COHERENT_ES=RD_COHERENT_ES
	   I=SIZE(VJ)
	   CALL COMP_J_CONV_V2(VJ,I,NU,TEXT,NDEXT,NCF,LU_EDD,'EDDFACTOR',
	1             EDD_CONT_REC,L_FALSE,L_FALSE,LU_ES,'ES_J_CONV')
!
! Close units 2 and 16 to force writing of information.
!
	   CLOSE(UNIT=LUER)
	   CLOSE(UNIT=LU_SE)
	   CALL GEN_ASCI_OPEN(LUER,'OUTGEN','OLD','APPEND',' ',IZERO,IOS)
	   CALL GEN_ASCI_OPEN(LU_SE,'STEQ_VALS','OLD','APPEND',' ',IZERO,IOS)
!
! Now do another iteration. We continue to iterate so that the accuracy of
! RJ_ES is improved (i.e. to allow for multiple scattering). The number of
! iterations is set by NUM_ITS_TO_DO in the input file.
!
	   IF(.NOT. LST_ITERATION)GOTO 20000
	   STOP
	END IF
!
	CALL WR2D_V2(STEQ_T,IONE,ND,'Radiative Equlibrium Equation','&',L_TRUE,LU_SE)
	IF(USE_ELEC_HEAT_BAL .OR. COMP_STEQ_T_EHB)THEN
	  DO ID=1,NION
	    STEQ_T_EHB=STEQ_T_EHB+SE(ID)%T_EHB
	  END DO
	  CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'Electron Energy Balance Equation','%',L_TRUE,LU_SE)
	  IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	    CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After BF update','%',L_TRUE,LU_T_EHB)
	  END IF
	ELSE
	  STEQ_T_EHB=0.0_LDP
	  CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'Electron Energy Balance Equation (not computed)','%',L_TRUE,LU_SE)
	END IF
!
! 
! Reread in BA array if we are not to compute it. There should be no problem
! with this read since it has previously been read in. This double reading
! is necessary to save a rewrite of the STEQ*** routines.
!
	IF(.NOT. COMPUTE_BA)THEN
	  CALL READ_BA_DATA_V3(LU_BA,NION,NUM_BNDS,ND,COMPUTE_BA,FIXED_T,SUCCESS,'BAMAT')
	  IF(.NOT. SUCCESS)THEN
	    WRITE(LUER,*)'Major Error - cant read BA File'
	    WRITE(LUER,*)'Previously read successfully - before continuum loop'
	    STOP
	  END IF
	END IF
!
! edited 30-Sep-2026: export the outer/inner luminosity
! ratio to SOLVE_FOR_POPS for the ITER_SUM / ITER_HISTORY / GS_STATE
! diagnostics -- RLUMST lives in RADIATION_MOD and is not visible
! there. Diagnostic only; a stale value on an aborted iteration is
! harmless.
!
	IF(ABS(RLUMST(ND)) .GT. 1.0E-30_LDP)
	1    LUM_RATIO_OI=RLUMST(1)/RLUMST(ND)
! LUM_OUT_ABS feeds the SOLVE_FOR_POPS runaway detector; the ratio
! alone degenerates to ~0 when the inner luminosity pegs at zero
! during a divergence (L_inner=0 while outer->6E28).
	LUM_OUT_ABS=ABS(RLUMST(ND))
!
	CALL TUNE(IONE,'SOLVE_FOR_POPS')
	CALL SOLVE_FOR_POPS(POPS,NT,NION,ND,NC,NP,NUM_BNDS,DIAG_INDX,
	1      MAXCH,MAIN_COUNTER,IREC,LU_SE,LUSCR,LST_ITERATION)
	IF(LAST_NG .EQ. MAIN_COUNTER)NUM_ITS_TO_DO=MAX(2,NUM_ITS_TO_DO)
	CALL TUNE(ITWO,'SOLVE_FOR_POPS')
!
! If we have changed the R grid, we need to recompute the angular quadrature weitghts,
! and put the atom density ect on the new radius grid.
!
	IF(REVISE_R_GRID .AND. R_GRID_REVISED)THEN
	  CALL SET_ANG_QW_V2(R,NC,ND,NP,REXT,NCEXT,NDEXT,NPEXT,
	1                 R_PNT_SRCE,NC_PNT_SRCE,TRAPFORJ,ACCURATE)
!
! Compute CLUM_FAC(1:ND) which allow for the possibility that the wind is
! clumped. At the sime time, we compute the vectors which give the density,
! the atom density, and the species density at each depth.
! The new call replaces the interpolation done in
!				  CALL ADJUST_DEN_VECS(R_OLD,ND)
!
	  CALL SET_ABUND_CLUMP(MEAN_ATOMIC_WEIGHT,ABUND_SUM,LUER,ND)
!
! Need to update the electron non-thermal spectrum on the new grid.
!
	  IF(TREAT_NON_THERMAL_ELECTRONS)NT_ITERATION_COUNTER=0
	END IF

! 
!
! Store populations back into individual arrays. At present, program stops
! if an error occurs in the NG acceleration. Could be changed by doing
! the conversion below before the NG call. If the NG accelerate worked,
! we would do the conversion again. IF it failed, we would do the
! reverse conversion (as POPS might be corrupted).
!
	DO ID=1,NUM_IONS-1
	  CALL POPTOION(POPS, ATM(ID)%XzV, ATM(ID)%DXzV,ED,T,
	1    ATM(ID)%EQXzV, ATM(ID)%NXzV, NT, ND, ATM(ID)%XzV_PRES)
	END DO
!
! We have now store the revised populations back in their individual
! storage locations. For some species we have 2 atomic models. For these
! species we need to take the super-level populations and compute:
!
! 1. The LTE population off all level ls in the FULL atom.
! 2. The population off all levels in the FULL atom.
! 3. The LTE population off all super-levels.
!
! This is done by the include file SUP_TO_FULL which calls the subroutine
! SUP_TO_FULL.FOR
!
! We first, however, need to compute the ion population at each depth.
! These are required when evaluation the occupation probabilities.
!
	DO J=1,ND
	  POPION(J)=0.0_LDP
	  DO I=1,NT
	    IF(Z_POP(I) .GT. 0.01_LDP)POPION(J)=POPION(J)+POPS(I,J)
	  END DO
	END DO
!
! Revise vector constants for evaluating the level dissolution. These
! constants are the same for all species. These are stored in a common block,
! and are required by SUP_TO_FULL and LTE_POP_WLD.
!
	CALL COMP_LEV_DIS_BLK(ED,POPION,T,DO_LEV_DISSOLUTION,ND)
!
	CALL SUP_TO_FULL_V4(POPS,Z_POP,DO_LEV_DISSOLUTION,ND,NT)
!	INCLUDE 'SUP_TO_FULL_V4.INC'
!
! Perform a revision to th hydrostatic structure of the atmosphere. If we have changed the
! R grid, we need to recomput the angular quadrature weitghts, and put the atom density etc
! on the new radius grid.
!
	DONE_HYDRO_REVISION=.FALSE.
	IF(DO_HYDRO)THEN
	  K=MAIN_COUNTER
	  CALL DO_CMF_HYDRO_V2(POPS,LUM,TEFF,LOGG,STARS_MASS,RP,RMAX,RMDOT,VINF,V_BETA1,
	1          PRESSURE_VTURB,PLANE_PARALLEL,PLANE_PARALLEL_NO_V,
	1          K,DONE_HYDRO_REVISION,NC,ND,NP,NT)
!	  IF(DON_HYDRO_REVISION)
!	    MAIN_COUNTER=MAIN_COUNTER+1
!	    CALL SCR_RITE_V2(R,V,SIGMA,POPS,IREC,MAIN_COUNTER,RITE_N_TIMES,
!	1 LAST_NG,WRITE_RVSIG,NT,ND,LUSCR,NEWMOD)
!	  END IF
	END IF
	IF(.TRUE. .AND. .NOT. DONE_HYDRO_REVISION)THEN
	  R_OLD(1:ND)=R(1:ND)
	  CALL DO_WIND_VEL_V1(R,V,SIGMA,CLUMP_FAC,STARS_MASS,CHK,MAIN_COUNTER,ND)
	END IF
!
! Keep SIGMA_TRUE consistent with the revised R and V (DO_NONMONO_SOB,
! DO_NONMONO_KNOP).
!
	IF(DONE_HYDRO_REVISION .OR. CHK)
	1      CALL RECOMPUTE_SIGMA_TRUE(SIGMA_TRUE,SIGMA,R,V,ND)
!
	IF(DONE_HYDRO_REVISION .OR. CHK)THEN
	    LAMBDA_ITERATION=.TRUE.
            FIXED_T=.TRUE.
	    FIX_IMPURITY=.FALSE.
	    COMPUTE_BA=.TRUE.
	    MAIN_COUNTER=MAIN_COUNTER+1
	    IF(LST_ITERATION .AND. WRITE_RATES)THEN
	      LST_ITERATION=.FALSE.
	      CLOSE(LU_NET); CLOSE(LU_DR); CLOSE(LU_EW)
	      CLOSE(LU_HT); CLOSE(LU_NEG)
	    END IF
	    IF(ACCURATE)THEN
	      I=ND-DEEP
	      CALL REXT_COEF_V2(REXT,COEF,INDX,NDEXT,R,POS_IN_NEW_GRID,
	1              ND,NPINS,L_TRUE,I,ST_INTERP_INDX,END_INTERP_INDX)
	      TA(1:ND)=1.0_LDP	!TEXT not required, T currently zero
	      CALL EXTEND_VTSIGMA(VEXT,TEXT,SIGMAEXT,COEF,INDX,NDEXT,V,TA,SIGMA,ND)
              VDOP_VEC_EXT(1:NDEXT)=12.85_LDP*SQRT( TDOP/AMASS_DOP + (VTURB/12.85_LDP)**2 )
	    END IF
	    CALL SET_ANG_QW_V2(R,NC,ND,NP,REXT,NCEXT,NDEXT,NPEXT,
	1                      R_PNT_SRCE,NC_PNT_SRCE,TRAPFORJ,ACCURATE)
	    CALL SET_ABUND_CLUMP(MEAN_ATOMIC_WEIGHT,ABUND_SUM,LUER,ND)
	    IF(DONE_HYDRO_REVISION)THEN
	      CALL GREY_T_ITERATE(POPS,Z_POP,NU,NU_EVAL_CONT,FQW,
	1            LUER,LUIN,NC,ND,NP,NT,NCF,N_LINE_FREQ,MAX_SIM)
	    ELSE
	      CALL WIND_SCALE_POPS_V1(POPS,R_OLD,Z_POP,DO_LEV_DISSOLUTION,ND,NT)
	    END IF
	    CALL SCR_RITE_V2(R,V,SIGMA,POPS,IREC,MAIN_COUNTER,RITE_N_TIMES,
	1                LAST_NG,WRITE_RVSIG,NT,ND,LUSCR,SCRWF)
	    IF(SCRWF)WRITE(LUER,'(A)')
	1    'ERROR: SCR_RITE_V2 reported WRITFAIL -- SCRTEMP/POINT'//
	2    ' checkpoint is torn; a requeue resumes the LAST clean'//
	3    ' record, not this one.'
	END IF
!
! Match the mode controller's applied-change metric for administrative
! 50-percent gates. [DO_NONMONO_KNOP] uses applied MAXCH_CTRL; SOB and
! the default path retain raw MAXCH because MAXCH_CTRL equals MAXCH.
	IF(DO_CLUMP_MODEL .AND. MAXCH_CTRL .LT. 50.0_LDP .AND.
	1   .NOT. JFNK_UNCONVERGED_COMMIT .AND. .NOT. FIXED_T .AND.
	2   LAST_LAMBDA .NE. MAIN_COUNTER)THEN
	  CALL AUTO_CLUMP_REV(POPS,CLUMP_LAW,CLUMP_PAR,N_CLUMP_PAR,CHK,ND,NT,LUIN)
	  IF(CHK)THEN
	    CALL SET_ABUND_CLUMP(MEAN_ATOMIC_WEIGHT,ABUND_SUM,LUER,ND)
	    CALL SCR_RITE_V2(R,V,SIGMA,POPS,IREC,MAIN_COUNTER,RITE_N_TIMES,
	1                LAST_NG,WRITE_RVSIG,NT,ND,LUSCR,SCRWF)
	    IF(SCRWF)WRITE(LUER,'(A)')
	1    'ERROR: SCR_RITE_V2 reported WRITFAIL -- SCRTEMP/POINT'//
	2    ' checkpoint is torn; a requeue resumes the LAST clean'//
	3    ' record, not this one.'
	    LAMBDA_ITERATION=.TRUE.
            FIXED_T=.TRUE.
	    RD_FIX_T=.TRUE.
	    FIX_IMPURITY=.FALSE.
	    COMPUTE_BA=.TRUE.
	    MAIN_COUNTER=MAIN_COUNTER+1
	    MAXCH=200
	    IF(LST_ITERATION .AND. WRITE_RATES)THEN
	      LST_ITERATION=.FALSE.
	      CLOSE(LU_NET); CLOSE(LU_DR); CLOSE(LU_EW)
	      CLOSE(LU_HT); CLOSE(LU_NEG)
	    END IF
	  END IF
	END IF
!
! Initialize pointer file for storage of BA matrix.
!
	I=-1000
	CALL INIT_BA_DATA_PNT_V3(LU_BA,NION,NUM_BNDS,ND,COMPUTE_BA,FIXED_T,'BAMAT')
	CLOSE(UNIT=LU_EDD)
!
!
! 
!
! Compute the convolution of J with the electron redistribution function.
! Fist neeed to UPDATE TEXT because of the linearization. We need TEXT for
! convolving J with the electron scattering redistribution function.
! VEXT and SIGMAEXT have already been computed.
!
	TEXT(1:ND)=T(1:ND)
	IF(ACCURATE)THEN
	  CALL EXTEND_VTSIGMA(VEXT,TEXT,SIGMAEXT,COEF,INDX,NDEXT,
	1        V,T,SIGMA,ND)
	END IF
	COHERENT_ES=RD_COHERENT_ES
	IF(.NOT. COHERENT_ES)THEN
	  I=SIZE(VJ)
	  CALL COMP_J_CONV_V2(VJ,I,NU,TEXT,NDEXT,NCF,LU_EDD,'EDDFACTOR',
	1             EDD_CONT_REC,L_FALSE,L_FALSE,LU_ES,'ES_J_CONV')
	END IF
!
! 
! Output brief summary of the model. This is to facilate the creation
! of compact model logs.
!
	IF(LST_ITERATION)THEN
!
	  CALL GEN_ASCI_OPEN(LUMOD,'MOD_SUM','UNKNOWN',' ',' ',IZERO,IOS)
!
	  WRITE(LUMOD,'(/,''Model Started on:'',15X,(A))')TIME
	  CALL DATE_TIME(TIME)
	  WRITE(LUMOD,'(''Model Finalized on:'',13X,(A))')TIME
	  WRITE(LUMOD,'(''Main program last changed on:'',3X,(A))')PRODATE
	  WRITE(LUMOD,'()')
!
	  STRING=' '
	  NEXT_LOC=1
	  CALL WR_INT_INFO(STRING,NEXT_LOC,'ND',ND)
	  CALL WR_INT_INFO(STRING,NEXT_LOC,'NC',NC)
	  CALL WR_INT_INFO(STRING,NEXT_LOC,'NP',NP)
	  CALL WR_INT_INFO(STRING,NEXT_LOC,'NT',NT)
	  WRITE(LUMOD,'(A)')TRIM(STRING)
!
	  STRING=' '
	  NEXT_LOC=1
	  CALL WR_INT_INFO(STRING,NEXT_LOC,'NUM_BNDS',NUM_BNDS)
	  CALL WR_INT_INFO(STRING,NEXT_LOC,'NCF',NCF)
	  CALL WR_INT_INFO(STRING,NEXT_LOC,'NLINES',N_LINE_FREQ)
	  WRITE(LUMOD,'(A)')TRIM(STRING)
	  WRITE(LUMOD,'(A)')' '
!
! Output brief summary of atomic models.
!
	  DO ISPEC=1,NUM_SPECIES
	    STRING=' '
	    DO ID=SPECIES_BEG_ID(ISPEC),SPECIES_END_ID(ISPEC)
	      IF(ATM(ID)%XzV_PRES)THEN
	       CALL WR_SL_INFO(STRING,ATM(ID)%NXzV,ATM(ID)%NXzV_F,
	1                        ATM(ID)%ZXzV,ION_ID(ID),LUMOD)
	      END IF
	    END DO
	    IF(STRING .NE. ' ')WRITE(LUMOD,'(A)')TRIM(STRING)
	  END DO
	  WRITE(LUMOD,'(A)')' '
!
! Output stellar parameters.
!
	  STRING=' '
	  NEXT_LOC=1
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'L*',LUM)
	  T1=RMDOT/3.02286E+23_LDP
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'Mdot',T1)
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'R*  ',RP)
	  T1=RMAX/RP   ; CALL WR_VAL_INFO(STRING,NEXT_LOC,'RMAX/R*',T1)
	  WRITE(LUMOD,'(A)')TRIM(STRING)
!
! Compute the Radius and Velocity at Tau=10, and at Tau=2/3.
!
	  TCHI(1:ND)=ROSS_MEAN(1:ND)*CLUMP_FAC(1:ND)
	  CALL DERIVCHI(dCHIdR,TCHI,R,ND,METHOD)
          CALL NORDTAU(DTAU,TCHI,R,R,dCHIdR,ND)
	  TA(1:ND)=0.0_LDP ; DO I=2,ND ; TA(I) = TA(I-1)+DTAU(I-1) ; END DO
	  TB(1)=MIN(2.0_LDP/3.0_LDP,TA(ND))  ; TB(2)=MIN(10.0_LDP,TA(ND))
	  TB(3)=MIN(20.0_LDP,TA(ND))
	  CALL MON_INTERP(TC,ITHREE,IONE,TB,ITHREE,R,ND,TA,ND)
	  CALL MON_INTERP(AV,ITHREE,IONE,TB,ITHREE,V,ND,TA,ND)
!
	  LUM_FOR_TEFF=LUM
	  IF(SN_MODEL)LUM_FOR_TEFF=RLUMST_BND
!
! Output summary of Teff, R, and V at RSTAR, Tau=10, and TAU=2/3.
! For a plane-parallel atmosphere, R(ND) defines Teff.
!
	  NEXT_LOC=1  ;   STRING=' '
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'Tau',TA(ND))
	  T1=1.0E+10_LDP*RP/RAD_SUN() ; CALL WR_VAL_INFO(STRING,NEXT_LOC,'R*/Rsun',T1)
	  T1=TEFF_SUN()*(ABS(LUM_FOR_TEFF)/T1**2)**0.25_LDP					!ABS for SN
	  IF(PLANE_PARALLEL_NO_V .OR. PLANE_PARALLEL)THEN
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Teff(K)',T1)
	  ELSE
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'T*(K)',T1)
	  END IF
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'V(km/s)',V(ND))
	  IF(DO_HYDRO)THEN
	    T1=LOG10(1.0E-20_LDP*GRAVITATIONAL_CONSTANT()*STARS_MASS*MASS_SUN()/RP/RP)
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Log g',T1)
	  END IF
	  WRITE(LUMOD,'(A)')TRIM(STRING)
!
	  IF(TA(ND) .GT. 20.0_LDP .AND. .NOT. (PLANE_PARALLEL_NO_V .OR. PLANE_PARALLEL) )THEN
	    NEXT_LOC=1  ;   STRING=' '
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Tau',TB(3))		!20.0D0
	    T1=1.0E+10_LDP*TC(3)/RAD_SUN()
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'R /Rsun',T1)
	    T1=TEFF_SUN()*(ABS(LUM_FOR_TEFF)/T1**2)**0.25_LDP
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Teff(K)',T1)
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'V(km/s)',AV(3))
	    IF(DO_HYDRO)THEN
	      T1=LOG10(1.0E-20_LDP*GRAVITATIONAL_CONSTANT()*STARS_MASS*MASS_SUN()/TC(3)/TC(3))
	      CALL WR_VAL_INFO(STRING,NEXT_LOC,'Log g',T1)
	    END IF
	    WRITE(LUMOD,'(A)')TRIM(STRING)
	  END IF
!
	  IF(TA(ND) .GT. 10.0_LDP .AND. .NOT. (PLANE_PARALLEL_NO_V .OR. PLANE_PARALLEL) )THEN
	    NEXT_LOC=1  ;   STRING=' '
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Tau',TB(2))		!10.0D0
	    T1=1.0E+10_LDP*TC(2)/RAD_SUN()
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'R /Rsun',T1)
	    T1=TEFF_SUN()*(ABS(LUM_FOR_TEFF)/T1**2)**0.25_LDP
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Teff(K)',T1)
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'V(km/s)',AV(2))
	    IF(DO_HYDRO)THEN
	      T1=LOG10(1.0E-20_LDP*GRAVITATIONAL_CONSTANT()*STARS_MASS*MASS_SUN()/TC(2)/TC(2))
	      CALL WR_VAL_INFO(STRING,NEXT_LOC,'Log g',T1)
	    END IF
	    WRITE(LUMOD,'(A)')TRIM(STRING)
	  END IF
!
	  IF(TA(ND) .GT. 0.67_LDP .AND. .NOT. (PLANE_PARALLEL_NO_V .OR. PLANE_PARALLEL) )THEN
	    NEXT_LOC=1  ;   STRING=' '
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Tau',TB(1))		!0.67D0
	    T1=1.0E+10_LDP*TC(1)/RAD_SUN()
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'R /Rsun',T1)
	    T1=TEFF_SUN()*(ABS(LUM_FOR_TEFF)/T1**2)**0.25_LDP
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Teff(K)',T1)
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'V(km/s)',AV(1))
	    IF(DO_HYDRO)THEN
	      T1=LOG10(1.0E-20_LDP*GRAVITATIONAL_CONSTANT()*STARS_MASS*MASS_SUN()/TC(1)/TC(1))
	      CALL WR_VAL_INFO(STRING,NEXT_LOC,'Log g',T1)
	    END IF
	    WRITE(LUMOD,'(A)')TRIM(STRING)
	  END IF
!
	  STRING=' '
	  NEXT_LOC=1
	  T3=V(1)
	  IF(DO_NONMONO_SOB .OR. DO_NONMONO_KNOP)T3=VINF
	  T1=4.9376E+07_LDP*(RMDOT/3.02286E+23_LDP)*T3/LUM
	  T2=8.235E+03_LDP*(RMDOT/3.02286E+23_LDP)*T3*T3/LUM
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'Eta',T1)
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'Ek/L(%)',T2)
	  WRITE(LUMOD,'(A)')TRIM(STRING)
	  WRITE(LUMOD,'(A)')' '
!
! Velocity law information.
!
	  NEXT_LOC=1  ;   STRING=' '
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'Vinf1',VINF1)
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'Beta1',V_BETA1)
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'SCL_HT/RP',SCL_HT)
	  WRITE(LUMOD,'(A)')TRIM(STRING)
!
	  NEXT_LOC=1  ;   STRING=' '
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'VCORE',VCORE)
	  CALL WR_VAL_INFO(STRING,NEXT_LOC,'VPHOT',VPHOT)
	  WRITE(LUMOD,'(A)')TRIM(STRING)
	  IF(VELTYPE .EQ. 6)THEN
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Vinf2',VINF2)
	    CALL WR_VAL_INFO(STRING,NEXT_LOC,'Beta2',V_BETA2)
	    WRITE(LUMOD,'(A)')TRIM(STRING)
	    WRITE(LUMOD,'(A)')' '
	  END IF
!
! Output abundance information.
!
	  DO ISPEC=1,NUM_SPECIES
	    CALL WR_ABUND_INFO_V3(SPECIES(ISPEC),AT_MASS(ISPEC),
	1           AT_ABUND(ISPEC),ABUND_SUM,MEAN_ATOMIC_WEIGHT,
	1           SOL_MASS_FRAC(ISPEC),SOL_ABUND_REF_SET,LUMOD)
	  END DO
!
	  WRITE(LUMOD,'(A)')' '
	  IF(DO_CLUMP_MODEL)THEN
	    WRITE(LUMOD,'(A,A)')
	1            'Running clumped model: ',TRIM(CLUMP_LAW)
	    WRITE(LUMOD,'(A,1PE10.3)')
	1            'Filling factor at boundary is: ',CLUMP_FAC(1)
	    STRING=' '
	    NEXT_LOC=1
	    DO I=1,N_CLUMP_PAR
	      TEMP_CHAR='CL_P_'
	      WRITE(TEMP_CHAR(6:6),'(I1)')I
	      CALL WR_VAL_INFO(STRING,NEXT_LOC,TEMP_CHAR,CLUMP_PAR(I))
	      IF(NEXT_LOC .GT. 80)THEN
	        WRITE(LUMOD,'(A)')TRIM(STRING)
	        STRING=' '
	        NEXT_LOC=1
	      END IF
	    END DO
	    IF(STRING .NE. ' ')WRITE(LUMOD,'(A)')TRIM(STRING)
	    WRITE(LUMOD,'(A)')' '
	  END IF
!
	  WRITE(LUMOD,'(A,1PE10.3)')
	1            'Maximum correcion (%) on last iteration: ',MAXCH
	  CLOSE(LUMOD)
!
	END IF
!
! Check to see if corrections are reasonable.
!
	IF(.NOT. (ABS(MAXCH) .LE. MAX_CHNG_LIM))THEN
	  WRITE(LUER,*)'Error - bad initial population guesses.'
	  WRITE(LUER,*)'Predicted changes are too large. '
	  WRITE(LUER,*)'New populations written to SCRTEMP file.'
	  WRITE(LUER,*)'Edit POINT1 file to recover older populations.'
	  STOP
	END IF
!
! 
9999	CONTINUE
!
! edited 16-Oct-2026: the Stage-B/BA_DEM exit state and the
! converged-exit condition are evaluated here -- before the
! LST_ITERATION split -- so the budgeted-final iteration gets a real
! convergence test. Previously NUM_ITS_TO_DO hit 0 at the top of the
! loop, set LST_ITERATION, and the model wrote out and STOPped without
! ever reaching the exit tests in the ELSE branch (which also required
! NUM_ITS_TO_DO .NE. 0), so a run ending exactly on a converged
! iterate left no record of whether it had converged.
!
! BA_DEM_EXM is the largest correction demanded this solve on rows the
! BA_DEM floors exempted; BA_TR_ABS is the largest committed absolute
! trace change (|dn|/gas). Both are written by SOLVEBA_V13, or by the
! JFNK commit path in JFNK_SOLVE_CORR_V1 (best-effort committed-change
! proxy), and are 0 when the floors are off -- the default path is
! unchanged.
!
! edited 12-Nov-2026: arm on a material exempted demand as
! well as on the absolute trace change. Stage-B rows sit below
! BA_DEM_PFLOOR (1E-30), so even a 100% committed change leaves
! BA_TR_ABS ~1E-37, unreachable below BA_TR_ABSMAX=1E-8 -- the
! absolute leg alone never fired and Stage-B stayed "sweep 0/3 phase
! no" forever while BA_DEM_EXM held at ~18%. The demand leg covers
! the unsaturated material band [MAX(10*EPS,1), BA_SAT_RAW); demand
! below EPS is exempt noise and >= BA_SAT_RAW is the dead-stage class
! that releases the exit instead of arming. BA_TR_ABS remains the
! completion/diagnostic metric.
!
! Same edit, off-state fix: the truth table lives in
! BA_TRACE_EVAL (CONTROL_VARIABLE_MOD), shared with the ITER_SUM
! replica in SOLVE_FOR_POPS. BA_TR_MAXSWP=0 is the master off
! switch and BA_DEM_PFLOOR<=0 disables the demand channel: both now
! set BA_TRACE_OFF, which releases the exit instead of pinning it
! (NEEDED .OR. DONE can never be true with the polish off, so a
! material exempted demand used to hold BA_DEM_EXIT_OK forever).
! BA_TR_ABSMAX=0 disables only the absolute leg -- the demand leg
! still arms Stage-B.
!
	  CALL BA_TRACE_EVAL(BA_TRACE_ACTIVE,BA_TRACE_OFF,
	1    BA_TRACE_NEEDED,BA_TRACE_DONE)
	  BA_TRACE_RELEASE=BA_TRACE_OFF .OR. BA_TRACE_DONE
!
! edited 18-Oct-2026: [BA_EX_RELFRAC] adds a second
! exempted-demand channel. BA_DEM_EXR covers the rows skipped by
! the exit-only relative floor and is released by the same
! small-or-saturated test as BA_DEM_EXM; it is not part of the
! Stage-B set, so the polish budget does not release it. Flag off
! -> BA_DEM_EXR=0 and the test is identical.
! Known limitation (12-Nov-2026): a material unsaturated BA_DEM_EXR
! holds the exit without a bounded release -- the channel is
! exit-only by design, and folding it into Stage-B needs numerical
! validation first. The hold is visible on the 'exempt/trc' row and
! in CONV_EXIT_WHY, never silent.
!
	  BA_DEM_EXIT_OK=(BA_DEM_EXM .LT. MAX(10.0_LDP*EPS,1.0_LDP) .OR.
	1    BA_DEM_EXM .GE. BA_SAT_RAW .OR.
	2    BA_TRACE_NEEDED .OR. BA_TRACE_RELEASE) .AND.
	3    (BA_DEM_EXR .LT. MAX(10.0_LDP*EPS,1.0_LDP) .OR.
	4    BA_DEM_EXR .GE. BA_SAT_RAW)
!
! edited 17-Oct-2026: two new guards. BAACC_PENDING means
! the last FULL solve armed the resacc acceptance test whose verdict
! only exists on the NEXT solve -- exiting now writes a state the
! code itself treats as unjudged (NG refuses to extrapolate from it).
! MAIN_COUNTER=LAST_NG means this call returned the pre-NG demand,
! so the exit would certify an extrapolated state never re-measured.
! (18-Oct-2026: the demand gate uses BA_EX_MAXCH, which equals
! MAXCH when [BA_EX_RELFRAC] is off.)
!
! edited: .NOT. LAM_FIELD_NOT_READY joins the exit conjuncts
! (audit T-01/F-01). BA_EX_MAXCH and BA_DEM_EXIT_OK price the
! population demand only; on the lagged-field routes
! (HAS_LAGGED_FIELD: KNOP, DO_SOB_FG_KNOP, SOB+LAM_ES=F) a quiet
! demand is not proof the lagged radiation field is mature --
! the verdict carries raw immaturity and the N_MATURE/GS_REL_STABLE
! window, and a held field (GS_POPS_HELD alone did not cover a
! GS_FREEZE without GS_HOLD_POPS) or frozen field is not a
! converged one. Set per SOLVE_FOR_POPS call; forced F on stock
! and plain SOB+LAM_ES=T, so those paths are unchanged.
! edited 24-Nov-2026: the conjunct reads the strict
! LAM_FIELD_NOT_CONVERGED -- the same value unless
! KN_LAM_PARTIAL_HANDOFF released the handoff path, in which case
! the exit still waits for the all-ray-FULL fold.
!
! edited 25-Nov-2026: FCONV_CAP_IT_CNT.EQ.0 joins the gate -- a
! frequency that left the f/electron-scattering iteration at the
! pass cap this great iteration left an unconverged ES source in
! the rates the SE solve just used, so a capped iteration is not a
! converged one. The census is saved before the per-iteration
! reset (FCONV_CAP_IT_*, CONTROL_VARIABLE_MOD); the suppressed
! iteration-1 warnings stay excluded -- they are a subset of the
! same census, and the gate reads the physical event.
!
	  CONV_EXIT_MET=( (RD_LAMBDA .AND. .NOT. DO_LAMBDA_AUTO) .OR.
	1    (LAST_LAMBDA .NE. MAIN_COUNTER)) .AND.
	2    .NOT. JFNK_UNCONVERGED_COMMIT .AND. BA_EX_MAXCH .LT. EPS .AND.
	3    BA_DEM_EXIT_OK .AND. .NOT. DONE_HYDRO_REVISION .AND.
	4    .NOT. GS_POPS_HELD .AND. .NOT. BAACC_PENDING .AND.
	5    (MAIN_COUNTER .NE. LAST_NG) .AND. .NOT. LAM_FIELD_NOT_CONVERGED
	6    .AND. BA_RBK_MAX_STREAK .EQ. 0 .AND. BA_QUAR_COUNT .EQ. 0
	7    .AND. FCONV_CAP_IT_CNT .EQ. 0
!
! edited 06-Dec-2026: the masked-streak and quarantine conjuncts.
! A column repeatedly restored out of a partial reject (streak > 0)
! or a parked equation (DO_BA_QUAR) means part of the SE system is
! deliberately held out of the accepted solution -- a converged
! exit on that state would certify a clamped answer, so the exit
! holds until no column is in an active masked streak and no
! equation is quarantined. Mirrored in CONV_EXIT_EVAL
! (LAM_HANDOFF_MOD) for the ITER_SUM replica.
!
! Exit-reason string for the one-time report: a converged exit can be
! clean, ride on a saturated (unsatisfiable) exempted demand, or close
! out with the Stage-B sweep budget spent. Checked in precedence
! order. The "still owed" variant is only reachable on the
! LST_ITERATION path: on a non-final iteration BA_TRACE_NEEDED arms
! BA_STAGEB_ARM below, and .NOT. BA_STAGEB_ARM is part of the
! converged-exit branch's guard, so the branch that prints this
! string can never see BA_TRACE_NEEDED true.
!
	  CONV_EXIT_WHY='clean convergence (MAXCH < EPS, exempted demand small)'
	  IF(BA_DEM_EXR .GE. MAX(10.0_LDP*EPS,1.0_LDP))CONV_EXIT_WHY=
	1    'exit-exempted demand above EPS (BA_DEM_EXR printed; see'//
	2    ' Largest exit-exempted demand lines)'
	  IF(BA_DEM_EXR .GE. BA_SAT_RAW)CONV_EXIT_WHY=
	1    'exit-exempted demand saturated (>= BA_SAT_RAW):'//
	2    ' dead-stage class'
	  IF(BA_DEM_EXM .GE. BA_SAT_RAW)CONV_EXIT_WHY=
	1    'exempted demand saturated (>= BA_SAT_RAW): dead-stage class'
	  IF(BA_TRACE_DONE)CONV_EXIT_WHY=
	1    'Stage-B sweep budget spent with residual trace demand'
	  IF(BA_TRACE_NEEDED)CONV_EXIT_WHY=
	1    'Stage-B trace polish still owed; iteration budget spent'
	  IF(BA_TRACE_OFF .AND.
	1    BA_DEM_EXM .GE. MAX(10.0_LDP*EPS,1.0_LDP))CONV_EXIT_WHY=
	2    'exempted demand held; trace polish disabled'//
	3    ' (BA_TR_MAXSWP<=0 or BA_DEM_PFLOOR<=0)'
!
! edited 25-Nov-2026: distinct reason for the f-iteration cap gate.
! Reachable only on a HELD exit -- a met gate already implies
! FCONV_CAP_IT_CNT=0 -- so this string names why the run stopped
! unconverged on the budget-exhausted branch below.
!
	  IF(FCONV_CAP_IT_CNT .GT. 0)CONV_EXIT_WHY=
	1    'f-iteration cap exits outstanding: unconverged electron'//
	2    '-scattering source left in the rates'
!
! NB - Need GE because of NG acceleration.
!
	IF(LST_ITERATION)THEN
!
	  IF(CONV_EXIT_MET)THEN
! edited 12-Nov-2026: the status line used to print
! "Convergence criteria met" unconditionally on a met gate, which
! contradicted CONV_EXIT_WHY when the met state still owed Stage-B
! (BA_STAGEB_ARM cannot arm on the final budgeted iteration, so a
! needed polish reaches this write with the budget spent). Non-clean
! exits print the reason unconditionally -- a production log must say
! why it stopped.
	    IF(BA_TRACE_NEEDED)THEN
	      WRITE(LUER,'(A)')
	1       ' Iteration budget exhausted with Stage-B trace polish'//
	2       ' still owed; writing trace-limited model state.'
	    ELSE IF(BA_TRACE_DONE .AND.
	1        BA_DEM_EXM .GE. MAX(10.0_LDP*EPS,1.0_LDP))THEN
	      WRITE(LUER,'(A)')
	1       ' Exit gate met with trace-polish budget spent;'//
	2       ' residual exempted demand remains.'
	    ELSE IF(BA_TRACE_OFF .AND.
	1        BA_DEM_EXM .GE. MAX(10.0_LDP*EPS,1.0_LDP))THEN
	      WRITE(LUER,'(A)')
	1       ' Exit gate met with trace polish disabled.'
	    ELSE
	      WRITE(LUER,'(A)')
	1       ' Convergence criteria met on the final budgeted'//
	2       ' iteration; writing converged model state.'
	    END IF
	    WRITE(LUER,'(2A)')
	1     '   exit reason: ',TRIM(CONV_EXIT_WHY)
! edited 04-Dec-2026: converged-exit audit certificate (LAM_HANDOFF_MOD)
! -- the write-time counterpart of the ITER_SUM telemetry: released
! demand classes, parked/masked census, L_out/L_in, fixed-T
! qualifier. Printed unconditionally at the artifact write so the
! record of what 'converged' means travels with the model.
! edited 05-Dec-2026: winner-cell populations for the audit's
! floored/res-per-pop scale columns; -1 flags an ED/T winner
! (no population), and the CONV_EXIT_CLASS artifact below uses
! the same guard. Level variables live in rows 1..NT-2.
	    SE_WIN_POP=-1.0_LDP
	    SE_ACT_POP=-1.0_LDP
	    IF(RES_LOC(1) .GE. 1 .AND. RES_LOC(1) .LE. NT-2 .AND.
	1    RES_LOC(2) .GE. 1 .AND. RES_LOC(2) .LE. ND)
	2    SE_WIN_POP=POPS(RES_LOC(1),RES_LOC(2))
	    IF(RES_LOC_ACT(1) .GE. 1 .AND. RES_LOC_ACT(1) .LE. NT-2 .AND.
	1    RES_LOC_ACT(2) .GE. 1 .AND. RES_LOC_ACT(2) .LE. ND)
	2    SE_ACT_POP=POPS(RES_LOC_ACT(1),RES_LOC_ACT(2))
	    CALL CONV_AUDIT_WRITE(LUER,
	1     (DO_NONMONO_SOB .OR. DO_NONMONO_KNOP),
	2     BA_EX_MAXCH,EPS,BA_DEM_EXM,BA_DEM_EXR,BA_SAT_RAW,
	3     BA_QUAR_COUNT,BA_MASK_N,FCONV_CAP_IT_CNT,
	4     LUM_RATIO_OI,FIXED_T,BA_SE_RES,BA_SE_RES2,
	5     RES_LOC,RES_LOC_ACT,
	6     BA_SE_RES_ACT,SE_WIN_POP,SE_ACT_POP,BA_DEM_PFLOOR)
	  ELSE
	    WRITE(LUER,'(A)')
	1     ' Iteration budget exhausted before convergence;'//
	2     ' writing unconverged model state.'
	    IF(FCONV_CAP_IT_CNT .GT. 0)WRITE(LUER,'(2A)')
	3     '   exit held: ',TRIM(CONV_EXIT_WHY)
	  END IF
!
! edited 05-Dec-2026 (devil's-advocate repair): machine-readable
! reduced-problem class beside the artifact write. OUTGEN prints
! the exit reason, but the artifact carried nothing -- a vault
! mining pass could not tell a clean write from one that fired
! through a release leg without re-reading the whole log. Nonmono
! routes only: stock writes keep their byte-identical file set.
! The class token reuses CONV_MARGIN_EVAL's release-leg
! predicates so the label cannot drift from the gate semantics.
	  IF(DO_NONMONO_SOB .OR. DO_NONMONO_KNOP)THEN
	    CALL CONV_MARGIN_EVAL(EPS,BA_EX_MAXCH,BA_DEM_EXM,BA_DEM_EXR,
	1    BA_SAT_RAW,BA_TRACE_NEEDED,BA_TRACE_DONE,BA_TR_ABS,
	2    BA_TR_ABSMAX,BA_TR_MAXSWP,CX_MGN_ACT,CX_CH_ACT,CX_MGN_REL,
	3    CX_CH_REL,CX_WHY_REL,CX_MGN_TRB)
	    CX_CLASS='clean'
	    IF(.NOT. CONV_EXIT_MET)CX_CLASS='unconverged'
	    IF(CONV_EXIT_MET .AND. (CX_WHY_REL .EQ. 'SAT' .OR.
	1    CX_WHY_REL .EQ. 'trc-need' .OR. CX_WHY_REL .EQ. 'trc-rel'))
	2    CX_CLASS=CX_WHY_REL
	    CALL GEN_ASCI_OPEN(LU_CXC,'CONV_EXIT_CLASS','UNKNOWN',' ',' ',
	1    IZERO,IOS)
	    WRITE(LU_CXC,'(A)')'state='//TRIM(CX_CLASS)
	    WRITE(LU_CXC,'(A)')'exit_reason='//TRIM(CONV_EXIT_WHY)
	    WRITE(LU_CXC,'(A,I0)')'masked_rows=',BA_MASK_N
	    WRITE(LU_CXC,'(A,I0)')'parked_rows=',BA_QUAR_COUNT
	    WRITE(LU_CXC,'(A,I0)')'fcap_rows=',FCONV_CAP_IT_CNT
	    WRITE(LU_CXC,'(A,ES12.4)')'se_residual=',BA_SE_RES
	    WRITE(LU_CXC,'(A,ES12.4)')'se_residual_actionable=',BA_SE_RES_ACT
	    WRITE(LU_CXC,'(A,I0,A,I0)')'se_res_loc=',RES_LOC(1),'@',RES_LOC(2)
	    WRITE(LU_CXC,'(A,I0,A,I0)')'se_res_act_loc=',RES_LOC_ACT(1),'@',
	1    RES_LOC_ACT(2)
	    WRITE(LU_CXC,'(A,L1)')'fixed_t=',FIXED_T
	    WRITE(LU_CXC,'(A,ES12.4)')'lum_out_over_in=',LUM_RATIO_OI
	    CLOSE(LU_CXC)
	  END IF
!
	  CALL TUNE(ITWO,'GIT')
	  CALL TUNE(ITHREE,' ')
!
	  CALL CHECK_IONS_PRESENT(ND,NUM_IONS)
!
! This file is a direct access file and contains the models
! output (i.e. T,density,population levels etc). No longer
! assumes that RVTJ exists (28-Sep-1990). Altered (1-Dec-1991) to be
! an asci file for CRAY/VAX compatibility. NB. Obs may be ZERO if program
! was inadvertently started during the last iteration.
!
	  CALL DATE_TIME(TIME)
!
	  CALL GEN_ASCI_OPEN(LU_POP,'RVTJ','UNKNOWN',' ',' ',IZERO,IOS)
	    FORMAT_DATE='15-Aug-2019'
	    WRITE(LU_POP,'(1X,A,T30,A)')'Output format date:',FORMAT_DATE
	    WRITE(LU_POP,'(1X,A,T30,A)')'Completion of Model:',TIME
	    WRITE(LU_POP,'(1X,A,T30,A)')'Program Date:',PRODATE
!
	    WRITE(LU_POP,'(1X,A,T30,I5)')'ND:',ND
	    WRITE(LU_POP,'(1X,A,T30,I5)')'NC:',NC
	    WRITE(LU_POP,'(1X,A,T30,I5)')'NP:',NP
	    WRITE(LU_POP,'(1X,A,T30,I6)')'NCF:',N_OBS
!
	    WRITE(LU_POP,'(1X,A,T30,1P,E12.5)')'Mdot(Msun/yr):',RMDOT/3.02286D+23
	    WRITE(LU_POP,'(1X,A,T30,1P,E12.5)')'L(Lsun):',LUM
	    WRITE(LU_POP,'(1X,A,T30,1P,E12.5)')'H/He abundance:',AT_ABUND(1)
	    WRITE(LU_POP,'(1X,A,T30,L1)')'Was T fixed?:',RD_FIX_T
	    WRITE(LU_POP,'(1X,A,T30,A)')'Species naming convention:',NAME_CONVENTION
!
	    WRITE(LU_POP,'(A)')' Radius (10^10 cm)'
	    WRITE(LU_POP,'(1X,8ES18.10)')R
	    WRITE(LU_POP,'(A)')' Velocity (km/s)'
	    WRITE(LU_POP,'(1X,8ES18.10)')V
	    WRITE(LU_POP,'(A)')' dlnV/dlnr-1'
	    WRITE(LU_POP,'(1X,1P8E16.7)')SIGMA
	    WRITE(LU_POP,'(A)')' Electron density'

	    WRITE(LU_POP,'(1X,1P8E16.7)')ED
	    WRITE(LU_POP,'(A)')' Temperature (10^4K)'
	    WRITE(LU_POP,'(1X,1P8E16.7)')T
	    WRITE(LU_POP,'(A)')' Grey temperature (10^4K)'
	    WRITE(LU_POP,'(1X,1P8E16.7)')TGREY
	    WRITE(LU_POP,'(A)')' Heating: radioactive decay (ergs/cm^3/s) '
	    WRITE(LU_POP,'(1X,1P8E16.7)')dE_RAD_DECAY
!
	    WRITE(LU_POP,'(A)')' Rosseland Mean Opacity'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(ROSS_MEAN(I),I=1,ND)
	    WRITE(LU_POP,'(A)')' Flux Mean Opacity'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(FLUX_MEAN(I),I=1,ND)
	    WRITE(LU_POP,'(A)')' Planck Mean Opacity'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(PLANCK_MEAN(I),I=1,ND)
	    WRITE(LU_POP,'(A)')' Absorption Mean Opacity'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(ABS_MEAN(I),I=1,ND); FLUSH(LU_POP)
!
	    WRITE(LU_POP,'(A)')' J moment of radiation field'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(J_INT(I)/LUM_SCL_FAC,I=1,ND)
	    WRITE(LU_POP,'(A)')' H moment of radiation field'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(H_INT(I)/LUM_SCL_FAC,I=1,ND)
	    WRITE(LU_POP,'(A)')' K moment of radiation field'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(K_INT(I)/LUM_SCL_FAC,I=1,ND); FLUSH(LU_POP)
!
! Compute the ion population at each depth.
! These are required when evaluation the occupation probabilities.
!
	    DO J=1,ND
	      POPION(J)=0.0_LDP
	      DO I=1,NT
	        IF(Z_POP(I) .GT. 0.01_LDP)POPION(J)=POPION(J)+POPS(I,J)
	      END DO
	    END DO
	    WRITE(LU_POP,'(A)')' Atom Density'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(POP_ATOM(I),I=1,ND)
	    WRITE(LU_POP,'(A)')' Ion Density'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(POPION(I),I=1,ND)
	    WRITE(LU_POP,'(A)')' Mass Density (gm/cm^3)'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(DENSITY(I),I=1,ND)
	    WRITE(LU_POP,'(A)')' Clumping Factor'
	    WRITE(LU_POP,'(1X,1P8E16.7)')(CLUMP_FAC(I),I=1,ND)
!
	    WRITE(LU_POP,'(A)')' Hydrogen Density'
	    WRITE(LU_POP,'(1X,1P8E16.7)')POP_SPECIES(1:ND,1)
	    WRITE(LU_POP,'(A)')' Helium Density'
	    WRITE(LU_POP,'(1X,1P8E16.7)')POP_SPECIES(1:ND,2)
!
	    IF(ATM(1)%XzV_PRES)THEN
	      WRITE(LU_POP,'(A)')TRIM(ION_ID(1))//' populations'
	      WRITE(LU_POP,'(A,T30,I3)')' Number of Hydrogen levels:',ATM(1)%NXzV_F
	      WRITE(LU_POP,'(A,T30,A)')TRIM(ION_ID(1))//
	1                ' oscillator date:',ATM(1)%XzV_OSCDATE
	      WRITE(LU_POP,'(1X,1P8E16.7)')ATM(1)%XzV_F
	      WRITE(LU_POP,'(A)')' DHYD population'
	      WRITE(LU_POP,'(1X,1P8E16.7)')ATM(1)%DXzV_F
	    END IF
!
	    IF(ATM(3)%XzV_PRES)THEN
	      WRITE(LU_POP,'(A)')' HeI populations'
	      WRITE(LU_POP,'(A,T30,I3)')' Number of Helium I levels:',ATM(3)%NXzV_F
	      WRITE(LU_POP,'(A,T30,A)')TRIM(ION_ID(3))//
	1                ' oscillator date:',ATM(3)%XzV_OSCDATE
	      WRITE(LU_POP,'(1X,1P8E16.7)')ATM(3)%XzV_F
	      WRITE(LU_POP,'(A)')' DHeI population'
	      WRITE(LU_POP,'(1X,1P8E16.7)')ATM(3)%DXzV_F
	    END IF
!
	    IF(ATM(4)%XzV_PRES)THEN
	      WRITE(LU_POP,'(A)')' He2 populations'
	      WRITE(LU_POP,'(A,T30,I3)')' Number of Helium II levels:',ATM(4)%NXzV_F
	      WRITE(LU_POP,'(A,T30,A)')TRIM(ION_ID(4))//
	1                ' oscillator date:',ATM(1)%XzV_OSCDATE
	      WRITE(LU_POP,'(1X,1P8E16.7)')ATM(4)%XzV_F
	      WRITE(LU_POP,'(A)')' DHe2 population'
	      WRITE(LU_POP,'(1X,1P8E16.7)')ATM(4)%DXzV_F
	    END IF
!
	  CLOSE(UNIT=LU_POP)
!
	  IF(TREAT_NON_THERMAL_ELECTRONS)THEN
	    CALL GEN_ASCI_OPEN(LU_POP,'NON_THERM_COOL','UNKNOWN',' ',' ',IZERO,IOS)
	    WRITE(LU_POP,'(1X,A,T30,I5)')'ND:',ND
	    WRITE(LU_POP,*)''
	    DO ID=1,NUM_IONS
	      IF(ATM(ID)%XzV_PRES)THEN
	        WRITE(LU_POP,'(A)')TRIM(ION_ID(ID))//' ionization cooling (eV)'
	        WRITE(LU_POP,'(1X,1P8E16.7)')ATM(ID)%NT_ION_CXzV
	        WRITE(LU_POP,*)''
	        WRITE(LU_POP,'(A)')TRIM(ION_ID(ID))//' excitation cooling (eV)'
	        WRITE(LU_POP,'(1X,1P8E16.7)')ATM(ID)%NT_EXC_CXzV
	        WRITE(LU_POP,*)''
	      END IF
	    END DO
	  CLOSE(UNIT=LU_POP)
	  END IF
!
	  IF(SN_HYDRO_MODEL)THEN
	    CALL OUT_SN_POPS_V3('SN_HYDRO_FOR_NEXT_MODEL',SN_AGE_DAYS,USE_OLD_MF_OUTPUT,ND,LUMOD)
	  END IF
! 
!
	  FORMAT_DATE='27-JAN-1992'
	  DO ISPEC=1,NUM_SPECIES
	    IF(POP_SPECIES(ND,ISPEC) .NE. 0)THEN
	      TMP_STRING='POP'//TRIM(SPECIES(ISPEC))
	      CALL GEN_ASCI_OPEN(LU_POP,TMP_STRING,'UNKNOWN',' ',' ',IZERO,IOS)
	      WRITE(LU_POP,'(1X,A,T30,A)')'Output format date:',FORMAT_DATE
	      WRITE(LU_POP,'(1X,A,T30,A)')'Completion of Model:',TIME
	      WRITE(LU_POP,'(1X,A,T30,I5)')'ND:',ND
	      WRITE(LU_POP,'(1X,A,T30,1P,E12.5)')
	1              TRIM(SPECIES(ISPEC))//'/He abundance:',AT_ABUND(ISPEC)
     	      WRITE(LU_POP,'(1X,1P8E16.7)')POP_SPECIES(1:ND,ISPEC)
	      DO ID=SPECIES_BEG_ID(ISPEC),SPECIES_END_ID(ISPEC)-1
	        CALL RITE_ASC( ATM(ID)%XzV_PRES, ATM(ID)%XzV_F,ATM(ID)%DXzV_F,
	1              ATM(ID)%NXzV_F, ND,
	1              ATM(ID)%XzV_OSCDATE,TRIM(ION_ID(ID)),LU_POP)
	      END DO
	    END IF
	  END DO
! 
!
! Write out departure coefficients to ASCI file.
! NB - 1 refers to dimension of DHYD (i.e. DHYD(1,nd)
!      1 refers to format for output.
!      1,NHY - For use with HeI.
!
	CALL EVAL_LTE_V5(DO_LEV_DISSOLUTION,ND)
!
! GAM_SPECIES refers to the number of electrons arising from each species (eg
! carbon).
!
	DO ISPEC=1,NUM_SPECIES
	  GAM_SPECIES(1:ND,ISPEC)=0.0_LDP
	  FIRST=.TRUE.
	  DO ID=SPECIES_BEG_ID(ISPEC),SPECIES_END_ID(ISPEC)
	    IF( ATM(ID)%XzV_PRES)THEN
	      CALL UPDATE_GAM( GAM_SPECIES(1,ISPEC),
	1          ATM(ID)%XzV_F, ATM(ID)%DXzV_F, ATM(ID)%ZXzV,
	1          ATM(ID)%NXzV_F,ND,
	1          ATM(ID+1)%XzV_PRES,FIRST)
	      TMP_STRING=TRIM(ION_ID(ID))//'OUT'
	      CALL WRITEDC_V3( ATM(ID)%XzV_F, ATM(ID)%LOG_XzVLTE_F,
	1          ATM(ID)%NXzV_F, ATM(ID)%DXzV_F,IONE,
	1          R,T,ED,V,CLUMP_FAC,LUM,ND,
	1          TRIM(TMP_STRING),'DC',IONE)
	    END IF
	  END DO
	END DO
!
! We only output GAM when it is not zero.
!
	  CALL RITE_GAM_HEAD(R,ED,T,ND,LUIN,'GAMMAS')
	  DO ISPEC=1,NUM_SPECIES
	    CALL RITE_GAM_V2(POP_SPECIES(1,ISPEC),GAM_SPECIES(1,ISPEC),
	1                       AT_NO(ISPEC),SPECIES(ISPEC),ND,LUIN)
	  END DO
	  CLOSE(LUIN)
!
! If we have a time variability model, we output the model so it can be used by the
! next model in the time sequence. IREC is the ouput record, and is thus simply
! the current TIME_SEQ_NO.
!
	  IF(SN_MODEL)THEN
!	    CALL RITE_TIME_MODEL(R,V,SIGMA,POPS,IREC,L_FALSE,L_TRUE,NT,ND,LUSCR,CHK)
	    CALL WRITE_SEQ_TIME_FILE_V1(SN_AGE_DAYS,ND,LUSCR)
	  END IF
!
	  CLOSE(UNIT=LUER)
	  CLOSE(UNIT=LU_SE)
!
	  IF(TREAT_NON_THERMAL_ELECTRONS .AND. WRITE_RATES)THEN
	    CALL WRITE_NON_THERM_V1(dE_RAD_DECAY,NT,ND,DEC_NRG_SCL_FAC)
	  END IF
!
	  STOP
!
! 
	ELSE
!
!*****************************************************************************
!*****************************************************************************
!                END OF MAIN ITERATION LOOP
!*****************************************************************************
!*****************************************************************************
!
! Close units 2 and 16 to force writing of information. We check if OUTGEN
! has been opened --- if not we are writing to the terminal and nothing
! needs to be done.
!
	  INQUIRE(FILE='OUTGEN',OPENED=FILE_OPEN)
	  IF(FILE_OPEN)THEN
	    CLOSE(UNIT=LUER)
	    CALL GEN_ASCI_OPEN(LUER,'OUTGEN','OLD','APPEND',' ',IZERO,IOS)
	    CALL SET_LINE_BUFFERING(LUER)
	  END IF
	  CLOSE(UNIT=LU_SE)
	  CALL GEN_ASCI_OPEN(LU_SE,'STEQ_VALS','OLD','APPEND',' ',IZERO,IOS)
!
! A best or clipped JFNK commit has a small applied MAXCH but has not
! met the nonlinear target. With [USE_JFNK] (default F, requires
! [DO_NONMONO_KNOP]), hold MAXCH-triggered source/solver ramps until
! that target passes; the default path is unchanged.
!
! Adjust X-ray filling factors upwards if within a factor of 100 of convergence.
! We adjust MAXCH to ensure that NUM_ITS_TO_DO is not set to 1.
!
	  IF(XRAYS .AND. ADD_XRAYS_SLOWLY .AND. RD_LAMBDA .AND. .NOT. JFNK_UNCONVERGED_COMMIT .AND. MAXCH .LT. 100)THEN
	     IF(FILL_FAC_XRAYS_1 .NE. FILL_X1_SAV .OR.  FILL_FAC_XRAYS_2 .NE. FILL_X2_SAV)THEN
	       FILL_FAC_XRAYS_1=MIN(FILL_FAC_XRAYS_1*SLOW_XRAY_SCL_FAC,FILL_X1_SAV)
	       FILL_FAC_XRAYS_2=MIN(FILL_FAC_XRAYS_2*SLOW_XRAY_SCL_FAC,FILL_X2_SAV)
	       WRITE(LUER,*)'Have adjusted X-ray values closer to the desired values'
	       WRITE(LUER,*)'Current filling factor is (1st component)',FILL_FAC_XRAYS_1
	       WRITE(LUER,*)'Current filling factor is (2nd component)',FILL_FAC_XRAYS_2
	       WRITE(LUER,*)'Current on desired (1st component)=',FILL_FAC_XRAYS_1/FILL_X1_SAV
	       WRITE(LUER,*)'Current on desired (2nd component)=',FILL_FAC_XRAYS_2/FILL_X2_SAV
	       CALL UPDATE_KEYWORD(FILL_FAC_XRAYS_1,'[XFI1_BEG]','VADAT',L_TRUE,L_FALSE,LUIN)
	       CALL UPDATE_KEYWORD(FILL_FAC_XRAYS_2,'[XFI2_BEG]','VADAT',L_FALSE,L_TRUE,LUIN)
	       MAXCH=100			!To force run to continue
	    ELSE
	       CALL UPDATE_KEYWORD(L_FALSE,'[XSLOW]','VADAT',L_TRUE,L_TRUE,LUIN)
	       IF(DO_LAMBDA_AUTO)THEN
	         RD_LAMBDA=.FALSE.
	         LAMBDA_ITERATION=.FALSE.
	         CALL UPDATE_KEYWORD(L_FALSE,'[DO_LAM_IT]','IN_ITS',L_TRUE,L_TRUE,LUIN)
	       END IF
	    END IF
	  ELSE IF(XRAYS .AND. MAXCH .LT. 100.0_LDP .AND.
	1          .NOT. ADD_XRAYS_SLOWLY .AND.
	2          .NOT. JFNK_UNCONVERGED_COMMIT)THEN
!
! We do not do the scaling if there is intrinsic X-ray emssion from the star.
! DESIRED_XRAY_LUM should be in units of LSTAR.
!
	    IF(OBS_XRAY_LUM_0P1 .LT. SUM(XRAY_LUM_0P1) .AND. SCALE_XRAY_LUM)THEN
	      IF( (LUM*DESIRED_XRAY_LUM/OBS_XRAY_LUM_0P1-1.0_LDP) .GT. ALLOWED_XRAY_FLUX_ERROR)THEN
	        T1=SQRT(LUM*DESIRED_XRAY_LUM/OBS_XRAY_LUM_0P1)
	        IF(T1 .GT. 10.0_LDP)T1=10.0_LDP
	        IF(T1 .LT. 0.1_LDP)T1=0.1_LDP
	        FILL_FAC_XRAYS_1=T1*FILL_FAC_XRAYS_1
	        FILL_FAC_XRAYS_2=T1*FILL_FAC_XRAYS_2
	        CALL UPDATE_KEYWORD(FILL_FAC_XRAYS_1,'[FIL_FAC_1]','VADAT',L_TRUE,L_FALSE,LUIN)
	        CALL UPDATE_KEYWORD(FILL_FAC_XRAYS_2,'[FIL_FAC_2]','VADAT',L_FALSE,L_TRUE,LUIN)
	        WRITE(6,*)'Adjusted filling factors to match desired X-ray luminosity'
	        WRITE(6,*)'Adjustment factor is',T1
	      END IF
	    END IF
	  END IF
	  IF(INCL_ADVECTION .AND. ADVEC_RELAX_PARAM .LT. 1.0_LDP .AND.
	1   MAXCH .LT. 100 .AND. .NOT. JFNK_UNCONVERGED_COMMIT)THEN
	    COMPUTE_BA=.TRUE.
	    ADVEC_RELAX_PARAM=MIN(1.0_LDP,ADVEC_RELAX_PARAM*2.0_LDP)
	    WRITE(LUER,*)'Have adjusted advection relaxation parameter to:',ADVEC_RELAX_PARAM
	    CALL UPDATE_KEYWORD(ADVEC_RELAX_PARAM,'[ADV_RELAX]','VADAT',L_TRUE,L_TRUE,LUIN)
	    MAXCH=100
	  END IF
!
! Adjust non-thermal decay energy scale factor. This is option is useful when adding non-thermal ioizations
! to a thermal model. During the convergence process we typically increase DEC_NRG_SCL_FAC by a factor of 10.
! If only 2 iterations were done, befores changing, we increase it by a factor of 100.
!
	  IF(TREAT_NON_THERMAL_ELECTRONS .AND. ADD_DEC_NRG_SLOWLY .AND.
	1     RD_LAMBDA .AND. .NOT. JFNK_UNCONVERGED_COMMIT .AND.
	2     MAXCH .LT. 100)THEN
	    IF(DEC_NRG_SCL_FAC .NE. 1.0_LDP)THEN
	      DEC_NRG_SCL_FAC=MIN(DEC_NRG_SCL_FAC*10.0_LDP,1.0_LDP)
	      IF(GAMMA_ADD_SLOWLY_COUNTER .EQ. 2)THEN
	        DEC_NRG_SCL_FAC=MIN(DEC_NRG_SCL_FAC*10.0_LDP,1.0_LDP)
	      END IF
	      WRITE(LUER,*)'Have adjusted radioactivity decay energy scale factor'
	      WRITE(LUER,*)'New scale factor is',DEC_NRG_SCL_FAC
	      CALL UPDATE_KEYWORD(DEC_NRG_SCL_FAC,'[DECNRG_SCLFAC_BEG]','VADAT',L_TRUE,L_TRUE,LUIN)
	      MAXCH=100
	    ELSE
	      CALL UPDATE_KEYWORD(L_FALSE,'[GAMMA_SLOW]','VADAT',L_TRUE,L_TRUE,LUIN)
	    END IF
	    GAMMA_ADD_SLOWLY_COUNTER=1
	  ELSE IF(DEC_NRG_SCL_FAC .NE. 1.0_LDP)THEN
	    GAMMA_ADD_SLOWLY_COUNTER=GAMMA_ADD_SLOWLY_COUNTER+1
	  END IF
!
	  IF (INC_SHOCK_POWER .AND. ADD_SHOCK_POWER_SLOWLY .AND.  RD_LAMBDA .AND. .NOT. JFNK_UNCONVERGED_COMMIT .AND. MAXCH .LT. 100)THEN
	    IF (SHOCK_POWER_FAC .NE. 1.0_LDP)THEN
	      SHOCK_POWER_FAC = MIN(SHOCK_POWER_FAC*10._LDP,1.0_LDP)
	      WRITE(LUER,*)'Have adjusted SHOCK POWERscale factor'
	      WRITE(LUER,*)'New scale factor is',SHOCK_POWER_FAC
	      CALL UPDATE_KEYWORD(SHOCK_POWER_FAC,'[SHOCK_POWER_FAC_BEG]','VADAT',L_TRUE,L_TRUE,LUIN)
	      MAXCH=100
	    ELSE
	      CALL UPDATE_KEYWORD(L_FALSE,'[ADD_SHOCK_POWER_SLOWLY]','VADAT',L_TRUE,L_TRUE,LUIN)
	    END IF
	  END IF
!
	  IF(SN_MODEL)THEN
	    CALL WRITE_SEQ_TIME_FILE_V1(SN_AGE_DAYS,ND,LUSCR)
	  END IF
!
! If we have reached desired convergence, we do one final loop
! so as to write out all relevant model data.
!
! BA_TRACE_NEEDED/BA_TRACE_DONE/BA_DEM_EXIT_OK and CONV_EXIT_MET are
! evaluated before the LST_ITERATION split (at 9999). CONV_EXIT_MET
! is re-evaluated here because the ramp blocks above may have forced
! MAXCH=100 to hold the run open. BA_STAGEB_ARM (below) reroutes the
! would-be converged exit into the ELSE continuation so the polish
! sweep actually runs as another great iteration. The old BA_DEM_EXM
! hold is unchanged when Stage B is disabled, already converged, or
! unavailable under the nonmono flags.
!
! Convergence-exit metric note (16-Oct-2026 audit): the exit gates on
! raw demanded MAXCH, not the committed MAXCH_CTRL. Under
! [DO_NONMONO_KNOP] MAXCH_CTRL=MAXCH_APP is the applied step -- a
! trust-capped or GS-held call commits a small change while the
! linearization still demands a large correction, so gating the exit
! on the applied metric would release on unsatisfied demand. On JFNK
! commits MAXCH is the applied change by construction, but
! JFNK_UNCONVERGED_COMMIT blocks this branch unless the nonlinear
! target was met, so the distinction is harmless there.
!
! .NOT. LAM_FIELD_NOT_CONVERGED (audit T-01/F-01): demanded-population
! quiet is not lagged-field maturity -- see the same conjunct at
! the 9999 exit above for the full rationale. The strict flag is
! the same value as the old folded LAM_FIELD_NOT_READY unless
! KN_LAM_PARTIAL_HANDOFF released the handoff path.
!
	  CONV_EXIT_MET=( (RD_LAMBDA .AND. .NOT. DO_LAMBDA_AUTO) .OR.
	1    (LAST_LAMBDA .NE. MAIN_COUNTER)) .AND.
	2    .NOT. JFNK_UNCONVERGED_COMMIT .AND. BA_EX_MAXCH .LT. EPS .AND.
	3    BA_DEM_EXIT_OK .AND. .NOT. DONE_HYDRO_REVISION .AND.
	4    .NOT. GS_POPS_HELD .AND. .NOT. BAACC_PENDING .AND.
	5    (MAIN_COUNTER .NE. LAST_NG) .AND. .NOT. LAM_FIELD_NOT_CONVERGED
	6    .AND. BA_RBK_MAX_STREAK .EQ. 0 .AND. BA_QUAR_COUNT .EQ. 0
	7    .AND. FCONV_CAP_IT_CNT .EQ. 0
!
! Deferred-exit diagnostic: when every other gate passes but the
! resacc verdict is still pending, name the one-iteration deferral
! so a triage does not read it as a stall. LAM_FIELD_NOT_CONVERGED
! is mirrored so the "only resacc pending" claim stays true when
! an unverified lagged field is also blocking (same term as the
! gate).
!
	  IF(.NOT. CONV_EXIT_MET .AND. BAACC_PENDING .AND.
	1    .NOT. JFNK_UNCONVERGED_COMMIT .AND. BA_EX_MAXCH .LT. EPS .AND.
	2    BA_DEM_EXIT_OK .AND. .NOT. DONE_HYDRO_REVISION .AND.
	3    .NOT. GS_POPS_HELD .AND. (MAIN_COUNTER .NE. LAST_NG) .AND.
	4    .NOT. LAM_FIELD_NOT_CONVERGED .AND.
	5    FCONV_CAP_IT_CNT .EQ. 0 .AND.
	6    CONV_DIAG_LVL .GE. 1)
	6    WRITE(LUER,'(A)')' Converged exit deferred: resacc '//
	7    'verdict pending on the armed BA step'
!
! Same diagnostic for the f-iteration cap gate (edited 25-Nov-2026):
! when every other gate passes but this iteration's J solves hit the
! f/electron-scattering pass cap somewhere, name the deferral so a
! held exit is never read as a stall. The cap count is the full
! census -- the iteration-1 suppressed-warning subset is inside it,
! so a run that keeps capping can never print converged while an
! unconverged ES source sits in the rates it just used.
!
	  IF(.NOT. CONV_EXIT_MET .AND. FCONV_CAP_IT_CNT .GT. 0 .AND.
	1    ( (RD_LAMBDA .AND. .NOT. DO_LAMBDA_AUTO) .OR.
	2    (LAST_LAMBDA .NE. MAIN_COUNTER)) .AND.
	3    .NOT. JFNK_UNCONVERGED_COMMIT .AND. BA_EX_MAXCH .LT. EPS .AND.
	4    BA_DEM_EXIT_OK .AND. .NOT. DONE_HYDRO_REVISION .AND.
	5    .NOT. GS_POPS_HELD .AND. .NOT. BAACC_PENDING .AND.
	6    (MAIN_COUNTER .NE. LAST_NG) .AND.
	7    .NOT. LAM_FIELD_NOT_CONVERGED .AND.
	8    CONV_DIAG_LVL .GE. 1)WRITE(LUER,'(A,I6,A)')
	9    ' Converged exit deferred: ',FCONV_CAP_IT_CNT,
	1    ' f-iteration cap exits left an unconverged electron-'//
	2    'scattering source in this iteration''s rates'
!
! BA_STAGEB_ARM uses the same tests as the converged-exit branch
! below, plus BA_TRACE_NEEDED. When it is set the exit is skipped
! and the outer ELSE continuation runs one more great iteration
! with BA_TRACE_PHASE armed, so the Stage-B sweep actually executes
! instead of being armed on the way out of CMFGEN_SUB.
!
	  BA_STAGEB_ARM=BA_TRACE_NEEDED .AND. CONV_EXIT_MET .AND.
	1    NUM_ITS_TO_DO .NE. 0
!
! edited 04-Dec-2026: same control-metric censorship fix as the
! stability earning -- under DO_NONMONO_KNOP the unfix reads raw
! MAXCH, so an applied-quiet call on a still-demanding map cannot
! reopen the temperature equation into a churning state. SOB
! paths unchanged (MAXCH_CTRL=MAXCH).
!
	  IF(DO_T_AUTO .AND. RD_FIX_T .AND.
	1     MERGE(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP) .LT. 50.0_LDP
	2     .AND. .NOT. JFNK_UNCONVERGED_COMMIT .AND.
	3     (LAST_LAMBDA .NE. MAIN_COUNTER))THEN
! A DO_T_AUTO unfix reopens the temperature equation -- drop any
! armed Stage-B phase so the next BA call is a full update.
	       BA_TRACE_PHASE=.FALSE.
	       RD_FIX_T=.FALSE.
	       FIXED_T=RD_FIX_T
               COMPUTE_BA=.TRUE.
	       CALL UPDATE_KEYWORD(L_FALSE,'[FIX_T]','VADAT',L_TRUE,L_TRUE,LUIN)
!
! edited 12-Oct-2026: GS_POPS_HELD means populations were
! frozen while the lagged radiation field is immature, so MAXCH
! measures a solve whose demand may be masked to zero rather than a
! converged state -- a held call must never count as convergence
! (wrote RVTJ and exited at this way with the
! moment sweep at refresh delta=3.1E10).
!
! edited 16-Oct-2026: the BA_DEM floors exempt rows from
! MAXCH, so a species below the relative floor can still be demanding
! real corrections when MAXCH < EPS fires the converged exit.
! BA_DEM_EXM reports the largest exempted demand; the exit is held
! only for a material hidden demand (above MAX(10*EPS,1%)) that is
! not saturated (>= BA_SAT_RAW). Persistent sub-percent dead-stage
! noise (OI/OSIX re-demand ~0.3-0.9% at 1e-23-1e-39 relative pops)
! stays exempt -- blocking on it would re-pin the run on demands the
! solver can never satisfy. BA_DEM_EXM is still printed every call
! so the hidden demand is never silent. BA_DEM_EXM=0 whenever the
! floors are off, so the default path is unchanged.
!
! Block-triangular trace polish (same edit): exempted rows are
! one-way coupled trace species. Once the major-species condition
! below is met and BA_TRACE_NEEDED holds, BA_STAGEB_ARM skips this
! exit and the ELSE continuation below arms BA_TRACE_PHASE for one
! more great iteration; up to BA_TR_MAXSWP such Stage-B sweeps run
! with SOLVEBA_V13 committing only the exempted rows while
! majors/T/ED are held and the field continues its normal lagged
! refresh. Exit fires when the absolute trace change BA_TR_ABS
! falls below BA_TR_ABSMAX, or the sweeps run out: trace state must
! never pin the global exit, so a spent sweep budget also releases
! the BA_DEM_EXM hold (what remains after the polish is the
! unsatisfiable dead-stage class the floors were built for).
!
	  ELSE IF(CONV_EXIT_MET .AND. NUM_ITS_TO_DO .NE. 0 .AND.
	1      .NOT. BA_STAGEB_ARM)THEN
	    BA_TRACE_PHASE=.FALSE.
! edited 16-Oct-2026: name the exit route once per run.
! BA_DEM_EXIT_OK releases for small demand, saturated dead-stage
! demand, or a spent/needed Stage-B polish alike -- without this the
! converged exit looked identical whether trace demand was resolved
! or simply unresolvable. Reaching this branch at all means
! BA_TRACE_NEEDED was false (it would have armed instead).
	    IF(.NOT. CONV_EXIT_DONE)THEN
	      CONV_EXIT_DONE=.TRUE.
	      IF(CONV_DIAG_LVL .GE. 1)WRITE(LUER,'(2A)')
	1       ' Converged exit; reason: ',TRIM(CONV_EXIT_WHY)
! edited 04-Dec-2026: converged-exit audit certificate (LAM_HANDOFF_MOD)
! -- prints what the iteration-state gate cannot see: released
! exempted demand, parked/masked census, L_out/L_in, fixed-T
! qualifier. Output-only, nonmono routes only.
	      SE_WIN_POP=-1.0_LDP
	      SE_ACT_POP=-1.0_LDP
	      IF(RES_LOC(1) .GE. 1 .AND. RES_LOC(1) .LE. NT-2 .AND.
	1      RES_LOC(2) .GE. 1 .AND. RES_LOC(2) .LE. ND)
	2      SE_WIN_POP=POPS(RES_LOC(1),RES_LOC(2))
	      IF(RES_LOC_ACT(1) .GE. 1 .AND. RES_LOC_ACT(1) .LE. NT-2 .AND.
	1      RES_LOC_ACT(2) .GE. 1 .AND. RES_LOC_ACT(2) .LE. ND)
	2      SE_ACT_POP=POPS(RES_LOC_ACT(1),RES_LOC_ACT(2))
	      IF(CONV_DIAG_LVL .GE. 1)CALL CONV_AUDIT_WRITE(LUER,
	1       (DO_NONMONO_SOB .OR. DO_NONMONO_KNOP),
	2       BA_EX_MAXCH,EPS,BA_DEM_EXM,BA_DEM_EXR,BA_SAT_RAW,
	3       BA_QUAR_COUNT,BA_MASK_N,FCONV_CAP_IT_CNT,
	4       LUM_RATIO_OI,FIXED_T,BA_SE_RES,BA_SE_RES2,
	5       RES_LOC,RES_LOC_ACT,
	6       BA_SE_RES_ACT,SE_WIN_POP,SE_ACT_POP,BA_DEM_PFLOOR)
	    END IF
! The pin is unconditional: the exit gate above already refuses to
! fire on the NG pass itself, so when it does fire -- including the
! first post-NG re-evaluation -- one settle pass on the measured
! state is always wanted.
	    NUM_ITS_TO_DO=1
	  ELSE
	    IF(BA_STAGEB_ARM)THEN
	      BA_TRACE_PHASE=.TRUE.
! BA_TR_NSWP counts armed attempts (one extra great iteration each),
! not verified successful sweeps -- a Stage-B solve that fails or is
! rolled back still consumes budget. The arm cause is named
! explicitly: the demand leg can fire while the absolute change is
! far below its threshold, which made sweeps look spurious.
! edited 12-Nov-2026.
	      BA_TR_NSWP=BA_TR_NSWP+1
	      ARM_CAUSE='abs   '
	      IF(BA_DEM_EXM .GE. MAX(10.0_LDP*EPS,1.0_LDP) .AND.
	1        BA_DEM_EXM .LT. BA_SAT_RAW)THEN
	        ARM_CAUSE='demand'
	        IF(BA_TR_ABSMAX .GT. 0.0_LDP .AND.
	1          BA_TR_ABS .GT. BA_TR_ABSMAX)ARM_CAUSE='both  '
	      END IF
	      WRITE(LUER,'(A,I4,A,I4,A,F8.2,A,ES12.4,A,A,A)')
	1      ' Stage-B trace polish: sweep',BA_TR_NSWP,'/',
	2      BA_TR_MAXSWP,' (demand',BA_DEM_EXM,'%, |dn|/gas',
	3      BA_TR_ABS,'; arm=',TRIM(ARM_CAUSE),')'
	    ELSE
	      BA_TRACE_PHASE=.FALSE.
	    END IF
!
! If we are USING a fixed J, autmatically switched to variable J when convergence achieved.
! We switch when the convergence is 20%.
!
	    IF(USE_FIXED_J .AND. DO_LAMBDA_AUTO .AND. RD_LAMBDA .AND.
	1       MAXCH_CTRL .LT. 50.0_LDP .AND.
	2       .NOT. JFNK_UNCONVERGED_COMMIT)THEN
	       USE_FIXED_J=.FALSE.
	       CALL UPDATE_KEYWORD(L_FALSE,'[USE_FIXED_J]','VADAT',L_TRUE,L_TRUE,LUIN)
	       COMPUTE_EDDFAC=.TRUE.
	       IF(DO_GREY_T_AUTO)THEN
	         CALL GREY_T_ITERATE(POPS,Z_POP,NU,NU_EVAL_CONT,FQW,
	1               LUER,LUIN,NC,ND,NP,NT,NCF,N_LINE_FREQ,MAX_SIM)
                 MAIN_COUNTER=MAIN_COUNTER+1
	         CALL SCR_RITE_V2(R,V,SIGMA,POPS,IREC,MAIN_COUNTER,RITE_N_TIMES,
	1               LAST_NG,WRITE_RVSIG,NT,ND,LUSCR,SCRWF)
	    IF(SCRWF)WRITE(LUER,'(A)')
	1    'ERROR: SCR_RITE_V2 reported WRITFAIL -- SCRTEMP/POINT'//
	2    ' checkpoint is torn; a requeue resumes the LAST clean'//
	3    ' record, not this one.'
	       END IF
	       I=WORD_SIZE*(NDEXT+1)/UNIT_SIZE
!
! NB: If not ACCURATE, NDEXT was set to ND. The +1 arises since we write
! NU on the same line as RJ. J is used to get the REC_LENGTH, while string
! will contain the date.
!
	       CALL OPEN_RW_EDDFACTOR(R,V,LANG_COORD,ND,
	1             REXT,VEXT,LANG_COORDEXT,NDEXT,
	1             ACCESS_F,L_TRUE,COMPUTE_EDDFAC,L_FALSE,'EDDFACTOR',LU_EDD)
	       CALL INIT_GET_J_FOR_TWO_PHOT
	       T1=0.0D0; WRITE(LU_EDD,REC=FINISH_REC)T1
	       COHERENT_ES=.TRUE.
!
! If DONE_HYDRO_REVISION is TRUE, we do a LAMBDA iteration immediately afterwoods.
! LAMBDA_ITERATION has already been set.
!
	    ELSE IF(DONE_HYDRO_REVISION .OR. R_GRID_REVISED)THEN
	       LAMBDA_ITERATION=.TRUE.
!
! If RD_LABDA is TRUE., switch to full iteration when convergence has been achieved.
! We switch when the convergence is 20%.
!
! A held KNOP population correction is rolled back, so MAXCH_CTRL=0 is
! not evidence that the field or populations converged. Knop et al.
! (2009, Paper II, Sec. 3.2) solves the wavelength field before updating
! populations. Defer this handoff while GS_POPS_HELD is true. The guard
! is gated by DO_NONMONO_KNOP, which defaults F, so the stock path stays
! unchanged.
! edited 22-Oct-2026: also defer while GS_FREEZE is true --
! a freeze-trial call runs as a damped LAMBDA call with held pops, so
! its quiet MAXCH_CTRL is not evidence the free map contracts and the
! handoff must not fire on it. GS_FREEZE is forced F outside KNOP, so
! stock and SOB paths are unchanged.
! edited 15-Oct-2026: [DO_NONMONO_SOB]/[DO_NONMONO_KNOP]
! add the stable-count requirement to the one-time DO_LAM_AUTO
! handoff. The stock test (MAXCH_CTRL < 50) hands off on a single
! iteration, so a 47% LAMBDA demand still released an unrestricted
! first full step (committed a 400% update on
! a raw 1E7 demand). CNT_STABLE_LAM is already counted during
! RD_LAMBDA in SOLVE_FOR_POPS (needs MAXCH_CTRL < LAM_EXIT for
! N_STABLE_LAM consecutive calls), so requiring it here reuses the
! same hysteresis the post-handoff exits use. On a model whose
! LAMBDA demand floors above LAM_EXIT the handoff stays closed and
! the periodic cnt_lam_escape / BA_PROBE_LAM probes remain the only
! full-step channel -- each is still bounded by BA_TRUST, resacc,
! and BA_MAXCH_FAIL. Default path unchanged (both flags F).
! edited: predicate moved to LAM_HANDOFF_OK (LAM_HANDOFF_MOD) and
! extended with LAM_FIELD_NOT_READY -- under KNOP it reduces to the
! GS_POPS_HELD/GS_FREEZE terms it replaces (GS_FREEZE already carries
! the immature/not-yet-mature lagged state there); on the SOB
! lagged-field routes it adds the missing hold/immature/maturity-
! window coverage; on stock and plain SOB+LAM_ES=T it is always F,
! so those paths keep the stock predicate exactly.
! edited 04-Dec-2026: under DO_NONMONO_KNOP the handoff demand
! test reads raw MAXCH, matching the converged-exit demand leg --
! MAXCH_CTRL is the applied step there, so a damped-quiet call can
! sit on 1E7% raw demand, and committing unrestricted full steps on
! that state is exactly the 400%-first-step failure the stable
! count exists to prevent. SOB paths are unchanged: MAXCH_CTRL
! =MAXCH on them.
!
! edited 06-Dec-2026: under the nonmono routes the demand arg also
! sees BA_EX_MAXCH -- the raw all-rows demand the converged-exit
! gate judges. MAXCH_CTRL applies the NV-th-largest reduction, so
! a handful of floor-pinned/quarantined rows can demand orders of
! magnitude above it invisibly (E07 5d, job 14009281: gate fired
! on MAXCH_CTRL=3.8 while ex_maxch sat at ~76x; the released full
! step demanded 1E7% and the recover/escape loop diverged to 11
! dex). The stable count still earns on the reduced metric; the
! handoff now needs the exit metric quiet too. Under stock
! BA_EX_MAXCH is masked to 0 here, so the arg is bitwise
! unchanged.
!
	    ELSE IF(LAM_HANDOFF_OK(DO_LAMBDA_AUTO,RD_LAMBDA,
	1           MAX(MERGE(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP),
	2           MERGE(BA_EX_MAXCH,0.0_LDP,
	3           (DO_NONMONO_SOB .OR. DO_NONMONO_KNOP))),
	2           JFNK_UNCONVERGED_COMMIT,
	3           (DO_NONMONO_SOB .OR. DO_NONMONO_KNOP),
	4           (CNT_STABLE_LAM .GE. N_STABLE_LAM),
	5           LAM_FIELD_NOT_READY))THEN
! edited 29-Sep-2026: mark the one-time DO_LAM_AUTO switch so
! the start of full iterations is visible in OUTGEN.
	       WRITE(LUER,'(A,I5,A,ES12.4,A)')
	1       ' DO_LAM_AUTO: switching to full iterations at iter ',
	2       MAIN_COUNTER,' (MAXCH_CTRL=',MAXCH_CTRL,')'
	       IF((DO_NONMONO_SOB .OR. DO_NONMONO_KNOP) .AND.
	1          CONV_DIAG_LVL .GE. 1)THEN
	         CALL ILF_KVB(LUER,'  LAM_HANDOFF:',4,
	1         (/'stable count','stable total','probe_accept',
	2         'field_ready'/),
	3         (/ILF_VI(CNT_STABLE_LAM),ILF_VI(N_STABLE_LAM),
	4         ILF_VL(BA_RDLAM_ACCEPT),
	5         ILF_VL(.NOT. LAM_FIELD_NOT_READY)/))
	       END IF
	       CALL UPDATE_KEYWORD(L_FALSE,'[DO_LAM_IT]','IN_ITS',L_TRUE,L_TRUE,LUIN)
	       RD_LAMBDA=.FALSE.
	       LAMBDA_ITERATION=.FALSE.
	       FIXED_T=RD_FIX_T
!
! BA_RDLAM_ACCEPT is only meaningful inside RD_LAMBDA -- a stale pin
! surviving the phase could re-arm the counter if a later demote
! re-enters it. The blocking-streak latch resets for the same
! reason: the next blocked episode must print again.
!
	       BA_RDLAM_ACCEPT=.FALSE.
	       LAM_FIELD_BLK=.FALSE.
!
! Match the post-LAMBDA exits in SOLVE_FOR_POPS: when N_FULL_TREL
! is armed, the first full iterations after this switch hold T
! until N_ACC_FULL accepted steps accumulate and MAXCH_CTRL falls
! below T_REL_CHG. Default N_FULL_TREL=0 leaves the stock path
! unchanged.
!
	       IF(N_FULL_TREL .GT. 0)THEN
	         T_HELD_PHASE=.TRUE.
	         N_ACC_FULL=0
	         FIXED_T=.TRUE.
	       END IF
!
! CNT_LAM now counts probe-cadence calls during RD_LAMBDA as well;
! restart it so the post-handoff probe cadence begins at the handoff.
!
	       CNT_LAM=0
	    END IF
	    CALL SPECIFY_IT_CYCLE_V3(MAIN_COUNTER,COMPUTE_BA,LAMBDA_ITERATION,FIXED_T,NEXT_NG,NEXT_AV)
!
! Check to see if the user has changed IN_ITS to modify the number of iterations being
! undertaken. If the file has not been modified, no action will be taken. The use may
! also change whether LAMBDA iterations are being done. At least one final iteration
! will be undertaken.
!
	    CALL GEN_ASCI_OPEN(LUSCR,'MODEL_SCR','UNKNOWN',' ',' ',IZERO,IOS)
	      IF(IOS .EQ. 0)CALL GEN_ASCI_OPEN(LUIN,'IN_ITS','OLD',' ','READ',IZERO,IOS)
	      IF(IOS .NE. 0)THEN
	         WRITE(LUER,*)'Error opening IN_ITS or MODEL_SCR in CMFGEN, IOS=',IOS
	         WRITE(LUER,*)'Error occurs at the end of CMFGEN_SUB.'
	         WRITE(LUER,*)'Error will be ignored.'
	         GOTO 20000
	      END IF
	      CALL RD_OPTIONS_INTO_STORE(LUIN,LUSCR)
	      OLD_RD_LAMBDA=RD_LAMBDA
	      I=NUM_ITS_RD
	      CALL RD_STORE_INT(NUM_ITS_RD,'NUM_ITS',L_TRUE,'Number of iterations to perform')
	      CALL RD_STORE_LOG(RD_LAMBDA,'DO_LAM_IT',L_TRUE,'Do LAMBDA iterations ?')
	      CALL RD_STORE_LOG(DO_LAMBDA_AUTO,'DO_LAM_AUTO',L_FALSE,
	1                  'Start non-lambda iterations automatically?')
	      CALL RD_STORE_LOG(DO_GREY_T_AUTO,'DO_GT_AUTO',L_FALSE,
	1                  'Do a grey temperature iteration after revising USE_FIXED_J?')
	      CALL RD_STORE_LOG(DO_T_AUTO,'DO_T_AUTO',L_FALSE,
	1                  'Allow temperature to vary when sufficent convergence has been obtained?')
	      CALL RD_STORE_LOG(SET_POPS_D2_EQ_D1,'D2_EQ_D1',L_FALSE,
	1                  'Replace pops at depth 2 with those at depth 1 for non-LAMBDA it?')
	      CALL CLEAN_RD_STORE()
	    CLOSE(UNIT=LUIN)
	    NUM_ITS_TO_DO=NUM_ITS_TO_DO+(NUM_ITS_RD-I)
	    IF(NUM_ITS_TO_DO .LE. 0)NUM_ITS_TO_DO=1
	    IF(BA_RDLAM_PROBE .AND. .NOT. DONE_HYDRO_REVISION .AND.
	1         .NOT. R_GRID_REVISED)THEN
!
! edited 11-Oct-2026: one [BA_PROBE_LAM]-cadence bounded
! full call inside the RD_LAMBDA phase (see solve_for_pops.f).
! Skip the RD_LAMBDA -> LAMBDA re-impose for this call only and give
! the trial the post-handoff T/impurity treatment; resacc judges it
! next call, so RD_LAMBDA and the stable-exit gate are unchanged.
! A grid revision the same call still forces LAMBDA below -- the
! probe arm then simply lapses and the cadence restarts.
!
	      LAMBDA_ITERATION=.FALSE.
	      FIX_IMPURITY=RD_FIX_IMP
	      FIXED_T=RD_FIX_T
	    ELSE IF(RD_LAMBDA)THEN
	      LAMBDA_ITERATION=.TRUE.
	      FIX_IMPURITY=.FALSE.
	      FIXED_T=.TRUE.
!
! edited 08-Dec-2026: re-imposing LAMBDA_ITERATION must also
! force COMPUTE_BA back on. A BA_RDLAM_PROBE call runs with
! LAMBDA_ITERATION=F and can switch COMPUTE_BA off; left off,
! this LAMBDA sweep recalls the probe's stored full BAMAT
! instead of assembling the diagonal LAMBDA matrix. COMPUTE_BA
! is already T on the stock RD_LAMBDA path -- stock unchanged.
!
	      COMPUTE_BA=.TRUE.
!
! On a user re-arm of RD_LAMBDA through IN_ITS (OLD_RD_LAMBDA F ->
! T), stale latches from the previous phase must not leak in: an
! old accepted-probe pin would re-arm the stability count against
! a field state it never measured, and an old blocking-streak
! latch would silence the diagnostic for the new episode.
!
	      IF(.NOT. OLD_RD_LAMBDA)THEN
	        BA_RDLAM_ACCEPT=.FALSE.
	        LAM_FIELD_BLK=.FALSE.
!
! edited 04-Dec-2026 [LAM_STALL_N]: the re-armed warmup is a new
! episode - the stall tracker's low water, flat count and verdict
! latch must not carry over from the previous LAMBDA phase.
!
	        LAM_STALL_LOW=HUGE(1.0_LDP)
	        LAM_N_FLAT=0
	        LAM_STALL_MLOW=HUGE(1.0_LDP)
	        LAM_N_FLAT_M=0
	        LAM_STALL_WPOS=0
	        LAM_STALL_NW=0
	        LAM_STALL_WB=0.0_LDP
	        LAM_N_STALL=0
	        LAM_STALL_NOW=.FALSE.
	      END IF
!
! Don't wish to change ITERATION cycle values unless we have to.
!
	    ELSE IF(OLD_RD_LAMBDA)THEN
	      FIX_IMPURITY=RD_FIX_IMP
	      FIXED_T=RD_FIX_T
	    END IF
	    CLOSE(UNIT=LUSCR,STATUS='DELETE')
	  END IF
	  CALL TUNE(ITWO,'GIT')
	  CALL TUNE(ITHREE,' ')
!
!	  WRITE(6,*)'Inserted temporary fudge for FIXED_T'
!	  FIXED_T=.TRUE.
!	  IF(MAXCH .LT. 50.0D0 .AND. LAST_LAMBDA .NE. MAIN_COUNTER)FIXED_T=RD_FIX_T
!
! A Stage-B sweep must re-assemble BAMAT at the held trace state:
! DO_VAR_CONT/UPDATE_BA_FOR_LINE assembly is gated on
! COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION. solve_for_pops already
! forces JFNK/LAMBDA/FIX_IMPURITY off for the solve itself under
! BA_TRACE_PHASE; this keeps the pre-solve assembly consistent.
!
	  IF(BA_TRACE_PHASE)THEN
	    COMPUTE_BA=.TRUE.
	    LAMBDA_ITERATION=.FALSE.
	    FIX_IMPURITY=.FALSE.
	  END IF
!
! edited 04-Dec-2026 [LAM_STALL_STOP, default F]: a declared
! stall ends the run through the standard budget-exhausted write
! - cap the remaining budget so the next call is the last. The
! latch now covers the post-handoff phase too (edited
! 05-Dec-2026). Placed after the IN_ITS rescan so a
! user-edited NUM_ITS cannot re-arm the count against a floored
! attractor, and gated on the live latch: once the verdict is
! declared the plateau is the answer - a late new low clears the
! latch but does not revive an already capped budget.
!
	  IF(LAM_STALL_NOW .AND. LAM_STALL_STOP .AND.
	1   NUM_ITS_TO_DO .GT. 1)NUM_ITS_TO_DO=1
	  GOTO 20000				!Begin another iteration
	END IF
!
! Last iteration: report its elapsed time before returning.
!
	IF(GIT_CLK_SET)THEN
	  T_GIT_ELAP=OMP_GET_WTIME()-T_GIT_START
	  CALL ILF_ISSUE_REPORT(LUER)
	  WRITE(LUER,'(A,I4,A,F10.1,A)')
	1  ' Time taken for iteration',MAIN_COUNTER,':',
	2  T_GIT_ELAP,' [s]'
	  CALL ILF_BANNER(LUER,MAIN_COUNTER,T_GIT_ELAP)
	END IF
!
!
! ===================================================================
! JFNK support (V7 port, 02-Oct-2026): the coupled residual in
! JFNK_RESIDUAL_V1 needs the radiation sweep evaluated at trial
! populations while CMFGEN_SUB is suspended inside SOLVE_FOR_POPS.
! An internal subroutine is the clean way to get there -- host
! association gives it NU/FQW/NU_EVAL_CONT, POPS-independent module
! state, and the same loop constants without new plumbing. The body
! below is a verbatim copy of the continuum-loop preamble and the
! "DO ML=1,NCF" loop above, with POPS replaced by the trial
! populations POPS_EVAL. With GLOBAL_LINE=BLANK (KNOP) the line
! transfer is handled inside that loop (SET_LINE_OPAC + COMP_J_BLANK),
! so no separate line pass is required. Under DO_NONMONO_SOB with
! [JFNK_COUPLED_SOB]=T the sweep additionally replays the
! SECTION='LINE' group loop (SUB_SOB_LINE_V3 Sobolev rates on the
! stored field), which is what makes the coupled residual the same
! equation the outer iteration assembles.
!
! Registered to JFNK_SWEEP_CB just before the main iteration loop;
! only called when USE_JFNK_SOLVER=T and JFNK_COUPLED=T. The
! default path is unchanged.
! ===================================================================
!
	CONTAINS
!
	SUBROUTINE JFNK_RAD_SWEEP_V1(POPS_EVAL)
	USE TWO_PHOT_MOD, ONLY: UP_RATE_TWO,DOWN_RATE_TWO,N_TWO
	USE MOD_MOM_J_NONMONO_V1, ONLY:
	1   MOM_QUAR_AGE,XM_BAD_NM,MOM_CELL_QUAR,
	2   MOM_GS_MAXCHG,JNEXT_RELAX,MOM_RF_RESID_PRV
	USE FG_J_CMF_NONMONO_MOD_V1, ONLY:
	1   INEXT_RELAX,KN_RF_RESID_PRV,
	2   FG_EVAL_STATE_PUSH_V1,FG_EVAL_STATE_POP_V1
	IMPLICIT NONE
	REAL(KIND=LDP), INTENT(IN) :: POPS_EVAL(:,:)
	INTEGER :: IOS_EVAL
	INTEGER :: ACCESS_F_SAVE
	LOGICAL :: COMPUTE_BA_SAVE
	LOGICAL :: EDDINGTON_SAVE
	LOGICAL :: JFNK_EVAL_SOB_LINES
	REAL(KIND=LDP) :: MGSMAX_SAV,MRFPRV_SAV,JNRLX_SAV
	REAL(KIND=LDP) :: INRLX_SAV,KRFPRV_SAV
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: UP_TWO_SAV(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: DOWN_TWO_SAV(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: FOLD_SAVE(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: SCL_SAV(:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: NOSCL_SAV(:)
	INTEGER(KIND=2), ALLOCATABLE, SAVE :: QAGE_SAV(:,:)
	LOGICAL, ALLOCATABLE, SAVE :: XMBAD_SAV(:),CELLQ_SAV(:)
	EXTERNAL GEN_ASCI_OPEN, SET_LINE_BUFFERING
!
! The real sweep leaves ACCESS_F at EOF (COMP_J_BLANK advances it one
! record per frequency). Restore the continuum-loop start cursor
! captured by the host, and flag this as an eval so COMP_J_BLANK reads
! but never overwrites the lagged-J records in EDDFACTOR.
! The cursor is only captured inside the ACCURATE/EDDINGTON block
! above; with EDD_CONT=F and ACCURATE=F it stays at its -1 init
! value, and touching ACCESS_F here would mis-position a file the
! production path never initialized (order-of-operations audit,
! 03-Oct-2026). ACCESS_F is still saved: COMP_J_BLANK advances it one
! record per frequency even in eval mode, so the epilogue must put
! back the entry value when no cursor was captured.
!
! Determinism bracket (Oct-2026): the quarantine/repair decisions in
! MOM_J_CMF_NONMONO_V1 are stateful -- MOM_QUAR_AGE is a monotone
! counter per (depth,frequency) cell, so every eval ages the cells it
! repairs and a cell can cross the MOM_QUAR_PERSIST threshold
! mid-Newton, changing F(x) between evals of the SAME x. XM_BAD_NM
! and MOM_CELL_QUAR feed DO_VAR_CONT's ALO suppression. These saves
! run before any production state below is mutated, so an allocation
! failure can return without needing a restore pass.
!
	IF(ALLOCATED(MOM_QUAR_AGE))THEN
	  IF(ALLOCATED(QAGE_SAV))THEN
	    IF(SIZE(QAGE_SAV,1) .NE. SIZE(MOM_QUAR_AGE,1) .OR.
	1       SIZE(QAGE_SAV,2) .NE. SIZE(MOM_QUAR_AGE,2))
	2       DEALLOCATE(QAGE_SAV)
	  END IF
	  IF(.NOT. ALLOCATED(QAGE_SAV))ALLOCATE(
	1    QAGE_SAV(SIZE(MOM_QUAR_AGE,1),SIZE(MOM_QUAR_AGE,2)),
	2    STAT=IOS_EVAL)
	  IF(IOS_EVAL .NE. 0)GOTO 9999
	  QAGE_SAV=MOM_QUAR_AGE
	END IF
	IF(ALLOCATED(XM_BAD_NM))THEN
	  IF(ALLOCATED(XMBAD_SAV))THEN
	    IF(SIZE(XMBAD_SAV) .NE. SIZE(XM_BAD_NM))DEALLOCATE(XMBAD_SAV)
	  END IF
	  IF(.NOT. ALLOCATED(XMBAD_SAV))
	1    ALLOCATE(XMBAD_SAV(SIZE(XM_BAD_NM)),STAT=IOS_EVAL)
	  IF(IOS_EVAL .NE. 0)GOTO 9999
	  XMBAD_SAV=XM_BAD_NM
	END IF
	IF(ALLOCATED(MOM_CELL_QUAR))THEN
	  IF(ALLOCATED(CELLQ_SAV))THEN
	    IF(SIZE(CELLQ_SAV) .NE. SIZE(MOM_CELL_QUAR))
	1       DEALLOCATE(CELLQ_SAV)
	  END IF
	  IF(.NOT. ALLOCATED(CELLQ_SAV))
	1    ALLOCATE(CELLQ_SAV(SIZE(MOM_CELL_QUAR)),STAT=IOS_EVAL)
	  IF(IOS_EVAL .NE. 0)GOTO 9999
	  CELLQ_SAV=MOM_CELL_QUAR
	END IF
!
! Same determinism bracket for the adaptive refresh state the eval
! path mutates in MOM_J_CMF_NONMONO_V1 / FG_J_CMF_NONMONO_V1
! (Oct-2026 audit): MOM_GS_MAXCHG and MOM_RF_RESID_PRV feed the
! spectral-radius estimate that sets JNEXT_RELAX for the next
! production refresh, and INEXT_RELAX/KN_RF_RESID_PRV are the FG
! pair. Unbracketed, the number and order of residual/JVP evals
! perturbs the production write-back weight -- F(x) then depends on
! where in the Newton sequence x sits. Scalars, so a straight
! copy costs nothing.
!
	MGSMAX_SAV=MOM_GS_MAXCHG
	MRFPRV_SAV=MOM_RF_RESID_PRV
	JNRLX_SAV=JNEXT_RELAX
	INRLX_SAV=INEXT_RELAX
	KRFPRV_SAV=KN_RF_RESID_PRV
!
! The five scalar saves above do not cover the FG maturity
! telemetry: this eval's first FG_J_CMF_NONMONO_V1 call runs INIT,
! which clears the whole census (FG_GS_MAXCHG, the bad/stall/
! plateau counts, the commit/divergence/heal tallies, the
! retained-field deltas), and the eval frequencies then refill
! them with trial-side values. PUSH snapshots the full set so the
! epilogue can restore exactly what production had -- without it
! the gate and the FGINEXT_GS checkpoint read eval-side state
! (audit D1). The call sits AFTER the last GOTO-9999 early exit
! (Nov-2026 audit): every path that can leave without POP runs
! before the push is armed, so a pushed state can never be
! orphaned.
!
!
! Coupled-SOB line-replay bracket ([JFNK_COUPLED_SOB], default F):
! under DO_NONMONO_SOB the eval replays the SECTION='LINE' pass, so
! JFNK_EVAL_LSTATE_V1('S') saves every line-module array and scalar the
! replay can write. It must arm here -- with the other entry saves,
! before the first mutation below (ACCESS_F, JFNK_IN_EVAL, EDDINGTON,
! COMPUTE_BA, the two-photon and SL accumulator zeroing). Its guarded
! allocation shares the GOTO 9999 early-exit tail with the saves
! above, and that tail is only valid while no production state has
! been touched; armed late (as it was until 03-Nov-2026), a failed
! save returned with EDD_CONT, COMPUTE_BA=F and JFNK_IN_EVAL=T still
! live - and JFNK_IN_EVAL has no other reset, so every later
! production sweep would have run in eval mode (cold FOLD seed,
! softened STOPS, lagged-J records never overwritten). COMPUTE_EW=F
! still sits with the other eval mutations below; LSTATE must save
! the flag before that write, which this ordering preserves.
!
	JFNK_EVAL_SOB_LINES=DO_NONMONO_SOB .AND. JFNK_COUPLED_SOB
	IF(JFNK_EVAL_SOB_LINES)THEN
	  CALL JFNK_EVAL_LSTATE_V1('S',IOS_EVAL)
	  IF(IOS_EVAL .NE. 0)GOTO 9999
	END IF
!
	CALL FG_EVAL_STATE_PUSH_V1()
!
	ACCESS_F_SAVE=ACCESS_F
	IF(JFNK_EDD_START_REC .GT. 0)ACCESS_F=JFNK_EDD_START_REC
	JFNK_IN_EVAL=.TRUE.
! Each eval starts unflagged; COMP_J_BLANK sets JFNK_EVAL_BROKEN in
! place of a STOP (epilogue converts it to the sentinel residual).
	JFNK_EVAL_BROKEN=.FALSE.
!
! EDDINGTON is the method selector passed to COMP_J_BLANK. The line
! section of the outer iteration leaves it at EDD_LINECONT; the
! continuum loop this eval copies ran with EDD_CONT. When the two
! VADAT flags differ (e.g. JBAR_W_EDD=F, JC_W_EDD=T) the eval would
! otherwise solve J with a different method than the production
! sweep -- a silent residual inconsistency, not just lagged field.
! The entry value is restored in the epilogue: the host re-sets
! EDDINGTON at each loop head, but between evals it must read whatever
! the host left, not this sweep's EDD_CONT.
!
	EDDINGTON_SAVE=EDDINGTON
	EDDINGTON=EDD_CONT
!
! COMP_J_BLANK cold-starts FOLD on the first eval frequency so each
! trial sees the same Eddington-factor iteration history. Preserve the
! outer sweep's warm-start vector; otherwise the last JFNK trial would
! seed the next production sweep.
	IF(ALLOCATED(FOLD))THEN
	  IF(ALLOCATED(FOLD_SAVE))THEN
	    IF(SIZE(FOLD_SAVE) .NE. SIZE(FOLD))DEALLOCATE(FOLD_SAVE)
	  END IF
	  IF(.NOT. ALLOCATED(FOLD_SAVE))ALLOCATE(FOLD_SAVE(SIZE(FOLD)))
	  FOLD_SAVE=FOLD
	END IF
!
! The host already accumulated SE%BA / BA_T for this great iteration.
! DO_VAR_CONT and UPDATE_BA_FOR_LINE add into those arrays; a second
! sweep would stack another copy on every residual/JVP eval. The
! fallback SOLVEBA and any preconditioner refactor would then solve
! a BA that is N_eval times too large, and the population correction
! runs away. The residual only needs J and the rate sums (those
! paths are not gated on COMPUTE_BA). Hold the flag false for this
! sweep and put it back before returning -- [COMPUTE_BA] is the
! outer iteration's flag, not a VADAT key.
!
	COMPUTE_BA_SAVE=COMPUTE_BA
	COMPUTE_BA=.FALSE.
!
! edited 05-Oct-2026: UP_RATE_TWO/DOWN_RATE_TWO accumulate
! (+=) inside TWO_PHOT_RATE and are only re-zeroed by SET_TWO_PHOT_V3
! at the outer-iteration head, which this eval never calls. Without a
! bracket, eval k saw (production leftovers + k eval contributions),
! so F(x) depended on eval order and every FD JVP inherited a drift
! term that does not shrink with h. Save the production arrays, run
! this eval on a clean base, restore before returning.
!
! Each array gets its own ALLOCATED test: SET_TWO_PHOT_V3 allocates
! UP_RATE_TWO and DOWN_RATE_TWO together today, but a single shared
! guard would copy an unallocated array if only one were ever defined.
!
	IF(ALLOCATED(UP_RATE_TWO))THEN
	  IF(.NOT. ALLOCATED(UP_TWO_SAV))ALLOCATE(UP_TWO_SAV(ND,N_TWO))
	  UP_TWO_SAV=UP_RATE_TWO
	  UP_RATE_TWO=0.0_LDP
	END IF
	IF(ALLOCATED(DOWN_RATE_TWO))THEN
	  IF(.NOT. ALLOCATED(DOWN_TWO_SAV))ALLOCATE(DOWN_TWO_SAV(ND,N_TWO))
	  DOWN_TWO_SAV=DOWN_RATE_TWO
	  DOWN_RATE_TWO=0.0_LDP
	END IF
!
! Same bracket for the SL line-cooling accumulators STEQ_T_SCL /
! STEQ_T_NO_SCL: on a last-iteration eval they accumulate a second
! copy of the line sums and corrupt the L-error diagnostic the host
! writes after the sweep. (Oct-2026)
!
	IF(.NOT. ALLOCATED(SCL_SAV))ALLOCATE(SCL_SAV(ND))
	IF(.NOT. ALLOCATED(NOSCL_SAV))ALLOCATE(NOSCL_SAV(ND))
	SCL_SAV=STEQ_T_SCL
	NOSCL_SAV=STEQ_T_NO_SCL
	STEQ_T_SCL=0.0_LDP
	STEQ_T_NO_SCL=0.0_LDP
!
! Coupled-SOB line replay ([JFNK_COUPLED_SOB], default F): under
! DO_NONMONO_SOB the eval must also replay the SECTION='LINE' pass so
! the residual contains the Sobolev line rates the production assembly
! computes. That replay mutates the line-module workspace below
! (JBAR/ZNET_SIM/CHIL_MAT/...) -- JFNK_EVAL_LSTATE_V1('S') saved every
! array and scalar it can write in the entry-save block above, so the
! production state returns bit-for-bit at the epilogue restore.
!
! COMPUTE_EW is forced off for the whole eval: under it SUB_CMF_LINE
! would read/write LU_JEW records and corrupt the production JEW
! record trail. EW values are last-iteration diagnostics only -- they
! never enter the residual. Saved by the same bracket.
!
	IF(JFNK_EVAL_SOB_LINES)COMPUTE_EW=.FALSE.
!
! A coupled eval re-runs the whole frequency loop, so every per-frequency
! diagnostic (f-convergence warnings, solver banners) would hit OUTGEN
! once per residual/JVP eval and swamp the real iteration output.
! Redirect LUER to a scratch log for the sweep; the output is still
! kept for debugging. Reached only via JFNK_SWEEP_CB, i.e. under
! [JFNK_COUPLED] -- the real sweep never enters this subprogram.
!
	FLUSH(LUER)
	CALL GEN_ASCI_OPEN(LUER,'JFNK_EVAL.log','UNKNOWN','APPEND',' ',IZERO,IOS_EVAL)
! A failed open leaves LUER on OUTGEN; the eval still runs correctly,
! just without the chatter separation, so warn on stdout rather than
! abort.
	IF(IOS_EVAL .NE. 0)WRITE(6,'(A,I6)')
	1   ' WARNING: JFNK_RAD_SWEEP_V1 could not open JFNK_EVAL.log,'//
	2   ' IOS=',IOS_EVAL
!
	LAST_LINE=0			!Updated as each line is done
	DO WHILE(LAST_LINE .LT. N_LINE_FREQ .AND.
	1             VEC_TRANS_TYPE(LAST_LINE+1)(1:4) .NE. 'BLAN')
	        LAST_LINE=LAST_LINE+1
	END DO
	DO SIM_INDX=1,MAX_SIM
	  LINE_STORAGE_USED(SIM_INDX)=.FALSE.
	END DO
!
! Ensure none of the storage location for the variation of J with CHIL etc
! are being pointed at.
!
	DO SIM_INDX=1,MAX_SIM
	  LOW_POINTER(SIM_INDX)=0
	  UP_POINTER(SIM_INDX)=0
	END DO
!
	DO I=1,NM
	  VAR_IN_USE_CNT(I)=0
	  VAR_LEV_ID(I)=0
	  IMP_TRANS_VEC(I)=.FALSE.
	END DO
!
	NUM_OF_WEAK_LINES=0.0_LDP
	CONT_FREQ=0.0_LDP
!
!	DO I=1,ND
!	  IF(V(I) .LT. 1.0_LDP .AND. SIGMA(I) .LT. -1.0_LDP)THEN
!	    SIGMA(I)=0.0_LDP
!	  END IF
!	END DO
!
	ETA(1:ND)=1.0E-10_LDP; CHI(1:ND)=1.0E-10_LDP; ESEC(1:ND)=1.0E-11_LDP
	ETA_CONT(1:ND)=1.0E-10_LDP; CHI_CONT(1:ND)=1.0E-10_LDP
	ZETA(1:ND)=1.0E-10_LDP; THETA(1:ND)=0.1_LDP; CHI_SCAT(1:ND)=1.0E-10_LDP
	SOURCE(1:ND)=1.0E-10_LDP; ETA_NOSCAT(1:ND)=1.0E-10_LDP; CHI_NOSCAT(1:ND)=1.0E-10_LDP
!
! Enter loop for each continuum frequency.
!
	SUM_BA=0.0_LDP
	FL=NU(1)
	FLUSH(LUER)
	DO ML=1,NCF
	  FREQ_INDX=ML
	  FL=NU(ML)
! nu(k+1) for the KNOP compressing-branch frequency spacing (see above).
	  NU_NEXT_FREQ=NU(MIN(ML+1,NCF))
	  IF(ML .EQ. 1)THEN
	    FIRST_FREQ=.TRUE.
	  ELSE
	    FIRST_FREQ=.FALSE.
	  END IF
	  SECTION='CONTINUUM'
!
	  IF(NU_EVAL_CONT(ML) .NE. CONT_FREQ)THEN
	    COMPUTE_NEW_CROSS=.TRUE.
	    CONT_FREQ=NU_EVAL_CONT(ML)
	  ELSE
	    COMPUTE_NEW_CROSS=.FALSE.
	  END IF
	  FINAL_CONSTANT_CROSS=.TRUE.
	  IF(ML .EQ. NCF)THEN
	    FINAL_CONSTANT_CROSS=.TRUE.
	  ELSE
	    IF(NU_EVAL_CONT(ML+1) .EQ. CONT_FREQ)
	1                      FINAL_CONSTANT_CROSS=.FALSE.
	  END IF
!
! Compute quadrature weights for statistical equilibrium equations.
! TA is used as a work vector (dim ND)
!
	  CALL TUNE(IONE,'QUAD')
	  TMP_LOGICAL=FIXED_T .OR. LAMBDA_ITERATION
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(PHOT_ID)
!
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES .AND. COMPUTE_NEW_CROSS)THEN
	      DO J=1,ATM(ID)%N_XzV_PHOT
	       PHOT_ID=J
	       CALL QUAD_MULTI_V10(ATM(ID)%WSXzV(1,1,J), ATM(ID)%dWSXzVdT(1,1,J),
	1             ATM(ID)%WCRXzV(1,1,J),ATM(ID)%dWCRXzVdT(1,1,J),
	1             ATM(ID)%XzVLTE, ATM(ID)%dlnXzVLTE_dlnT, ATM(ID)%NXzV,
	1             ATM(ID)%XzVLTE_F_ON_S, ATM(ID)%EDGEXzV_F, ATM(ID)%NXzV_F,
	1             ATM(ID)%F_TO_S_XzV, CONT_FREQ,T,ND,
	1             COMPUTE_BA,TMP_LOGICAL,LST_ITERATION,
	1             ION_ID(ID), ATM(ID)%ZXzV, PHOT_ID, ID)
	      END DO
	    END IF
	  END DO
!$OMP END PARALLEL DO
	  CALL TUNE(ITWO,'QUAD')
!
!	  ID=1; L=71
!	  DO K=1,ATM(ID)%NXzV
!	   WRITE(314,'(ES16.8,I6,4ES14.4)')FL,K,ATM(ID)%WSXzV(K,L,1),ATM(ID)%dWSXzVdT(K,L,1),
!	1 ATM(ID)%WCRXzV(K,L,1),ATM(ID)%dWCRXzVdT(K,L,1)
!	  END DO
!
! 
!
	IF(XRAYS .AND. COMPUTE_NEW_CROSS)THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(T1)
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES .AND. ATM(ID+1)%XzV_PRES)THEN
	      T1=AT_NO(SPECIES_LNK(ID))+1-ATM(ID)%ZXzV		!Number of electrons
	      CALL QUAD_X_GEN_V5(AT_NO(SPECIES_LNK(ID)),T1,
	1           ATM(ID)%WSE_X_XzV,      ATM(ID)%WCR_X_XzV, CONT_FREQ,
	1           ATM(ID)%XzVLTE,         ATM(ID)%NXzV,
	1           ATM(ID)%XzVLTE_F_ON_S,  ATM(ID)%EDGEXzV_F,
	1           ATM(ID)%F_TO_S_XzV,     ATM(ID)%NXzV_F,
	1           ATM(ID+1)%EDGEXzV_F,    ATM(ID+1)%NXzV_F, ND)
	    END IF
	  END DO
!$OMP END PARALLEL DO
	END IF
!
! 
!
! Include lines
!
	CALL TUNE(IONE,'SET_LINE_OPAC')
        CALL SET_LINE_OPAC(POPS_EVAL,NU,ML,LAST_LINE,N_LINE_FREQ,
	1         LST_DEPTH_ONLY,LUER,ND,NT,NCF,MAX_SIM)
	CALL TUNE(ITWO,'SET_LINE_OPAC')
!
	CALL INIT_LINE_OPAC_VAR_V2(LAST_LINE,LUER,ND,TX_OFFSET,MAX_SIM,NM)
!
! Determine which method will be used to compute continuum intensity.
!
	  IF(ACCURATE .AND. ALL_FREQ)THEN
	    THIS_FREQ_EXT=.TRUE.
	  ELSE IF( ACCURATE .AND. FL .GT. ACC_FREQ_END )THEN
	    THIS_FREQ_EXT=.TRUE.
	  ELSE
	    THIS_FREQ_EXT=.FALSE.
	  END IF
!
	  IF(IMPURITY_CODE)THEN
!
! Obtain previously compute continuum opacities, and mean intensities.
!
	    INCLUDE 'GET_J_CHI.INC'
	  ELSE
!
! Compute opacity and emissivity.
!
	    IF(USE_FIXED_J)THEN
	      IF(COMPUTE_NEW_CROSS)THEN
                T1=-HDKT*CONT_FREQ
                EMHNUKT_CONT(1:ND)=EXP(T1/T(1:ND))
                T1=-HDKT*FL
                EMHNUKT(1:ND)=EXP(T1/T(1:ND))
	      END IF
	    ELSE
	      CALL TUNE(IONE,'C_OPAC')
	      CALL COMP_OPAC(POPS_EVAL,NU_EVAL_CONT,FQW,
	1                FL,CONT_FREQ,FREQ_INDX,NCF,
	1                SECTION,ND,NT,LST_DEPTH_ONlY)
	      CALL TUNE(ITWO,'C_OPAC')
	    END IF
!
! Since resonance zones included, we must add the line opacity and
! emissivity to the raw continuum values. We first save the pure continuum
! opacity and emissivity. These are used in carrying the variation of J from
! one frequency to the next.
!
	    CALL TUNE(IONE,'RS_ZONE')
	    DO SIM_INDX=1,MAX_SIM
	      IF(RESONANCE_ZONE(SIM_INDX))THEN
	        DO I=1,ND
	          CHI(I)=CHI(I)+CHIL_MAT(I,SIM_INDX)*LINE_PROF_SIM(I,SIM_INDX)
	          ETA(I)=ETA(I)+ETAL_MAT(I,SIM_INDX)*LINE_PROF_SIM(I,SIM_INDX)
	        END DO
	      END IF
	    END DO
	    CALL TUNE(ITWO,'RS_ZONE')
!
!	    DO I=1,ND
!	      IF(CHI(I)*R(I) .LT. 1.0D-04)THEN
!	         CHI(I)=CHI(I)-CHI_SCAT(I)
!	         CHI_SCAT(I)=1.0D-04/R(I)
!	         CHI(I)=CHI(I)+CHI_SCAT(I)
!	      END IF
!	    END DO
!
! CHECK for negative line opacities. NEG_OPAC_FAC is the factor we
! multiply the line opacities by so that the total opacity is positive.
! We do not distinguish between lines. Two different options are possible.
! The first, 'ESEC_CHK' was in use for years, and is probably the preferred
! option. The second, 'SRCE_CHK', was introduced to overcome problems in
! O Star models. In particular, in some models a negative optical depth
! could occur on some iteartions at depths where ABS(TAUL) was still very
! large (primraily in far IT transitions [e.g. H(9-8)].
!
	    AT_LEAST_ONE_NEG_OPAC=.FALSE.
	    NEG_OPACITY(1:ND)=.FALSE.
	    NEG_OPAC_FAC(1:ND)=1.0_LDP
	    IF(NEG_OPAC_OPTION .EQ. 'SRCE_CHK')THEN
	      DO I=1,ND
	        IF(CHI(I) .LT. CHI_CONT(I) .AND.
	1            CHI(I) .LT. 0.1_LDP*ETA(I)*CHI_NOSCAT(I)/ETA_CONT(I) )THEN
	          CHI(I)=0.1_LDP*ETA(I)*CHI_NOSCAT(I)/ETA_CONT(I)
	          NEG_OPACITY(I)=.TRUE.
	          NEG_OPAC_FAC(I)=0.0_LDP
	          AT_LEAST_ONE_NEG_OPAC=.TRUE.
	        ELSE IF(CHI(I) .LT. 0.1_LDP*CHI_SCAT(I))THEN
	          CHI(I)=0.1_LDP*CHI_SCAT(I)
	          NEG_OPACITY(I)=.TRUE.
	          NEG_OPAC_FAC(I)=0.0_LDP
	          AT_LEAST_ONE_NEG_OPAC=.TRUE.
	        END IF
	      END DO
	    ELSE IF(NEG_OPAC_OPTION .EQ. 'ESEC_CHK')THEN
	      DO I=1,ND
	        IF(CHI(I) .LT. 0.1_LDP*CHI_SCAT(I))THEN
	          T1=CHI(I)
	          CHI(I)=0.1_LDP*CHI_SCAT(I)
	          NEG_OPACITY(I)=.TRUE.
!	          NEG_OPAC_FAC(I)=(CHI(I)-CHI_CONT(I))/(T1-CHI_CONT(I))
	          NEG_OPAC_FAC(I)=0.0_LDP
	          AT_LEAST_ONE_NEG_OPAC=.TRUE.
	        END IF
	      END DO
	    END IF
!
! edited 18-Oct-2026: same [KN_NO_GAIN] CHI>=CHI_SCAT
! floor as in the main iteration loop above; applied to this
! post-iteration pass so the final spectrum is not a maser spike.
!
	    IF(DO_NONMONO_KNOP .AND. KN_NO_GAIN)THEN
	      DO I=1,ND
	        IF(CHI(I) .LT. CHI_SCAT(I))THEN
	          T1=CHI_SCAT(I)/MAX(CHI(I),1.0E-30_LDP*CHI_SCAT(I))
	          IF(T1 .GT. KN_NOGAIN_RMAX)THEN
	            KN_NOGAIN_RMAX=T1; KN_NOGAIN_NU=FL
	          END IF
	          KN_NOGAIN_CNT=KN_NOGAIN_CNT+1
	          KN_NOGAIN_DMIN=MIN(KN_NOGAIN_DMIN,I)
	          KN_NOGAIN_DMAX=MAX(KN_NOGAIN_DMAX,I)
	          CHI(I)=CHI_SCAT(I)
	          NEG_OPACITY(I)=.TRUE.
	          NEG_OPAC_FAC(I)=0.0_LDP
	          AT_LEAST_ONE_NEG_OPAC=.TRUE.
	        END IF
	      END DO
	    END IF
!
	    IF(LST_ITERATION .AND. AT_LEAST_ONE_NEG_OPAC)THEN
	      WRITE(LU_NEG,'(A,1P,E14.6)')
	1         ' Neg opacity for transition for frequency ',FL
	      DO SIM_INDX=1,MAX_SIM
	        IF(RESONANCE_ZONE(SIM_INDX))THEN
	          WRITE(LU_NEG,'(1X,A)')TRANS_NAME_SIM(SIM_INDX)
	        END IF
	      END DO
	      J=0
	      K=0
	      DO I=1,ND
	       IF(NEG_OPACITY(I) .AND. K .EQ. 0)K=I
	       IF(NEG_OPACITY(I))J=I
	      END DO
	      WRITE(LU_NEG,'(A,2X,I3,5X,A,2XI3)')
	1        ' 1st depth',K,'Last depth',J
	    END IF
!
	    DO I=1,ND
	      ZETA(I)=ETA(I)/CHI(I)
	      THETA(I)=CHI_SCAT(I)/CHI(I)
	    END DO
!
	    IF(LST_ITERATION .AND. ML .NE. NCF)THEN
	      DO I=1,N_TAU_EDGE
	        IF(NU(ML) .GE. TAU_EDGE(I) .AND.
	1                       NU(ML+1) .LT. TAU_EDGE(I))THEN
	          T1=LOG(CHI_CONT(5)/CHI_CONT(1))/LOG(R(1)/R(5))
	          IF(I .EQ. 1)WRITE(LUER,'(A)')' '
	          WRITE(LUER,'(A,1P,E11.4,A,E10.3)')' Tau(Nu=',NU(ML),
	1            ') at outer boundary is:',CHI_CONT(1)*R(1)/MAX(T1-1.0D0,1.0D0)
	          IF(I .EQ. N_TAU_EDGE)WRITE(LUER,'(A)')' '
	        END IF
	      END DO
	    END IF
!
! Compute continuum intensity.
!
	    CALL TUNE(IONE,'COMP_J')
!	    INCLUDE 'COMP_JCONT_V4.INC'	
            CALL COMP_J_BLANK(SECTION,EDDINGTON,FL,FREQ_INDX,FIRST_FREQ,LST_ITERATION,
	1                              MAXCH,LUER,LU_ES,LU_JCOMP,LU_EDD,ACCESS_F,
	1                              ND,NC,NP,NCF,NDEXT,NCEXT,NPEXT)
	    CALL TUNE(ITWO,'COMP_J')
	    IF(JFNK_IN_EVAL .AND. JFNK_EVAL_BROKEN)EXIT
	  END IF
! 
!
! Increment the RADIATIVE EQUILIBRIUM equation due to radiation field at this
! frequency. The correction for non-coherent electron scattering allows
! for the fact that the electron-scattering emissivity is ESEC*RJ_ES, not
! ESEC*RJ.
!
! ETA_CONT includes all emissivity sources, including X-ray emission produced
! by mechanical or magnetic energy deposition. This should not be included
! in the radiatively equilibrium equation, hence we subtract out the
! emissivity due to mechanical processes. NB: ETA_NOSCAT does not include
! mechanical term.
!
	  DO K=1,ND
	    STEQ_T(K)=STEQ_T(K)+ FQW(ML)*(CHI_NOSCAT(K)*RJ(K) - ETA_NOSCAT(K))
	  END DO
	  IF(.NOT. COHERENT_ES)THEN
	    STEQ_T(:)=STEQ_T(:)+FQW(ML)*ESEC(:)*(RJ(:)-RJ_ES(:))
	  END IF
!
	  CALL COMP_VAR_JREC_V2(JREC,dJRECdT,JPHOT,JREC_CR,dJREC_CRdT,JPHOT_CR,BPHOT_CR,
	1       RJ,EMHNUKT,T,NU(ML),FQW(ML),TWOHCSQ,HDKT,ND,COMPUTE_NEW_CROSS)
!
! Increment the S.E. equations due to radiation field at this
! frequency.
!
! At the same time, we compute the quadrature weights associated with
! the intensity for each depth point and each equation. QFV must be zeroed
! before calling EVALSE_QWVJ. QFV is incremented - not set. Allows for
! bound-free processes to both the ground and excited states (necessary
! for CIII).
!
	IF(FINAL_CONSTANT_CROSS)THEN
	  DO ID=1,NION
	    IF(SE(ID)%XzV_PRES)THEN
	      SE(ID)%QFV_R(:,:)=0.0_LDP		!NT,ND
	      SE(ID)%QFV_P(:,:)=0.0_LDP
	      SE(ID)%QFV_R_EHB(:,:)=0.0_LDP		!NT,ND
	      SE(ID)%QFV_P_EHB(:,:)=0.0_LDP
	    END IF
	  END DO
	END IF
!
! Need to fix parallization issue with update of STEQ_T_ED inside EVALSE_QWVJ_V8
!
	IF(FINAL_CONSTANT_CROSS)THEN
	  CALL TUNE(IONE,'EVALSE')
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(ID_SAV)
	  DO ID=1,NUM_IONS-1
	    ID_SAV=ID
	    IF(ATM(ID)%XzV_PRES)THEN
	      DO J=1,ATM(ID)%N_XzV_PHOT
	        CALL EVALSE_QWVJ_V8(ID_SAV,
	1         ATM(ID)%WSXzV(1,1,J), ATM(ID)%WCRXzV(1,1,J),
	1         ATM(ID)%XzV, ATM(ID)%XzVLTE,
	1         ATM(ID)%NXzV, ATM(ID)%XzV_ION_LEV_ID(J),
	1         ATM(ID+1)%XzV, ATM(ID+1)%LOG_XzVLTE, ATM(ID+1)%NXzV,
	1         JREC,JPHOT,JREC_CR,JPHOT_CR,NT,ND)
	      END DO
	    END IF
	  END DO
!$OMP END PARALLEL DO
	  CALL TUNE(ITWO,'EVALSE')
	END IF
!
	CALL TUNE(IONE,'LOWT')
	CALL EVALSE_LOWT_V2(RJ,NU(ML),FQW(ML),COMPUTE_BA,NT,ND,FIRST_FREQ)
	CALL TUNE(ITWO,'LOWT')
!
! 
! Note that ATM(ID+2)%EQXzV is the ion equation. Since Auger ionization,
! 2 electrons are ejected.
!
	IF(XRAYS .AND. FINAL_CONSTANT_CROSS)THEN
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) PRIVATE(ID_SAV)
	  DO ID=1,NUM_IONS-1
	    ID_SAV=ID
	    IF(ATM(ID)%XzV_PRES .AND. ATM(ID+1)%XzV_PRES)THEN
	      CALL EVALSE_X_QWVJ_V4(ID_SAV,ATM(ID)%WSE_X_XzV,
	1          ATM(ID)%XzV,   ATM(ID)%XzVLTE,   ATM(ID)%NXzV,
	1          ATM(ID+1)%XzV, ATM(ID+1)%XzVLTE, ATM(ID+1)%NXzV, ATM(ID+2)%EQXzV,
	1          JREC,JPHOT,ND,NION)
	    END IF
	  END DO
!$OMP END PARALLEL DO
	END IF
!
! 
!
! Compute the recombination, photoionization and cooling rates.
!
	IF(LST_ITERATION .AND. FINAL_CONSTANT_CROSS .AND.
	1   .NOT. JFNK_IN_EVAL)THEN ! .AND. .NOT. USE_FIXED_J)THEN
	  CALL TUNE(IONE,'PRRRCOOL')
!
	  DO ID=1,NUM_IONS-1
	    IF(ATM(ID)%XzV_PRES)THEN
	      DO J=1,ATM(ID)%N_XzV_PHOT
	        CALL PRRR_SL_V6(
	1          ATM(ID)%APRXzV,        ATM(ID)%ARRXzV,
	1          ATM(ID)%BFCRXzV,      ATM(ID)%FFXzV,
	1          ATM(ID)%WSXzV(1,1,J), ATM(ID)%WCRXzV(1,1,J),
	1          ATM(ID)%XzV,          ATM(ID)%XzVLTE,
	1          ATM(ID)%NXzV,         ATM(ID)%ZXzV,
	1          ATM(ID+1)%XzV,        ATM(ID+1)%LOG_XzVLTE,
	1          ATM(ID+1)%NXzV, J,    ATM(ID)%XzV_ION_LEV_ID(J),
	1          ED,T,JREC,JPHOT,JREC_CR,JPHOT_CR,BPHOT_CR,
	1          FL,CONT_FREQ,ZERO_REC_COOL_ARRAYS,ND)
	      END DO
!	      IF(TRIM(ION_ID(ID)) .EQ. 'NI')THEN
!	        WRITE(184,'(3ES16.8,4ES14.4)')FL,CONT_FREQ,JREC(10),JPHOT(10),ATM(ID)%ARRXzV(1,10)
!	      END IF
	    END IF
!
	    IF(ATM(ID)%XzV_PRES .AND. ATM(ID+1)%XzV_PRES .AND. XRAYS)THEN
	      CALL X_RRR_COOL_V6(X_RECOM(1,ATM(ID)%INDX_XzV),
	1            X_COOL(1,ATM(ID)%INDX_XzV), ATM(ID)%WSE_X_XzV,
	1            ATM(ID)%WCR_X_XzV,
	1            ATM(ID)%XzV,        ATM(ID)%LOG_XzVLTE,     ATM(ID)%NXzV,
	1            ATM(ID+1)%XzV_F,    ATM(ID+1)%LOG_XzVLTE_F, ATM(ID+1)%NXzV_F,
	1            JREC,JPHOT,JREC_CR,JPHOT_CR,
	1            ZERO_REC_COOL_ARRAYS,ND,L_TRUE)
	    END IF
	  END DO
	  ZERO_REC_COOL_ARRAYS=.FALSE.
!
	CALL TUNE(ITWO,'PRRRCOOL')
	END IF 			!Only evaluate if last iteration.
!
	IF(LST_ITERATION .AND. .NOT. USE_FIXED_J .AND.
	1   .NOT. JFNK_IN_EVAL)THEN
	  CALL PRRR_LOWT_V2(RJ,NU(ML),FQW(ML),ND,FIRST_FREQ)
	END IF
!
! 
!
! Update line net rates, and the S.E. Eq. IFF we have finished a line
! transition.
!
	CALL TUNE(IONE,'JBAR_SIM')
	DO SIM_INDX=1,MAX_SIM
	  IF(RESONANCE_ZONE(SIM_INDX))THEN
	    DO I=1,ND
!
! edited 29-Oct-2026: eval-sweep mirror of the real-sweep
! guard -- ETAL_MAT=0 resonances contribute no bracket term
! (0*Inf -> NaN in STEQ_T on empty upper levels).
! edited 04-Dec-2026: widened to the division-overflow boundary,
! mirror of the real-sweep edit; see the comment there.
!
	      IF(ETAL_MAT(I,SIM_INDX) .GT.
	1          RJ(I)*CHIL_MAT(I,SIM_INDX)/HUGE(1.0_LDP))
	1      ZNET_SIM(I,SIM_INDX)=ZNET_SIM(I,SIM_INDX) + LINE_QW_SIM(I,SIM_INDX)*
	2          (1.0_LDP-RJ(I)*CHIL_MAT(I,SIM_INDX)/ETAL_MAT(I,SIM_INDX))
	      JBAR_SIM(I,SIM_INDX)=JBAR_SIM(I,SIM_INDX) + LINE_QW_SIM(I,SIM_INDX)*RJ(I)
	      LINE_QW_SUM(I,SIM_INDX)=LINE_QW_SUM(I,SIM_INDX) + LINE_QW_SIM(I,SIM_INDX)
	    END DO
	  END IF
	END DO
	CALL TUNE(ITWO,'JBAR_SIM')
!
! Update the S.E. Eq. IFF we have finished a line transition (i.e. are at
! the final point of the resonance zone.)
!
! NB: The line term in the RE equations is not needed since it is included
! directly with continuum integration.
!
	DO SIM_INDX=1,MAX_SIM
	  IF( END_RES_ZONE(SIM_INDX) )THEN
            T1=FL_SIM(SIM_INDX)*EMLIN
	    NL=SIM_NL(SIM_INDX)
	    NUP=SIM_NUP(SIM_INDX)
	    I=SIM_LINE_POINTER(SIM_INDX)
	    ID=VEC_ID(I)
	    MNL_F=VEC_MNL_F(I);     MNL=ATM(ID)%F_TO_S_XzV(MNL_F)
	    MNUP_F=VEC_MNUP_F(I);   MNUP=ATM(ID)%F_TO_S_XzV(MNUP_F)
	    SCL_FAC=1.0_LDP
	    IF(SCL_LINE_COOL_RATES)THEN
	      SCL_FAC=(AVE_ENERGY(NL)-AVE_ENERGY(NUP))/FL_SIM(SIM_INDX)
	      IF(ABS(SCL_FAC-1.0_LDP) .GT. SCL_LINE_HT_FAC)SCL_FAC=1.0_LDP
	    END IF
	    DO K=1,ND					!Equation depth
	      T4=SCL_FAC
	      IF(POP_ATOM(K) .GE. SCL_LINE_DENSITY_LIMIT)T4=1.0_LDP
	      T2=EINA(SIM_INDX)*ATM(ID)%XzV_F(MNUP_F,K)*ZNET_SIM(K,SIM_INDX)
	      T3=T4*ETAL_MAT(K,SIM_INDX)*ZNET_SIM(K,SIM_INDX)
	      SE(ID)%STEQ(MNUP,K)=SE(ID)%STEQ(MNUP,K) - T2
	      SE(ID)%STEQ(MNL,K) =SE(ID)%STEQ(MNL,K) + T2
	      STEQ_T(K)=STEQ_T(K) - T3
	    END DO
	    T2=EINA(SIM_INDX)*ATM(ID)%XzV_F(MNUP_F,5)*ZNET_SIM(5,SIM_INDX)
	  END IF
	END DO
!
! 
!
! Allow for the variation of the continuous radiation field.
!
	  IF(COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION .AND.
	1                     .NOT. IMPURITY_CODE)THEN
!
! Solve for the perturbations to J in terms of the perturbations
! to CHI and ETA.
!
	    CALL TUNE(IONE,'C_VARCONT')
!	      INCLUDE 'VARCONT.INC'
              CALL DO_VAR_CONT(POPS_EVAL,SECTION,EDDINGTON,
	1                    FL,CONT_FREQ,FREQ_INDX,FIRST_FREQ,TX_OFFSET,
	1                    ND,NC,NP,NUM_BNDS,DIAG_INDX,NT,NM,
	1                    NDEXT,NCEXT,NPEXT,MAX_SIM,NM_KI)
	    CALL TUNE(ITWO,'C_VARCONT')
!
! NB: VJ, VCHI, and VETA must not be modified until we have updated the
!     BA array.
!
	  END IF
!
! 
	  IF(USE_ELEC_HEAT_BAL .AND. COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION)THEN
	    CALL BA_EHB_BF_UPDATE_V1(VJ,ETA,CHI,POPS_EVAL,RJ,
	1              FL,FQW(ML),COMPUTE_NEW_CROSS,FINAL_CONSTANT_CROSS,DO_SRCE_VAR_ONLY,
	1              NION,NT,NUM_BNDS,ND,IONE,ND)
	  END IF
!
! Modify the BA matrix for terms in the statistical equilibrium
! equations which are multiplied by RJ. NB. This is not for the
! variation of RJ - rather the multiplying factors. This section
! must be done for a LAMBDA iteration.
!
	CALL UPDATE_BA_FOR_LINE(FL,FQW(ML),FREQ_INDX,
	1              POPS_EVAL,JREC,dJRECdT,JPHOT,
	1              ND,NT,NUM_BNDS,NION,DIAG_INDX,
	1              TX_OFFSET,MAX_SIM,NM,NCF,NLF,
	1              LUER,FINAL_CONSTANT_CROSS,LST_ITERATION)
!
! 
!
! Free up LINE storage locations. Removal is done in 3 ways, but only 2 here.
! Recall that frequencies are ordered from highest to lowest, and that we
! integrate from blue to red.
!
! 1. Lines interact over at most 2Vinf from last point of resonance zone. Thus
!      when the current frequency is 2Vinf (converted to frequency units)
!      lower than the last frequency in the lines resonance zone it can safely
!      be removed.
!
! 2. Line is removed when the current frequency is lower by EXT_LINE_VAR*VINF
!      (converted to frequency units) than the last frequency in the resonance
!       zone. This is a control parameter, and may be used to speed up the code.
!       NB: EXT_LINE_VAR >= 0. Due to strong line overlap, it was found that
!       this method of line removal can cause issues when Vinf ~ 0 (e.g., in a
!       plane-parallel model). We thus put in a restriction of 300 km/s.
!
! 3. To make way for another line. This is only done when necessary, and is
!      done elsewhere. Only requirement is that the current frequency
!      is lower that the last frequency of the resonance zone.
!
	CALL TUNE(IONE,'CHK_L_FIN')
        T2=MAX(V(1),600.0_LDP)
        IF(DO_NONMONO_SOB .OR. DO_NONMONO_KNOP)T2=MAX(VINF,600.0_LDP)
        T1=1.0_LDP-EXT_LINE_VAR*T2/2.998E+05_LDP
	DO SIM_INDX=1,MAX_SIM
	  IF(LINE_STORAGE_USED(SIM_INDX))THEN
!
! Check whether need storage location for net rate etc. We keep the storage
! until the line levels are removed the line variation setcion.
!
	    L=SIM_LINE_POINTER(SIM_INDX)
	    IF(NU(ML) .LT. NU(LINE_END_INDX_IN_NU(L))*T1)THEN
	      SIM_LINE_POINTER(SIM_INDX)=0
              LINE_STORAGE_USED(SIM_INDX)=.FALSE.
	      LINE_LOC(L)=0
	    END IF
!
! Zero variation storage, if in use, and the storage location is not also
! being used by some other line.
!
	    IF(COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION .AND.
	1        NU(ML) .LT. NU(LINE_END_INDX_IN_NU(L))*T1 .AND.
	1                                 .NOT. WEAK_LINE(SIM_INDX))THEN
	      NL=LOW_POINTER(SIM_INDX)
	      VAR_IN_USE_CNT(NL)=VAR_IN_USE_CNT(NL)-1
	      IF(VAR_IN_USE_CNT(NL) .EQ. 0)THEN
!$OMP PARALLEL WORKSHARE
	        TX(:,:,NL)=0.0_LDP	!ND,ND,NM
	        TVX(:,:,NL)=0.0_LDP	!ND-1,ND,NM
	        dZ(NL,:,:,:)=0.0_LDP	!NM,NUM_BNDS,ND,MAX_SIM
	        VAR_LEV_ID(NL)=0
!$OMP END PARALLEL WORKSHARE
	      END IF
	      LOW_POINTER(SIM_INDX)=0
!
	      NUP=UP_POINTER(SIM_INDX)
	      VAR_IN_USE_CNT(NUP)=VAR_IN_USE_CNT(NUP)-1
	      IF(VAR_IN_USE_CNT(NUP) .EQ. 0)THEN
!$OMP PARALLEL WORKSHARE
	        TX(:,:,NUP)=0.0_LDP	!ND,ND,NM
	        TVX(:,:,NUP)=0.0_LDP	!ND-1,ND,NM
	        dZ(NUP,:,:,:)=0.0_LDP	!NM,NUM_BNDS,ND,MAX_SIM
	        VAR_LEV_ID(NUP)=0
!$OMP END PARALLEL WORKSHARE
	      END IF
	      UP_POINTER(SIM_INDX)=0
	    END IF			!Outside region of influence by line?
	  END IF			!Line is in use.
	END DO				!Loop over line
	CALL TUNE(ITWO,'CHK_L_FIN')
!
! 
!
	CALL TWO_PHOT_RATE(T,RJ,FL,FQW(ML),ND,NT)
!
! 
!
! Compute flux distribution and luminosity (in L(sun)) of star. NB: For
! NORDFLUX we always assume coherent scattering.
!
!
	CALL TUNE(IONE,'FLUX_DIST')
	IF(THIS_FREQ_EXT .AND. .NOT. CONT_VEL)THEN
!
! Since ETAEXT is not required any more, it will be used
! flux.
!
	  S1=(ETA(1)+RJ(1)*CHI_SCAT(1))/CHI(1)
	  CALL MULTVEC(SOURCEEXT,ZETAEXT,THETAEXT,RJEXT,NDEXT)
	  CALL NORDFLUX(TA,TB,TC,XM,DTAU,REXT,Z,PEXT,
	1               SOURCEEXT,CHIEXT,dCHIdR,HQWEXT,ETAEXT,
	1               S1,THK_CONT,DIF,DBB,IC,NCEXT,NDEXT,NPEXT,METHOD)
	  CALL UNGRID(SOB,ND,ETAEXT,NDEXT,POS_IN_NEW_GRID)
	  SOB(2)=ETAEXT(2)				!Special case
!
! Compute observed flux in Janskys for an object at 1 kpc .
!	(const=dex(23)*2*pi*dex(20)/(3.0856dex(21))**2 )
!
	  N_OBS=NCF
	  OBS_FREQ(ML)=FL
	  OBS_FLUX(ML)=6.599341_LDP*SOB(1)*2.0_LDP		!2 DUE TO 0.5U
	ELSE IF(CONT_VEL)THEN
!
! TA is a work vector. TB initially used for extended SOB.
!
	   IF(ACCURATE)THEN
	     CALL REGRID_H(TB,REXT,RSQHNU,HFLUX_AT_OB,HFLUX_AT_IB,NDEXT,TA)
	     DO I=1,ND
	       SOB(I)=TB(POS_IN_NEW_GRID(I))
	     END DO
	   ELSE
	     CALL REGRID_H(SOB,R,RSQHNU,HFLUX_AT_OB,HFLUX_AT_IB,ND,TA)
	   END IF
	   IF(PLANE_PARALLEL .OR. PLANE_PARALLEL_NO_V)THEN
	     SOB(1)=HFLUX_AT_OB; SOB(ND)=HFLUX_AT_IB
	     SOB(1:ND)=SOB(1:ND)*R(ND)*R(ND)
	   END IF
!
! COMP_OBS_V2 keeps SAVE'd state (OBS_INDX, NU_STORE cursor), so a
! trial IPLUS during a JFNK eval sweep would write a trial entry into
! OBS_FLUX and corrupt the storage/interpolation state the production
! pass relies on.  Skip the call under JFNK_IN_EVAL; the production
! sweep always has JFNK_IN_EVAL=F so behaviour there is unchanged.
!
	   IF(.NOT. JFNK_IN_EVAL)
	1   CALL COMP_OBS_V2(IPLUS,FL,
	1           IPLUS_STORE,NU_STORE,NST_CMF,
	1           MU_AT_RMAX,HQW_AT_RMAX,OBS_FREQ,OBS_FLUX,N_OBS,
	1           V_AT_RMAX,RMAX_OBS,'IPLUS','LIN_INT',DO_FULL_REL_OBS,
	1           FIRST_OBS_COMP,NP_OBS)
!
	ELSE
	  S1=(ETA(1)+RJ(1)*CHI_SCAT(1))/CHI(1)
	  CALL MULTVEC(SOURCE,ZETA,THETA,RJ,ND)
	  CALL NORDFLUX(TA,TB,TC,XM,DTAU,R,Z,P,SOURCE,CHI,THETA,HQW,SOB,
	1               S1,THK_CONT,DIF,DBB,IC,NC,ND,NP,METHOD)
!
! Compute observed flux in Janskys for an object at 1 kpc .
!	(const=dex(23)*2*pi*dex(20)/(3.0856dex(21))**2 )
!
	  N_OBS=NCF
	  OBS_FREQ(ML)=FL
	  OBS_FLUX(ML)=6.599341_LDP*SOB(1)*2.0_LDP		!2 DUE TO 0.5U
	END IF
!
	IF(PLANE_PARALLEL .OR. PLANE_PARALLEL_NO_V)THEN
	  H_MOM(1:ND)=SOB(1:ND)/R(ND)/R(ND)
	ELSE
	  H_MOM(1:ND)=SOB(1:ND)/R(1:ND)/R(1:ND)
	END IF
!
! Evaluate (CMF) observd X-ray luminosities.
!
	  IF(ML .EQ. 1)THEN
	    OBS_XRAY_LUM_0P1=0.0_LDP
	    OBS_XRAY_LUM_1keV=0.0_LDP
	  END IF
	  T3=4.1274E-12_LDP
	  IF(NU(ML) .GT. 241.7988_LDP)OBS_XRAY_LUM_1keV=OBS_XRAY_LUM_1keV+T3*FQW(ML)*SOB(1)
	  IF(NU(ML) .GT. 24.17988_LDP)OBS_XRAY_LUM_0P1=OBS_XRAY_LUM_0P1+T3*FQW(ML)*SOB(1)
!
! Compute the luminosity, the FLUX mean opacity, and the ROSSELAND
! mean opacities.
!
	IF(ML .EQ. 1)THEN		!Need to move to main loop imit.
	  DO I=1,ND
	    RLUMST(I)=0.0_LDP
	    J_INT(I)=0.0_LDP
	    H_INT(I)=0.0_LDP
	    DJDt_TERM(I)=0.0_LDP
	    DJDt_FLUX(I)=0.0_LDP
	    K_INT(I)=0.0_LDP
	    FLUX_MEAN(I)=0.0_LDP
	    ROSS_MEAN(I)=0.0_LDP
	    PLANCK_MEAN(I)=0.0_LDP
	    ABS_MEAN(I)=0.0_LDP
	    INT_dBdT(I)=0.0_LDP
	  END DO
	END IF
	T1=TWOHCSQ*HDKT*FQW(ML)*(NU(ML)**4)
	T3=TWOHCSQ*FQW(ML)*(NU(ML)**3)
	DO I=1,ND		              !(4*PI)**2*Dex(+20)/L(sun)
	  T2=SOB(I)*FQW(ML)*4.1274E-12_LDP
!
! edited 29-Oct-2026: temporary NaN localization. The
!  restart dies on non-finite RLUMST(ND); print
! the first few (frequency,depth) pairs whose flux went non-finite
! plus the local J/CHI/T context, capped to keep OUTGEN readable.
!
	  IF(.NOT. (T2 .LE. HUGE(1.0_LDP)) .AND.
	1     RLUMST_NAN_CNT .LT. 40)THEN
	    RLUMST_NAN_CNT=RLUMST_NAN_CNT+1
	    WRITE(LUER,'(A,I6,A,ES14.6,A,I4,A,4ES12.4)')
	1   '  RLUMST NaN: ML=',ML,' FL=',FL,' I=',I,
	2   ' SOB,RJ,CHI,T=',SOB(I),RJ(I),CHI(I),T(I)
	  END IF
	  RLUMST(I)=RLUMST(I)+T2
	  J_INT(I)=J_INT(I)+RJ(I)*FQW(ML)*4.1274E-12_LDP
	  H_INT(I)=H_INT(I)+H_MOM(I)*FQW(ML)*4.1274E-12_LDP
	  K_INT(I)=K_INT(I)+K_MOM(I)*FQW(ML)*4.1274E-12_LDP
	  DJDt_FLUX(I)=DJDt_FLUX(I)+DJDt_TERM(I)*FQW(ML)*4.1274E-12_LDP
	  FLUX_MEAN(I)=FLUX_MEAN(I)+T2*CHI(I)
	  ABS_MEAN(I)=ABS_MEAN(I)+4.1274E-12_LDP*FQW(ML)*(CHI(I)-CHI_SCAT(I))*RJ(I)
	  T4=1.0_LDP-EMHNUKT(I)
	  IF(HDKT*FL/T(I) .LT. 1.0E-4_LDP)
	1    T4=(HDKT*FL/T(I))*(1.0_LDP-0.5_LDP*(HDKT*FL/T(I))*
	2        (1.0_LDP-(HDKT*FL/T(I))/3.0_LDP))
	  T2=T1*EMHNUKT(I)/(  ( T4*T(I) )**2  )
	  INT_dBdT(I)=INT_dBdT(I)+T2
	  ROSS_MEAN(I)=ROSS_MEAN(I)+T2/MAX(CHI(I),1.0E-30_LDP)
!	  PLANCK_MEAN(I)=PLANCK_MEAN(I)+T3*CHI_NOSCAT(I)*EMHNUKT(I)/(1.0D0-EMHNUKT(I))
	  PLANCK_MEAN(I)=PLANCK_MEAN(I)+T3*(CHI(I)-CHI_SCAT(I))*EMHNUKT(I)/T4
	END DO
	T1=SPEED_OF_LIGHT()*1.0E-05_LDP
	DO J=1,N_FLUX_MEAN_BANDS
	  IF(0.01_LDP*T1/FL .LT. LAM_FLUX_MEAN_BAND_END(J))THEN
	     BAND_FLUX_MEAN(1:ND,J)=FLUX_MEAN(1:ND)
	     BAND_FLUX(1:ND,J)=RLUMST(1:ND)
	     EXIT
	  END IF
	END DO
	CALL TUNE(ITWO,'FLUX_DIST')
!
! The current opacities and emissivities are stored for the variation of the
! radiation field at the next frequency.
!
	DO I=1,ND
	  CHI_PREV(I)=CHI_CONT(I)
	  CHI_NOSCAT_PREV(I)=CHI_NOSCAT(I)
	  CHI_SCAT_PREV(I)=CHI_SCAT(I)
	  ETA_PREV(I)=ETA_CONT(I)
	END DO
!
	IF(LST_ITERATION .AND. WRITE_RATES .AND.
	1   (.NOT. JFNK_IN_EVAL .OR. CONV_DIAG_LVL .GE. 3))THEN
	  DO SIM_INDX=1,MAX_SIM
	    IF(END_RES_ZONE(SIM_INDX))THEN
	      LS=SIM_LINE_POINTER(SIM_INDX)
	      WRITE(LU_NET,'(/,1X,I6,2X,A,2X,F10.6,4(2X,I6))')
	1         LS,TRANS_NAME_SIM(SIM_INDX),VEC_FREQ(LS),
	1            VEC_NL(LS),VEC_NUP(LS),VEC_MNL_F(LS),VEC_MNUP_F(LS)
	      WRITE(LU_DR,'(/,1X,I6,2X,A,2X,F10.6,4(2X,I6))')
	1         LS,TRANS_NAME_SIM(SIM_INDX),VEC_FREQ(LS),
	1            VEC_NL(LS),VEC_NUP(LS),VEC_MNL_F(LS),VEC_MNUP_F(LS)
	      T3=(AVE_ENERGY(SIM_NL(SIM_INDX))-
	1            AVE_ENERGY(SIM_NUP(SIM_INDX)))/VEC_FREQ(LS)
	      WRITE(LU_HT,'(/,1X,I8,2X,A,2X,F10.6,2X,I6,2X,I6,ES14.5)')
	1         LS,TRANS_NAME_SIM(SIM_INDX),VEC_FREQ(LS),
	1            VEC_NL(LS),VEC_NUP(LS),T3
	      WRITE(LU_NET,'(1P,5E14.6)')(ZNET_SIM(I,SIM_INDX),I=1,ND)
	      WRITE(LU_DR,40003)((ZNET_SIM(I,SIM_INDX)*
	1                        POPS_EVAL(SIM_NUP(SIM_INDX),I)*U_STAR_RATIO(I,SIM_INDX)*
	1                        EINA(SIM_INDX)),I=1,ND)
	      IF(SCL_LINE_COOL_RATES .OR. SCL_SL_LINE_OPAC)THEN
	        SCL_FAC=(AVE_ENERGY(SIM_NL(SIM_INDX))-
	1            AVE_ENERGY(SIM_NUP(SIM_INDX)))/VEC_FREQ(LS)
	        IF(ABS(SCL_FAC-1.0_LDP) .GT. SCL_LINE_HT_FAC)SCL_FAC=1.0_LDP
	      ELSE
	        SCL_FAC=1.0_LDP
	      END IF
	      T3=SCL_FAC; IF(SCL_SL_LINE_OPAC)T3=1.0_LDP
	      WRITE(LU_HT,'(1X,1P,5E12.4)')(T3*ZNET_SIM(I,SIM_INDX)*ETAL_MAT(I,SIM_INDX), I=1,ND)
!
! As these are used only for diagnostic purposes, we scale them independent of
! the density.
!
	      T3=SCL_FAC
	      IF(SCL_LINE_COOL_RATES)THEN
	        DO K=1,ND
	          T2=ETAL_MAT(K,SIM_INDX)*ZNET_SIM(K,SIM_INDX)
	          STEQ_T_SCL(K)=STEQ_T_SCL(K) - T2*T3
	          STEQ_T_NO_SCL(K)=STEQ_T_NO_SCL(K) - T2
	        END DO
	      ELSE
	        DO K=1,ND
	          T2=ETAL_MAT(K,SIM_INDX)*ZNET_SIM(K,SIM_INDX)
	          STEQ_T_SCL(K)=STEQ_T_SCL(K) - T2
	          STEQ_T_NO_SCL(K)=STEQ_T_NO_SCL(K) - T2/T3
	        END DO
	      END IF
	      WRITE(LU_HT,'(/,(1X,1P,5E12.4))')(STEQ_T_SCL(I), I=1,ND)
	      WRITE(LU_HT,'(/,(1X,1P,5E12.4))')(STEQ_T_NO_SCL(I), I=1,ND)
	    END IF
	  END DO
	END IF
!
! Needs revising.
!
!
	IF( .NOT. USE_FIXED_J .AND. (USE_ELEC_HEAT_BAL .OR. COMP_STEQ_T_EHB) )THEN
	  CALL TUNE(IONE,'FF_EB_COR')
	  IF(ML .EQ. 1)WRITE(6,*)'Free-free correction may need revising'
	  CALL  COMP_FREE_FREE_V2(CHI,ETA,VCHI,VETA,CONT_FREQ,FL,
	1           FIRST_FREQ,USE_ELEC_HEAT_BAL,COMPUTE_BA,ND,NT)
	  T1=1.0E-10_LDP*16.0_LDP*ATAN(1.0_LDP)*FQW(ML)
	  DO I=1,ND
	    STEQ_T_EHB(I)=STEQ_T_EHB(I)+T1*(CHI(I)*RJ(I)-ETA(I))
	  END DO
	  CALL TUNE(ITWO,'FF_EB_COR')
	  IF(ML .EQ. NCF .AND. LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	    CALL WR2D_V2(STEQ_T_EHB,IONE,ND,'After free-free','&',L_TRUE,LU_T_EHB)
	  END IF
	END IF
!
	IF(.NOT. USE_FIXED_J .AND. USE_ELEC_HEAT_BAL .AND. COMPUTE_BA .AND. .NOT. LAMBDA_ITERATION)THEN
	  CALL BA_EHB_FF_UPDATE_V1(VJ,VCHI,VETA,
	1              ETA,CHI,T,POPS_EVAL,RJ,
	1              FQW(ML),COMPUTE_NEW_CROSS,FINAL_CONSTANT_CROSS,DO_SRCE_VAR_ONLY,
	1              NION,NT,NUM_BNDS,ND,IONE,ND)
!
	  TB(1:ND)=BA_T_PAR_EHB(NT,1:ND)
	  DO ID=1,NUM_IONS
	    ID_SAV=ID
	    IF(ATM(ID)%XzV_PRES .AND. FINAL_CONSTANT_CROSS)THEN
	      DO J=1,ATM(ID)%N_XzV_PHOT
	        CALL VEHB_BYJ_V1(ID_SAV,
	1             ATM(ID)%WSXzV(1,1,J), ATM(ID)%dWSXzVdT(1,1,J),
	1             ATM(ID)%WCRXzV(1,1,J), ATM(ID)%dWCRXzVdT(1,1,J),
	1             ATM(ID)%XzV, ATM(ID)%XzVLTE, ATM(ID)%dlnXzVLTE_dlnT,
	1             ATM(ID)%NXzV,ATM(ID)%EQXzV,
	1             ATM(ID+1)%XzV, ATM(ID+1)%LOG_XzVLTE,
	1             ATM(ID+1)%dlnXzVLTE_dlnT, ATM(ID+1)%NXzV,
	1             ATM(ID)%XzV_ION_LEV_ID(J),ED,T,
	1             JREC,dJRECdt,JPHOT,
	1             JREC_CR,dJREC_CRdt,JPHOT_CR,
	1             FIXED_T,ND,IONE,ND,NT)
	     END DO
	   END IF
	  END DO
!
	  IF( MOD(FREQ_INDX,N_PAR) .EQ. 0 .OR. FREQ_INDX .EQ. NCF )THEN
	    BA_T_EHB(:,DIAG_INDX,:)=BA_T_EHB(:,DIAG_INDX,:)+BA_T_PAR_EHB
	    BA_T_PAR_EHB=0.0_LDP
	  END IF
!	  WRITE(294,'(I5,6ES14.4)')ML,BA_T_EHB(1:3,DIAG_INDX,75),BA_T_EHB(NT-2:NT,DIAG_INDX,75)
!	  WRITE(295,'(I5,6ES14.4)')ML,BA_T_PAR_EHB(1:3,75),BA_T_PAR_EHB(NT-2:NT,75)
!	  FLUSH(UNIT=294); FLUSH(UNIT=295)
	END IF
!
	IF(LST_ITERATION .AND. VERBOSE_OUTPUT)THEN
	  T1=FQW(ML)*(CHI_NOSCAT(DPTH_INDX)*RJ(DPTH_INDX) - ETA_NOSCAT(DPTH_INDX))
	  IF(MOD(FREQ_INDX,N_PAR) .EQ. 0)THEN
	    WRITE(199,'(I10,12ES18.8)')ML,FL,STEQ_T(DPTH_INDX),T1,FQW(ML)*ETA_NOSCAT(DPTH_INDX),
	1                           STEQ_T_SCL(DPTH_INDX),STEQ_T_NO_SCL(DPTH_INDX),
	1                           BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX),BA_T(NT,DIAG_INDX,DPTH_INDX)
	  ELSE
	    WRITE(199,'(I10,12ES18.8)')ML,FL,STEQ_T(DPTH_INDX),T1,FQW(ML)*ETA_NOSCAT(DPTH_INDX),
	1                           STEQ_T_SCL(DPTH_INDX),STEQ_T_NO_SCL(DPTH_INDX),
	1                           BA_T(VAR_INDX,DIAG_INDX,DPTH_INDX)+BA_T_PAR(VAR_INDX,DPTH_INDX),
	1                           BA_T(NT,DIAG_INDX,DPTH_INDX)+BA_T_PAR(NT,DPTH_INDX)
	  END IF
	END IF
!
	END DO
!
! ====================================================================
! Coupled-SOB line-section replay ([JFNK_COUPLED_SOB], default F).
!
! Verbatim replay of the host's SECTION='LINE' pass (the "DO WHILE
! (LINE_INDX .LE. N_LINE_FREQ)" loop above), with POPS replaced by the
! trial populations POPS_EVAL, for the same reason the continuum loop
! is copied: under DO_NONMONO_SOB the production residual contains the
! Sobolev line rates SUB_SOB_LINE_V3 assembles from POPS and the
! stored continuum field, so a coupled eval that skipped this block
! would solve a different equation than the outer iteration (the
! original correctness blocker for JFNK_COUPLED under SOB).
!
! Differences from the production block, all intentional:
!  * NM_KI < NNM and the EDD cursor read poison the eval
!    (JFNK_EVAL_BROKEN -> sentinel residual) instead of STOP: a STOP
!    inside a residual eval would kill the run mid-JVP.
!  * LST_ITERATION-gated LU_NET/LU_DR/LU_HT/LU_EW/LU_NEG writes are
!    omitted -- those are production output files, not on the LUER
!    redirect. The NEG_OPACITY / CHIL clamps themselves are kept
!    verbatim so the eval sees the same opacities production does.
!  * COMPUTE_EW was forced F at entry: SUB_CMF_LINE would otherwise
!    read/write LU_JEW records, so no JEW file I/O can occur. EW's
!    are diagnostics and never enter STEQ. (Under DO_NONMONO_SOB
!    every line transition is SOB type so SUB_CMF_LINE is in any
!    case unreachable; the guard covers mixed configurations.)
!  * COMPUTE_BA is already .FALSE. for the eval, so the DO_VAR_CONT,
!    BA/BA_T and variation-storage blocks inside SUB_SOB_LINE_V3 are
!    all dormant -- no Jacobian terms are accumulated.
!  * NLBEGIN is read but never written (restart-resume pointer).
!
! State matrix for this block (file, variable, eval mutation, bracket):
!   cmfgen_sub.f ACCESS_F line EDD cursor advanced JFNK_EDD epilogue
!   cmfgen_sub.f ACCESS_JEW reset to 1, incremented LSTATE bracket
!   cmfgen_sub.f LINE_INDX,FREQ_INDX,CONT_FREQ,FIRST_FREQ,
!                  THIS_FREQ_EXT,FINAL_CONSTANT_CROSS,SECTION,
!                  AMASS,SUM_BA,EW,CONT_INT,NNM,VAR_SOB_JC,
!                  LAST_LINE,AT_LEAST_ONE_NEG_OPAC,CHIL,ETAL,
!                  VB,VC,NEG_OPACITY per-group scratch LSTATE bracket
!   control_var EDDINGTON EDD_LINECONT for the pass entry save
!   control_var COMPUTE_EW forced F LSTATE bracket
!   control_var COMPUTE_BA forced F entry save
!   control_var SOBOLEV,OVER_FREQ_DIF,NUM_OF_WEAK_LINES,
!                  NLBEGIN,COMPUTE_NEW_CROSS LSTATE bracket
!   LINE_MOD CHIL_MAT,ETAL_MAT,BB_COR,L/U_STAR_RATIO,
!                  dL/dU_RAT_dT,ZNET_SIM,VB_SIM,VC_SIM,VB_2,
!                  VC_2,BETAC_SIM,JBAR_SIM,DRC_SIM,
!                  LINE_PROF_SIM,LINE_QW_SIM,LINE_QW_SUM,
!                  NEG_OPAC_FAC,EINA,OSCIL,GLDGU,AMASS_SIM,
!                  FL_SIM,LINE_OPAC_CON,LINE_EMIS_CON,SIM_NL,
!                  SIM_NUP,SIM_LINE_POINTER,LOW_POINTER,
!                  UP_POINTER,VAR_IN_USE_CNT,VAR_LEV_ID,
!                  WEAK_LINE,RESONANCE_ZONE,END_RES_ZONE,
!                  LINE_STORAGE_USED,NEW_LINE_STORAGE,
!                  USE_THIS_VAR_MAT,IMP_TRANS_VEC,
!                  DO_THIS_TX_MATRIX,TRANS_NAME_SIM,BETA,BETAC,
!                  NUM_SIM_LINES,TMP_MAX_SIM,SIM_INDX LSTATE bracket
!   LINE_VEC_MOD LINE_LOC LSTATE bracket
!   CMF_SOB_MOD JBAR,ZNET,PF,PROF,LFQW,JNU,HNU,F_LINE,
!                  G_LINE,HBC_LINE,NBC_LINE,IN_HBC_LINE,
!                  JBLANK,HBLANK,JEW (CMF branch only) LSTATE bracket
!   RADIATION_MOD LLUMST line luminosity sum LSTATE bracket
!   SOB_RH_MOD RH_NCALL,RH_LASTREP,RH_MAXDJ,RH_MAXDZ
!                                 diagnostic counters LSTATE bracket
!                 (geometry tables RH_NP/ID/T1/T1P/PW keyed on
!                  R,V,SIGMA -- unchanged by evals -> not bracketed)
!   STEQ_DATA_MOD SE%STEQ,STEQ_T,STEQ_ED,STEQ_T_EHB,
!                  SE%STEQ_ADV,SE%T_EHB residual terms interface
!                  JFNK_SAVE/RESTORE_MOD_STEQ_V1
!   TWO_PHOT_MOD UP/DOWN_RATE_TWO entry bracket
!   MOD_MOM/FG quarantine + refresh state entry bracket
!   host scratch I,J,K,L,ML,NL,NUP,MNL,MNUP,MNL_F,MNUP_F,
!                  ID,LS,T1..T4,S1 loop temporaries, always
!                  reassigned before use in production not bracketed
!   per-frequency CHI,ETA,CHI_SCAT,ETA_NOSCAT,CHI_NOSCAT,
!   workspace ETA_CONT,CHI_CONT,ZETA,THETA,ESEC,SOURCE,RJ,
!                  EMHNUKT*,JREC*,SOB,H_MOM,K_MOM,RLUMST,
!                  J_INT,H_INT,K_INT,*_MEAN,OBS_*,BAND_*,
!                  STEQ_T_EHB(intfc),CHI_PREV*,X_RECOM,X_COOL,
!                  ATM%* quad weights (idempotent rewrites) not bracketed:
!                  production rewrites all of these at sweep
!                  head before any read.
!   BA/variation SE%BA,BA_T,TX,TVX,dZ,VJ,VCHI,VETA,STEQ_T_BF
!                  all writes COMPUTE_BA-gated -> never
!                  touched inside an eval not bracketed
!   ATM pops ATM%XzV,DXzV,XzV_F trial pops interface
!                  (JFNK_SYNC_ATM_FROM_POPS + restore)
!   EDDFACTOR LU_EDD records read-only in eval JFNK_IN_EVAL
!                  suppresses COMP_J_BLANK writes
!   JEW file LU_JEW records never touched COMPUTE_EW=F
! ====================================================================
!
	IF(JFNK_EVAL_SOB_LINES .AND. .NOT. JFNK_EVAL_BROKEN)THEN
!
	IF(GLOBAL_LINE_SWITCH(1:5) .EQ. 'BLANK')THEN
!
! These lines have been treated with the continuum.
!
	ELSE IF(FLUX_CAL_ONLY .AND. .NOT. DO_SOBOLEV_LINES)THEN
!
! Don't waste time by computing rates and EW's for lines treated with the
! Sobolev approximation.
!
	ELSE
!
	EDDINGTON=EDD_LINECONT
	IF(ACCURATE .OR. EDDINGTON)THEN
	  IF(.NOT. COMPUTE_EDDFAC)THEN
	    READ(LU_EDD,REC=LINE_CONT_REC,IOSTAT=IOS_EVAL)ACCESS_F
	    IF(IOS_EVAL .NE. 0)THEN
	      WRITE(LUER,'(A,I8)')
	1     '  JFNK_RAD_SWEEP_V1: LINE_CONT_REC cursor read failed,'//
	2     ' IOS=',IOS_EVAL
	      JFNK_EVAL_BROKEN=.TRUE.
	    END IF
	  END IF
	END IF
	ACCESS_JEW=1
!
	LINE_INDX=NLBEGIN
	IF(LINE_INDX .LE. 0)LINE_INDX=1
	DO WHILE (LINE_INDX .LE. N_LINE_FREQ .AND.
	1          .NOT. JFNK_EVAL_BROKEN)
!
	  IF(OVERLAP)THEN
	    TMP_MAX_SIM=MAX_SIM
	  ELSE
	    TMP_MAX_SIM=1
	    OVER_FREQ_DIF=0.0_LDP
	  END IF
!
	  SIM_INDX=0
	  J=LINE_INDX
	  SOBOLEV=.FALSE.
	  DO WHILE(LINE_INDX+SIM_INDX .LE. N_LINE_FREQ .AND.
	1      (VEC_FREQ(LINE_INDX)-VEC_FREQ(J))/VEC_FREQ(LINE_INDX)
	1          .LE. OVER_FREQ_DIF
	1          .AND. SIM_INDX .LT. TMP_MAX_SIM .AND.
	1      (VEC_TRANS_TYPE(J)(1:3) .EQ. 'CMF' .OR.
	1         VEC_TRANS_TYPE(J)(1:3) .EQ. 'SOB')    )
	    SIM_INDX=SIM_INDX+1
	    SIM_NL(SIM_INDX)=VEC_NL(LINE_INDX+SIM_INDX-1)
	    SIM_NUP(SIM_INDX)=VEC_NUP(LINE_INDX+SIM_INDX-1)
	    NL=SIM_NL(SIM_INDX)
	    NUP=SIM_NUP(SIM_INDX)
	    EINA(SIM_INDX)=VEC_EINA(LINE_INDX)
	    OSCIL(SIM_INDX)=VEC_OSCIL(LINE_INDX)
	    FL_SIM(SIM_INDX)=VEC_FREQ(LINE_INDX)
	    SIM_LINE_POINTER(SIM_INDX)=LINE_INDX
	    IF(VEC_TRANS_TYPE(LINE_INDX)(1:3) .EQ. 'SOB')SOBOLEV=.TRUE.
	    TRANS_NAME_SIM(SIM_INDX)=TRIM(VEC_SPEC(LINE_INDX))
	    AMASS_SIM(SIM_INDX)=AMASS_DOP
	    J=MIN(LINE_INDX+SIM_INDX,N_LINE_FREQ)
	  END DO
!
	  NUM_SIM_LINES=SIM_INDX
	  IF(NUM_SIM_LINES .EQ. 0)THEN
	    LINE_INDX=LINE_INDX+1
	    GOTO 50001
	  END IF
!
	  FL=0.0_LDP
	  DO SIM_INDX=1,NUM_SIM_LINES
	    FL=FL+FL_SIM(SIM_INDX)
	  END DO
	  FL=FL/NUM_SIM_LINES
!
	  CONT_FREQ=FL
	  COMPUTE_NEW_CROSS=.TRUE.
!
	  VAR_SOB_JC=.TRUE.
	  NNM=4
	  IF(NM_KI .LT. NNM)THEN
	    WRITE(LUER,*)'JFNK_RAD_SWEEP_V1: NM_KI must be at least 4'
	    JFNK_EVAL_BROKEN=.TRUE.
	    EXIT
	  END IF
!
	  IF(LINE_INDX .LT. NLBEGIN)THEN
	    ACCESS_F=ACCESS_F + 1
	    ACCESS_JEW=ACCESS_JEW + 1
	    GO TO 50001
	  END IF
!
	  AMASS=AMASS_DOP
!
	  IF(ACCURATE .AND. ALL_FREQ)THEN
	    THIS_FREQ_EXT=.TRUE.
	  ELSE IF( ACCURATE .AND. FL .GT. ACC_FREQ_END )THEN
	    THIS_FREQ_EXT=.TRUE.
	  ELSE
	    THIS_FREQ_EXT=.FALSE.
	  END IF
!
	  IF(.NOT. SOBOLEV)THEN
	    CALL TRAPUNEQ(PF,LFQW,NLF)
	    T1=0.0_LDP
	    DO ML=1,NLF
	      LFQW(ML)=LFQW(ML)*FL*1.0E+15_LDP
	      PROF(ML)=DOP_PRO(PF(ML),FL,TDOP,VTURB,AMASS)
	      T1=T1+LFQW(ML)*PROF(ML)
	    END DO
	    DO ML=1,NLF
	      LFQW(ML)=LFQW(ML)/T1
	    END DO
	  END IF
!
	  DO SIM_INDX=1,NUM_SIM_LINES
	    I=SIM_LINE_POINTER(SIM_INDX)
	    MNL_F=VEC_MNL_F(I)
	    MNUP_F=VEC_MNUP_F(I)
	    DO K=1,ND
	      L_STAR_RATIO(K,SIM_INDX)=0.0_LDP
	      U_STAR_RATIO(K,SIM_INDX)=0.0_LDP
	      dL_RAT_dT(K,SIM_INDX)=0.0_LDP
	      dU_RAT_dT(K,SIM_INDX)=0.0_LDP
	    END DO
	    DO ID=1,NUM_IONS-1
	      IF(VEC_SPEC(I) .EQ. ION_ID(ID))THEN
	        MNL=ATM(ID)%F_TO_S_XzV(MNL_F)
	        MNUP=ATM(ID)%F_TO_S_XzV(MNUP_F)
            IF(DO_NONMONO_SOB)THEN
              SOB_L_SEQ=COUNT(ATM(ID)%INT_SEQ_XzV .NE. 0 .AND.
     1          ATM(ID)%F_TO_S_XzV .EQ. MNL)
              SOB_U_SEQ=COUNT(ATM(ID)%INT_SEQ_XzV .NE. 0 .AND.
     1          ATM(ID)%F_TO_S_XzV .EQ. MNUP)
            END IF
	        DO K=1,ND
            IF(DO_NONMONO_SOB)THEN
              L_STAR_RATIO(K,SIM_INDX)=SOB_LINE_FRACTION(
     1          ATM(ID)%XzV_F(MNL_F,K),ATM(ID)%XzV(MNL,K),
     2          ATM(ID)%XzVLTE_F_ON_S(MNL_F,K),
     3          SOB_L_SEQ)*
     4          ATM(ID)%W_XzV_F(MNUP_F,K)/ATM(ID)%W_XzV_F(MNL_F,K)
              U_STAR_RATIO(K,SIM_INDX)=SOB_LINE_FRACTION(
     1          ATM(ID)%XzV_F(MNUP_F,K),ATM(ID)%XzV(MNUP,K),
     2          ATM(ID)%XzVLTE_F_ON_S(MNUP_F,K),
     3          SOB_U_SEQ)
            ELSE
	          T1=(ATM(ID)%XzV_F(MNL_F,K)/ATM(ID)%XzVLTE_F(MNL_F,K)) /
	1                (ATM(ID)%XzV(MNL,K)/ATM(ID)%XzVLTE(MNL,K))
	          L_STAR_RATIO(K,SIM_INDX)=T1*ATM(ID)%W_XzV_F(MNUP_F,K)*
	1             ATM(ID)%XzVLTE_F(MNL_F,K)/ATM(ID)%XzVLTE(MNL,K)/
	1             ATM(ID)%W_XzV_F(MNL_F,K)
	          T2=(ATM(ID)%XzV_F(MNUP_F,K)/ATM(ID)%XzVLTE_F(MNUP_F,K)) /
	1             (ATM(ID)%XzV(MNUP,K)/ATM(ID)%XzVLTE(MNUP,K))
	          U_STAR_RATIO(K,SIM_INDX)=T2*ATM(ID)%XzVLTE_F(MNUP_F,K)/
	1              ATM(ID)%XzVLTE(MNUP,K)
            END IF
	          dL_RAT_dT(K,SIM_INDX)=L_STAR_RATIO(K,SIM_INDX)*
	1         (-1.5_LDP-HDKT*ATM(ID)%EDGEXzV_F(MNL_F)/T(K)
	1               -ATM(ID)%dlnXzVLTE_dlnT(MNL,K))/T(K)
	          dU_RAT_dT(K,SIM_INDX)=U_STAR_RATIO(K,SIM_INDX)*
	1         (-1.5_LDP-HDKT*ATM(ID)%EDGEXzV_F(MNUP_F)/T(K)
	1               -ATM(ID)%dlnXzVLTE_dlnT(MNUP,K))/T(K)
	        END DO
	        GLDGU(SIM_INDX)=ATM(ID)%GXzV_F(MNL_F)/ATM(ID)%GXzV_F(MNUP_F)
	        TRANS_NAME_SIM(SIM_INDX)=TRIM(TRANS_NAME_SIM(SIM_INDX))//
	1           '('//TRIM(ATM(ID)%XzVLEVNAME_F(MNUP_F))//'-'//
	1                TRIM(ATM(ID)%XzVLEVNAME_F(MNL_F))//')'
	        EXIT
	      END IF
	    END DO
	  END DO
!
	  DO SIM_INDX=1,NUM_SIM_LINES
	    T1=OSCIL(SIM_INDX)*OPLIN
	    T2=FL_SIM(SIM_INDX)*EINA(SIM_INDX)*EMLIN
	    NL=SIM_NL(SIM_INDX)
	    NUP=SIM_NUP(SIM_INDX)
	    DO I=1,ND
	      CHIL_MAT(I,SIM_INDX)=T1*(L_STAR_RATIO(I,SIM_INDX)*POPS_EVAL(NL,I)-
	1            GLDGU(SIM_INDX)*U_STAR_RATIO(I,SIM_INDX)*POPS_EVAL(NUP,I))
	      ETAL_MAT(I,SIM_INDX)=T2*POPS_EVAL(NUP,I)*U_STAR_RATIO(I,SIM_INDX)
	      NEG_OPACITY(I)=.FALSE.
	    END DO
	  END DO
!
	  SECTION='LINE'
	  IF(IMPURITY_CODE)THEN
	    INCLUDE 'GET_J_CHI.INC'
	  ELSE
	    CALL COMP_OPAC(POPS_EVAL,NU_EVAL_CONT,FQW,
	1                FL,CONT_FREQ,FREQ_INDX,NCF,
	1                SECTION,ND,NT,LST_DEPTH_ONLY)
            CALL COMP_J_BLANK(SECTION,EDDINGTON,FL,FREQ_INDX,FIRST_FREQ,LST_ITERATION,
	1                              MAXCH,LUER,LU_ES,LU_JCOMP,LU_EDD,ACCESS_F,
	1                              ND,NC,NP,NCF,NDEXT,NCEXT,NPEXT)
	  END IF
	  IF(JFNK_EVAL_BROKEN)EXIT
!
	  DO I=1,ND
	    SOURCE(I)=ZETA(I)+RJ(I)*THETA(I)
	  END DO
!
	  DO SIM_INDX=1,NUM_SIM_LINES
	    DO I=1,ND
	      T1=FL**3/(EXP(HDKT*FL/T(I))-1.0_LDP)
	      T2=FL_SIM(SIM_INDX)**3/(EXP(HDKT*FL_SIM(SIM_INDX)/T(I))-1.0_LDP)
	      BB_COR(I,SIM_INDX)=T1/T2
	    END DO
	  END DO
!
	  IF(SOBOLEV .OR. NUM_SIM_LINES .EQ. 1)THEN
	    DO I=1,ND
	      CHIL(I)=0.0_LDP
	      ETAL(I)=0.0_LDP
	      DO SIM_INDX=1,NUM_SIM_LINES
	        CHIL(I)=CHIL(I)+CHIL_MAT(I,SIM_INDX)
	        ETAL(I)=ETAL(I)+ETAL_MAT(I,SIM_INDX)*BB_COR(I,SIM_INDX)
	      END DO
	    END DO
	  END IF
!
        IF(CHECK_LINE_OPAC .AND. SOBOLEV)THEN
	  T1=3.0E-10_LDP/FL
	  DO I=1,ND
	    T2=CHIL(I)*T1*R(I)/V(I)		!Tau(Sobolev) for dlnV/dlnr=1
	    IF(T2 .LT. -0.5_LDP)THEN
	      NEG_OPACITY(I)=.TRUE.
	      CHIL(I)=1.0_LDP	!Reset after we output its value.
	    END IF
	  END DO
	  DO SIM_INDX=1,NUM_SIM_LINES
	    DO I=1,ND
              IF(NEG_OPACITY(I))CHIL_MAT(I,SIM_INDX)=1.0_LDP/NUM_SIM_LINES
	    END DO
	  END DO
	ELSE IF(CHECK_LINE_OPAC)THEN
	  DO I=1,ND
	    IF( (CHIL(I)*PROF(NLF/2+1)+CHI(I))
	1            .LT. 0.2_LDP*CHI(I) )THEN
	      CHIL(I)=1.0E-04_LDP*ESEC(I)/PROF(NLF/2+1)
	      NEG_OPACITY(I)=.TRUE.
	    END IF
	  END DO
	END IF
!
	  IF(NL .EQ. ATM(4)%EQXzV .AND. SETZERO .AND. .NOT. OVERLAP)THEN
	    DO I=1,ND
	      ZNET(I)=0.0_LDP
	      VB(I)=0.0_LDP
	      VC(I)=0.0_LDP
	    END DO
	  ELSE IF(.NOT. SOBOLEV)THEN
	    CALL SUB_CMF_LINE(SECTION,POPS_EVAL,CHIL,ETAL,NEG_OPACITY,
	1                    FL,CONT_FREQ,AMASS,
	1                    EDDINGTON,IMPURITY_CODE,
	1                    EW,CONT_INT,COMPUTE_EW,
	1                    COMPUTE_JEW,LU_JEW,ACCESS_JEW,
	1                    NL,NUP,NT,ND,NC,NP,
	1                    NDEXT,NCEXT,NPEXT,
	1                    NLF,NNM,
	1                    DIAG_INDX,NUM_BNDS)
	  ELSE
	    CALL SUB_SOB_LINE_V3(SECTION,POPS_EVAL,CHIL,ETAL,NEG_OPACITY,
	1                    FL,CONT_FREQ,AMASS,
	1                    EDDINGTON,IMPURITY_CODE,VAR_SOB_JC,LST_ITERATION,
	1                    EW,CONT_INT,
	1                    NL,NUP,NT,ND,NC,NP,
	1                    NDEXT,NCEXT,NPEXT,
	1                    NLF,DIAG_INDX,NUM_BNDS)
	  END IF
!
	  DO SIM_INDX=1,NUM_SIM_LINES
	    DO I=1,ND
	      LLUMST(I)=LLUMST(I)+ZNET_SIM(I,SIM_INDX)*ETAL_MAT(I,SIM_INDX)
	    END DO
	  END DO
!
50001	  CONTINUE
	  LINE_INDX=LINE_INDX+NUM_SIM_LINES
	END DO 			!END NL LOOP
!
	END IF			!GLOBAL_LINE dispatch
	END IF			!JFNK_EVAL_SOB_LINES .AND. .NOT. JFNK_EVAL_BROKEN
!
! FORMAT label copied from the host body: statement labels are not
! host-associated into internal subprograms.
!
40003	FORMAT(3X,1P,5E16.5)
!
! Restore every array/scalar the line replay could have written (the
! save ran at entry, before any eval-side mutation). Skipped when the
! bracket never armed (KNOP coupled or flag off).
!
	IF(JFNK_EVAL_SOB_LINES)CALL JFNK_EVAL_LSTATE_V1('R',IOS_EVAL)
!
	JFNK_IN_EVAL=.FALSE.
	COMPUTE_BA=COMPUTE_BA_SAVE
! Return EDDINGTON to whatever the host left (see entry comment): with
! no restore, every interval between evals read EDD_CONT regardless.
	EDDINGTON=EDDINGTON_SAVE
	IF(ALLOCATED(FOLD_SAVE) .AND. ALLOCATED(FOLD))FOLD=FOLD_SAVE
!
! Restore the production two-photon accumulators (zeroed at entry so
! the eval ran on a clean base; see entry comment above). Each array
! restored under its own guard -- mirrors the per-array entry saves.
!
	IF(ALLOCATED(UP_TWO_SAV) .AND. ALLOCATED(UP_RATE_TWO))
	1    UP_RATE_TWO=UP_TWO_SAV
	IF(ALLOCATED(DOWN_TWO_SAV) .AND. ALLOCATED(DOWN_RATE_TWO))
	1    DOWN_RATE_TWO=DOWN_TWO_SAV
	STEQ_T_SCL=SCL_SAV
	STEQ_T_NO_SCL=NOSCL_SAV
!
! Restore the quarantine/repair state saved at entry (eval-side
! mutations must not age the production counters or leak a
! trial-dependent ALO mask).
!
	IF(ALLOCATED(QAGE_SAV) .AND. ALLOCATED(MOM_QUAR_AGE))THEN
	  IF(SIZE(QAGE_SAV,1) .EQ. SIZE(MOM_QUAR_AGE,1) .AND.
	1     SIZE(QAGE_SAV,2) .EQ. SIZE(MOM_QUAR_AGE,2))
	2     MOM_QUAR_AGE=QAGE_SAV
	END IF
	IF(ALLOCATED(XMBAD_SAV) .AND. ALLOCATED(XM_BAD_NM))THEN
	  IF(SIZE(XMBAD_SAV) .EQ. SIZE(XM_BAD_NM))XM_BAD_NM=XMBAD_SAV
	END IF
	IF(ALLOCATED(CELLQ_SAV) .AND. ALLOCATED(MOM_CELL_QUAR))THEN
	  IF(SIZE(CELLQ_SAV) .EQ. SIZE(MOM_CELL_QUAR))
	1     MOM_CELL_QUAR=CELLQ_SAV
	END IF
!
! Put back the adaptive write-back state saved at entry (see the
! entry comment): the eval's refresh residuals must not steer the
! next production JNEXT_RELAX/INEXT_RELAX.
!
	MOM_GS_MAXCHG=MGSMAX_SAV
	MOM_RF_RESID_PRV=MRFPRV_SAV
	JNEXT_RELAX=JNRLX_SAV
	INEXT_RELAX=INRLX_SAV
	KN_RF_RESID_PRV=KRFPRV_SAV
!
! Restore the full FG maturity census pushed at entry (the five
! scalars above are the overlapping relaxation state, kept for
! the original comment chain; POP covers the same fields plus the
! census, deltas and tallies the eval cleared or refilled).
!
	CALL FG_EVAL_STATE_POP_V1()
!
! COMP_J_BLANK leaves ACCESS_F at EOF. The next real sweep reloads
! the cursor from EDD_CONT_REC, but anything between this return and
! that read (a fallback that touches the file, a crash dump) would
! hit a non-existent record. Park it back on the first continuum
! record. Same >0 guard as at entry: -1 means the EDD cursor was
! never initialized in this configuration, in which case the eval's
! per-frequency ACCESS_F increments are undone by writing back the
! entry value (COMP_J_BLANK advances the cursor even in eval mode).
!
	IF(JFNK_EDD_START_REC .GT. 0)THEN
	  ACCESS_F=JFNK_EDD_START_REC
	ELSE
	  ACCESS_F=ACCESS_F_SAVE
	END IF
!
! If COMP_J_BLANK took a softened STOP path during this eval
! (EDDFACTOR/ES_J_CONV record mismatch or |RJ(1)|>1E30), the residual
! must not be trusted even where it stayed finite -- a wrong-record
! lagged J produces a wrong-but-finite answer that the |Y|>1D30 cap in
! JFNK_RESIDUAL_V1 would not catch. Poison the species SE%STEQ rows
! (never zeroed by JFNK_MASK_FIXED_UNKNOWNS, unlike the T/Ne rows, and
! preserved by the post-sweep JFNK_COMPUTE_STEQ_V1 call under
! JFNK_SKIP_SE_ZERO) so the assembled residual is capped and
! jfnk_resid_nbad>0 flags the eval; the driver then falls back to
! LAMBDA/BA. JFNK_SAVE/RESTORE_MOD_STEQ_V1 restores the production
! STEQ state, so the poison cannot leak past the eval.
!
	IF(JFNK_EVAL_BROKEN)THEN
	  WRITE(LUER,'(A)')'  JFNK_RAD_SWEEP_V1: eval flagged broken'//
	1    ' inside COMP_J_BLANK -- forcing sentinel residual'
	  DO I=1,NUM_IONS-1
	    IF(ASSOCIATED(SE(I)%STEQ))SE(I)%STEQ=1.0E+35_LDP
	  END DO
	END IF
! The broken flag is consumed; reset it before returning so no stale
! state leaks into the next sweep or into any code that inspects it.
	JFNK_EVAL_BROKEN=.FALSE.
!
! Restore OUTGEN on LUER (redirected above for the eval sweep) and
! re-enable line buffering so live monitoring of OUTGEN still works.
! A failed open leaves LUER detached -- warn on stdout (unit 6), since
! writes to a detached LUER would vanish silently.
!
	FLUSH(LUER)
	CALL GEN_ASCI_OPEN(LUER,'OUTGEN','UNKNOWN','APPEND',' ',IZERO,IOS_EVAL)
	IF(IOS_EVAL .NE. 0)WRITE(6,'(A,I6)')
	1   ' WARNING: JFNK_RAD_SWEEP_V1 could not reattach LUER to'//
	2   ' OUTGEN, IOS=',IOS_EVAL
	CALL SET_LINE_BUFFERING(LUER)
!
	RETURN
!
! Allocation-failure tail for the entry saves: no production state has
! been mutated at that point, so only the diagnostic and the
! sentinel-residual poison are needed (mirrors the broken-eval
! epilogue path). JFNK_EVAL_BROKEN is consumed only inside this
! routine's epilogue, which this return skips, so the flag itself is
! not toggled; LUER still points at OUTGEN here (the redirect happens
! later), so the message lands in OUTGEN.
!
9999	CONTINUE
	WRITE(LUER,'(A)')'  JFNK_RAD_SWEEP_V1: eval aborted at entry'//
	1   ' (state-save allocation failure) -- forcing'//
	2   ' sentinel residual'
	DO I=1,NUM_IONS-1
	  IF(ASSOCIATED(SE(I)%STEQ))SE(I)%STEQ=1.0E+35_LDP
	END DO
	RETURN
	END SUBROUTINE JFNK_RAD_SWEEP_V1
!
! =====================================================================
! JFNK_EVAL_LSTATE_V1: save/restore bracket for the mutable line-module
! and host state that the coupled-SOB line-section replay inside
! JFNK_RAD_SWEEP_V1 writes (see the state matrix there). ACTION='S'
! copies production state into persistent SAVE buffers (allocated once);
! 'R' writes it back. Host association gives access to the CMFGEN_SUB
! locals (CHIL, ETAL, VB, VC, NEG_OPACITY, ACCESS_JEW, EW, CONT_INT,
! COMPUTE_EW, NNM, VAR_SOB_JC, AMASS, SECTION, FREQ_INDX, CONT_FREQ,
! FIRST_FREQ, FINAL_CONSTANT_CROSS, LAST_LINE, LINE_INDX,
! AT_LEAST_ONE_NEG_OPAC, SUM_BA); module state arrives via USE.
! Only called under DO_NONMONO_SOB + JFNK_COUPLED_SOB -- the default
! path never enters.
! =====================================================================
!
	SUBROUTINE JFNK_EVAL_LSTATE_V1(ACTION,IOS)
	USE SET_KIND_MODULE
	USE LINE_MOD
	USE LINE_VEC_MOD, ONLY: LINE_LOC
	USE CMF_SOB_MOD
	USE RADIATION_MOD, ONLY: LLUMST
	USE SOB_RH_MOD, ONLY: RH_NCALL,RH_LASTREP,RH_MAXDJ,RH_MAXDZ
	USE CONTROL_VARIABLE_MOD, ONLY: SOBOLEV,OVER_FREQ_DIF,
	1   NUM_OF_WEAK_LINES,NLBEGIN,COMPUTE_NEW_CROSS,THIS_FREQ_EXT
	IMPLICIT NONE
	CHARACTER(LEN=1), INTENT(IN) :: ACTION
	INTEGER, INTENT(OUT) :: IOS
!
! Packed save buffers, one slot per production array, grouped by shape
! so each save/restore is a single copy. NR2 labels the (ND,MAX_SIM)
! slot table below; every assignment lists the array it mirrors.
!
	INTEGER, PARAMETER :: NR2=16
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: S_R2(:,:,:)
	INTEGER, PARAMETER :: NR1=13
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: S_R1(:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: S_VB(:),S_VC(:)
	INTEGER, PARAMETER :: NRL=3
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: S_RL(:,:)
	INTEGER, PARAMETER :: NRJ=4
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: S_RJ(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: S_RB(:,:,:)
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: S_RB1(:)
	INTEGER, PARAMETER :: NRS=7
	REAL(KIND=LDP), ALLOCATABLE, SAVE :: S_RS(:,:)
	INTEGER, PARAMETER :: NI5=5
	INTEGER, ALLOCATABLE, SAVE :: S_I5(:,:)
	INTEGER, PARAMETER :: NL5=5
	LOGICAL, ALLOCATABLE, SAVE :: S_L5(:,:)
	INTEGER, PARAMETER :: NIN=2
	INTEGER, ALLOCATABLE, SAVE :: S_IN(:,:)
	INTEGER, PARAMETER :: NLN=3
	LOGICAL, ALLOCATABLE, SAVE :: S_LN(:,:)
	INTEGER, ALLOCATABLE, SAVE :: S_IL(:)
	CHARACTER(LEN=50), ALLOCATABLE, SAVE :: S_TS(:)
	LOGICAL, ALLOCATABLE, SAVE :: S_LG1(:)
!
	INTEGER, SAVE :: SV_ACCESS_JEW,SV_NNM,SV_LINE_INDX,SV_NLBEGIN
	INTEGER, SAVE :: SV_NSL,SV_TMS,SV_NWL,SV_LLINE,SV_FREQ_INDX
	INTEGER, SAVE :: SV_SIM_INDX,SV_RH_NCALL,SV_RH_LASTREP
	REAL(KIND=LDP), SAVE :: SV_EW,SV_CONT_INT,SV_OVER_FREQ_DIF
	REAL(KIND=LDP), SAVE :: SV_AMASS,SV_CONT_FREQ,SV_SUM_BA
	REAL(KIND=LDP), SAVE :: SV_RH_MAXDJ,SV_RH_MAXDZ
	LOGICAL, SAVE :: SV_VAR_SOB_JC,SV_SOBOLEV,SV_COMPUTE_EW
	LOGICAL, SAVE :: SV_ATLNO,SV_FIRST_FREQ,SV_FCC
	LOGICAL, SAVE :: SV_CNC,SV_TFE
	CHARACTER(LEN=20), SAVE :: SV_SECTION
!
	IOS=0
!
	IF(ACTION .EQ. 'S')THEN
!
	  IF(.NOT. ALLOCATED(S_R2))ALLOCATE(S_R2(ND,MAX_SIM,NR2),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(CHIL_MAT))S_R2(:,:,1)=CHIL_MAT
	  IF(ALLOCATED(ETAL_MAT))S_R2(:,:,2)=ETAL_MAT
	  IF(ALLOCATED(BB_COR))S_R2(:,:,3)=BB_COR
	  IF(ALLOCATED(L_STAR_RATIO))S_R2(:,:,4)=L_STAR_RATIO
	  IF(ALLOCATED(U_STAR_RATIO))S_R2(:,:,5)=U_STAR_RATIO
	  IF(ALLOCATED(dL_RAT_dT))S_R2(:,:,6)=dL_RAT_dT
	  IF(ALLOCATED(dU_RAT_dT))S_R2(:,:,7)=dU_RAT_dT
	  IF(ALLOCATED(VB_SIM))S_R2(:,:,8)=VB_SIM
	  IF(ALLOCATED(VC_SIM))S_R2(:,:,9)=VC_SIM
	  IF(ALLOCATED(BETAC_SIM))S_R2(:,:,10)=BETAC_SIM
	  IF(ALLOCATED(ZNET_SIM))S_R2(:,:,11)=ZNET_SIM
	  IF(ALLOCATED(DRC_SIM))S_R2(:,:,12)=DRC_SIM
	  IF(ALLOCATED(JBAR_SIM))S_R2(:,:,13)=JBAR_SIM
	  IF(ALLOCATED(LINE_PROF_SIM))S_R2(:,:,14)=LINE_PROF_SIM
	  IF(ALLOCATED(LINE_QW_SIM))S_R2(:,:,15)=LINE_QW_SIM
	  IF(ALLOCATED(LINE_QW_SUM))S_R2(:,:,16)=LINE_QW_SUM
!
	  IF(.NOT. ALLOCATED(S_R1))ALLOCATE(S_R1(ND,NR1),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(JBAR))S_R1(:,1)=JBAR
	  IF(ALLOCATED(ZNET))S_R1(:,2)=ZNET
	  IF(ALLOCATED(BETA))S_R1(:,3)=BETA
	  IF(ALLOCATED(BETAC))S_R1(:,4)=BETAC
	  IF(ALLOCATED(VB_2))S_R1(:,5)=VB_2
	  IF(ALLOCATED(VC_2))S_R1(:,6)=VC_2
	  IF(ALLOCATED(NEG_OPAC_FAC))S_R1(:,7)=NEG_OPAC_FAC
	  IF(ALLOCATED(LLUMST))S_R1(:,8)=LLUMST
	  IF(ALLOCATED(JBLANK))S_R1(:,9)=JBLANK
	  IF(ALLOCATED(HBLANK))S_R1(:,10)=HBLANK
	  IF(ALLOCATED(JEW))S_R1(:,11)=JEW
	  S_R1(:,12)=CHIL
	  S_R1(:,13)=ETAL
!
	  IF(.NOT. ALLOCATED(S_VB))ALLOCATE(S_VB(SIZE(VB)),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(.NOT. ALLOCATED(S_VC))ALLOCATE(S_VC(SIZE(VC)),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  S_VB=VB
	  S_VC=VC
!
	  IF(.NOT. ALLOCATED(S_RL))ALLOCATE(S_RL(NLF,NRL),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(PF))S_RL(:,1)=PF
	  IF(ALLOCATED(PROF))S_RL(:,2)=PROF
	  IF(ALLOCATED(LFQW))S_RL(:,3)=LFQW
!
	  IF(.NOT. ALLOCATED(S_RJ))
	1    ALLOCATE(S_RJ(ND,NLF+1,NRJ),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(JNU))S_RJ(:,:,1)=JNU
	  IF(ALLOCATED(HNU))S_RJ(:,:,2)=HNU
	  IF(ALLOCATED(F_LINE))S_RJ(:,:,3)=F_LINE
	  IF(ALLOCATED(G_LINE))S_RJ(:,:,4)=G_LINE
	  IF(.NOT. ALLOCATED(S_RB))
	1    ALLOCATE(S_RB(3,NLF+1,2),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(HBC_LINE))S_RB(:,:,1)=HBC_LINE
	  IF(ALLOCATED(NBC_LINE))S_RB(:,:,2)=NBC_LINE
	  IF(.NOT. ALLOCATED(S_RB1))ALLOCATE(S_RB1(NLF+1),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(IN_HBC_LINE))S_RB1=IN_HBC_LINE
!
	  IF(.NOT. ALLOCATED(S_RS))ALLOCATE(S_RS(MAX_SIM,NRS),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(EINA))S_RS(:,1)=EINA
	  IF(ALLOCATED(OSCIL))S_RS(:,2)=OSCIL
	  IF(ALLOCATED(GLDGU))S_RS(:,3)=GLDGU
	  IF(ALLOCATED(AMASS_SIM))S_RS(:,4)=AMASS_SIM
	  IF(ALLOCATED(FL_SIM))S_RS(:,5)=FL_SIM
	  IF(ALLOCATED(LINE_OPAC_CON))S_RS(:,6)=LINE_OPAC_CON
	  IF(ALLOCATED(LINE_EMIS_CON))S_RS(:,7)=LINE_EMIS_CON
!
	  IF(.NOT. ALLOCATED(S_I5))ALLOCATE(S_I5(MAX_SIM,NI5),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(SIM_NL))S_I5(:,1)=SIM_NL
	  IF(ALLOCATED(SIM_NUP))S_I5(:,2)=SIM_NUP
	  IF(ALLOCATED(SIM_LINE_POINTER))S_I5(:,3)=SIM_LINE_POINTER
	  IF(ALLOCATED(LOW_POINTER))S_I5(:,4)=LOW_POINTER
	  IF(ALLOCATED(UP_POINTER))S_I5(:,5)=UP_POINTER
!
	  IF(.NOT. ALLOCATED(S_L5))ALLOCATE(S_L5(MAX_SIM,NL5),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(WEAK_LINE))S_L5(:,1)=WEAK_LINE
	  IF(ALLOCATED(RESONANCE_ZONE))S_L5(:,2)=RESONANCE_ZONE
	  IF(ALLOCATED(END_RES_ZONE))S_L5(:,3)=END_RES_ZONE
	  IF(ALLOCATED(LINE_STORAGE_USED))S_L5(:,4)=LINE_STORAGE_USED
	  IF(ALLOCATED(NEW_LINE_STORAGE))S_L5(:,5)=NEW_LINE_STORAGE
!
	  IF(.NOT. ALLOCATED(S_IN))ALLOCATE(S_IN(NM,NIN),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(VAR_IN_USE_CNT))S_IN(:,1)=VAR_IN_USE_CNT
	  IF(ALLOCATED(VAR_LEV_ID))S_IN(:,2)=VAR_LEV_ID
!
	  IF(.NOT. ALLOCATED(S_LN))ALLOCATE(S_LN(NM,NLN),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(IMP_TRANS_VEC))S_LN(:,1)=IMP_TRANS_VEC
	  IF(ALLOCATED(USE_THIS_VAR_MAT))S_LN(:,2)=USE_THIS_VAR_MAT
	  IF(ALLOCATED(DO_THIS_TX_MATRIX))S_LN(:,3)=DO_THIS_TX_MATRIX
!
	  IF(.NOT. ALLOCATED(S_IL))
	1    ALLOCATE(S_IL(SIZE(LINE_LOC)),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(LINE_LOC))S_IL=LINE_LOC
!
	  IF(.NOT. ALLOCATED(S_TS))
	1    ALLOCATE(S_TS(MAX_SIM),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  IF(ALLOCATED(TRANS_NAME_SIM))S_TS=TRANS_NAME_SIM
!
	  IF(.NOT. ALLOCATED(S_LG1))ALLOCATE(S_LG1(ND),STAT=IOS)
	  IF(IOS .NE. 0)RETURN
	  S_LG1=NEG_OPACITY
!
	  SV_ACCESS_JEW=ACCESS_JEW
	  SV_NNM=NNM
	  SV_LINE_INDX=LINE_INDX
	  SV_NLBEGIN=NLBEGIN
	  SV_NSL=NUM_SIM_LINES
	  SV_TMS=TMP_MAX_SIM
	  SV_NWL=NUM_OF_WEAK_LINES
	  SV_LLINE=LAST_LINE
	  SV_FREQ_INDX=FREQ_INDX
	  SV_SIM_INDX=SIM_INDX
	  SV_RH_NCALL=RH_NCALL
	  SV_RH_LASTREP=RH_LASTREP
	  SV_EW=EW
	  SV_CONT_INT=CONT_INT
	  SV_OVER_FREQ_DIF=OVER_FREQ_DIF
	  SV_AMASS=AMASS
	  SV_CONT_FREQ=CONT_FREQ
	  SV_SUM_BA=SUM_BA
	  SV_RH_MAXDJ=RH_MAXDJ
	  SV_RH_MAXDZ=RH_MAXDZ
	  SV_VAR_SOB_JC=VAR_SOB_JC
	  SV_SOBOLEV=SOBOLEV
	  SV_COMPUTE_EW=COMPUTE_EW
	  SV_ATLNO=AT_LEAST_ONE_NEG_OPAC
	  SV_FIRST_FREQ=FIRST_FREQ
	  SV_FCC=FINAL_CONSTANT_CROSS
	  SV_CNC=COMPUTE_NEW_CROSS
	  SV_TFE=THIS_FREQ_EXT
	  SV_SECTION=SECTION
!
	ELSE
!
! Restore: write every saved value back. Buffers only exist when the
! matching save ran, so each restore is guarded on ALLOCATED.
!
	  IF(ALLOCATED(S_R2))THEN
	    IF(ALLOCATED(CHIL_MAT))CHIL_MAT=S_R2(:,:,1)
	    IF(ALLOCATED(ETAL_MAT))ETAL_MAT=S_R2(:,:,2)
	    IF(ALLOCATED(BB_COR))BB_COR=S_R2(:,:,3)
	    IF(ALLOCATED(L_STAR_RATIO))L_STAR_RATIO=S_R2(:,:,4)
	    IF(ALLOCATED(U_STAR_RATIO))U_STAR_RATIO=S_R2(:,:,5)
	    IF(ALLOCATED(dL_RAT_dT))dL_RAT_dT=S_R2(:,:,6)
	    IF(ALLOCATED(dU_RAT_dT))dU_RAT_dT=S_R2(:,:,7)
	    IF(ALLOCATED(VB_SIM))VB_SIM=S_R2(:,:,8)
	    IF(ALLOCATED(VC_SIM))VC_SIM=S_R2(:,:,9)
	    IF(ALLOCATED(BETAC_SIM))BETAC_SIM=S_R2(:,:,10)
	    IF(ALLOCATED(ZNET_SIM))ZNET_SIM=S_R2(:,:,11)
	    IF(ALLOCATED(DRC_SIM))DRC_SIM=S_R2(:,:,12)
	    IF(ALLOCATED(JBAR_SIM))JBAR_SIM=S_R2(:,:,13)
	    IF(ALLOCATED(LINE_PROF_SIM))LINE_PROF_SIM=S_R2(:,:,14)
	    IF(ALLOCATED(LINE_QW_SIM))LINE_QW_SIM=S_R2(:,:,15)
	    IF(ALLOCATED(LINE_QW_SUM))LINE_QW_SUM=S_R2(:,:,16)
	  END IF
	  IF(ALLOCATED(S_R1))THEN
	    IF(ALLOCATED(JBAR))JBAR=S_R1(:,1)
	    IF(ALLOCATED(ZNET))ZNET=S_R1(:,2)
	    IF(ALLOCATED(BETA))BETA=S_R1(:,3)
	    IF(ALLOCATED(BETAC))BETAC=S_R1(:,4)
	    IF(ALLOCATED(VB_2))VB_2=S_R1(:,5)
	    IF(ALLOCATED(VC_2))VC_2=S_R1(:,6)
	    IF(ALLOCATED(NEG_OPAC_FAC))NEG_OPAC_FAC=S_R1(:,7)
	    IF(ALLOCATED(LLUMST))LLUMST=S_R1(:,8)
	    IF(ALLOCATED(JBLANK))JBLANK=S_R1(:,9)
	    IF(ALLOCATED(HBLANK))HBLANK=S_R1(:,10)
	    IF(ALLOCATED(JEW))JEW=S_R1(:,11)
	    CHIL=S_R1(:,12)
	    ETAL=S_R1(:,13)
	  END IF
	  IF(ALLOCATED(S_VB))VB=S_VB
	  IF(ALLOCATED(S_VC))VC=S_VC
	  IF(ALLOCATED(S_RL))THEN
	    IF(ALLOCATED(PF))PF=S_RL(:,1)
	    IF(ALLOCATED(PROF))PROF=S_RL(:,2)
	    IF(ALLOCATED(LFQW))LFQW=S_RL(:,3)
	  END IF
	  IF(ALLOCATED(S_RJ))THEN
	    IF(ALLOCATED(JNU))JNU=S_RJ(:,:,1)
	    IF(ALLOCATED(HNU))HNU=S_RJ(:,:,2)
	    IF(ALLOCATED(F_LINE))F_LINE=S_RJ(:,:,3)
	    IF(ALLOCATED(G_LINE))G_LINE=S_RJ(:,:,4)
	  END IF
	  IF(ALLOCATED(S_RB))THEN
	    IF(ALLOCATED(HBC_LINE))HBC_LINE=S_RB(:,:,1)
	    IF(ALLOCATED(NBC_LINE))NBC_LINE=S_RB(:,:,2)
	  END IF
	  IF(ALLOCATED(S_RB1))THEN
	    IF(ALLOCATED(IN_HBC_LINE))IN_HBC_LINE=S_RB1
	  END IF
	  IF(ALLOCATED(S_RS))THEN
	    IF(ALLOCATED(EINA))EINA=S_RS(:,1)
	    IF(ALLOCATED(OSCIL))OSCIL=S_RS(:,2)
	    IF(ALLOCATED(GLDGU))GLDGU=S_RS(:,3)
	    IF(ALLOCATED(AMASS_SIM))AMASS_SIM=S_RS(:,4)
	    IF(ALLOCATED(FL_SIM))FL_SIM=S_RS(:,5)
	    IF(ALLOCATED(LINE_OPAC_CON))LINE_OPAC_CON=S_RS(:,6)
	    IF(ALLOCATED(LINE_EMIS_CON))LINE_EMIS_CON=S_RS(:,7)
	  END IF
	  IF(ALLOCATED(S_I5))THEN
	    IF(ALLOCATED(SIM_NL))SIM_NL=S_I5(:,1)
	    IF(ALLOCATED(SIM_NUP))SIM_NUP=S_I5(:,2)
	    IF(ALLOCATED(SIM_LINE_POINTER))SIM_LINE_POINTER=S_I5(:,3)
	    IF(ALLOCATED(LOW_POINTER))LOW_POINTER=S_I5(:,4)
	    IF(ALLOCATED(UP_POINTER))UP_POINTER=S_I5(:,5)
	  END IF
	  IF(ALLOCATED(S_L5))THEN
	    IF(ALLOCATED(WEAK_LINE))WEAK_LINE=S_L5(:,1)
	    IF(ALLOCATED(RESONANCE_ZONE))RESONANCE_ZONE=S_L5(:,2)
	    IF(ALLOCATED(END_RES_ZONE))END_RES_ZONE=S_L5(:,3)
	    IF(ALLOCATED(LINE_STORAGE_USED))LINE_STORAGE_USED=S_L5(:,4)
	    IF(ALLOCATED(NEW_LINE_STORAGE))NEW_LINE_STORAGE=S_L5(:,5)
	  END IF
	  IF(ALLOCATED(S_IN))THEN
	    IF(ALLOCATED(VAR_IN_USE_CNT))VAR_IN_USE_CNT=S_IN(:,1)
	    IF(ALLOCATED(VAR_LEV_ID))VAR_LEV_ID=S_IN(:,2)
	  END IF
	  IF(ALLOCATED(S_LN))THEN
	    IF(ALLOCATED(IMP_TRANS_VEC))IMP_TRANS_VEC=S_LN(:,1)
	    IF(ALLOCATED(USE_THIS_VAR_MAT))USE_THIS_VAR_MAT=S_LN(:,2)
	    IF(ALLOCATED(DO_THIS_TX_MATRIX))DO_THIS_TX_MATRIX=S_LN(:,3)
	  END IF
	  IF(ALLOCATED(S_IL))THEN
	    IF(ALLOCATED(LINE_LOC))LINE_LOC=S_IL
	  END IF
	  IF(ALLOCATED(S_TS))THEN
	    IF(ALLOCATED(TRANS_NAME_SIM))TRANS_NAME_SIM=S_TS
	  END IF
	  IF(ALLOCATED(S_LG1))NEG_OPACITY=S_LG1
!
	  ACCESS_JEW=SV_ACCESS_JEW
	  NNM=SV_NNM
	  LINE_INDX=SV_LINE_INDX
	  NLBEGIN=SV_NLBEGIN
	  NUM_SIM_LINES=SV_NSL
	  TMP_MAX_SIM=SV_TMS
	  NUM_OF_WEAK_LINES=SV_NWL
	  LAST_LINE=SV_LLINE
	  FREQ_INDX=SV_FREQ_INDX
	  SIM_INDX=SV_SIM_INDX
	  RH_NCALL=SV_RH_NCALL
	  RH_LASTREP=SV_RH_LASTREP
	  EW=SV_EW
	  CONT_INT=SV_CONT_INT
	  OVER_FREQ_DIF=SV_OVER_FREQ_DIF
	  AMASS=SV_AMASS
	  CONT_FREQ=SV_CONT_FREQ
	  SUM_BA=SV_SUM_BA
	  RH_MAXDJ=SV_RH_MAXDJ
	  RH_MAXDZ=SV_RH_MAXDZ
	  VAR_SOB_JC=SV_VAR_SOB_JC
	  SOBOLEV=SV_SOBOLEV
	  COMPUTE_EW=SV_COMPUTE_EW
	  AT_LEAST_ONE_NEG_OPAC=SV_ATLNO
	  FIRST_FREQ=SV_FIRST_FREQ
	  FINAL_CONSTANT_CROSS=SV_FCC
	  COMPUTE_NEW_CROSS=SV_CNC
	  THIS_FREQ_EXT=SV_TFE
	  SECTION=SV_SECTION
!
	END IF
!
	RETURN
	END SUBROUTINE JFNK_EVAL_LSTATE_V1
	END
