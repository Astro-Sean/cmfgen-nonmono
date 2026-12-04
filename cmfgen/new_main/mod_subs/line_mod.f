!
! Module for handling lines. Used for blanketing mode, Sobolev mode,
! and CMF mode.
!
	MODULE LINE_MOD
	USE SET_KIND_MODULE
!
! Incorporated 02-Jan-2013 : Altered to allow depth dependent profiles (from cur_cmf_25jun13).
! Arrays and variables for treating lines simultaneously.
!
	REAL(KIND=LDP),  ALLOCATABLE :: EINA(:)                !MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: OSCIL(:)               !MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: GLDGU(:)               !MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: AMASS_SIM(:)           !MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: FL_SIM(:)              !MAX_SIM
	INTEGER, ALLOCATABLE :: SIM_NL(:)              !MAX_SIM
	INTEGER, ALLOCATABLE :: SIM_NUP(:)             !MAX_SIM
	LOGICAL, ALLOCATABLE :: WEAK_LINE(:)           !MAX_SIM
!
	REAL(KIND=LDP),  ALLOCATABLE :: CHIL_MAT(:,:)          !ND,MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: ETAL_MAT(:,:)          !ND,MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: BB_COR(:,:)            !ND,MAX_SIM
!
	REAL(KIND=LDP),  ALLOCATABLE :: VB_SIM(:,:)            !ND,MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: VC_SIM(:,:)                            !ND,MAX_SIM)
	REAL(KIND=LDP),  ALLOCATABLE :: VB_2(:)                !ND
	REAL(KIND=LDP),  ALLOCATABLE :: VC_2(:)                !ND
!
	REAL(KIND=LDP),  ALLOCATABLE :: BETA(:)                !ND : Sobolev escape probability
	REAL(KIND=LDP),  ALLOCATABLE :: BETAC(:)               !ND : Dilution factor weighted "escape probaility"
!
	REAL(KIND=LDP),  ALLOCATABLE :: BETAC_SIM(:,:)         !ND,MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: ZNET_SIM(:,:)          !ND,MAX_SIM
	REAL(KIND=LDP),  ALLOCATABLE :: DRC_SIM(:,:)           !ND,MAX_SIM : non-local (RH78) absorption rate
	REAL(KIND=LDP),  ALLOCATABLE :: JBAR_SIM(:,:)          !ND,MAX_SIM
!
	CHARACTER(LEN=50), ALLOCATABLE :: TRANS_NAME_SIM(:)          !MAX_SIM
!
	INTEGER NUM_SIM_LINES
	INTEGER SIM_INDX
	INTEGER TMP_MAX_SIM
!
! Temporary variables used only local to compute quantities associated with
! the opacity and emissivity, and the rate equations.
!
	REAL(KIND=LDP) OPAC_FAC
	REAL(KIND=LDP) EMIS_FAC
	REAL(KIND=LDP) STIM_FAC
	REAL(KIND=LDP) MUL_FAC
	REAL(KIND=LDP) dRATE_dT
	REAL(KIND=LDP) dRATE_dLOW
	REAL(KIND=LDP) dRATE_dUP
	REAL(KIND=LDP) RATE_FAC
C
C These pointers are used to indicate which locations are being used in
C the SIM variation arrays. LOW refers to the lower level of the transition,
C UP the upper level.
C
	INTEGER, ALLOCATABLE :: LOW_POINTER(:)             !MAX_SIM
	INTEGER, ALLOCATABLE :: UP_POINTER(:)              !MAX_SIM
C
C Used to count how many different lines are using an individual storage
C location.
C
	INTEGER, ALLOCATABLE :: VAR_IN_USE_CNT(:)          !NM
C
C Indicates the variable (e.g. 1 to NT-2) occupying a particular storage
C location in the the variation arrays (e.g. TX)
C
	INTEGER, ALLOCATABLE :: VAR_LEV_ID(:)              !NM
!
	LOGICAL, ALLOCATABLE :: USE_THIS_VAR_MAT(:)          !NM
	LOGICAL, ALLOCATABLE :: IMP_TRANS_VEC(:)             !NM
	LOGICAL THIS_TRANS_IMP
C
C The following matrices are required to handle the treatment of super levels.
C
C ?_STAR_RATIO is defined by:
C
C       [LTE Pop. of uncombined level / LTE Pop. of SUPER level]
C
C L refers to the lower level, U to the upper level.
C
	REAL(KIND=LDP), ALLOCATABLE :: L_STAR_RATIO(:,:)    !ND,MAX_SIM
	REAL(KIND=LDP), ALLOCATABLE :: U_STAR_RATIO(:,:)    !ND,MAX_SIM
	REAL(KIND=LDP), ALLOCATABLE :: dL_RAT_dT(:,:)       !ND,MAX_SIM
	REAL(KIND=LDP), ALLOCATABLE :: dU_RAT_dT(:,:)       !ND,MAX_SIM
	REAL(KIND=LDP), ALLOCATABLE :: LOW_OCC_PROB(:)      !ND
C
C Variables, vectors and arrays for treating lines simultaneously with the
C continuum.
C
	REAL(KIND=LDP), ALLOCATABLE :: LINE_PROF_SIM(:,:)             !ND,MAX_SIM
	REAL(KIND=LDP), ALLOCATABLE :: LINE_QW_SIM(:,:)               !ND,MAX_SIM
	REAL(KIND=LDP), ALLOCATABLE :: LINE_QW_SUM(:,:)               !ND,MAX_SIM
	REAL(KIND=LDP), ALLOCATABLE :: NEG_OPAC_FAC(:)                !ND

	REAL(KIND=LDP), ALLOCATABLE :: LINE_OPAC_CON(:)               !MAX_SIM
	REAL(KIND=LDP), ALLOCATABLE :: LINE_EMIS_CON(:)               !MAX_SIM
C
	LOGICAL, ALLOCATABLE :: RESONANCE_ZONE(:)             !MAX_SIM
	LOGICAL, ALLOCATABLE :: END_RES_ZONE(:)               !MAX_SIM
	LOGICAL, ALLOCATABLE :: DO_THIS_TX_MATRIX(:)          !NM
	LOGICAL, ALLOCATABLE :: LINE_STORAGE_USED(:)          !MAX_SIM
	LOGICAL, ALLOCATABLE :: NEW_LINE_STORAGE(:)           !MAX_SIM
C
	INTEGER, ALLOCATABLE ::  SIM_LINE_POINTER(:)          !MAX_SIM
!
	REAL(KIND=LDP), ALLOCATABLE ::  AVE_ENERGY(:)                 !NT
!
        CONTAINS
        PURE FUNCTION SOB_LINE_FRACTION(FULL_POP,SUPER_POP,LTE_FRACTION,
     1      INTERP_SEQUENCE) RESULT(FRACTION)
        IMPLICIT NONE
        REAL(KIND=LDP),INTENT(IN) :: FULL_POP,SUPER_POP,LTE_FRACTION
        INTEGER,INTENT(IN) :: INTERP_SEQUENCE
        REAL(KIND=LDP) :: FRACTION
        IF(INTERP_SEQUENCE .EQ. 0)THEN
          FRACTION=LTE_FRACTION
        ELSE IF(SUPER_POP .GT. TINY(1.0_LDP))THEN
          FRACTION=FULL_POP/SUPER_POP
          IF(.NOT. (ABS(FRACTION) .LE. HUGE(1.0_LDP)))FRACTION=LTE_FRACTION
        ELSE
          FRACTION=LTE_FRACTION
        END IF
        END FUNCTION SOB_LINE_FRACTION
	END MODULE LINE_MOD
!
! 
	SUBROUTINE SET_LINE_MOD(ND,NT,MAX_SIM,NM)
	USE SET_KIND_MODULE
	USE LINE_MOD
	IMPLICIT NONE
!
	INTEGER ND,NT,MAX_SIM,NM
	INTEGER IOS
	INTEGER LUER, ERROR_LU
	EXTERNAL ERROR_LU
!
	IOS=0
!
	IF(IOS .EQ. 0)ALLOCATE( EINA(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( OSCIL(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( GLDGU(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( AMASS_SIM(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( FL_SIM(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( SIM_NL(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( SIM_NUP(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( WEAK_LINE(MAX_SIM) ,STAT=IOS)
!
	IF(IOS .EQ. 0)ALLOCATE( CHIL_MAT(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( ETAL_MAT(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( BB_COR(ND,MAX_SIM) ,STAT=IOS)
!
	IF(IOS .EQ. 0)ALLOCATE( VB_SIM(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( VC_SIM(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( VB_2(ND) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( VC_2(ND) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( BETA(ND) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( BETAC(ND) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( BETAC_SIM(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( ZNET_SIM(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( DRC_SIM(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( JBAR_SIM(ND,MAX_SIM) ,STAT=IOS)
!
	IF(IOS .EQ. 0)ALLOCATE( TRANS_NAME_SIM(MAX_SIM) ,STAT=IOS)
!
! These pointers are used to indicate which locations are being used in
! the SIM variation arrays. LOW refers to the lower level of the transition,
! UP the upper level.
!
	IF(IOS .EQ. 0)ALLOCATE( LOW_POINTER(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( UP_POINTER(MAX_SIM) ,STAT=IOS)
!
! Used to count how many different lines are using an individual storage
! location.
!
	IF(IOS .EQ. 0)ALLOCATE( VAR_IN_USE_CNT(NM) ,STAT=IOS)
!
! Indicates the variable (e.g. 1 to NT-2) occupying a particular storage
! location in the the variation arrays (e.g. TX)
!
	IF(IOS .EQ. 0)ALLOCATE( VAR_LEV_ID(NM) ,STAT=IOS)
!
	IF(IOS .EQ. 0)ALLOCATE( USE_THIS_VAR_MAT(NM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( IMP_TRANS_VEC(NM) ,STAT=IOS)
!
! The following matrices are required to handle the treatment of super levels.
!
! ?_STAR_RATIO is defined by:
!
!       [LTE Pop. of uncombined level / LTE Pop. of SUPER level]
!
! L refers to the lower level, U to the upper level.
!
	IF(IOS .EQ. 0)ALLOCATE( L_STAR_RATIO(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( U_STAR_RATIO(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( dL_RAT_dT(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( dU_RAT_dT(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( LOW_OCC_PROB(ND) ,STAT=IOS)
!
! Variables, vectors and arrays for treating lines simultaneously with the
! continuum.
!
	IF(IOS .EQ. 0)ALLOCATE( LINE_PROF_SIM(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( LINE_QW_SIM(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( LINE_QW_SUM(ND,MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( NEG_OPAC_FAC(ND) ,STAT=IOS)

	IF(IOS .EQ. 0)ALLOCATE( LINE_OPAC_CON(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( LINE_EMIS_CON(MAX_SIM) ,STAT=IOS)
!
	IF(IOS .EQ. 0)ALLOCATE( RESONANCE_ZONE(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( END_RES_ZONE(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( DO_THIS_TX_MATRIX(NM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( LINE_STORAGE_USED(MAX_SIM) ,STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE( NEW_LINE_STORAGE(MAX_SIM) ,STAT=IOS)
!
	IF(IOS .EQ. 0)ALLOCATE( SIM_LINE_POINTER(MAX_SIM), STAT=IOS)
	IF(IOS .EQ. 0)ALLOCATE(AVE_ENERGY(NT), STAT=IOS)
!
	IF(IOS .NE. 0)THEN
	  LUER=ERROR_LU()
	  WRITE(LUER,*)'Unable to allocate memory in SET_LINE_MOD'
	  WRITE(LUER,*)'IOS=',IOS
	  STOP
	END IF
!
	RETURN
	END
