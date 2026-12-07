!
! Regression census of the floored Sobolev denominator T1, the
! resulting GAM and its EXPONX escape factor across every
! (depth, ray) sample of every EW call, plus the EXPONX_GUARD_MOD
! X<-700 bound activations (WP3: the bound returns finite output,
! so an engaged guard needs its own count).  Diagnostic only
! [SOB_check WP6]: armed by environment variable
! CMF_SOB_T1_CENSUS=1 (pattern follows CMF_KN_RF_MB).  Unarmed runs
! pay one logical test per sample and produce no output.  Report is
! emitted by SOB_T1_CENSUS_REPORT, called once after the EW line
! loop in CMF_FLUX_SUB_V5.
!
	MODULE SOB_T1_CENSUS_MOD
	USE SET_KIND_MODULE
	USE, INTRINSIC :: IEEE_ARITHMETIC
	IMPLICIT NONE
!
	LOGICAL :: CEN_ARMED = .FALSE.
	LOGICAL :: CEN_INIT  = .FALSE.
	REAL(KIND=LDP) :: CEN_T1MIN  = 0.0_LDP
	REAL(KIND=LDP) :: CEN_GAMMIN = 0.0_LDP
	REAL(KIND=LDP) :: CEN_GAMMAX = 0.0_LDP
	REAL(KIND=LDP) :: CEN_SIGMIN = 0.0_LDP
	REAL(KIND=LDP) :: CEN_SIGMAX = 0.0_LDP
	INTEGER :: CEN_T1MIN_RAY = 0,  CEN_T1MIN_DEP = 0
	INTEGER :: CEN_GAMMIN_RAY = 0, CEN_GAMMIN_DEP = 0
	INTEGER :: CEN_GAMMAX_RAY = 0, CEN_GAMMAX_DEP = 0
	INTEGER(KIND=8) :: CEN_NSAMP  = 0
	INTEGER(KIND=8) :: CEN_NNAN   = 0
	INTEGER(KIND=8) :: CEN_NINF   = 0
	INTEGER(KIND=8) :: CEN_NUNDEF = 0
	INTEGER(KIND=8) :: CEN_XNAN   = 0
	INTEGER(KIND=8) :: CEN_XINF   = 0
!
	CONTAINS
!
	SUBROUTINE SOB_T1_CEN_INIT()
	CHARACTER(LEN=16) :: ENVVAL
	INTEGER :: ENVLEN, ENVSTAT
	IF(CEN_INIT)RETURN
	CEN_INIT=.TRUE.
	CEN_ARMED=.FALSE.
	CALL GET_ENVIRONMENT_VARIABLE('CMF_SOB_T1_CENSUS',ENVVAL,
	1                             ENVLEN,ENVSTAT)
	IF(ENVSTAT .EQ. 0 .AND. ENVLEN .GT. 0)THEN
	  IF(ENVVAL(1:1) .EQ. '1' .OR. ENVVAL(1:1) .EQ. 'T' .OR.
	1    ENVVAL(1:1) .EQ. 't')CEN_ARMED=.TRUE.
	END IF
	IF(.NOT. CEN_ARMED)RETURN
	CEN_T1MIN=HUGE(CEN_T1MIN)
	CEN_GAMMIN=HUGE(CEN_GAMMIN)
	CEN_GAMMAX=-HUGE(CEN_GAMMAX)
	CEN_SIGMIN=HUGE(CEN_SIGMIN)
	CEN_SIGMAX=-HUGE(CEN_SIGMAX)
	RETURN
	END SUBROUTINE SOB_T1_CEN_INIT
!
! Per-sample hook in the T1/GAM loop.  SIGV is the sigma array the
! caller was handed (SIGMA_TRUE under DO_NONMONO_SOB); a cell whose
! gradient could not be built carries the SIGMA_TRUE_CORE sentinel
! 0.0 and is counted as undefined.
!
	SUBROUTINE SOB_T1_CEN_ACC(T1V,GAMV,SIGV,IRAY,IDEP)
	REAL(KIND=LDP) T1V,GAMV,SIGV
	INTEGER IRAY,IDEP
	IF(.NOT. CEN_INIT)CALL SOB_T1_CEN_INIT()
	IF(.NOT. CEN_ARMED)RETURN
	CEN_NSAMP=CEN_NSAMP+1
	IF(SIGV .EQ. 0.0_LDP)CEN_NUNDEF=CEN_NUNDEF+1
	IF(IEEE_IS_NAN(T1V) .OR. IEEE_IS_NAN(GAMV))THEN
	  CEN_NNAN=CEN_NNAN+1
	  RETURN
	END IF
	IF(.NOT. IEEE_IS_FINITE(T1V) .OR.
	1       .NOT. IEEE_IS_FINITE(GAMV))THEN
	  CEN_NINF=CEN_NINF+1
	  RETURN
	END IF
	IF(SIGV .LT. CEN_SIGMIN)CEN_SIGMIN=SIGV
	IF(SIGV .GT. CEN_SIGMAX)CEN_SIGMAX=SIGV
	IF(T1V .LT. CEN_T1MIN)THEN
	  CEN_T1MIN=T1V
	  CEN_T1MIN_RAY=IRAY
	  CEN_T1MIN_DEP=IDEP
	END IF
	IF(GAMV .LT. CEN_GAMMIN)THEN
	  CEN_GAMMIN=GAMV
	  CEN_GAMMIN_RAY=IRAY
	  CEN_GAMMIN_DEP=IDEP
	END IF
	IF(GAMV .GT. CEN_GAMMAX)THEN
	  CEN_GAMMAX=GAMV
	  CEN_GAMMAX_RAY=IRAY
	  CEN_GAMMAX_DEP=IDEP
	END IF
	RETURN
	END SUBROUTINE SOB_T1_CEN_ACC
!
! Per-sample hook at the EXPONX(GAM) evaluation; counts non-finite
! escape factors so an upstream overflow shows up here rather than
! silently contaminating the force multiplier.
!
	SUBROUTINE SOB_T1_CEN_ACC_EX(XV)
	REAL(KIND=LDP) XV
	IF(.NOT. CEN_INIT)CALL SOB_T1_CEN_INIT()
	IF(.NOT. CEN_ARMED)RETURN
	IF(IEEE_IS_NAN(XV))THEN
	  CEN_XNAN=CEN_XNAN+1
	ELSE IF(.NOT. IEEE_IS_FINITE(XV))THEN
	  CEN_XINF=CEN_XINF+1
	END IF
	RETURN
	END SUBROUTINE SOB_T1_CEN_ACC_EX
!
	SUBROUTINE SOB_T1_CENSUS_REPORT(LU)
	USE EXPONX_GUARD_MOD
	INTEGER LU
	IF(.NOT. CEN_INIT)CALL SOB_T1_CEN_INIT()
	IF(.NOT. CEN_ARMED)RETURN
	WRITE(LU,'(A,I12)')'SOB_T1_CENSUS: samples = ',CEN_NSAMP
	WRITE(LU,'(A,1P,E15.6,A,I6,A,I6)')
	1  'SOB_T1_CENSUS: min T1 = ',CEN_T1MIN,
	2  '  at ray ',CEN_T1MIN_RAY,' depth ',CEN_T1MIN_DEP
	WRITE(LU,'(A,1P,E15.6,A,I6,A,I6)')
	1  'SOB_T1_CENSUS: min GAM = ',CEN_GAMMIN,
	2  '  at ray ',CEN_GAMMIN_RAY,' depth ',CEN_GAMMIN_DEP
	WRITE(LU,'(A,1P,E15.6,A,I6,A,I6)')
	1  'SOB_T1_CENSUS: max GAM = ',CEN_GAMMAX,
	2  '  at ray ',CEN_GAMMAX_RAY,' depth ',CEN_GAMMAX_DEP
	WRITE(LU,'(A,1P,E15.6,A,E15.6)')
	1  'SOB_T1_CENSUS: sigma range = ',CEN_SIGMIN,' .. ',CEN_SIGMAX
	WRITE(LU,'(A,I8)')'SOB_T1_CENSUS: undefined sigma = ',CEN_NUNDEF
	WRITE(LU,'(A,I8,A,I8)')'SOB_T1_CENSUS: GAM NaN = ',CEN_NNAN,
	1  '  Inf = ',CEN_NINF
	WRITE(LU,'(A,I8,A,I8)')'SOB_T1_CENSUS: EXPONX NaN = ',CEN_XNAN,
	1  '  Inf = ',CEN_XINF
!
! WP3 EXPONX bound activations: the bound returns finite output, so
! an engaged guard is invisible to the NaN/Inf counts above -- the
! counters are printed here so an armed report exposes them.
!
	WRITE(LU,'(A,I8,A,I8)')'SOB_T1_CENSUS: EXPONX guard = ',
	1  N_EXPONX_GUARD,'  d_EXPONX guard = ',N_DEXPONX_GUARD
	RETURN
	END SUBROUTINE SOB_T1_CENSUS_REPORT
!
	END MODULE SOB_T1_CENSUS_MOD
!
! Routine to compute the equivalent width of a line and the
! radiative force of a line using the SOBOLEV approximation.
! The radiative force is expressed as a multiple of the
! force on a free electron.
!
	SUBROUTINE SOBEW_GRAD_V2(SOURCE,CHI,ESEC,CHIL,ETAL,V,SIGMA,R,P,
	1                 FORCE_MULT,RLUM,
	1                 AQW,HAQW,LINE_FLUX,EW,CONT_FLUX,
	1                 FL,INNER_BND_METH,DBB,IC,THICK,DIE,NC,NP,ND,METHOD)
	USE SET_KIND_MODULE
	USE SOB_T1_CENSUS_MOD
	USE CONTROL_VARIABLE_MOD, ONLY: DO_NONMONO_SOB, DO_NONMONO_KNOP
	IMPLICIT NONE
!
! Altered 26-Oct-2014 : We now write ABS(dmuV/dz) so as to handle non-monotonic velocity laws.
! Altered 07-Jun-2010: Changed to THOMAS_RH to handle later stages of SN.
!                        Replaced DIF variable by INNER_BND_METH.
! Created 24-Oct-2001: Based on SOBEW
!
	INTEGER NC,NP,ND
	REAL(KIND=LDP) SOURCE(ND),CHI(ND),ESEC(ND),CHIL(ND),ETAL(ND)
	REAL(KIND=LDP) FORCE_MULT(ND)
	REAL(KIND=LDP) RLUM
	REAL(KIND=LDP) V(ND),SIGMA(ND),R(ND),P(NP),AQW(ND,NP),HAQW(ND,NP)
	REAL(KIND=LDP) DBB,IC,FL,EW,CONT_FLUX,LINE_FLUX(ND)
	CHARACTER*(*) METHOD
	CHARACTER*(*) INNER_BND_METH
	LOGICAL THICK,DIE
!
! Use dynamic allocation for required vectors.
!
	REAL(KIND=LDP) TA(ND),TB(ND),TC(ND),AV(ND),DTAU(ND),Z(ND)
	REAL(KIND=LDP) GAM(ND),GAMH(ND),dCHIdR(ND),NOES(ND)
	REAL(KIND=LDP) GLINE(ND)
!
	REAL(KIND=LDP) EXPONX
!
! Local variables.
!
	INTEGER, PARAMETER :: IONE=1
!
	INTEGER I,LS,NI
	REAL(KIND=LDP) T1,T2,T3,T4,TOR
	REAL(KIND=LDP) E1,E2,E3
	REAL(KIND=LDP) IBOUND
	REAL(KIND=LDP) JFLUX
!
	IF( INNER_BND_METH .NE. 'DIFFUSION' .AND.
	1   INNER_BND_METH .NE. 'SCHUSTER' .AND.
	1   INNER_BND_METH .NE. 'HOLLOW' .AND.
	1   INNER_BND_METH .NE. 'ZERO_FLUX' )THEN
	  WRITE(6,*)'Error in SOBEW_GRAD_V2'
	  WRITE(6,*)'Unrecognized INNER_BND_METH: ',TRIM(INNER_BND_METH)
	  STOP
	END IF
!
! Zero arrays which are incremented as we integrate over angle.
! Evaluate the SOBOLEV optical depth without angle factor (GAMH).
! Evaluate the thermal opacity.
!
	DO I=1,ND
	  LINE_FLUX(I)=0.0_LDP
	  NOES(I)=CHI(I)-ESEC(I)
	  GAMH(I)=CHIL(I)*3.0E-10_LDP*R(I)/V(I)/FL    	!C/dex(15)/dex(5)
	END DO
	EW=0.0_LDP
	CONT_FLUX=0.0_LDP
	GLINE(1:ND)=0.0_LDP
	JFLUX=0.0_LDP
!
	IF(DIE)THEN
	  DO I=1,ND
	    GAMH(I)=0.0_LDP
	  END DO
	END IF
!
	CALL DERIVCHI(dCHIdR,CHI,R,ND,METHOD)
!
! Enter loop to perform integration along each ray.
!
	DO LS=1,NP
	  NI=ND-(LS-NC-1)
	  IF(LS .LE. NC)NI=ND
!
! Zero AV vector.
!
	  AV(1:NI)=0.0
!
	  CALL ZALONGP(R,Z,P(LS),NI)
!
! NB: GAM is the angle dependent SOBOLEV optical depth.
! Computed before the NI-specific branches so the short rays (NI=1,2)
! use the current ray's Z, matching the SOBJBAR_SIM ordering.
!
	    DO I=1,NI
C
C For sigma < 0 the physical Sobolev angular-gradient factor
C |1+sigma*mu^2| (mu^2=Z^2/R^2) can vanish along a ray, so the
C Sobolev optical depth is regularised via
C MAX(|1+sigma*mu^2|, -0.2*(1+sigma)) - the adopted non-monotonic
C regularisation, motivated by the transfer problems in Dessart,
C Audit & Hillier (2015, arXiv:1503.05463). The extra 1D-4 minimum
C is a CMFGEN-specific numerical safeguard for the sigma=-1 case;
C it is not part of the published DAH15 expression.
C Armed only under [DO_NONMONO_SOB]/[DO_NONMONO_KNOP]: upstream
C took |1+sigma*mu^2| for all sigma, and the 1D-4 arm could bind
C on a stock grid where sigma approaches -1 (e.g. terminal-wind
C cells with dV/dR -> 0). Flags off, the stock path is
C upstream-exact.
C
	      T1=1.0_LDP+Z(I)*Z(I)/R(I)/R(I)*SIGMA(I)
	      IF((DO_NONMONO_SOB .OR. DO_NONMONO_KNOP) .AND.
	1       SIGMA(I) .LT. 0.0_LDP)THEN
	        T1=MAX(ABS(T1),-0.2_LDP*(1.0_LDP+SIGMA(I)),1.0D-4)
	      ELSE
	        T1=ABS(T1)
	      END IF
	      GAM(I)=GAMH(I)/T1
	      IF(CEN_ARMED .OR. .NOT. CEN_INIT)
	1       CALL SOB_T1_CEN_ACC(T1,GAM(I),SIGMA(I),LS,I)
	    END DO
!
! SOURCE(1) is the boundary continuum source function. NB: If THICK it is
!           not obvious what you mean by the FLUX going to the observer.
!           Is it Iplus or Iplus-Ibound? Hopefully the outer boundary is
!           at sufficiently large radii that it makes no difference.
!
	  IF(THICK)THEN
	    IF(P(LS) .GT. 0)THEN
	      TOR=CHI(1)*R(1)*R(1)*(1.570796_LDP-ACOS(P(LS)/R(1)))/P(LS)
	    ELSE
	      TOR=CHI(1)*R(1)
	    END IF
	    IBOUND=SOURCE(1)*(1.0_LDP-EXP(-TOR))
	  ELSE
	    IBOUND=0
	  END IF
!
	  IF(NI .EQ. 1)THEN
	    AV(1)=IBOUND
	    TB(1)=0.0_LDP			!Flux at grid point.
	  ELSE IF(NI .EQ. 2)THEN
	    CALL NORDTAU(DTAU,CHI,Z,R,dCHIdR,NI)
	    E1=EXP(-DTAU(1))
	    E2=1.0_LDP-(1.0_LDP-E1)/DTAU(1)
	    E3=(1.0_LDP-E1)/DTAU(1)-E1
	    IF(DTAU(1) .LT. 1.0E-03_LDP)THEN
	      E2=DTAU(1)*0.5_LDP+DTAU(1)*DTAU(1)/6.0_LDP
	      E3=DTAU(1)*0.5_LDP-DTAU(1)*DTAU(1)/3.0_LDP
	    END IF
	    AV(2)=IBOUND*E1+SOURCE(2)*E2+SOURCE(1)*E3
            AV(1)=0.5_LDP*(IBOUND+AV(2)*E1+SOURCE(1)*E2+SOURCE(2)*E3)
            TB(2)=0.0_LDP
	    TB(1)=AV(1)-IBOUND
	  ELSE
!
! Compute optical depth increments.
!
	    CALL NORDTAU(DTAU,CHI,Z,R,dCHIdR,NI)
!
! Compute tridiagonal components.
! NB: TB(I)[tri matrix] = -[TB(I)+TA(I)+TC(I)]
! This section was modified from TCOMPD.
!
	    TA(1)=0.0_LDP
	    TB(1)=1.0_LDP
	    AV(1)=-IBOUND
	    DO I=1,NI-1
	      TC(I)=1.0_LDP/DTAU(I)
	    END DO
	    DO I=2,NI-1
	      TA(I)=TC(I-1)
	      TB(I)=0.5_LDP*(DTAU(I-1)+DTAU(I))
	      AV(I)=-SOURCE(I)*(DTAU(I-1)+DTAU(I))*0.5_LDP
	    END DO
!
	    IF(LS .GT. NC)THEN
	      TA(NI)=-TC(NI-1)
	      TB(NI)=-DTAU(NI-1)/2.0_LDP
	      AV(NI)=0.5_LDP*DTAU(NI-1)*SOURCE(NI)
	    ELSE IF(INNER_BND_METH .EQ. 'DIFFUSION')THEN
	      TA(NI)=-TC(NI-1)
	      TB(NI)=0.0_LDP
	      AV(NI)=DBB*SQRT(R(ND)*R(ND)-P(LS)*P(LS))/R(ND)/CHI(ND)
	    ELSE IF(INNER_BND_METH .EQ. 'SCHUSTER')THEN
	      TA(NI)=-TC(NI-1)
	      TB(NI)=-1.0_LDP
	      AV(NI)=IC
	    ELSE
	      TA(NI)=-TC(NI-1)
	      TB(NI)=-0.5_LDP*DTAU(NI-1)
	      AV(NI)=0.5_LDP*DTAU(NI-1)*SOURCE(NI)
	    END IF
	    TC(NI)=0.0_LDP
!
!
! Solve for the radiation field along ray for this frequency.
!
	    CALL THOMAS_RH(TA,TB,TC,AV,NI,IONE)
!
! Compute the midpoint flux in order that we can compute the
! line EW.  TB and TC are not required further.
!
	    DO I=1,NI-1
	      TC(I)=(AV(I+1)-AV(I))/DTAU(I)
	    END DO
!
! Interpolate the flux onto the radius grid. We handle the end points by
! using the bondary conditions.
!
	    DO I=2,NI-1
	      TB(I)=(DTAU(I-1)*TC(I)+DTAU(I)*TC(I-1))/(DTAU(I-1)+DTAU(I))
	    END DO
	    TB(1)=AV(1)-IBOUND
	    IF(LS .LE. NC)THEN
	      IF(INNER_BND_METH .EQ. 'DIFFUSION')THEN
	        TB(NI)=DBB*SQRT(R(ND)*R(ND)-P(LS)*P(LS))/R(ND)/CHI(ND)
	       ELSE IF(INNER_BND_METH .EQ. 'SCHUSTER')THEN
	        TB(NI)=IC-AV(NI)
	      ELSE
	        TB(NI)=0.0_LDP            !Hollow core and zero_flux options.
	      END IF
	    ELSE
	      TB(NI)=0.0_LDP		!Symmetry
	    END IF
!
	  END IF			!NI > 2
!
! Update the continuum flux.
!
	  CONT_FLUX=CONT_FLUX+TB(1)*HAQW(1,LS)
	  JFLUX=JFLUX+AV(1)*AQW(1,LS)
!
! Compute the thermal optical depth scale. Can use DTAU since
! this is not required anymore.
!
	  DTAU(1)=NOES(1)*R(1)
	  DO I=2,NI
	    DTAU(I)=DTAU(I-1)+0.5_LDP*(NOES(I-1)+NOES(I))*(Z(I-1)-Z(I))
	  END DO
!
! The function EXPONX is given by (1.0-EXP(-X))/X.
!
	  DO I=1,NI
	    T2=EXPONX(GAM(I))
	    IF(CEN_ARMED .OR. .NOT. CEN_INIT)
	1     CALL SOB_T1_CEN_ACC_EX(T2)
!
! The radiative force due to a single line is
!
!      (4pi chil)/(rohc) Int v(mu) Beta(mu) mu dmu
!
! The following just evaluates the integral part of this expression.
!
	    GLINE(I)=GLINE(I)+TB(I)*T2*HAQW(I,LS)
!
! NB: T3 is the optical depth from the oberver to the point I on the NEAR side.
!        of the atmosphere.
!
	    IF(DTAU(I) .GT. 50)THEN
	      T3=0.0_LDP
	    ELSE
	      T3=EXP(-DTAU(I))
	    END IF
!
! NB: T4 is the optical depth from the oberver to the point I on the READ side
!        of the atmosphere.
!
	    T4=DTAU(NI)+DTAU(NI)-DTAU(I)
	    IF(LS .LE. NC .OR. T4 .GT. 50)THEN
	      T4=0.0_LDP
	    ELSE
	      T4=EXP(-T4)
	    END IF
!
	    LINE_FLUX(I)=LINE_FLUX(I)
	1         +0.5_LDP*T2*AQW(I,LS)
	1         *(  (T3+T4)-( (AV(I)+TB(I))*T3+(AV(I)-TB(I))*T4 )
	1         *CHIL(I)/ETAL(I)  )
!
	  END DO
!
	END DO			!LS
!
! Evaluate the continuum intensity (Jy (d=1kpc)) and compute line
! emission function such that integral gives the equivalent width
! in Angstroms.
!
	CONT_FLUX=CONT_FLUX*R(1)*R(1)*13.19868_LDP
	T1=13.19868_LDP*(2.997924E-12_LDP/FL/FL)/CONT_FLUX
	DO I=1,ND
	  LINE_FLUX(I)=T1*LINE_FLUX(I)*ETAL(I)*( R(I)**3 )
	END DO
!
! Compute the line flux, and then evaluate the continuum intensity
! (Jy (d=1kpc)) and the line equivalent width (Angstroms).
!
	EW=0.0_LDP
	T2=(LINE_FLUX(1)-LINE_FLUX(2))/LOG(R(1)/R(2))
	DO I=1,ND-2
	  T1=T2
	  T2=(LINE_FLUX(I)-LINE_FLUX(I+2))/LOG(R(I)/R(I+2))
	  EW=EW+LOG(R(I)/R(I+1))*( LINE_FLUX(I)+LINE_FLUX(I+1)
	1      +LOG(R(I)/R(I+1))*(T2-T1)/6.0_LDP )
	END DO
	T1=T2
	T2=(LINE_FLUX(ND-1)-LINE_FLUX(ND))/LOG(R(ND-1)/R(ND))
	EW=EW+LOG(R(ND-1)/R(ND))*( LINE_FLUX(ND-1)+LINE_FLUX(ND)
	1            +LOG(R(ND-1)/R(ND))*(T2-T1)/6.0_LDP )
!
	EW=EW*0.5_LDP
!
	T1=16.0E+20_LDP*(3.14159_LDP)**2/RLUM/3.845E+33_LDP
	DO I=1,ND
	  FORCE_MULT(I)=FORCE_MULT(I)+GLINE(I)*T1*R(I)*R(I)*CHIL(I)/ESEC(I)
	END DO
!
	RETURN
	END
