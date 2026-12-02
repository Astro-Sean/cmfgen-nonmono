! Driver for the REGRID_LOG_DC_V1 RSP endpoint-stretch fix
! (02-Dec-2026).
!
! Reproduces the epoch-to-epoch seeding geometry that crashed the
! E07 0.21d warm start: donor grid (outer 1398.7, core 1250.5, a
! 2.53d-style narrow shell) regridded onto a target whose core
! rescale stretches the donor outer edge beyond the target outer
! radius. The upstream multiplicative shift pinned the outer
! endpoint while leaving the second point nearly unmoved, so the
! grid ordering inverted at the first interval and LINPOP stopped
! the run. The affine log-R map matches both endpoints exactly and
! stays strictly decreasing.
!
! Input: argv(1) = donor species file written by the python test.
!          argv(2) = mode: 'grad' target T gradient (default),
!                    'iso' target T constant 1.5 matching the
!                    isothermal donor fixture, so the correct RSP
!                    temperature correction is exactly zero.
! Prints RESULT_OK when the call returns with all departure
! coefficients finite; aborts upstream never return here.
! Also prints the level-2 log departure coefficients on one line
! (tag DHEN_L2) so the python test can measure the correction.
!
      PROGRAM DRV_REGRID_RSP
      USE SET_KIND_MODULE
      IMPLICIT NONE
      INTEGER, PARAMETER :: N=3, ND=50
      REAL(KIND=LDP) DHEN(N,ND),R(ND),ED(ND),T(ND),DI(ND)
      REAL(KIND=LDP) CLUMP_FAC(ND),POPATOM(ND)
      REAL(KIND=LDP) EDGE(N)
      INTEGER F_TO_S(N),INT_SEQ(N)
      REAL(KIND=LDP) CHIBF,CHIFF,HDKT,TWOHCSQ
      COMMON/CONSTANTS/ CHIBF,CHIFF,HDKT,TWOHCSQ
      CHARACTER(LEN=256) FN
      CHARACTER(LEN=16) MODE
      INTEGER I,J,LU_IN
      LOGICAL ALL_FINITE
!
      CALL GETARG(1,FN)
      CALL GETARG(2,MODE)
      LU_IN=15
!
! CONSTANTS common: only HDKT enters the RSP temperature correction;
! positive finite values are all the contract requires.
!
      CHIBF=1.0_LDP; CHIFF=1.0_LDP
      HDKT=1.1605_LDP; TWOHCSQ=1.0_LDP
!
! Target grid: log-spaced shell matching the 0.21d tau grid
! (outer 2178.508, core 2096.809 in 1e10 cm). R(1) is the outer
! radius, R(ND) the core.
!
      DO I=1,ND
        R(I)=EXP(LOG(2178.508_LDP)+LOG(2096.809_LDP/2178.508_LDP)* &
     &           (I-1.0_LDP)/(ND-1.0_LDP))
      END DO
      DO I=1,ND
        IF(MODE .EQ. 'iso')THEN
          T(I)=1.5_LDP
        ELSE
          T(I)=1.0_LDP+0.5_LDP*(I-1.0_LDP)/(ND-1.0_LDP)
        END IF
        ED(I)=1.0E+13_LDP
        DI(I)=1.0E+14_LDP
        CLUMP_FAC(I)=1.0_LDP
        POPATOM(I)=1.0E+12_LDP
      END DO
      EDGE(1)=0.0_LDP; EDGE(2)=5.0_LDP; EDGE(3)=13.6_LDP
      F_TO_S(1)=1; F_TO_S(2)=1; F_TO_S(3)=1
      INT_SEQ(1)=1; INT_SEQ(2)=2; INT_SEQ(3)=3
      DHEN=0.0_LDP
!
      CALL REGRID_LOG_DC_V1(DHEN,R,ED,T,DI,CLUMP_FAC,EDGE,F_TO_S, &
     &         INT_SEQ,POPATOM,N,ND,LU_IN,'RSP',TRIM(FN))
!
! Reaching this line already proves the ordered-grid contract: the
! pre-fix code stopped inside LINPOP before returning.
!
      ALL_FINITE=.TRUE.
      DO J=1,ND
        DO I=1,N
          IF(DHEN(I,J) .NE. DHEN(I,J))ALL_FINITE=.FALSE.
        END DO
      END DO
      IF(ALL_FINITE)THEN
        WRITE(6,'(A)')'RESULT_OK'
      ELSE
        WRITE(6,'(A)')'RESULT_NAN'
      END IF
      WRITE(6,'(A,50(1X,E14.6))')'DHEN_L2',(DHEN(2,J),J=1,ND)
      END PROGRAM DRV_REGRID_RSP
