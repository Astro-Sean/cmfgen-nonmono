! Driver for KN_COMP_MASK_V1 (compression-set membership map).
! Exercises the shared hysteresis-aware mask used by the
! NEW_R_GRID detector and the COMP_DEPTH_IDX rebuild in
! FG_J_CMF_NONMONO_V1. Prints KEY=value lines for the python
! harness. The profiles reproduce the depth-114 grid-churn
! mechanism: a compressing core whose padded edge cell sits in
! the sigma hysteresis band (-1 < sigma < -0.98).
!
      PROGRAM DRV_KNOP_COMPMASK
      USE SET_KIND_MODULE
      USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_COMP_MASK_V1
      IMPLICIT NONE
      INTEGER, PARAMETER :: ND=200
      REAL(KIND=LDP) :: SIG(ND),V(ND)
      INTEGER :: MAP(ND),K,NIT,NMISM
      LOGICAL :: MASK(ND),MASKD(ND),MCONV,L_IN
!
! Case A: compressing core at 110-112 (sigma=-1.5), gap cell 113
! (sigma=-0.99, inside the band), clean cell 114 (sigma=-0.5).
!
      SIG=0.0_LDP; V=1.0E9_LDP
      SIG(110:112)=-1.5_LDP
      SIG(113)=-0.99_LDP
      SIG(114)=-0.5_LDP
!
! A1: first build (no OLD_MAP) must equal pad(strict predicate).
!
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK)
      MAP=0
      DO K=1,ND
        IF(SIG(K) .LT. -1.0_LDP .OR. V(K) .LT. 0.0_LDP) &
          MAP(MAX(1,K-1):MIN(ND,K+1))=1
      END DO
      NMISM=0
      DO K=1,ND
        IF(MASK(K) .NEQV. (MAP(K) .GT. 0))NMISM=NMISM+1
      END DO
      PRINT '(A,I6)','A1_NDIFF',NMISM
!
! A2: detector desired map vs the strict rebuild map on the
! strict-padded membership. The gap cell 113 is a padded member
! with sigma=-0.99, so hysteresis keeps it required and the
! desired map reaches one cell further (114) than the strict
! rebuild produces. This is the disagreement that fired
! NEW_R_GRID every call before the fix.
!
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASKD,MAP)
      NMISM=0
      DO K=1,ND
        IF(MASKD(K) .NEQV. (MAP(K) .GT. 0))NMISM=NMISM+1
      END DO
      PRINT '(A,I6)','A2_NDIFF',NMISM
!
! A3: iterating member <- mask(member) must reach a fixed point
! (the rebuild now builds exactly what the detector wants).
!
      NIT=0
      MCONV=.FALSE.
      DO K=1,ND
        IF(MASKD(K))THEN
          MAP(K)=1
        ELSE
          MAP(K)=0
        END IF
      END DO
      DO WHILE(.NOT. MCONV .AND. NIT .LT. 50)
        CALL KN_COMP_MASK_V1(ND,SIG,V,MASK,MAP)
        NMISM=0
        DO K=1,ND
          IF(MASK(K) .NEQV. (MAP(K) .GT. 0))NMISM=NMISM+1
          MAP(K)=MERGE(1,0,MASK(K))
        END DO
        NIT=NIT+1
        IF(NMISM .EQ. 0)MCONV=.TRUE.
      END DO
      PRINT '(A,I6,L2)','A3_NIT',NIT,MCONV
!
! A4: legacy pairing stays divergent: strict rebuild reproduces
! the same map every call while the hysteresis detector keeps
! asking for depth 114. Count mismatches over 5 detector passes.
!
      NMISM=0
      MAP=0
      DO K=1,ND
        IF(SIG(K) .LT. -1.0_LDP .OR. V(K) .LT. 0.0_LDP) &
          MAP(MAX(1,K-1):MIN(ND,K+1))=1
      END DO
      DO NIT=1,5
        CALL KN_COMP_MASK_V1(ND,SIG,V,MASKD,MAP)
        DO K=1,ND
          IF(MASKD(K) .NEQV. (MAP(K) .GT. 0))NMISM=NMISM+1
        END DO
      END DO
      PRINT '(A,I6)','A4_NMIS5',NMISM
!
! Case B: backflow cell V(50)=-100 with sigma=0 is compressing on
! the strict test; slow cell V(60)=5E4 sits in the V hysteresis
! band (0 < V < 1e5) and stays required only while a member.
!
      SIG=0.0_LDP; V=1.0E9_LDP
      V(50)=-100.0_LDP
      V(60)=5.0E4_LDP
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK)
      NMISM=0
      DO K=1,ND
        IF(MASK(K) .NEQV. (K .GE. 49 .AND. K .LE. 51))NMISM=NMISM+1
      END DO
      PRINT '(A,I6)','B1_NDIFF',NMISM
      MAP=0; MAP(49:51)=1; MAP(59:61)=1
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASKD,MAP)
      NMISM=0
      DO K=1,ND
        L_IN=MASKD(K) .NEQV. ((K .GE. 49 .AND. K .LE. 51) .OR. &
          (K .GE. 59 .AND. K .LE. 61))
        IF(L_IN)NMISM=NMISM+1
      END DO
      PRINT '(A,I6)','B2_NDIFF',NMISM
!
! Case C: no compression anywhere -> empty mask, stable.
!
      SIG=0.0_LDP; V=1.0E9_LDP
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK)
      NMISM=COUNT(MASK)
      PRINT '(A,I6)','C1_NMEM',NMISM
      MAP=0
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASKD,MAP)
      NMISM=COUNT(MASKD)
      PRINT '(A,I6)','C2_NMEM',NMISM
!
      END
