! Driver for KN_COMP_MASK_V1 (compression-set membership map).
! Exercises the shared hysteresis-aware mask used by the
! NEW_R_GRID detector and the COMP_DEPTH_IDX rebuild in
! FG_J_CMF_NONMONO_V1. Prints KEY=value lines for the python
! harness. Case A reproduces the 02-Dec-2026 grid-creep defect:
! with V below COMP_V_HYST the retention test never fails, so
! feeding the PADDED mask back as the hysteresis state promotes
! one fringe cell per iteration; the unpadded CORE state must
! instead reach a fixed point immediately.
!
      PROGRAM DRV_KNOP_COMPMASK
      USE SET_KIND_MODULE
      USE FG_J_CMF_NONMONO_MOD_V1, ONLY: KN_COMP_MASK_V1
      IMPLICIT NONE
      INTEGER, PARAMETER :: ND=200
      REAL(KIND=LDP) :: SIG(ND),V(ND)
      LOGICAL :: MASK(ND),CORE(ND),MASKP(ND)
      INTEGER :: K,NIT,NMISM,NMEM0,NMEM5
!
! Case A: production-like creep profile. Compressing core at
! 110-112 (sigma=-1.5), band cell 113 (sigma=-0.99, inside the
! -1..-0.98 hysteresis gap), clean cells elsewhere (sigma=-0.5).
! V=5E3 everywhere: below COMP_V_HYST=1e5, so under padded
! feedback every member is retained unconditionally -- exactly
! the SN_A_s12_H10_Ni10_E07_KNOP_gfix regime where the mask
! crept one cell per sweep (depths 114->108).
!
      SIG=0.0_LDP; V=5.0E3_LDP
      SIG(110:112)=-1.5_LDP
      SIG(113)=-0.99_LDP
      DO K=1,ND
        IF(K .LT. 110 .OR. K .GT. 113)SIG(K)=-0.5_LDP
      END DO
!
! A1: first build (no CORE) must equal pad(strict predicate).
!
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK)
      NMISM=0
      DO K=1,ND
        IF(MASK(K) .NEQV. ((K .GE. 109 .AND. K .LE. 113)))NMISM=NMISM+1
      END DO
      PRINT '(A,I6)','A1_NDIFF',NMISM
!
! A2: with CORE = strict candidacy {110,111,112}, one call must
! produce the padded mask {109..113} while CORE stays the
! unpadded core: fringe cell 113 is padding, not candidacy, so
! it must NOT be promoted (CORE(113)=F, COUNT(CORE)=3).
!
      CORE=.FALSE.; CORE(110:112)=.TRUE.
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK,CORE)
      NMISM=0
      DO K=1,ND
        IF(MASK(K) .NEQV. ((K .GE. 109 .AND. K .LE. 113)))NMISM=NMISM+1
      END DO
      PRINT '(A,I6)','A2_NDIFF',NMISM
      PRINT '(A,I6)','A2_NCORE',COUNT(CORE)
!
! A3: iterating with the persistent CORE must be a fixed point
! on the first re-check: the mask cannot grow because fringe
! cells re-qualify on the strict test alone.
!
      NIT=0
      NMISM=1
      DO WHILE(NMISM .GT. 0 .AND. NIT .LT. 50)
        MASKP=MASK
        CALL KN_COMP_MASK_V1(ND,SIG,V,MASK,CORE)
        NMISM=0
        DO K=1,ND
          IF(MASK(K) .NEQV. MASKP(K))NMISM=NMISM+1
        END DO
        NIT=NIT+1
      END DO
      PRINT '(A,I6)','A3_NIT',NIT
      PRINT '(A,I6)','A3_NMISM',NMISM
!
! A4: creep regression. Simulate the pre-fix feedback -- CORE
! overwritten with the PADDED mask after each call -- and count
! mask growth over 5 iterations. With V<COMP_V_HYST retention
! never fails, so the buggy pairing must keep growing; the
! production run crept 114->108 over 7 sweeps.
!
      CORE=.FALSE.; CORE(110:112)=.TRUE.
      NMEM0=0
      DO NIT=1,5
        CALL KN_COMP_MASK_V1(ND,SIG,V,MASK,CORE)
        IF(NIT .EQ. 1)NMEM0=COUNT(MASK)
        CORE=MASK
      END DO
      NMEM5=COUNT(MASK)
      PRINT '(A,I6)','A4_NMEM0',NMEM0
      PRINT '(A,I6)','A4_NMEM5',NMEM5
      PRINT '(A,I6)','A4_GROW',NMEM5-NMEM0
!
! Case B: backflow cell V(50)=-100 with sigma=0 is compressing on
! the strict test; slow cell V(60)=5E4 sits in the V hysteresis
! band (0 < V < 1e5) and stays required only while a member.
!
      SIG=0.0_LDP; V=1.0E9_LDP
      V(50)=-100.0_LDP
      V(60)=5.0E4_LDP
      V(70)=5.0E4_LDP
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK)
      NMISM=0
      DO K=1,ND
        IF(MASK(K) .NEQV. (K .GE. 49 .AND. K .LE. 51))NMISM=NMISM+1
      END DO
      PRINT '(A,I6)','B1_NDIFF',NMISM
!
! B2: CORE members at 50 (backflow) and 60 (V-band) pad to
! {49-51,59-61}; cell 70 has the same V but is not a member, so
! it must stay out -- hysteresis is one-sided.
!
      CORE=.FALSE.; CORE(50)=.TRUE.; CORE(60)=.TRUE.
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK,CORE)
      NMISM=0
      DO K=1,ND
        IF(MASK(K) .NEQV. (((K .GE. 49 .AND. K .LE. 51) .OR. &
     &      (K .GE. 59 .AND. K .LE. 61)) .AND. .NOT. &
     &      (K .GE. 69 .AND. K .LE. 71)))NMISM=NMISM+1
      END DO
      PRINT '(A,I6)','B2_NDIFF',NMISM
!
! Case C: no compression anywhere -> empty mask, stable.
!
      SIG=0.0_LDP; V=1.0E9_LDP
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK)
      NMISM=COUNT(MASK)
      PRINT '(A,I6)','C1_NMEM',NMISM
      CORE=.FALSE.
      CALL KN_COMP_MASK_V1(ND,SIG,V,MASK,CORE)
      NMISM=COUNT(MASK)
      PRINT '(A,I6)','C2_NMEM',NMISM
      PRINT '(A,I6)','C2_NCORE',COUNT(CORE)
!
      END
