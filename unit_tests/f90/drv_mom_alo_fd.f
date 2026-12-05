! Finite-difference verification of the MOM tridiagonal approximate
! Lambda store in MOM_J_CMF_NONMONO_V1 (plane/mom_j_cmf_nonmono_v1.f).
!
! The store claims, for the tridiagonal system T*x=b (x=R^2*J):
!   MOM_ALO_DETA(K)   = (T^-1)_{KK}   * DTAUONQ(K)/CHI(K)
!   MOM_ALO_DETA_M(K) = (T^-1)_{K,K-1} * db_{K-1}/dETA / R^2(K)
!   MOM_ALO_DETA_P(K) = (T^-1)_{K,K+1} * db_{K+1}/dETA / R^2(K)
!   MOM_ALO_DCHI*(K)  = -SOURCE(col) * MOM_ALO_DETA*(K)
! with db_L/dETA = DTAUONQ(L)*R^2(L)/CHI(L) on interior columns,
! -R^2(1)/CHI(1) on the OUT_BC_TYPE>1 negated boundary row, and zero
! on pure-closure boundary rows.
!
! ETA perturbations touch only the local source, so
!   (J(ETA*(1+eps)) - J(base)) / (eps*ETA(L))
! converges to the stored column entries as eps -> 0.  CHI also
! enters chi_hat/DTAU and therefore the matrix itself; the
! source-only part the ALO stores is recovered by differencing the
! CHI-only solve against the CHI+ETA simultaneous solve (SOURCE held
! fixed to first order):
!   (J(CHI*(1+eps)) - J(CHI,ETA both *(1+eps))) / (eps*CHI(L)).
!
! Atmosphere identical to drv_mom_solve mode comp1 (compression band
! SIGT(10:13)=-4 at ND=24): one warm sweep over all NCF frequencies
! populates the lagged J_NEXT stores, then four solves run at
! FIDX=1 with INIT=NEW_FREQ=FALSE and J_NEXT_FRQ restored between
! calls, so only the perturbed input differs.
!
! Usage: drv_mom_alo_fd <outbc> <inbm> <eps_rel> [lp1 lp2 ...]
!   outbc : 1 (Eddington closure) or 2 (negated interior row)
!   inbm  : diff | zfx | pnt | schu
!   eps_rel : relative perturbation (default 1E-4)
!   lp    : perturbation depths (default 4 8 11 16 20); out-of-range
!           entries are skipped.
!
! Output rows, one per solved (LP,K) pair with |K-LP|<=1:
!   LP=<i> K=<k> FDETA=<fd>  ALOETA=<stored>  FDCHI=<fd>  ALOCHI=<st>
! plus QUAR=<mask> for cells the solve quarantined and TRI_VALID.
!
      PROGRAM DRV_MOM_ALO_FD
      USE SET_KIND_MODULE
      USE MOD_MOM_J_NONMONO_V1
      USE MOD_RAY_MOM_STORE
      USE CONTROL_VARIABLE_MOD, ONLY: CONV_DIAG_LVL
      IMPLICIT NONE
!
      INTEGER ND,NCF
      PARAMETER (ND=24,NCF=8)
      INTEGER I,L,IOS,NIT,OUTBC,FIDX,LP,K
      REAL(KIND=LDP) R(ND),V(ND),SIG(ND),SIGT(ND)
      REAL(KIND=LDP) CHI(ND),ETA(ND),ESEC(ND),VDOP(ND),CHI_L(ND)
      REAL(KIND=LDP) ETA_L(ND)
      REAL(KIND=LDP) JNU(ND),RSQH(ND)
      REAL(KIND=LDP) FREQ,DLN,DLNC,S0
      REAL(KIND=LDP) EPS,EPSA
      REAL(KIND=LDP) ALB
      REAL(KIND=LDP) VDOP_FRAC,DBB,IC,IBSTAB,FJ,HF,GF
      REAL(KIND=LDP) FRQ(NCF),NU_NXT
      CHARACTER(LEN=32) INBM,CARG
      CHARACTER(LEN=6) NTYP6,METH,HCHK6
      CHARACTER(LEN=12) INBM6
      LOGICAL COHR,INIT,NEW_FREQ
      INTEGER NLP,LPL(16)
      REAL(KIND=LDP), ALLOCATABLE :: JNB(:),JNP(:),JNC(:),JNM(:)
      REAL(KIND=LDP), ALLOCATABLE :: JD_B(:),JC_B(:)
      REAL(KIND=LDP), ALLOCATABLE :: JD_M(:),JC_M(:)
      REAL(KIND=LDP), ALLOCATABLE :: JD_P(:),JC_P(:)
      REAL(KIND=LDP), ALLOCATABLE :: JNX(:,:),HNX(:,:)
      REAL(KIND=LDP), ALLOCATABLE :: JPRV(:),HPRV(:)
      REAL(KIND=LDP) FDV,ALV
!
      CALL GETARG(1,CARG); READ(CARG,*)OUTBC
      CALL GETARG(2,INBM)
      EPS=1.0E-4_LDP
      CALL GETARG(3,CARG)
      IF(LEN_TRIM(CARG) .GT. 0)READ(CARG,*)EPS
!
      NLP=0
      LPL=(/4,8,11,16,20,0,0,0,0,0,0,0,0,0,0,0/)
      DO I=1,12
        CALL GETARG(3+I,CARG)
        IF(LEN_TRIM(CARG) .EQ. 0)EXIT
!
! 'noepslim': switches the MOM_EPS_LIM donor-cell cap off. The cap
! reads XM_NM (which carries the local source), so a bound cap
! couples a column's ETA into the donor and recipient rows' RHS
! beyond the DTAUONQ*SOURCE*R^2 piece the store claims. The clean
! operator check runs with it off; the production run reports the
! cap regime's extra response.
!
        IF(CARG .EQ. 'noepslim')THEN
          MOM_EPS_LIM=.FALSE.
          CYCLE
        END IF
        READ(CARG,*,ERR=88)L
        NLP=NLP+1
        LPL(NLP)=L
      END DO
      GOTO 89
88    CONTINUE
      WRITE(*,'(A)')'RESULT bad_lp_arg=1'
      GOTO 999
89    CONTINUE
      IF(NLP .EQ. 0)NLP=5
      WRITE(*,'(A,L2)')'EPS_LIM=',MOM_EPS_LIM
!
      NTYP6='N_ON_J'
      INBM6='DIFFUSION'
      IF(INBM .EQ. 'zfx')INBM6='ZERO_FLUX'
      IF(INBM .EQ. 'pnt')INBM6='PNT_SRCE'
      IF(INBM .EQ. 'schu')INBM6='SCHUSTER'
      HCHK6='NONE'
      METH='LOGMON'
      COHR=.TRUE.
      VDOP_FRAC=1.0_LDP
      DBB=1.0E-3_LDP
      IC=2.0E-4_LDP
      IBSTAB=0.5_LDP
      DLN=5.0E-2_LDP
      ALB=0.6_LDP
!
! Model R grid: log-spaced, R(1) outer.
!
      DO I=1,ND
        R(I)=4.0_LDP*(1.0_LDP/4.0_LDP)**(DBLE(I-1)/DBLE(ND-1))
      END DO
!
! comp1 geometry: compression band SIGT(10:13)=-4.
!
      SIGT=0.0_LDP
      SIGT(10:13)=-4.0_LDP
      V(1)=4.0E3_LDP
      DO I=1,ND-1
        V(I+1)=V(I)*EXP((1.0_LDP+
     1   0.5_LDP*(SIGT(I)+SIGT(I+1)))*LOG(R(I+1)/R(I)))
      END DO
      SIG(1:ND)=MAX(SIGT(1:ND),-0.999_LDP)
!
      S0=1.0E-4_LDP
      DO I=1,ND
        CHI(I)=2.0_LDP*(R(1)/R(I))**1.5_LDP
        ETA(I)=CHI(I)*S0*(1.0_LDP+0.2_LDP*(R(1)-R(I))/R(1))
        ESEC(I)=ALB*CHI(I)
        VDOP(I)=50.0_LDP
      END DO
!
      FRQ(1)=1.0E15_LDP
      DO L=2,NCF
        FRQ(L)=FRQ(L-1)*EXP(-DLN)
      END DO
!
! Seed MOD_RAY_MOM_STORE on the model grid (ND_STORE=ND -> identity
! interpolation branch in GET_MOMS_NON_REL).
!
      FJ=1.0_LDP/3.0_LDP
      HF=0.30_LDP
      GF=0.5_LDP
      ND_STORE=ND
      ALLOCATE(R_STORE(ND),RMID_STORE(ND),EXT_RMID_STORE(ND+2),
     1 JNU_STORE(ND),HNU_STORE(ND),NNU_STORE(ND),KNU_STORE(ND),
     2 GAM_REL_STORE(ND),STAT=IOS)
      IF(IOS .NE. 0)GOTO 999
      R_STORE(1:ND)=R(1:ND)
      DO I=1,ND-1
        RMID_STORE(I)=0.5_LDP*(R(I)+R(I+1))
      END DO
      RMID_STORE(ND)=0.9_LDP*R(ND)
      DO I=1,ND
        JNU_STORE(I)=S0*(R(1)/R(I))**1.2_LDP
        KNU_STORE(I)=FJ*JNU_STORE(I)
      END DO
      DO I=1,ND
        JNU_STORE(I)=JNU_STORE(I)*(R(I)/R(1))**0.2_LDP
        HNU_STORE(I)=HF*JNU_STORE(I)
        NNU_STORE(I)=GF*HNU_STORE(I)
      END DO
      GAM_REL_STORE=0.0_LDP
      EXT_RMID_STORE(1)=R(1)+0.1_LDP
      EXT_RMID_STORE(2:ND+1)=RMID_STORE(1:ND)
      EXT_RMID_STORE(ND+2)=0.8_LDP*R(ND)
      HN_DEF_ON_NODES=.FALSE.
!
      HNU_AT_OB=HNU_STORE(1)
      NNU_AT_OB=NNU_STORE(1)
      HNU_AT_IB=HF*JNU_STORE(ND)
      NNU_AT_IB=GF*HNU_AT_IB
      HBC=HNU_AT_OB/JNU_STORE(1)
      NBC=NNU_AT_OB/JNU_STORE(1)
      IN_HBC=0.4_LDP
      JPLUS_IB=JNU_STORE(ND)*0.9_LDP
      JMIN_IB=JNU_STORE(ND)*0.1_LDP
!
      MOM_FREQ_MATCH=.TRUE.
      CONV_DIAG_LVL=0
!
      ALLOCATE(JNB(ND),JNP(ND),JNC(ND),JNM(ND))
      ALLOCATE(JD_B(ND),JC_B(ND),JD_M(ND),JC_M(ND),JD_P(ND),JC_P(ND))
      ALLOCATE(JNX(ND,NCF),HNX(ND,NCF),JPRV(ND),HPRV(ND))
!
! Warm sweep: one pass over all frequencies populates the lagged
! J_NEXT_FRQ stores the protocol solves read through JUP_NM /
! RSQJNU_PREV. INIT only on the first call.
!
      DO L=1,NCF
        FREQ=FRQ(L)
        FIDX=L
        IF(L .LT. NCF)THEN
          NU_NXT=FRQ(L+1)
        ELSE
          NU_NXT=-1.0_LDP
        END IF
        CALL SET_MOM_NU_NEXT(NU_NXT)
        INIT=(L .EQ. 1)
        NEW_FREQ=.TRUE.
        CHI_L(1:ND)=CHI(1:ND)
        ETA_L(1:ND)=ETA(1:ND)
        CALL MOM_J_CMF_NONMONO_V1(ETA_L,CHI_L,ESEC,
     1       V,SIG,SIGT,R,
     2       JNU,RSQH,
     3       VDOP,VDOP_FRAC,
     4       FREQ,DLN,
     5       INBM6,DBB,IC,IBSTAB,
     6       NTYP6,HCHK6,METH,COHR,OUTBC,
     7       INIT,NEW_FREQ,0,1,ND,FIDX,NCF)
      END DO
!
      WRITE(*,'(A)')'GRID ND=24 NCF=8 mode=fd'
      WRITE(*,'(A,L2,A,L2)')'ALO_VALID=',MOM_ALO_VALID,
     1  ' TRI_VALID=',MOM_ALO_TRI_VALID
      IF(ALLOCATED(MOM_CELL_QUAR))
     1  WRITE(*,'(A,30L2)')'QUAR=',MOM_CELL_QUAR
!
! Protocol at FIDX=1. The ALO differentiates holding every lagged
! field fixed, so each protocol call must see the same lagged
! state. RSQJNU_NM/RSQHNU_NM carry the PREVIOUS call's R^2*J/R^2*H
! into RSQ*_PREV at the top of the next call (expanding rows read
! it through PSIPREV*RSQJNU_PREV with no frequency guard), and
! J_NEXT_FRQ/H_NEXT_FRQ feed JUP_NM/HUP_NM at compressing rows.
! All four are snapshotted after the warm sweep and restored before
! every protocol call -- including the base solve, whose own write
! would otherwise leak into the perturbed solves.
!
      FIDX=1
      FREQ=FRQ(1)
      NU_NXT=FRQ(2)
      CALL SET_MOM_NU_NEXT(NU_NXT)
      JNX(1:ND,1:NCF)=J_NEXT_FRQ(1:ND,1:NCF)
      HNX(1:ND,1:NCF)=H_NEXT_FRQ(1:ND,1:NCF)
      JPRV(1:ND)=RSQJNU_NM(1:ND)
      HPRV(1:ND)=RSQHNU_NM(1:ND)
!
      DO L=1,NLP
        LP=LPL(L)
        IF(LP .LT. 1 .OR. LP .GT. ND)CYCLE
!
!       Base solve.
!
        CHI_L(1:ND)=CHI(1:ND)
        ETA_L(1:ND)=ETA(1:ND)
        RSQJNU_NM(1:ND)=JPRV(1:ND)
        RSQHNU_NM(1:ND)=HPRV(1:ND)
        J_NEXT_FRQ(1:ND,1:NCF)=JNX(1:ND,1:NCF)
        H_NEXT_FRQ(1:ND,1:NCF)=HNX(1:ND,1:NCF)
        CALL MOM_J_CMF_NONMONO_V1(ETA_L,CHI_L,ESEC,
     1       V,SIG,SIGT,R,
     2       JNU,RSQH,
     3       VDOP,VDOP_FRAC,
     4       FREQ,DLN,
     5       INBM6,DBB,IC,IBSTAB,
     6       NTYP6,HCHK6,METH,COHR,OUTBC,
     7       .FALSE.,.FALSE.,0,1,ND,FIDX,NCF)
        JNB(1:ND)=JNU(1:ND)
        IF(ALLOCATED(MOM_CELL_QUAR))
     1    WRITE(*,'(A,I3,A,30L2)')'LP=',LP,' QUAR=',MOM_CELL_QUAR
!
!       Operator dump for offline verification: the solved matrix
!       and RHS at the base call, plus ND_NM/J_INDX for grid checks.
!
        WRITE(*,'(A,I4,A,I4)')'NDSM=',ND,' NDNM=',ND_NM
        DO K=1,ND
          WRITE(*,'(A,I3,A,I4)')'JIDX ',K,' ->',J_INDX_NM(K)
        END DO
        DO K=1,ND_NM
          WRITE(*,'(A,A1,I3,8ES16.8)')'MAT ','B',K,TA_NM(K),
     1      TB_NM(K),TC_NM(K),XM_NM(K),DTAUONQ_NM(K),CHI_NM(K),
     2      ETA_NM(K),R_NM(K)
        END DO
        DO K=1,ND_NM
          WRITE(*,'(A,A1,I3,ES16.8)')'XSLV ','B',K,RSQJNU_NM(K)
        END DO
!
!       Capture the stored band before the perturbed solves overwrite it.
!
        JD_B(1:ND)=MOM_ALO_DETA(1:ND)
        JC_B(1:ND)=MOM_ALO_DCHI(1:ND)
        JD_M(1:ND)=MOM_ALO_DETA_M(1:ND)
        JC_M(1:ND)=MOM_ALO_DCHI_M(1:ND)
        JD_P(1:ND)=MOM_ALO_DETA_P(1:ND)
        JC_P(1:ND)=MOM_ALO_DCHI_P(1:ND)
!
!       ETA-only perturbation: pure local-source response.
!
        ETA_L(1:ND)=ETA(1:ND)
        ETA_L(LP)=ETA(LP)*(1.0_LDP+EPS)
        RSQJNU_NM(1:ND)=JPRV(1:ND)
        RSQHNU_NM(1:ND)=HPRV(1:ND)
        J_NEXT_FRQ(1:ND,1:NCF)=JNX(1:ND,1:NCF)
        H_NEXT_FRQ(1:ND,1:NCF)=HNX(1:ND,1:NCF)
        CALL MOM_J_CMF_NONMONO_V1(ETA_L,CHI_L,ESEC,
     1       V,SIG,SIGT,R,
     2       JNU,RSQH,
     3       VDOP,VDOP_FRAC,
     4       FREQ,DLN,
     5       INBM6,DBB,IC,IBSTAB,
     6       NTYP6,HCHK6,METH,COHR,OUTBC,
     7       .FALSE.,.FALSE.,0,1,ND,FIDX,NCF)
        JNP(1:ND)=JNU(1:ND)
        DO K=1,ND_NM
          WRITE(*,'(A,A1,I3,2ES16.8)')'MAT ','E',K,ETA_NM(K),
     1      RSQJNU_NM(K)
        END DO
!
!       CHI-only perturbation: matrix + source response.
!
        ETA_L(1:ND)=ETA(1:ND)
        CHI_L(1:ND)=CHI(1:ND)
        CHI_L(LP)=CHI(LP)*(1.0_LDP+EPS)
        RSQJNU_NM(1:ND)=JPRV(1:ND)
        RSQHNU_NM(1:ND)=HPRV(1:ND)
        J_NEXT_FRQ(1:ND,1:NCF)=JNX(1:ND,1:NCF)
        H_NEXT_FRQ(1:ND,1:NCF)=HNX(1:ND,1:NCF)
        CALL MOM_J_CMF_NONMONO_V1(ETA_L,CHI_L,ESEC,
     1       V,SIG,SIGT,R,
     2       JNU,RSQH,
     3       VDOP,VDOP_FRAC,
     4       FREQ,DLN,
     5       INBM6,DBB,IC,IBSTAB,
     6       NTYP6,HCHK6,METH,COHR,OUTBC,
     7       .FALSE.,.FALSE.,0,1,ND,FIDX,NCF)
        JNC(1:ND)=JNU(1:ND)
!
!       CHI+ETA together at equal relative size: SOURCE=ETA/CHI fixed
!       to first order -> matrix-only response.
!
        ETA_L(1:ND)=ETA(1:ND)
        ETA_L(LP)=ETA(LP)*(1.0_LDP+EPS)
        RSQJNU_NM(1:ND)=JPRV(1:ND)
        RSQHNU_NM(1:ND)=HPRV(1:ND)
        J_NEXT_FRQ(1:ND,1:NCF)=JNX(1:ND,1:NCF)
        H_NEXT_FRQ(1:ND,1:NCF)=HNX(1:ND,1:NCF)
        CALL MOM_J_CMF_NONMONO_V1(ETA_L,CHI_L,ESEC,
     1       V,SIG,SIGT,R,
     2       JNU,RSQH,
     3       VDOP,VDOP_FRAC,
     4       FREQ,DLN,
     5       INBM6,DBB,IC,IBSTAB,
     6       NTYP6,HCHK6,METH,COHR,OUTBC,
     7       .FALSE.,.FALSE.,0,1,ND,FIDX,NCF)
        JNM(1:ND)=JNU(1:ND)
!
!       Report the band around LP.
!
        DO K=MAX(1,LP-1),MIN(ND,LP+1)
          IF(K .EQ. LP-1)ALV=JD_P(K)
          IF(K .EQ. LP)ALV=JD_B(K)
          IF(K .EQ. LP+1)ALV=JD_M(K)
          EPSA=EPS*ETA(LP)
          FDV=(JNP(K)-JNB(K))/EPSA
          WRITE(*,'(A,I3,A,I3,2(A,ES16.8))')
     1      'LP=',LP,' K=',K,' FDETA=',FDV,' ALOETA=',ALV
          IF(K .EQ. LP-1)ALV=JC_P(K)
          IF(K .EQ. LP)ALV=JC_B(K)
          IF(K .EQ. LP+1)ALV=JC_M(K)
          EPSA=EPS*CHI(LP)
          FDV=(JNC(K)-JNM(K))/EPSA
          WRITE(*,'(A,I3,A,I3,2(A,ES16.8))')
     1      'LP=',LP,' K=',K,' FDCHI=',FDV,' ALOCHI=',ALV
        END DO
      END DO
!
      WRITE(*,'(A,I8)')'EPS_CAP=',MOM_EPS_CAP
      WRITE(*,'(A)')'DONE_'
      STOP
999   CONTINUE
      WRITE(*,'(A)')'RESULT alloc_fail=1'
      END
