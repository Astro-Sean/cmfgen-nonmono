!
! Subroutine to compute JBAR and update the variation matrix (BA) for lines treated using
! the solution Sobolev approximation. Routine is based on a section of code in CMFGEN_SUB.F
!
! Routine was tested and appears to work. This option is becoming obsolete in CMFGEN.
!
	SUBROUTINE SUB_SOB_LINE_V3(SECTION,POPS,CHIL,ETAL,NEG_OPACITY,
	1                    FL,CONT_FREQ,AMASS,
	1                    EDDINGTON,IMPURITY_CODE,VAR_SOB_JC,LST_ITERATION,
	1                    EW,CONT_INT,
	1                    NL,NUP,NT,ND,NC,NP,
	1                    NDEXT,NCEXT,NPEXT,
	1                    NLF,DIAG_INDX,NUM_BNDS)
	USE SET_KIND_MODULE
!
	USE ANG_QW_MOD
	USE CONTROL_VARIABLE_MOD
	USE CMF_SOB_MOD
	USE LINE_MOD
	USE LINE_VEC_MOD
	USE MOD_CMFGEN
	USE OPAC_MOD
	USE RADIATION_MOD
	USE STEQ_DATA_MOD
 	USE VAR_RAD_MOD
	IMPLICIT NONE
!
! Altered 19-May-2009 : AVE_ENERGY removed from call. Changed to V3
! Altered 24-Feb-2006 : Implmented option to scale line cooling rates (SCL_LINE_COOL_RATES)
! Cleaned 17-Dec-2004
!
	REAL(KIND=LDP) FL
	REAL(KIND=LDP) CONT_FREQ
	REAL(KIND=LDP) AMASS
	REAL(KIND=LDP) EW
	REAL(KIND=LDP) CONT_INT
!
	INTEGER NL
	INTEGER NUP
	INTEGER NT
	INTEGER ND,NC,NP
	INTEGER NDEXT,NCEXT,NPEXT
	INTEGER NLF
	INTEGER DIAG_INDX
	INTEGER NUM_BNDS
	LOGICAL EDDINGTON
	LOGICAL LST_ITERATION
	LOGICAL VAR_SOB_JC
	LOGICAL IMPURITY_CODE
	CHARACTER(LEN=*) SECTION
!
	REAL(KIND=LDP) POPS(NT,ND)
	REAL(KIND=LDP) CHIL(ND)
	REAL(KIND=LDP) ETAL(ND)
	LOGICAL NEG_OPACITY(ND)
!
! Constants for opacity etc.
!
	COMMON/CONSTANTS/ CHIBF,CHIFF,HDKT,TWOHCSQ
	COMMON/LINE/ OPLIN,EMLIN
	REAL(KIND=LDP) CHIBF,CHIFF,HDKT,TWOHCSQ
	REAL(KIND=LDP) OPLIN,EMLIN
!
! Local variables.
!
	REAL(KIND=LDP) VB(ND)
        REAL(KIND=LDP) SOB_SIGMA(ND),RATE_CHI,RATE_ETA
	REAL(KIND=LDP) VC(ND)
	REAL(KIND=LDP) T1,T2,T3,T4
	REAL(KIND=LDP) SRAT
	INTEGER I,J,K,L
	INTEGER L1,L2,U1,U2,IT
	INTEGER MNL,MNL_F
	INTEGER MNUP,MNUP_F
	INTEGER MNT
	INTEGER LS
	INTEGER JJ
	INTEGER ID
	INTEGER PHOT_ID
	INTEGER LUER,ERROR_LU
	INTEGER TX_OFFSET
	INTEGER FREQ_INDX
	INTEGER NM
	INTEGER NM_KI
	INTEGER MAX_SIM
	EXTERNAL ERROR_LU
!
	INTEGER GET_DIAG
	INTEGER BNDST
	INTEGER BNDEND
	INTEGER BND_TO_FULL
	LOGICAL LST_DEPTH_ONLY
	LOGICAL COMPUTE_LAM
	LOGICAL FULL_ES
	LOGICAL FIRST_FREQ
!
! This function takes a band-index and converts it the equivalent index
! in the full matrix. L=BND_TO_FULL(J,K) is equivalent to the statements:
!     IF(NUM_BNDS .EQ. ND)THEN L=J ELSE L=K+J-DIAG_INDX END IF
! The second indice is the equation depth.
!
	BND_TO_FULL(J,K)=(NUM_BNDS/ND)*(DIAG_INDX-K)+K+J-DIAG_INDX
!
! This function computes the index L on BA( , ,?,K) corresponding
! to the local depth variable (i.e that at K). It is equivalent
! to IF (NUM_BNDS .EQ. ND)THEN L=K ELSE L=DIAG END IF
!
	GET_DIAG(K)=(NUM_BNDS/ND)*(K-DIAG_INDX)+DIAG_INDX
!
! These two functions compute the start and end indices when updating
! VJ. eg. we do not wish to update VJ( ,1, ) if we are using the banded
! matrix since this refers to a variable beyond the outer atmosphere.
!
	BNDST(K)=MAX( (NUM_BNDS/ND)*(K-DIAG_INDX)+1+DIAG_INDX-K, 1 )
	BNDEND(K)=MIN( (NUM_BNDS/ND)*(K-DIAG_INDX)+ND+DIAG_INDX-K,NUM_BNDS )
!
!
	COMPUTE_LAM=.FALSE.
	FULL_ES=.TRUE.
	LUER=ERROR_LU()
	FIRST_FREQ=.FALSE.		!Only used if SECTION='CONTINUUM'
	FREQ_INDX=0                     !Not used although passed
	TX_OFFSET=0                     !Not used
	NM=-1
	NM_KI=-1
	MAX_SIM=-1
C
C Use the escape probability approximation for lines originating
C in all levels.
C
	  CALL TUNE(IONE,'SOBOLEV')
C
C Non-local RH78 rate correction array: zeroed every call so the
C residual subtraction below is exact zero when DO_NONLOC_SOB is off.
C
	  DRC_SIM=0.0_LDP
C
C DO_SOB_CLAMPED_LINES (diagnostic, default F): route the clamped
C SIGMA (infrastructure gradient, >= -0.999) into the line
C operators so the Sobolev rates share the velocity gradient the
C V13 continuum solve is built on.  Consistency probe for the
C sigma < -1 ex_maxch demand floor, not a physics option --
C compressed-zone Sobolev optical depths come out too thick.
C
	  IF(DO_NONMONO_SOB)THEN
            SOB_SIGMA=SIGMA_TRUE
            IF(DO_SOB_CLAMPED_LINES)SOB_SIGMA=SIGMA
	    CALL SOBJBAR_SIM_CORE(SOURCE,CHI,CHIL,ETAL,V,SOB_SIGMA,R,P,AQW,
	1                  JBAR,BETA,
	1                  ZNET_SIM,VB_SIM,VC_SIM,VB_2,VC_2,BETAC_SIM,
	1                  CHIL_MAT,ETAL_MAT,BB_COR,
	1                  FL,DIF,DBB,IC,THK_CONT,
	1                  NLF,NC,NP,ND,NUM_SIM_LINES,METHOD,L_TRUE)
	  ELSE
	    CALL SOBJBAR_SIM(SOURCE,CHI,CHIL,ETAL,V,SIGMA,R,P,AQW,
	1                  JBAR,BETA,
	1                  ZNET_SIM,VB_SIM,VC_SIM,VB_2,VC_2,BETAC_SIM,
	1                  CHIL_MAT,ETAL_MAT,BB_COR,
	1                  FL,DIF,DBB,IC,THK_CONT,
	1                  NLF,NC,NP,ND,NUM_SIM_LINES,METHOD)
	  END IF
C
C Non-local (Rybicki & Hummer 1978) coupling between distant Sobolev
C resonance points.  Returns the remote-resonance absorption rate in
C DRC_SIM, applied to the STEQ residual only: it is a lagged remote
C term with no local-population derivative, so it must not enter
C ZNET_SIM which the BA Jacobian differentiates.  Uses the unclamped
C SIGMA_TRUE so the resonance geometry sees the true velocity
C gradient.  Only active in the DO_NONMONO_SOB path.  Under
C DO_SOB_CLAMPED_LINES it uses clamped SIGMA like the rest of the
C line operators (same consistency probe, same thick-tau bias).
C
	  IF(DO_NONMONO_SOB .AND. DO_NONLOC_SOB)THEN
	    IF(DO_SOB_CLAMPED_LINES)THEN
	      CALL SOB_RH_COUPLE(DRC_SIM,ZNET_SIM,CHIL_MAT,
	1              ETAL_MAT,BB_COR,NEG_OPACITY,V,SIGMA,R,CHI,FL,ND,
	1              NUM_SIM_LINES,LUER)
	    ELSE
	      CALL SOB_RH_COUPLE(DRC_SIM,ZNET_SIM,CHIL_MAT,
	1              ETAL_MAT,BB_COR,NEG_OPACITY,V,SIGMA_TRUE,R,CHI,FL,
	1              ND,NUM_SIM_LINES,LUER)
	    END IF
	  END IF
	  CALL TUNE(ITWO,'SOBOLEV')
C
C Estimate the line EW using a Modified SObolev approximation.
C
	  IF(LST_ITERATION)THEN
C
C We use TA as a temporary vector which indicates the origin
C of the line emission. Not required in this code as used only
C for display purposes.
C DO_SOB_CLAMPED_LINES applies here too so the reported EW uses
C the same (test-biased) gradient as the rates.
C
	    IF(DO_NONMONO_SOB .AND. .NOT. DO_SOB_CLAMPED_LINES)THEN
	      CALL SOBEW(SOURCE,CHI,CHI_SCAT,CHIL,ETAL,
	1              V,SIGMA_TRUE,R,P,AQW,HQW,TA,EW,CONT_INT,
	1              FL,DIF,DBB,IC,THK_CONT,L_FALSE,NC,NP,ND,METHOD)
	    ELSE
	      CALL SOBEW(SOURCE,CHI,CHI_SCAT,CHIL,ETAL,
	1              V,SIGMA,R,P,AQW,HQW,TA,EW,CONT_INT,
	1              FL,DIF,DBB,IC,THK_CONT,L_FALSE,NC,NP,ND,METHOD)
	    END IF
C
	  END IF
C
C If the line opacity was negative, we set the variation of JBAR
C with CHIL to zero.
C
	  DO SIM_INDX=1,NUM_SIM_LINES
	    DO I=1,ND
	      IF(NEG_OPACITY(I))THEN
	        VB_SIM(I,SIM_INDX)=0.0_LDP
	        VB_2(I)=0.0_LDP
	      END IF
	    END DO
	  END DO
C
C Allow for the variation of the continuous radiation field.
C
	  IF(COMPUTE_BA .AND. VAR_SOB_JC .AND. .NOT.
	1                LAMBDA_ITERATION .AND. .NOT. IMPURITY_CODE)THEN
C
C	    INCLUDE 'VARCONT.INC'
            CALL DO_VAR_CONT(POPS,SECTION,EDDINGTON,
	1                  FL,CONT_FREQ,FREQ_INDX,FIRST_FREQ,TX_OFFSET,
	1                  ND,NC,NP,NUM_BNDS,DIAG_INDX,NT,NM,
	1                  NDEXT,NCEXT,NPEXT,MAX_SIM,NM_KI)
C
	    DO SIM_INDX=1,NUM_SIM_LINES
	      DO I=1,ND
	        BETAC_SIM(I,SIM_INDX)=BETAC_SIM(I,SIM_INDX)/RJ(I)
	      END DO
	    END DO
C
C Increment the large simultaneous perturbation matrix. Note that terms are
C
C EINA*POPS(NUP,L)*BETAC*VJ(J,K,L)
C
C        and
C
C ETAL(L)*BETAC(L)*VJ(J,K,L) but
C
C ETAL=FL*EINA(1)*EMLIN*POPS. Therefore use FL*EMLIN as constant.
C
	    CALL TUNE(IONE,'SOBCONTBA')
	    DO SIM_INDX=1,NUM_SIM_LINES
	      NL=SIM_NL(SIM_INDX)
	      NUP=SIM_NUP(SIM_INDX)
	      I=SIM_LINE_POINTER(SIM_INDX)
	      ID=VEC_ID(I)
	      MNL_F=VEC_MNL_F(I)
	      MNUP_F=VEC_MNUP_F(I)
	      MNL=ATM(ID)%F_TO_S_XzV(MNL_F)
	      MNUP=ATM(ID)%F_TO_S_XzV(MNUP_F)
!
	      T1=FL_SIM(SIM_INDX)*EMLIN
	      DO L=1,ND	  		  	!S.E. equation depth
	        T2=ETAL_MAT(L,SIM_INDX)*BETAC_SIM(L,SIM_INDX)
                IF(DO_NONMONO_SOB)T2=BETAC_SIM(L,SIM_INDX)
	        T3=1.0E-06_LDP*RJ(L)
	        DO K=BNDST(L),BNDEND(L)	 	!Variable depth.
	          LS=BND_TO_FULL(K,L)
!**********************************
!*********************************
   	          DO  J=1,SE(ID)%N_IV	    		!Variable
	            JJ=SE(ID)%LNK_TO_F(J)
!   	          DO  J=1,NT	    		!Variable
!	            IF( ABS(VJ(J,K,L)*POPS(J,LS)) .GE. T3 )THEN
	              T4=T2*VJ(JJ,K,L)
	              SE(ID)%BA(MNL,J,K,L) =SE(ID)%BA(MNL,J,K,L) - T4/T1
	              SE(ID)%BA(MNUP,J,K,L)=SE(ID)%BA(MNUP,J,K,L) + T4/T1
	              BA_T(JJ,K,L)=BA_T(JJ,K,L) + T4
!	            END IF
	          END DO
	        END DO
	      END DO
	    END DO
	    CALL TUNE(ITWO,'SOBCONTBA')
	  END IF			!BA Matrix computed (compute_ba).
C
C If we are doing a lambda iteration, we are assuming that JBAR is fixed.
C Thus, dZ/dCHIL and dZ/dETAL is given by the following.
C
        IF(DO_NONMONO_SOB .AND. LAMBDA_ITERATION)THEN
          VB_2=0.0_LDP
          VC_2=0.0_LDP
        END IF
	IF(COMPUTE_BA .AND. LAMBDA_ITERATION .AND.
     1      .NOT. DO_NONMONO_SOB)THEN
	  DO SIM_INDX=1,NUM_SIM_LINES
	    DO I=1,ND
C Guard against a transient non-physical iterate: ETAL_MAT is
C proportional to the upper-level population, so a zeroed or
C negative population during a Lambda correction would otherwise
C produce Inf/NaN or a wrong-sign derivative in the BA matrix.
	      IF(ETAL_MAT(I,SIM_INDX) .GT. 0.0_LDP)THEN
	        VB_SIM(I,SIM_INDX)=-JBAR(I)/ETAL_MAT(I,SIM_INDX)
	        VC_SIM(I,SIM_INDX)=JBAR(I)*CHIL_MAT(I,SIM_INDX)/
	1                 ETAL_MAT(I,SIM_INDX)/ETAL_MAT(I,SIM_INDX)
	      ELSE
	        VB_SIM(I,SIM_INDX)=0.0_LDP
	        VC_SIM(I,SIM_INDX)=0.0_LDP
	      END IF
C edited 24-Nov-2026: same hazard as the sign guard above, on the
C overflow path -- a positive ETAL_MAT pinned near the population
C floor (cold thin depths; FeIII on the Ni10 day-40 ejecta) makes
C 1/ETAL_MAT**2 overflow, and the resulting Inf/NaN entered the BA
C Jacobian as DGETRF failures at those depths. Zero the
C non-representable derivative; the floor population state itself
C is handled by the post-solve demand mask in SOLVEBA_V13.
	      IF(.NOT. (ABS(VB_SIM(I,SIM_INDX)) .LE. HUGE(1.0_LDP))
	1       .OR. .NOT. (ABS(VC_SIM(I,SIM_INDX)) .LE.
	2       HUGE(1.0_LDP)))THEN
	        VB_SIM(I,SIM_INDX)=0.0_LDP
	        VC_SIM(I,SIM_INDX)=0.0_LDP
	      END IF
	      IF(NEG_OPACITY(I))VB_SIM(I,SIM_INDX)=0.0_LDP
	    END DO
	  END DO
	  DO I=1,ND
	    VB_2(I)=0.0_LDP
	    VC_2(I)=0.0_LDP
	  END DO
	END IF
C
C Evaluate contribution to statistical equilibrium equation, and
C and increment variation matrices.
C
	DO SIM_INDX=1,NUM_SIM_LINES
	  T1=FL_SIM(SIM_INDX)*EMLIN
	  NUP=SIM_NUP(SIM_INDX)
	  NL=SIM_NL(SIM_INDX)
	  I=SIM_LINE_POINTER(SIM_INDX)
	  ID=VEC_ID(I)
	  MNL_F=VEC_MNL_F(I);     MNL=ATM(ID)%F_TO_S_XzV(MNL_F)
	  MNUP_F=VEC_MNUP_F(I);   MNUP=ATM(ID)%F_TO_S_XzV(MNUP_F)
	  IF(SCL_LINE_COOL_RATES)THEN
              T3=(AVE_ENERGY(NL)-AVE_ENERGY(NUP))/FL_SIM(SIM_INDX)
              IF(ABS(T3-1.0_LDP) .GT. SCL_LINE_HT_FAC)T3=1.0_LDP
            ELSE
              T3=1.0_LDP
	  END IF
          DO K=1,ND
            IF(DO_NONMONO_SOB)THEN
              T2=ZNET_SIM(K,SIM_INDX)-DRC_SIM(K,SIM_INDX)
            ELSE
	    T2=ETAL_MAT(K,SIM_INDX)*ZNET_SIM(K,SIM_INDX)
	1       -DRC_SIM(K,SIM_INDX)
            END IF
	    SE(ID)%STEQ(MNUP,K)=SE(ID)%STEQ(MNUP,K) - T2/T1
	    SE(ID)%STEQ(MNL,K) =SE(ID)%STEQ(MNL,K) + T2/T1
	    STEQ_T(K)=STEQ_T(K) - T2*T3
	  END DO
	END DO
C
C NB: We now include the temperature variation of L_STAR_RATIO and U_STAR_RATIO
C     in the variation of the net rate.
C
C Definitions:
C            RATE_FAC : Factor which multiplies the net rate to form the total
C                       rate from the upper level.
C            SRAT:      Ratio of total source function to individual source
C                       function corrected for any difference in frequency.
C            SIM_INDX   is used to refer to the transition of interest.
C            K          Depth index
C            J          Line opacity/emissivity identifier
C
	IF(COMPUTE_BA)THEN
	  DO SIM_INDX=1,NUM_SIM_LINES
	    NL=SIM_NL(SIM_INDX)
	    NUP=SIM_NUP(SIM_INDX)
	    I=SIM_LINE_POINTER(SIM_INDX)
	    ID=VEC_ID(I)
	    MNL_F=VEC_MNL_F(I)
	    MNUP_F=VEC_MNUP_F(I)
	    MNL=ATM(ID)%F_TO_S_XzV(MNL_F)
	    MNUP=ATM(ID)%F_TO_S_XzV(MNUP_F)
	    IT=SE(ID)%N_IV
!
	    T4=FL_SIM(SIM_INDX)*EMLIN
	    DO K=1,ND
	      L=GET_DIAG(K)
C Same domain guard for the source-function ratio: only a zero
C denominator is singular; negative CHIL (inverted populations) is a
C physical input upstream evaluated, so test .NE. rather than .GT.
	      IF(ETAL_MAT(K,SIM_INDX) .NE. 0.0_LDP .AND.
	1         BB_COR(K,SIM_INDX) .NE. 0.0_LDP .AND.
	2         CHIL(K) .NE. 0.0_LDP)THEN
	        SRAT=(ETAL(K)/ETAL_MAT(K,SIM_INDX)/BB_COR(K,SIM_INDX))*
	1          (CHIL_MAT(K,SIM_INDX)/CHIL(K))
	      ELSE
	        SRAT=0.0_LDP
	      END IF
C edited 24-Nov-2026: same overflow hazard -- ETAL(K)/ETAL_MAT is
C unrepresentable when ETAL_MAT is pinned near the population
C floor, and a non-finite SRAT injects Inf/NaN into the cross-line
C derivative. Zero it as in the VB_SIM/VC_SIM guard above.
	      IF(.NOT. (ABS(SRAT) .LE. HUGE(1.0_LDP)))SRAT=0.0_LDP
	      RATE_FAC=EINA(SIM_INDX)*POPS(NUP,K)*U_STAR_RATIO(K,SIM_INDX)
	      DO J=1,NUM_SIM_LINES
	        OPAC_FAC=OSCIL(J)*OPLIN
	        STIM_FAC=-GLDGU(J)*OPAC_FAC
	        EMIS_FAC=EINA(J)*FL_SIM(J)*EMLIN
	        L1=SIM_NL(J);    L2=SE(ID)%LNK_TO_IV(L1)
	        U1=SIM_NUP(J);   U2=SE(ID)%LNK_TO_IV(U1)
!
	        IF(L2 .NE. 0 .AND. U2 .NE. 0)THEN
                  IF(DO_NONMONO_SOB)THEN
                    RATE_CHI=-CHIL_MAT(K,SIM_INDX)*VB_2(K)/
     1                BB_COR(K,SIM_INDX)
                    RATE_ETA=-CHIL_MAT(K,SIM_INDX)*VC_2(K)*
     1                BB_COR(K,J)/BB_COR(K,SIM_INDX)
                    IF(J .EQ. SIM_INDX)THEN
                      RATE_CHI=RATE_CHI-JBAR(K)/BB_COR(K,SIM_INDX)
                      RATE_ETA=RATE_ETA+1.0_LDP
                    END IF
                    IF(NEG_OPACITY(K))RATE_CHI=0.0_LDP
                    dRATE_dUP=(STIM_FAC*RATE_CHI+EMIS_FAC*RATE_ETA)*
     1                U_STAR_RATIO(K,J)/T4
                    dRATE_dLOW=OPAC_FAC*RATE_CHI*L_STAR_RATIO(K,J)/T4
                    dRATE_dT=(OPAC_FAC*POPS(L1,K)*dL_RAT_dT(K,J)*
     1                RATE_CHI+POPS(U1,K)*dU_RAT_dT(K,J)*
     2                (STIM_FAC*RATE_CHI+EMIS_FAC*RATE_ETA))/T4
                  ELSE
	          IF(J .EQ. SIM_INDX)THEN
C Use the expanded form: RATE_FAC*ZNET/POPS(NUP) is algebraically
C identical but evaluates to 0*Inf=NaN when POPS(NUP)=0.
	            dRATE_dUP=EINA(SIM_INDX)*U_STAR_RATIO(K,SIM_INDX)*
	1                 ZNET_SIM(K,SIM_INDX) +
	2                 RATE_FAC*U_STAR_RATIO(K,J)*
	3                (STIM_FAC*VB_SIM(K,J)+EMIS_FAC*VC_SIM(K,J))
	            dRATE_dLOW=RATE_FAC*OPAC_FAC*VB_SIM(K,J)*
	1                 L_STAR_RATIO(K,J)
C Same hazard: keep the ZNET term outside RATE_FAC so a zero
C U_STAR_RATIO cannot produce 0*Inf.
	            dRATE_dT=RATE_FAC*
	1              (  OPAC_FAC*POPS(NL,K)*VB_SIM(K,J)*dL_RAT_dT(K,J)+
	1                  POPS(NUP,K)*dU_RAT_dT(K,J)*(
	1                    EMIS_FAC*VC_SIM(K,J)+
	1                        STIM_FAC*VB_SIM(K,J) ) ) +
	2                 EINA(SIM_INDX)*POPS(NUP,K)*
	3                 ZNET_SIM(K,SIM_INDX)*dU_RAT_dT(K,J)
	          ELSE
	            dRATE_dUP=RATE_FAC*SRAT*U_STAR_RATIO(K,J)*
	1                     ( STIM_FAC*VB_2(K)+EMIS_FAC*VC_2(K)*BB_COR(K,J) )
	            dRATE_dLOW=RATE_FAC*OPAC_FAC*VB_2(K)*SRAT*L_STAR_RATIO(K,J)
	            dRATE_dT=RATE_FAC*SRAT*
	1               ( OPAC_FAC*POPS(SIM_NL(J),K)*VB_2(K)*dL_RAT_dT(K,J)+
	1                 POPS(SIM_NUP(J),K)*dU_RAT_dT(K,J)*(
	1                 EMIS_FAC*VC_2(K)*BB_COR(K,J)+STIM_FAC*VB_2(K)) )
	          END IF
                  END IF
!
	          SE(ID)%BA(MNUP,U2,L,K) = SE(ID)%BA(MNUP,U2,L,K)  - dRATE_dUP
	          SE(ID)%BA(MNUP,L2,L,K) = SE(ID)%BA(MNUP,L2,L,K) - dRATE_dLOW
	          SE(ID)%BA(MNUP,IT,L,K) = SE(ID)%BA(MNUP,IT,L,K) - dRATE_dT
	          SE(ID)%BA(MNL,U2,L,K ) = SE(ID)%BA(MNL,U2,L,K)  + dRATE_dUP
	          SE(ID)%BA(MNL,L2,L,K)  = SE(ID)%BA(MNL,L2,L,K)  + dRATE_dLOW
	          SE(ID)%BA(MNL,IT,L,K)  = SE(ID)%BA(MNL,IT,L,K)  + dRATE_dT
	          BA_T(SIM_NL(J),L,K) =BA_T(SIM_NL(J),L,K) - T4*dRATE_dLOW
	          BA_T(SIM_NUP(J),L,K)=BA_T(SIM_NUP(J),L,K) - T4*dRATE_dUP
	          BA_T(NT,L,K)=BA_T(NT,L,K) - T4*dRATE_dT
	       END IF
	      END DO
	    END DO
	  END DO
	END IF
!
	RETURN
	END
