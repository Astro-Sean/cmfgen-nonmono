!
! Subroutine to solve a "Block-Banded" system of simultaneous equations
!                 BA. X. = STEQ
! The solution X is returned in STEQ. BA is corrupted.
!
! The "BANDED" matrix can either be 'Diagonal' or 'Tridiagonal'
!
! Routine is currently designed to operate on the SMALL variation matrix
! which is of dimension N.NIV.NUM_BNDS.ND where NUM_BNDS refers to the number
! of bands.
!
! A integer matrix, LNK_IV_TO_F indicates how BA is expanded into BA_BIG,
! which has dimension N,N,NUM_BNDS,ND.
!
! This routine was desined specifically to handle BA_SM, while conserving
! memory.
!
	SUBROUTINE CMF_BLKBAND_V3(STEQ,POPS,SOL_TYPE,FLAG,
	1                           DIAG_INDX,N,NION,NUM_BNDS,ND,
	1                           BA_COMPUTED,WR_BA_INV,WR_PRT_INV)
	USE SET_KIND_MODULE
	USE CONTROL_VARIABLE_MOD, ONLY: POP_AUDIT,BA_DEM_PFLOOR,POP_MASK_FLOOR,
	1     BA_SYM_PIN
	IMPLICIT NONE
!
! Altered 19-Oct-2026 : TRI failures now degrade like the DIAG path: a
!                         factor-recall failure falls through to the compute
!                         path, and a compute failure retries the call with
!                         the diagonal blocks only (edited).
! Altered 01-Mar-2023: Removed superfulous IFAIL variable from calls to MAT5PEN.
! Altered 15-Nov-2021: Changed RUB to matrix to avoid scale/matrix conflicts in calls.
! Altered 28-Jan-2001: Based on CMF_BLKBAND_V2
!                      BA_COMPUTED and WR_BA_INV included in call.
!                      Routine will write out INVERSE of BA matrix if requested.
!                      Routine will also run on LINUX system with limited memory.
! Created 23-Mar-2001: Based on BLKBAND (See BLKBAND for earlier alterations.
!
! 
! The description here is from BLKBAND, which also allowed for a PENTDIAGONAL
! matrix. FOr simplicity,w e retained the smae notation.
!
! Let A[k], B[k], C[k], D[k], and E[k] be the sub-matrices (dimension N*N) of
! the large Block-Pentadiagonal matrix. Then
!                               A[k]=BA(,DI-2,K)
!                               B[k]=BA(,DI-1,K)
!                               C[k]=BA(,DI,K)
!                               D[k]=BA(,DI+1,K)
!                               E[k]=BA(,DI+2,K)
!
! where DI=K if ND=NUM_BNDS, else DI=DIAG_INDX.
!
! Likewise we have L[k] =STEQ(K)
!
! Elimination defined by:
!                  phi[1]= C^{-1) . L[1]
!                  alpha[1]= C^{-1) . D[1]
!                  gamma[1]= C^{-1) . E[1]
!                  SOL[1] = phi[1] - alpha[1].SOL[2] - gamma[1].SOL[3]
! Then
!                  m[k]=C[k]-B[k].alpha[k-1] - A[k].(gamma[k-2]
!                                            - alpha[k-2].alpha[k-1] )
!                  phi[k]=m[k]^{-1}(L[k] - B[k].phi[k-1]- A[k].(phi[k-2]
!                                            - alpha[k-2].phi(k-1) )
!                  alpha[k]=m[k]^{-1}(D[k]-B[k].gamma[k-1] +
!                                            + A[k].alpha[k-2].gamma[k-1]
!                  gamma[k]=m[k]^{-1} . E[k]
! with
!                  SOL[k]= phi[k] - alpha[k]. SOL[k+1] - gamma[k].SOL[k+2]
!
! Note that for k=2, we take A[k]==0.
!           for k=ND-1, we hace E[ND-1]==0 and hence gamma[ND-1]==0
!           for k=ND, we have D[ND]=E[ND]=0 and hence alpha[ND]=gamma[ND]==0.
! Thus
!                  m[ND]=C[ND]-B[ND].alpha[ND-1] - A[ND].(gamma[ND-2]
!                                            - alpha[ND-2].alpha[ND-1] )
!                  phi[ND]=m[ND]^{-1}(L[ND] - B[ND].phi[ND-1]
!                                            - A[ND].(phi[ND-2]
!                                            - alpha[ND-2].phi(ND-1) )
! and SOL(ND)=phi[ND]
!
! The back substitution is simly obtained from the exprssion for SOL[k]
! since SOL[ND] is now known.
!
! The tridiagonal case can be obtained from these expressinons by setting
! A[k]=E[k]=0, and A[1]=D[ND]=0. When the tridiagonal option is indicated,
! these matrices are ASSUMED to be zero.
! 
!**************************************************************************
! SUBROUTINES CALLED
! ******************
!
!          DGEMV(TRANS,M,N,ALPHA,A,IDA,X,INCX,BETA,Y,INCY)
!
! BLAS2 routine.
!
! Compute Y <--- alpha A.X + beta Y
!
! Where
!
!  	A = Double preciosion A(IDA,N)
!       M = Number of rows in A
!	N = Number of columns in A
!       IDA = First dimension of A [ > max(1,m) ]
!
!	ALPHA, BETA are REAL
!
!       X=REAL X(1+(N-1}INCX) if TRANS='N'
!       X=REAL X(1+{M-1}INCY) if TRANS='T'
!	INCX = Stride for X (>0, generally 1)
!
!       Y=REAL Y(1+(M-1}INCX) if TRANS='N'
!       Y=REAL Y(1+(N-1}INCX) if TRANS='T'
!	INCY = Stride for Y (>0, generally 1)
! 
! ****************************************************************************
!
!          DGETRF(M,N,A,LDA,IPRIV,INFO)
!
! LAPACK routine.
!
! Perform the LU decomposition of the general matrix A where:
!
!		M = Number of rows in A
!		N = Number of columns in A
!       	IDA = First dimension of A [ > max(1,m) ]
!  		A = Double precision A(IDA,N)
!
!	      IPIV = Integer work vector with pivot
!                   = IPIV(min[m,n])
!
!             Integer INFO = 0 (successful exit)
!                          = -i (i th argument has illeagal value)
!                          = i (Pivot A(i,i) is exactly zero)
!
! LU decomposition is stored in A.
!
!******************
!
!                   DGETRS(TRANS,N,NRHS,A,LDA,IPIV,B,LDB,INFO)
!
! LAPACK routine.
!
! Solves for the solution of A^{-1} . B . DGETRF must have
! previously been called, and A and IPIV must be passed to DGETRS unchanged.
! The solution is returned in B.
!
!		N = Order of A
!		NRHS = Number of RHS
!       	IDA = First dimension of A [ > max(1,m) ]
!  		A = Double precision A(IDA,N)
!
!	      IPIV = Integer work vector with pivot
!                   = IPIV(min[m,n])
!
!  		B = Double precision B(IDB,NRHS)
!
!             Integer INFO = 0 (successful exit)
!                          = -i (i th argument has illeagal value)
! 
!*******************
!
!	    DGEEQU(M,N,A,LDA,ROW_SF,COL_SF,ROW_CND,COL_CND,MAX_VAL,IFAIL)
!
! LAPACK routine
!
! Compute the Equibriation factors for the M by N matrix A whose first
! dimension is LDA. These factors help improve the condition of the matrix.
!
!
! The equilibrated matrix is found from
!
!         E(I,J)=ROW_SF(I)*A(I,J)*COL_SF(J)
!
! To solve a set of simultaneous equtions multiply RHS by ROW_SF before
! solution, and by COL_SF after solution.
!
!
!*******************
!                  MAT5PEN(A,B,C,D,E,F,WRKMAT,VEC,N,NS,ENONZERO,DNONZERO)
!
! Evaluates A = A - B. C + D. (F . C - E)
!
! where:
!               A = real A[N,NS] - Retuned with solution
!               B = real B[N,N] - Unchanged
!               C = real C[N,NS] - Unchanged
!               D = real D[N,N] - Unchanged
!               E = real E[N,NS] - Unchanged
!               F = real F[N,N] - Unchanged
!               WRKMAT = real A[N,NS] - Working matrix (corrupted)
!               VEC = real VEC[N] - Working vector (passed but no longer used)
!               ENONZERO - If FALSE, E is assumed to be zero, and E is not
!                             accessed.
!               DNONZERO - If FALSE, D is assumed to be zero, and D, F and E
!                             are not accessed.
!
!
!******************************************************************************
! 
!
	INTEGER N,NION,ND,NUM_BNDS,DIAG_INDX
	CHARACTER*(*) SOL_TYPE
	REAL(KIND=LDP) STEQ_STORE(N,ND)
        REAL(KIND=LDP) STEQ(N,ND)
        REAL(KIND=LDP) POPS(N,ND)
	LOGICAL FLAG
!
	LOGICAL BA_COMPUTED
	LOGICAL WR_BA_INV
	LOGICAL WR_PRT_INV
!
! Local variables
!
        REAL(KIND=LDP), ALLOCATABLE :: B_MAT(:,:)
        REAL(KIND=LDP), ALLOCATABLE :: C_MAT(:,:)
        REAL(KIND=LDP), ALLOCATABLE :: D_MAT(:,:)
        REAL(KIND=LDP), ALLOCATABLE :: ORIG_POPS(:,:)
        REAL(KIND=LDP), ALLOCATABLE :: PREV_D_MAT(:,:)
        REAL(KIND=LDP), ALLOCATABLE :: D_MAT_STORE(:,:,:)
        REAL(KIND=LDP), ALLOCATABLE :: RUB(:,:)	      	      !Not accessed when passed.
!
        REAL(KIND=LDP) ROW_SF(N)
        REAL(KIND=LDP) COL_SF(N)
        REAL(KIND=LDP) ROW_CND,COL_CND,MAX_VAL
	INTEGER IPIVOT(N)
	INTEGER RUB_VEC(N)
!
	LOGICAL, PARAMETER :: L_TRUE=.TRUE.
!
! edited 19-Oct-2026: the "Beginning TRI solution" banner was
! unconditional stdout noise on every TRI call; gate it.
!
	LOGICAL, PARAMETER :: TRI_VERBOSE=.FALSE.
	LOGICAL REPLACE_EQ(NION)
	LOGICAL ZERO_STEQ(N)
	LOGICAL USE_PASSED_REP
!
	INTEGER DEPTH_INDX
	INTEGER BAND_INDX
	INTEGER N_PIN
!
        INTEGER I,J,K,JJ
	INTEGER N_DIV_FLOOR
	REAL(KIND=LDP) POP_DIV
!
! Item-1 [POP_AUDIT] column census locals (edited 08-Nov-2026,
! revised 08-Nov-2026): NFLR counts the floor-pinned unknowns at this
! depth, CN_UMIN/CN_UMAX hold the per-column max-|C_MAT| extrema on the
! UNEQUILIBRATED block (the equilibrated extrema are ~1 by DGEEQU
! construction and carry no information). CN_ANORM is the 1-norm of the
! equilibrated block fed to DGECON for a real reciprocal condition
! estimate CN_RCOND; ROW_CND/COL_CND/MAX_VAL come free from DGEEQU. A
! near-null column at a floor population is the H1/H2 signature the
! RUNAWAY channel list cannot see.
!
	INTEGER NFLR,JC,CN_INFO,NMASK,NDFAIL
!
! WP-7c [BA_SYM_PIN]: mask and prescribed values for the symmetric
! elimination of floor-pinned level unknowns on the DIAG path
! (edited 27-Nov-2026). SYM_XBAR stays zero: a pinned level's
! correction is prescribed as zero, the same value the post-solve
! POP_MASK_FLOOR mask would force.
!
	LOGICAL SYM_PIN_MASK(N)
	REAL(KIND=LDP) SYM_XBAR(N)
!
	REAL(KIND=LDP) CN_T1,CN_UMIN,CN_UMAX,CN_ANORM,CN_RCOND
	REAL(KIND=LDP), ALLOCATABLE :: CN_WORK(:)
	INTEGER, ALLOCATABLE :: CN_IWORK(:)
!
! edited 01-Dec-2026 (checklist: DIAG singular-depth pin-repair):
! storage for the in-place repair of a singular depth block.
! C_MAT0/STEQ0 snapshot the equilibrated block so a zero DGETRF
! pivot can be answered by pinning the unconstrained unknown
! and refactoring; INDX reconstructs the original row index at
! the permuted failure position; MAX_PIN_REP caps the pins per
! depth so a broadly degenerate block still fails honestly.
!
	INTEGER NREPAIR,NPREP,N_NAN,JROW,ITMP,II
	INTEGER, PARAMETER :: MAX_PIN_REP=8
	INTEGER, ALLOCATABLE :: INDX(:)
	INTEGER, ALLOCATABLE :: NAN_IDX(:)
	LOGICAL, ALLOCATABLE :: NMAT(:,:),NSTEQ_BAD(:)
	REAL(KIND=LDP), ALLOCATABLE :: C_MAT0(:,:),STEQ0(:)
        INTEGER IOS,IFAIL
	CHARACTER*10 DESC
	LOGICAL ANONZERO,ENONZERO
	LOGICAL FIRST_MATRIX,LAST_MATRIX
	LOGICAL WR_D_MAT
!
        REAL(KIND=LDP),      PARAMETER :: DP_NEG_ONE=-1.0_LDP
        REAL(KIND=LDP),      PARAMETER :: DP_ONE=1.0_LDP
        INTEGER,   PARAMETER :: INT_ONE=1
        INTEGER,   PARAMETER :: NSNG=1
        CHARACTER*1, PARAMETER :: NO_TRANS='N'
	CHARACTER(LEN=50) TMP_STR
!
	INTEGER LUER,ERROR_LU
	EXTERNAL ERROR_LU
!
	LOGICAL BCD_OK,BCD_TRI_OK
	CHARACTER(LEN=200) BCD_DIR,BCD_F1,BCD_F2
!
! TRI_ACTIVE marks the TRI compute path and TRI_RECALL the TRI factor-
! recall path; both select the soft-failure handling at label 9999.
! FILE_EXIST is scratch space for the cache-file cleanup.
!
	LOGICAL TRI_ACTIVE,TRI_RECALL
	LOGICAL FILE_EXIST
	INTEGER LU_DEL
!
	LUER=ERROR_LU()
	N_DIV_FLOOR=0
	TRI_ACTIVE=.FALSE.
	TRI_RECALL=.FALSE.
!
! The DIAG recall path reads the cached LU factors (CSCRATCH<depth>)
! written by WRITE_BCD_MAT. A stored BAMAT can outlive the cache:
! warm-restart staging, directory refreshes, and solves that factor
! via the JFNK path all write BAMAT/BAMATPNT without the BCD files.
! READ_BCD_MAT STOPs on a missing file, so verify every depth the
! recall reads and fall through to the compute path, which rebuilds
! the factors from the loaded SE%BA. The check mirrors the startup
! guard in cmfgen_sub.f but covers mid-run cache loss as well.
!
	BCD_OK=.FALSE.
	IF(SOL_TYPE(1:4) .EQ. 'DIAG' .AND. .NOT. BA_COMPUTED .AND.
	1   WR_BA_INV)THEN
	  CALL GET_ENVIRONMENT_VARIABLE('SCRATCH_DIR',BCD_DIR)
	  IF(LEN_TRIM(BCD_DIR) .EQ. 0)BCD_DIR='SCRATCH/'
!
! edited 19-Oct-2026: the recall reads every CSCRATCH<k>;
! READ_BCD_MAT STOPs on a missing mid-depth file, so verify all depths
! rather than the two boundaries and fall through to the compute path.
!
	  BCD_OK=.TRUE.
	  DO DEPTH_INDX=1,ND
	    WRITE(BCD_F1,'(A,A,I4.4)')TRIM(BCD_DIR),'CSCRATCH',DEPTH_INDX
	    INQUIRE(FILE=TRIM(BCD_F1),EXIST=BCD_OK)
	    IF(.NOT. BCD_OK)THEN
	      WRITE(LUER,*)'CMF_BLKBAND_V3: BAMAT recall requested but'//
	1        ' CSCRATCH factor cache is missing depth',DEPTH_INDX,
	2        '; recomputing LU from stored BA'
	      EXIT
	    END IF
	  END DO
	END IF
!
	BCD_TRI_OK=.FALSE.
	IF(SOL_TYPE(1:3) .EQ. 'TRI' .AND. .NOT. BA_COMPUTED .AND.
	1   WR_BA_INV)THEN
	  CALL GET_ENVIRONMENT_VARIABLE('SCRATCH_DIR',BCD_DIR)
	  IF(LEN_TRIM(BCD_DIR) .EQ. 0)BCD_DIR='SCRATCH/'
!
! edited 19-Oct-2026: the TRI recall reads BCSCRATCH<k> for
! every depth and DSCRATCH<k> for k=1..ND-1; same mid-depth check as
! the DIAG path above.
!
	  BCD_TRI_OK=.TRUE.
	  DO DEPTH_INDX=1,ND
	    WRITE(BCD_F1,'(A,A,I4.4)')TRIM(BCD_DIR),'BCSCRATCH',DEPTH_INDX
	    INQUIRE(FILE=TRIM(BCD_F1),EXIST=BCD_TRI_OK)
	    IF(.NOT. BCD_TRI_OK)EXIT
	    IF(DEPTH_INDX .LT. ND)THEN
	      WRITE(BCD_F2,'(A,A,I4.4)')TRIM(BCD_DIR),'DSCRATCH',DEPTH_INDX
	      INQUIRE(FILE=TRIM(BCD_F2),EXIST=BCD_TRI_OK)
	      IF(.NOT. BCD_TRI_OK)EXIT
	    END IF
	  END DO
	  IF(.NOT. BCD_TRI_OK)THEN
	    WRITE(LUER,*)'CMF_BLKBAND_V3: BAMAT recall requested but'//
	1      ' BCSCRATCH/DSCRATCH factor cache is missing depth',
	2      DEPTH_INDX,'; recomputing LU from stored BA'
	  END IF
	END IF
!
!
!
! If the BA matrix was not computed, it means that its inverse must have been previously
! computed. IF WR_BA_INV is true, we can use the previous inverse, which is stored on disk.
!
	IF(SOL_TYPE(1:4) .EQ. 'DIAG' .AND. .NOT. BA_COMPUTED .AND.
	1   WR_BA_INV .AND. BCD_OK)THEN
	  FIRST_MATRIX=.TRUE.
	  LAST_MATRIX=.FALSE.
	  USE_PASSED_REP=.TRUE.
          ALLOCATE (C_MAT(N,N),STAT=IOS)
          IF(IOS .EQ. 0)ALLOCATE (D_MAT(N,N),STAT=IOS)
          IF(IOS .EQ. 0)ALLOCATE (RUB(N,N),STAT=IOS)
          IF(IOS .EQ. 0)ALLOCATE (ORIG_POPS(N,ND),STAT=IOS)
          IF(IOS .NE. 0)THEN
            WRITE(LUER,*)'Error in CMF_BLKBAND'
            WRITE(LUER,*)'Unable to allocate C_MAT etc'
            WRITE(LUER,*)'STAT=',IOS
            STOP
          END IF
	  C_MAT=0.0_LDP; D_MAT=0.0_LDP; ORIG_POPS=0.0_LDP
!
	  DO K=1,ND
!
! Read in LU decomposition, and other necessary data.
!
	    DEPTH_INDX=K
	    CALL READ_BCD_MAT(RUB,C_MAT,RUB,ROW_SF,COL_SF,IPIVOT,
	1          ORIG_POPS(:,K),REPLACE_EQ,ZERO_STEQ,N,NION,DEPTH_INDX,'C')
!
! Map the small BA rray onto the full BA array (one depth at a time).
! Really only need to do this for STEQ. We pass D_MAT, since we don't
! want to corrupt C_MAT. D_MAT is not used.
!
	    IF(K .EQ. ND)LAST_MATRIX=.TRUE.
	    CALL GENERATE_FULL_MATRIX_V3(
	1         D_MAT,STEQ(1,K),POPS,REPLACE_EQ,ZERO_STEQ,
	1         N,ND,NION,NUM_BNDS,
	1         DIAG_INDX,DIAG_INDX,DEPTH_INDX,
	1         FIRST_MATRIX,LAST_MATRIX,USE_PASSED_REP)
	    FIRST_MATRIX=.FALSE.
!
	    STEQ_STORE(:,K)=STEQ(:,K)
!
! Correct STEQ for the eqilibrization of C
!
	    DO J=1,N
	      STEQ(J,K)=STEQ(J,K)*ROW_SF(J)
	    END DO
!
! Now perform the solution.
!
	    CALL DGETRS(NO_TRANS,N,NSNG,C_MAT,N,IPIVOT,STEQ(1,K),N,IFAIL)
	    DO J=1,N
	      STEQ(J,K)=STEQ(J,K)*COL_SF(J)
	    END DO
	    IF(IFAIL .NE. 0)THEN
	      DESC='DGETRS_DIAG'
	      GOTO 9999
	    END IF
!
! Correct for the use of old POPS populations in doing the scaling.
!
	   DO I=1,N
!
! A transiently non-positive POPS (rejected pre-step residue)
! divides to Inf/NaN here; floor it at a fraction of the saved
! pre-step population so the correction stays finite, and count
! the intervention.
!
	     POP_DIV=MAX(POPS(I,K),
	1        1.0E-40_LDP*MAX(ABS(ORIG_POPS(I,K)),1.0E-300_LDP))
	     IF(POP_DIV .NE. POPS(I,K))THEN
	       N_DIV_FLOOR=N_DIV_FLOOR+1
	       FLAG=.TRUE.
	     END IF
	     STEQ(I,K)=STEQ(I,K)*(ORIG_POPS(I,K)/POP_DIV)
	   END DO
!
	  END DO
          FLAG=.TRUE.
          DEALLOCATE (C_MAT,D_MAT,ORIG_POPS,RUB)
	  CALL WR2D_V2(STEQ_STORE,N,ND,'STEQ_ARRAY','*',L_TRUE,16)
!
	  RETURN
	END IF
!
!
! Check to see if we only require the diagonal solution. For this special
! case, the solutions at each depth are independent. We must compute the
! inverse, which will be saved on DISK if WR_BA_INV is true.
!
	IF(SOL_TYPE(1:4) .EQ. 'DIAG')THEN
	  CALL CMF_DIAG_SOLVE()
	  RETURN
	END IF
!
! 
!
! If we get here, we must be performing a TRI diagonal solution.
!
	IF(SOL_TYPE(1:3) .EQ. 'TRI')THEN
	  IF(NUM_BNDS .LT. 3)THEN
	    WRITE(LUER,*)'Error in CMF_BLKBAND : NUM_BNDS too small ',
	1             'for solution type'
	    FLAG=.FALSE.
	    STOP
	  END IF
	ELSE
	  WRITE(LUER,*)'Error in CMF_BLKBAND - invalid SOL_TYPE - ',
	1          'SOLTYPE= ',SOL_TYPE
	  STOP
        END IF
!
! Solve the TRIDIAGONAL system of equations assuming that we have already performed
! an LU decomposition on the BA matrix.
!
	IF(SOL_TYPE(1:3) .EQ. 'TRI' .AND. .NOT. BA_COMPUTED .AND.
	1   WR_BA_INV .AND. BCD_TRI_OK)THEN
	  TRI_RECALL=.TRUE.
!
! Allocate needed work arrays. These have been saved, 1 depth at a time.
!
          ALLOCATE (B_MAT(N,N),STAT=IOS)
          IF(IOS .EQ. 0)ALLOCATE (C_MAT(N,N),STAT=IOS)
          IF(IOS .EQ. 0)ALLOCATE (D_MAT(N,N),STAT=IOS)
          IF(IOS .EQ. 0)ALLOCATE (RUB(N,N),STAT=IOS)
          IF(IOS .EQ. 0)ALLOCATE (ORIG_POPS(N,ND),STAT=IOS)
          IF(IOS .NE. 0)THEN
            WRITE(LUER,*)'Error in CMF_BLKBAND'
            WRITE(LUER,*)'Unable to allocate B_MAT, C_MAT & D_MAT'
            WRITE(LUER,*)'STAT=',IOS
            STOP
          END IF
	  B_MAT=0.0_LDP; C_MAT=0.0_LDP; D_MAT=0.0_LDP; ORIG_POPS=0.0_LDP
!
! Needed for MAT5PEN and GENERATE_FULL_MATRIX.
!
          ANONZERO=.FALSE.
          ENONZERO=.FALSE.
	  FIRST_MATRIX=.TRUE.
	  LAST_MATRIX=.FALSE.
	  USE_PASSED_REP=.TRUE.
! 
!
! Do the forward elimination etc.
!
	  DO K=1,ND
	    DEPTH_INDX=K
!
	    CALL READ_BCD_MAT(B_MAT,C_MAT,RUB,ROW_SF,COL_SF,IPIVOT,
	1           ORIG_POPS(1,K),REPLACE_EQ,ZERO_STEQ,N,NION,DEPTH_INDX,'BC')
!
! Map the small BA array onto the full BA array (one depth at a time).
! We just need STEQ as a modified C_MAT will be read in. To avoid
! corruptin C_MAT, we use D_MAT.
!
	    IF(K .EQ. ND)LAST_MATRIX=.TRUE.
	    CALL GENERATE_FULL_MATRIX_V3(
	1         D_MAT,STEQ(1,K),POPS,REPLACE_EQ,ZERO_STEQ,
	1         N,ND,NION,NUM_BNDS,
	1         DIAG_INDX,DIAG_INDX,DEPTH_INDX,
	1         FIRST_MATRIX,LAST_MATRIX,USE_PASSED_REP)
	    FIRST_MATRIX=.FALSE.
!
	    STEQ_STORE(:,K)=STEQ(:,K)
!
! Computes phi[k]' (i.e. ' denotes not yet multiplied by m[k]^{-1} )
! Stored in L[k].
!
	    IF(K .NE. 1)THEN
	      ENONZERO=.FALSE.
	      ANONZERO=.FALSE.
	      CALL MAT5PEN(STEQ(1,K),B_MAT,
	1                 STEQ(1,K-1),RUB,RUB,RUB,RUB,RUB,
	1                 N,NSNG,ENONZERO,ANONZERO)
	    END IF
!
! Computes phi[k] (Stored in L[k])
!
	    DO J=1,N
	      STEQ(J,K)=STEQ(J,K)*ROW_SF(J)
	    END DO
	    CALL DGETRS(NO_TRANS,N,NSNG,C_MAT,N,IPIVOT,STEQ(1,K),N,IFAIL)
	    IF(IFAIL .NE. 0)THEN
	      DESC='DGETRS_4'
	      GOTO 9999
	    END IF
	    DO J=1,N
	      STEQ(J,K)=STEQ(J,K)*COL_SF(J)
	    END DO
!
	  END DO
!
!**************************************************************************
!
! Now we start the back substitution.
!
	  DO K=ND-1,1,-1
!
	    DEPTH_INDX=K
	    CALL READ_BCD_MAT(RUB,RUB,D_MAT,RUB,RUB,RUB_VEC,
	1          ORIG_POPS(:,K),REPLACE_EQ,ZERO_STEQ,N,NION,DEPTH_INDX,'D')
	    CALL DGEMV(NO_TRANS,N,N,DP_NEG_ONE,D_MAT,N,STEQ(1,K+1),
	1                 INT_ONE,DP_ONE,STEQ(1,K),INT_ONE)
	    IF(IFAIL .NE. 0)THEN
	      DESC='DGEMV_2'
	      GOTO 9999
	    END IF
!
	  END DO
!
! Correct for the use of old POPS populations in doing the scaling.
!
	  DO K=1,ND
	    DO I=1,N
	      POP_DIV=MAX(POPS(I,K),
	1        1.0E-40_LDP*MAX(ABS(ORIG_POPS(I,K)),1.0E-300_LDP))
	      IF(POP_DIV .NE. POPS(I,K))THEN
	        N_DIV_FLOOR=N_DIV_FLOOR+1
	        FLAG=.TRUE.
	      END IF
	      STEQ(I,K)=STEQ(I,K)*(ORIG_POPS(I,K)/POP_DIV)
	    END DO
	  END DO
!
! Successfull solution obtained.
!
	  FLAG=.TRUE.
!
	  DEALLOCATE (B_MAT,C_MAT,D_MAT)
	  DEALLOCATE (ORIG_POPS,RUB)
	  CALL WR2D_V2(STEQ_STORE,N,ND,'STEQ_ARRAY','*',L_TRUE,16)
!
	  RETURN
	END IF
!
! 
!
! Perform the TRIDIAGONAL solution. If we reach here, we need to redo
! the LU decomposition of BA.
!
8888	CONTINUE
	IF(TRI_VERBOSE)WRITE(6,*)'Beginning TRI solution in CMF_BLKBAND'
!
	ALLOCATE (B_MAT(N,N),STAT=IOS)
        IF(IOS .EQ. 0)ALLOCATE (C_MAT(N,N),STAT=IOS)
        IF(IOS .EQ. 0)ALLOCATE (D_MAT(N,N),STAT=IOS)
        IF(IOS .EQ. 0)ALLOCATE (RUB(N,N),STAT=IOS)
        IF(IOS .EQ. 0)ALLOCATE (PREV_D_MAT(N,N),STAT=IOS)
        IF(IOS .NE. 0)THEN
          WRITE(LUER,*)'Error in CMF_BLKBAND'
          WRITE(LUER,*)'Unable to allocate D_MAT etc'
          WRITE(LUER,*)'STAT=',IOS
          STOP
        END IF
	B_MAT=0.0_LDP; C_MAT=0.0_LDP; D_MAT=0.0_LDP; PREV_D_MAT=0.0_LDP
	TRI_ACTIVE=.TRUE.
!
! WR_BA_INV is false, we perform the LU decomosition using dynamic memory
! allocation only. If insufficent storage can be allocated to store D_MAT
! (in D_MAT_STORE), we output it to disk, one depth at a time, for later
! use. In this case, D_MAT will be output, independent of WR_BA_INV.
!
	WR_D_MAT=WR_PRT_INV
	IF(.NOT. WR_BA_INV .AND. .NOT. WR_PRT_INV)THEN
          ALLOCATE (D_MAT_STORE(N,N,ND-1),STAT=IOS)
          IF(IOS .NE. 0)THEN
            WRITE(LUER,*)'Error in CMF_BLKBAND'
            WRITE(LUER,*)'Unable to allocate D_MAT_STORE etc'
            WRITE(LUER,*)'STAT=',IOS
            WR_D_MAT=.TRUE.
          END IF
	END IF
!
! 
!
! Solve the tridiagonal equations.
!
        ANONZERO=.FALSE.
        ENONZERO=.FALSE.
	FIRST_MATRIX=.TRUE.
	LAST_MATRIX=.FALSE.
	USE_PASSED_REP=.FALSE.
!
	DO K=1,ND
!
! Map the small BA rray onto the full BA array (one depth at a time).
!
	  DEPTH_INDX=K
	  CALL TUNE(1,'TRI_GEN')
C
C edited 19-Oct-2026: LAST_MATRIX flags the diagonal-band
C build for FIXPOP_IN_BA_V3's "held fixed" summary, but it was set on
C the B_MAT (off-diagonal) call at K=ND while the C_MAT call saw it
C false.  Compute it explicitly per depth so it cannot stay latched.
C
	  LAST_MATRIX=(K .EQ. ND)
	  CALL GENERATE_FULL_MATRIX_V3(
	1         C_MAT,STEQ(1,K),POPS,REPLACE_EQ,ZERO_STEQ,
	1         N,ND,NION,NUM_BNDS,
	1         DIAG_INDX,DIAG_INDX,DEPTH_INDX,
	1         FIRST_MATRIX,LAST_MATRIX,USE_PASSED_REP)
	  FIRST_MATRIX=.FALSE.
	  LAST_MATRIX=.FALSE.
	  IF(K .NE. 1)THEN
	    BAND_INDX=DIAG_INDX-1
	    CALL GENERATE_FULL_MATRIX_V3(
	1           B_MAT,STEQ(1,K),POPS,REPLACE_EQ,ZERO_STEQ,
	1           N,ND,NION,NUM_BNDS,
	1           BAND_INDX,DIAG_INDX,DEPTH_INDX,
	1         FIRST_MATRIX,LAST_MATRIX,USE_PASSED_REP)
	  END IF
	  IF(K .NE. ND)THEN
	    BAND_INDX=DIAG_INDX+1
	    CALL GENERATE_FULL_MATRIX_V3(
	1           D_MAT,STEQ(1,K),POPS,REPLACE_EQ,ZERO_STEQ,
	1           N,ND,NION,NUM_BNDS,
	1           BAND_INDX,DIAG_INDX,DEPTH_INDX,
	1           FIRST_MATRIX,LAST_MATRIX,USE_PASSED_REP)
	  END IF
	  CALL TUNE(2,'TRI_GEN')
!
	  STEQ_STORE(:,K)=STEQ(:,K)
C
C Computes phi[k]' (i.e. ' denotes not yet multiplied by m[k]^{-1} )
C Stored in L[k].
C
	  CALL TUNE(1,'TRI_MAT5')
	  IF(K .NE. 1)THEN
	    CALL MAT5PEN(STEQ(1,K),B_MAT,
	1                  STEQ(1,K-1),RUB,RUB,RUB,RUB,RUB,
	1                  N,NSNG,ENONZERO,ANONZERO)
C
C Computes m[k] - Stored in C[k]
C
            CALL MAT5PEN(C_MAT,B_MAT,PREV_D_MAT,
	1                 RUB,RUB,RUB,RUB,RUB,
	1                 N,N,ENONZERO,ANONZERO)
	  END IF
	  CALL TUNE(2,'TRI_MAT5')
C
C Do LU decompostion of m[k]. We first equilibrilze C_MAT.
C
	  CALL TUNE(1,'TRI_DGEEQU')
	  CALL DGEEQU(N,N,C_MAT,N,ROW_SF,COL_SF,
	1               ROW_CND,COL_CND,MAX_VAL,IFAIL)
	  CALL TUNE(2,'TRI_DGEEQU')
!
! edited 27-Nov-2026 (checklist WP-7b): DGEEQU's IFAIL was
! ignored -- a bad equilibration result fed garbage ROW_SF/COL_SF
! into the scaling below. Route it through the same failure
! path as DGETRF so the TRI fallback machinery handles it.
!
	  IF(IFAIL .NE. 0)THEN
	    DESC='DGEEQU_TRI'
	    GOTO 9999
	  END IF
!
	  CALL TUNE(1,'TRI_DGETRF')
	  DO J=1,N
            DO I=1,N
	      C_MAT(I,J)=C_MAT(I,J)*ROW_SF(I)*COL_SF(J)
	    END DO
	  END DO
	  CALL DGETRF(N,N,C_MAT,N,IPIVOT,IFAIL)
	  CALL TUNE(2,'TRI_DGETRF')
	  IF(IFAIL .NE. 0)THEN
	    DESC='DGETRF_2'
	    GOTO 9999
	  END IF
C
C Computes phi[k] (Stored in L[k])
C
	  CALL TUNE(1,'TRI_DGETRS')
	  DO J=1,N
	    STEQ(J,K)=STEQ(J,K)*ROW_SF(J)
	  END DO
	  CALL DGETRS(NO_TRANS,N,NSNG,C_MAT,N,IPIVOT,STEQ(1,K),N,IFAIL)
	  CALL TUNE(2,'TRI_DGETRS')
	  IF(IFAIL .NE. 0)THEN
	    DESC='DGETRS_4'
	    GOTO 9999
	  END IF
	  DO J=1,N
	    STEQ(J,K)=STEQ(J,K)*COL_SF(J)
	  END DO
C
C Computes alpha[k] (Stored in D[k)).
C
	  IF (K .NE. ND)THEN
	    DO J=1,N
              DO I=1,N
	        D_MAT(I,J)=D_MAT(I,J)*ROW_SF(I)
	      END DO
	    END DO
	    CALL TUNE(1,'TRI_DGETRS')
	    CALL DGETRS(NO_TRANS,N,N,C_MAT,N,IPIVOT,D_MAT,N,IFAIL)
	    CALL TUNE(2,'TRI_DGETRS')
	    DO J=1,N
              DO I=1,N
	        D_MAT(I,J)=D_MAT(I,J)*COL_SF(I)
	      END DO
	    END DO
	    IF(IFAIL .NE. 0)THEN
	      DESC='DGETRS_5'
	      GOTO 9999
	    END IF
!
	    IF(WR_BA_INV .OR. WR_D_MAT)THEN
	      CALL WRITE_BCD_MAT(RUB,RUB,D_MAT,RUB,RUB,RUB_VEC,
	1            POPS(:,K),REPLACE_EQ,ZERO_STEQ,N,NION,DEPTH_INDX,'D')
	    ELSE
	      D_MAT_STORE(:,:,K)=D_MAT
	    END IF
	    PREV_D_MAT=D_MAT
	  END IF
!
	  IF(WR_BA_INV)THEN
	    CALL WRITE_BCD_MAT(B_MAT,C_MAT,RUB,ROW_SF,COL_SF,IPIVOT,
	1           POPS(:,K),REPLACE_EQ,ZERO_STEQ,N,NION,DEPTH_INDX,'BC')
	  END IF
C
	END DO
C
C edited 19-Oct-2026: STEQ_STORE holds the assembled RHS
C snapshot taken before the forward elimination overwrote STEQ with
C phi[k] -- same content as the DIAG path dump.  It must stay ahead
C of the failure handler, which reads STEQ_STORE to reseed the DIAG
C fallback.
C
	CALL WR2D_V2(STEQ_STORE,N,ND,'STEQ_ARRAY','*',L_TRUE,16)
! 
!**************************************************************************
!
! Now we start the back substitution.
!
	DO K=ND-1,1,-1
!
	  DEPTH_INDX=K
	  IF(WR_BA_INV .OR. WR_D_MAT)THEN
	    CALL READ_BCD_MAT(RUB,RUB,D_MAT,RUB,RUB,RUB_VEC,
	1         POPS(:,K),REPLACE_EQ,ZERO_STEQ,N,NION,DEPTH_INDX,'D')
	  ELSE
	    D_MAT=D_MAT_STORE(:,:,K)
	  END IF
	  CALL DGEMV(NO_TRANS,N,N,DP_NEG_ONE,D_MAT,N,STEQ(1,K+1),
	1                 INT_ONE,DP_ONE,STEQ(1,K),INT_ONE)
	  IF(IFAIL .NE. 0)THEN
	    DESC='DGEMV_2'
	    GOTO 9999
	  END IF
C
	END DO
C
C Successfull solution obtained.
C
	FLAG=.TRUE.
!
	DEALLOCATE (B_MAT,C_MAT,D_MAT,PREV_D_MAT,RUB)
	IF(ALLOCATED(D_MAT_STORE))DEALLOCATE (D_MAT_STORE)
C
	RETURN
C
C Error handling routine.
C
9999	CONTINUE
	WRITE(LUER,*)'Error in LINPAC (or BLAS) routine',
	1               DESC,' in CMF_BLKBAND'
	WRITE(LUER,100)K,IFAIL
100	FORMAT(1x,'depth=',I3,10x,'IFAIL=',I3)
C
C edited 19-Oct-2026: TRI failures used to return FLAG=.FALSE.,
C and SOLVEBA_V13 then STOPped the run on a single bad block.  The DIAG
C path survives the identical failure (zeroed correction at the failed
C depth, FLAG stays .TRUE.) so the BAACC/BA_REJ machinery in SOLVEBA_V13
C can adjudicate the step.  Mirror that here: a failed TRI factor recall
C falls through to the compute path (the stored BA is already loaded in
C SE%BA), and a failed TRI compute retries the call with the diagonal
C blocks only via CMF_DIAG_SOLVE.  Work arrays are released first so the
C retried path can reallocate them.
C
	IF(TRI_RECALL)THEN
	  TRI_RECALL=.FALSE.
	  WRITE(LUER,*)'TRI factor recall failed at depth',K,
	1    ' -- recomputing LU from stored BA'
	  DEALLOCATE (B_MAT,C_MAT,D_MAT,RUB,ORIG_POPS)
	  GO TO 8888
	END IF
C
	IF(TRI_ACTIVE)THEN
	  WRITE(LUER,*)'TRI solve failed -- falling back to DIAG'//
	1    ' solve for this call'
	  IF(ALLOCATED(B_MAT))DEALLOCATE(B_MAT)
	  IF(ALLOCATED(C_MAT))DEALLOCATE(C_MAT)
	  IF(ALLOCATED(D_MAT))DEALLOCATE(D_MAT)
	  IF(ALLOCATED(PREV_D_MAT))DEALLOCATE(PREV_D_MAT)
	  IF(ALLOCATED(RUB))DEALLOCATE(RUB)
	  IF(ALLOCATED(D_MAT_STORE))DEALLOCATE(D_MAT_STORE)
	  IF(ALLOCATED(ORIG_POPS))DEALLOCATE(ORIG_POPS)
C
C Remove any factor files this call already wrote: a cache containing a
C mix of depths from a failed half-solve must not be recalled later.
C
	  IF(WR_BA_INV .OR. WR_D_MAT)THEN
	    CALL GET_ENVIRONMENT_VARIABLE('SCRATCH_DIR',BCD_DIR)
	    IF(LEN_TRIM(BCD_DIR) .EQ. 0)BCD_DIR='SCRATCH/'
	    DO I=1,ND
	      IF(WR_BA_INV)THEN
	        WRITE(BCD_F1,'(A,A,I4.4)')TRIM(BCD_DIR),'BCSCRATCH',I
	        INQUIRE(FILE=TRIM(BCD_F1),EXIST=FILE_EXIST)
	        IF(FILE_EXIST)THEN
	          OPEN(NEWUNIT=LU_DEL,FILE=TRIM(BCD_F1),STATUS='OLD',
	1              IOSTAT=IOS)
	          IF(IOS .EQ. 0)CLOSE(LU_DEL,STATUS='DELETE')
	        END IF
	      END IF
	      WRITE(BCD_F1,'(A,A,I4.4)')TRIM(BCD_DIR),'DSCRATCH',I
	      INQUIRE(FILE=TRIM(BCD_F1),EXIST=FILE_EXIST)
	      IF(FILE_EXIST)THEN
	        OPEN(NEWUNIT=LU_DEL,FILE=TRIM(BCD_F1),STATUS='OLD',
	1            IOSTAT=IOS)
	        IF(IOS .EQ. 0)CLOSE(LU_DEL,STATUS='DELETE')
	      END IF
	    END DO
	  END IF
C
C STEQ up to the failed depth was overwritten by phi[k]; CMF_DIAG_SOLVE
C rebuilds STEQ anyway via GENERATE_FULL_MATRIX_V3, but restore what was
C snapshotted so the fallback starts from the stored RHS.
C
	  STEQ(:,1:MIN(K,ND))=STEQ_STORE(:,1:MIN(K,ND))
	  CALL CMF_DIAG_SOLVE()
	  RETURN
	END IF
C
	FLAG=.FALSE.
	RETURN
C
	CONTAINS
!
	SUBROUTINE CMF_DIAG_SOLVE()
!
! edited 19-Oct-2026: the DIAG compute path, factored out so
! the TRI failure handler at 9999 can reuse it as a fallback. Only the
! diagonal blocks C[k] are factored; GENERATE_FULL_MATRIX_V3 rebuilds
! STEQ at each depth, so the caller does not need an intact RHS. A
! singular depth gets a zeroed correction and the solve continues.
! edited 27-Nov-2026 (checklist WP-7b): the solve contract is now
! honest -- NDFAIL counts depths whose equilibration, factorisation
! or back-substitution failed, and the routine returns FLAG=.FALSE.
! when any depth failed (previously FLAG stayed .TRUE. with a zeroed
! STEQ column, so ok=T could not certify a valid whole-grid solve).
! edited 01-Dec-2026 (checklist: DIAG singular-depth pin-repair):
! before the failed-depth contract applies, the block is repaired in
! place -- non-finite rows are pinned and a singular trailing
! submatrix gets one pinned unknown per DGETRF trip, the dependent
! equation replaced by x_j=0. A repaired depth solved in a
! restricted space, so it is reported but does not count NDFAIL.
!
	  FIRST_MATRIX=.TRUE.
	  LAST_MATRIX=.FALSE.
	  USE_PASSED_REP=.FALSE.
	  NDFAIL=0
	  NREPAIR=0
          ALLOCATE (C_MAT(N,N),STAT=IOS)
          ALLOCATE (RUB(N,N),STAT=IOS)
          ALLOCATE (C_MAT0(N,N),STAT=IOS)
          ALLOCATE (STEQ0(N),INDX(N),NAN_IDX(N),STAT=IOS)
          ALLOCATE (NMAT(N,N),NSTEQ_BAD(N),STAT=IOS)
          IF(IOS .NE. 0)THEN
            WRITE(LUER,*)'Error in CMF_BLKBAND'
            WRITE(LUER,*)'Unable to allocate C_MAT etc'
            WRITE(LUER,*)'STAT=',IOS
            STOP
	  END IF
	  C_MAT=0.0_LDP
!
          DO K=1,ND
!
! Map the small BA rray onto the full BA array (one depth at a time).
!
	    DEPTH_INDX=K
	    IF(K .EQ. ND)LAST_MATRIX=.TRUE.
	    CALL GENERATE_FULL_MATRIX_V3(
	1         C_MAT,STEQ(1,K),POPS,REPLACE_EQ,ZERO_STEQ,
	1         N,ND,NION,NUM_BNDS,
	1         DIAG_INDX,DIAG_INDX,DEPTH_INDX,
	1         FIRST_MATRIX,LAST_MATRIX,USE_PASSED_REP)
	    FIRST_MATRIX=.FALSE.
!
	    STEQ_STORE(:,K)=STEQ(:,K)
!
! An exactly uncoupled variable with a zero residual has no equation or
! effect on the remaining equations. Set its correction to zero so one
! null variable does not make DGETRF discard the whole depth block.
! This is not flag-gated: ordinary matrices retain the upstream solve,
! and only this exact 0=0 subproblem gets a chosen null-space value.
!
	    CALL CMF_BLKBAND_PIN_NULL_V1(C_MAT,STEQ(1,K),N,N_PIN)
	    IF(N_PIN .GT. 0)WRITE(LUER,'(A,I3,A,I4)')
	1    ' CMF_BLKBAND: pinned',N_PIN,' uncoupled zero rows at depth ',K
!
! edited 27-Nov-2026 (checklist WP-7c) [BA_SYM_PIN]: eliminate each
! floor-pinned level unknown symmetrically before equilibration --
! zero row AND column, 1 on the diagonal, the eliminated column's
! contribution carried into the RHS (zero here since XBAR=0). The
! row-only form of this pin was the POP_MASK_FLOOR matrix prototype
! that crashed the coupled block (job 12868544); removing the column
! as well keeps the remaining equations free of the near-null
! direction. Same floor census and J=1..N-2 row range as the
! POP_AUDIT census below: ED/T and the conservation rows are never
! pinned. The pinned correction solves as exactly zero, matching the
! post-solve mask's result while leaving the mask itself in
! SOLVEBA_V13 untouched. Default F -- off, path unchanged.
!
	    IF(BA_SYM_PIN)THEN
	      SYM_PIN_MASK(1:N)=.FALSE.
	      SYM_XBAR(1:N)=0.0_LDP
	      N_PIN=0
	      DO J=1,N-2
	        IF(POPS(J,K) .LE. MAX(1.0E-30_LDP,BA_DEM_PFLOOR))THEN
	          SYM_PIN_MASK(J)=.TRUE.
	        END IF
	      END DO
	      CALL CMF_BLKBAND_PIN_SYM_V1(C_MAT,STEQ(1,K),SYM_XBAR,
	1             SYM_PIN_MASK,N,N_PIN)
	      IF(N_PIN .GT. 0)WRITE(LUER,'(A,I3,A,I4)')
	1    ' CMF_BLKBAND: sym-eliminated',N_PIN,
	2    ' floor rows at depth ',K
	    END IF
!
! Item-1 [POP_AUDIT] census, part 1 (edited 08-Nov-2026): count the
! floor-pinned unknowns and take the per-column max-|C_MAT| extrema
! on the unequilibrated block. Opt-in and read-only; the solve below
! is untouched. The floor threshold is the larger of the absolute
! 1E-30 population floor and BA_DEM_PFLOOR so the count matches the
! rows the demand metric already exempts.
!
	    IF(POP_AUDIT)THEN
	      NFLR=0
	      DO J=1,N-2
	        IF(POPS(J,K) .LE. MAX(1.0E-30_LDP,BA_DEM_PFLOOR))
	1       NFLR=NFLR+1
	      END DO
	      CN_UMIN=0.0_LDP
	      CN_UMAX=0.0_LDP
	      DO JC=1,N
	        CN_T1=MAXVAL(ABS(C_MAT(:,JC)))
	        IF(JC .EQ. 1 .OR. CN_T1 .LT. CN_UMIN)CN_UMIN=CN_T1
	        CN_UMAX=MAX(CN_UMAX,CN_T1)
	      END DO
	    END IF
!
!	  WRITE(TMP_STR,'(I2)')K; TMP_STR='BA_ASCI_N_D'//ADJUSTL(TMP_STR)
!	  OPEN(UNIT=96,FILE=TMP_STR,STATUS='UNKNOWN')
!           CALL WR2D_MA(POPS(1,K),N,1,'POPS_D1',96)
!           CALL WR2D_MA(STEQ(1,K),N,1,'STEQ_VEC_D1',96)
!            CALL WR2D_MA(C_MAT,N,N,'C_MAT_D1',96)
!         CLOSE(UNIT=96)
!
! Perform the LU decomposition using DGETRF. We first equilibrize the matrix
! using DGEEQU sot the the maximum row and column values are approximately
! unity.
!
!
! edited 09-Nov-2026: [POP_MASK_FLOOR] was prototyped here as a
! matrix-level unknown mask (pin the level's equation row before
! DGEEQU) but abandoned: pinning tens of floor levels per depth
! over-constrains the coupled block and crashes the band solve
! (exit 174 on the m15 fast KNOP run, job 12868544). The mask now
! lives in SOLVEBA_V13 as a post-solve correction/demand mask,
! which cannot perturb the factorisation. This block is inert.
!
! edited 01-Dec-2026 (checklist: DIAG singular-depth pin-repair):
! a block holding non-finite entries can never factor -- LAPACK's
! first tripwire in the warmtest_10d crash was DGECON's
! illegal-ANORM INFO=-5 well past this point. Pin each garbage
! equation row (diagonal 1, zero RHS -> that unknown's correction
! is held at zero) so the surviving equations still solve; the
! pin count is capped and a widely non-finite block keeps the
! failed-depth contract. Not flag-gated: finite blocks are
! untouched, and no healthy solve changes.
!
	    N_NAN=0
	    DO I=1,N
	      NMAT(I,1:N)=.NOT.(ABS(C_MAT(I,1:N)) .LE. HUGE(1.0_LDP))
	      NSTEQ_BAD(I)=.NOT.(ABS(STEQ(I,K)) .LE. HUGE(1.0_LDP))
	      IF(ANY(NMAT(I,1:N)) .OR. NSTEQ_BAD(I))THEN
	        N_NAN=N_NAN+1
	        NAN_IDX(N_NAN)=I
	      END IF
	    END DO
	    IF(N_NAN .GT. 0)THEN
	      WRITE(LUER,'(A,I4,A,I4)')
	1    ' CMF_BLKBAND: pinned',N_NAN,
	2    ' non-finite rows at depth ',K
	      DO II=1,N_NAN
	        I=NAN_IDX(II)
	        WRITE(LUER,'(A,I5,A,L2,A)',ADVANCE='NO')
	1      '   row',I,' steq_bad=',NSTEQ_BAD(I),' cols:'
	        JROW=0
	        DO J=1,N
	          IF(NMAT(I,J))THEN
	            JROW=JROW+1
	            IF(JROW .LE. 60)WRITE(LUER,'(I5)',ADVANCE='NO') J
	          END IF
	        END DO
	        IF(JROW .GT. 60)WRITE(LUER,'(A,I4)',ADVANCE='NO')
	1      ' +',JROW-60
	        WRITE(LUER,*)
	      END DO
	    END IF
	    IF(N_NAN .GT. MAX_PIN_REP)THEN
	      WRITE(LUER,'(A,I4)')'   non-finite values at depth ',K
	      DO II=1,N_NAN
	        I=NAN_IDX(II)
	        DO J=1,N
	          IF(NMAT(I,J))WRITE(LUER,'(A,I5,A,I5,A,ES24.16)')
	1        '     row',I,' col',J,' C_MAT=',C_MAT(I,J)
	        END DO
	        IF(NSTEQ_BAD(I))WRITE(LUER,'(A,I5,A,ES24.16)')
	1      '     row',I,' STEQ=',STEQ(I,K)
	      END DO
	      DESC='NANBLK_DIAG'
	      WRITE(LUER,*)'Error in CMF_BLKBAND_V3'
	      WRITE(LUER,*)'Non-finite block at depth',K
	      WRITE(LUER,*)'Setting fractional corrections to zero'
	      WRITE(LUER,*)'rows=',N_NAN
	      STEQ(:,K)=0.0_LDP
	      NDFAIL=NDFAIL+1
	      GOTO 500
	    END IF
	    IF(N_NAN .GT. 0)THEN
	      DO II=1,N_NAN
	        I=NAN_IDX(II)
	        C_MAT(I,1:N)=0.0_LDP
	        C_MAT(I,I)=1.0_LDP
	        STEQ(I,K)=0.0_LDP
	        NREPAIR=NREPAIR+1
	      END DO
	    END IF
!
	    CALL TUNE(1,'DGEEQU')
	    CALL DGEEQU(N,N,C_MAT,N,ROW_SF,COL_SF,
	1               ROW_CND,COL_CND,MAX_VAL,IFAIL)
	    CALL TUNE(2,'DGEEQU')
!
! edited 27-Nov-2026 (checklist WP-7b): DGEEQU's IFAIL was
! ignored -- a bad equilibration result fed garbage ROW_SF/COL_SF
! into the scaling below and the solve returned ok=T with a zeroed
! column. Count it as a failed depth like DGETRF below.
!
	    IF(IFAIL .NE. 0)THEN
	      DESC='DGEEQU_DIAG'
	      WRITE(LUER,*)'Error in CMF_BLKBAND_V3'
	      WRITE(LUER,*)'Unable to equilibrate at depth',K
	      WRITE(LUER,*)'Setting fractional corrections to zero'
	      WRITE(LUER,*)'IFAIL=',IFAIL
	      STEQ(:,K)=0.0_LDP
	      NDFAIL=NDFAIL+1
	      GOTO 500
	    END IF
	    DO J=1,N
	      STEQ(J,K)=STEQ(J,K)*ROW_SF(J)
              DO I=1,N
	        C_MAT(I,J)=C_MAT(I,J)*ROW_SF(I)*COL_SF(J)
	      END DO
	    END DO
!
! Item-1 [POP_AUDIT] census, part 2 (revised 08-Nov-2026): record the
! 1-norm of the equilibrated block for the DGECON condition estimate
! taken after DGETRF below. The per-column equilibrated extrema that
! used to print here are ~1 by DGEEQU construction and carried no
! information; ROW_CND/COL_CND/MAX_VAL from DGEEQU and the DGECON
! reciprocal estimate replace them. The RUNAWAY line is deferred until
! after DGETRF so it can carry rcond.
!
! edited 27-Nov-2026 (WP-7b): the equilibrated 1-norm is now
! always recorded, not only under POP_AUDIT -- DGECON below runs
! on every factored depth so the reciprocal condition estimate
! exists as solve-contract evidence, not only as diagnostics.
!
!
! edited 01-Dec-2026 (checklist: DIAG singular-depth pin-repair):
! snapshot the equilibrated block, then retry DGETRF after pinning.
! A zero pivot at column j means unknown j is unconstrained and the
! dependent equation sits in the unprocessed trailing rows; the pin
! replaces that equation (the row INDX(j) maps back to in the
! pristine block) with x_j=0 and the factorisation is retried.
! This is the depopulated-ion rank deficiency behind the E07 5d
! it3 abort (charge-conservation row linearly dependent once the
! Fe ladder collapsed at depth 5) -- x_j=0 is the correction the
! null direction can honestly hold, and each pin is reported.
! MAX_PIN_REP pins per depth, then the failed-depth contract
! below applies unchanged. Not flag-gated: a nonsingular block
! never enters the repair, so no healthy solve is altered.
! CN_ANORM moves inside the loop so DGECON's 1-norm belongs to
! the pinned block DGECON actually sees.
!
	    C_MAT0=C_MAT
	    STEQ0=STEQ(1:N,K)
	    NPREP=0
 480	    CONTINUE
	    CN_ANORM=0.0_LDP
	    DO JC=1,N
	      CN_T1=SUM(ABS(C_MAT(:,JC)))
	      CN_ANORM=MAX(CN_ANORM,CN_T1)
	    END DO
	    CALL TUNE(1,'DGERTF')
	    CALL DGETRF(N,N,C_MAT,N,IPIVOT,IFAIL)
	    CALL TUNE(2,'DGERTF')
	    IF(IFAIL .NE. 0)THEN
	      IF(NPREP .LT. MAX_PIN_REP)THEN
	        NPREP=NPREP+1
	        NREPAIR=NREPAIR+1
	        DO II=1,N
	          INDX(II)=II
	        END DO
	        DO II=1,IFAIL-1
	          J=IPIVOT(II)
	          ITMP=INDX(II)
	          INDX(II)=INDX(J)
	          INDX(J)=ITMP
	        END DO
	        JROW=INDX(IFAIL)
	        C_MAT0(JROW,1:N)=0.0_LDP
	        C_MAT0(JROW,IFAIL)=1.0_LDP
	        STEQ0(JROW)=0.0_LDP
	        C_MAT=C_MAT0
	        STEQ(1:N,K)=STEQ0
	        WRITE(LUER,'(A,I4,A,I4,A,I4)')
	1       ' CMF_BLKBAND: pivot repair pinned x',IFAIL,
	2       ' at row',JROW,' depth',K
	        GOTO 480
	      END IF
	      DESC='DGETRF_DIAG'
	      WRITE(LUER,*)'Error in CMF_BLKBAND_V3'
	      WRITE(LUER,*)'Unable to get solution at depth',K
	      WRITE(LUER,*)'Setting fractional corrections to zero'
	      WRITE(LUER,*)'IFAIL=',IFAIL
	      STEQ(:,K)=0.0_LDP
	      NDFAIL=NDFAIL+1
	      GOTO 500			!9999
	    END IF
!
! Item-1 [POP_AUDIT] census, part 3 (revised 08-Nov-2026,
! WP-7b 27-Nov-2026): C_MAT now holds the LU factors of the
! equilibrated block, so DGECON gives a real reciprocal 1-norm
! condition estimate (O(N^2), now run unconditionally). A failed
! DGECON means the estimate cannot be trusted -- count the depth
! as failed under the same contract as DGETRF. The RUNAWAY line
! stays opt-in under POP_AUDIT: it carries nflr, the
! unequilibrated column extrema, the DGEEQU scaling diagnostics
! and rcond. A colmin_u collapse or rcond -> 0 while nflr is
! large is the floor-pinned null-column signature (H1).
!
	    IF(.NOT. ALLOCATED(CN_WORK))THEN
!
! edited 27-Nov-2026 (WP-7b): DGECON's WORK array must be 4*N by
! the LAPACK spec; the POP_AUDIT-gated prototype allocated 2*N,
! which overflowed into the heap once DGECON ran on every depth.
!
	      ALLOCATE(CN_WORK(4*N),CN_IWORK(N),STAT=IOS)
	    ELSE
	      IOS=0
	    END IF
	    IF(IOS .EQ. 0)THEN
	      CALL DGECON('1',N,C_MAT,N,CN_ANORM,CN_RCOND,
	1     CN_WORK,CN_IWORK,CN_INFO)
	      IF(CN_INFO .NE. 0)THEN
	        DESC='DGECON_DIAG'
	        WRITE(LUER,*)'Error in CMF_BLKBAND_V3'
	        WRITE(LUER,*)'DGECON failed at depth',K
	        WRITE(LUER,*)'Setting fractional corrections to zero'
	        WRITE(LUER,*)'INFO=',CN_INFO
	        STEQ(:,K)=0.0_LDP
	        NDFAIL=NDFAIL+1
	        GOTO 500
	      END IF
	      IF(POP_AUDIT)THEN
	        WRITE(LUER,'(A,I4,A,I6,6(A,ES11.3))')
	1       ' RUNAWAY d=',K,' nflr=',NFLR,
	2       '  colmin_u=',CN_UMIN,' colmax_u=',CN_UMAX,
	3       ' row_cnd=',ROW_CND,' col_cnd=',COL_CND,' maxval=',MAX_VAL,
	4       ' rcond=',CN_RCOND
	      END IF
	    END IF
	    IF(WR_BA_INV)THEN
	      CALL WRITE_BCD_MAT(RUB,C_MAT,RUB,ROW_SF,COL_SF,IPIVOT,
	1              POPS(:,K),REPLACE_EQ,ZERO_STEQ,N,NION,DEPTH_INDX,'C')
	    END IF
!
! Now perform the solution.
!
	    CALL TUNE(1,'DGETRS')
	    CALL DGETRS(NO_TRANS,N,NSNG,C_MAT,N,IPIVOT,STEQ(1,K),N,IFAIL)
	    CALL TUNE(2,'DGETRS')
	    DO J=1,N
	      STEQ(J,K)=STEQ(J,K)*COL_SF(J)
	    END DO
	    IF(IFAIL .NE. 0)THEN
	      DESC='DGETRS_DIAG'
	      WRITE(LUER,*)'Error in CMF_BLKBAND_V3'
	      WRITE(LUER,*)'Unable to get solution at depth',K
	      WRITE(LUER,*)'Setting fractional corrections to zero'
	      WRITE(LUER,*)'IFAIL=',IFAIL
	      STEQ(:,K)=0.0_LDP
	      NDFAIL=NDFAIL+1
	    END IF
500	    CONTINUE
	  END DO
!
! edited 27-Nov-2026 (checklist WP-7b): the solve contract. A
! depth whose equilibration, factorisation, condition estimate
! or back-substitution failed already printed its own error and
! zeroed its correction -- FLAG now reports whether every depth
! solved, so ok=F reaches SOLVEBA_V13's stop path instead of
! certifying an incomplete grid.
!
	  FLAG=(NDFAIL .EQ. 0)
	  IF(NDFAIL .GT. 0)WRITE(LUER,'(A,I6,A,I6)')
	1   ' CMF_BLKBAND_V3: DIAG solve failed at',NDFAIL,
	2   ' of',ND,' depths'
!
! edited 01-Dec-2026: pin-repaired unknowns are reported so the
! restricted solves stay visible in OUTGEN without tripping the
! failed-depth contract.
!
	  IF(NREPAIR .GT. 0)WRITE(LUER,'(A,I6,A)')
	1   ' CMF_BLKBAND_V3: DIAG solve pin-repaired',NREPAIR,
	2   ' unknown(s) across depths'
          DEALLOCATE (C_MAT,C_MAT0,STEQ0,INDX,NAN_IDX,NMAT,NSTEQ_BAD,RUB)
	  CALL WR2D_V2(STEQ_STORE,N,ND,'STEQ_ARRAY','*',L_TRUE,16)
	  RETURN
	END SUBROUTINE CMF_DIAG_SOLVE
!
	END
