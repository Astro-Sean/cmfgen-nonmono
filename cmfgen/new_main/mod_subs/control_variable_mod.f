	MODULE CONTROL_VARIABLE_MOD
	USE SET_KIND_MODULE
!
! Altered : 13-Jan-2024 : Added MAX_NO_GREY_ITERATIONS
! Altered : 12-Aug-2022 : Added SN shock variables (following work by LUC.)
! Altered : 06-Jun-2022 : Added COMP_STEQ_T_EHB
! Altered : 14-Jul-2019 : R_PNT_SRCE, TEFF_PNT_SRCE, NC_PNT_SRCE, LOGICAL PNT_SRCE_MOD, USE_ELEC_HEAT_BAL (from osiris)
!                            Added to ibis 14-Aug-2019
! Altered : 17-Oct-2016 : H_CHK_OPTION replaces CHECK_H_ON_J.
! Altered : 01-Sep-2016 : TIME_SEQ_NO changed from integer to real.
! Altered : 15-Jun-2016 : NT_ITERATION_COUNTER added to this routine so that it is accessible by CMFGEN_SUB.
! Altered : 15-Feb-2015 : Added INSTANTANEOUS_ENERGY_DEPOSITION option (12-Jan-2015 on OSPREY[cur_cmf_gam])
! Incorporated: 02-Jan-2014: Changed to allow depth dependent profiles.
! Altered : 05-Apr-2011 : Added vriable R_GRD_REVISED (10-Feb-2011).
! Altered : 16-Jul-2010 : Added FIX_ALL_SPECIES variable.
! Altered : 23-Nov-2007 : LAM_SCALE_OPT included.
! Altered : 20-Feb-2006 : ABOVE_EDGE changed to LOGICAL from REAL(KIND=LDP)
! Altered : 29-Jan-2006 : Control variable fors relativistic transfer and time
!                          dependent statistical equilibrium equations installed.
!
! Set constants that are regularly used, and passed to subroutines.
!
	INTEGER, PARAMETER :: IZERO=0
	INTEGER, PARAMETER :: IONE=1
	INTEGER, PARAMETER :: ITWO=2
	INTEGER, PARAMETER :: ITHREE=3
	INTEGER, PARAMETER :: IFOUR=4
	INTEGER, PARAMETER :: IFIVE=5
	INTEGER, PARAMETER :: ISIX=6
	INTEGER, PARAMETER :: ISEV=7
	INTEGER, PARAMETER :: ITEN=10
!
	REAL(KIND=LDP), PARAMETER :: RZERO=0.0_LDP
	REAL(KIND=LDP), PARAMETER :: RONE=1.0_LDP
	REAL(KIND=LDP), PARAMETER :: RTWO=2.0_LDP
!
	LOGICAL, PARAMETER :: L_TRUE=.TRUE.
	LOGICAL, PARAMETER :: L_FALSE=.FALSE.
!
! Used to tack INPUT/OUPUT erros.
!
	INTEGER IOS
!
!*******************************************************************************
!
! Star and velocity specifications
!
	REAL(KIND=LDP) RP			!Stellar radius in units of 10^10 cm
	REAL(KIND=LDP) RMAX
	REAL(KIND=LDP) RMDOT
      	REAL(KIND=LDP) VRP,RN,VINF,EPPS1,GAMMA1
	REAL(KIND=LDP) LUM
	REAL(KIND=LDP) TEFF
	REAL(KIND=LDP) LOGG
	REAL(KIND=LDP) PRESSURE_VTURB
	REAL(KIND=LDP) RP2,VRP2,RN2,VINF2,EPPS2,GAMMA2
	REAL(KIND=LDP) CONS_FOR_R_GRID
	REAL(KIND=LDP) EXP_FOR_R_GRID
!
	INTEGER N_IB_INS			!Number of points for fine grid at inner boundary
	INTEGER N_OB_INS			!Number of points for fine grid at outer boundary
	INTEGER, PARAMETER :: NUM_V_OPTS=1
	CHARACTER*10 VEL_OPTION(NUM_V_OPTS)
!
! Parameters for VELTYPE=3 or VELTYPE=6 (STARPCYG_V2)
!
	REAL(KIND=LDP) SCL_HT,VCORE,VPHOT
	REAL(KIND=LDP) VINF1,V_BETA1,V_EPPS1
	REAL(KIND=LDP) V_BETA2,V_EPPS2		!VINF2 above
	INTEGER VELTYPE
!
! Variable Mdot parameters
!
	LOGICAL VAR_MDOT
	CHARACTER*80 VAR_MDOT_FILE
!
! Supernova variables
!
	REAL(KIND=LDP) RHO_ZERO			!Density at core in gm/cm^3
	REAL(KIND=LDP) RCUB_RHO_ZERO            !r^3 . density at core in (in 10^{-30} gm}
	REAL(KIND=LDP) N_RHO			!Exponent for density (+ve)
	REAL(KIND=LDP) DJDT_RELAX_PARAM         !Factor to assist inclusion of DJDT terms.
	REAL(KIND=LDP) SN_AGE_DAYS              !Age of SN in days.
	REAL(KIND=LDP) RMAX_ON_RCORE
	REAL(KIND=LDP) TIME_SEQ_NO              !Number of model in time sequence (need not be an integer).
!
	LOGICAL SN_MODEL
	LOGICAL SN_HYDRO_MODEL		!Use HYDRO model for SN input
	LOGICAL PURE_HUBBLE_FLOW        !Forces a pure Hubble flow
	LOGICAL INCL_RADIOACTIVE_DECAY	!Allow for radioactive decay.
	LOGICAL JGREY_WITH_V_TERMS 	!Include velocity terms when comuting T(grey).
	LOGICAL INCL_DJDT_TERMS         !Include DJDt terms in radiative transfer equation
	LOGICAL USE_DJDT_RTE            !Use the radiative transfer equation solver which includes DJDt terms
	LOGICAL USE_DR4JDT              !Explicitly difference Dr4JDt (rather than Dr3JDt)
	LOGICAL DO_CO_MOV_DDT		!Include comoving drivative in SE equations.
	LOGICAL DO_FULL_REL_OBS         !Include all relativistic terms in obs. frame computation.
	LOGICAL DO_FULL_REL_CMF         !Include all relativistic terms in CMF obs. frame computation.
!
! LUC: parameters to treat the SHOCK POWER in interacting supernova models
!
	LOGICAL INC_SHOCK_POWER        !Include shock power
	LOGICAL ADD_SHOCK_POWER_SLOWLY !Introduce the shock power slowly starting with scaling SHOCK_POWER_FAC_BEG
	LOGICAL SCL_PWR_BY_FCL         !Do we scale the shock_power by CLUMP_FAC?
	REAL(KIND=LDP)  SHOCK_POWER_FAC_BEG    !Initial scaling factor read from VADAT file
	REAL(KIND=LDP)  SHOCK_POWER_FAC        !Current scaling factor
	REAL(KIND=LDP)  PRESCRIBED_SHOCK_POWER !Value in erg/s of the desired power
	REAL(KIND=LDP)  VLOC_SHOCK_POWER       !Velocity at which we dump the shock power
	REAL(KIND=LDP)  DVLOC_SHOCK_POWER      !Gaussian width for the shock power deposition profile
!
! dev7, 13-Oct-2026: radius-space deposition alternative. On a
! non-monotonic V the velocity coordinate is multi-valued, so a shock
! cannot be located unambiguously by VLOC_SHOCK_POWER. RLOC > 0 (in
! 10^10 cm, the internal R units) deposits a Gaussian centred on that
! radius instead; the V-space path and its single-valued-V guard are
! then bypassed. RLOC<=0 selects the original V-space deposition.
!
	REAL(KIND=LDP)  RLOC_SHOCK_POWER       !Radius (1e10 cm) to dump shock power; <=0 = use VLOC
	REAL(KIND=LDP)  DRLOC_SHOCK_POWER      !Gaussian width (1e10 cm) for radius deposition
!
! Non thermal parameters
!
	LOGICAL TREAT_NON_THERMAL_ELECTRONS     !
	LOGICAL ADD_DEC_NRG_SLOWLY
	LOGICAL READ_NON_THERM_SPEC
	REAL(KIND=LDP) DEC_NRG_SCL_FAC_BEG
	REAL(KIND=LDP) DEC_NRG_SCL_FAC
	REAL(KIND=LDP) NT_OMIT_ION_SCALE        !Ion omitted if < NT_OMIT_ION_SCL*(largest ion pop.).
	REAL(KIND=LDP) NT_OMIT_LEV_SCALE        !Fractional pops omitted if < NT_OMIT_SCL
        REAL(KIND=LDP) NT_EMAX			!Maximum energy of non-thermal electrons
        REAL(KIND=LDP) NT_EMIN			!Minimum energy of non-thermal electrons
	INTEGER NT_NKT
	INTEGER NON_THERMAL_IT_CNTRL    !Controls how often we update the nonthermal electron distribution.
	INTEGER NT_ITERATION_COUNTER
	LOGICAL COMP_GREY_LST_IT        !Comput J(GREY) on last iteration [DEFAULT is TRUE].
	LOGICAL SCL_NT_CROSEC
	LOGICAL SCL_NT_ION_CROSEC
	CHARACTER(LEN=12) NT_SOURCE_TYPE
!
	REAL(KIND=LDP) MINIMUM_ISO_POP          !Minimum isotop population for included isotope.
!
	LOGICAL USE_J_REL
	LOGICAL USE_FORMAL_REL
! Defined default: DO_KNOP_REFRESH is evaluated before the VADAT
! read of USE_LAM_ES on some orderings, so the declaration must not
! leave the value undefined.
	LOGICAL :: USE_LAM_ES=.FALSE.
	LOGICAL INCL_REL_TERMS
	LOGICAL INCL_ADVEC_TERMS_IN_TRANS_EQ
	LOGICAL USE_OLD_MF_SCALING
	LOGICAL USE_OLD_MF_OUTPUT
!
! Used to revise the R_GRID automatically after each iteration.
!
	INTEGER, PARAMETER :: N_RG_PAR_MAX=4
	INTEGER N_RG_PAR
	REAL(KIND=LDP) RG_PAR(N_RG_PAR_MAX)
	LOGICAL REVISE_R_GRID
	LOGICAL R_GRID_REVISED
        LOGICAL INSTANTANEOUS_ENERGY_DEPOSITION
	CHARACTER(LEN=10) NEW_RGRID_TYPE
	CHARACTER(LEN=10) SN_T_OPTION
	CHARACTER(LEN=10) GAMRAY_TRANS
!
! Variables for including clumping under the assumption that the clumping
! occurs on scales much smaller than any of the transfer scales. Valid
! for the continuum --- likely to be invalid for lines due to the
! shortness of the SObolev length.
!
! CLUMP_FAC represents the fractional volume occupied by material. Thus its
! value is always less than unity. The remaining volume is assumed to be a
! vacuum. In practice we are assuming dense spherical shells separated by
! a vacuum.
!
	INTEGER, PARAMETER ::  N_CLUMP_PAR_MAX=6
	REAL(KIND=LDP) CLUMP_PAR(N_CLUMP_PAR_MAX)
	INTEGER N_CLUMP_PAR
	LOGICAL DO_CLUMP_MODEL
	CHARACTER(LEN=6) CLUMP_LAW
!
!************************************************************************
!
! IF GRID is TRUE, variables are interpolated directly on old grid.
!
	LOGICAL GRID
	LOGICAL INTERP_DC_SPH_TAU
	LOGICAL SET_LTE_AS_INIT_ESTIMATES
	LOGICAL DO_HYDRO
	LOGICAL DONE_HYDRO_REVISION
        LOGICAL AUTO_ADD_ION_STAGES
	LOGICAL AUTO_SMOOTH_POPS
	CHARACTER(LEN=10) DC_INTERP_METHOD
!
! Used when constructing the Temperature distribution on the first
! iteration.
!
	REAL(KIND=LDP) GREY_PAR
	REAL(KIND=LDP) T_INIT_TAU
	INTEGER  MAX_NO_GREY_ITERATIONS
	LOGICAL ITERATE_INIT_T
	LOGICAL T_MIN_BA_EXTRAP
	LOGICAL INTERP_T_ON_R_GRID
!
! Used to limit the temperature while iterating on T.
!
	REAL(KIND=LDP) T_MIN
!
! When you use the LTE option to set the departure coefficients, T_EXCITE_MIN
! is used in the outer region to set the escitation coefficient.

	REAL(KIND=LDP) T_EXCITE_MIN
!
! Indicates that the R grid for the NEWMODEL should be rad in from a file --
! ist is not computed.
!
	LOGICAL RDINR
!
! Reads in a modified from of STEQ_VALS so at to apply corrections to the populations.
! For debuggung purposes only.
!
	LOGICAL RDINSOL
!
! Controls for dynamic smoothing of the photoioization cross-sections, and for
! treating dielectronic lines.
!
	REAL(KIND=LDP) SIG_GAU_KMS
	REAL(KIND=LDP) FRAC_SIG_GAU
	REAL(KIND=LDP) CUT_ACCURACY
	REAL(KIND=LDP) VSM_DIE_KMS
	LOGICAL DIE_AS_LINE
	LOGICAL ABOVE_EDGE
!
! Variables for controlling the frequency grid.
!
	REAL(KIND=LDP) MIN_CONT_FREQ 		!Minimum continuum frequency.
	REAL(KIND=LDP) MAX_CONT_FREQ    	!Maximum continuum frequency.
	REAL(KIND=LDP) SMALL_FREQ_RAT 		!Fractional spacing for small frequencies'
	REAL(KIND=LDP) dFREQ_bf_MAX		!Maximum spacing close to bf edge.
	REAL(KIND=LDP) BIG_FREQ_AMP		!Amplification factor
	REAL(KIND=LDP) dV_LEV_DIS		!dV on low side of bound-free edge.
	REAL(KIND=LDP) AMP_DIS			!Amplification factor
	REAL(KIND=LDP) MIN_FREQ_LEV_DIS		!Minimum frequency for lev dissolution.
	LOGICAL RD_CONT_FREQ		!Read in cont. frequencies from file.
	INTEGER FREQ_GRID_OPTION	!Which frequency grid
!
	REAL(KIND=LDP) R_PNT_SRCE
	REAL(KIND=LDP) TEFF_PNT_SRCE
	INTEGER NC_PNT_SRCE
	LOGICAL PNT_SRCE_MOD
!
! Used to describe the Doppler lines profile, which is currently assumed
! to be constant at all depths.
!
	REAL(KIND=LDP) TDOP
	REAL(KIND=LDP) VDOP_FIX
	REAL(KIND=LDP) VTURB
	REAL(KIND=LDP) AMASS_DOP
	REAL(KIND=LDP) VTURB_MIN,VTURB_MAX,VTURB_POW
	REAL(KIND=LDP) VTURB_VEND
	LOGICAL FIX_DOP
	CHARACTER(LEN=10) VTURB_LAW
!
	REAL(KIND=LDP) DOP_PROF_LIMIT
	REAL(KIND=LDP) VOIGT_PROF_LIMIT
	REAL(KIND=LDP) V_PROF_LIMIT
	REAL(KIND=LDP) MAX_PROF_ED
	LOGICAL SET_PROF_LIMS_BY_OPACITY
	LOGICAL RD_STARK_FILE
	LOGICAL NORM_PROFILE
	CHARACTER(LEN=10) GLOBAL_LINE_PROF
!
! Variables used to define what transitions are neglected. Cut is
! presently by the gf value, and the lower level of the transition.
!
	REAL(KIND=LDP) GF_CUT
	REAL(KIND=LDP) AT_NO_GF_CUT
	INTEGER GF_LEV_CUT
	INTEGER MIN_NUM_TRANS
!
! Variables for treating lines simultaneously with the continuum.
!
	REAL(KIND=LDP) V_DOP
	REAL(KIND=LDP) MAX_DOP
	REAL(KIND=LDP) FRAC_DOP
	REAL(KIND=LDP) dV_CMF_PROF
	REAL(KIND=LDP) dV_CMF_WING
	REAL(KIND=LDP) ES_WING_EXT
	REAL(KIND=LDP) R_CMF_WING_EXT
	REAL(KIND=LDP) EXT_LINE_VAR
	REAL(KIND=LDP) ZNET_VAR_LIMIT
!
! Variables for controlling the frequency grid in the Observer's frame.
!
	REAL(KIND=LDP) OBS_PRO_EXT_RAT
	REAL(KIND=LDP) dV_OBS_PROF
	REAL(KIND=LDP) dV_OBS_WING
	REAL(KIND=LDP) dV_OBS_BIG
!
! Compute all photoionization cross-sections at all frequencies. If not,
! we assume thei value from an earlier frequncy. Saves considerable computational
! effort. DELV_CONT gives the maximum velocity separation in km/s between
! evaluations of the phot. cross-sections.

	REAL(KIND=LDP) DELV_CONT
	LOGICAL COMPUTE_ALL_CROSS
	LOGICAL COMPUTE_NEW_CROSS
	LOGICAL USE_FIXED_J
!
!***************************************************************************************
!
! Method to handle N moment (N_ON_J, MIXED, or G_ONLY)
!
	CHARACTER(LEN=6)  N_TYPE
	CHARACTER(LEN=10) J_CHK_OPTION
	CHARACTER(LEN=10) H_CHK_OPTION
	CHARACTER(LEN=10) XM_CHK_OPTION
!
! These insert extra points into the grid when solving for the radition field.
! These insertions are done internally, and do not directly effect the returned
! results. USed mainly with CMF_FLUX.
!
	REAL(KIND=LDP) DELV_FRAC_FG
	REAL(KIND=LDP) DELV_FRAC_MOM
!
! Indicate solution method used to ocmpute the Eddington factors by FG_J_CMF_V?.
! Options is usually INT/INS (or DIFF/INS).
!
	CHARACTER(LEN=10) FG_SOL_OPTIONS
!
! Indicates type of BA matrix (DIAG, TRIDIAG etc).
!
	CHARACTER(LEN=6)  METH_SOL
	CHARACTER(LEN=10) CMF_FORM_OPTIONS		!Used for formal solution.
	CHARACTER(LEN=10) NEG_OPAC_OPTION
	CHARACTER(LEN=12) TWO_PHOTON_METHOD
!
! Specifies method used to compute optical depth.
!
	CHARACTER(LEN=6)  METHOD
	CHARACTER(LEN=6)  LUM_FROM_ETA_METHOD
!
        REAL(KIND=LDP) OVER_FREQ_DIF
        REAL(KIND=LDP) WEAK_LINE_LIMIT
	REAL(KIND=LDP) WEAK_TAU_LINE_LIMIT
!
	LOGICAL WEAK_WITH_NET
        LOGICAL USE_WEAK_TAU_LIM
	LOGICAL OVERLAP
	LOGICAL NEW_VAR_STORAGE_METHOD
	INTEGER NUM_OF_WEAK_LINES    	!Counter in CMFGEN_SUB only
!
! Indicates whether how ALL lines are to be treated.
!
	CHARACTER*6 GLOBAL_LINE_SWITCH
	LOGICAL SET_TRANS_TYPE_BY_LAM
	LOGICAL DO_SOBOLEV_LINES
!
	REAL(KIND=LDP) FLUX_CAL_LAM_BEG
	REAL(KIND=LDP) FLUX_CAL_LAM_END
!
! FLUX_CAL_ONLY provides a method for computing the continuous spectrum
! only (i.e. no linearization or population corrections):
!    To get a BLANKETED spectrum FLUX_CAL_ONLY should be set to
!       TRUE and GLOBAL_LINE_SWITCH to BLANK
!    To get a pure UNBLANKETED spectrum FLUX_CAL_ONLY should be set to
!       TRUE and GLOBAL_LINE_SWITCH to SOB
!
	LOGICAL FLUX_CAL_ONLY
!
! Indicates whether lines treated in SOB and CMF mode are allowed for when
! constructing the observers frame grid.
!
	LOGICAL SOB_FREQ_IN_OBS
!
! Variables for computation of the continuum intensity
! using Eddington factors. This is separate to the "inclusion of
! additional points".
!
	LOGICAL EDD_CONT
	LOGICAL COMPUTE_EDDFAC
	LOGICAL EDD_LINECONT
	LOGICAL NO_VEL_FOR_CONTINUUM
!
! Indicate whether the atmosphere is to be treated in plane-parallel mode
!
	LOGICAL PLANE_PARALLEL_NO_V
	LOGICAL PLANE_PARALLEL
!
! Variables required for adding additional points into the depth
! grid. Allows an increase in program accuracy to overcome
! rapid ionization changes.
!
	REAL(KIND=LDP) ACC_FREQ_END
	INTEGER NPINS			!Points inserted for error calc.
        INTEGER ST_INTERP_INDX        !Interp from ST_INT.. to END_INTERP..
        INTEGER END_INTERP_INDX
        LOGICAL ACCURATE
	LOGICAL ALL_FREQ
	CHARACTER*10 INTERP_TYPE
!
! These two variables used only in CMFGEN_SUB.
!
	LOGICAL THIS_FREQ_EXT
        LOGICAL INACCURATE
!
! ND-DEEP to DEEP we use a quadratic interpolation scheme so as to try
! and preserve "FLUX" in the diffusion approximation.
!
	INTEGER DEEP
	REAL(KIND=LDP) ACC_EDD_FAC
!
! SUPPRESS_FCONV_IT1 (dev7, diagnostic-volume control). When TRUE, the
! per-frequency 'Possible error converging f - T1' warnings in
! COMP_J_BLANK are counted instead of written during great iteration 1,
! and CMFGEN_SUB prints a single count + max-residual line at the end of
! the iteration. Iteration 1 builds EDDFACTOR from FOLD=0 with
! unrelaxed populations, so the f fixed-point can exceed its pass cap at
! thousands of frequencies and flood OUTGEN. Warnings on later
! iterations (mid-run EDDFACTOR rebuilds) are unaffected. VADAT keyword
! [SUP_FCONV_IT1]; default TRUE, set F in VADAT to restore upstream
! per-frequency printing on iteration 1.
!
	LOGICAL SUPPRESS_FCONV_IT1
	LOGICAL :: FCONV_IT1_ACTIVE=.FALSE.
	INTEGER :: FCONV_SUPPRESSED_CNT=0
	REAL(KIND=LDP) :: FCONV_SUPPRESSED_MAX=0.0_LDP
!
! Census of f-iteration forced exits (all iterations, not just the
! iteration-1 suppressed set): an exit at the pass cap leaves an
! unconverged electron-scattering source in the rates, so it is counted
! rather than only warned about. Reset and reported once per great
! iteration next to the suppressed-count summary in CMFGEN_SUB.
!
	INTEGER :: FCONV_CAP_CNT=0
	REAL(KIND=LDP) :: FCONV_CAP_T1=0.0_LDP
!
! FCONV_CAP_IT_CNT / FCONV_CAP_IT_T1: the same census saved before
! the per-iteration reset in CMFGEN_SUB, so the values survive to
! the converged-exit gate later in the same great iteration. A
! nonzero count means some frequencies left the f/electron-
! scattering iteration at the pass cap this iteration -- an
! unconverged electron-scattering source in the rates used by the
! SE solve -- so CONV_EXIT_MET must hold the exit while it is set
! (a capped run is not converged). FCONV_SUPPRESSED_CNT stays
! excluded: the suppressed iteration-1 warnings are a SUBSET of the
! cap census, counted here already -- suppressing the per-frequency
! prints does not remove the physical event.
!
	INTEGER :: FCONV_CAP_IT_CNT=0
	REAL(KIND=LDP) :: FCONV_CAP_IT_T1=0.0_LDP
!
	LOGICAL EXTEND_FRM_SOL
	LOGICAL INSERT_FREQ_FRM_SOL
!
	REAL(KIND=LDP) ES_VAR_FAC
	LOGICAL MIXED_ES_VAR
!
!***********************************************************************************
! Variables for performing NG acceleration.
!
	INTEGER LAST_NG   		!Indicates iteration on which last
!                               	    NG acceleration occurred.
	INTEGER NEXT_NG   		!Indicates iteration on which next
!                                          NG acceleration is to occur.
	INTEGER IT_TO_BEG_NG       	!Iteration to beg NG acceleration
	INTEGER ITS_PER_NG  		!Iterations between NG accelerations.
	INTEGER NG_BAND_WIDTH      	!Number of depths to acclerate simultaneously
	REAL(KIND=LDP) VAL_DO_NG 		!Begin NG when MAXCH < VAL_DO_NG
	LOGICAL NG_DONE			!iIndicates successfull completion of NG
	LOGICAL NG_DO			!Switch on NG acceleration.
	LOGICAL DO_NG_VALIDITY_CHECK
!
! Variables for performing averaging of oscilating populations.
!
	INTEGER LAST_LAMBDA
	INTEGER LAST_AV
	INTEGER NEXT_AV
	INTEGER ITS_PER_AV
	INTEGER NUM_OSC_AV
	LOGICAL AVERAGE_DONE
	LOGICAL AVERAGE_DO
	LOGICAL UNDO_LAST_IT
!
! N_PAR is used to indicate how often the BA matrices should be incremented
! by BA_PAR. After the incrementation, the PAR matrices are zeroed.
!
	INTEGER N_PAR
	REAL(KIND=LDP) MAX_LAM_COR	!Maximum fractional change for Lambda iteration.
	REAL(KIND=LDP) MAX_LIN_COR	!Maximum fractional change for linearization.
	REAL(KIND=LDP) MAX_dT_COR       !Maximum allowed change in the temperature.
	REAL(KIND=LDP) MAX_CHNG_LIM
!
! Indicates how to scale the corections to the populations, so that
! populations don't go negative, and MAX_LIN_COR (or MAX_LAM_COR) is
! satisfied. Options are NONE, LOCAL, MAJOR, and GLOBAL.
! MAJOR is generally the preferred choice.
!
	CHARACTER(LEN=6)  SCALE_OPT
!
! Introduced Nov-2003 to limit LAMBDA changes prior to normal scaling of corrections.
! Option only has an effect if LAM_SCALE_OPT='LIMIT'
!
	CHARACTER(LEN=6)  LAM_SCALE_OPT
!
! Used to determine the accuracy with which the BA and BAION matrices are
! computed. 1.0D-10 < BA_CHK_FAC < 0.1. Smaller number means higher acuracy,
! but slower computation. Too large a value may affect convergence. Most
! models run with 1.0D-04. Basically updates to BA ignored if their effect
! on RJ is less than BA_CHK_FAC*RJ.
!
	REAL(KIND=LDP) BA_CHK_FAC
	LOGICAL INCLUDE_dSLdT
	LOGICAL NEW_LINE_BA
	INTEGER INDX_BA_METH_RD
!
! Variables for scaling the line cooling rates in oder that the radiative
! equilibrium equation is more consistent with the electron heating/cooling
! equation. The scaling is done when the line frequency is with a fraction
! of SCL_LINE_HT_FAC of the tmean frequency for the super-level under
! consideration. 0.5 is presently the prefered value.
!
! SCL_SL_LINE_OPAC effects the opacities to achieve consistency.
! SCL_LINE_COOL_RATES only modifies the line cooling rates to achieve consistency.
! Only one of these two options can be true at any one time.
!
	LOGICAL SCL_SL_LINE_OPAC
	LOGICAL SCL_LINE_COOL_RATES
	REAL(KIND=LDP) SCL_LINE_HT_FAC
	REAL(KIND=LDP) SCL_LINE_DENSITY_LIMIT
	REAL(KIND=LDP) EPS                    !If maximum fractional % change < EPS we terminate model
!
! Fix BA variation matrix if % change less than VAL_FIX_BA.
!
	REAL(KIND=LDP) VAL_FIX_BA
	INTEGER N_ITS_TO_FIX_BA
	INTEGER CNT_FIX_BA
	LOGICAL COMPUTE_BARDIN,COMPUTE_BA
	LOGICAL WRBAMAT,WRBAMAT_RDIN
!
! Indicates whether inverse of BA matrix should be output. This takes up
! disk space, but saves computaional effort, especially wen BA matrix is
! being held fixed.

	LOGICAL WR_BA_INV
	LOGICAL WR_PART_OF_INV
!
! Performs a lambda iteration if % change > VAL_DO_LAM
!
	REAL(KIND=LDP) VAL_DO_LAM
! MAXCH_CTRL is the current iteration's committed-change metric. Under
! DO_NONMONO_KNOP it is applied; otherwise it equals MAXCH, so the
! default path is unchanged. CMFGEN_SUB uses it for 50-percent gates.
! The converged exit deliberately gates on raw demanded MAXCH, not
! MAXCH_CTRL: a capped or held applied step can be small while the
! demanded correction stays large, so the applied metric must not
! release the exit (16-Oct-2026 audit).
	REAL(KIND=LDP) :: MAXCH_CTRL=0.0_LDP
	INTEGER CNT_LAM
	INTEGER RD_CNT_LAM
!
! VAL_ENTER_LAM / VAL_EXIT_LAM / N_STABLE_LAM (VADAT [LAM_ENTER],
! [LAM_EXIT], [LAM_N_STABLE]): hysteresis for the LAMBDA<->full mode
! switch. A full step enters LAMBDA only when MAXCH_CTRL exceeds
! VAL_ENTER_LAM; a LAMBDA sequence exits to full only after
! MAXCH_CTRL has stayed below VAL_EXIT_LAM for N_STABLE_LAM
! consecutive (unforced) iterations. CNT_STABLE_LAM counts the
! qualifying iterations. Defaults reproduce the old single
! threshold: both thresholds = LAM_VAL, N_STABLE_LAM=1.
!
	REAL(KIND=LDP) VAL_ENTER_LAM
	REAL(KIND=LDP) VAL_EXIT_LAM
	INTEGER N_STABLE_LAM
	INTEGER CNT_STABLE_LAM
!
! LAM_STALL_* (04-Dec-2026): warmup-stall verdict for the
! RD_LAMBDA phase. When the LAMBDA attractor floors above
! VAL_EXIT_LAM the stable-count handoff can never fire, and on a
! deck without BA_PROBE_LAM/NUM_LAM probing the warmup has no
! other exit -- it grinds to NUM_ITS or the wall clock
! (SN_B V8M15i 10d: 2400+ its flat at ~300% demand). The tracker
! counts calls since the last material MAXCH_CTRL low alongside
! a windowed-median leg of the same patience, and declares a
! stall once BOTH legs sit dead for LAM_STALL_N calls while the
! windowed median stays above the phase gate (VAL_EXIT_LAM in
! warmup, EPS post-handoff -- the tracker is stepped on every
! judged call once armed; edited 05-Dec-2026). LAM_STALL_STOP
! truncates NUM_ITS_TO_DO so the standard budget-exhausted write
! ends the run with the plateau state and the verdict visible in
! OUTGEN.
!
	INTEGER LAM_STALL_N	!no-progress calls before a stall is declared (0=off)
	LOGICAL LAM_STALL_STOP	!T: end the run on a declared stall
	REAL(KIND=LDP) LAM_STALL_LOW	!running material demand low water
	INTEGER LAM_N_FLAT	!calls since the last material low
	INTEGER, PARAMETER :: LAM_STALL_WLEN=48	!window buffer for the median leg
	REAL(KIND=LDP) LAM_STALL_WB(LAM_STALL_WLEN)	!recent demand ring
	INTEGER LAM_STALL_WPOS	!ring cursor
	INTEGER LAM_STALL_NW	!ring fill count
	REAL(KIND=LDP) LAM_STALL_MLOW	!running low of the windowed median
	INTEGER LAM_N_FLAT_M	!calls since the last material median low
	INTEGER LAM_N_STALL	!stall episodes declared (report edge)
	LOGICAL LAM_STALL_NOW	!latched verdict, read by CMFGEN_SUB
!
! LAM_STALL_KICK / LAM_STALL_KICK_N (05-Dec-2026, default off):
! candidate basin ejection on a stalled AND measured-stationary
! post-handoff verdict. The E07 5d run escaped its plateau only
! because an NG kick fired ~70 calls ahead of the stop bound --
! the >50% extrapolation forced a LAMBDA recondition whose
! undamped step detonated +414%, and the recovery re-contracted
! to exit. SOLVE_FOR_POPS runs the demote half of that chain
! (LAMBDA_ITERATION/COMPUTE_BA set, stability state cleared) and
! resets the stall accumulators. MECHANISM UNVERIFIED: the
! observed escapes bundled the NG band extrapolation with the
! forced LAMBDA call, so which ingredient ejected is undecided
! until the flag fires on a real dead plateau. The verdict is a
! progress-rate bound, so the fire gate additionally requires
! the STALL_STAT stationarity leg (LAM_STALL_STEP leg 3,
! rho_est >= 0.995/call on the windowed median); LAM_STALL_KICK_N
! bounds total ejections, after which LAM_STALL_STOP may still
! cap the run.
!
	LOGICAL LAM_STALL_KICK	!T: forced-LAMBDA demote on a stalled, stationary verdict
	INTEGER LAM_STALL_KICK_N	!max ejections before STOP may cap
	INTEGER LAM_N_KICK	!ejections fired this run
!
! LAM_STABLE_PROVEN (no VADAT key): latched copy of the stability
! proof CNT_STABLE_LAM >= N_STABLE_LAM represents. The live count is
! zeroed by the same stable-exit release that makes the next call
! non-LAMBDA, so a consumer that needs the proof on the released
! call (the JFNK hysteresis relief in SOLVE_FOR_POPS) cannot read it
! from the counter. Set wherever the count earns the threshold,
! cleared on the same instability resets that zero the count.
!
	LOGICAL LAM_STABLE_PROVEN
!
! HAS_LAGGED_FIELD (derived, no VADAT key): TRUE on the routes whose
! J update runs against a lagged radiation coupling field --
! DO_NONMONO_KNOP (FG I_NEXT and/or MOM J_NEXT stores),
! DO_SOB_FG_KNOP (FG store) and DO_NONMONO_SOB + USE_LAM_ES=F (MOM
! store). Set once in RD_CONTROL_VARIABLES after the auto-set rules
! that can rewrite USE_LAM_ES/DO_SOB_FG_KNOP. It gates the
! maturity-getter block and the field-readiness term of the
! DO_LAM_AUTO handoff; plain SOB+LAM_ES=T and the stock path carry
! no lagged field, so the flag stays F there.
!
	LOGICAL HAS_LAGGED_FIELD
!
! LAM_FIELD_NOT_READY (no VADAT key): per-call verdict set in
! SOLVE_FOR_POPS -- the coupled populations/radiation state is not
! mature enough to release unrestricted full iterations. On the
! lagged-field routes it is GS_POPS_HELD .OR. GS_FREEZE .OR.
! GS_RAW_IMMATURE .OR. N_MATURE < GS_REL_STABLE; under KNOP that
! reduces to the held/frozen terms the handoff already tested
! (GS_FREEZE covers the raw-immature/stability-window terms), while
! under SOB+LAM_ES=F and DO_SOB_FG_KNOP it is the only channel by
! which the field state reaches the handoff. Stays .FALSE. when
! HAS_LAGGED_FIELD is F.
!
	LOGICAL LAM_FIELD_NOT_READY
!
! LAM_FIELD_NOT_CONVERGED (no VADAT key): the strict per-call
! field verdict the converged exit reads. It is
! LAM_FIELD_NOT_READY plus, on the KNOP lagged-field route, the
! all-ray certification fold-in (rf_not_allconv). With
! KN_LAM_PARTIAL_HANDOFF=F both flags carry the fold -- the
! legacy behavior where one flag served both the handoff and
! the exit. With T the fold reaches only this flag, so a field
! mature by the share gates but not yet all-ray FULL can hand
! off while the exit keeps waiting for every ray. Recomputed
! every SOLVE_FOR_POPS call; .FALSE. without a lagged field.
!
	LOGICAL LAM_FIELD_NOT_CONVERGED
!
! LAM_FIELD_BLK (no VADAT key): once-per-streak latch for the
! SOLVE_FOR_POPS "stable count met but field not ready" OUTGEN
! diagnostic. Set when the first blocked call of a streak prints,
! cleared when the block clears or at the DO_LAM_AUTO handoff, so
! each blocked episode names its blocking term exactly once.
!
	LOGICAL LAM_FIELD_BLK
!
! FRESH_BA_EXIT (VADAT [FRESH_BA_EXIT], default F): when a LAMBDA
! sequence exits to a full step, force COMPUTE_BA and WRBAMAT for
! the next iteration so the full step runs against a Jacobian built
! from the current (post-LAMBDA) state instead of whatever matrix or
! inverse survived from before the LAMBDA window.
!
	LOGICAL FRESH_BA_EXIT
!
! BA_ENTER_RAW (VADAT [BA_ENTER_RAW], optional, default 1.0D30 =
! disabled) and BA_LAST_RAW: raw-demand gate on the LAMBDA->full
! merit exit. BA_LAST_RAW records the raw (pre-limitation) MAXCH of
! the most recent non-LAMBDA SOLVEBA call. On the non-monotonic
! paths (DO_NONMONO_SOB, DO_NONMONO_KNOP) the LAMBDA iterate can sit
! below LAM_EXIT while the BA
! direction is still non-contractive -- every admitted full step
! then demands a saturated ~1E5-1E7% decrease at the stiff inner
! cells and rebounds the SE residual several-fold (the
! lam_stable_exit/maxch_above_enter limit cycle). When the gate is
! enabled a merit exit is held while the last observed BA demand is
! still >= BA_ENTER_RAW; the NUM_LAM escape still fires, so each
! escape doubles as a probe that refreshes BA_LAST_RAW and re-opens
! the gate once the Newton direction contracts. Default leaves the
! schedule unchanged on every path.
!
! BA_PROBE_LAM (VADAT [BA_PROBE_LAM], optional, default 0 = off):
! while the raw-demand gate is holding, release one ordinary full
! step (bounded by BA_TRUST/resacc like any exit) once the hold has
! persisted for BA_PROBE_LAM LAMBDA calls. BA_LAST_RAW only
! refreshes on a non-LAMBDA call, so without a probe the gate can
! never learn that the BA direction has begun to contract -- the
! NUM_LAM escape is the only re-open channel. A failed probe
! demotes and resets CNT_LAM, so probing cannot spam; the probe
! cadence shortens NUM_LAM, it never extends it.
!
	REAL(KIND=LDP) BA_ENTER_RAW
	REAL(KIND=LDP) BA_LAST_RAW
! WP-7.3: outer-iteration index at which BA_LAST_RAW last refreshed
! (a non-LAMBDA, non-JFNK SOLVEBA call). The JFNK_GATE_REC record
! reports its age so the audit can measure how stale the gated
! demand value is at each admission (checklist jfnk.md WP-7.3).
	INTEGER BA_LAST_RAW_IT
	INTEGER BA_PROBE_LAM
!
! BA_DAMP_CAP (VADAT [BA_DAMP_CAP], optional, default 0 = off): when
! positive, a non-LAMBDA step whose raw correction demand saturates
! (MAXCH >= BA_SAT_RAW) is kept in full mode instead of demoted, and
! the next non-LAMBDA call's per-variable correction factor is
! clamped to MIN(MAX_LIN_COR,BA_DAMP_CAP) while BA_LAST_RAW stays
! saturated. A capped step still moves the model along the BA
! direction; the damped cap bounds each excursion to ~(BA_DAMP_CAP-1)
! while the demand is re-measured every call. Consecutive saturated
! steps are bounded by BA_SAT_LIM -- clamped to 8 in
! RD_CONTROL_VARIABLES when BA_DAMP_CAP is armed but BA_SAT_LIM is
! unset -- then ba_sat_demote fires. Residual acceptance stays
! active on every step. Optional so VADAT files without the key are
! unaffected.
!
	REAL(KIND=LDP) BA_DAMP_CAP
!
! Phased temperature release (VADAT [N_FULL_TREL] default 0=off,
! [T_REL_CHG] default 3.0): after a LAMBDA->full exit, keep FIXED_T
! set regardless of RD_FIX_T until N_ACC_FULL accepted non-LAMBDA,
! non-rejected, converged iterations have accumulated AND MAXCH_CTRL falls
! below T_REL_CHG, then restore RD_FIX_T. T_HELD_PHASE marks the
! hold as active; both are reset on (re)entry to LAMBDA. The hold
! lets the population Jacobian re-baseline after a LAMBDA window
! before temperature corrections resume.
!
	INTEGER N_FULL_TREL
	REAL(KIND=LDP) T_REL_CHG
	INTEGER N_ACC_FULL
	LOGICAL T_HELD_PHASE
	LOGICAL OLD_RD_LAMBDA
	LOGICAL RD_LAMBDA
	LOGICAL DO_LAMBDA_AUTO
	LOGICAL DO_GREY_T_AUTO
	LOGICAL DO_T_AUTO
	LOGICAL LAMBDA_ITERATION
	LOGICAL STOP_IF_BAD_PARAM
	LOGICAL STOP_IF_MAJOR_WARNING
!
! Variables for determining whether some populations are held fixed
! when the new populations are solved for.
!
	REAL(KIND=LDP) CON_SCL_T
	REAL(KIND=LDP) TAU_SCL_T
	LOGICAL RD_FIX_T,RD_FIX_IMP
	LOGICAL FIXED_T,FIXED_NE,FIX_IMPURITY
	LOGICAL VARFIXT
	LOGICAL DO_SRCE_VAR_ONLY
	LOGICAL FIX_ALL_SPECIES
	LOGICAL SET_POPS_D2_EQ_D1
	LOGICAL USE_ELEC_HEAT_BAL
	LOGICAL COMP_STEQ_T_EHB
!
	REAL(KIND=LDP) ADD_OPAC_SCL_FAC
 	LOGICAL ADD_ADDITIONAL_OPACITY
!
! Variable for specifying abundance set;
!
	CHARACTER(LEN=10) SOL_ABUND_REF_SET
!
! 
! Indicates whether level dissolution should be included in the model.
!
	LOGICAL DO_LEV_DISSOLUTION
!
	LOGICAL DIF		  	! Use diffusion approximation?
!
	LOGICAL INCL_ADIABATIC   	!Include adiabatic cooling
	LOGICAL INCL_CHG_EXCH		!Include charge exchange reactions.
	LOGICAL INCL_TWO_PHOT		!Include two-photon transitions
	LOGICAL INCL_RAY_SCAT           !Include Rayleigh scattering.
	LOGICAL INCL_PENNING_ION        !Include H/He Pening ionization
	LOGICAL LINEAR_ADV              !Comput derivatives using linear approximation.
!
	LOGICAL INCL_ADVECTION          !Include advection terms in rate equations.
	REAL(KIND=LDP)  ADVEC_RELAX_PARAM       !Allows advection terms to be added slowly
!
! Variables specifying computaion of e.s. souce function.
!
	LOGICAL COHERENT_ES
	LOGICAL RD_COHERENT_ES
	LOGICAL USE_OLDJ_FOR_ES
!
	REAL(KIND=LDP) TSTAR
	REAL(KIND=LDP) IC
!
! X-ray variables. XRAYS indicates whether or not to include X-ray emission
! from shocks in the wind? If FF_XRAYS is true, we assume the X-rays are
! generated by free-free proceses. If XRAY_SMOOTH_WIND is set, we factor out the
! effect of cluming when computing the effect of the X-ray emissivity.
!
	LOGICAL XRAYS
	LOGICAL ADD_XRAYS_SLOWLY
	LOGICAL FF_XRAYS
	LOGICAL XRAY_SMOOTH_WIND
!
! The shocks are characterized by up to 2 temperatures.
!
	REAL(KIND=LDP) FILL_FAC_XRAYS_1,T_SHOCK_1,V_SHOCK_1
	REAL(KIND=LDP) FILL_FAC_XRAYS_2,T_SHOCK_2,V_SHOCK_2
	REAL(KIND=LDP) FILL_FAC_X1_BEG,FILL_X1_SAV
	REAL(KIND=LDP) FILL_FAC_X2_BEG,FILL_X2_SAV
	REAL(KIND=LDP) SLOW_XRAY_SCL_FAC
	REAL(KIND=LDP) XRAY_EMISS_1,XRAY_EMISS_2
	REAL(KIND=LDP) VSMOOTH_XRAYS
!
	REAL(KIND=LDP) ALLOWED_XRAY_FLUX_ERROR       !Fractional error allowed before X-ray emissivties are scaled
        REAL(KIND=LDP) DESIRED_XRAY_LUM              !Desired X-ray luminosity (> 0.1 keV)
	LOGICAL SCALE_XRAY_LUM               !Indicates whether the X-ray emissivities will be scaled automatically.
!
	REAL(KIND=LDP) NU_XRAY_END
	REAL(KIND=LDP) DELV_XRAY
!
! Indicates number of time POPS array is to be written to scratch
! file per iteration.
!
        INTEGER RITE_N_TIMES
        PARAMETER (RITE_N_TIMES=1)
!
	INTEGER NLBEGIN
        LOGICAL NEWMOD
        LOGICAL WRITE_RVSIG
!
	CHARACTER(LEN=10) OUTER_BND_METH
	CHARACTER(LEN=10) INNER_BND_METH
!
	REAL(KIND=LDP) IB_STAB_FACTOR
	REAL(KIND=LDP) OUT_BC_PARAM_ONE
	REAL(KIND=LDP) REXT_FAC
	INTEGER RD_OUT_BC_TYPE
	INTEGER OUT_BC_TYPE
	LOGICAL RDTHK_CONT
	LOGICAL THK_CONT
	LOGICAL THK_LINE
	LOGICAL INCL_INCID_RAD
!
	LOGICAL LTE_MODEL
	LOGICAL SETZERO
	lOGICAL DO_POP_SCALE
	LOGICAL TRAPFORJ
	LOGICAL CHECK_LINE_OPAC
        LOGICAL SOBOLEV
        LOGICAL VERBOSE_OUTPUT
	LOGICAL WRITE_RATES
	LOGICAL WRITE_JH
!
! Non-monotonic velocity-field option (dev7). When TRUE, the code uses
! the Dessart, Audit & Hillier (2015, arXiv:1503.05463) approach for
! non-monotonic velocity fields: standard CMF formal solver with a
! Sobolev line treatment. VADAT keyword [DO_NONMONO_SOB]; default FALSE
! preserves the original code path. Requires GLOBAL_LINE=SOB (or NONE
! with all TRANS_*=SOB) and USE_LAM_ES=T; RD_CONTROL_VARIABLES aborts
! otherwise (03-Oct-2026).
!
	LOGICAL DO_NONMONO_SOB
!
! Non-local Sobolev coupling (dev7). When TRUE, and DO_NONMONO_SOB is
! also TRUE, the escape-probability line treatment adds the Rybicki &
! Hummer (1978, ApJ 219, 654) coupling between distant Sobolev points:
! photons emitted at one resonance are re-absorbed at a remote depth
! where the projected velocity along the ray matches. Implemented in
! SOB_RH_COUPLE (subs/sob_rh_couple.f) as a correction to ZNET_SIM.
! VADAT keyword [DO_NONLOC_SOB]; default FALSE preserves the local
! escape-probability path.
!
	LOGICAL DO_NONLOC_SOB
!
! DO_SOB_RH_EXTINCT (VADAT [DO_SOB_RH_EXTINCT], default T): when TRUE,
! SOB_RH_COUPLE multiplies each remote pair term by exp(-tau_chord),
! the continuum transmission along the chord between the two
! resonance points (Rybicki & Hummer 1978; Feldmeier & Nikutta 2006).
! Without it the two-point kernel treats every coupled pair as an
! unobstructed ray, so deep emitters pump optically thin outer cells
! at full strength; on m15_2p82d the uncorrected term exceeded the
! local mean intensity by ~1E8 and drove the population solve
! non-contractive (docs/audits/SOB_NONLOC_IT65_CRASH.md).  The path
! opacity is the continuum CHI at the line-group frequency;
! intermediate line resonances are a separate, still missing,
! shielding term.  Set FALSE only for A/B tests against the
! uncorrected kernel.  No effect unless DO_NONLOC_SOB is TRUE.
!
	LOGICAL DO_SOB_RH_EXTINCT
!
! ALLOW_SIGMA_UNDEF (dev audit F4, Oct-2026). When FALSE (default),
! RECOMPUTE_SIGMA_TRUE aborts if SIGMA_TRUE_CORE leaves any cell
! undefined (degenerate R spacing or a fully stagnant neighbourhood
! both return sigma=0, which silently marks the cell
! non-compressing and removes it from the compressing census). On
! a LAW-14 hydro grid an undefined cell signals a collapsed grid
! spacing, so the default is fail-closed. Set TRUE to downgrade
! the abort to the previous warning-only behaviour. VADAT keyword
! [ALLOW_SIGMA_UNDEF]; optional, and has effect only under
! DO_NONMONO_SOB or DO_NONMONO_KNOP.
!
	LOGICAL ALLOW_SIGMA_UNDEF
!
! Non-monotonic velocity-field option (dev7). When TRUE, COMP_J_BLANK
! calls FG_J_CMF_NONMONO_V1, the Knop et al. (2009) formal solver for
! non-monotonic velocity fields, in place of FG_J_CMF_V13. The solver
! keeps |GAM| in the generalized opacity and the signed coupling in a
! lagged source term, so compression zones (sigma < -1) transfer
! correctly. Both J-update modes are supported: USE_LAM_ES=T takes J
! from the formal solution (Lambda iteration); USE_LAM_ES=F calls
! MOM_J_CMF_NONMONO_V1, the non-monotonic VEF moment solver with the
! same chi_hat formalism. The stock MOM_J_CMF_V11 is never selected:
! its clamped SIGMA is inconsistent with the non-monotonic ray/moment
! solution. Mutually exclusive with DO_NONMONO_SOB. Requires
! GLOBAL_LINE=BLANK (or NONE with all TRANS_*=BLANK), LAM_SET=F, and
! INC_GRID=F; RD_CONTROL_VARIABLES aborts otherwise (03-Oct-2026).
! VADAT keyword [DO_NONMONO_KNOP]; default FALSE preserves the
! original code path.
!
	LOGICAL DO_NONMONO_KNOP
!
! KN_NO_GAIN (18-Oct-2026). When TRUE, and
! DO_NONMONO_KNOP is also TRUE, CMFGEN_SUB floors CHI at CHI_SCAT
! after the stock NEG_OPAC fixups. The SRCE_CHK/ESEC_CHK floors
! can leave total CHI below CHI_SCAT, which makes the source
! coefficient sum (CHI_SCAT+|GAM|/dLOG_NU)/(CHI+|GAM|/dLOG_NU)
! exceed 1 -- the cell is a net photon amplifier. FG_J_CMF_V13
! is bounded because nothing carries across great iterations, but
! the KNOP solver recycles the amplified intensity through the
! lagged I_P/I_M_DEPTH_NEXT store, so the gain compounds every
! iteration (8.6x/iter observed in , all in the 18.6 um line
! region). Flooring CHI at CHI_SCAT keeps every source coefficient
! sum <= 1, so the lagged map is non-expanding in the sup norm.
! The cost is suppressed stimulated-emission (maser) amplification
! at those frequencies -- acceptable, since the inversions sit on
! high-n Rydberg / intra-n far-IR levels (HI n=9-18, O IV-VI)
! overpopulated by the recombination cascade on transient iterates.
! VADAT keyword [KN_NO_GAIN]; forced TRUE under DO_NONMONO_KNOP in
! RD_CONTROL_VARIABLES (08-Nov-2026). The flag only acts under
! KNOP, so non-KNOP (stock) runs are unchanged.
!
	LOGICAL KN_NO_GAIN
!
! Census for the KN_NO_GAIN floor, accumulated in CMFGEN_SUB across
! the frequency loop and reported once per great iteration.
! KN_NOGAIN_DMIN uses a large sentinel for "no depth floored".
!
	INTEGER :: KN_NOGAIN_CNT=0
	INTEGER :: KN_NOGAIN_DMIN=1000000000
	INTEGER :: KN_NOGAIN_DMAX=0
	REAL(KIND=LDP) :: KN_NOGAIN_RMAX=0.0_LDP
	REAL(KIND=LDP) :: KN_NOGAIN_NU=0.0_LDP
!
! N_LAM_RWARM: forced LAMBDA iterations at process start when
! DO_NONMONO_KNOP=T. The Gauss-Seidel I_NEXT arrays in
! FG_J_CMF_NONMONO_V1 are process-local and are re-zeroed on every
! requeue; this forces LAMBDA for the first N_LAM_RWARM great
! iterations of each process so a BA step is never taken against a
! stale (zeroed) I_NEXT. Skipped when a mature FGINEXT_GS checkpoint
! restored the field. VADAT keyword [N_LAM_RWARM]; default 4, 0
! disables.
!
	INTEGER N_LAM_RWARM
!
! MOM_TRIAL_MIN (default 30): first frozen iteration at which the
! marginal-release path may attempt a resacc-gated BA step. A MOM
! lagged field that is frozen only on the marginal drift terms (no
! capped writes, no runaway cell, >50% drift confined to <1% of
! cells, negJ/quar fractions bounded) is mature enough to try a BA
! step: DO_BA_RES_ACC arms the residual acceptance on that call and
! rolls the step back if the SE residual grows, so the trial cannot
! silently damage the model. N_FROZEN keeps counting through the
! trial, so KNOP_STALL_MAX still bounds a run that never matures.
! Set <=0 to disable marginal release. Without DO_BA_RES_ACC the
! trial never fires -- an unchecked BA step on a marginal field is
! exactly the failure the gate exists to prevent.
! VADAT keyword [MOM_TRIAL_MIN].
!
	INTEGER MOM_TRIAL_MIN
!
! FG_TRIAL_MIN (default 30, 0 disables): frozen-iteration count that
! arms the FG-only marginal-release trial in SOLVE_FOR_POPS (W8,
! 17-Oct-2026). Under USE_LAM_ES=T MOM never ran so MOM_TRIAL can
! never fire; this arm releases a damped LAMBDA probe (T1=GS_LAM_CAP)
! once the share-gated FG gate shows no immaturity and no UNSAFE
! census and the resacc snapshot is armed. Accepted trials refund
! N_FROZEN to FG_TRIAL_MIN; rejected trials keep the clock.
! VADAT keyword [FG_TRIAL_MIN].
!
	INTEGER FG_TRIAL_MIN
!
! FG_TRIAL_CHURN (default 0.0 = off): multiplier on the store-churn
! bulk bound that lets the FG-only trial arm when churn is the ONLY
! remaining GS_FG_IMMATURE driver. The lagged-map fixed point can
! sit 0.2-0.3% of cells above 50% per sweep while the bad-cell share
! and residual are already inside their bounds nbad frac 4-8E-4 < 1E-3 but churn 1.3-2.1E6 of 6.5E8 cells ~ 2-3x
! the bound) -- a flat boolean veto then holds populations forever.
! With FG_TRIAL_CHURN > 0 a trial may fire when the cured gate is
! clean except GS_NCONV_ALL <= FG_TRIAL_CHURN*MAX(50,GS_NTOT/1000);
! the same resacc net judges the probe, so a churning-field release
! that re-poisons rolls back like any other rejected trial.
! VADAT keyword [FG_TRIAL_CHURN].
!
	REAL(KIND=LDP) FG_TRIAL_CHURN
!
! FG_TRIAL_CHURN_MIN (default 3): consecutive churn-marginal calls
! (gate immature only via store churn, inside the FG_TRIAL_CHURN
! factor) before the churn arm may release a trial. The arm uses
! its own streak rather than N_FROZEN -- releases refund the
! freeze clock, so a churn-only hold never reaches FG_TRIAL_MIN on
! the field class this arm exists for. 0 disables the arm.
! VADAT keyword [FG_TRIAL_CHURN_MIN].
!
	INTEGER FG_TRIAL_CHURN_MIN
!
! GS_SETTLE_TOL (default -1 = off): settle-asymptote tolerance for
! the KNOP maturity gate. The argmax-jitter classification
! (MOM_GS_CLS/FG_GS_CLS) distinguishes a period-2 limit cycle of the
! composite map from a genuinely moving field; with a positive
! tolerance, a 'cycle' floor at or below it no longer refreezes the
! field on the store-churn term alone. Drift above the tolerance
! still forces LAMBDA and every GS_UNSAFE backstop stays live.
! VADAT keyword [GS_SETTLE_TOL].
!
	REAL(KIND=LDP) GS_SETTLE_TOL
!
! GS_FREEZE_LIM (default 0 = disabled): no-progress great iterations
! spent in the KNOP forced-LAMBDA freeze before SOLVE_FOR_POPS
! stops the model as non-convergent. The count survives the
! release/refreeze cycle -- it resets only when a release makes
! real demand progress, not at every release the way N_FROZEN
! does. The freeze itself stays uncapped -- a field that cannot
! mature must not take BA steps -- but a run that never matures
! should fail loudly rather than burn requeues and report as a
! completed model. Independent of this
! key, SOLVE_FOR_POPS publishes the freeze state to the GS_STATE
! file each call so the job wrapper can apply its own limit.
! VADAT keyword [GS_FREEZE_LIM]. Under DO_NONMONO_KNOP an absent
! key auto-sets 300 (edited 20-Oct-2026); an explicit
! value, including 0 = off, is respected.
!
	INTEGER GS_FREEZE_LIM
!
! GS_TRIAL_LIM (default 15): accepted resacc-gated trial releases the
! marginal MOM path may take between raw-mature sweeps. An accepted
! trial refunds the freeze clock -- N_FROZEN resets to MOM_TRIAL_MIN
! -- because the field demonstrated the marginal state and the resacc
! net committed the step: real progress the GS_FREEZE_LIM /
! KNOP_STALL watchdogs should not count against the run. Rejected
! releases do not refund, so a churning run still hits the stall
! limit. At GS_TRIAL_LIM accepted trials the marginal-release path
! is vetoed; the freeze resumes and the stall limit applies as
! before. Set <=0 to disable the refund entirely (N_FROZEN then
! counts every frozen iteration, restoring the original behaviour).
! VADAT keyword [GS_TRIAL_LIM].
!
	INTEGER GS_TRIAL_LIM
!
! GS_RELEASE_LIM (default 0 = disabled): total rejected trial
! releases (N_TRIALS_REJ) before SOLVE_FOR_POPS stops the model as
! non-convergent. An accepted release refunds N_FROZEN, so the
! freeze->release->refreeze cycle can run forever under
! GS_FREEZE_LIM alone; rejected releases are counted nowhere else.
! VADAT keyword [GS_RELEASE_LIM].
!
	INTEGER GS_RELEASE_LIM
!
! GS_REL_NOPROG_LIM (default 0 = disabled): releases that produced
! no demand progress or that re-poisoned the field (N_REL_NOPROG)
! before SOLVE_FOR_POPS stops the model as non-convergent. The
! release/refreeze limit cycle resets the consecutive counters at
! every release, so this cumulative count reaches its bound first
! on the -class alternation. VADAT keyword
! [GS_REL_NOPROG_LIM]. Under DO_NONMONO_KNOP an absent key
! auto-sets to 10; explicit VADAT values are respected.
!
	INTEGER GS_REL_NOPROG_LIM
!
! GS_REL_STABLE (default 1): consecutive sweeps that must pass the
! KNOP maturity gate before SOLVE_FOR_POPS releases the population
! update. A single mature-looking sweep can be a coincidence of the
! churning field -- a release on one marginal sweep lets the update
! re-poison the field and the freeze/release cycle repeats without
! converging. Requiring a stable streak confirms the lagged field
! is a fixed point before the populations move. VADAT keyword
! [GS_REL_STABLE].
!
	INTEGER GS_REL_STABLE
!
! GS_DRIFT_DIAG (default FALSE): opt-in per-iteration field-drift
! diagnostic in SOLVE_FOR_POPS. Prints, for both the ray (FG) and
! moment (MOM) lagged stores, the three drift quantities the
! maturity gate consumes separately -- raw sweep drift (fresh
! solve vs stored field, unrelaxed), refresh residual, and the
! retained-field delta of the committed store -- plus the adaptive
! relaxation factor, residual-history state, drift argmax cell,
! censuses, and freeze/release state. Diagnostic only; no solver
! state is changed. Exists because the headline GS_MAXCHG channel
! silently switches semantics across the iteration (sweep drift
! before the refresh, refresh residual after it), so a single
! number cannot show raw vs relaxed progress. VADAT keyword
! [GS_DRIFT_DIAG].
!
	LOGICAL GS_DRIFT_DIAG
!
! POP_AUDIT (default FALSE): opt-in per-iteration species/ion/level
! population census printed at the end of SOLVE_FOR_POPS, after the
! committed POPS are final for the call. For every present species
! it sums the super-level rows of each model ion plus the terminal
! ion's single density row, compares the total with POP_SPECIES
! (the right-hand side the species-conservation equation at
! EQ_SPECIES enforces), and flags negative or non-finite values,
! ion-sum vs DXzV mismatch, and the conservation residual per
! species and depth. Optional per-level dump adds level fraction,
! LTE population and departure coefficient b=n/n_LTE from
! ATM(ID)%XzVLTE. Diagnostic only; reads POPS and module data,
! changes nothing. Filters are index based so any species or
! ionization stage can be isolated without species-specific code:
! [POP_AUDIT_SPEC] = species index (0 = all), [POP_AUDIT_ION] =
! ionization-stage index within the species (0 = all; stage 1 is
! the lowest ionization stage, the last stage is the terminal ion),
! [POP_AUDIT_D] = depth index (0 = all depths), [POP_AUDIT_LEV] =
! per-level detail for the filtered ions (default FALSE). VADAT
! keywords [POP_AUDIT], [POP_AUDIT_SPEC], [POP_AUDIT_ION],
! [POP_AUDIT_D], [POP_AUDIT_LEV].
!
	LOGICAL POP_AUDIT
	LOGICAL POP_AUDIT_LEV
	INTEGER POP_AUDIT_SPEC
	INTEGER POP_AUDIT_ION
	INTEGER POP_AUDIT_D
!
! GS_REL_N (default 1): number of consecutive LAMBDA iterations
! after a GS-freeze release that keep the near-mature correction
! cap. The first released step carries the deferred correction
! accumulated while pops were held; the following steps still see a
! field re-lagging to the moved populations, so they stay damped
! too. Only LAMBDA steps are damped -- BA steps are covered by the
! residual-acceptance net. VADAT keyword [GS_REL_N].
!
	INTEGER GS_REL_N
!
! GS_RAW_MATURE (default FALSE): require the raw FG sweep max change
! to pass GS_MATURE_TOL for a sweep to count toward the GS_REL_STABLE
! release streak. The default bulk rule can mark a sweep mature while
! the max-norm is still ~5E-2 (a small fraction of cells above
! tolerance); releasing on that let the first unheld step re-poison
! the field (se_res -> 2E31). With the flag
! set, a bulk-pass-but-max-high sweep resets the consecutive count --
! release then waits for a genuinely quiet field. Opt-in: the bulk
! exception remains the default release discriminator. VADAT keyword
! [GS_RAW_MATURE].
!
	LOGICAL GS_RAW_MATURE
!
! GS_PRECOND (default FALSE standalone; auto-set TRUE under
! DO_NONMONO_KNOP, explicit F respected): population-precondition
! gate on the freeze decision in SOLVE_FOR_POPS. The hold/freeze
! machinery assumes the entered populations are close enough to
! convergence that holding them lets the lagged field settle; on
!  the hold was applied at ~1E10% demanded correction --
! far outside the SE linearization -- and the release/refreeze
! cycle never moved the demand. When the entry MAXCH (the
! previous call's demand) exceeds GS_PRECOND_MAX (default
! 1.0E+03 percent) the freeze is postponed for that call so a
! live LAMBDA update keeps working the demand down.
! GS_PRECOND_LIM (default 0 = disabled) bounds consecutive
! preconditioned calls before the model stops as non-convergent.
! VADAT keywords [GS_PRECOND], [GS_PRECOND_MAX], [GS_PRECOND_LIM].
!
	LOGICAL GS_PRECOND
	REAL(KIND=LDP) GS_PRECOND_MAX
	INTEGER GS_PRECOND_LIM
!
! JFNK_CPL_RELWAIT (default FALSE): hold the coupled JFNK tier during
! the GS release window. The first live iterations after a freeze
! carry the deferred SE correction and a field re-lagging to moved
! populations; admitting JFNK-CPL there couples a marginal field to a
! perturbative solve (admitted on the release call,
! GMRES stagnated, and the fallback step re-poisoned the field).
! When TRUE, an otherwise-admitted coupled call inside the damped
! window (N_REL_SINCE <= GS_REL_N) is deferred and falls to the
! frozen tier or plain SOLVEBA. Note: with GS_REL_N very large the
! coupled tier never admits -- intended for configs that use a
! short damp window. Policy change: alters admission timing.
! VADAT keyword [JFNK_CPL_RELWAIT].
!
	LOGICAL JFNK_CPL_RELWAIT
!
! JFNK_REL_REACH_MAX (default 5): consecutive reach-gate skips after
! which the SOB stable-LAMBDA relief stops relaxing JFNK_GATE_NREQ.
! The relief exists to let the frozen tier fire at all under SOB, but
! the frozen tier cannot reduce a radiation-pinned residual, so once
! the reach gate has rejected a run of admissions the relief defers
! to the outer BA/LAMBDA loop. 0 = never suppress (pre-17-Oct-2026
! behaviour). VADAT keyword [JFNK_REL_REACH_MAX].
!
	INTEGER JFNK_REL_REACH_MAX
!
! JFNK_FRZ_FAIL_LIM (default 0 = off): consecutive frozen-tier
! admissions that end without a committed Newton step before the
! admission gate holds JFNK on the caller's SOLVEBA path. This is a
! cost control, not a convergence criterion: the fixed-T population
! residual can remain unreachable even when GMRES and its
! preconditioner are behaving correctly. JFNK_FRZ_FAIL_HOLD (default
! 10) is the number of eligible frozen calls spent in SOLVEBA before
! one probe admission is allowed again. VADAT keywords
! [JFNK_FRZ_FAIL_LIM], [JFNK_FRZ_FAIL_HOLD].
!
	INTEGER JFNK_FRZ_FAIL_LIM
	INTEGER JFNK_FRZ_FAIL_HOLD
!
! DO_KNOP_REFRESH: per-ray Knop refresh (Oct-2026). When TRUE and
! DO_NONMONO_KNOP=T, CMFGEN_SUB calls FG_KNOP_REFRESH_V1 after each
! frequency sweep to converge the compressing-branch wavelength
! coupling internally (alternating-direction per-ray re-solve on the
! sweep-captured opacities), replacing the one-frequency-bin-per-
! great-iteration lag that prevented GS maturity. VADAT keyword
! [DO_KNOP_REFRESH]; default DO_NONMONO_KNOP (set FALSE to recover
! the lagged behaviour for A/B tests). Initialized FALSE so the
! SET_MOM_RF_DIR_OPT wiring that runs before the VADAT read sees a
! defined value; the effective value is re-wired after USE_LAM_ES
! is read (rd_control_variables.f).
!
	LOGICAL :: DO_KNOP_REFRESH=.FALSE.
!
! MOM_RF_GS_DESC (default FALSE): on descending MOM_KNOP_REFRESH
! passes, compressing depths read the live J_NEXT_FRQ(,L+1) --
! updated this pass -- instead of the frozen pass-start snapshot.
! True Gauss-Seidel propagation along the red-to-blue compressing
! characteristic; the snapshot caps that propagation at one bin per
! pass. VADAT keyword [MOM_RF_GS_DESC].
!
! MOM_RF_KEEPNEG (default TRUE): cells whose MOM solution hit a
! post-solve repair (significant negJ, non-finite or runaway
! rejection) keep the previous J_NEXT_FRQ iterate instead of storing
! the repaired value, so the lagged read is not reseeded with repair
! noise. VADAT keyword [MOM_RF_KEEPNEG].
!
	LOGICAL MOM_RF_GS_DESC
	LOGICAL MOM_RF_KEEPNEG
!
! MOM_GATE_BULK (default TRUE): judge MOM lagged-field maturity by
! the fraction of cells still moving (nbad5/nbad50 vs NTOT, capped
! writes, max change vs GS_UNSAFE_TOL, negJ fraction <10%) instead
! of the max-norm + any-negJ test that permanently freezes BA on
! strongly compressed grids. Mirrors the FG-side bulk criterion.
! VADAT keyword [MOM_GATE_BULK].
!
	LOGICAL MOM_GATE_BULK
!
! PRINT_KNOP_DEBUG (default FALSE): verbose Knop-solver diagnostics
! in OUTGEN -- currently the O(NP*NI) I_NEXT depth-mapping table.
! The mapping check itself always runs once per grid build and
! reports an ERROR on anomalies; the flag only controls the table
! print.
!
	LOGICAL PRINT_KNOP_DEBUG
!
! DO_NONMONO_FREQ_MATCH (default FALSE; auto-set TRUE under
! DO_NONMONO_KNOP when the VADAT key is absent): at compressing
! points the lagged upwind frequency is rematched to the bin the
! photon actually occupies one cell upwind, n = |GAM|*ds/dln(nu)
! bins, instead of always the adjacent bin. The frequency
! derivative then spans n*dln(nu), which is what the discretization
! needs when the per-cell Doppler shift exceeds one grid bin (the
! oscillatory-eigenvalue regime of Ceulemans et al. 2025, JQSRT).
! Implemented in FG_J_CMF_NONMONO_V1 and MOM_J_CMF_NONMONO_V1;
! expanding cells and the monotonic path are unchanged. VADAT
! keyword [DO_NONMONO_FREQ_MATCH].
!
	LOGICAL DO_NONMONO_FREQ_MATCH
!
! MOM_GAM_PIN (default TRUE): in MOM_J_CMF_NONMONO_V1 the lagged
! comoving-gradient factors (GAM_FAC_PREV, GAMH_FAC_PREV, boundary
! PSIPREV, EPS_PREV) are evaluated with the current frequency's
! Eddington factors, so the explicit upwind weight equals the
! implicit diagonal weight and the lagged map cannot gain through a
! PSIPREV/PSI ratio. VADAT keyword [MOM_GAM_PIN].
!
	LOGICAL MOM_GAM_PIN
!
! MOM_LAG_BND (default TRUE): per-row bound on the lagged frequency
! source in MOM_J_CMF_NONMONO_V1. Where a row's lagged coupling
! weight exceeds its diagonal excess TB-|TA|-|TC|, the lagged RHS
! contribution is scaled down so the lagged fixed-point map stays
! non-expansive row by row. VADAT keyword [MOM_LAG_BND].
!
	LOGICAL MOM_LAG_BND
!
! MOM_ABS_FLR (default 0.0 = off): lower bound on the absorption
! fraction 1-COH in the MOM_J_CMF_NONMONO_V1 diagonal. ESEC>=CHI
! cells otherwise lose their only J-independent diagonal weight, so
! MOM_LAG_BND nulls their lagged source entirely and the row can
! slosh between clipped and unclipped states instead of converging.
! A small floor (~1D-3) keeps a physical absorption anchor.
! VADAT keyword [MOM_ABS_FLR].
!
	REAL(KIND=LDP) MOM_ABS_FLR
!
! MOM_H_IMPL (default FALSE): add |VB|+|VC| -- the magnitude of the
! lagged upwind-H midpoint couplings -- to the MOM_J_CMF_NONMONO_V1
! diagonal. The H channel is then paid for as implicit weight: the
! row is damped against neighbour and lagged reads, and the
! MOM_LAG_BND excess grows by the same amount so less of the lagged
! source is clipped. Targets the KNOP shock-cell stall where
! clipped rows (zero diagonal excess) oscillate between their
! clipped and unclipped fixed points. VADAT keyword [MOM_H_IMPL].
!
	LOGICAL MOM_H_IMPL
!
! MOM_XM_POS (default TRUE): bound the net lagged debit at each
! interior row of MOM_J_CMF_NONMONO_V1 by the row's local source
! balance, so the assembled RHS cannot go negative. Targeted at the
! it57 signature XM_SAVE<0 at compressing absorption-dominated
! cells. VADAT keyword [MOM_XM_POS].
!
	LOGICAL MOM_XM_POS
!
! MOM_NUSOLV (default FALSE): after each MOM refresh pass, re-solve
! the captured row equations with the upwind-J term implicit along
! each depth's frequency chain (chains plus the sign-flip rings the
! lagged map stalls on). Targets the bounded-noncontraction class
! measured on the m15 compressing flow (lamesF arm): the sweep's
! lagged coupling direction gets an exact per-depth solve instead
! of iteration at rho~1. VADAT keyword [MOM_NUSOLV].
!
	LOGICAL MOM_NUSOLV
!
! MOM_BLKGMRES (default FALSE): after each MOM refresh pass, solve
! the captured wavelength-depth system in one matrix-free GMRES
! solve. The depth tridiagonal terms and sign-keyed upwind
! wavelength coupling are implicit together; lagged H, EPS scatter,
! source functions and boundary closures stay outer-iteration data.
! Diagnostic solver key. VADAT keyword [MOM_BLKGMRES].
!
	LOGICAL MOM_BLKGMRES
!
! MOM_AUG_RES (default FALSE): augmented-residual diagnostic for
! the non-monotonic moment solver. Captures the H-row and
! lagged-term coefficients alongside the NU_* row equations and,
! at each MOM_KNOP_REFRESH_V1 exit, evaluates the residual of the
! full coupled J+H equations on the committed J_NEXT_FRQ and
! H_NEXT_FRQ fields. Reports RESID_IMPLEMENTED (the equations as
! assembled, every stabiliser active) and RESID_TARGET (the same
! rows with the equation-changing stabilisers removed) separately
! for the moment and H rows. Read-only: no solver state changes.
! Diagnostic key. VADAT keyword [MOM_AUG_RES].
!
	LOGICAL MOM_AUG_RES
!
! MOM_FAC_RLX (default 0.25, was 1.0 = off): under-relaxation
! weight for the Eddington-factor update between great iterations
! in MOM_J_CMF_NONMONO_V1 -- with pops held, the formal-solve factor
! snap is the only channel moving the lagged map's fixed point per
! iteration. 1.0 keeps the raw snap. VADAT keyword [MOM_FAC_RLX].
!
	REAL(KIND=LDP) MOM_FAC_RLX
!
! MOM_TRIAL_LAM (default 0.0 = off): MAXCH demand above which a
! fired MOM_TRIAL release in SOLVE_FOR_POPS takes a damped LAMBDA
! step (cap GS_LAM_CAP) instead of the resacc-gated BA step. At
! demand ~1E7 the BA linearization is invalid: the observed
! cycle was release -> capped BA step -> SE residual +37x -> resacc
! rollback -> refreeze, net zero progress, while LAMBDA-scheduled
! releases taking the factor-3 step improved the residual ~6x per
! call. Below the threshold the resacc-BA trial still gives the
! quadratic near-solution step the gate was built for. VADAT
! keyword [MOM_TRIAL_LAM].
!
	REAL(KIND=LDP) MOM_TRIAL_LAM
!
! KN_RAY_ORDERED (default FALSE, WP-1 26-Nov-2026): ordered (i,l)
! march inside FG_KNOP_REFRESH_V1 -- rows are marched along the
! characteristic and the per-row wavelength direction follows
! sign(GAM), the ordered Gauss-Seidel of Knop et al. (2009, Paper
! II Sec. 2). The WP-0 fixture measured the claimed freshness
! broken on inserted ray points (audit
! KNOP_REMEDIATION_WP0_2026-11-26.md): when WINX>0 the compressing
! donor read INEXT_V pulls a WINX share from the deeper,
! not-yet-marched row, so the |Q|~1 coupling arrives a full pass
! stale and the march plateaus at the pass cap; the alternating
! SWEEP_FLD passes update the whole donor column at once and the
! same fixture solves exactly (T4-B measured the same on the
! model). T re-arms the ordered march for A/B tests. Requires
! the refresh coefficient pack and NI>=3 per ray; the
! alternating scheme is the automatic fallback otherwise. VADAT
! keyword [KN_RAY_ORDERED].
!
	LOGICAL KN_RAY_ORDERED
!
! KN_RAY_ORDER_MODE (default -1 = follow KN_RAY_ORDERED, WP-2
! 26-Nov-2026): march-order selector for the refresh solve,
! pushed to the plane module through SET_FG_ORD_MODE. 0 = legacy
! ordered (SWEEP_FLD_ORD), 1 = frequency-major alternating
! (SWEEP_FLD), 2 = frequency-major with the first pass marched
! down the ray's dominant coupling sign -- a uniform-compressing
! ray (some GAM<0, none >0) starts descending so its L+NFM donor
! column is fresh on pass 1; every other ray keeps the mode-1
! ascending start, which reduces mode 2 to mode 1 exactly on
! expanding-only rays. 3 = SCC/topological ordering, reserved
! until mode 2 is measured on mixed rays -- the consistency
! check stops it. An explicit KN_RAY_ORDER_MODE wins over
! KN_RAY_ORDERED (a warning is issued); absent, the mode
! resolves from KN_RAY_ORDERED (T -> 0, F -> 1). VADAT keyword
! [KN_RAY_ORDER_MODE].
!
	INTEGER KN_RAY_ORDER_MODE
!
! KN_ORD_MODE_SET / KN_RAY_ORDERED_SET record whether the
! respective VADAT keys were explicitly present (staged at read
! time because CLEAN_RD_STORE deallocates the store before
! CHECK_PARAM_CONSISTENCY runs). The WP-2 conflict warning only
! fires when both were set.
!
	LOGICAL KN_ORD_MODE_SET
	LOGICAL KN_RAY_ORDERED_SET
!
! KN_FRESH_DIAG (default FALSE, WP-2): diagnostic-only per-pass
! census of the |Q| donor weight read from a not-yet-updated
! cell -- the stale share the ordered march's header comment
! claimed was zero. Each refresh stores it per (pass, direction,
! ray) in KN_FRESH_FR and prints one line per pass on LUER;
! -1 marks a pass that never ran. The solve is unchanged. VADAT
! keyword [KN_FRESH_DIAG].
!
	LOGICAL KN_FRESH_DIAG
!
! KN_FREEZE_COEF (default FALSE): diagnostic-only fixed-coefficient
! mode for the KNOP refresh (failure isolation, P1-T1c arm R). When
! T, the KN_CHI_EXT/KN_ETA_EXT snapshots captured during the first
! complete frequency sweep are held fixed, so every
! FG_KNOP_REFRESH_V1 call rebuilds KN_CHI_COEF/KN_ETA_COEF from
! identical inputs and the refresh fixed-point operator no longer
! sees population-opacity drift. The main per-frequency formal solve
! still uses the live CHI_EXT/ETA_EXT; only the refresh's coefficient
! snapshot is pinned. Default F preserves production behaviour. VADAT
! keyword [KN_FREEZE_COEF].
!
	LOGICAL KN_FREEZE_COEF
!
! KN_Q_RESID (default FALSE): diagnostic-only independent
! fixed-point residual for the KNOP refresh (failure isolation,
! P1-T1c). When T, each ray re-applies one sweep pass to a scratch
! copy of each channel's converged field after the production
! solve; the pass residual measures ||T(FLD)-FLD|| for the map
! that ran, independent of GS_MAXCHG (store drift) and of the
! solver's own last-pass RES. Costs one extra pass per channel
! per ray. Default F preserves production behaviour and cost.
! VADAT keyword [KN_Q_RESID].
!
	LOGICAL KN_Q_RESID
!
! KN_CERT_CONV (default TRUE, Phase 2.15): production convergence
! certification in KNOP_RAY_SOLVE_V1. When T, the independent
! one-pass verify residual must exist and pass KN_RAY_TOL for a
! ray to certify FULL_CONVERGENCE; missing or invalid
! verification fails closed. F keeps the pre-certification commit
! gate while the six-class status is still recorded per ray.
! VADAT keyword [KN_CERT_CONV].
!
	LOGICAL KN_CERT_CONV
!
! KN_CERT_DIAG (default FALSE): when T, KNOP_RAY_SOLVE_V1 writes
! one KN-CS machine-readable certification record per ray per
! refresh. VADAT keyword [KN_CERT_DIAG].
!
	LOGICAL KN_CERT_DIAG
!
! KN_JUMP_DIAG (default FALSE): diagnostic-only veto-trigger
! attribution for the KNOP commit jump veto (failure isolation,
! phase 5). When T, each FG_JUMP_MAX call records the single cell
! behind its return value (branch, coordinates, candidate,
! retained, column peak, sibling reference, ratio) into the
! calling ray's own slot, and the commit block prints one compact
! record per channel that individually exceeds FG_COMMIT_JUMP on
! each rejected ray. Read-only: commit decisions are unchanged.
! VADAT keyword [KN_JUMP_DIAG].
!
	LOGICAL KN_JUMP_DIAG
!
! KN_BADID (default FALSE): diagnostic-only bad-cell identity
! tracking for the KNOP refresh (round-2 phase-2). When T, each
! ray's last-pass census records WHICH cells exceeded KN_RAY_TOL
! (packed ray/frequency/point/channel ids on sparse per-ray
! lists), the serial epilogue merges them into a sorted census,
! and the refresh prints the diff against the previous census:
! intersection, newly bad, recovered, Jaccard similarity, and a
! per-channel split. The existing bad-cell count and criterion
! are unchanged; this answers whether unresolved cells are the
! same cells every refresh (a persistent residual floor) or a
! churning population. Default F allocates nothing. VADAT
! keyword [KN_BADID].
!
	LOGICAL KN_BADID
!
! KN_MAT_FREEZE (default FALSE): diagnostic-only matter freeze
! for the KNOP failure isolation (P1-T1c arm M). When T, every
! SOLVE_FOR_POPS call takes the GS_POPS_HELD path: SOLVEBA still
! runs for diagnostics but POPS is restored afterwards, so
! populations, electron density and all matter-derived opacity
! inputs stay at their checkpoint values while the radiation
! field and the J-dependent source terms evolve normally.
! Default F preserves production behaviour. VADAT keyword
! [KN_MAT_FREEZE].
!
	LOGICAL KN_MAT_FREEZE
!
! KN_WATCH_CELL / KN_WATCH_K / KN_WATCH_LS / KN_WATCH_SLOT
! (diagnostic, default off): per-cell commit telemetry for the
! KNOP failure isolation. When KN_WATCH_K>0, WRITE_STORE and
! WRITE_STORE_CAP capture the proposed/capped/retained/committed
! values, the DLOC denominator and the post-write store value at
! geometry index KN_WATCH_K, ray KN_WATCH_LS and store slot
! KN_WATCH_SLOT (the printed argmax f is FREQ_IDX_ITER, which
! equals the store slot; field frequency = slot+1). The commit
! block prints one record per solve with the ray verdict, exit
! class and pass count, including rejected rays that never reach
! either write routine. Read-only; default off preserves
! production behaviour and cost. VADAT keywords [KN_WATCH_CELL],
! [KN_WATCH_K], [KN_WATCH_LS], [KN_WATCH_SLOT].
!
	LOGICAL KN_WATCH_CELL
	INTEGER KN_WATCH_K,KN_WATCH_LS,KN_WATCH_SLOT
!
! KN_NOCP_PROBE / KN_NOCP_PROBE_LS (diagnostic, default off):
! phase-5.2 experiment on the no-compressing fast exit in
! SWEEP_FLD / SWEEP_FLD_ORD. When armed for ray KN_NOCP_PROBE_LS,
! that ray skips the .NOT. HAS_CP forced-clean-exit shortcut and
! runs the ordinary residual-tolerance/stall/plateau/cap
! iteration, while every store write for the ray (commit, capped
! commit, heal) is suppressed so the measured candidate cannot
! repair the retained store it is diagnosing. Per-pass residual,
! argmax, threshold-count, omega and ratio telemetry is printed
! for both directional solves, and the refresh prints before/after
! checksums of the target ray's store slices. All other rays keep
! production behaviour. VADAT keywords [KN_NOCP_PROBE] and
! [KN_NOCP_PROBE_LS].
!
	LOGICAL KN_NOCP_PROBE
	INTEGER KN_NOCP_PROBE_LS
!
! KN_PSWEEP_* (diagnostic, default off): phase-5.3K full-pass
! field capture on the SWEEP_FLD_ORD ordered march. For every
! completed pass inside KN_PSWEEP_PLO..PHI on ray KN_PSWEEP_LS
! (<=0 = all rays) the sweep buffers one machine-readable record
! carrying the production RES beside the complete-map defect
! R_MAP/RMS_MAP, pass-entry/exit OMEGA_RAY, argmax location and
! cell census; KN_PSWEEP_SNAP additionally writes binary X/Y
! field pairs for those passes. Disabled leaves no allocations,
! no I/O and no solver decision changes. VADAT [KN_PSWEEP_DIAG],
! [KN_PSWEEP_LS], [KN_PSWEEP_PLO], [KN_PSWEEP_PHI],
! [KN_PSWEEP_SNAP], [KN_PSWEEP_SNHI].
!
	LOGICAL KN_PSWEEP_DIAG
	LOGICAL KN_PSWEEP_SNAP
	INTEGER KN_PSWEEP_SNHI
	INTEGER KN_PSWEEP_LS
	INTEGER KN_PSWEEP_PLO
	INTEGER KN_PSWEEP_PHI
!
! KN_SEED_ARM (diagnostic, default -1 = off): phase-5.4
! three-seed P-direction experiment. Requires KN_NOCP_PROBE
! armed for the same ray. 0 = retained-store seed (baseline),
! 1 = leave-one-out same-depth sibling-median seed where the
! sample is valid, 2 = saved last-P-candidate seed,
! 3 = A/A reproducibility control (identical seed to arm 0).
! Adds fixed-reference d_k pass distances, C_k lag
! correlations, sign and even/odd tracking, a j=1/j=2/j>=3
! update split, ambient-input fingerprints, shadow cell
! evaluations and an archived xref + injected seed per
! refresh; the I_M solve, store, coefficients and every
! solver input are unchanged. VADAT [KN_SEED_ARM].
!
	INTEGER KN_SEED_ARM
!
! KN_CONT_NP (diagnostic, default 0 = off): single-refresh
! continuation pass count for the probe P solve. Requires
! KN_NOCP_PROBE armed. When set >0 and the seed machinery is
! armed (any arm incl. 3), the ordered and unordered sweeps
! suppress the stall (IXIT=3/6) and pass-cap (IXIT=4) exits
! until NPO reaches KN_CONT_NP, so one solve runs KN_CONT_NP
! consecutive P passes with every solve-local history
! (OMEGA_RAY, AA/P2 state, d_k ring, sign state) persisting -
! the true single-refresh continuation arm C is not. Store
! writes stay suppressed for the probe ray. The converged
! (IXIT=1/2) exits still apply: a solve that reaches the
! residual floor ends there regardless. VADAT [KN_CONT_NP].
!
	INTEGER KN_CONT_NP
!
! KN_ORD_AITKEN (default FALSE): guarded Aitken delta-squared
! extrapolation on the ordered-march (KN_RAY_ORDERED=T) field
! iterate at pass boundaries inside SWEEP_FLD_ORD. Targets the
! marginally contractive |Q|->1 compression cells that stall the
! march short of the bulk-maturity exit. VADAT [KN_ORD_AITKEN].
!
	LOGICAL KN_ORD_AITKEN
!
! KN_ORD_AA (default FALSE): safeguarded type-II Anderson
! acceleration on the ordered-march field iterate inside
! SWEEP_FLD_ORD, using the same guarded mix as the MOM refresh AA
! (mom_j_cmf_nonmono_v1.f) plus a residual-acceptance rollback.
! Replaces the KN_ORD_AITKEN experiment, which depth-1 secant
! divergence made unsafe on the seed transient. KN_ORD_AA_M sets
! the secant depth (pairs kept = M+1). VADAT [KN_ORD_AA] and
! [KN_ORD_AA_M].
!
	LOGICAL KN_ORD_AA
!
! KN_ORD_P2DAMP (default FALSE): per-cell period-2 collapse inside
! SWEEP_FLD_ORD. Tracks the sign of (VNEW-VOLD) at each significant
! cell; after KN_ORD_P2N consecutive sign flips the committed value
! becomes the bracket midpoint (geometric when both endpoints are
! strictly positive, arithmetic otherwise) instead of the relaxed
! VNEW. Damping releases after KN_ORD_P2REL consecutive flip-free
! passes so converged cells are not slowed. Targets the bounded
! lambda~-1 oscillation the whole-ray KN_SGN_SUM detector cannot
! see (arm: ~20 near-floor cells flip-flopped
! ~2x/~0.5x at a stable 0.53 max residual from ). VADAT
! [KN_ORD_P2DAMP], [KN_ORD_P2N], [KN_ORD_P2REL].
!
	LOGICAL KN_ORD_P2DAMP
	INTEGER KN_ORD_P2N
	INTEGER KN_ORD_P2REL
!
! KN_NI1_FULL (default TRUE, WP-1 26-Nov-2026): certify a
! production NI=1 ray KN_CS_FULL with reason 0 in
! KNOP_RAY_SOLVE_V1 instead of leaving it KN_CS_INV. A
! single-point ray has no marchable transfer domain, so there is
! nothing to converge -- vacuous FULL is the honest class. With
! F the ray keeps the legacy INV status and holds
! FG_RF_ALL_CONV FALSE -- the permanent ninth-conjunct deadlock,
! so CHECK_PARAM_CONSISTENCY stops the combination on the
! FG-census routes (invariant I4). VADAT [KN_NI1_FULL].
!
	LOGICAL KN_NI1_FULL
!
! WP-1 (26-Nov-2026): VADAT-staged copies of the FG refresh
! tolerance ladder, promoted from RD_CONTROL_VARIABLES locals so
! CHECK_PARAM_CONSISTENCY can enforce the invariants against the
! user's actual configuration rather than hidden values.
! KN_RAY_TOL_V / KN_RAY_BULK_TOL_V / FG_COMMIT_NC_V reach the
! solver through SET_FG_KN_OPTS / SET_FG_COMMIT.
! GS_MATURE_TOL is the population maturity gate, hoisted here
! from a SOLVE_FOR_POPS local PARAMETER (unchanged value) so the
! VADAT default and the invariant check read the same constant.
! GS_MATURE_TOL_V is its read-only VADAT exposure: any
! non-default value stops in CHECK_PARAM_CONSISTENCY -- the gate
! itself never moves.
!
	REAL(KIND=LDP) KN_RAY_TOL_V
	REAL(KIND=LDP) KN_RAY_BULK_TOL_V
	REAL(KIND=LDP) FG_COMMIT_NC_V
	REAL(KIND=LDP), PARAMETER :: GS_MATURE_TOL=5.0E-2_LDP
	REAL(KIND=LDP) GS_MATURE_TOL_V
! FG_COMMIT_NC_SET records whether the FG_COMMIT_NC key was
! explicitly present in VADAT: the RD store is cleaned before
! CHECK_PARAM_CONSISTENCY runs, so the presence flag is staged
! here at read time. The I3 knife-edge stop fires only on an
! explicit equality -- the absent-key legacy default is exempt.
!
	LOGICAL FG_COMMIT_NC_SET
!
! KN_LAM_PARTIAL_HANDOFF (default FALSE): split the KNOP
! lagged-field verdict the LAMBDA-to-full handoff reads from the
! one the converged exit reads. With T the rf_not_allconv fold-in
! raises only LAM_FIELD_NOT_CONVERGED, so a field mature by the
! share gates but not yet all-ray FULL can hand off while the exit
! still waits for every ray. With F the fold reaches
! LAM_FIELD_NOT_READY too -- the legacy single-flag behavior.
! VADAT [KN_LAM_PARTIAL_HANDOFF].
!
	LOGICAL KN_LAM_PARTIAL_HANDOFF
!
! KN_GATE_DIVERGENCE (default FALSE, prototype, dormant): replace
! the absolute GS_MAXCHG>GS_UNSAFE_TOL unsafe tier in SOLVE_FOR_POPS
! with a divergence test -- unsafe only when the refresh max
! residual grows by more than KN_GATE_DIV_FAC against the value
! recorded KN_GATE_DIV_M refresh sweeps back, or is non-finite. A
! bounded stationary residual (the 0.53 period-2 asymptote above)
! then counts as mature rather than runaway. There is no absolute
! backstop in this variant: a large but stable residual passes.
! Enabling is a gate policy change for the run owner. VADAT
! [KN_GATE_DIVERGENCE], [KN_GATE_DIV_FAC], [KN_GATE_DIV_M].
!
	LOGICAL KN_GATE_DIVERGENCE
	REAL(KIND=LDP) KN_GATE_DIV_FAC
	INTEGER KN_GATE_DIV_M
!
! KN_GATE_COMMIT_RES (WP-3, 26-Nov-2026, default TRUE): gate the
! maturity metrics on the committed field. When set, each commit
! (WRITE_STORE / WRITE_STORE_CAP) is re-measured by one
! non-committing L_QP pass seeded from the just-written store;
! the max-norm exports as FG_RF_COMMIT_RES into GS_MAX_ALL (in
! place of the pre-commit residual) and the bad-cell census
! replaces GS_NBAD_EFF. F keeps the legacy path -- the gate then
! reads the solve's reported residual as before WP-3. VADAT
! [KN_GATE_COMMIT_RES].
!
	LOGICAL KN_GATE_COMMIT_RES
!
! KN_GATE_CLAMPS (diagnostic, default FALSE): fold the sweep-side
! clamp and dropped-slot census into the SOLVE_FOR_POPS maturity
! gate -- any negative-intensity clamp (N_NEG_INT_SWEEP), any
! NaN/negative JNU_STORE clamp (N_NAN_JNU_SWEEP), or any dropped
! compression slot (FG_NOSLOT_CNT) on the last sweep marks the
! field immature. A clamped point is by construction not the
! discrete equation's answer, so under this gate a provably-dirty
! field can never certify converged. F keeps the legacy gate --
! bit-identical default path. VADAT [KN_GATE_CLAMPS].
!
	LOGICAL KN_GATE_CLAMPS
!
! KN_STORE_LS (WP-4, 26-Nov-2026, default TRUE): residual-descent
! backtracking on the provisional commit. A non-certified ray
! tries store blends old + alpha*(fresh-old) at alpha = 1, 0.5,
! 0.25, 0.125 (FG_COMMIT_NC is the floor; one rung at NC itself
! is appended when it falls under 0.125), verifies each on the
! committed state (WP-3 machinery) and writes the first that
! descends below the retained store's committed residual. No
! descent keeps the store and counts an LS rejection. F
! restores the fixed WRITE_STORE_CAP path. VADAT [KN_STORE_LS].
!
	LOGICAL KN_STORE_LS
!
! KN_OMEGA_SGN (WP-5, 26-Nov-2026, default FALSE): signed
! vector-Aitken relaxation on the lagged I_P/I_M_DEPTH_NEXT store
! write, replacing the 1/(1+rho) pool estimate that cannot express
! an over-relaxed step (Ramiere & Helfer 2015 eq. 36; Kuttler &
! Wall 2008). The estimator consumes the OUTER store-map residual
! sequence -- the per-slot (fresh - snapshot) of the sweep write
! sites -- fixing the category error where the V2 rule pools the
! INNER per-ray pass ratios. Guarded by a denominator collapse
! test, a [KN_OSGN_MIN,KN_OSGN_MAX] clamp, a halve-and-retry-once
! rule on non-decreasing residuals, and a history reset whenever
! the coefficient fingerprint moves (populations changed). Only
! consumes KN_ADAPT_RELAX's adaptive-relax branch; F keeps the
! FG_ADAPT_OMEGA_V2 path as the default. VADAT [KN_OMEGA_SGN],
! [KN_OSGN_MIN], [KN_OSGN_MAX].
!
	LOGICAL KN_OMEGA_SGN
	REAL(KIND=LDP) KN_OSGN_MIN_V
	REAL(KIND=LDP) KN_OSGN_MAX_V
!
! KN_FORCING_TOL (WP-6, 26-Nov-2026, default FALSE): Eisenstat &
! Walker 1996 Choice-2 forcing term on the Knop refresh's inner
! stopping tolerance. The refresh is the inner solve of an
! inexact-Newton loop whose outer residual is the population
! demand MAXCH; eta_k = gamma*(F_k/F_{k-1})^alpha prices how
! tight the field must be this iteration (loose inner solve when
! the outer residual is large, tightening as the demand falls --
! Arramy et al. 2024 run inner tolerances near 1e-2 the same
! way). The effective tolerance is clamped to
! [KN_FRC_TMIN,KN_FRC_TMAX] and never looser than
! 0.1*GS_MATURE_TOL (invariant I2). eta_k, the raw ratio and the
! safeguard flag land in the ITER_LEDGER frc_* columns. F keeps
! the fixed KN_RAY_TOL. VADAT [KN_FORCING_TOL], [KN_FRC_GAM],
! [KN_FRC_ALP], [KN_FRC_TMIN], [KN_FRC_TMAX].
!
	LOGICAL KN_FORCING_TOL
	REAL(KIND=LDP) KN_FRC_GAM_V
	REAL(KIND=LDP) KN_FRC_ALP_V
	REAL(KIND=LDP) KN_FRC_TMIN_V
	REAL(KIND=LDP) KN_FRC_TMAX_V
!
! KN_RAY_STALL (default 0.98): same-direction residual ratio above
! which a refresh pass counts toward the NSTALL early exit in
! SWEEP_FLD/SWEEP_FLD_ORD. 0.90 quit rays still contracting at up
! to 10% per pass; the exit census showed those rays held nearly
! all unconverged cells, so the default now fires only on nearly
! flat passes (KN_RAY_STALL=0.98 arm cut the unconverged fraction
! ~40x at matched iterations). VADAT [KN_RAY_STALL].
!
	REAL(KIND=LDP) KN_RAY_STALL
!
! MOM_RF_AA (default TRUE): vector Anderson acceleration on the
! MOM refresh composite map, using the MOM_AA_M most recent
! iterate/residual pairs. For the affine-in-lagged-field refresh
! map AA(m) is equivalent to the GMRES residual minimization on
! (I-A)x=b, so a separate GMRES pass is not currently warranted.
! VADAT keyword [MOM_RF_AA].
!
	LOGICAL MOM_RF_AA
!
! MOM_AA_OUT (default TRUE): call-level Anderson acceleration on the
! committed lagged J_NEXT_FRQ field. The inner AA accelerates the
! frozen-coefficient refresh map; this one accelerates the outer
! sweep+refresh composition, whose iterates still carry the
! J<->Eddington coefficient drift. Pairs cost 2*ND_NM*NCF*8 bytes
! each and MOM_AA_OUT_M of them are kept. VADAT keywords
! [MOM_AA_OUT] and [MOM_AA_OUT_M].
!
	LOGICAL MOM_AA_OUT
!
! MOM_RF_BULK_EXIT (default TRUE): exit the MOM refresh once the
! per-pass bulk drift meets the same bounds the maturity gate
! applies to the sweep (<=0.1% of cells >50%, no capped writes,
! negJ/quarantined <=10%), instead of iterating to the max-norm
! stall. The converged flag then routes the gate to the
! retained-vs-sweep delta, so a fixed point far from the field the
! populations saw is still rejected. VADAT keyword
! [MOM_RF_BULK_EXIT].
!
	LOGICAL MOM_RF_BULK_EXIT
!
! MOM_RF_DIV_BULK (default TRUE): gate the refresh divergence
! abort on the bulk census as well as the max-norm runaway bound.
! A pass only aborts when it sits beyond the bound AND above the
! same direction's best >50% cell count, so a lone resonance-
! floor argmax cannot kill a bulk-contracting iterate. VADAT
! keyword [MOM_RF_DIV_BULK].
!
	LOGICAL MOM_RF_DIV_BULK
!
! MOM_RF_ACTIVE (default FALSE): active-set front-tracking over
! frequencies in the MOM refresh -- skip frequencies whose own
! residual and all upwind read slots stayed below KN_M_TOL on the
! previous pass. VADAT keyword [MOM_RF_ACTIVE].
!
	LOGICAL MOM_RF_ACTIVE
!
! MOM_EPS_LIM (default TRUE): donor-cell positivity limiter on the
! lagged EPS midpoint transfer in the Knop moment solver -- the
! lagged auxiliary term may not debit a row past its accumulated
! positive RHS. VADAT keyword [MOM_EPS_LIM].
!
! MOM_RF_DIR (default 'ALT'): pass ordering for MOM_KNOP_REFRESH.
! AUTO measures the compressing-row fraction on the sweep and runs
! only the dominant coupling direction once one side holds >=90% of
! rows (the physically-guided ordering of Knop Paper II Sect. 3.2);
! ALT keeps the original alternating order, ASC/DESC force a
! direction. VADAT keyword [MOM_RF_DIR].
!
! MOM_RF_OWNW (default TRUE): pass-direction ownership of
! lagged-store writes inside MOM_KNOP_REFRESH -- a row whose upwind
! read was stale this pass (compressing rows on an ascending pass,
! expanding on a descending one) does not write back, so each row
! only takes fresh-read Gauss-Seidel steps. Removes the residual
! floor of the alternating GS*Jacobi map. VADAT keyword
! [MOM_RF_OWNW].
!
	LOGICAL MOM_EPS_LIM
	LOGICAL MOM_RF_OWNW
	CHARACTER(LEN=4) MOM_RF_DIR
!
! DO_BA_RES_ACC (default FALSE): residual-accepted BA update.
! SOLVEBA_V13 measures the max statistical-equilibrium residual
! (the STEQ right-hand side at entry) into BA_SE_RES. After the
! solve, a
! BA step is committed only when the residual measured at the
! post-step state does not exceed BA_RES_GROW times the residual
! at the state where the step was taken; otherwise the step is
! rolled back to the stored snapshot, the correction is
! discarded, and the BA matrix is recomputed next iteration.
! A second bound, BA_RES_HARD times the smallest residual seen
! since the tracker armed (BAACC_RES_MIN), closes the slow-growth
! loophole: a run of accepted 1.4x steps would otherwise diverge
! without ever tripping the per-step ratio. Independently, any
! depth whose requested correction exceeds the current trust
! radius is zeroed, which blocks the stale-inverse
! 1e12-correction pathology. The radius adapts like a textbook
! trust region: BA_TRUST_CUR starts at BA_TRUST, halves on each
! rejection, and recovers by 1.25x on each acceptance.
! VADAT keywords [DO_BA_RES_ACC], [BA_RES_GROW], [BA_RES_HARD],
! [BA_TRUST].
!
	LOGICAL DO_BA_RES_ACC
	REAL(KIND=LDP) BA_RES_GROW
	REAL(KIND=LDP) BA_RES_HARD
	REAL(KIND=LDP) BA_TRUST
!
! BA_NREJ_LIM (default 20): consecutive rejected BA steps at which
! SOLVEBA_V13 stops the model. BA_TRUST_CUR floors at 1.0, so
! without a cap a model whose linearization cannot produce an
! acceptable step alternates LAMBDA and rejected-BA corrections
! forever and completes un-converged. VADAT keyword
! [BA_NREJ_LIM]; <=0 disables.
!
	INTEGER BA_NREJ_LIM
!
! BA_RES_SAT (default 1E30): saturation level for the max-residual
! channel. When the armed step's pre-step residual is already at or
! above this value, the channel is measuring a degenerate equation
! (the ~1E262 inner-boundary rows on the Dessart runs), not step
! quality -- a bounded correction cannot move it and any overflow
! above it trips the growth test spuriously. In that regime only
! the RES2 rank channel judges the step. VADAT keyword
! [BA_RES_SAT]; <=0 disables the exemption (legacy behaviour).
!
	REAL(KIND=LDP) BA_RES_SAT
!
! Internal state for the residual-accepted BA update (not VADAT
! keys). The variables are maintained by SOLVEBA_V13 and the
! rejection flag is consumed by SOLVE_FOR_POPS.
!
	REAL(KIND=LDP) BA_SE_RES
! BA_SE_RES2: rank-based second residual channel. It is the K-th
! largest per-depth column max of |STEQ|, so a persistent residual
! floor spanning fewer than K depth columns (the degenerate
! inner-boundary equations, ~1E262 on the Dessart run) cannot mask
! residual growth in the rest of the grid -- the single-metric
! acceptance test was blind to that (FreeNe LAM blow-up, Sep-2026).
	REAL(KIND=LDP) BA_SE_RES2
! BA_SE_RES_ACT: actionable-sector residual channel (05-Dec-2026,
! telemetry only). Same column-max scan as BA_SE_RES but skipping
! rows that cannot take a correction -- level rows at the
! BA_DEM_PFLOOR population floor and quarantined rows -- so the
! channel sees the sector that actually limits convergence. The
! max and rank channels saturate on floor-pinned rows (the ~4.9E7
! FeV:lev1 residual spanning every depth column on the SN_A E07
! 5.00d plateau), which left resacc and the residual census blind
! to whether an applied step contracts the working demand.
! RES_LOC_ACT(1:2) is the winning (row,depth); telemetry only --
! no step, gate, or verdict reads it yet.
	REAL(KIND=LDP) BA_SE_RES_ACT
	INTEGER RES_LOC_ACT(2)
! edited 05-Dec-2026: RES_LOC promoted from SOLVEBA_V13 locals so
! the CONV_AUDIT_WRITE certificate can name the winning
! (row,depth) of the all-cells residual scan -- the location is
! what makes an absolute |STEQ| value judgeable (a floored
! FeV:lev1 row at d120 vs an actionable conservation row).
	INTEGER RES_LOC(2)
! BA_REL_RPOP (VADAT [BA_REL_RPOP], default 1.0D-3 s^-1):
! release-gate bound on the actionable residual normalized by
! the winning cell's population (SOLVE_FOR_POPS, 06-Dec-2026).
! BA_SE_RES_ACT/POPS(RES_LOC_ACT) is a per-unit-population rate
! imbalance; below the bound the row sits inside the Newton
! contraction basin and a released full step can fix it, above
! it the release channels stay closed (LAMBDA grinds to the
! LAM_STALL verdict rather than detonating). Calibration: the
! converged E07 1d arm exited at ~3E-5/s; the wrecked 5d arms
! released at ~6.6E-2/s. ED/T-row winners carry no population
! and pass through to the demand gates. Nonmono routes only.
	REAL(KIND=LDP) BA_REL_RPOP
! BA_REL_PROBE (VADAT [BA_REL_PROBE], default 0 = off): held-
! release probe cadence in SOLVE_FOR_POPS. The res/pop gate above
! can become absorbing when the LAMBDA iterate sits at its own
! fixed point -- demand sinks below the exit bound while the SE
! residual at the worst cell stays pinned (a trace-level winner
! reads large res/pop without being dynamically important). With
! BA_REL_PROBE>0, a call held solely by that leg for
! BA_REL_PROBE consecutive calls while BA_EX_MAXCH sits below
! VAL_EXIT_LAM releases one bounded probe full step: the demand
! band is the exit band, not the enter band, so probes only fire
! on quiet iterates; BA_DAMP_CAP caps the applied correction and
! BA_MAXCH_FAIL demotes a bad direction. CNT_LAM resets, so
! successive probes are spaced by the cadence. The certified
! stable-exit and res-ok escape paths are unchanged; the probe
! only ever costs or measures one capped step. Nonmono routes
! only; the stock path is unchanged.
	INTEGER BA_REL_PROBE
! BA_COL_RES: per-depth copy of SOLVEBA_V13's column-max residual
! (COL_RES), refreshed every call since 15-Oct-2026 -- including
! calls with DO_BA_RES_ACC off, which previously left the residual
! channels at zero. Read by the ITER_SUM per-depth summary in
! SOLVE_FOR_POPS under CONV_DIAG_LVL.
	REAL(KIND=LDP), ALLOCATABLE :: BA_COL_RES(:)
	LOGICAL BAACC_PENDING
	LOGICAL BA_STEP_REJECTED
! BA_SNAPSHOT_MISSING: set by SOLVEBA_V13 when the POPS_BA_SAVE arm
! allocation fails (or is otherwise unavailable) while DO_BA_RES_ACC
! is armed. A BA step taken without a snapshot cannot be rolled
! back, so SOLVE_FOR_POPS demotes to a bounded LAMBDA update until
! the flag clears -- an unchecked BA step on a marginal lagged field
! is the failure the resacc net exists to prevent alloc failed silently, unchecked steps wrecked the field).
	LOGICAL BA_SNAPSHOT_MISSING
	REAL(KIND=LDP) BAACC_RES_PREV
	REAL(KIND=LDP) BAACC_RES_MIN
	REAL(KIND=LDP) BAACC_RES2_PREV
	REAL(KIND=LDP) BAACC_RES2_MIN
	REAL(KIND=LDP) BA_TRUST_CUR
	REAL(KIND=LDP) BA_REJ_MAXCH
	INTEGER BA_NREJ
	INTEGER BA_NREJ_CONSEC
!
! BA_REJ_FRAC (VADAT [BA_REJ_FRAC], default 0.25): fraction of depth
! columns allowed to fail the per-depth residual test before an
! armed BA step is rolled back wholesale. The observed failure is
! localized -- a handful of stiff cells at compression depths drive
! the rebound while the rest of the step contracted (H2:lev1
! @d70, CV:1s_2p_1Po@d13) -- and damping alone does not fix it:
! the rebound is set by the direction, not the step size (SOB v2
! , a +50% capped step still rebounded the residual 120x).
! With 0 < frac <= 1 a step that fails at a minority of depths is
! partially accepted: the failing columns are restored from
! POPS_BA_SAVE, their fresh corrections are masked to zero, and the
! rest of the step stands. The RES2 rank channel (K-th largest
! per-depth column residual) remains the bulk veto: a step that
! degrades the grid broadly still rolls back whole, as does one
! failing more than frac*ND columns. FRAC<=0 restores the legacy
! whole-state decision on any failed channel.
!
	REAL(KIND=LDP) BA_REJ_FRAC
!
! Per-depth acceptance state (maintained by SOLVEBA_V13, not VADAT).
! BAACC_COL_PREV(I)/BAACC_COL_MIN(I) carry each depth column's
! pre-step and best-seen residual -- COL_RES(I) is already formed
! each call for BA_SE_RES/BA_SE_RES2, so the masked test reuses it.
! BA_RBK_MASK marks columns rolled back this call; SOLVEBA zeroes
! their fresh STEQ before scaling (those corrections were linearized
! at the rejected populations and cannot be trusted). BA_PART_THIS
! flags a masked rollback to SOLVE_FOR_POPS: like BA_STEP_REJECTED
! it forces a BA recompute, but it does not demote to LAMBDA -- the
! accepted columns made progress and demoting is what recreates the
! FULL/LAMBDA alternation the mask exists to break. BA_NREJ_SOFT
! counts armed steps whose residual grew but whose follow-up call
! was LAMBDA: no rollback there (undoing after a Lambda step
! reproduces the cycle), but the trust radius still contracts
! and the event is logged rather than counted as acceptance.
!
	REAL(KIND=LDP), ALLOCATABLE :: BAACC_COL_PREV(:)
	REAL(KIND=LDP), ALLOCATABLE :: BAACC_COL_MIN(:)
	LOGICAL, ALLOCATABLE :: BA_RBK_MASK(:)
	LOGICAL BA_PART_THIS
	INTEGER BA_NREJ_SOFT
!
! BA_RBK_STREAK(I) counts consecutive adjudicated calls on which
! column I failed the residual test. It is maintained by
! SOLVEBA_V13 alongside BA_RBK_MASK and is not VADAT. A bulk
! residual can keep improving while the same columns fail every
! call (the L_PROG exemption resets BA_NREJ_CONSEC on any
! improvement), so the scalar streak cannot see a persistent local
! cycle; this per-column streak can. A failing column is masked
! every call except each POP_MASK_PROBE-th one, when it is let
! through for a probe step -- a held column's residual cannot
! move, so without the probe a parked column stays parked. The
! streak counts failures including probe calls, so BA_NREJ_LIM
! still bounds the parked state. BA_RBK_MAX_STREAK holds
! MAXVAL(BA_RBK_STREAK) from the last adjudicated call and is the
! conv-exit gate input: a converged exit requires no column in an
! active masked streak.
!
	INTEGER, ALLOCATABLE :: BA_RBK_STREAK(:)
	INTEGER :: BA_RBK_MAX_STREAK=0
!
! BA_SOFT_THIS flags a LAMBDA-follow-up soft rejection on this call:
! the armed step was judged degraded but not undone, so its record
! is a committed-but-bad iterate in the SCRTEMP history. Consumed
! (and cleared) by SOLVE_FOR_POPS like BA_STEP_REJECTED -- its only
! current use is the NG window-cleanliness counter, since a
! divergent-but-committed iterate corrupts the secant fit exactly
! like a rolled-back one.
!
	LOGICAL BA_SOFT_THIS
!
! DO_BA_QUAR (default FALSE, VADAT [DO_BA_QUAR]): per-equation
! quarantine inside the residual-accepted BA step. Masked
! acceptance rolls back a whole depth column when any one of its
! equations fails the residual test, and the trust mask zeroes a
! whole column when any variable's |STEQ| demand exceeds
! BA_TRUST_CUR; on the 2.82d SOB run a handful of stiff
! inner-ejecta equations (CV:1s_2s_1Se/1s_2p_1Po at d68-69, the NeV
! ground-term and HII ionization equations at d70-75) demand
! >=99.999% annihilation every armed step, which parked the trust
! radius at its floor, zeroed ~60 of 76 columns per armed solve,
! and vetoed every full step. With DO_BA_QUAR the offending
! (equation,depth) pair is parked instead: its residual is excluded
! from COL_RES/BA_SE_RES/BA_SE_RES2 so it can no longer veto
! acceptance, and its correction is zeroed on non-LAMBDA solves
! before the trust test so it can no longer trip the whole column.
! LAMBDA calls still update it, so a parked variable keeps
! contracting under fixed-point iteration. The set is populated by
! measured failure only: every over-trust population variable in a
! trust-masked column, and the worst residual equation of each
! rollback-masked column. ED (J=NT-1) and T (J=NT) are never
! parked. BA_QUAR_MAX (VADAT, default 25) bounds the set -- a
! parked equation is invisible to the acceptance test, so the blind
! spot stays bounded; <=0 disables growth. Parked demand is logged
! in BA13-TRACE so the suppression is not silent, and it stays out
! of MAXCH: a parked equation is declared out of play for both
! acceptance and the demand metric, and its LAMBDA-call correction
! still counts toward MAXCH on Lambda iterations so no false
! converged exit is manufactured. Inert unless DO_BA_RES_ACC; the
! default path is unchanged.
!
	LOGICAL DO_BA_QUAR
	INTEGER BA_QUAR_MAX
	LOGICAL, ALLOCATABLE :: BA_QUAR_MASK(:,:)
	INTEGER BA_QUAR_COUNT
!
! BA_LQ_* (edited 21-Oct-2026): persistence counter and
! thresholds for the LAMBDA-phase quarantine extension in
! SOLVEBA_V13. During population preconditioning every call is a
! LAMBDA step, so the reject-path parking above never runs -- a
! degenerate row (ill-conditioned level whose demanded correction
! stays beyond BA_LQ_DEM percent for BA_LQ_PAT consecutive calls)
! kept churning at the MAX_LAM clamp and pinned MAXCH forever on the
!  cold start. Such rows are parked into
! BA_QUAR_MASK like the BA-path offenders. Inert unless
! DO_BA_RES_ACC and DO_BA_QUAR are both set.
!
	INTEGER, ALLOCATABLE :: BA_LQ_HIT(:,:)
	REAL(KIND=LDP) BA_LQ_DEM
	INTEGER BA_LQ_PAT
! BA_RAW_TRIAL_PENDING tracks the residual check for the last full BA
! demand. With [DO_BA_RES_ACC] and either non-monotonic flag enabled,
! BA_RAW_REJECTED prevents an unsuccessful demand from reopening the
! LAMBDA or JFNK gates. The default path is unchanged.
	LOGICAL BA_RAW_TRIAL_PENDING
	LOGICAL BA_RAW_REJECTED
!
! BA_RDLAM_PROBE: armed by SOLVE_FOR_POPS when an [BA_PROBE_LAM]-cadence
! bounded trial should run inside the RD_LAMBDA phase. Without it the
! DO_LAM_AUTO stable-exit gate has no escape when the LAMBDA attractor
! floors above LAM_EXIT -- the model parks in LAMBDA to NUM_ITS SOB run: demand floored ~45% and rebounded while stable=0/3).
! CMFGEN_SUB reads the flag to skip the RD_LAMBDA -> LAMBDA_ITERATION
! re-imposition for exactly one call; SOLVE_FOR_POPS consumes it at
! entry. BA_RDLAM_ACCEPT is armed when that probe survives residual
! acceptance on the next call; it pins CNT_STABLE_LAM at N_STABLE_LAM
! so the ordinary DO_LAM_AUTO switch performs the handoff (keeping the
! IN_ITS DO_LAM_IT write and the FIXED_T/FIX_IMPURITY restore). A clean
! probe is accepted on its Lambda follow-up; a degraded probe instead
! restores the full population/radiation snapshot and skips that call's
! stale Lambda solve. Ordinary BA/Lambda cycles retain soft accounting.
! These flags are inert unless DO_BA_RES_ACC and BA_PROBE_LAM/BA_DAMP_CAP
! are armed on a non-monotonic path; the default path is unchanged.
!
	LOGICAL BA_RDLAM_PROBE
	LOGICAL BA_RDLAM_ACCEPT
	LOGICAL :: BAACC_RDLAM_PROBE_ARM=.FALSE.
	LOGICAL :: BAACC_RDLAM_PROBE=.FALSE.
!
! DO_BA_RES_REUSE (default FALSE, VADAT [DO_BA_RES_REUSE]):
! residual-driven BA-matrix recall policy, active only with
! DO_BA_RES_ACC. The legacy FIX_BA scheme reads staleness from the
! demanded correction (MAXCH_CTRL <= VAL_FIX_BA); demand mixes
! refused (masked or trust-capped) demand with real demand, so it
! cannot distinguish a stale Jacobian from a stiff iterate. This
! policy instead reads the resacc judgment: an armed step whose
! measured RES2 ratio BA_JUDGE_RATIO <= BA_REUSE_TOL (default 0.9,
! i.e. at least 10% contraction, VADAT [BA_REUSE_TOL]) contracted
! meaningfully against the stored linearization and supports one
! more recall; BA_REUSE_NSTALL (default 2, VADAT
! [BA_REUSE_NSTALL]) consecutive judged steps without meaningful
! contraction force a rebuild. Rejections and the MAXCH_SUM drift
! trigger still force COMPUTE_BA=T -- the residual test can only
! extend recall, it can never veto a rebuild those paths demand.
! BA_JUDGED/BA_JUDGE_RATIO are written by SOLVEBA_V13 when an armed
! step is adjudicated; they are internal state, not VADAT keys.
!
	LOGICAL DO_BA_RES_REUSE
	REAL(KIND=LDP) BA_REUSE_TOL
	INTEGER BA_REUSE_NSTALL
	LOGICAL BA_JUDGED
	REAL(KIND=LDP) BA_JUDGE_RATIO
!
! NG_ABSTAIN (default FALSE, VADAT [NG_ABSTAIN]): when T,
! NG_MIT_BAND_OPT_V1 holds (rather than vetoes) any component whose
! newest stored difference is zero -- a resacc-restored or otherwise
! held column carries no contraction information -- and any
! component the secant would extrapolate non-positive. Upstream the
! whole depth is vetoed for one bad component (>3 bad depths cancels
! the acceleration); on this model family a single oscillating level
! (OSIX et al., outer shell) vetoed ~50 of 70 depths every attempt.
! Abstention converts those vetoes into partial accelerations.
!
	LOGICAL NG_ABSTAIN
!
! NG_RHO_GATE (default FALSE, VADAT [NG_RHO_GATE]; absent-key
! auto-set T on the non-mono routes): when T, SOLVE_FOR_POPS defers
! a due NG extrapolation by one call whenever the measured
! per-call contraction rho = MAXCH/DEM_PREV is >= 1 -- it refuses
! to gamble on a non-contracting call. The unguarded-Anderson
! failure class it bounds is documented on this model family (S1:
! cadence-fired NG sustained a boundary-pinned limit cycle; the
! cycle dissolved in 22 its with DO_NG=F). It only delays a kick,
! so it cannot inject an instability; mid-cycle it can still fire
! on the downswing, so it is a safeguard, not a cure.
!
	LOGICAL NG_RHO_GATE
!
! NG_SHADOW_DIAG (default FALSE, VADAT [NG_SHADOW_DIAG]):
! diagnostics-only telemetry for the NG fit - bounded
! investigation NG1 (docs/CHECKLIST.md), measuring whether the
! accepted kicks are unstable extrapolations or net-positive
! slow-mode moves. When T, DO_NG_BAND_ACCEL_V4 reads up to 16
! SCRTEMP records at each NG event and reports, per band and
! per window size N, the affine-fit coefficient L1 norm, the
! implied prediction move, the predicted-residual ratio, and
! the settle ratio of successive predictions to successive
! iterates that gates adaptive Ng (Ceulemans et al. 2024,
! arXiv:2411.03040, Sec 4.2). No population, flag, or
! scheduling state is changed - output only, lines prefixed
! "ng shadow". Module-initialized so drivers that never parse
! VADAT stay defined.
!
	LOGICAL :: NG_SHADOW_DIAG=.FALSE.
!
! BA saturation demotion (nonmono paths, disabled by default):
! counts consecutive non-LAMBDA calls whose raw correction demand
! stays at or above BA_SAT_RAW. An applied correction pinned on
! the limitation cap while the raw demand never relaxes is
! marching, not converging -- committed 12 straight
! full steps at the 1E7 sentinel with SE_RES2 flat, until the
! lagged field crossed its basin edge. Residual rejection can
! only fire after the cliff, so SOLVE_FOR_POPS demotes to LAMBDA
! and halves BA_TRUST_CUR when the count reaches BA_SAT_LIM.
! Extended KNOP -> SOB on 4-Oct-2026: the count also bounds
! [BA_DAMP_CAP] damped-full runs under SOB. VADAT keywords
! [BA_SAT_LIM], [BA_SAT_RAW]; BA_SAT_LIM<=0 disables.
!
	INTEGER BA_SAT_LIM
	REAL(KIND=LDP) BA_SAT_RAW
	INTEGER BA_SAT_CNT
!
! BA_DEM_PFLOOR (VADAT [BA_DEM_PFLOOR], default -1=auto, 0=off):
! population floor for the demanded-correction metric in SOLVEBA_V13.
! -1 leaves the reader free to auto-set the floor under
! DO_NONMONO_SOB/DO_NONMONO_KNOP; an explicit 0 disables it and any
! positive value is used as-is. Rows
! whose current population sits below the floor are skipped in the
! DECREASE/INCREASE scan and the MAXCH_APP committed scan -- their
! corrections still commit normally, but a floor-level demanding a
! relative change of order 1E5 (e.g. an inner-shell CV level at
! 1E-55 fed back to the same value every call by cascade couplings
! DIAG BA cannot see) can no longer pin MAXCH at the 1E7 sentinel
! and hold JFNK admission / NG scheduling hostage to floor noise.
!
	REAL(KIND=LDP) BA_DEM_PFLOOR
!
! POP_RUNAWAY_DEM / POP_RUNAWAY_TOPN (VADAT, defaults 1.0E3 percent /
! 10): Item-1 runaway-channel census in SOLVEBA_V13. When the largest
! demanded fractional correction on any level/conservation row
! exceeds POP_RUNAWAY_DEM percent, the top POP_RUNAWAY_TOPN channels
! print to OUTGEN prefixed 'RUNAWAY ' with the species:level label
! (EQ_DESC), depth, pre-update population, ion-stage fraction,
! demanded and applied fractional corrections, the 1E-30-floor flag
! and the conservation-row flag. Diagnostic only; DEM<=0 disables the
! scan. Exists to name the exact (species,ion,level,depth) channels
! that pin MAXCH at the trust cap on the KNOP stall (hypothesis H1).
!
	REAL(KIND=LDP) POP_RUNAWAY_DEM
	INTEGER POP_RUNAWAY_TOPN
!
! POP_MASK_FLOOR / POP_TRACE_MAXFAC (VADAT, defaults 0 = off):
! Item-2 floor-pinned population handling. The Item-1 census
! (KNOP_ITEM1_RUNAWAY_2026-11-08) confirmed hypothesis H1 on the
! m15 KNOP stall: levels whose population sits at the 1E-30 floor
! give the POPS-scaled SE block an approximate null column, so
! SOLVEBA_V13 demands order-1E7 corrections that the BA_DEM floors
! then exempt from MAXCH yet still export as BA_DEM_EXM/EXR -- the
! exempted demand pins the converged-exit gates and the
! release/refreeze cycle never matures (GS_REL_NOPROG_LIM stop).
!
! [POP_MASK_FLOOR]: absolute population floor for holding a level
! correction out of the committed update in SOLVEBA_V13. A level row
! J with POPS(J,K) < POP_MASK_FLOOR is treated as floor-pinned: its
! demanded correction is suppressed for the call so the level is
! held at its floor value and contributes nothing to the applied
! update. The shipped form is a POST-SOLVE mask on STEQ (the matrix
! pin described in earlier revisions was tried first and crashed the
! coupled block, job 12868544); it does not remove the level from
! the factorisation, so the block conditioning is unchanged and the
! surviving corrections are a projection, not the exact Newton step.
! Only level rows J=1..N-2 are masked; ED/T and the conservation rows
! are never touched. 0 disables (default path unchanged).
!
! [POP_TRACE_MAXFAC]: per-row cap on the demanded fractional
! correction |STEQ| for level rows, applied in SOLVEBA_V13 before
! the commit. Where BA_TRUST quarantines a whole depth column when
! its largest |STEQ| exceeds the cap, this clamps each offending row
! to POP_TRACE_MAXFAC so a single runaway trace level cannot force
! the all-or-nothing column mask. 0 disables.
!
! POP_MASK_PROBE (VADAT, default 10): recovery eligibility for a
! floor-masked level. A masked row carries a per-(row,depth) streak
! in BA_MASK_STREAK; after POP_MASK_PROBE consecutive masked calls
! one call is allowed through unmasked (the correction still passes
! the usual MAX_LAM/MAX_LIN clamps) so a temporarily underpopulated
! level can climb back above the floor. POP_MASK_PROBE<=0 masks on
! every call with no probe.
!
! BA_MASK_N / BA_MASK_MAX / BA_MASK_J / BA_MASK_I (diagnostic
! export): masked-demand accounting written by SOLVEBA_V13 on every
! call the floor mask runs. They count the level rows whose demanded
! correction was suppressed this call and name the largest such
! residual, so a masked equation can never satisfy the converged
! exit silently. BA_MASK_STREAK is the per-(row,depth) probe counter.
!
	REAL(KIND=LDP) POP_MASK_FLOOR
	REAL(KIND=LDP) POP_TRACE_MAXFAC
	INTEGER POP_MASK_PROBE
	INTEGER BA_MASK_N
	REAL(KIND=LDP) BA_MASK_MAX
	INTEGER BA_MASK_J,BA_MASK_I
	INTEGER, ALLOCATABLE :: BA_MASK_STREAK(:,:)
!
! BA_SYM_PIN (VADAT, default F): checklist WP-7c, edited
! 27-Nov-2026. When armed, CMF_BLKBAND_V3's DIAG block solve
! eliminates each floor-pinned level unknown (POPS(J,K) <=
! MAX(1E-30, BA_DEM_PFLOOR)) SYMMETRICALLY before DGEEQU: the
! eliminated column's contribution is carried into the RHS, the
! row and column are zeroed, and the diagonal is set to 1, so the
! near-null direction is removed from the factorisation instead of
! degrading the whole block (the earlier row-only pin, prototyped
! as POP_MASK_FLOOR's matrix form, crashed the band solve, job
! 12868544). The pinned correction comes back as the prescribed
! value (zero), identical to the post-solve POP_MASK_FLOOR mask
! but without perturbing neighbouring rows. F = off (default path
! unchanged); DIAG path only.
!
! BA_NC_MAXPOP (VADAT, default F): checklist WP-7c, edited
! 27-Nov-2026. When armed, GENERATE_FULL_MATRIX_V3 places each
! species' number-conservation equation at the row of its MOST
! POPULATED level (Arramy et al. 2024, Sec. 2.1.1) instead of the
! fixed EQ_SPECIES slot. The displaced rate equation relocates to
! EQ_SPECIES so the equation count is unchanged. Ground-state
! (EQXzV) rows are excluded from the candidate set because the
! ionization-conservation replacement below may overwrite them.
! F = off (NC at EQ_SPECIES, default path unchanged).
!
	LOGICAL BA_SYM_PIN
	LOGICAL BA_NC_MAXPOP
!
! BA_REL_TRUST (VADAT, default F): checklist WP-9, edited
! 27-Nov-2026. When armed, SOLVE_FOR_POPS re-seeds BA_TRUST_CUR
! from the committed field residual (GS_COMMIT_RES, the WP-3
! KN_GATE_COMMIT_RES measurement) on the first BA call after a
! freeze release instead of letting the radius ride its
! pre-freeze value. The known release-controller overshoot is
! that the first post-release BA step demands ~1E7, commits at
! the MAX_LIN_COR 400% cap and re-poisons the field the freeze
! just converged; with the seed the trust test quarantines
! runaway columns at a radius that reflects the measured field
! error (floored at 1.0, capped at BA_TRUST), so the released
! step still passes the DO_BA_RES_ACC acceptance test but at a
! bounded correction. The all-ray-FULL release gate itself is
! untouched. F = off (default path unchanged).
!
	LOGICAL BA_REL_TRUST
!
! Removed 17-Oct-2026: [BA_DEM_RELFRAC] relative demand floor. It
! exempted trace rows from the MAXCH/demand metric at a populated
! depth, which let the SOB run report ~0.1% demand while ~700
! rows per depth still demanded >0.1% corrections -- the converged
! exit fired on an unconverged system and the written model state is
! not reliable. BA_DEM_PFLOOR remains (it only exempts rows that
! are physically empty in absolute terms). The VADAT key is no
! longer recognized.
!
! BA_DEM_EXM (diagnostic export, not a VADAT key): largest demanded
! correction over the rows the BA_DEM floors exempted this call,
! written by SOLVEBA_V13 on the same percent scale as MAXCH. It
! exists so a hidden-but-large trace-species demand is visible in
! OUTGEN/MODCTL instead of silently dropping out of the metric;
! the metric itself is unchanged.
!
	REAL(KIND=LDP) BA_DEM_EXM
!
! BA_ARG_J / BA_ARG_I / BA_ARG_PCT (diagnostic export, not VADAT):
! (row,depth) and percent size of the dominant demanded correction
! this call -- the JINC/IINC vs JDEC/IDEC winner, written by
! SOLVEBA_V13 every call including LAMBDA. SOLVE_FOR_POPS reads it
! for the same-cell LAMBDA churn streak (early N_CHURN_STREAK bump
! under KNOP); the demand argmax locates the applied correction
! because a LAMBDA update applies STEQ scaled.
!
	INTEGER BA_ARG_J,BA_ARG_I
	REAL(KIND=LDP) BA_ARG_PCT
!
! Block-triangular trace polish (edited 16-Oct-2026).
! Rows exempted by the BA_DEM floors are trace species: one-way
! coupled (they absorb/emit but do not move J, ED, T or the major
! populations), so once the majors converge they are polished by
! Stage-B sweeps that update ONLY the exempted rows in SOLVEBA_V13
! while the field and majors are held. Relative change is the wrong
! convergence metric over ~50 decades of population, so Stage B is
! judged on the absolute committed change BA_TR_ABS = max |dn| over
! trace rows, normalized by POP_ATOM (fraction of the local gas).
!
! BA_TR_MAXSWP (VADAT [BA_TR_MAXSWP], default 3): maximum Stage-B
! sweeps after the major-species MAXCH<EPS condition is met; 0
! disables the polish entirely. Sweeps exhausted -> the exit fires
! regardless of trace state: trace species must never pin the run.
! BA_TR_ABSMAX (VADAT [BA_TR_ABSMAX], default 1.0D-8): trace
! convergence threshold on BA_TR_ABS.
! BA_TR_ABS (diagnostic export): written by SOLVEBA_V13 on every
! call, 0 when no row is exempted.
! BA_TRACE_PHASE / BA_TR_NSWP (module state): set/reset in
! CMFGEN_SUB; BA_TRACE_PHASE tells SOLVEBA_V13 to commit only the
! exempted rows and restore majors/T/ED from POPS_OLD.
!
	LOGICAL BA_TRACE_PHASE
	INTEGER BA_TR_NSWP
	INTEGER BA_TR_MAXSWP
	REAL(KIND=LDP) BA_TR_ABS
	REAL(KIND=LDP) BA_TR_ABSMAX
!
! BA_EX_RELFRAC (VADAT [BA_EX_RELFRAC], default -1=off, 18-Oct-2026):
! relative floor applied ONLY to the converged-exit demand metric.
! Rows with POPS(J,I) < BA_EX_RELFRAC*MAXVAL(POPS(1:NT-2,I)) are
! skipped when SOLVEBA_V13 computes BA_EX_MAXCH, the demand the
! exit gates on; MAXCH itself, the committed scan, the histogram,
! and the level-check vectors keep every row, so the full demand
! stays printed and nothing leaves the applied corrections. This
! replaces the removed BA_DEM_RELFRAC, which exempted the same rows
! from the reported metric and let a converged exit fire while
! ~700 rows/depth still demanded >0.1% invisibly. With the exit
! variant the hidden demand is exported every call as BA_DEM_EXR
! and saturates/holds the exit through the same BA_DEM_EXIT_OK test
! as BA_DEM_EXM. BA_EX_MAXCH is the raw max over non-exempted
! rows (no NV-th-largest reduction), so it is never looser than
! MAXCH; when the flag is off BA_EX_MAXCH=MAXCH and BA_DEM_EXR=0
! and the default path is unchanged.
!
	REAL(KIND=LDP) BA_EX_RELFRAC
	REAL(KIND=LDP) BA_EX_MAXCH
	REAL(KIND=LDP) BA_DEM_EXR
!
! BA_MAXCH_FAIL (VADAT [BA_MAXCH_FAIL], default 1.0D30 = off):
! same-call hard rejection for a committed non-LAMBDA step in
! SOLVEBA_V13. The residual-acceptance net (DO_BA_RES_ACC) judges a
! step on the NEXT call, so a run with resacc off -- or any call the
! net is not armed on -- has no path that vetoes a committed update:
! the scale limits bound each correction but never refuse it
! (committed a 400% change on a raw 1.0E+7
! demand with zero rejects). When the committed change MAXCH_APP
! exceeds BA_MAXCH_FAIL, or any population came out non-finite, POPS
! is restored to the pre-step snapshot and BA_STEP_REJECTED is
! raised; SOLVE_FOR_POPS then forces a BA recompute and demotes via
! the existing BA_REJ_THIS path. Inert at the default.
!
! Interaction with MAX_LIN: MAX_LIN_COR clips each correction at a
! factor MAX_LIN (a 5 clip permits ~400% committed changes), so a
! BA_MAXCH_FAIL below the clip ceiling rejects every step that had
! to be clipped -- which is the intended use: a clipped step is by
! construction distrusted. Set BA_MAXCH_FAIL above the ceiling to
! let clipped steps commit, or leave it off to clip-and-commit as
! before.
!
	REAL(KIND=LDP) BA_MAXCH_FAIL
!
! DO_FG13_ALO (VADAT [DO_FG13_ALO], default F): use the diagonal
! Olson-Auer-Buchler approximate Lambda operator that FG_J_CMF_V13
! stores per frequency to restore continuum self-coupling (dJ/dCHI,
! dJ/dETA diagonals in TX) on the DO_NONMONO_SOB + USE_LAM_ES path.
! Without it that path runs a pure Lambda iteration for every
! continuum term (endgame contracts at ~0.9986/iteration). The
! diagonal is the consistent linearization of the forward solve V13
! actually performs; off-diagonal propagation and the dS terms are
! neglected, as in the Knop solver's FG ALO. Opt-in: default F keeps
! the validated all-zero continuum Jacobian.
!
	LOGICAL DO_FG13_ALO
!
! DO_SOB_CLAMPED_LINES (VADAT [DO_SOB_CLAMPED_LINES], default F):
! diagnostic flag -- passes the clamped SIGMA (infrastructure
! gradient, >= -0.999) instead of SIGMA_TRUE to the Sobolev line
! operators (SOBJBAR_SIM, SOB_RH_COUPLE, SOBEW) on the
! DO_NONMONO_SOB path. Under USE_LAM_ES=T the V13 continuum
! formal solve is built on clamped SIGMA, so this makes every
! operator feeding the SE system share one velocity gradient.
! Purpose: test whether the ex_maxch demand floor in sigma < -1
! zones comes from the clamped/unclamped operator inconsistency.
! The resulting physics is biased (compressed-zone Sobolev optical
! depths too thick) -- convergence test only, not a production
! option. Default F keeps the normal SIGMA_TRUE line rates.
!
	LOGICAL DO_SOB_CLAMPED_LINES
!
! SOB_RH_TEST_S1 (VADAT [SOB_RH_TEST_S1], default F): diagnostic --
! SOB_RH_COUPLE additionally accumulates the partner sum with unit
! source function S=1 at every depth. The remote mean intensity at I
! cannot physically exceed the brightest coupled emitter, so a
! unit-source dJ above ~1 means the discrete two-point kernel is
! overcounting (missing third-resonance extinction). Reported as
! 'max dJ(S=1)' alongside the normal diagnostics. No effect on the
! physics when off.
!
	LOGICAL SOB_RH_TEST_S1
!
! DO_SOB_FG_KNOP (VADAT [DO_SOB_FG_KNOP], default F): under
! DO_NONMONO_SOB + USE_LAM_ES=T, replace the stock FG_J_CMF_V13
! formal solve with FG_J_CMF_NONMONO_V1 -- the sign-aware Knop
! solver that keeps chi_hat = chi + |GAM|/dLOG_NU positive in
! compression and couples the frequency advection term upwind by
! the sign of GAM. V13 clamps SIGMA_RAY to >= -0.999, so it is
! expansion-biased wherever sigma_true < -1; the 26-Oct audit of
! the _saw ex_maxch floor localised the stall to exactly those
! depths, and a clamped-lines probe showed the two operators
! disagree about the equilibrium catastrophically. The flag also
! routes the continuum ALO to GET_FG_ALO_DIAG (the Knop solver's
! own diagonal), turns on DO_KNOP_REFRESH (the lagged compressing
! branch needs it), and shares the KNOP-gated moment fill and
! ZERO_FLUX outer-flux bookkeeping in COMP_J_BLANK. Default F
! keeps the validated V13 path.
!
	LOGICAL DO_SOB_FG_KNOP
!
! DO_ES_ALI (VADAT [DO_ES_ALI], default F): accelerated (ALI)
! convergence of coherent electron scattering inside the formal-J
! loop in COMP_J_BLANK. The live gate is USE_LAM_ES=T (V13 solver
! under DO_NONMONO_SOB, KNOP solver under DO_NONMONO_KNOP; excluded
! under DO_SOB_FG_KNOP). The stock loop sets RJ=TC (plain Lambda
! iteration) and exits on the Eddington-factor test alone, so an
! electron-scattering dominated atmosphere gets ~2 Lambda steps per
! great iteration. With DO_ES_ALI=T each pass applies an
! Olson-Auer-Buchler Jacobi update built on the solver's stored
! diagonal (GET_FG13_ALO_DIAG / GET_FG_ALO_DIAG) and the loop keeps
! iterating until the RJ update is below ES_ALI_TOL or J_IT_COUNTER
! reaches ES_ALI_MAX (clamped to 20, the existing forced exit).
! VADAT default F; under DO_NONMONO_SOB + USE_LAM_ES=T an absent
! key auto-sets T (11-Nov-2026, warm-arm evidence in
! docs/audits/SOB_ACCELERATION_RESULTS.md) provided COHERENT_ES and
! not DO_SOB_FG_KNOP -- an explicit F remains the opt-out.
! edited 03-Dec-2026: removed the USE_LAM_ES=F gate. The moment
! row treats coherent scattering implicitly rather than as a lagged
! source, so the OAB residual premise does not exist there. Explicit
! F elsewhere leaves the Lambda update and the exit test untouched.
!
	LOGICAL DO_ES_ALI
	REAL(KIND=LDP) ES_ALI_TOL
	INTEGER ES_ALI_MAX
!
! ES_ALI_NFLOOR / ES_ALI_BA_NFLOOR: run-total census of
! denominator-floor activations in the two OAB factors. The J-loop
! DEN floor is hardcoded 0.01 in COMP_J_BLANK (up to a 100x
! accelerated step where DJDETA*chi_scat -> 1); the BA side floors
! at ES_ALI_BA_MIN (default 0.1, up to 10x). The asymmetry is
! deliberate pending E-matrix evidence (ES_ALI_BA_AUDIT.md D6) --
! the counters exist so a run can show whether either floor ever
! engages on a real model. Incremented per (depth,pass) hit;
! printed in the per-sweep ES_ALI summary as running totals.
!
	INTEGER :: ES_ALI_NFLOOR=0
	INTEGER :: ES_ALI_BA_NFLOOR=0
!
! DO_ES_ALI_BA (VADAT [DO_ES_ALI_BA], default F): apply the same
! Olson-Auer-Buchler scattering correction DO_ES_ALI uses inside the
! J loop to the continuum Jacobian in DO_VAR_CONT. Requires
! DO_ES_ALI=T (CHECK_PARAM_CONSISTENCY stops otherwise): the factor
! presumes the ES-relaxed J iterate that only the ES-ALI J-loop
! update produces. The stored diagonal is the bare-Lambda response
! dJ/d(ETA,CHI); after the converged ES iterate the effective
! response is larger by 1/(1 - DJDETA*chi_scat). Without the factor
! the BA linearization under-corrects every iteration -- a
! fixed-ratio decay of the dominant error mode (measured ~0.97/it
! on the 2.82d SOB model). ES_ALI_BA_MIN floors the amplification
! denominator (default 0.1, cap 10x) where the J-loop DEN floor is
! 0.01 (cap 100x) -- the asymmetry is deliberate pending
! E-matrix evidence; ES_ALI_BA_NFLOOR counts activations.
! Active only where the ALO fill runs on a lagged-ES formal-J
! route (DO_FG13_ALO or DO_SOB_FG_KNOP paths); the correction is
! applied per depth to every filled band, so it composes with
! DO_FG13_ALO_TRI. CHECK_PARAM_CONSISTENCY rejects it on SOB +
! USE_LAM_ES=F because the moment row is already ES-implicit.
! Default F leaves the linearization unchanged.
!
	LOGICAL DO_ES_ALI_BA
	REAL(KIND=LDP) ES_ALI_BA_MIN
!
! DO_FG13_ALO_TRI (VADAT [DO_FG13_ALO_TRI], default F): use the
! off-diagonal Lambda* entries stored by FG_J_CMF_V13
! (GET_FG13_ALO_TRI) to fill the K-1 and K+1 columns of TX in
! DO_VAR_CONT. The banded dJ_LOC machinery then puts the depth
! coupling into the BA off-diagonal blocks -- effective only with
! SOL_METH=TRI/NUM_BNDS=3; with NUM_BNDS<3 the fill is skipped and
! the diagonal path is unchanged. Ray-node neighbors are assigned
! to depth neighbors (exact on the non-inserted radial grid,
! approximate otherwise); only the direct source coefficients of
! the formal integral are retained. Requires DO_FG13_ALO (itself
! auto-set under DO_NONMONO_SOB + USE_LAM_ES=T). Default F keeps
! the diagonal-only Jacobian.
!
	LOGICAL DO_FG13_ALO_TRI
!
! BA_LUM_GATE and BA_LUM_DCHG are retained as accepted VADAT keys for
! restart compatibility. They no longer affect convergence: shocks
! permit physical luminosity deposition between the inner and outer
! boundaries. SOLVE_FOR_POPS reports the ratio and drift as diagnostic
! values only.
!
	LOGICAL BA_LUM_GATE
	REAL(KIND=LDP) BA_LUM_DCHG
!
! POPS_BA_SAVE: pre-step population snapshot taken at the start of
! each non-LAMBDA SOLVEBA call, so a residual-rejected BA step can
! be rolled back on the next call. Allocated (NT,ND) on first use.
!
	REAL(KIND=LDP), ALLOCATABLE :: POPS_BA_SAVE(:,:)
!
! Convergence diagnostics + phased iteration control (dev7,
! 30-Sep-2026 session). Everything here is either off by default
! or identical to the pre-existing path when left at its default.
!
! OUT_LEVEL (VADAT [OUT_LEVEL], default 1): output verbosity.
! CONV_DIAG_LVL is the legacy spelling and has the same effect when
! OUT_LEVEL is absent. The levels are output-only:
!   0 = iteration framing, parser-stable summary lines, and ISSUES
!   1 = default summary tables, RUNAWAY top-N, ITER_SUM, ISSUES
!   2 = the former full output volume in the current layout
!   3 = full per-pass moment-refresh detail
!
	INTEGER CONV_DIAG_LVL
	INTEGER OUT_LEVEL
!
! LUM_RATIO_OI: outer/inner radiative luminosity ratio
! RLUMST(1)/RLUMST(ND), set in CMFGEN_SUB just before the
! SOLVE_FOR_POPS call (RLUMST lives in RADIATION_MOD).
! Diagnostic only. LUM_OUT_ABS: |RLUMST(ND)| itself -- the runaway
! detector needs the absolute value because the ratio degenerates
! when the inner luminosity pegs at zero.
!
	REAL(KIND=LDP) LUM_RATIO_OI
	REAL(KIND=LDP) LUM_OUT_ABS
!
! Luminosity runaway guard (KNOP only): a call whose outer
! luminosity grew by more than LUM_DIV_FAC over the previous call
! counts toward LUM_DIV_N consecutive-growth trips of LUM_BLOCKED;
! beyond LUM_DIV_CAP (L_sun units) the state is past recovery and
! SOLVE_FOR_POPS stops as non-convergent. Defaults bound a
! -class runaway (5.7E9 -> 6.2E28 L_sun in 5 calls)
! inside ~5 iterations instead of a full frozen-cycle budget.
! LUM_DIV_N=0 disables the guard entirely.
!
	REAL(KIND=LDP) LUM_DIV_FAC
	INTEGER LUM_DIV_N
	REAL(KIND=LDP) LUM_DIV_CAP
!
! LUM_DIV_FAC2/LUM_DIV_N2 (17-Oct-2026): slow-streak tier of the
! same guard. FAC=1E2/N=3 only sees abrupt jumps; a sustained
! geometric runaway of ~10x per call (9.5E9 -> 5.9E14 L_sun in
! 7 iterations) never increments it. The second tier trips on
! LUM_DIV_N2 consecutive calls each above factor LUM_DIV_FAC2.
! LUM_DIV_REC is the latch-recovery factor: once tripped,
! LUM_BLOCKED stays latched until L_out falls below
! LUM_DIV_REC*pre-runaway level (0 = hold until the cap or freeze
! limit stops the run).
!
	REAL(KIND=LDP) LUM_DIV_FAC2
	INTEGER LUM_DIV_N2
	REAL(KIND=LDP) LUM_DIV_REC
!
! LUM_DIV_FAC3/LUM_DIV_N3 (29-Oct-2026): drift tier of the same
! guard. Both existing tiers need per-call growth above 5x/100x;
! the restart runaway grew ~2%/call for
! 300 calls (1.6E9 -> 1.2E10, then non-finite) while pops were
! held -- a slow drift neither tier counted. The third tier trips
! on LUM_DIV_N3 consecutive calls each above factor LUM_DIV_FAC3.
! Default off (N3=0): a legitimate re-equilibration of the field
! after a cold rebuild can also produce a sustained slow climb, so
! enabling is a per-run policy.
!
	REAL(KIND=LDP) LUM_DIV_FAC3
	INTEGER LUM_DIV_N3
!
! LUM_DIV_RWARM (29-Oct-2026): calls after process start during
! which the absolute LUM_DIV_CAP stop is suppressed. A cold
! I_NEXT rebuild leaves the outer-luminosity diagnostic orders of
! magnitude nonphysical for tens of iterations while the lagged
! field converges (1.05E12 at decaying to 3E11 by
!  against a converged-pops formal L_out of 2.5E9) -- the cap
! reads initialization as past-recovery and kills every such
! restart. Streak latching and the non-finite stop stay armed in
! the window, so a genuine runaway still holds/stops. Default 0:
! stock cap behaviour.
!
	INTEGER LUM_DIV_RWARM
!
! GS_FOREIGN_SEED (VADAT [GS_FOREIGN_SEED], default F): allow a
! tag-mismatched FGINEXT_GS to be restored as a seed field on warm
! restart. The tag normally ties the stored I_NEXT generation to the
! SCRTEMP pops generation; a fingerprint-valid file from a DIFFERENT
! run of the same model (e.g. a converged SOB run seeded into KNOP)
! is still a far better GS seed than a cold zero rebuild -- the
!  and restarts both diverged from I_NEXT=0. Restored
! seed stays immature (I_NEXT_GS_OK=F), so N_LAM_RWARM/freeze still
! force LAMBDA until the map re-converges.
!
	LOGICAL GS_FOREIGN_SEED
!
! KN_LUM_TRACE (VADAT [KN_LUM_TRACE], default F): scan STEQ_T for a
! non-finite entry after each energy-equation accumulation site in
! the real sweep and report the first site, frequency, depth, and
! operand values that produced it. The / restarts die
! on the SOLVE_FOR_POPS luminosity non-finite stop because DEP_RAD_EQ
! (=STEQ_T) is NaN at the boundary depths, but STEQ_T is built up
! from several terms so the culprit is not identifiable from the
! luminosity alone. Diagnostic only; default path unchanged.
!
	LOGICAL KN_LUM_TRACE
!
! KN_REPAIR_T (VADAT [KN_REPAIR_T], default F): when a restored
! checkpoint carries a non-finite or non-positive T (a crash during a
! non-finite update writes the NaN into SCRTEMP), rebuild that depth
! from the nearest finite neighbor on iteration entry. T is re-solved
! the same iteration, so a poisoned checkpoint self-heals instead of
! dying mid-sweep. Lets a warm restart degrade gracefully to a
! scratch-like start; default path unchanged.
!
	LOGICAL KN_REPAIR_T
!
! GS_HOLD_POPS (VADAT [GS_HOLD_POPS], default F): on a GS-freeze
! iteration, snapshot POPS before the forced-LAMBDA SOLVEBA update
! and restore them afterwards, so the sweep converges the lagged
! coupling field at fixed populations (Knop Paper II nested
! iteration ordering -- the field is a fixed point for the current
! populations, not a moving target). GS_POPS_HELD records that the
! current call rolled its update back; GS_ATTEMPT_APP keeps the
! attempted committed change for the diagnostics; POPS_GS_SAVE is
! the pre-solve snapshot, allocated (NT,ND) on first use. The T and
! ED rows are held as well -- the freeze is meant to be a
! transfer-only sweep.
!
	LOGICAL GS_HOLD_POPS
	LOGICAL GS_POPS_HELD
!
! GS_FREEZE (22-Oct-2026): promoted from a SOLVE_FOR_POPS local so
! CMFGEN_SUB can refuse the one-time DO_LAM_AUTO handoff while the
! lagged field is still immature -- a damped freeze-trial call's
! quiet MAXCH_CTRL is not convergence evidence. Re-derived every
! SOLVE_FOR_POPS call (reset .FALSE. at entry, KNOP-only), so no
! stale state survives between calls.
!
	LOGICAL GS_FREEZE
	REAL(KIND=LDP) GS_ATTEMPT_APP
	REAL(KIND=LDP), ALLOCATABLE :: POPS_GS_SAVE(:,:)
!
! BA_HOLD_RESTORE_REVIVAL: bumped by SOLVEBA_V13 when a whole-grid BA
! restore finds a live hold snapshot fresher than its own and swaps
! restore sources. Nonzero means the POPS_BA_SAVE/POPS_GS_SAVE
! overlap contract was exercised -- zero is the expected steady
! state. (edited 17-Oct-2026)
!
	INTEGER*8 :: BA_HOLD_RESTORE_REVIVAL=0_8
!
! ------------------------------------------------------------------
! JFNK (Jacobian-Free Newton-Krylov) population solver.
!
! USE_JFNK_SOLVER (VADAT [DO_JFNK], default F; [USE_JFNK] accepted
! as a deprecated alias): route the population correction solve
! inside SOLVE_FOR_POPS to the JFNK Newton-Krylov solver
! (JFNK_SOLVE_CORR_V1) instead of the direct SOLVEBA_V13
! factorization. Requires DO_NONMONO_KNOP=T or DO_NONMONO_SOB=T;
! default preserves the original path bit-for-bit.
!
! JFNK_COUPLED (VADAT [JFNK_COUPLED], default F): the frontier
! option -- evaluate the statistical-equilibrium residual with a
! FRESH formal solution at the perturbed populations (each residual
! evaluation re-runs the opacity -> COMP_J_BLANK -> radiative-rate
! chain via JFNK_SWEEP_CB -> JFNK_RAD_SWEEP_V1), so the
! finite-difference JVP probes the full dJ/dn coupling. This is
! the Arramy et al. (2024, A&A 690, A12) formulation: Newton on the
! coupled SE+RTE system. When F, the residual uses the stored
! (fixed-J) radiative rates -- the same fixed-J system SOLVEBA
! solves exactly, run through the globalized Newton machinery.
!
! JFNK_COUPLED_SOB (VADAT [JFNK_COUPLED_SOB], default F): admit
! JFNK_COUPLED under DO_NONMONO_SOB. The sweep callback then also
! replays the line-frequency section (SET_LINE_OPAC bookkeeping is
! already part of the continuum loop; the replay adds the
! SECTION='LINE' pass: SUB_SOB_LINE_V3 Sobolev rates plus the
! line-group continuum solve) so the coupled residual is the same
! equation the outer iteration assembles. Even with the flag on,
! the coupled tier is never demand-admitted under SOB -- it fires
! only as the reach-fail fallback when the frozen tier certifies
! the residual unreachable. Default F keeps the reader forcing
! JFNK_COUPLED=F and the SOB path frozen-only, bit-identical.
!
! JFNK_CPL_SOB_MAX_EVALS (VADAT [JFNK_CPL_SOB_MAX_EVALS], default
! 0 = inherit): residual-eval cap for a coupled-SOB activation,
! layered over the effective JFNK_MAX_EVALS/rung trim. A
! reach-fail fallback is denied when the remaining cap cannot
! afford the consistency eval plus a few GMRES matvecs.
!
! JFNK_CPL_SOB_EACH (VADAT [JFNK_CPL_SOB_EACH], default F): rerun
! the coupled-vs-production residual consistency check at every
! coupled-SOB activation instead of only the first.
!
! JFNK_CPL_SOB_TOL (VADAT [JFNK_CPL_SOB_TOL], default 1.0D-5):
! weighted relative tolerance of the consistency check. The
! coupled eval re-solves J iteratively while production stored
! J from the same fixed point, so an exact bitwise match is
! unreachable -- the observed re-solve noise floor is ~1D-8. The
! gate exists to catch a different equation (missing replay
! terms give O(1) row errors), not solver truncation.
!
! The remaining keys mirror the V4/V6 JFNK implementation:
! solver tolerances, GMRES restart, trust-region (hookstep)
! controls, correction cap, preconditioner selection.
! ------------------------------------------------------------------
!
	LOGICAL USE_JFNK_SOLVER
	LOGICAL JFNK_COUPLED
	LOGICAL JFNK_COUPLED_SOB
	INTEGER JFNK_CPL_SOB_MAX_EVALS
	LOGICAL JFNK_CPL_SOB_EACH
	REAL(KIND=LDP) JFNK_CPL_SOB_TOL
! Internal runtime state (no VADAT key): true when [USE_JFNK]=T (default
! F) commits a best iterate, rebuilt baseline, or clipped Newton update.
! Convergence and phased-T gates must not count it as solved.
	LOGICAL :: JFNK_UNCONVERGED_COMMIT=.FALSE.
! Same runtime class (no VADAT key): true only when the driver's JFNK
! branch actually committed a Newton correction this call. Admission
! alone -- demand/reach/direction-gate defers, stagnation fallbacks,
! cooldown calls -- ends in an ordinary caller-mode BA step, whose
! SCRTEMP record is a valid Lambda-map iterate and must not contaminate
! the NG secant window.
	LOGICAL :: JFNK_COMMITTED=.FALSE.
! JFNK_ANY_ITER (VADAT [JFNK_ANYITER], default F): debug/bring-up
! only -- lets the JFNK correction solve fire on a LAMBDA-designated
! call, so the machinery (residual/JVP/preconditioner path) can be
! exercised without waiting for the mode controller to release a full
! iteration. The applied update still passes through the normal
! commit/hold/resacc logic, so a Lambda-hold iteration discards it.
	LOGICAL JFNK_ANY_ITER
! JFNK_IN_EVAL: internal runtime flag (no VADAT key). Set only while
! JFNK_RAD_SWEEP_V1 re-runs the continuum sweep for a trial residual
! evaluation. COMP_J_BLANK checks it to suppress its WRITE(LU_EDD)
! updates of the lagged-J store in EDDFACTOR -- evals must read the
! outer-iteration records but never overwrite them, else perturbed
! trial J pollutes the J initial guess for the next real sweep.
	LOGICAL JFNK_IN_EVAL
! JFNK_EVAL_BROKEN: internal runtime flag (no VADAT key), companion of
! JFNK_IN_EVAL. COMP_J_BLANK sets it in place of a STOP when a
! data-integrity or blowup check fails inside an eval sweep -- a STOP
! there would kill the whole run mid-JVP instead of flagging the eval.
! JFNK_RAD_SWEEP_V1 consumes it in its epilogue by forcing a sentinel
! residual (SE%STEQ), which JFNK_RESIDUAL_V1's |Y|>1D30 cap turns into
! jfnk_resid_nbad>0, so the driver falls back to LAMBDA/BA. Cleared at
! each sweep entry; meaningless outside JFNK_IN_EVAL=T regions.
	LOGICAL JFNK_EVAL_BROKEN
! JFNK_QUIET_IO: internal runtime flag (no VADAT key). Set inside the
! JFNK-internal routines that re-enter GENERATE_FULL_MATRIX_V3
! (JFNK_ASSEMBLE_STEQ_V1, JFNK_BUILD_BA_RAD_V1, the preconditioner
! build) to suppress the BA_ASCI depth dumps -- without it every
! residual eval and Krylov matvec rewrites ~100 MB of scratch files
! that only make sense as a per-iteration production diagnostic.
	LOGICAL JFNK_QUIET_IO
	INTEGER JFNK_MAX_NEWTON
	INTEGER JFNK_M_GMRES
	INTEGER JFNK_MAX_GMRES
	INTEGER JFNK_GMRES_RST
! JFNK_LGMRES / JFNK_LGMRES_K (VADAT [JFNK_LGMRES]/[JFNK_LGMRES_K],
! defaults F/2): retain up to K per-cycle solution corrections and
! augment each restart's least-squares over them (Baker, Jessup &
! Manteuffel 2005). Experimental; right-preconditioned solves only.
	LOGICAL JFNK_LGMRES
	INTEGER JFNK_LGMRES_K
! JFNK_GDEFL / JFNK_GDEFL_K (VADAT, defaults F/4): GMRES-DR deflated
! restarting -- at each restart, keep the smallest-|theta| harmonic
! Ritz directions of the completed cycle in the shared augmentation
! slots (Morgan 2002; GCRO-DR, Parks et al. 2006). One jj x jj DGEEV
! per restart, no extra residual evals. JFNK_RECYC (default F)
! carries the retained set across GMRES solves within an activation.
! JFNK_CYCSTALL (default F) exits the Krylov solve after
! JFNK_CYCSTALL_N (default 2) consecutive cycles that each trim the
! LS residual by less than JFNK_CYCSTALL_FAC (default 0.02), handing
! the partial direction to the Newton inexact-direction gate instead
! of spending the iteration cap on an invariant space.
	LOGICAL JFNK_GDEFL
	INTEGER JFNK_GDEFL_K
	LOGICAL JFNK_RECYC
	LOGICAL JFNK_CYCSTALL
	REAL(KIND=LDP) JFNK_CYCSTALL_FAC
	INTEGER JFNK_CYCSTALL_N
! JFNK_CAP_STEP (VADAT [JFNK_CAP_STEP], default F): when the finished
! Newton step exceeds the |s|_inf cap, clip only the over-bound
! components instead of uniformly shrinking the whole direction. With
! an accurate banded preconditioner the exact Newton step's inf-norm is
! set by weakly-coupled rows; uniform scaling then discards most of the
! usable correction on every other row, which is what forced the long
! clipped-ratchet sequences on the 2.82d SOB runs.
	LOGICAL JFNK_CAP_STEP
	REAL(KIND=LDP) JFNK_GTOL
	REAL(KIND=LDP) JFNK_GMRES_STAG
	REAL(KIND=LDP) JFNK_TOL_REL
	REAL(KIND=LDP) JFNK_EPS_JVP
	REAL(KIND=LDP) JFNK_DEL_INIT
	REAL(KIND=LDP) JFNK_MNDL
	REAL(KIND=LDP) JFNK_MXDL
	LOGICAL JFNK_FIXED_T
	LOGICAL JFNK_VERBOSE
	LOGICAL JFNK_DIAGNOSTIC	!VADAT [JFNK_DIAG], default F
	INTEGER JFNK_WARMUP
	REAL(KIND=LDP) MAX_JFNK_COR
	LOGICAL JFNK_APPLY_BA_RIDGE
	REAL(KIND=LDP) JFNK_BA_RIDGE_FAC
	REAL(KIND=LDP) JFNK_RIDGE_PIV
	REAL(KIND=LDP) JFNK_MAXCH_CNV
	REAL(KIND=LDP) JFNK_POP_FLOOR
	LOGICAL JFNK_PRECOND_REFINE
	LOGICAL JFNK_LEFT_PRECOND
!
! JFNK_FADAPT_V (VADAT [JFNK_FADAPT], default T): selects the
! Eisenstat-Walker adaptive GMRES forcing term inside
! jfnk_solver_v1.f90 (Choice-2 eta_k = gamma*(|F_k|/|F_{k-1}|)^alpha
! with the eta_{k-1} safeguard). F restores the fixed user gtol --
! the fixed path stays one branch away for A/B comparison.
! (edited 17-Oct-2026)
!
	LOGICAL :: JFNK_FADAPT_V=.TRUE.
!
! JFNK_FD_COMPLEX (VADAT [JFNK_FDCPLX], default F): request the
! complex-step JVP mode (Martins & Ning 2021) in place of the
! forward-difference JVP. The perturbation path is not ported --
! enabling it fails closed at admission; see
! docs/audits/JFNK_COMPLEX_STEP.md for the port plan.
! (edited 17-Oct-2026)
!
	LOGICAL :: JFNK_FD_COMPLEX=.FALSE.
!
! JFNK_ENRICH_SFR (VADAT [JFNK_ESFR], default F): request the
! source-function-response enrichment term (Arramy et al. 2024,
! eqs. 55-61) using the previous Newton update's stored dJ/dn
! estimate. No stored-dJ channel exists in this tree yet --
! enabling it warns and runs plain enrichment until the channel
! lands (see docs/audits/ROBUSTNESS_AUDIT_2026-10.md, W23).
! (edited 17-Oct-2026)
!
	LOGICAL :: JFNK_ENRICH_SFR=.FALSE.
!
! JFNK_ENRICH_ARN (VADAT [JFNK_ENRICH_ARN], default F): replace the
! coordinate-anchor enrichment basis with a short Arnoldi pass on the
! preconditioned operator J M0^-1 started from the normalized
! residual. Each step probes J along u_i = M0^-1 v_i (one JVP), so
! the rank-K update is exact on the subspace GMRES actually explores
! -- the coordinate anchors failed to rotate the stalled direction
! (Oct-2026 experiment). No effect unless
! JFNK_ENRICH is also T.
!
	LOGICAL :: JFNK_ENRICH_ARN=.FALSE.
	REAL(KIND=LDP) JFNK_PC_REFRESH_FRAC
	CHARACTER(LEN=8) JFNK_PRECOND_TYPE
	REAL(KIND=LDP) JFNK_LAM_AUTO_THRESH
	REAL(KIND=LDP) JFNK_COR_GATE
! JFNK_FRZ_GATE (VADAT [JFNK_FRZ_GATE], default 0=off): two-stage
! admission for the cheaper frozen-J Newton (JFNK_COUPLED=F residual
! semantics -- no radiation re-solve per eval). When set, JFNK fires
! with the frozen residual once the demanded correction drops below
! FRZ_GATE; the coupled eval is admitted only when MAXCH also falls
! below JFNK_COR_GATE. Default 0 reproduces the original single-gate
! behavior (one admission point, mode = [JFNK_COUPLED]).
	REAL(KIND=LDP) JFNK_FRZ_GATE
! JFNK_GATE_NREQ (VADAT [JFNK_GATE_NREQ], default 1): hysteresis on
! the admission gates -- Newton fires only after this many
! consecutive correction solves below the applicable gate, so a
! single lucky low-MAXCH Lambda step cannot admit JFNK while the
! field is still drifting. Default 1 reproduces the instantaneous
! gate.
	INTEGER JFNK_GATE_NREQ
! JFNK_DEEPDIAG (VADAT [JFNK_DEEPDIAG], default F): run the
! compression-zone diagnostic suite (linearity probe, FD-eps sweep,
! FD-vs-BA audit, T-column audit) once per process at the first JFNK
! activation. Costs ~12 residual evaluations -- a full formal sweep
! each under JFNK_COUPLED=T -- so it is opt-in only.
	LOGICAL JFNK_DEEPDIAG
! JFNK_MAX_EVALS (VADAT [JFNK_MAX_EVALS], default 0=off): per-
! activation residual-evaluation budget. A coupled eval is a full
! formal sweep; an activation that exhausts the budget gets a
! sentinel residual so Newton rejects and the driver falls back to
! the best-iterate/Lambda path instead of burning sweeps.
	INTEGER JFNK_MAX_EVALS
!
! JFNK_CLIP_RETRY (VADAT [JFNK_CLIP_RETRY], default 2): retained for
! deck compatibility only. JFNK_JVP_V1 replaced the eval-result retry
! with a deterministic a-priori cap on every crossing the residual
! counts (audit issue B, 25-Nov-2026): an unprevented crossing is
! logged and the FD kept as-is at the capped step.
	INTEGER JFNK_CLIP_RETRY
!
! JFNK_JVP_NDIR (VADAT [JFNK_JVP_NDIR], default 4): number of JVPs per
! process that get the FD-vs-BA norm line in JFNK_JVP_V1. Tests
! whether BA agreement on one Krylov direction holds across the
! subspace; the expensive extended block still fires once at most.
	INTEGER JFNK_JVP_NDIR
!
! JFNK_BA_JVP (VADAT [JFNK_BA_JVP], default F): replace the FD JVP with
! the analytic BA diagonal-band matvec. Diagnostic: tests whether FD
! h-adaptivity makes the effective Krylov operator nonlinear.
	LOGICAL JFNK_BA_JVP
!
! JFNK_LINTEST (VADAT [JFNK_LINTEST], default F): once per activation,
! run the JVP operator-consistency probes in JFNK_JVP_V1 on the first
! post-factorization GMRES direction u -- repeatability (same-state
! re-eval), finite-h curvature (Jv at 2*h vs 2*Jv), and additivity
! (J(u+vs) - Ju - Jvs on a unit synthetic direction vs). All probes
! run at the same jfnk_x and the same effective h the production image
! used. Diagnostic only; 4 extra residual evals per admission.
	LOGICAL JFNK_LINTEST
!
! JFNK_HSCAN (VADAT [JFNK_HSCAN], default F): force the one-shot
! extended JVP diagnostic in JFNK_JVP_V1 (worst |FD-BA*v| rows, the
! 8-point h-sweep, baseline/direction/repeat evals, and the per-row
! cancellation-floor SNR table) on the first post-factor direction
! even when the FD-vs-BA mismatch stays below the 10% trigger.
! Also runs the activation-level operator-consistency battery
! (JFNK_OP_PROBE_V1) right after the deferred preconditioner
! factorization: baseline/perturbed residual repeatability, a
! 13-direction FD/JVP/BA sweep with per-direction h-scans, and
! additivity/homogeneity defects, all emitted as OPPROBE lines.
! Roughly 100 residual evals per admission -- expensive under
! JFNK_COUPLED where each eval is a radiation sweep.
	LOGICAL JFNK_HSCAN
!
! JFNK_HADAPT (VADAT [JFNK_HADAPT], default F): adaptive FD-step
! selection. Forces the same one-shot h-sweep as JFNK_HSCAN, then
! picks the sweep multiplier whose JVP best agrees with its adjacent
! neighbor (the stable region between truncation error at large h and
! cancellation noise at small h). The selected multiplier scales the
! post-cap step of every later JVP this run, and the returned image is
! the sweep value at the selected step. If no adjacent pair agrees
! within the 30% tolerance the direction is FD-unresolvable: the JVP
! is flagged failed so the driver defers Newton rather than building a
! Krylov space on an unmeasured derivative.
	LOGICAL JFNK_HADAPT
!
! JFNK_TRES_FAC (VADAT [JFNK_TRES_FAC], default 1.0): GMRES
! true-residual acceptance bound. At every done-exit gmres_m_v1
! measures the true weighted linear residual ||b - A x||_w with one
! extra matvec (unconditional since 03-Nov-2026 -- the Hessenberg
! model residual can sit 15x-450x below the measured value under an
! FD matvec, so a claimed LSQ convergence, res <= tol, is accepted
! only when true_res <= JFNK_TRES_FAC*tol). A rejected claim
! restarts the cycle on the measured true residual (bounded by
! JFNK_GMRES_RST and the iteration cap) or exits with
! jfnk_exit_reason='gmres_tres_reject'. Values <= 0 are invalid and
! revert to 1.0 -- no setting disables the verification; > 1
! relaxes the verified bound, weakening the inexact-Newton
! guarantee (diagnostic use only). Costs one residual eval per
! GMRES done-exit.
	REAL(KIND=LDP) JFNK_TRES_FAC
!
! JFNK_MAX_SEC (VADAT [JFNK_MAX_SEC], default 0 = off): per-activation
! wall-clock budget in seconds, measured from JFNK_INIT_V1. Checked
! alongside the eval budget in JFNK_RESIDUAL_V1 -- an activation that
! overruns returns the sentinel residual so the trust region rejects
! and the caller's LAMBDA/BA path takes over. Guards against the
!  failure mode (~615 s spent on an admission that did no Newton
! work) when the eval count is not the cost driver.
!
	REAL(KIND=LDP) JFNK_MAX_SEC
	LOGICAL JFNK_LINE_SEARCH
	INTEGER JFNK_LS_MAX
	REAL(KIND=LDP) JFNK_LS_BETA
	REAL(KIND=LDP) JFNK_LS_C
	LOGICAL JFNK_LS_NM
	INTEGER JFNK_LS_NMWIN
	LOGICAL JFNK_NM_ACCEPT
	INTEGER JFNK_NM_CREDIT
	CHARACTER(LEN=10) JFNK_STAG_POLICY
	REAL(KIND=LDP) JFNK_LS_MAX_EVALS_FRAC
	REAL(KIND=LDP) JFNK_PC_TAU_FAC
	CHARACTER(LEN=5) JFNK_DESCENT_BASIS
	LOGICAL JFNK_H_FREEZE
	CHARACTER(LEN=14) JFNK_H_FORM
	LOGICAL JFNK_CAUCHY
	CHARACTER(LEN=12) JFNK_RSCALE_MODE
	INTEGER JFNK_MAX_RESTART
	LOGICAL JFNK_USE_BANDED
! JFNK_BANDED_TDMA (default F): factor the assembled banded
! preconditioner by block-Thomas recursion instead of DGBTRF --
! the scalar-band LU is O(N*KL*KU) ~ 3E15 flops on this model
! (infeasible), the block form is ND*(4/3)*NT^3 once per activation.
	LOGICAL JFNK_BANDED_TDMA
! JFNK_SEC_R (default 0=off): rank of the Broyden/secant preconditioner
! update. Pairs (u_i, J*u_i) measured by the JVP are stored and the
! applied inverse is corrected so B'(J*u_i) = u_i on the recorded
! span -- an exact inverse where the BA model is worst.
	INTEGER JFNK_SEC_R
	LOGICAL JFNK_SELECTIVE_JVAR
	REAL(KIND=LDP) JFNK_ROW_TINY
	REAL(KIND=LDP) JFNK_LSQ_LAM
!
! Preconditioner audit keys (jfnk-precond-fixes, Oct-2026). All
! default to the historical behaviour; each is a flagged fix
! described in docs/audits/JFNK_PRECOND_AUDIT.md.
!
! JFNK_PC_SIGN_DIAG (default F): logging-only report at each
! factorization of how many rows carry d<0 with sigma>0, the
! sigma/|d| distribution, and the near-cancellation count -- the
! evidence for or against the signed shift below.
! JFNK_PTC_SIGNED (default F): fold/apply/residual PTC shift uses
! sign(d_i)*sigma_i so |d_i+shift| = |d_i|+sigma_i.
!
	LOGICAL JFNK_PC_SIGN_DIAG
	LOGICAL JFNK_PTC_SIGNED
! JFNK_REG_ZERO_COL (default F): identity-substituted regularized
! rows also have their columns zeroed.
	LOGICAL JFNK_REG_ZERO_COL
! JFNK_ROW_TINY_EQUIL (default F): scale-free near-null row
! classification (row share of its column maxima) instead of the
! raw rowmax-vs-blockmax test.
	LOGICAL JFNK_ROW_TINY_EQUIL
	LOGICAL JFNK_PC_RCOND_GATE
	REAL(KIND=LDP) JFNK_PC_RCOND_MIN
	INTEGER JFNK_PC_ITRY_CAP
! JFNK_PC_QUAL (default F): extra acceptance probe on the LU block
! factorization -- solves M^-1 A v on a fixed non-constant direction
! and rejects when any non-reg component deviates by more than
! JFNK_PC_QUAL_TOL (default 0.5). Catches M^-1 A annihilating a
! near-null direction of A, which the b=M*1 micro-test cannot see.
	LOGICAL JFNK_PC_QUAL
	REAL(KIND=LDP) JFNK_PC_QUAL_TOL
! JFNK_PC_CERT (default F): backward-error certificate on each
! factored depth block -- solves M_s z = M_s v on a fixed probe and
! rejects the factorization when the componentwise relative residual
! exceeds JFNK_PC_CERT_TOL (default 1e-8). Catches DGETRF INFO=0
! blocks whose solve is numerically unfit (audit T21, 25-Nov-2026).
! JFNK_PC_LSQFB (default F): when the LU ridge ladder exhausts at a
! depth, attempt one LSQ normal-equation factorization (certified)
! before falling to Jacobi; the apply then uses DPOTRS there.
	LOGICAL JFNK_PC_CERT
	REAL(KIND=LDP) JFNK_PC_CERT_TOL
	LOGICAL JFNK_PC_LSQFB
	LOGICAL JFNK_PC_PAR_FACTOR
	REAL(KIND=LDP) JFNK_REACH_GATE
	REAL(KIND=LDP) JFNK_COS_MIN,JFNK_JZ_F_MAX,JFNK_CLIP_FRAC_MAX
!
! JFNK_FD_COS_MIN (VADAT [JFNK_FD_COS_MIN], default 0.05): descent
! floor on the FINITE-DIFFERENCE image cos(F,A_FD z) only. The FD
! image prices the true operator the residual re-solve produces;
! stored-BA REACH/COS can pass while the true direction is
! anti-descent (REACH frac 0.735 with
! cos(F,A_FD z) = -0.23). Kept separate from JFNK_COS_MIN so the
! stored-BA policy is untouched.
!
! JFNK_FD_AUTODEF (VADAT [JFNK_FD_AUTODEF], default T): defer any
! admission whose clipped-step FD image is anti-descent
! (cos(F,A_FD z) < 0) even when every threshold is off. Arming this
! also enables the precheck block (one extra residual eval per
! admission). Opt-out for A/B against the pre-guard behaviour.
!
	REAL(KIND=LDP) JFNK_FD_COS_MIN
	LOGICAL JFNK_FD_AUTODEF
!
! DO_BA_DIR_CHK (default FALSE, VADAT [DO_BA_DIR_CHK]): diagnostic-only
! admission of the JFNK precheck machinery on direct-BA iterations.
! Requires DO_JFNK (the residual evaluator, stored-BA capture and
! preconditioner only exist under JFNK arming). On every structurally
! eligible call -- non-LAMBDA, field not GS-frozen, USE_LAM_ES, past
! warmup -- SOLVE_FOR_POPS admits JFNK regardless of the demand gates,
! JFNK_SOLVE_CORR_V1 runs the F(0) identity test, the stored-BA
! reach/direction metrics and the FD-vs-stored-operator check, then
! exits through the info=-2 path so caller-mode SOLVEBA still takes
! the real step. The point: resacc measures the outcome of a BA step
! one call late, but cannot say whether the stored matrix predicted
! it; cos(BAz,A_FDz) and |A_FDz|/|F| price the linearization itself
! at the exact state the BA step linearizes. Frozen-J tier only --
! the operator question does not need a formal sweep per eval.
!
	LOGICAL DO_BA_DIR_CHK
!
! BA_DIRCHK_MAX (VADAT [BA_DIRCHK_MAX], default 1): cap on dirchk
! defer events. Each armed admission spends a
! fresh BA factorization plus ~12 residual/JVP evals on diagnostics
! (~500 s vs ~113 s for a Lambda call), which is a one-time
! investigation cost -- after the cap the dirchk defer disengages
! and JFNK admission proceeds normally, so Newton can actually run.
! -1 restores the uncapped pre-cap behaviour (defer every eligible
! call).
! JFNK_DIRCHK_N counts the defer events; it lives here (not as a
! routine-local SAVE) so SOLVE_FOR_POPS can also drop the dirchk
! admission bypass once the cap is spent.
!
	INTEGER BA_DIRCHK_MAX
	INTEGER JFNK_DIRCHK_N
	INTEGER JFNK_REARM_EVERY
! Budget ladder (17-Oct-2026): JFNK is attempted on every admissible
! call at every rung; failures only trim per-activation budgets toward
! the RUNG_MIN floors, never retire the solver. JFNK_RUNG_MAX is the
! top rung (full floor trim); the MIN_* keys bound how far nits,
! GMRES iters, and residual evals shrink per halving/thirding step.
	INTEGER JFNK_RUNG_MAX
	INTEGER JFNK_RUNG_MIN_NITS
	INTEGER JFNK_RUNG_MIN_GMRES
	INTEGER JFNK_RUNG_MIN_EVALS
	INTEGER JFNK_ROW_DIAG
! JFNK_LAG_FACTORS (VADAT, default F) holds POPION and the level-
! dissolution coefficients at the activation baseline during frozen-J
! residual evaluations. The default residual and all coupled evals
! keep the existing factor refresh behavior.
	LOGICAL JFNK_LAG_FACTORS
!
! JFNK_TAUTO: adaptive damped-T domain inside the JFNK solve. When
! active the VARFIXT depth range is not hard-masked: the T rows of F
! carry the energy residual, the JVP differentiates T, and every
! accepted Newton step has its T components scaled by the current
! ladder damping (JFNK_TAU_ALPHA in JFNK_CMFGEN_INT_MOD) and capped
! at JFNK_TAU_DMAX. This is the STELLA-shock guard: a STELLA T
! profile is not in NLTE equilibrium, so the energy residual starts
! huge and a free Newton step would drive T to unphysical values.
! JFNK_TAUTO defaults to VARFIXT (VADAT FIX_T_AUTO) so the existing
! key switches the JFNK behaviour too; JFNK_TAUTO in VADAT overrides.
!
	LOGICAL JFNK_TAUTO
	REAL(KIND=LDP) JFNK_TAU_A0	! first damping rung
	REAL(KIND=LDP) JFNK_TAU_REL	! |RE|/|RE0| release fraction
	REAL(KIND=LDP) JFNK_TAU_EPS	! |dlogT|inf revert threshold
	REAL(KIND=LDP) JFNK_TAU_DMAX	! hard |dlogT| cap per step
	INTEGER JFNK_TAU_NLOCK	! commits before release allowed
	LOGICAL JFNK_TAU_PCW	! down-weight T rows in PC'd system
!
! W11 census gate (17-Oct-2026): admission-time census of the F(0)
! residual against the stored BA row norms, computed before the LU
! factorization. On the SOB frozen-J residual class the radiation-
! pinned rows leave ~98% of |F| in equations the population-space
! Newton cannot move (SOB 2.82d audit: |BArow|/|F| ~ 1e8-1e9,
! ~39k pop-floor rows), and the reach gate only proves it after the
! expensive CMAT+LU work. All three keys default 0 = off, which
! reproduces the pre-census behaviour exactly; the gate fires on the
! FROZEN tier only (the coupled operator re-solves J per eval, so the
! same census does not certify its reachability).
!   JFNK_CENSUS_STIFF_CUT - row-stiffness cutoff r_i = |BA_i|.inf /
!                            max(|F_i|, floor); rows above count stiff
!   JFNK_CENSUS_STIFF_FRAC - defer when the stiff-row fraction exceeds
!   JFNK_CENSUS_PIN_FRAC - defer when the share of |F| carried by
!                            regularized (near-null / pop-floor) rows
!                            exceeds this
!
	REAL(KIND=LDP) JFNK_CENSUS_STIFF_CUT
	REAL(KIND=LDP) JFNK_CENSUS_STIFF_FRAC
	REAL(KIND=LDP) JFNK_CENSUS_PIN_FRAC
!
! W12 (17-Oct-2026): low-rank field-response enrichment of the
! coupled-tier preconditioner. The stored BA lacks the dJ/dn
! response (the frozen-operator gap of ApJ 2001 10.1086/304873);
! JFNK_ENRICH adds a rank-K correction Delta = W E^T assembled from
! K Jacobian-vector probes (J e_c - BA_A e_c) at the anchor unknowns
! where the stored operator is worst, applied as
! z -> z - U (I + E^T U)^-1 E^T z after the base M0^-1 solve.
!   JFNK_ENRICH - default F (off = byte-identical apply)
!   JFNK_ENRICH_K - anchor count, clamped 2..64
!   JFNK_ENRICH_PERCENT - cap on extra coupled evals per activation,
!                         percent of the activation eval budget;
!                         past it the enrichment is abandoned and the
!                         plain preconditioner runs (0 = off)
!   JFNK_ENRICH_ARN - default F; T swaps the anchor basis for an
!                         Arnoldi pass on J M0^-1 (same K, same cap)
!
	LOGICAL JFNK_ENRICH
	INTEGER JFNK_ENRICH_K
	REAL(KIND=LDP) JFNK_ENRICH_PERCENT
!
! JFNK_DEFER_PROBE (default 0 = off): diagnostic-only cap on
! deferral-path operator probes. When an FD-gate deferral fires,
! the first JFNK_DEFER_PROBE deferred admissions run a multi-h
! FD-vs-BA comparison on the residual-dominant rows (direction
! h-scan on the clipped step, raw-vs-clipped direction, and a
! top-|F| column probe). Pure diagnostics -- the admission still
! defers and no Newton state changes.
!
	INTEGER JFNK_DEFER_PROBE
!
	CONTAINS
!
! BA_TRACE_EVAL (12-Nov-2026): single source of the Stage-B
! trace-polish state machine. CMFGEN_SUB and SOLVE_FOR_POPS both
! call it, so the arming/release truth table cannot drift between
! the driver and the ITER_SUM replica.
!
! States:
!   ACTIVE = nonmono path .AND. BA_TR_MAXSWP>0 .AND.
!            BA_DEM_PFLOOR>0 -- the polish can arm.
!   OFF = nonmono path .AND. (BA_TR_MAXSWP<=0 .OR.
!            BA_DEM_PFLOOR<=0) -- the polish is disabled and the
!            exempted-demand channel releases the exit.
!            BA_TR_MAXSWP=0 is the master off switch;
!            BA_DEM_PFLOOR<=0 switches off the demand channel.
!   NEEDED = ACTIVE .AND. sweeps remain .AND.
!            (material unsaturated exempted demand
!              [MAX(10*EPS,1), BA_SAT_RAW) .OR.
!              (BA_TR_ABSMAX>0 .AND. BA_TR_ABS>BA_TR_ABSMAX) ).
!            BA_TR_ABSMAX=0 disables only the absolute-change leg;
!            the demand leg still arms.
!   DONE = nonmono path .AND. BA_TR_MAXSWP>0 .AND. budget spent.
!
! At the call sites RELEASE = OFF .OR. DONE. NEEDED also releases
! the exempted-demand leg of BA_DEM_EXIT_OK: the would-be exit is
! diverted into a sweep by BA_STAGEB_ARM instead.
!
	SUBROUTINE BA_TRACE_EVAL(T_ACTIVE,T_OFF,T_NEEDED,T_DONE)
	IMPLICIT NONE
	LOGICAL, INTENT(OUT) :: T_ACTIVE,T_OFF,T_NEEDED,T_DONE
	LOGICAL L_NM
	L_NM=DO_NONMONO_SOB .OR. DO_NONMONO_KNOP
	T_ACTIVE=L_NM .AND. BA_TR_MAXSWP .GT. 0 .AND.
	1    BA_DEM_PFLOOR .GT. 0.0_LDP
	T_OFF=L_NM .AND. (BA_TR_MAXSWP .LE. 0 .OR.
	1    BA_DEM_PFLOOR .LE. 0.0_LDP)
	T_NEEDED=T_ACTIVE .AND. BA_TR_NSWP .LT. BA_TR_MAXSWP .AND.
	1    ( (BA_DEM_EXM .GE. MAX(10.0_LDP*EPS,1.0_LDP) .AND.
	2        BA_DEM_EXM .LT. BA_SAT_RAW) .OR.
	3        (BA_TR_ABSMAX .GT. 0.0_LDP .AND.
	4         BA_TR_ABS .GT. BA_TR_ABSMAX) )
	T_DONE=L_NM .AND. BA_TR_MAXSWP .GT. 0 .AND.
	1    BA_TR_NSWP .GE. BA_TR_MAXSWP
	END SUBROUTINE BA_TRACE_EVAL
!
	END MODULE CONTROL_VARIABLE_MOD
