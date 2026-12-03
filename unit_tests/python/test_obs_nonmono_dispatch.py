#!/usr/bin/env python3
"""Static regression checks for the OBS (CMF_FLUX) non-mono fixes.

Pins the OBS-side changes made 09-Nov-2026:

1. INC_GRID/ACCURATE hard rejection on a genuinely non-monotonic
   velocity field (N_NONMONO_OBS>0), inside cmf_flux_sub_v5.f.
2. COMP_JCONT_V4.INC dispatch: under DO_NONMONO_SOB the moment solve
   is MOM_J_CMF_NONMONO_V1 (the population solver), not the clamped
   MOM_J_CMF_V8; stock V8 retained when the flag is off.
3. The FIRST_FREQ one-sided dLOG_NU fix that MOM_J_CMF_NONMONO_V1
   needs at the bluest frequency (chi_hat consumes dLOG_NU even
   under INIT).
4. DO_NONMONO_FREQ_MATCH obs-side mirror of the VADAT auto-set
   (absent -> T, explicit F -> overridden with a banner) under
   DO_NONMONO_KNOP or DO_NONMONO_SOB+USE_LAM_ES=F, forwarded to
   SET_FG_FREQ_MATCH / SET_MOM_FREQ_MATCH.
5. OBS_FRAME_SUB_V9 edge-clamp census (N_EDGE_CLAMP etc.) at the
   three clamp sites and the post-loop report.
6. CHK_OBS_FLUX guards before the OBSFLUX/OBSFRAME writes and the
   OBS_FREQ strictly-decreasing check after INS_LINE_OBS_V4.
7. COMP_JCONT_V4.INC FG dispatch (10-Nov-2026): FG_J_CMF_NONMONO_V1
   is gated on DO_NONMONO_KNOP alone -- a DO_NONMONO_SOB population
   was converged on the clamped-SIGMA V13 formal J, so its OBS render
   must use the clamped V12, not the Knop solver (cold I_NEXT on the
   fine OBS grid distorted the spectrum).
8. VINF coverage sizing (22-Nov-2026): the OBS grid margins
   (NU_MIN_OBS/NU_MAX_OBS, INS_LINE_V5/V4 extents) must use the full
   |V| range whenever the RVTJ field is genuinely non-monotonic
   (N_NONMONO_OBS>0), not only when a solver flag is set.  A stock-J
   render admitted under ALLOW_NONMONO_OBS under-covered the red
   anchor when VINF stayed at the slow V(1) wind speed while the
   interior ejecta moved >100x faster, and NU_MIN_OBS co-scales with
   NU(NCF) so no MIN_CF override could repair it (jobs 13557228,
   13558872 both died on GLOBAL_CMF_GRID_UNDERCOVERAGE at the same
   0.977 required/edge ratio).
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "cmfgen"
SUB = (SRC / "obs/cmf_flux_sub_v5.f").read_text()
INC = (SRC / "obs/COMP_JCONT_V4.INC").read_text()
OBSF = (SRC / "obs/obs_frame_sub_v9.f").read_text()
RDC = (SRC / "obs/rd_cmf_flux_controls.f").read_text()
MODF = (SRC / "obs/cmf_flux_cntrl_var_mod.f").read_text()


def section(source, start, end):
    first = source.index(start)
    last = source.index(end, first)
    return source[first:last]


def check(name, passed):
    if not passed:
        raise AssertionError(name)
    print(f"[PASS] {name}")


def test_inc_grid_rejection():
    """ACCURATE=T must abort on a genuinely non-monotonic field."""
    body = section(
        SUB,
        "IF(ACCURATE .AND. N_NONMONO_OBS .GT. 0)THEN",
        "END IF",
    )
    check(
        "INC_GRID rejection gated on the actual field (N_NONMONO_OBS)",
        "N_NONMONO_OBS .GT. 0" in body,
    )
    check(
        "INC_GRID rejection aborts",
        "STOP" in body,
    )
    check(
        "rejection diagnostic names EXTEND_VTSIGMA log(V) hazard",
        "EXTEND_VTSIGMA" in body and "log(V)" in body,
    )
    # The check must sit AFTER the detector that fills N_NONMONO_OBS,
    # i.e. after the detector's closing block, before the frequency
    # grid is built.
    det_end = SUB.index("INC_GRID=T (ACCURATE) is not supported")
    det_pos = SUB.index("N_NONMONO_OBS=N_NONMONO")
    check(
        "INC_GRID check runs after the velocity detector",
        det_end > det_pos,
    )


def test_moment_dispatch():
    """SOB+LAM_ES=F routes to MOM_J_CMF_NONMONO_V1; stock keeps V8."""
    body = section(
        INC,
        "ELSE IF(USE_LAM_ES)THEN",
        "CALL TUNE(ITWO,'MOM_J_CMF')",
    )
    check(
        "nonmono dispatch gated on DO_NONMONO_SOB",
        "IF(DO_NONMONO_SOB)THEN" in body,
    )
    check(
        "SET_MOM_NU_NEXT called before the solver",
        body.index("CALL SET_MOM_NU_NEXT")
        < body.index("CALL MOM_J_CMF_NONMONO_V1"),
    )
    call = section(
        body, "CALL MOM_J_CMF_NONMONO_V1", "\n\t       ELSE"
    )
    check(
        "SIGMA_TRUE passed to the nonmono moment solver",
        "SIGMA,SIGMA_TRUE" in call or "SIGMA_TRUE" in call,
    )
    check(
        "boundary controls match the population call",
        "INNER_BND_METH" in call
        and "IB_STAB_FACTOR" in call
        and "H_CHK_OPTION" in call,
    )
    check(
        "FREQ_INDX and NCF passed (lagged store indexing)",
        "FREQ_INDX" in call and "NCF" in call,
    )
    v8 = section(body, "ELSE\n", "END IF")
    check(
        "stock V8 path preserved when DO_NONMONO_SOB=F",
        "CALL MOM_J_CMF_V8" in v8,
    )


def test_first_freq_dlog_nu():
    """The nonmono moment solver needs a valid dLOG_NU at ML=1."""
    # FG_COUNT=0.0_LDP appears in both the extended and non-extended
    # FIRST_FREQ blocks; the fix lives in the non-extended (last) one.
    start = INC.rindex("FG_COUNT=0.0_LDP")
    body = INC[start:INC.index("dLOG_NU=LOG(FL_OLD/FL)", start)]
    check(
        "one-sided dLOG_NU gated on SOB+LAM_ES=F",
        "DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES" in body,
    )
    check(
        "forward spacing ln(nu_1/nu_2) used",
        "LOG(FL/NU(MIN(ML+1,NCF)))" in body,
    )
    check(
        "guard requires a positive, smaller neighbour frequency",
        "NU(MIN(ML+1,NCF)) .GT. 0.0_LDP" in body
        and "NU(MIN(ML+1,NCF)) .LT. FL" in body,
    )


def test_freq_match_mirror():
    """Obs reader mirrors the population FREQ_MATCH enforcement."""
    check(
        "DO_NONMONO_FREQ_MATCH declared in obs control module",
        "LOGICAL :: DO_NONMONO_FREQ_MATCH" in MODF,
    )
    body = section(
        RDC,
        "DO_NONMONO_FREQ_MATCH=.FALSE.",
        "CALL SET_MOM_FREQ_MATCH",
    )
    check(
        "auto-set applies under KNOP or SOB+LAM_ES=F",
        "DO_NONMONO_KNOP .OR." in body
        and "DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES" in body,
    )
    check(
        "explicit F overridden with a banner (not silently)",
        "OBS override: explicit DO_NONMONO_FREQ_MATCH=F -> T" in body,
    )
    check(
        "absent key auto-set message",
        "OBS auto-set: DO_NONMONO_FREQ_MATCH=T" in body,
    )
    check(
        "both solver modules receive the flag",
        "CALL SET_FG_FREQ_MATCH(DO_NONMONO_FREQ_MATCH)" in RDC
        and "CALL SET_MOM_FREQ_MATCH(DO_NONMONO_FREQ_MATCH)" in RDC,
    )


def test_edge_clamp_census():
    """P5: clamps tolerate only derived round-off; real undercoverage
    aborts with LOCAL vs GLOBAL diagnostics; census splits classes."""
    check(
        "census counters declared incl. class split",
        "N_EDGE_CLAMP" in OBSF
        and "CLAMP_GRID_MAX" in OBSF
        and "N_CLAMP_LOCAL" in OBSF
        and "N_CLAMP_GLOBAL" in OBSF,
    )
    check(
        "derived round-off tolerance is declared",
        "EDGE_TOL=1.0E-12_LDP" in OBSF,
    )
    check(
        "the 2% physical tolerance is gone",
        "1.02_LDP*SM_FREQ_CMF" not in OBSF
        and "0.98_LDP*SM_FREQ_CMF" not in OBSF,
    )
    check(
        "counters zeroed before the LS loop",
        "N_EDGE_CLAMP=0" in OBSF and "N_CLAMP_LOCAL=0" in OBSF,
    )
    check(
        "all four clamp sites update the census",
        OBSF.count("N_EDGE_CLAMP=N_EDGE_CLAMP+1") == 4,
    )
    check(
        "all four clamp sites classify local vs global",
        OBSF.count("N_CLAMP_GLOBAL=N_CLAMP_GLOBAL+1") == 4
        and OBSF.count("N_CLAMP_LOCAL=N_CLAMP_LOCAL+1") == 4,
    )
    check(
        "updates are OpenMP-safe",
        OBSF.count("$OMP CRITICAL (CLAMP_CENSUS)") == 4,
    )
    check(
        "window and full-grid overshoot tracked separately",
        "CLAMP_FRAC_MAX=MAX(CLAMP_FRAC_MAX,T3)" in OBSF
        and "T4 .GT. CLAMP_GRID_MAX" in OBSF,
    )
    check(
        "named abort diagnostics exist at every clamp and the "
        "serial assertion",
        OBSF.count("GLOBAL_CMF_GRID_UNDERCOVERAGE") >= 5
        and OBSF.count("LOCAL_WINDOW_UNDERCOVERAGE") >= 5,
    )
    check(
        "aborts name the fix (widen MIN_CF/MAX_CF)",
        "widen MAX_CF" in OBSF and "widen MIN_CF" in OBSF,
    )
    check(
        "per-band serial coverage assertion present",
        "(1.0_LDP+EDGE_TOL)" in OBSF
        and "(1.0_LDP-EDGE_TOL)" in OBSF
        and "X_MAX_RAY" in OBSF
        and "X_MIN_RAY" in OBSF,
    )
    check(
        "ray extrema computed once (hoisted), not per band",
        OBSF.count("MAXVAL((1.0_LDP-VMU_RAY)*GAM_RAY)") == 1
        and OBSF.count("MINVAL((1.0_LDP-VMU_RAY)*GAM_RAY)") == 1,
    )
    check(
        "bracket invariant guarded at both interpolation sites",
        OBSF.count("bad bracket") == 2
        and OBSF.count("degenerate bracket") == 2
        and OBSF.count("interp fraction outside [0,1]") == 2
        and OBSF.count("non-finite ETA/CHI") == 2,
    )
    report = section(OBSF, "IF(N_EDGE_CLAMP .GT. 0)THEN", "END IF")
    check(
        "report prints the class split and worst location",
        "N_CLAMP_LOCAL" in report
        and "N_CLAMP_GLOBAL" in report
        and "CLAMP_I_WORST" in report
        and "CLAMP_T1_GLB" in report,
    )


def test_trans_type_census():
    """Per-line treatment census reports BLANK/SOB/other and flags
    lines invisible to every spectral channel."""
    check(
        "census counters declared",
        "N_BLANK_TRT" in SUB and "N_SOB_TRT" in SUB and "N_OTH_TRT" in SUB,
    )
    check(
        "census prints the three treatment counts",
        "Transition treatment census: BLANK,SOB,other" in SUB,
    )
    check(
        "unrecognized TRANS_TYPE lines are named",
        "' TRANS_TYPE='," in SUB,
    )
    check(
        "SOB lines without deposit are flagged as EW-only",
        "carry no observed flux" in SUB and "DO_SOB_FLUX_OBS=F" in SUB,
    )
    ins = SUB.find("CALL INS_LINE_V5")
    cen = SUB.find("Transition treatment census")
    check(
        "census runs before INS_LINE_V5",
        0 < cen < ins,
    )


def test_output_checks():
    """OBS_FREQ monotonicity and OBS_FLUX finiteness are enforced."""
    body = section(
        SUB,
        "Finished calling INS_LINE_OBS_V4",
        "CALL TUNE(1,'SET_PROF_STORE')",
    )
    check(
        "OBS_FREQ strictly-decreasing check aborts",
        "OBS_FREQ(ML) .GE. OBS_FREQ(ML-1)" in body and "STOP" in body,
    )
    check(
        "OBS_FREQ finiteness check aborts",
        "OBS_FREQ not finite" in body,
    )
    check(
        "CHK_OBS_FLUX called before OBSFLUX write",
        "CALL CHK_OBS_FLUX(OBS_FLUX,N_OBS,'OBSFLUX',LUER)" in SUB,
    )
    check(
        "CHK_OBS_FLUX called before both OBSFRAME writes",
        "CALL CHK_OBS_FLUX(OBS_FLUX,N_OBS,'OBSFRAME phase 1',LUER)"
        in SUB
        and "CALL CHK_OBS_FLUX(OBS_FLUX,N_OBS,'OBSFRAME phase 2',LUER)"
        in SUB,
    )
    chk = section(SUB, "SUBROUTINE CHK_OBS_FLUX", "RETURN\n\tEND")
    check(
        "NaN/Inf flux aborts",
        "OBS_FLUX(I) .NE. OBS_FLUX(I)" in chk and "STOP" in chk,
    )
    check(
        "negative flux censused not repaired",
        "N_NEG=N_NEG+1" in chk and "OBS_FLUX(I)=ABS" not in chk,
    )


def test_sob_phase_guards():
    """Two-phase structure invariants remain in place."""
    check(
        "phase 2 forces coherent ES and fresh EDDFAC",
        "IF(SOB_PHASE .EQ. 2)COHERENT_ES=.TRUE." in SUB
        and "IF(SOB_PHASE .EQ. 2)COMPUTE_EDDFAC=.TRUE." in SUB,
    )
    check(
        "phase-2 reload branch preserves deposits",
        "ES_COUNTER .GT. 1 .OR. SOB_PHASE .GT. 1" in SUB,
    )
    check(
        "OBSFLUX written in phase 1 only",
        "IF(SOB_PHASE .EQ. 1)THEN\n\tCALL CHK_OBS_FLUX(OBS_FLUX,N_OBS,"
        "'OBSFLUX',LUER)" in SUB,
    )
    check(
        "ACCESS_F restarted per phase",
        "ACCESS_F=5" in SUB,
    )
    check(
        "maser-drop diagnostic retained",
        "SOB_MASER_DROP" in SUB
        and "SOB_DROP_EMIS" in SUB
        and "SOB_INJ_EMIS" in SUB,
    )


def test_fg_dispatch_knop_only():
    """FG_J_CMF_NONMONO_V1 runs only under DO_NONMONO_KNOP."""
    # Anchor on the dispatch call itself: an earlier guard block also
    # opens with IF(DO_NONMONO_KNOP)THEN (the INC_GRID rejection).
    call_pos = INC.index("'Calling FG_J_CMF_NONMONO_V1")
    gate_pos = INC.rindex("IF(DO_NONMONO_KNOP)THEN", 0, call_pos)
    v12_pos = INC.index("CALL FG_J_CMF_V12", call_pos)
    body = INC[gate_pos:v12_pos + len("CALL FG_J_CMF_V12")]
    check(
        "Knop formal solver called inside the KNOP gate",
        "CALL FG_J_CMF_NONMONO_V1" in body,
    )
    gate_line = body.splitlines()[0]
    check(
        "gate does not include DO_NONMONO_SOB",
        "DO_NONMONO_SOB" not in gate_line,
    )
    check(
        "SOB-alone falls through to clamped V12",
        "CALL FG_J_CMF_V12" in body,
    )
    # The SET_FG_GS_OBS_GRID registration and the OBS refresh gates
    # must match the same routing or the lagged store is never used.
    check(
        "OBS grid registration gated on KNOP or OBS_FG_KNOP",
        "IF(DO_NONMONO_KNOP .OR. OBS_FG_KNOP)THEN\n"
        "\t  CALL SET_FG_GS_OBS_GRID" in SUB,
    )
    check(
        "FG refresh gated on KNOP or OBS_FG_KNOP",
        "IF((DO_NONMONO_KNOP .OR. OBS_FG_KNOP) .AND.\n"
        "\t1    ES_COUNTER" in SUB,
    )
    check(
        "MOM refresh gated on SOB + not USE_LAM_ES",
        "IF(DO_NONMONO_SOB .AND. .NOT. USE_LAM_ES .AND." in SUB,
    )


def test_vinf_coverage_gate():
    """VINF must reflect the full |V| range on any detected
    non-monotonic field, including ALLOW_NONMONO_OBS renders."""
    body = section(
        SUB,
        "VINF sets the CMF-to-observer frequency coverage margins",
        "VINF=MAXVAL(ABS(V(1:ND)))",
    )
    check(
        "VINF=MAXVAL gate includes the detected field",
        "N_NONMONO_OBS .GT. 0" in body,
    )
    check(
        "VINF=MAXVAL gate keeps the solver flags",
        "DO_NONMONO_SOB" in body and "DO_NONMONO_KNOP" in body,
    )
    check(
        "stock default VINF=V(1) precedes the gate",
        SUB.index("VINF=V(1)") < SUB.index("VINF=MAXVAL(ABS(V(1:ND)))"),
    )
    check(
        "VINF gate runs after the velocity detector",
        SUB.index("N_NONMONO_OBS=N_NONMONO_OBS+1")
        < SUB.index("VINF=MAXVAL(ABS(V(1:ND)))"),
    )


def test_knop_es_refresh_guard():
    """NUM_ES<2 or COH_ES under KNOP must fail closed; OBS must print
    the I_NEXT maturity census after the ES loop."""
    body = section(
        RDC,
        "IF(NUM_ES_ITERATIONS .LT. 2 .OR. RD_COHERENT_ES)THEN",
        "STOP",
    )
    check(
        "NUM_ES guard gated on the effective sweep count",
        "NUM_ES_ITERATIONS .LT. 2 .OR. RD_COHERENT_ES" in body,
    )
    check(
        "guard sits inside the DO_NONMONO_KNOP block",
        RDC.index("IF(DO_NONMONO_KNOP)THEN")
        < RDC.index("NUM_ES_ITERATIONS .LT. 2 .OR. RD_COHERENT_ES")
        < RDC.index("END IF", RDC.index("NUM_ES_ITERATIONS .LT. 2")),
    )
    es_loop_end = SUB.index("END DO		!ES_COUNTER")
    check(
        "maturity getter called after the ES loop",
        SUB.index("CALL GET_FG_GS_MATURITY", es_loop_end) > es_loop_end,
    )
    check(
        "maturity diagnostic gated on KNOP or OBS_FG_KNOP",
        "IF(DO_NONMONO_KNOP .OR. OBS_FG_KNOP)THEN\n"
        "\t  CALL GET_FG_GS_MATURITY" in SUB,
    )
    check(
        "maturity variables declared",
        "GS_OK_OBS" in SUB and "GS_RF_DCHG_OBS" in SUB,
    )


def main():
    test_inc_grid_rejection()
    test_moment_dispatch()
    test_first_freq_dlog_nu()
    test_freq_match_mirror()
    test_edge_clamp_census()
    test_trans_type_census()
    test_output_checks()
    test_sob_phase_guards()
    test_fg_dispatch_knop_only()
    test_vinf_coverage_gate()
    test_knop_es_refresh_guard()
    print("all obs nonmono dispatch checks passed")


if __name__ == "__main__":
    main()
