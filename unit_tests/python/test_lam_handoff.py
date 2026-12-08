#!/usr/bin/env python3
"""test_lam_handoff -- RD_LAMBDA -> full-iteration handoff hardening.

Compiles the production LAM_HANDOFF_MOD (new_main/mod_subs/
lam_handoff_mod.f90) with drv_lam_handoff and asserts on the printed
verdicts, then pins the production integration points by source
inspection:

  * LAM_FIELD_GATE: held/frozen block with or without a lagged
    field; raw immaturity and the N_MATURE/GS_REL_STABLE window only
    count on lagged-field routes (KNOP, SOB+LAM_ES=F, SOB_FG_KNOP).
  * LAM_STABLE_STEP: consecutive quiet calls earn the count; force,
    luminosity block, over-demand and field-not-ready reset it; a
    resacc-accepted probe pins the count only while the field is
    ready (the old latch re-armed after a rejected probe).
  * LAM_HANDOFF_OK: stock path keeps the single-iteration
    MAXCH_CTRL < 50 test untouched; non-mono adds stable count AND
    field readiness.
  * Source pins: the HAS_LAGGED_FIELD gate around the maturity
    getters, the SOB-mom route in HAS_LAGGED_FIELD, the production
    call sites, the BA_PROBE_LAM > 0 arm, the rejected-probe latch
    clear, the DO_LAM_AUTO T-hold arm, the blocking diagnostic and
    the check_param_consistency warning.

Run: python3 unit_tests/python/test_lam_handoff.py
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common

REP = common.Report("test_lam_handoff (RD_LAMBDA handoff hardening)")

WORK = common.WORKDIR / "lam_handoff"
WORK.mkdir(parents=True, exist_ok=True)

binpath = common.compile_and_link_prod(
    "drv_lam_handoff",
    [
        common.SRC / "tools" / "set_kind_module.f",
        common.SRC / "new_main" / "mod_subs" / "lam_handoff_mod.f90",
        common.F90DIR / "drv_lam_handoff.f90",
    ],
)
r = common.run(binpath, cwd=WORK)
REP.check("driver ran", r.returncode == 0)

vals = {}
for ln in r.stdout.splitlines():
    m = re.match(r"^\s*([A-Za-z0-9_]+)=(.+)$", ln.strip())
    if m:
        vals[m.group(1)] = m.group(2).strip()


def tf(name):
    return vals.get(name, "").upper().startswith("T")


def cnt(name):
    return int(vals.get(name, "-1").split()[0])


def prov(name):
    return "proven=T" in vals.get(name, "").replace(" ", "")


def stall(name):
    return "stall=T" in vals.get(name, "").replace(" ", "")


# ---- LAM_FIELD_GATE -----------------------------------------------
# No lagged field: only held/frozen block; lagged terms unjudged.
REP.check("gate: no-lagged clean passes", not tf("G_nolag_clean"))
REP.check("gate: no-lagged held blocks", tf("G_nolag_held"))
REP.check("gate: no-lagged frozen blocks", tf("G_nolag_freeze"))
REP.check(
    "gate: no-lagged ignores raw-immature input", not tf("G_nolag_rawimm")
)
# Lagged-field routes: every term blocks independently.
REP.check("gate: lagged held blocks", tf("G_lag_held"))
REP.check("gate: lagged frozen blocks", tf("G_lag_freeze"))
REP.check("gate: lagged raw-immature blocks", tf("G_lag_rawimm"))
REP.check("gate: window 0/2 blocks", tf("G_lag_window0of2"))
REP.check("gate: window 1/2 blocks", tf("G_lag_window1of2"))
REP.check("gate: window 2/2 clears", not tf("G_lag_window2of2"))
REP.check("gate: window 0/1 blocks (first call)", tf("G_lag_window0of1"))
REP.check("gate: window 1/1 clears", not tf("G_lag_window1of1"))

# ---- LAM_STABLE_STEP ----------------------------------------------
REP.check(
    "step: 5 consecutive quiet calls earn+prove",
    cnt("S_earn5") == 5 and prov("S_earn5"),
)
REP.check(
    "step: 4 quiet calls do not prove",
    cnt("S_earn4") == 4 and not prov("S_earn4"),
)
REP.check(
    "step: demand >= LAM_EXIT resets",
    cnt("S_reset_demand") == 0 and not prov("S_reset_demand"),
)
REP.check(
    "step: forced lambda resets",
    cnt("S_reset_force") == 0 and not prov("S_reset_force"),
)
REP.check(
    "step: luminosity block resets",
    cnt("S_reset_lum") == 0 and not prov("S_reset_lum"),
)
REP.check(
    "step: field-not-ready resets (SOB-mom fix)",
    cnt("S_reset_field") == 0 and not prov("S_reset_field"),
)
REP.check(
    "step: field-not-ready revokes a latched proof",
    cnt("S_unlatch_field") == 0 and not prov("S_unlatch_field"),
)
REP.check(
    "step: frozen call is neutral (no earn, no reset)",
    cnt("S_frozen_neutral") == 3 and not prov("S_frozen_neutral"),
)
REP.check(
    "step: accepted probe pins count at threshold",
    cnt("S_pin_clean") == 5 and prov("S_pin_clean"),
)
REP.check(
    "step: pin blocked by not-ready field",
    cnt("S_pin_field_blocked") == 0 and not prov("S_pin_field_blocked"),
)
REP.check(
    "step: pin blocked by forced lambda",
    cnt("S_pin_force_blocked") == 0 and not prov("S_pin_force_blocked"),
)
REP.check(
    "step: pin blocked by luminosity block",
    cnt("S_pin_lum_blocked") == 0 and not prov("S_pin_lum_blocked"),
)

# ---- LAM_HANDOFF_OK ------------------------------------------------
# Stock: MAXCH_CTRL < 50 alone decides (bit-identical to upstream).
REP.check("handoff: stock releases below 50", tf("H_stock_clean"))
REP.check("handoff: stock holds at exactly 50", not tf("H_stock_at50"))
REP.check("handoff: stock holds on jfnk-unconverged", not tf("H_stock_jfnk"))
REP.check(
    "handoff: stock ignores field/stable inputs", tf("H_stock_ignores")
)
REP.check("handoff: stock holds without RD_LAMBDA", not tf("H_stock_nordlam"))
REP.check("handoff: stock holds without DO_LAM_AUTO", not tf("H_stock_noauto"))
# Non-mono: stable AND field-ready required on top of stock terms.
REP.check("handoff: non-mono clean releases", tf("H_nm_clean"))
REP.check("handoff: non-mono unstable holds", not tf("H_nm_unstable"))
REP.check("handoff: non-mono field-not-ready holds", not tf("H_nm_field_nrdy"))
REP.check("handoff: non-mono holds at exactly 50", not tf("H_nm_at50"))
REP.check("handoff: non-mono holds on jfnk-unconverged", not tf("H_nm_jfnk"))
REP.check(
    "handoff: non-mono releases on quiet demand with ready field",
    tf("H_nm_quiet_dem"),
)

# ---- strict/weak field split (KN_LAM_PARTIAL_HANDOFF wiring) -------
# LAM_HANDOFF_OK reads the weak flag; CONV_EXIT_EVAL reads the strict.
REP.check(
    "split: fold-only hold opens the handoff",
    tf("P1_partial_handoff"),
)
REP.check(
    "split: fold-only hold blocks the exit, fold label",
    not tf("P1_partial_exit")
    and "lam-field-not-converged" in vals.get("P1_partial_exit", ""),
)
REP.check(
    "split: weak-gate hold blocks the handoff",
    not tf("P2_gate_handoff"),
)
REP.check(
    "split: weak-gate hold blocks the exit, gate label",
    not tf("P2_gate_exit")
    and "lam-field-not-ready" in vals.get("P2_gate_exit", ""),
)
REP.check(
    "split: clean field opens handoff and exit",
    tf("P3_clean_handoff") and tf("P3_clean_exit"),
)

# ---- LAM_STALL_STEP (05-Dec-2026 unified) --------------------------
# The stall tracker carries two no-progress legs: N_FLAT counts
# calls since the last MATERIAL low (met < 0.99*low), N_FLAT_M the
# same on the windowed median (window = min(48, n_stall)). The
# verdict needs BOTH legs dead for n_stall calls while the median
# sits above the phase gate.
REP.check(
    "stall: a contracting run never flags",
    cnt("T_contract") == 0 and not stall("T_contract"),
)
REP.check(
    "stall: floored plateau holds off while the median leg warms",
    cnt("T_flat3") == 2 and not stall("T_flat3")
    and cnt("T_flat4") == 3 and not stall("T_flat4")
    and cnt("T_flat5") == 4 and not stall("T_flat5"),
)
REP.check(
    "stall: floored plateau earns the verdict once both legs die",
    cnt("T_flat8") == 7 and stall("T_flat8"),
)
REP.check(
    "stall: below-gate floor is not a stall (stable can earn)",
    cnt("T_floor_low") == 7 and not stall("T_floor_low"),
)
REP.check(
    "stall: a new low clears the verdict",
    cnt("T_newlow") == 0 and not stall("T_newlow"),
)
REP.check(
    "stall: grinding floor (median dead, low alive) is not a stall",
    cnt("T_grind") == 16 and not stall("T_grind"),
)
REP.check(
    "stall: a transient below-gate dip cannot disarm the verdict",
    cnt("T_straddle") == 5 and stall("T_straddle"),
)
REP.check(
    "stall: n_stall=0 disarms the tracker",
    cnt("T_disarmed") == 0 and not stall("T_disarmed"),
)
REP.check(
    "stall: limit-cycle flat spell earns the verdict",
    cnt("T_limitcycle") == 4 and stall("T_limitcycle"),
)
REP.check(
    "stall: a late new low in the cycle clears it",
    cnt("T_cyclelow") == 0 and not stall("T_cyclelow"),
)

# ---- Leg 3 stationarity pins -------------------------------------
def stat(name):
    return "stat=T" in vals.get(name, "").replace(" ", "")


REP.check(
    "stat: a dead plateau reads stationary (kick may fire)",
    stall("T_statflat_s") and stat("T_statflat_s"),
)
REP.check(
    "stat: a decline step in the window holds the kick",
    not stat("T_statstep6"),
)
REP.check(
    "stat: pure new level reads stationary again",
    stat("T_statstep8"),
)
REP.check(
    "stat: a young episode never reads stationary",
    not stat("T_statwarm"),
)
REP.check(
    "stat: rho=0.9975 passes rate threshold but never stalls or kicks",
    cnt("T_slow_contract") == 0
    and not stall("T_slow_contract")
    and stat("T_slow_contract"),
)
REP.check(
    "stat: rho=0.99999 contraction can exhaust the progress budget",
    cnt("T_budget_contract") == 1
    and stall("T_budget_contract")
    and stat("T_budget_contract"),
)

# ---- Production integration source pins ---------------------------
def src(rel):
    return (common.SRC / rel).read_text()


sfp = src("new_main/mod_subs/solve_for_pops.f")
cms = src("new_main/cmfgen_sub.f")
rcv = src("new_main/mod_subs/rd_control_variables.f")
cpc = src("new_main/mod_subs/check_param_consistency.f")
cvm = src("new_main/mod_subs/control_variable_mod.f")

REP.check(
    "pin: maturity getters gated on HAS_LAGGED_FIELD",
    "IF(HAS_LAGGED_FIELD)THEN\n\t  CALL GET_FG_GS_MATURITY" in sfp,
)
REP.check(
    "pin: HAS_LAGGED_FIELD covers the SOB moment route",
    re.search(
        r"HAS_LAGGED_FIELD=DO_NONMONO_KNOP\s*\.OR\.\s*DO_SOB_FG_KNOP\s*\.OR\."
        r"\s*\n\s*1\s*\(DO_NONMONO_SOB\s*\.AND\.\s*\.NOT\.\s*USE_LAM_ES\)",
        rcv,
    )
    is not None,
)
REP.check(
    "pin: field gate computed from production call state",
    "LAM_FIELD_NOT_READY=LAM_FIELD_GATE(HAS_LAGGED_FIELD" in sfp,
)
REP.check(
    "pin: RD_LAMBDA counter runs LAM_STABLE_STEP",
    "CALL LAM_STABLE_STEP(FORCE_LAMBDA,LUM_BLOCKED,GS_FREEZE," in sfp,
)
REP.check(
    "pin: cmfgen_sub handoff runs LAM_HANDOFF_OK",
    re.search(
        r"ELSE IF\(LAM_HANDOFF_OK\(DO_LAMBDA_AUTO,RD_LAMBDA,\s*\n"
        r"\s*1\s*MAX\(MERGE\(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP\),",
        cms,
    )
    is not None,
)
# 04-Dec-2026: under DO_NONMONO_KNOP the applied step is clamp-censored,
# so stability earning, handoff, and the T-unfix must read raw MAXCH
# (the same demand the exit gates on). MERGE selects MAXCH only on the
# KNOP route; SOB paths see MAXCH_CTRL=MAXCH and are unchanged.
REP.check(
    "pin: KNOP stability earning reads raw MAXCH",
    "MERGE(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP),VAL_EXIT_LAM" in sfp,
)
REP.check(
    "pin: KNOP T-unfix reads raw MAXCH",
    re.search(
        r"MERGE\(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP\)\s*\.LT\.\s*50",
        cms,
    )
    is not None,
)
REP.check(
    "pin: probe arm still requires BA_PROBE_LAM > 0",
    "BA_PROBE_LAM .GT. 0" in sfp and "BA_PROBE_LAM=0" not in sfp.split(
        "BA_PROBE_LAM .GT. 0"
    )[0][-200:],
)
REP.check(
    "pin: rejected probe clears the accept latch",
    "IF(RD_LAMBDA)BA_RDLAM_ACCEPT=.NOT. BA_RAW_REJECTED" in sfp,
)
REP.check(
    "pin: handoff clears the accept latch",
    re.search(r"RD_LAMBDA=\.FALSE\.[\s\S]{0,600}?BA_RDLAM_ACCEPT=\.FALSE\.", cms)
    is not None,
)
REP.check(
    "pin: handoff arms T-hold when N_FULL_TREL > 0",
    re.search(
        r"RD_LAMBDA=\.FALSE\.[\s\S]{0,900}?IF\(N_FULL_TREL \.GT\. 0\)THEN"
        r"[\s\S]{0,200}?T_HELD_PHASE=\.TRUE\.",
        cms,
    )
    is not None,
)
REP.check(
    "pin: blocked-handoff diagnostic names the blocking term",
    "LAM_HANDOFF: stable count met" in sfp
    and "lam_field_hold" in sfp,
)
REP.check(
    "pin: field-not-ready added to probe arm",
    ".NOT. LAM_FIELD_NOT_READY" in sfp,
)
REP.check(
    "pin: consistency warning for dead BA_PROBE_LAM",
    "BA_PROBE_LAM .GT. 0 .AND." in cpc and "cannot fire" in cpc,
)
REP.check(
    "pin: LAM_FIELD_NOT_READY / HAS_LAGGED_FIELD declared",
    "LOGICAL LAM_FIELD_NOT_READY" in cvm
    and "LOGICAL HAS_LAGGED_FIELD" in cvm,
)
REP.check(
    "pin: strict flag declared and recomputed per call",
    "LOGICAL LAM_FIELD_NOT_CONVERGED" in cvm
    and "LAM_FIELD_NOT_CONVERGED=LAM_FIELD_NOT_READY" in sfp,
)
REP.check(
    "pin: fold-in is flag-gated on KN_LAM_PARTIAL_HANDOFF",
    "IF(.NOT. KN_LAM_PARTIAL_HANDOFF)LAM_FIELD_NOT_READY=.TRUE." in sfp,
)
REP.check(
    "pin: exit conjuncts read the strict flag",
    cms.count(".NOT. LAM_FIELD_NOT_CONVERGED") >= 3,
)
REP.check(
    "pin: KN_LAM_PARTIAL_HANDOFF parsed with default F",
    re.search(
        r"KN_LAM_PARTIAL_HANDOFF=\.FALSE\.\s*\n\s*CALL RD_STORE_LOG",
        rcv,
    )
    is not None,
)
REP.check(
    "pin: no_refresh token gated to FG routes",
    "IF(DO_NONMONO_KNOP .OR. DO_SOB_FG_KNOP)\n\t1      CALL APPEND_ITER_REASON(ITER_REASON,'no_refresh')"
    in sfp,
)

# ---- WP-9 release trust seed source pins -------------------------
# The first BA step after a freeze release demanded 1.0e7, was capped
# at 400% and re-poisoned the field (release controller overshoot).
# BA_REL_TRUST seeds the resacc trust radius from the committed field
# residual so the released step is quarantined at a field-consistent
# radius; the resacc acceptance test already arms on every BA call.
REP.check(
    "pin: release seed flag declared",
    "LOGICAL, SAVE :: BA_REL_SEED=.FALSE." in sfp,
)
REP.check(
    "pin: seed armed on the frozen->live transition",
    re.search(
        r"GS_JUST_REL=\.TRUE\.[\s\S]{0,600}?BA_REL_SEED=\.TRUE\.",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: seed cleared with the release counter on freeze",
    re.search(
        r"N_REL_SINCE=0[\s\S]{0,120}?BA_REL_SEED=\.FALSE\.",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: first post-release BA call seeds the trust radius",
    "IF(BA_REL_SEED .AND. .NOT. LAMBDA_ITERATION" in sfp,
)
REP.check(
    "pin: trust seeded from the committed residual, capped",
    "BA_TRUST_CUR=MAX(1.0_LDP,MIN(BA_TRUST,GS_COMMIT_RES))" in sfp,
)
REP.check(
    "pin: BA_REL_TRUST declared and parsed default F",
    "LOGICAL BA_REL_TRUST" in cvm
    and re.search(
        r"BA_REL_TRUST=\.FALSE\.\s*\n\s*CALL RD_STORE_LOG",
        rcv,
    )
    is not None,
)
# 05-Dec-2026: unified stall verdict -- the tracker is stepped once
# per judged call at the MAXCH_CTRL site on the same merged metric
# as the stable count, the phase gate selects VAL_EXIT_LAM in
# warmup vs EPS post-handoff, CMFGEN_SUB reads the latch for the
# bounded stop, and both keys parse optional/off so stock VADATs
# are bit-identical.
REP.check(
    "pin: stall tracker steps per judged call on the merged metric",
    "CALL LAM_STALL_STEP(STALL_MET,STALL_TGT,LAM_STALL_N" in sfp
    and "STALL_MET=MERGE(MAXCH,MAXCH_CTRL,DO_NONMONO_KNOP)" in sfp,
)
REP.check(
    "pin: stall phase gate is VAL_EXIT_LAM warmup / EPS post-handoff",
    "STALL_TGT=MERGE(EPS,VAL_EXIT_LAM" in sfp,
)
REP.check(
    "pin: stall verdict appends iter_reason and prints both phases",
    "lam_stall" in sfp
    and "warmup attractor floored" in sfp
    and "post-handoff demand stationary" in sfp,
)
REP.check(
    "pin: cmfgen_sub caps the budget on the live latch",
    re.search(
        r"LAM_STALL_NOW \.AND\. LAM_STALL_STOP \.AND\.\s*\n"
        r"\s*1\s*NUM_ITS_TO_DO \.GT\. 1\)NUM_ITS_TO_DO=1",
        cms,
    )
    is not None,
)
REP.check(
    "pin: RD_LAMBDA re-arm resets the stall episode state",
    "LAM_STALL_LOW=HUGE(1.0_LDP)" in cms and "LAM_STALL_NOW=.FALSE." in cms,
)
REP.check(
    "pin: stall keys declared optional and parsed default off",
    "INTEGER LAM_STALL_N" in cvm
    and re.search(
        r"LAM_STALL_N=0\s*\n\s*CALL RD_STORE_INT\(LAM_STALL_N,'LAM_STALL_N'",
        rcv,
    )
    is not None,
)


# 06-Dec-2026: residual release gate -- the LAMBDA->FULL release
# channels were demand/cadence-blind to the actionable residual and
# re-armed the E07 5d detonation (HeI:lev1@d120 flat at res/pop
# ~6.6E-2/s while demand read quiet; converged arms exit ~3E-5/s).
# Release now also requires BA_SE_RES_ACT <= BA_REL_RPOP * winning-
# cell population; level winners normalize on POPS, ED-row winners
# on local electron density, T-row winners pass through (accepted
# hole, live only on free-T decks).
REP.check(
    "pin: release res/pop gate evaluated on the winner cell",
    "BA_REL_APOP=POPS(RES_LOC_ACT(1),RES_LOC_ACT(2))" in sfp
    and "BA_REL_RESOK=BA_REL_APOP .LE. 0.0_LDP .OR." in sfp,
)
REP.check(
    "pin: ED-row winners normalize on local electron density",
    re.search(
        r"RES_LOC_ACT\(1\) \.EQ\. NT-1[\s\S]*?"
        r"BA_REL_APOP=ED\(RES_LOC_ACT\(2\)\)",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: bound is BA_REL_RPOP * winner population",
    "BA_SE_RES_ACT .LE. BA_REL_RPOP*BA_REL_APOP" in sfp,
)
REP.check(
    "pin: stable exit gated on res/pop",
    re.search(
        r"VAL_EXIT_LAM \.AND\.\s*\n\t3\s+BA_REL_RESOK\)\)THEN", sfp
    )
    is not None,
)
# 08-Dec-2026: the res/pop leg is deliberately absent from the
# cadence escape -- a res/pop hold is a LAMBDA fixed-point property
# the fixed-point map cannot relax, so the leg made the hold
# absorbing. The escape gates on the enter band alone; BA_REL_PROBE
# is the bounded bypass for res/pop-held states.
REP.check(
    "pin: cadence escape drops the res/pop leg",
    re.search(
        r"CNT_LAM \.GE\. RD_CNT_LAM \.AND\.\s*\n"
        r"\s*1\s+\(\.NOT\. \(DO_NONMONO_SOB \.OR\. DO_NONMONO_KNOP\)"
        r" \.OR\.\s*\n\s*2\s+BA_EX_MAXCH \.LT\. VAL_ENTER_LAM\)\)THEN",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: held release surfaces the ba_res_hold reason",
    ".NOT. BA_REL_RESOK" in sfp and "'ba_res_hold'" in sfp,
)
REP.check(
    "pin: BA_REL_RPOP declared and parsed default 1E-3",
    "REAL(KIND=LDP) BA_REL_RPOP" in cvm
    and re.search(
        r"BA_REL_RPOP=1\.0E-03_LDP\s*\n\s*CALL RD_STORE_DBLE"
        r"\(BA_REL_RPOP,'BA_REL_RPOP'",
        rcv,
    )
    is not None,
)
REP.check(
    "pin: out-of-band BA_REL_RPOP warns instead of silently gating",
    "BA_REL_RPOP .LT. 1.0E-05_LDP" in rcv
    and "release gate may be unreachable or disarmed" in rcv,
)


# 07-Dec-2026: res/pop-held probe release. The res/pop leg gates
# every release channel, so a winner pinned at the LAMBDA fixed
# point (quiet demand, unrelaxed trace-level residual) parks the
# iterate indefinitely. BA_REL_PROBE arms a bounded probe: held
# solely by the res leg for BA_REL_PROBE consecutive calls with
# demand inside the exit band (not the 4E2 enter band) releases
# one capped full step; CNT_LAM=0 spaces successive probes.
REP.check(
    "pin: probe gated nonmono, key>0, res-held, exit band, capped",
    re.search(
        r"ELSE IF\(\(DO_NONMONO_SOB \.OR\. DO_NONMONO_KNOP\) \.AND\.\s*\n"
        r"\t1\s+BA_REL_PROBE \.GT\. 0 \.AND\.\s*\n"
        r"\t2\s+CNT_LAM \.GE\. MAX\(BA_REL_PROBE, RD_CNT_LAM\) \.AND\.\s*\n"
        r"\t3\s+\.NOT\. BA_REL_RESOK \.AND\.\s*\n"
        r"\t4\s+BA_EX_MAXCH \.LT\. VAL_EXIT_LAM \.AND\.\s*\n"
        r"\t5\s+BA_DAMP_CAP \.GT\. 0\.0_LDP\)THEN",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: probe release is uncertified, spaced, and reasoned",
    re.search(
        r"LAM_STABLE_PROVEN=\.FALSE\.\s*\n\s*CNT_LAM=0\s*\n"
        r"\s*CALL APPEND_ITER_REASON\(ITER_REASON,'ba_res_probe'\)",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: held call names the blocking cell with res/pop scale",
    "'  BA_REL_HOLD row'" in sfp and "BA_SE_RES_ACT/BA_REL_APOP" in sfp,
)
REP.check(
    "pin: BA_REL_PROBE declared and parsed default off",
    "INTEGER BA_REL_PROBE" in cvm
    and re.search(
        r"BA_REL_PROBE=0\s*\n"
        r"\s*CALL RD_STORE_INT\(BA_REL_PROBE,'BA_REL_PROBE'",
        rcv,
    )
    is not None,
)


# 08-Dec-2026: post-probe stale-BAMAT leak. A BA_RDLAM_PROBE call
# runs one bounded full step inside RD_LAMBDA (LAMBDA_ITERATION=F)
# and CMFGEN_SUB re-imposes LAMBDA_ITERATION=T on the next call.
# Without the guards the probe call can switch COMPUTE_BA off, so
# the next LAMBDA sweep recalls the probe's stored full BAMAT
# instead of assembling the diagonal LAMBDA matrix.
REP.check(
    "pin: fix-BA recall skips a probe call",
    re.search(
        r"N_ITS_TO_FIX_BA \.GT\. 0 \.AND\. \.NOT\. LAMBDA_ITERATION\s*\n"
        r"\s*1\s+\.AND\. \.NOT\. RDLAM_PROBE_THIS\)THEN",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: quiet-demand BA recall skips a probe call",
    re.search(
        r"MAXCH_CTRL \.LT\. VAL_FIX_BA \.AND\. WRBAMAT\s*\n"
        r"\s*1\s+\.AND\. \.NOT\. LAMBDA_ITERATION\s*\n"
        r"\s*1\s+\.AND\. \.NOT\. RDLAM_PROBE_THIS",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: res-reuse recall skips a probe call",
    re.search(
        r"ELSE IF\(\.NOT\. LAMBDA_ITERATION \.AND\. \.NOT\. SUM_FIRED\s*\n"
        r"\s*1\s+\.AND\. \.NOT\. RDLAM_PROBE_THIS",
        sfp,
    )
    is not None,
)
REP.check(
    "pin: RD_LAMBDA re-impose also forces COMPUTE_BA on",
    re.search(
        r"ELSE IF\(RD_LAMBDA\)THEN\s*\n"
        r"\s*LAMBDA_ITERATION=\.TRUE\.\s*\n"
        r"\s*FIX_IMPURITY=\.FALSE\.\s*\n"
        r"\s*FIXED_T=\.TRUE\.[\s\S]{0,400}?COMPUTE_BA=\.TRUE\.",
        cms,
    )
    is not None,
)


sys.exit(REP.summary())
