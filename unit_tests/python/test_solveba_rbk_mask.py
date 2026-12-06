#!/usr/bin/env python3
"""Static regression pins for the BA_RES_ACC masked-rollback contract.

Bug fixed 06-Dec-2026 (SN_A E07 1d stall, job 14005837): the re-arm
alloc block in SOLVEBA_V13 ran BA_RBK_MASK(1:ND)=.FALSE. on every
armed call -- after the residual adjudication had populated the
mask -- so the "rolled-back columns get their fresh STEQ zeroed"
hold (ES_ALI_BA_AUDIT contract) never executed on the FULL path.
Restored columns then applied a correction linearized at the
rejected populations; the run showed ~16 masked columns per call
while 'BA_RES_ACC: masked N rolled-back depth corrections' printed
zero times in 215 iterations.

These pins lock the ordering:

1. The mask reset before the residual scan (per-call state) exists.
2. The adjudication sets BA_RBK_MASK(I)=.TRUE. per failing column.
3. The re-arm alloc block only clears the mask on fresh storage --
   no unconditional BA_RBK_MASK(1:ND)=.FALSE. may survive there.
4. The solve-time masked hold (STEQ(:,I)=0 under BA_RBK_MASK) sits
   after the re-arm block in the same call and is live code.
5. The PARTIAL REJ report prints the masked column ids and the
   per-column streak; a column masked BA_NREJ_LIM calls stops.
6. The conv-exit gate (both real sites in cmfgen_sub.f and the
   CONV_EXIT_EVAL replica) blocks on masked streaks and quarantined
   equations.
"""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "cmfgen"

SUB = (SRC / "new_main/subs/solveba_v13.f").read_text()
CSUB = (SRC / "new_main/cmfgen_sub.f").read_text()
LAM = (SRC / "new_main/mod_subs/lam_handoff_mod.f90").read_text()
CV = (SRC / "new_main/mod_subs/control_variable_mod.f").read_text()


def section(source, start, end):
    first = source.index(start)
    last = source.index(end, first)
    return source[first:last]


def check(name, passed, detail=""):
    status = "PASS" if passed else "FAIL"
    print(f"{status}: {name}" + (f" -- {detail}" if detail and not passed else ""))
    return passed


def test_reset_before_adjudication():
    reset = SUB.index("The rollback mask is per-call state")
    set_mask = SUB.index("BA_RBK_MASK(I)=.TRUE.")
    return check(
        "per-call mask reset precedes adjudication",
        reset < set_mask,
    )


def test_rearm_no_unconditional_clear():
    # From the re-arm alloc block through the end of the routine's
    # allocation chain, the only mask clears allowed are the two
    # inside the allocate branches (fresh storage init).
    start = SUB.index("IF(.NOT. ALLOCATED(BA_RBK_MASK))THEN",
                      SUB.index("BA_SNAPSHOT_MISSING=.FALSE.") - 4000)
    rearm_end = SUB.index("DO_BA_QUAR", start)
    block = SUB[start:rearm_end]
    clears = [m.start() for m in re.finditer(r"BA_RBK_MASK\(1:ND\)=\.FALSE\.", block)]
    alloc = block.index("ALLOCATE(BA_RBK_MASK(ND)")
    # first clear follows the first allocate; second follows the second
    second_alloc = block.index("ALLOCATE(BA_RBK_MASK(ND)", alloc + 1)
    ok = (
        len(clears) == 2
        and clears[0] > alloc
        and clears[1] > second_alloc
        and clears[0] < second_alloc
    )
    return check(
        "re-arm block clears mask only on fresh storage",
        ok,
        f"clears at {clears}, allocs at {alloc},{second_alloc}",
    )


def test_masked_hold_is_live():
    hold = "ELSE IF(LMASK_OK .AND. BA_RBK_MASK(I))THEN"
    set_mask = SUB.index("BA_RBK_MASK(I)=.TRUE.")
    hold_pos = SUB.index(hold)
    rearm = SUB.index("IF(.NOT. ALLOCATED(BA_RBK_MASK))THEN",
                     SUB.index("BA_SNAPSHOT_MISSING=.FALSE.") - 4000)
    ok = set_mask < rearm < hold_pos
    # the hold must zero the column
    hold_block = section(SUB, hold, "ELSE IF(MAXVAL(ABS(STEQ(1:NT,I)))")
    ok = ok and "STEQ(:,I)=0.0_LDP" in hold_block
    return check(
        "masked hold (STEQ zero) ordered after re-arm, live in code",
        ok,
    )


def test_report_names_columns_and_streak():
    rej = section(SUB, "BA_RES_ACC PARTIAL REJ", "BAACC_PENDING=.FALSE.")
    ok = (
        "masked column ids" in rej
        and "max masked-col streak" in rej
    )
    return check("PARTIAL REJ prints ids + streak", ok)


def test_streak_stop_independent_of_rej():
    # The streak stop sits inside the adjudication block, before the
    # PARTIAL REJ report -- a pure-probe call (NFAIL=0) skips the
    # report path entirely and must still fire the stop.
    adj = section(SUB, "BAACC_PENDING .AND. LCOL_OK", "REJ_BULK is")
    ok = (
        "BA_RBK_MAX_STREAK .GE. BA_NREJ_LIM" in adj
        and "consecutive calls reaching BA_NREJ_LIM" in adj
    )
    return check("streak stop fires independent of NFAIL path", ok)


def test_probe_rebases_col_min():
    # A probe release re-bases the absolute bound to the live
    # residual: the stale COL_MIN recorded under an earlier global
    # field made the release test unwinnable.
    adj = section(SUB, "BAACC_PENDING .AND. LCOL_OK", "REJ_BULK is")
    lprobe = adj.index("IF(LPROBE)THEN")
    mask_set = adj.index("BA_RBK_MASK(I)=.TRUE.", lprobe)
    ok = "BAACC_COL_MIN(I)=COL_RES(I)" in adj[lprobe:mask_set]
    return check("probe release re-bases COL_MIN", ok)


def test_exit_gate_blocks_masked_and_quar():
    n_sites = CSUB.count("BA_RBK_MAX_STREAK .EQ. 0 .AND. BA_QUAR_COUNT .EQ. 0")
    replica_ok = (
        "RBK_STREAK" in LAM
        and "QUAR_CNT" in LAM
        and "' masked-cols'" in LAM
        and "' quarantined-eqns'" in LAM
    )
    return check(
        "conv-exit gates masked streaks and quarantined eqns",
        n_sites == 2 and replica_ok,
        f"real-gate sites={n_sites}, replica_ok={replica_ok}",
    )


def test_module_state():
    ok = (
        "INTEGER, ALLOCATABLE :: BA_RBK_STREAK(:)" in CV
        and "BA_RBK_MAX_STREAK=0" in CV
    )
    return check("control_variable_mod carries streak state", ok)


def test_probe_release_path():
    # The streak must count consecutive failed calls, not masked
    # calls: increment before the probe decision, probe every
    # POP_MASK_PROBE-th failing call, masked otherwise.
    adj = section(SUB, "BAACC_PENDING .AND. LCOL_OK", "REJ_BULK is")
    streak_inc = adj.index("BA_RBK_STREAK(I)=BA_RBK_STREAK(I)+1")
    probe = adj.index("MOD(BA_RBK_STREAK(I),POP_MASK_PROBE)")
    mask = adj.index("BA_RBK_MASK(I)=.TRUE.")
    ok = (
        streak_inc < probe < mask
        and "LPROBE" in adj
        and "NPROBE=NPROBE+1" in adj
        and "POP_MASK_PROBE .GT. 0" in adj
    )
    rej = section(SUB, "BA_RES_ACC PARTIAL REJ", "BAACC_PENDING=.FALSE.")
    ok = ok and "probe-released columns" in rej
    return check("masked streak probes every POP_MASK_PROBE-th fail", ok)


def main():
    tests = [
        test_reset_before_adjudication,
        test_rearm_no_unconditional_clear,
        test_masked_hold_is_live,
        test_report_names_columns_and_streak,
        test_streak_stop_independent_of_rej,
        test_probe_rebases_col_min,
        test_exit_gate_blocks_masked_and_quar,
        test_module_state,
        test_probe_release_path,
    ]
    results = [t() for t in tests]
    print(f"{sum(results)}/{len(results)} passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
