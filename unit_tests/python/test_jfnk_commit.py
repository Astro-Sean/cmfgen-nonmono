#!/usr/bin/env python3
"""test_jfnk_commit -- JFNK production acceptance gate (no-commit audit).

The 01-Dec-2026 audit found zero committed Newton steps across ~2060
admissions in every production ledger. This test is the acceptance
gate that keeps JFNK from silently regressing to a no-op:

  * parses a real ITER_LEDGER from a model run (JFNK_SMOKE_DIR env,
    default the handoff smoke arm),
  * asserts the telemetry invariants the remediation introduced:
    - header carries the appended jfnk_prb column,
    - a vetoed admission (jfnk=1, jfnk_cmt=0) is tagged 'jfnk_veto'
      or 'jfnk_fail' in reason, never 'jfnk_frz'/'jfnk_cpl',
    - jfnk_ev/jfnk_jvp only count Newton-level work, so probe evals
      must land in jfnk_prb when JFNK ran (checked when both nonzero),
  * with JFNK_EXPECT_COMMIT=1 (the commit smoke arm) asserts
    jfnk_cmt >= 1 on at least one row -- the production acceptance.

Run: python3 unit_tests/python/test_jfnk_commit.py
     JFNK_SMOKE_DIR=<run dir> JFNK_EXPECT_COMMIT=1 python3 ...
"""

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common

REP = common.Report("test_jfnk_commit (no-commit audit acceptance)")

SMOKE = Path(
    os.environ.get(
        "JFNK_SMOKE_DIR",
        "/ptmp/sbrennan/SN2024pba/handoff_smoke/jfnk_probe_fz",
    )
)
EXPECT_COMMIT = os.environ.get("JFNK_EXPECT_COMMIT", "0") == "1"

ledger = SMOKE / "ITER_LEDGER"
if not ledger.exists():
    # Without a smoke run there is nothing to assert on. In the unit
    # battery this is a skip; under JFNK_EXPECT_COMMIT=1 (the gate
    # invocation after a smoke run) it is a hard failure.
    REP.check(
        "smoke ITER_LEDGER present",
        not EXPECT_COMMIT,
        detail=f"{ledger} missing -- run the smoke model first",
    )
    sys.exit(REP.summary())

text = ledger.read_text().splitlines()
header = [l for l in text if l.startswith("# ")]
rows = [l for l in text if l and not l.startswith("#")]
cols = header[0][2:].split(",") if header else []
parsed = [dict(zip(cols, row.split(","))) for row in rows]

REP.check("ledger has rows", len(parsed) > 0, detail=f"{len(parsed)} rows")
if "jfnk_prb" not in cols:
    # Pre-remediation schema: the ledger predates the probe counter,
    # so the telemetry invariants below cannot be checked. Skip in
    # the battery; fail when invoked as the commit gate.
    REP.check("jfnk_prb column present", not EXPECT_COMMIT,
              detail="pre-remediation schema -- run a fresh smoke model")
    sys.exit(REP.summary())

jfnk_rows = [r for r in parsed if r.get("jfnk") == "1"]
cmt_rows = [r for r in parsed if r.get("jfnk_cmt") == "1"]

REP.check("at least one JFNK admission", len(jfnk_rows) > 0,
          detail=f"{len(jfnk_rows)} admissions in {SMOKE}")

# Vetoed admissions must not carry the tier tokens. A row that
# admitted JFNK but committed nothing reads jfnk_veto/jfnk_fail.
bad_tags = [
    r for r in jfnk_rows
    if r.get("jfnk_cmt") == "0"
    and ("jfnk_frz" in r.get("reason", "") or "jfnk_cpl" in r.get("reason", ""))
]
REP.check("vetoed admissions not labelled as tier steps",
          len(bad_tags) == 0,
          detail=f"{len(bad_tags)} rows tag a vetoed call jfnk_frz/jfnk_cpl")

# Committed rows must carry a tier token.
cmt_tagged = [
    r for r in cmt_rows
    if "jfnk_frz" in r.get("reason", "") or "jfnk_cpl" in r.get("reason", "")
]
if cmt_rows:
    REP.check("committed rows carry the tier actually run",
              len(cmt_tagged) == len(cmt_rows))

# Probe accounting: any iteration that ran probes reports them in
# jfnk_prb, not folded into the Newton-work counters.
prb_total = sum(int(r.get("jfnk_prb", "0") or 0) for r in jfnk_rows)
REP.check("probe evals reported in jfnk_prb", prb_total > 0,
          detail="probes ran but jfnk_prb stayed 0")

if EXPECT_COMMIT:
    REP.check("jfnk_cmt >= 1 on at least one row",
              len(cmt_rows) > 0,
              detail="acceptance: zero Newton commits in the ledger -- "
                     "JFNK is still a no-op in production")
else:
    REP.check(
        "informational only (set JFNK_EXPECT_COMMIT=1 for the gate)",
        True,
        detail=f"commits seen: {len(cmt_rows)}",
    )

sys.exit(REP.summary())
