#!/usr/bin/env python3
"""WP-A regression for coherent-ES treatment in MOM_J_CMF_NONMONO_V1.

The moment row is ES-implicit: COMP_J_BLANK resets TA to ETA_CLUMP
before the moment call, and the production row carries the absorption
weight (1-ESEC/CHI) on its diagonal.  This battery proves the returned
J does not depend on the incoming JNU/RJ seed, that it solves the
captured rows to machine precision, and that the removed lagged-ES
Olson-Auer-Buchler recursion amplified seed error exactly as
e(n+1)=(1-1/DEN)e(n).  It uses the production solver object and the
production GET_MOM_ALO_DIAG diagonal; the OAB replay is test-side
arithmetic.  Source pins keep the wrong-premise update off the moment
route while leaving the USE_LAM_ES=T formal-J gate intact.
"""

import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import (
    F90DIR,
    SRC,
    WORKDIR,
    Report,
    compile_and_link_prod,
    run,
)

HELPERS = [
    "tools/set_kind_module.f",
    "unix/term_io.f",
    "unix/gen_asci_open.f",
    "unix/verbose_info.f",
    "subs/set_case.f",
    "subs/phys_con.f",
    "subs/mon_int_funs_v2.f",
    "subs/mon_interp.f",
    "subs/mod_trap_derivatives.f",
    "subs/nordtau.f",
    "subs/qfromf.f",
    "subs/integrate.f",
    "subs/write_vec.f",
    "unix/dir_acc_pars_gen.f",
    "plane/mod_ray_mom_store.f",
    "new_main/mod_subs/knop_status_mod.f90",
    "plane/get_moms_non_rel.f",
    "new_main/mod_subs/mod_cmfgen.f",
    "new_main/mod_subs/control_variable_mod.f",
    "new_main/mod_subs/jfnk_cmfgen_int_mod.f",
    "new_main/mod_subs/jfnk_solver_v1.f90",
    "new_main/mod_subs/check_param_consistency.f",
    "newsubs/rd_store_log.f",
    "new_main/mod_subs/iter_ledger_mod.f90",
    "new_main/mod_subs/iter_log_fmt_mod.f90",
    "plane/fg_j_cmf_nonmono_v1.f",
    "plane/mom_j_cmf_nonmono_v1.f",
    "subs/thomas.f",
    "plane/mom_j_cmf_v11.f",
]

CJB = SRC / "new_main/mod_subs/comp_j_blank.f"
RDC = SRC / "new_main/mod_subs/rd_control_variables.f"


def build():
    return compile_and_link_prod(
        "mom_esali",
        [SRC / h for h in HELPERS]
        + [F90DIR / "stub_vadat.f", F90DIR / "drv_mom_esali.f90"],
    )


def kv(out, key):
    for line in out.splitlines():
        if line.strip().startswith(key + "="):
            return float(line.split("=")[1].strip().split()[0])
    return None


def load_seed(tag):
    return np.loadtxt(WORKDIR / f"{tag}_seed.txt")


def source_checks(rep):
    txt = CJB.read_text()
    comp = re.compile(
        r"IF\(COHERENT_ES\)THEN\s*\n\s*TA\(1:ND\)=ETA_CLUMP"
        r"\(1:ND\)\s*\n\s*ELSE",
        re.MULTILINE,
    )
    rep.check(
        "pin: coherent-ES TA reset to ETA_CLUMP before the moment solve",
        bool(comp.search(txt)),
    )
    rep.check(
        "pin: formal ES_ALI gate still requires USE_LAM_ES=T",
        "ES_ALI_ON=DO_ES_ALI .AND. USE_LAM_ES" in txt,
    )
    rep.check(
        "pin: no ES_ALI_MOM gate or ROLD recursion on the moment route",
        "ES_ALI_MOM_ON" not in txt and "ROLD_ES" not in txt,
    )
    rep.check(
        "pin: moment solve still receives the ES-implicit row",
        "CALL MOM_J_CMF_NONMONO_V1" in txt,
    )
    rdtxt = RDC.read_text()
    rep.check(
        "pin: absent-key SOB auto-set is route-aware",
        re.search(
            r"IF\(COHERENT_ES \.AND\. USE_LAM_ES \.AND\.",
            rdtxt,
        )
        is not None
        and "SOB auto-set: DO_ES_ALI=T" in rdtxt,
    )
    cpctxt = (
        SRC / "new_main/mod_subs/check_param_consistency.f"
    ).read_text()
    rep.check(
        "pin: ES_ALI_BA is rejected on SOB + USE_LAM_ES=F",
        "DO_ES_ALI_BA=T is invalid on SOB + USE_LAM_ES=F" in cpctxt,
    )


def seed_independence(rep, exe):
    vals = {}
    for seed in ("1.0e-12", "1.0", "1.0e8"):
        tag = "es_s" + seed.replace("+", "").replace("-", "m").replace(".", "p")
        rr = run(exe, "seed", tag, "0.99", seed, "1", cwd=WORKDIR)
        rep.check(f"seed {seed}: driver completed", "RESULT_OK" in rr.stdout)
        vals[seed] = load_seed(tag)[:, 6]
    base = vals["1.0e-12"]
    for seed in ("1.0", "1.0e8"):
        rel = np.abs(vals[seed] - base) / np.maximum(np.abs(base), 1e-290)
        rep.check(
            f"A1a: output J independent of input JNU/RJ seed ({seed})",
            rel.max() < 1e-10,
            f"max rel {rel.max():.2e}",
        )
    return base


def implicit_row_checks(rep):
    d = np.loadtxt(WORKDIR / "es_s1p0_nm.txt")
    coh = d[:, 5]
    ta, tb, tc = d[:, 6], d[:, 7], d[:, 8]
    dtauonq, xm, rsqj = d[:, 9], d[:, 11], d[:, 12]
    n = len(coh)

    # The row assembly source pin is the evidence for the scattering
    # split itself; the numerical check here is the stronger equation
    # invariant.  XM_SAVE_NM is the assembled right-hand side and
    # RSQJNU_NM the production solve, so interior rows must satisfy
    # TA*x(i-1)+TB*x(i)+TC*x(i+1)=XM_SAVE to round-off.
    j = slice(1, n - 1)
    res = (
        ta[j] * rsqj[: n - 2]
        + tb[j] * rsqj[j]
        + tc[j] * rsqj[2:n]
        - xm[j]
    )
    scale = np.maximum(np.abs(xm[j]), 1.0e-6 * np.abs(xm).max())
    relres = np.abs(res) / scale
    rowtxt = (SRC / "plane/mom_j_cmf_nonmono_v1.f").read_text()
    rowpin = re.search(
        r"TB_NM\(I\)=DTAUONQ_NM\(I\)\*\s*\n"
        r"\s*1\s+MAX\(MOM_ABS_FLR,1\.0_LDP-COH_VEC_NM\(I\)\)",
        rowtxt,
    )
    rep.check(
        "A1b: production row carries absorption-only ES diagonal",
        rowpin is not None,
        "DTAUONQ*MAX(MOM_ABS_FLR,1-COH) row assembly pinned",
    )
    rep.check(
        "A1b: manufactured rows are coherent-scattering dominated",
        bool((coh[1 : n - 1] > 0.5).all()),
        f"min COH {coh[1:n-1].min():.3f}",
    )
    rep.check(
        "A1b: returned J satisfies the captured tridiagonal rows",
        bool(np.isfinite(res).all() and relres.max() < 1.0e-10),
        f"max scaled residual {relres.max():.2e}",
    )


def oab_checks(rep, exe):
    rr = run(exe, "oab", "es_oab", "0.99", cwd=WORKDIR)
    rep.check("oab: driver completed", "RESULT_OK" in rr.stdout)
    rep.check(
        "oab: production ALO diagonal available",
        "ALO_OK= T" in rr.stdout or "ALO_OK=T" in rr.stdout,
    )
    ncoh = int(kv(rr.stdout, "NCOH_GT_HALF"))
    ndraw = int(kv(rr.stdout, "NDENRAW_LE_FLOOR"))
    rep.check(
        "A1d: manufactured slab has COH>0.5 cells",
        ncoh > 0,
        f"{ncoh} cells",
    )
    rep.check(
        "A1d: cells reach the OAB DEN floor condition",
        ndraw > 0,
        f"{ndraw} cells with 1-DJDETA*chi_s <= 0.01",
    )

    rows = np.loadtxt(WORKDIR / "es_oab_oab.txt")
    passes = sorted(set(rows[:, 0].astype(int)))
    bypass = [rows[rows[:, 0] == p] for p in passes]
    okmult = []
    oktheory = []
    for ip, sub in enumerate(bypass):
        for row in sub:
            if row[5] <= 0.0100000001:
                okmult.append(abs(row[6] + 99.0) < 1e-8)
                expect = 99.0 ** (ip + 1)
                oktheory.append(abs(row[7] / expect - 1.0) < 1e-8)
    rep.check(
        "A1c: DEN floored at 0.01 gives the predicted -99 pass multiplier",
        bool(okmult and all(okmult)),
    )
    rep.check(
        "A1c: replayed OAB error follows |1-1/DEN|^n",
        bool(oktheory and all(oktheory)),
        f"{sum(oktheory)}/{len(oktheory)} tracked floor rows agree",
    )
    elast = np.abs(bypass[-1][:, 7]).max()
    rep.check(
        "A1c: recurrence amplifies rather than converges at the floor",
        elast > 1e6,
        f"normalised e{len(bypass)} {elast:.2e} after six passes",
    )


def main():
    rep = Report("MOM route coherent-ES implicitness and ES-ALI regression")
    exe = build()
    source_checks(rep)
    seed_independence(rep, exe)
    implicit_row_checks(rep)
    oab_checks(rep, exe)
    return rep.summary()


if __name__ == "__main__":
    sys.exit(main())
