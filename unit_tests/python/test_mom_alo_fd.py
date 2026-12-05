#!/usr/bin/env python3
"""Finite-difference verification of the MOM tridiagonal ALO store.

drv_mom_alo_fd.f runs the production MOM_J_CMF_NONMONO_V1 on the
comp1 manufactured atmosphere (SIGT(10:13)=-4 compression band),
then per perturbed depth LP performs four solves at FIDX=1:

  base; ETA(LP)*(1+eps); CHI(LP)*(1+eps); ETA,CHI both *(1+eps).

ETA enters the RHS only (local source DTAUONQ*SOURCE*R^2), so the
eta arm converges to the stored dJ(K)/dETA(LP) band entries as
eps -> 0.  CHI also enters chi_hat/DTAU/COH and therefore the
matrix; the third arm holds ETA/CHI fixed, isolating the
matrix-only response, so (J_chi - J_chieta)/(eps*CHI) recovers the
source-only dJ(K)/dCHI(LP) the ALO store claims.

Checks:
  * ALO_VALID and TRI_VALID on
  * dJ/dETA diag and K+-1 entries match FD to a few percent
  * dJ/dCHI source-part entries match FD the same way
  * zero stored entries correspond to zero measured response
  * quarantined rows (MOM_CELL_QUAR) are reported, not judged
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import (
    F90DIR,
    SRC,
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

# FD agreement tolerance.  The FD of J wrt ETA is exactly linear in
# the perturbation; residuals come from eps terms in the matrix for
# CHI and from solver-internal repair branches.  3% bounds both at
# eps=1e-4 while remaining far tighter than "the band exists".
TOL = 3.0e-2


def build():
    return compile_and_link_prod(
        "mom_alo_fd",
        [SRC / h for h in HELPERS]
        + [F90DIR / "stub_vadat.f", F90DIR / "drv_mom_alo_fd.f"],
    )


def rows(out):
    """{(LP, K, kind): (fd, alo)} plus the per-LP quarantine mask."""
    ent = {}
    quar = {}
    for m in re.finditer(
        r"LP=\s*(\d+)\s+K=\s*(\d+)\s+FD(ETA|CHI)=\s*(-?\S+)\s+"
        r"ALO(ETA|CHI)=\s*(-?\S+)",
        out,
    ):
        lp, k, kind = int(m[1]), int(m[2]), m[3]
        ent[(lp, k, kind)] = (float(m[4]), float(m[6]))
    for m in re.finditer(r"LP=\s*(\d+)\s+QUAR=\s*([TF]+)", out):
        quar[int(m[1])] = [c == "T" for c in m[2]]
    return ent, quar


def main():
    rep = Report("MOM tridiagonal ALO: FD verification")
    exe = build()

    # outbc=1 (Eddington closure), inbm=diff, eps=1e-4, probe depths
    out = run(exe, "1", "diff", "1.0e-4").stdout
    rep.check("driver completed", "DONE_" in out)
    rep.check(
        "ALO and TRI stores valid after solve",
        "ALO_VALID= T" in out and "TRI_VALID= T" in out,
    )

    ent, quar = rows(out)
    rep.check("band entries reported", len(ent) > 0, f"{len(ent)}")

    n_meas = n_zero = 0
    worst = 0.0
    for (lp, k, kind), (fd, alo) in sorted(ent.items()):
        skipped = k in quar.get(lp, []) and quar[lp][k - 1]
        tag = f"{kind} LP={lp} K={k}"
        if skipped:
            rep.check(f"{tag}: row quarantined (reported, skipped)",
                      True)
            continue
        if abs(alo) < 1.0e-30:
            # boundary closure column: stored zero must mean the
            # measured response is zero too
            rep.check(
                f"{tag}: zero store vs zero FD",
                abs(fd) < 1.0e-6 * max(1.0, abs(alo)) or
                abs(fd) < 1.0e-8,
                f"fd={fd:.3e} alo={alo:.3e}",
            )
            n_zero += 1
            continue
        n_meas += 1
        rel = abs(fd - alo) / abs(alo)
        worst = max(worst, rel)
        rep.check(
            f"{tag}: FD matches stored band entry",
            rel < TOL,
            f"fd={fd:.4e} alo={alo:.4e} rel={rel:.3%}",
        )

    rep.check("nonzero band entries measured", n_meas > 0,
              f"{n_meas} nonzero, {n_zero} zero, worst {worst:.3%}")
    rep.summary()


if __name__ == "__main__":
    main()
