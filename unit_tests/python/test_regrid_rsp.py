#!/usr/bin/env python3
"""REGRID_LOG_DC_V1 RSP fixes (subs/regrid_log_dc_v1.f).

Two alterations under test, both in the opt-in RSP branch:

1. Endpoint stretch: the donor radius grid is stretched onto the
   target endpoints by an affine map in log R that matches both
   endpoints exactly. The upstream multiplicative shift pinned the
   outer endpoint while its exponent vanished near the boundary, so
   interior points barely moved; for an epoch-to-epoch regrid whose
   radius mismatch exceeded the first cell width the grid ordering
   inverted at the outer boundary and LINPOP stopped the run
   ("U values must be strictly decreasing"). This crashed the E07
   0.21d warm start (job 13920716, 02-Dec-2026) 12 s in.

2. Temperature correction: DPOP holds LOG departure coefficients,
   so the Saha T**1.5 factor enters as 1.5*LOG(TA/OLD_T). The
   upstream form 1.5*(TA/OLD_T) added 1.5 even when the temperature
   was unchanged (every corrected level inflated x4.5) and had the
   wrong sign for a cooling target. Type IIn decks with a CDS
   temperature inversion are exactly where the ratios get large.

Driver geometry copies the failing seed: donor shell outer 1398.7,
core 1250.5 (0.10d converged grid), target shell outer 2178.508,
core 2096.809 (0.21d tau grid). After the core rescale the donor
outer edge lands at 2345.3 while the target outer radius is 2178.5,
the case that inverted the grid upstream.

Asserts:
  1. the geometry really is the failing one - a python reproduction
     of the upstream shift inverts the ordering while the affine
     map stays strictly decreasing with exact endpoints;
  2. the production binary returns RESULT_OK (the pre-fix code
     stopped inside LINPOP and never returned);
  3. with an isothermal donor and target the correction is zero:
     output log departure coefficients stay inside the donor range;
  4. the affine-map code is present in the source (pin).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common import (SRC, BINDIR, F90DIR, PROD_MOD_INC, TREE, WORKDIR, Report,
                    compile_objs, link_prod, prod_obj, prod_objs, run)

NDOLD = 40
R_OUT_OLD, R_CORE_OLD = 1398.6991, 1250.4957
R_OUT_NEW, R_CORE_NEW = 2178.508, 2096.809


def write_donor(path, iso=False):
    r = np.exp(np.linspace(np.log(R_OUT_OLD), np.log(R_CORE_OLD), NDOLD))
    lines = [" 24-FEB-2004                           !Format date", "",
             f" {R_CORE_OLD:.10E}     2.9572E+08        3      {NDOLD}", ""]
    b = [1.0, 2.0, 0.5]
    for i, ri in enumerate(r):
        t = 1.5 if iso else 1.2 + 0.3 * i / (NDOLD - 1)
        lines.append(
            f" {ri:.10E}   1.0000000E+14   1.0000000E+13   {t:.7E}"
            "   4.1670104E-06   1.0006000E+03   1.0000000E+00"
        )
        lvl = "   ".join(f"{b[j] * (1.0 + 0.01 * i):.7E}" for j in range(3))
        lines.append("    " + lvl)
    path.write_text("\n".join(lines) + "\n")
    return r


def upstream_shift(old_r, r1_new, rnd_new):
    """Numerically reproduce the pre-fix transform for comparison."""
    x = old_r * (rnd_new / old_r[-1])
    t1 = np.log(r1_new / x[0]) / (x[0] / x[-1] - 1.0)
    y = x.copy()
    for i in range(1, len(y) - 1):
        y[i] = x[i] * np.exp(t1 * (x[i] / x[0] - 1.0))
    y[0] = r1_new
    return y


def affine_map(old_r, r1_new, rnd_new):
    x = old_r * (rnd_new / old_r[-1])
    a = np.log(r1_new / rnd_new) / np.log(x[0] / x[-1])
    b = np.log(rnd_new) - a * np.log(x[-1])
    return np.exp(a * np.log(x) + b)


def main():
    rep = Report("regrid_log_dc_v1 RSP endpoint stretch")

    WORKDIR.mkdir(parents=True, exist_ok=True)
    donor = WORKDIR / "regrid_rsp_donor.dat"
    r_old = write_donor(donor)

    # 1. geometry check: this input really is the failing case.
    up = upstream_shift(r_old, R_OUT_NEW, R_CORE_NEW)
    af = affine_map(r_old, R_OUT_NEW, R_CORE_NEW)
    rep.check(
        "upstream shift inverts ordering on this geometry",
        bool((np.diff(up) >= 0).any()),
        detail=f"{int((np.diff(up) >= 0).sum())} inverted intervals",
    )
    rep.check(
        "affine map strictly decreasing, endpoints exact",
        bool((np.diff(af) < 0).all())
        and abs(af[0] / R_OUT_NEW - 1) < 1e-12
        and abs(af[-1] / R_CORE_NEW - 1) < 1e-12,
        detail=f"ends {af[0]:.4f} {af[-1]:.4f}",
    )

    # 2. production binary completes the regrid.
    md = BINDIR / "obj_regrid_rsp"
    help_objs = prod_objs(
        [SRC / "tools" / "set_kind_module.f", SRC / "unix" / "term_io.f"]
    )
    drv_obj = compile_objs(
        "regrid_rsp",
        [F90DIR / "drv_regrid_rsp.f90"],
        moddir=md,
        extra_flags=PROD_MOD_INC,
    )
    objs = (
        help_objs
        + drv_obj
        + [
            prod_obj(SRC / "subs" / "regrid_log_dc_v1.f"),
            prod_obj(SRC / "subs" / "lin_interp.f"),
        ]
    )
    binary = link_prod("drv_regrid_rsp", objs, moddir=md)
    r = run(binary, str(donor), check=False)
    rep.check(
        "production RSP regrid returns RESULT_OK",
        "RESULT_OK" in r.stdout,
        detail=(r.stdout.strip().splitlines() or ["(no output)"])[-1],
    )

    # 2b. isothermal donor + isothermal target: the correct RSP
    # temperature correction is exactly zero, so the output log
    # departure coefficients must stay inside the donor's own range.
    # The upstream 1.5*(TA/OLD_T) form added 1.5 even here, shifting
    # every corrected level far outside it. Donor level 2 spans
    # ln(2.00)=0.69 to ln(2.78)=1.02; the buggy form puts the output
    # above 2.1.
    donor_iso = WORKDIR / "regrid_rsp_donor_iso.dat"
    write_donor(donor_iso, iso=True)
    r2 = run(binary, str(donor_iso), "iso", check=False)
    vals = None
    for ln in r2.stdout.splitlines():
        if ln.startswith("DHEN_L2"):
            vals = np.array([float(x) for x in ln.split()[1:]])
    iso_ok = (
        "RESULT_OK" in r2.stdout
        and vals is not None
        and len(vals) == 50
        and vals.min() > 0.6
        and vals.max() < 1.1
    )
    detail = (
        f"l2 range {vals.min():.3f}..{vals.max():.3f}"
        if vals is not None
        else "no DHEN_L2 line"
    )
    rep.check(
        "zero correction when T unchanged (iso donor and target)",
        iso_ok,
        detail=detail,
    )

    # 3. pin: the affine map is what the source now implements.
    src_text = (SRC / "subs" / "regrid_log_dc_v1.f").read_text()
    rep.check(
        "affine log-R map present in source",
        "T1=LOG(R(1)/R(ND))/LOG(OLD_R(1)/OLD_R(NDOLD))" in src_text,
    )

    return rep.summary()


if __name__ == "__main__":
    sys.exit(main())
