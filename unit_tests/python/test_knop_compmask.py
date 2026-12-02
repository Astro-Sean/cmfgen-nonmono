"""Unit test for KN_COMP_MASK_V1 compression-set membership.

Exercises the shared hysteresis-aware mask that the NEW_R_GRID
detector and the COMP_DEPTH_IDX rebuild in
FG_J_CMF_NONMONO_V1 both use (knop_solver_fix checklist).
Before the fix the detector used hysteresis while the rebuild
used the strict predicate plus one-cell padding, so a boundary
cell inside the sigma band (-1 < sigma < -0.98) made the two
disagree on every call and rebuilt the ray grid ~20x per outer
iteration. The driver reproduces that profile and asserts the
new pairing reaches a fixed point while the legacy pairing
does not.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import SRC, F90DIR, Report, compile_and_link_prod, run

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
]


def main():
    rep = Report("knop_compmask")
    exe = compile_and_link_prod(
        "kncm",
        [SRC / h for h in HELPERS]
        + [F90DIR / "stub_vadat.f", F90DIR / "drv_knop_compmask.f90"],
    )
    out = run(exe).stdout

    lines = [l for l in out.splitlines() if l.strip()]
    for l in lines:
        print("   ", l)

    vals = {}
    for l in lines:
        parts = l.split()
        if len(parts) == 2:
            vals[parts[0]] = parts[1]
        elif len(parts) == 3:
            vals[parts[0]] = (parts[1], parts[2])

    # A1: no OLD_MAP -> mask equals pad(strict predicate) exactly.
    rep.check("A1 first-build mask == pad(strict)",
              vals.get("A1_NDIFF") == "0", f"A1_NDIFF={vals.get('A1_NDIFF')}")

    # A2: hysteresis detector disagrees with strict rebuild map
    # (the pre-fix oscillation seed).
    rep.check("A2 detector vs strict rebuild disagree",
              vals.get("A2_NDIFF") not in (None, "0"),
              f"A2_NDIFF={vals.get('A2_NDIFF')}")

    # A3: iterating member <- mask(member) reaches a fixed point.
    nit, conv = vals.get("A3_NIT", (None, None))
    rep.check("A3 mask iteration converges",
              conv == "T" and nit is not None and int(nit) < 50,
              f"A3_NIT={nit} conv={conv}")

    # A4: legacy strict-rebuild pairing never converges - every
    # detector pass still disagrees.
    nmism5 = vals.get("A4_NMIS5")
    rep.check("A4 legacy pairing stays divergent",
              nmism5 is not None and int(nmism5) > 0,
              f"A4_NMIS5={nmism5}")

    # B1: V<0 backflow cell is compressing on the strict test.
    rep.check("B1 backflow strict mask",
              vals.get("B1_NDIFF") == "0",
              f"B1_NDIFF={vals.get('B1_NDIFF')}")

    # B2: member with 0 < V < 1e5 stays required via V hysteresis.
    rep.check("B2 V-band member retained",
              vals.get("B2_NDIFF") == "0",
              f"B2_NDIFF={vals.get('B2_NDIFF')}")

    # C: empty compression -> empty mask, stable under iteration.
    rep.check("C1 empty mask", vals.get("C1_NMEM") == "0",
              f"C1_NMEM={vals.get('C1_NMEM')}")
    rep.check("C2 empty mask with map", vals.get("C2_NMEM") == "0",
              f"C2_NMEM={vals.get('C2_NMEM')}")

    return rep.summary()


if __name__ == "__main__":
    sys.exit(main())
