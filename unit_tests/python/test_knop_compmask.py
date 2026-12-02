"""Unit test for KN_COMP_MASK_V1 compression-set membership.

Exercises the shared hysteresis-aware mask that the NEW_R_GRID
detector and the COMP_DEPTH_IDX rebuild in
FG_J_CMF_NONMONO_V1 both use (knop_solver_fix checklist).
Before the fix the detector used hysteresis while the rebuild
used the strict predicate plus one-cell padding, so a boundary
cell inside the sigma band (-1 < sigma < -0.98) made the two
disagree on every call and rebuilt the ray grid ~20x per outer
iteration. A second defect (found on the gfix arm, 02-Dec-2026)
fed the PADDED mask back as the hysteresis state, so with
V < COMP_V_HYST every fringe cell was retained unconditionally
and the set crept one cell per sweep. The driver reproduces
both mechanisms: the unified CORE-state mask must reach a fixed
point while the padded-feedback pairing keeps growing.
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

    # A1: no CORE -> mask equals pad(strict predicate) exactly.
    rep.check("A1 first-build mask == pad(strict)",
              vals.get("A1_NDIFF") == "0", f"A1_NDIFF={vals.get('A1_NDIFF')}")

    # A2: padded fringe cell 113 must not be promoted into CORE;
    # the padded mask is {109..113} but candidacy stays {110..112}.
    rep.check("A2 padded mask on core state",
              vals.get("A2_NDIFF") == "0", f"A2_NDIFF={vals.get('A2_NDIFF')}")
    rep.check("A2 core stays unpadded",
              vals.get("A2_NCORE") == "3", f"A2_NCORE={vals.get('A2_NCORE')}")

    # A3: persistent CORE reaches a fixed point on the first
    # re-check (no growth, no oscillation).
    rep.check("A3 mask fixed point",
              vals.get("A3_NIT") == "1" and vals.get("A3_NMISM") == "0",
              f"A3_NIT={vals.get('A3_NIT')} A3_NMISM={vals.get('A3_NMISM')}")

    # A4: padded-feedback simulation must keep growing (the
    # production creep mechanism), proving the test can see it.
    grow = int(vals.get("A4_GROW", "0"))
    rep.check("A4 padded feedback creeps",
              grow > 0, f"A4_GROW={vals.get('A4_GROW')}")

    # B1: V<0 backflow cell is compressing on the strict test.
    rep.check("B1 backflow strict mask",
              vals.get("B1_NDIFF") == "0",
              f"B1_NDIFF={vals.get('B1_NDIFF')}")

    # B2: member with 0 < V < 1e5 stays required via V hysteresis;
    # a non-member with identical V stays out (one-sided).
    rep.check("B2 V-band member retained, non-member excluded",
              vals.get("B2_NDIFF") == "0",
              f"B2_NDIFF={vals.get('B2_NDIFF')}")

    # C: empty compression -> empty mask and empty core, stable.
    rep.check("C1 empty mask", vals.get("C1_NMEM") == "0",
              f"C1_NMEM={vals.get('C1_NMEM')}")
    rep.check("C2 empty mask with core", vals.get("C2_NMEM") == "0",
              f"C2_NMEM={vals.get('C2_NMEM')}")
    rep.check("C2 empty core", vals.get("C2_NCORE") == "0",
              f"C2_NCORE={vals.get('C2_NCORE')}")

    return rep.summary()


if __name__ == "__main__":
    sys.exit(main())
