#!/usr/bin/env python3
"""Unit tests for the modified VADAT parsing in
new_main/mod_subs/rd_control_variables.f.

Runs the real parser (with the real RD-store layer, control-variable
module and JFNK solver module) on a production VADAT file taken from
a live run, with individual keys mutated per case.

New-key coverage:
  * DO_NONMONO_SOB / DO_NONMONO_KNOP / DO_NONLOC_SOB parse and land
    in CONTROL_VARIABLE_MOD.
  * Mutual exclusion: both non-mono flags T aborts.
  * Prerequisites enforced (previously warnings only):
      DO_NONMONO_SOB  needs GLOBAL_LINE=SOB; USE_LAM_ES=F warns only
      (opt-in MOM_J_CMF_NONMONO_V1 path, rewired 12-Oct-2026)
      DO_NONMONO_KNOP needs GLOBAL_LINE=BLANK and LAM_SET=F
  * DO_JFNK requires a non-mono mode; JFNK_COUPLED under SOB needs
    JFNK_COUPLED_SOB=T else it is forced F with a warning;
    USE_JFNK is a deprecated alias that still arms the solver.
  * DO_NONLOC_SOB is forced F (with warning) when DO_NONMONO_SOB=F.
  * Legacy V-coord controls rejected under non-mono: DO_CL=T and
    GAMRAY_TRANS=RAD_TRANS/NONLOCAL abort.
  * INNER_BND_METH centralized whitelist validation.
  * VEL_LAW=13/14 select SN_HYDRO_MODEL.
  * JFNK_PTC / JFNK_PTC_DTAU module variables parse.
  * Unmodified keys round-trip (spot check of shock-power controls).
"""

import os
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import (
    F90DIR,
    SRC,
    TREE,
    WORKDIR,
    Report,
    compile_and_link_prod,
    run,
)

# Template VADAT shipped in the repo; override with JFNK_TEST_VADAT
# to exercise the parser against a production file from a live run.
VADAT_SRC = Path(
    os.environ.get(
        "JFNK_TEST_VADAT",
        TREE / "unit_tests" / "systems" / "vadat_template.txt",
    )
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
    "plane/mom_blk_gmres_mod.f",
    "plane/mom_j_cmf_nonmono_v1.f",
    "new_main/mod_subs/rd_control_variables.f",
]


def build():
    return compile_and_link_prod(
        "vadat",
        [SRC / h for h in HELPERS]
        + [F90DIR / "stub_vadat.f", F90DIR / "drv_vadat.f90"],
    )


def write_vadat(d, mutations):
    """Copy the production VADAT, replacing values for [KEY]s.

    mutations: dict KEY -> new value string.  A value of None deletes
    the key line entirely (tests absent-key defaults).
    """
    d.mkdir(parents=True, exist_ok=True)
    out = []
    seen = set()
    for ln in open(VADAT_SRC):
        m = re.search(r"\[([A-Z_0-9]+)\]\s*$", ln.strip())
        if m and m.group(1) in mutations:
            seen.add(m.group(1))
            v = mutations[m.group(1)]
            if v is not None:
                out.append(f"{v} [{m.group(1)}]\n")
            continue
        out.append(ln)
    # Optional keys absent from the production file are appended
    # (RD-store requires unique keys; order is irrelevant).
    for k, v in mutations.items():
        if k not in seen and v is not None:
            out.append(f"{v} [{k}]\n")
    with open(d / "VADAT", "w") as f:
        f.writelines(out)
    return d


def parse(out):
    vals = {}
    for ln in out.splitlines():
        if "=" in ln:
            k, v = ln.split("=", 1)
            vals[k.strip()] = v.strip()
    return vals


def run_vadat(exe, d):
    return run(exe, cwd=d, check=False, timeout=60)


def main():
    rep = Report("RD_CONTROL_VARIABLES VADAT keys")
    exe = build()

    # Baseline: production VADAT as-is.
    d = write_vadat(WORKDIR / "vadat_base", {})
    p = run_vadat(exe, d)
    ok = "RESULT_OK" in p.stdout
    rep.check("baseline production VADAT parses", ok, p.stdout[-500:] if not ok else "")
    if ok:
        v = parse(p.stdout)
        rep.check("baseline: DO_NONMONO_SOB=T parsed", v.get("DO_NONMONO_SOB") == "T")
        rep.check("baseline: DO_NONMONO_KNOP=F parsed", v.get("DO_NONMONO_KNOP") == "F")
        rep.check(
            "baseline: DO_JFNK=T -> USE_JFNK_SOLVER", v.get("USE_JFNK_SOLVER") == "T"
        )
        rep.check(
            "baseline: GLOBAL_LINE=SOB",
            v.get("GLOBAL_LINE_SWITCH", "").startswith("SOB"),
        )
        rep.check("baseline: USE_LAM_ES=T", v.get("USE_LAM_ES") == "T")
        rep.check(
            "baseline: INNER_BND_METH survives case-normalize",
            v.get("INNER_BND_METH", "").strip().isupper(),
        )
        rep.check(
            "baseline: shock-power controls round-trip",
            abs(float(v.get("VLOC_SHOCK_POWER", "nan"))) >= 0,
        )
        rep.check(
            "baseline: ALLOW_SIGMA_UNDEF defaults F",
            v.get("ALLOW_SIGMA_UNDEF") == "F",
        )
        rep.check(
            "baseline: absent JFNK_FADAPT defaults T",
            v.get("JFNK_FADAPT") == "T",
        )
        rep.check(
            "baseline: absent JFNK_FDCPLX defaults F",
            v.get("JFNK_FDCPLX") == "F",
        )
        rep.check(
            "baseline: absent JFNK_ESFR defaults F",
            v.get("JFNK_ESFR") == "F",
        )
        # WP-1 (acceptance audit): the non-monotone accept is opt-in;
        # the credit cap defaults to 2.
        rep.check(
            "baseline: absent JFNK_NM_ACCEPT defaults F",
            v.get("JFNK_NM_ACCEPT") == "F",
        )
        rep.check(
            "baseline: JFNK_NM_CREDIT defaults 2",
            v.get("JFNK_NM_CREDIT") == "2",
        )
        # WP-2 (acceptance audit): stagnation policy defaults to the
        # stock binary abort; JFNK_GMRES_RST derives from the parsed
        # JFNK_MAXGMRES/JFNK_M budget -- the template sets 90/30, so
        # ceil(90/30)-1 = 2 and the effective cap min(90,(2+1)*30)
        # equals the advertised 90.
        rep.check(
            "baseline: JFNK_STAG_POLICY defaults ABORT",
            v.get("JFNK_STAG_POLICY") == "ABORT",
        )
        rep.check(
            "baseline: JFNK_LS_MAX_EVALS_FRAC defaults 0.25",
            v.get("JFNK_LS_MAX_EVALS_FRAC") == "2.500E-01",
        )
        rep.check(
            "baseline: JFNK_PC_TAU_FAC defaults 4.0",
            v.get("JFNK_PC_TAU_FAC") == "4.000E+00",
        )
        rep.check(
            "baseline: JFNK_DESCENT_BASIS defaults F",
            v.get("JFNK_DESCENT_BASIS") == "F",
        )
        rep.check(
            "baseline: JFNK_H_FREEZE defaults F",
            v.get("JFNK_H_FREEZE") == "F",
        )
        rep.check(
            "baseline: JFNK_H_FORM defaults INFNORM",
            v.get("JFNK_H_FORM") == "INFNORM",
        )
        rep.check(
            "baseline: JFNK_GMRES_RST derives to ceil(90/30)-1 = 2",
            v.get("JFNK_GMRES_RST") == "2",
        )
        # Preconditioner-audit keys (jfnk-precond-fixes): every new
        # flag must default OFF so the default path is unchanged.
        rep.check(
            "baseline: absent JFNK_PC_SIGN_DIAG defaults F",
            v.get("JFNK_PC_SIGN_DIAG") == "F",
        )
        rep.check(
            "baseline: absent JFNK_PTC_SIGNED defaults F",
            v.get("JFNK_PTC_SIGNED") == "F",
        )
        rep.check(
            "baseline: absent JFNK_REG_ZERO_COL defaults F",
            v.get("JFNK_REG_ZERO_COL") == "F",
        )
        rep.check(
            "baseline: absent JFNK_ROW_TINY_EQUIL defaults F",
            v.get("JFNK_ROW_TINY_EQUIL") == "F",
        )
        rep.check(
            "baseline: absent JFNK_PC_RCOND_GATE defaults F",
            v.get("JFNK_PC_RCOND_GATE") == "F",
        )
        rep.check(
            "baseline: JFNK_PC_RCOND_MIN defaults 1e-13",
            abs(
                float(v.get("JFNK_PC_RCOND_MIN", "nan").replace("D", "E"))
                - 1.0e-13
            )
            < 1e-20,
        )
        rep.check(
            "baseline: JFNK_PC_ITRY_CAP defaults 3",
            v.get("JFNK_PC_ITRY_CAP") == "3",
        )
        rep.check(
            "baseline: absent JFNK_PC_PAR_FACTOR defaults F",
            v.get("JFNK_PC_PAR_FACTOR") == "F",
        )
        rep.check(
            "baseline: DO_KNOP_REFRESH=F under explicit LAM_ES=T",
            v.get("DO_KNOP_REFRESH") == "F",
        )
        rep.check(
            "baseline: absent DO_ES_ALI auto-sets T on LAM_ES=T",
            "SOB auto-set: DO_ES_ALI=T" in p.stdout
            and v.get("DO_ES_ALI") == "T",
        )

    cases = [
        # (name, mutations, expect_ok, expect_stdout_substr)
        (
            "nonmono sob+knop both T aborts",
            {"DO_NONMONO_KNOP": "T"},
            False,
            "mutually exclusive",
        ),
        (
            "DO_NONMONO_SOB + GLOBAL_LINE=BLANK auto-sets to SOB",
            {"GLOBAL_LINE": "BLANK"},
            True,
            "SOB auto-set: GLOBAL_LINE=SOB",
        ),
        (
            "DO_NONMONO_SOB + USE_LAM_ES=F honoured (moment solver)",
            {"USE_LAM_ES": "F", "DO_JFNK": "F"},
            True,
            "SOB field solver: MOM_J_CMF_NONMONO_V1",
        ),
        (
            "DO_NONMONO_SOB + USE_LAM_ES absent auto-sets T",
            {"USE_LAM_ES": None, "DO_JFNK": "F"},
            True,
            "SOB auto-set: USE_LAM_ES=T",
        ),
        (
            "DO_JFNK + explicit USE_LAM_ES=F aborts (no MOM eval freeze)",
            {"USE_LAM_ES": "F"},
            False,
            "DO_JFNK=T requires USE_LAM_ES=T",
        ),
        (
            "DO_JFNK + absent USE_LAM_ES passes (SOB default T)",
            {"USE_LAM_ES": None},
            True,
            "SOB auto-set: USE_LAM_ES=T",
        ),
        (
            "DO_NONMONO_KNOP + GLOBAL_LINE=SOB auto-sets to BLANK",
            {"DO_NONMONO_SOB": "F", "DO_NONMONO_KNOP": "T", "DO_JFNK": "F"},
            True,
            "KNOP auto-set: GLOBAL_LINE=BLANK",
        ),
        (
            "DO_NONMONO_KNOP + LAM_SET=T auto-sets to F",
            {
                "DO_NONMONO_SOB": "F",
                "DO_NONMONO_KNOP": "T",
                "GLOBAL_LINE": "BLANK",
                "LAM_SET": "T",
                "DO_JFNK": "F",
            },
            True,
            "KNOP auto-set: LAM_SET=F",
        ),
        (
            "DO_JFNK without non-mono mode aborts",
            {"DO_NONMONO_SOB": "F"},
            False,
            "requires DO_NONMONO_KNOP",
        ),
        (
            "JFNK_COUPLED under SOB auto-F + warning",
            {"JFNK_COUPLED": "T"},
            True,
            "Forcing",
        ),
        (
            "JFNK_COUPLED_SOB=T without JFNK_COUPLED auto-F",
            {"JFNK_COUPLED_SOB": "T"},
            True,
            "no effect without",
        ),
        (
            "DO_CL=T under non-mono aborts",
            {"DO_CL": "T"},
            False,
            "DO_CL=T is incompatible",
        ),
        (
            "GAMRAY_TRANS=RAD_TRANS under non-mono aborts",
            {"GAMRAY_TRANS": "RAD_TRANS"},
            False,
            "is incompatible",
        ),
        (
            "INNER_BND_METH=BOGUS aborts",
            {"IB_METH": "BOGUS"},
            False,
            "Invalid INNER_BND_METH",
        ),
        (
            "BA_DAMP_CAP in (0,1] aborts",
            {"BA_DAMP_CAP": "0.5D0"},
            False,
            "BA_DAMP_CAP = 0 (off) or > 1.0",
        ),
        (
            "DO_NONMONO_SOB + USE_J_REL aborts",
            {"USE_J_REL": "T", "DO_JFNK": "F"},
            False,
            "DO_NONMONO_SOB is incompatible",
        ),
        (
            "DO_NONMONO_SOB + PP_MOD aborts",
            {"PP_MOD": "T", "DO_JFNK": "F"},
            False,
            "DO_NONMONO_SOB is incompatible",
        ),
        (
            "SOB+LAM_ES=T MOM_BLKGMRES warns dead key",
            {"MOM_BLKGMRES": "T", "DO_JFNK": "F"},
            True,
            "the MOM solver never runs",
        ),
        (
            "SOB+LAM_ES=F banner: unsupported for production",
            {"USE_LAM_ES": "F", "DO_JFNK": "F"},
            True,
            "unsupported for production validation",
        ),
        (
            "DO_SOB_FG_KNOP + explicit USE_LAM_ES=F overridden to T",
            {"DO_SOB_FG_KNOP": "T", "USE_LAM_ES": "F", "DO_JFNK": "F"},
            True,
            "SOB-KNOP override: explicit USE_LAM_ES=F -> T",
        ),
        (
            "DO_JFNK + FIX_INB_T + FIX_X_DPTH aborts (unmasked inner T)",
            {
                "FIX_T": "F",
                "FIX_T_AUTO": "F",
                "FIX_INB_T": "T",
                "FIX_X_DPTH": "10",
            },
            False,
            "DO_JFNK=T with FIX_INB_T=T and FIX_X_DPTH>0",
        ),
        (
            "FIX_X_DPTH inner-T pin legal without JFNK",
            {
                "DO_JFNK": "F",
                "FIX_T": "F",
                "FIX_T_AUTO": "F",
                "FIX_INB_T": "T",
                "FIX_X_DPTH": "10",
            },
            True,
            "RESULT_OK",
        ),
        (
            "DO_JFNK + FIX_X_DPTH exempt under all-depth FIX_T=T",
            {"FIX_INB_T": "T", "FIX_X_DPTH": "10"},
            True,
            "RESULT_OK",
        ),
    ]
    for name, muts, expect_ok, needle in cases:
        d = write_vadat(
            WORKDIR / ("vadat_" + re.sub(r"[^a-z0-9]+", "_", name.lower())[:40]), muts
        )
        p = run_vadat(exe, d)
        has_ok = "RESULT_OK" in p.stdout
        rep.check(
            name,
            (has_ok == expect_ok) and (needle is None or needle in p.stdout),
            "" if needle in p.stdout else p.stdout[-300:],
        )

    # WP-A moment-route ES-ALI regression: the coherent-scattering
    # row in MOM_J_CMF_NONMONO_V1 is already implicit, so the absent-
    # key auto-set must not arm the formal-J OAB update there.
    d = write_vadat(
        WORKDIR / "vadat_sob_mom_esali_absent",
        {"USE_LAM_ES": "F", "DO_JFNK": "F", "DO_ES_ALI": None},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB+LAM_ES=F absent DO_ES_ALI stays off",
        "RESULT_OK" in p.stdout
        and "SOB auto-set: DO_ES_ALI=T" not in p.stdout
        and v.get("DO_ES_ALI") == "F",
        p.stdout[-300:],
    )

    # An explicit T remains legal but dead: the moment route has no
    # lagged-scattering OAB residual for ES_ALI to correct.
    d = write_vadat(
        WORKDIR / "vadat_sob_mom_esali_on",
        {"USE_LAM_ES": "F", "DO_JFNK": "F", "DO_ES_ALI": "T"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB+LAM_ES=F explicit DO_ES_ALI=T warns inert",
        "RESULT_OK" in p.stdout
        and v.get("DO_ES_ALI") == "T"
        and "no ES-ALI gate can engage" in p.stdout,
        p.stdout[-300:],
    )

    # The BA amplification shares the same wrong premise on this
    # route and is a user error, not an inert knob.
    d = write_vadat(
        WORKDIR / "vadat_sob_mom_esali_ba",
        {
            "USE_LAM_ES": "F",
            "DO_JFNK": "F",
            "DO_ES_ALI": "T",
            "DO_ES_ALI_BA": "T",
        },
    )
    p = run_vadat(exe, d)
    rep.check(
        "SOB+LAM_ES=F DO_ES_ALI_BA=T hard-stops",
        "RESULT_OK" not in p.stdout
        and "DO_ES_ALI_BA=T is invalid on SOB + USE_LAM_ES=F" in p.stdout,
        p.stdout[-500:],
    )

    # 25-Nov-2026 audit: absent DO_KNOP_REFRESH under resolved
    # USE_LAM_ES=T resolves F (the value run_model_grid already
    # stamps). The armed-T default was an ordering artefact of the
    # absent-key USE_LAM_ES flip.
    d = write_vadat(
        WORKDIR / "vadat_sob_kr_absent",
        {"USE_LAM_ES": None, "DO_JFNK": "F"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB absent-key: DO_KNOP_REFRESH resolves F",
        "RESULT_OK" in p.stdout
        and "SOB auto-set: DO_KNOP_REFRESH=F" in p.stdout
        and v.get("DO_KNOP_REFRESH") == "F",
        p.stdout[-300:],
    )

    # An explicit DO_KNOP_REFRESH=T is still honoured on the resolved
    # T route (auto-sets touch absent keys only) but warns the flag
    # is dead there.
    d = write_vadat(
        WORKDIR / "vadat_sob_kr_on",
        {"USE_LAM_ES": None, "DO_KNOP_REFRESH": "T", "DO_JFNK": "F"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB explicit DO_KNOP_REFRESH=T honoured + inert warning",
        "RESULT_OK" in p.stdout
        and v.get("DO_KNOP_REFRESH") == "T"
        and "DO_KNOP_REFRESH=T is inert" in p.stdout,
        p.stdout[-300:],
    )

    # The same explicit T on the moment route stays armed and silent
    # -- there the refresh is live.
    d = write_vadat(
        WORKDIR / "vadat_sob_kr_mom",
        {"USE_LAM_ES": "F", "DO_KNOP_REFRESH": "T", "DO_JFNK": "F"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB+LAM_ES=F explicit refresh=T stays armed, no inert warning",
        "RESULT_OK" in p.stdout
        and v.get("DO_KNOP_REFRESH") == "T"
        and "DO_KNOP_REFRESH=T is inert" not in p.stdout,
        p.stdout[-300:],
    )

    # KNOP-consistent config parses and lands the flags.
    d = write_vadat(
        WORKDIR / "vadat_knop_ok",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "LAM_SET": "F",
            "DO_BA_RES_ACC": "T",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "valid KNOP config parses",
        "RESULT_OK" in p.stdout,
        p.stdout[-400:] if "RESULT_OK" not in p.stdout else "",
    )
    rep.check(
        "valid KNOP config: flags land",
        v.get("DO_NONMONO_KNOP") == "T" and v.get("DO_NONMONO_SOB") == "F",
    )
    rep.check(
        "KNOP absent-key: FREQ_MATCH auto-set T",
        v.get("DO_NONMONO_FREQ_MATCH") == "T"
        and "KNOP auto-set: DO_NONMONO_FREQ_MATCH=T" in p.stdout,
    )
    rep.check(
        "KNOP absent-key: refresh defaults T",
        v.get("DO_KNOP_REFRESH") == "T",
    )

    # KNOP + explicit DO_KNOP_REFRESH=F is re-armed post-USE_LAM_ES
    # (the moment side is re-synced to the post-auto-set value).
    d = write_vadat(
        WORKDIR / "vadat_knop_rf_off",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "LAM_SET": "F",
            "DO_KNOP_REFRESH": "F",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "KNOP explicit refresh=F re-armed T",
        "RESULT_OK" in p.stdout
        and "KNOP auto-set: DO_KNOP_REFRESH=T" in p.stdout
        and v.get("DO_KNOP_REFRESH") == "T",
        p.stdout[-300:],
    )
    rep.check(
        "KNOP defaults: KN_ORD_P2DAMP stays F",
        v.get("KN_ORD_P2DAMP") == "F",
    )
    rep.check(
        "KNOP defaults: N_LAM_RWARM>=4, GS_REL_STABLE>=2",
        int(v.get("N_LAM_RWARM", "0")) >= 4
        and int(v.get("GS_REL_STABLE", "0")) >= 2,
    )

    # KNOP + explicit FREQ_MATCH=F is overridden to T (forced since
    # 08-Nov-2026 -- correctness requirement, not a knob).
    d = write_vadat(
        WORKDIR / "vadat_knop_fm_off",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "LAM_SET": "F",
            "DO_NONMONO_FREQ_MATCH": "F",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "KNOP explicit FREQ_MATCH=F overridden to T",
        "RESULT_OK" in p.stdout
        and v.get("DO_NONMONO_FREQ_MATCH") == "T"
        and "KNOP override: explicit DO_NONMONO_FREQ_MATCH=F -> T" in p.stdout,
        p.stdout[-300:],
    )

    # KNOP + explicit USE_LAM_ES=F is overridden to T (the MOM path
    # never converged on the KNOP route).
    d = write_vadat(
        WORKDIR / "vadat_knop_lames_off",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "LAM_SET": "F",
            "USE_LAM_ES": "F",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "KNOP explicit USE_LAM_ES=F overridden to T",
        "RESULT_OK" in p.stdout
        and v.get("USE_LAM_ES") == "T"
        and "KNOP override: explicit USE_LAM_ES=F -> T" in p.stdout,
        p.stdout[-300:],
    )

    # KNOP + absent KN_NO_GAIN auto-sets T.
    d = write_vadat(
        WORKDIR / "vadat_knogain_absent",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "LAM_SET": "F",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "KNOP absent KN_NO_GAIN auto-set T",
        "RESULT_OK" in p.stdout
        and v.get("KN_NO_GAIN") == "T"
        and "KNOP auto-set: KN_NO_GAIN=T" in p.stdout,
        p.stdout[-300:],
    )

    # KNOP + explicit KN_NO_GAIN=F is overridden to T.
    d = write_vadat(
        WORKDIR / "vadat_knogain_off",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "LAM_SET": "F",
            "KN_NO_GAIN": "F",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "KNOP explicit KN_NO_GAIN=F overridden to T",
        "RESULT_OK" in p.stdout
        and v.get("KN_NO_GAIN") == "T"
        and "KNOP override: explicit KN_NO_GAIN=F -> T" in p.stdout,
        p.stdout[-300:],
    )

    # KNOP + explicit KN_NO_GAIN=T lands with no auto-set/override.
    d = write_vadat(
        WORKDIR / "vadat_knogain_on",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "LAM_SET": "F",
            "KN_NO_GAIN": "T",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "KNOP explicit KN_NO_GAIN=T kept, no override",
        "RESULT_OK" in p.stdout
        and v.get("KN_NO_GAIN") == "T"
        and "auto-set: KN_NO_GAIN" not in p.stdout
        and "override: explicit KN_NO_GAIN" not in p.stdout,
        p.stdout[-300:],
    )

    # KNOP + NOV_CONT=T is forced off (silent continuum bypass).
    d = write_vadat(
        WORKDIR / "vadat_knop_novcont",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "LAM_SET": "F",
            "NOV_CONT": "T",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "KNOP NOV_CONT=T forced F",
        "RESULT_OK" in p.stdout
        and "KNOP auto-set: NOV_CONT=F" in p.stdout
        and v.get("NO_VEL_FOR_CONTINUUM") == "F",
        p.stdout[-300:],
    )

    # USE_JFNK deprecated alias still arms the solver.
    d = write_vadat(WORKDIR / "vadat_usejfnk", {"DO_JFNK": "F", "USE_JFNK": "T"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "USE_JFNK alias arms solver + warns",
        "RESULT_OK" in p.stdout
        and "deprecated" in p.stdout
        and v.get("USE_JFNK_SOLVER") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # New JFNK Phase-C keys parse and land when present.
    d = write_vadat(
        WORKDIR / "vadat_newkeys",
        {"JFNK_FADAPT": "F", "JFNK_FDCPLX": "T", "JFNK_ESFR": "T"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "JFNK_FADAPT/FDCPLX/ESFR parse and land",
        "RESULT_OK" in p.stdout
        and v.get("JFNK_FADAPT") == "F"
        and v.get("JFNK_FDCPLX") == "T"
        and v.get("JFNK_ESFR") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # DO_NONLOC_SOB without DO_NONMONO_SOB -> forced off with warning.
    d = write_vadat(
        WORKDIR / "vadat_nonloc",
        {"DO_NONMONO_SOB": "F", "DO_JFNK": "F", "DO_NONLOC_SOB": "T"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "DO_NONLOC_SOB forced F without non-mono SOB",
        "RESULT_OK" in p.stdout
        and "DO_NONLOC_SOB=T but DO_NONMONO_SOB=F" in p.stdout
        and v.get("DO_NONLOC_SOB") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # DO_NONLOC_SOB kept under SOB.
    d = write_vadat(WORKDIR / "vadat_nonloc_ok", {"DO_NONLOC_SOB": "T"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "DO_NONLOC_SOB kept under non-mono SOB",
        "RESULT_OK" in p.stdout and v.get("DO_NONLOC_SOB") == "T",
    )

    # DO_SOB_RH_EXTINCT defaults T; explicit F parses and warns.
    d = write_vadat(WORKDIR / "vadat_ext_def", {"DO_NONLOC_SOB": "T"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "DO_SOB_RH_EXTINCT defaults T",
        "RESULT_OK" in p.stdout and v.get("DO_SOB_RH_EXTINCT") == "T",
    )
    d = write_vadat(
        WORKDIR / "vadat_ext_off",
        {"DO_NONLOC_SOB": "T", "DO_SOB_RH_EXTINCT": "F"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "DO_SOB_RH_EXTINCT=F parses with A/B warning",
        "RESULT_OK" in p.stdout
        and v.get("DO_SOB_RH_EXTINCT") == "F"
        and "unobstructed two-point kernel" in p.stdout,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # VEL_LAW=13 selects SN_HYDRO_MODEL.
    d = write_vadat(WORKDIR / "vadat_v13", {"VEL_LAW": "13"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "VEL_LAW=13 -> SN_HYDRO_MODEL",
        "RESULT_OK" in p.stdout
        and v.get("SN_HYDRO_MODEL") == "T"
        and v.get("VELTYPE") == "13",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # INNER_BND_METH case normalization: lowercase accepted.
    d = write_vadat(WORKDIR / "vadat_ibnd", {"IB_METH": "diffusion"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "IB_METH=diffusion accepted + uppercased",
        "RESULT_OK" in p.stdout and v.get("INNER_BND_METH", "").strip() == "DIFFUSION",
    )

    # JFNK_PTC=F is force-flipped by the JFNK auto-set (the
    # transcendental-corrector stub is mandatory while JFNK is armed).
    d = write_vadat(WORKDIR / "vadat_ptc", {"JFNK_PTC": "F"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "JFNK_PTC=F auto-sets to T",
        "RESULT_OK" in p.stdout
        and "JFNK auto-set: JFNK_PTC=T" in p.stdout
        and v.get("JFNK_PTC_ACTIVE") == "T"
        and abs(float(v.get("JFNK_PTC_DTAU", "nan").replace("D", "E")) - 1.0) < 1e-9,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    d = write_vadat(
        WORKDIR / "vadat_jfnk_lag_factors",
        {
            "JFNK_LAG_FACTORS": "T",
            "JFNK_FRZ_GATE": "3.0D0",
            "JFNK_GATE_NREQ": "2",
            "JFNK_FRZ_FAIL_LIM": "2",
            "JFNK_FRZ_FAIL_HOLD": "8",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "JFNK lag-factor and admission keys parse",
        "RESULT_OK" in p.stdout
        and v.get("JFNK_LAG_FACTORS") == "T"
        and abs(float(v.get("JFNK_FRZ_GATE", "nan").replace("D", "E")) - 3.0)
        < 1e-9
        and v.get("JFNK_GATE_NREQ") == "2"
        and v.get("JFNK_FRZ_FAIL_LIM") == "2"
        and v.get("JFNK_FRZ_FAIL_HOLD") == "8",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Phase-1 JVP diagnostics parse and land; all are diagnostic-only.
    d = write_vadat(
        WORKDIR / "vadat_jvp_diag",
        {
            "JFNK_LINTEST": "T",
            "JFNK_HSCAN": "T",
            "JFNK_HADAPT": "T",
            "JFNK_TRES_FAC": "2.5D0",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "JFNK Phase-1 JVP diagnostic keys parse and land",
        "RESULT_OK" in p.stdout
        and v.get("JFNK_LINTEST") == "T"
        and v.get("JFNK_HSCAN") == "T"
        and v.get("JFNK_HADAPT") == "T"
        and abs(float(v.get("JFNK_TRES_FAC", "nan").replace("D", "E")) - 2.5)
        < 1e-18,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Preconditioner-audit keys parse and land on both the control
    # variables and the solver-module mirrors.
    d = write_vadat(
        WORKDIR / "vadat_pc_audit",
        {
            "JFNK_PC_SIGN_DIAG": "T",
            "JFNK_PTC_SIGNED": "T",
            "JFNK_REG_ZERO_COL": "T",
            "JFNK_ROW_TINY_EQUIL": "T",
            "JFNK_PC_RCOND_GATE": "T",
            "JFNK_PC_RCOND_MIN": "1.0D-11",
            "JFNK_PC_ITRY_CAP": "5",
            "JFNK_PC_PAR_FACTOR": "T",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "JFNK preconditioner-audit keys parse and land",
        "RESULT_OK" in p.stdout
        and v.get("JFNK_PC_SIGN_DIAG") == "T"
        and v.get("JFNK_PTC_SIGNED") == "T"
        and v.get("JFNK_REG_ZERO_COL") == "T"
        and v.get("JFNK_ROW_TINY_EQUIL") == "T"
        and v.get("JFNK_PC_RCOND_GATE") == "T"
        and abs(
            float(v.get("JFNK_PC_RCOND_MIN", "nan").replace("D", "E"))
            - 1.0e-11
        )
        < 1e-18
        and v.get("JFNK_PC_ITRY_CAP") == "5"
        and v.get("JFNK_PC_PAR_FACTOR") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    rep.check(
        "JFNK preconditioner-audit keys sync to solver module",
        v.get("jfnk_pc_signed") == "T"
        and v.get("jfnk_pc_reg_zerocol") == "T"
        and v.get("jfnk_pc_tiny_equil") == "T"
        and v.get("jfnk_rcond_gate") == "T"
        and abs(
            float(v.get("jfnk_rcond_min", "nan").replace("D", "E"))
            - 1.0e-11
        )
        < 1e-18
        and v.get("jfnk_itry_cap") == "5",
    )

    # BA_PROBE_LAM > 0 without the probe prerequisites is a dead key:
    # check_param_consistency must warn (not abort) that the probe can
    # never fire. Template carries DO_BA_RES_ACC=F, BA_DAMP_CAP=0.
    d = write_vadat(WORKDIR / "vadat_probe_dead", {"BA_PROBE_LAM": "3"})
    p = run_vadat(exe, d)
    rep.check(
        "BA_PROBE_LAM dead-key warns but parses",
        "RESULT_OK" in p.stdout and "cannot fire" in p.stdout,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Fully armed probe config: no dead-key warning.
    d = write_vadat(
        WORKDIR / "vadat_probe_armed",
        {"BA_PROBE_LAM": "3", "DO_BA_RES_ACC": "T", "BA_DAMP_CAP": "5.0D0"},
    )
    p = run_vadat(exe, d)
    rep.check(
        "BA_PROBE_LAM armed config: no dead-key warning",
        "RESULT_OK" in p.stdout and "cannot fire" not in p.stdout,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Coupled-SOB fallback keys parse and land; the tolerance
    # accepts an explicit value and keeps its 1D-5 default otherwise.
    d = write_vadat(
        WORKDIR / "vadat_cpl_sob",
        {
            "JFNK_COUPLED": "T",
            "JFNK_COUPLED_SOB": "T",
            "JFNK_CPL_SOB_MAX_EVALS": "40",
            "JFNK_CPL_SOB_EACH": "T",
            "JFNK_CPL_SOB_TOL": "1.0D-4",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "JFNK coupled-SOB keys parse and land",
        "RESULT_OK" in p.stdout
        and v.get("JFNK_COUPLED") == "T"
        and v.get("JFNK_COUPLED_SOB") == "T"
        and v.get("JFNK_CPL_SOB_MAX_EVALS") == "40"
        and v.get("JFNK_CPL_SOB_EACH") == "T"
        and abs(
            float(v.get("JFNK_CPL_SOB_TOL", "nan").replace("D", "E"))
            - 1.0e-4
        )
        < 1e-18,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    d = write_vadat(
        WORKDIR / "vadat_cpl_sob_default",
        {"JFNK_COUPLED": "T", "JFNK_COUPLED_SOB": "T"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "JFNK_CPL_SOB_TOL defaults to 1D-5",
        "RESULT_OK" in p.stdout
        and abs(
            float(v.get("JFNK_CPL_SOB_TOL", "nan").replace("D", "E"))
            - 1.0e-5
        )
        < 1e-18,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # MOM_H_IMPL / MOM_ABS_FLR opt-in keys parse and land.
    d = write_vadat(
        WORKDIR / "vadat_mom_himpl",
        {"MOM_H_IMPL": "T", "MOM_ABS_FLR": "1.0D-3"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_H_IMPL/MOM_ABS_FLR keys parse and land",
        "RESULT_OK" in p.stdout
        and v.get("MOM_H_IMPL") == "T"
        and abs(float(v.get("MOM_ABS_FLR", "nan").replace("D", "E")) - 1.0e-3)
        < 1e-12,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # MOM_NUSOLV opt-in key parses and lands on both stores: the
    # CONTROL_VARIABLE_MOD slot and the solver module copy (via
    # SET_MOM_NUSOLV). Default absent-key read must stay F.
    d = write_vadat(
        WORKDIR / "vadat_mom_nusolv",
        {"MOM_NUSOLV": "T"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_NUSOLV=T parses, lands, and reaches the solver module",
        "RESULT_OK" in p.stdout
        and v.get("MOM_NUSOLV") == "T"
        and v.get("MOM_NUSOLV_SLV") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_mom_nusolv_def",
        {"MOM_NUSOLV": None},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_NUSOLV absent key defaults F on both stores",
        "RESULT_OK" in p.stdout
        and v.get("MOM_NUSOLV") == "F"
        and v.get("MOM_NUSOLV_SLV") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # MOM_BLKGMRES opt-in key parses and lands on both stores. It is
    # independent of MOM_NUSOLV; solver precedence when both are set is
    # pinned by the moment-solver unit batteries rather than the parser.
    d = write_vadat(
        WORKDIR / "vadat_mom_blkgmres",
        {"MOM_BLKGMRES": "T"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_BLKGMRES=T parses, lands, and reaches the solver module",
        "RESULT_OK" in p.stdout
        and v.get("MOM_BLKGMRES") == "T"
        and v.get("MOM_BLKGMRES_SLV") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_mom_blkgmres_def",
        {"MOM_BLKGMRES": None},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_BLKGMRES absent key defaults F on both stores",
        "RESULT_OK" in p.stdout
        and v.get("MOM_BLKGMRES") == "F"
        and v.get("MOM_BLKGMRES_SLV") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # MOM_AUG_RES opt-in key parses and lands on both stores.
    d = write_vadat(
        WORKDIR / "vadat_mom_augres",
        {"MOM_AUG_RES": "T"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_AUG_RES=T parses, lands, and reaches the solver module",
        "RESULT_OK" in p.stdout
        and v.get("MOM_AUG_RES") == "T"
        and v.get("MOM_AUG_RES_SLV") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_mom_augres_def",
        {"MOM_AUG_RES": None},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_AUG_RES absent key defaults F on both stores",
        "RESULT_OK" in p.stdout
        and v.get("MOM_AUG_RES") == "F"
        and v.get("MOM_AUG_RES_SLV") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # MOM_FAC_RLX opt-in key parses and lands.
    d = write_vadat(
        WORKDIR / "vadat_mom_facrlx",
        {"MOM_FAC_RLX": "5.0D-1"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_FAC_RLX key parses and lands",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("MOM_FAC_RLX", "nan").replace("D", "E")) - 0.5)
        < 1e-12,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # MOM_TRIAL_LAM opt-in key parses and lands.
    d = write_vadat(
        WORKDIR / "vadat_mom_triallam",
        {"MOM_TRIAL_LAM": "1.0D3"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "MOM_TRIAL_LAM key parses and lands",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("MOM_TRIAL_LAM", "nan").replace("D", "E")) - 1.0e3)
        < 1e-9,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # FG_TRIAL_CHURN opt-in key parses and lands.
    d = write_vadat(
        WORKDIR / "vadat_fg_trialchurn",
        {"FG_TRIAL_CHURN": "3.0D0"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "FG_TRIAL_CHURN key parses and lands",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("FG_TRIAL_CHURN", "nan").replace("D", "E")) - 3.0)
        < 1e-12,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Freeze/precondition and bulk-floor keys parse and land.  The
    # template is non-KNOP, so no auto-sets disturb the explicit
    # values; KN_RAY_BULK_TOL echoes the solver module variable.
    d = write_vadat(
        WORKDIR / "vadat_gates",
        {
            "FG_TRIAL_CHURN_MIN": "5",
            "GS_PRECOND": "T",
            "GS_PRECOND_MAX": "2.0D3",
            "GS_PRECOND_LIM": "42",
            "GS_FREEZE_LIM": "120",
            "GS_REL_NOPROG_LIM": "7",
            "KN_RAY_BULK_TOL": "6.0D-2",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "GS_PRECOND/GS_PRECOND_MAX/GS_PRECOND_LIM parse and land",
        "RESULT_OK" in p.stdout
        and v.get("GS_PRECOND") == "T"
        and abs(
            float(v.get("GS_PRECOND_MAX", "nan").replace("D", "E"))
            - 2000.0
        )
        < 1e-6
        and v.get("GS_PRECOND_LIM") == "42",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    rep.check(
        "GS_FREEZE_LIM/GS_REL_NOPROG_LIM parse and land",
        "RESULT_OK" in p.stdout
        and v.get("GS_FREEZE_LIM") == "120"
        and v.get("GS_REL_NOPROG_LIM") == "7",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    rep.check(
        "KN_RAY_BULK_TOL parses and lands on the solver",
        "RESULT_OK" in p.stdout
        and abs(
            float(v.get("KN_RAY_BULK_TOL", "nan").replace("D", "E"))
            - 0.06
        )
        < 1e-12,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    rep.check(
        "FG_TRIAL_CHURN_MIN parses and lands",
        "RESULT_OK" in p.stdout
        and v.get("FG_TRIAL_CHURN_MIN") == "5",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # POP_RUNAWAY_DEM/TOPN (Item-1 runaway census) parse and land;
    # absent-key defaults are 1.0E3 percent / 10 channels.
    d = write_vadat(WORKDIR / "vadat_runaway_def", {})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "POP_RUNAWAY defaults parse and land",
        "RESULT_OK" in p.stdout
        and abs(
            float(v.get("POP_RUNAWAY_DEM", "nan").replace("D", "E"))
            - 1000.0
        )
        < 1e-6
        and v.get("POP_RUNAWAY_TOPN") == "10",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_runaway",
        {"POP_RUNAWAY_DEM": "5.0D4", "POP_RUNAWAY_TOPN": "25"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "POP_RUNAWAY_DEM/TOPN parse and land",
        "RESULT_OK" in p.stdout
        and abs(
            float(v.get("POP_RUNAWAY_DEM", "nan").replace("D", "E"))
            - 50000.0
        )
        < 1e-3
        and v.get("POP_RUNAWAY_TOPN") == "25",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # RLOC/DRLOC opt-in keys parse and land.
    d = write_vadat(
        WORKDIR / "vadat_rloc",
        {
            "INC_SHOCK_POWER": "T",
            "RLOC_SHOCK_POWER": "2.5D5",
            "DRLOC_SHOCK_POWER": "5.0D4",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "RLOC_SHOCK_POWER/DRLOC_SHOCK_POWER keys parse and land",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("RLOC_SHOCK_POWER", "nan").replace("D", "E")) - 2.5e5)
        < 1e-9
        and abs(float(v.get("DRLOC_SHOCK_POWER", "nan").replace("D", "E")) - 5.0e4)
        < 1e-9,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # ALLOW_SIGMA_UNDEF opt-in diagnostic key parses and lands.
    d = write_vadat(
        WORKDIR / "vadat_allow_undef",
        {"ALLOW_SIGMA_UNDEF": "T"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "ALLOW_SIGMA_UNDEF=T parses and lands",
        "RESULT_OK" in p.stdout and v.get("ALLOW_SIGMA_UNDEF") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # DO_BA_RES_REUSE opt-in keys parse and land.
    d = write_vadat(
        WORKDIR / "vadat_reuse",
        {
            "DO_BA_RES_REUSE": "T",
            "BA_REUSE_TOL": "8.0D-1",
            "BA_REUSE_NSTALL": "3",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "DO_BA_RES_REUSE keys parse and land",
        "RESULT_OK" in p.stdout
        and v.get("DO_BA_RES_REUSE") == "T"
        and abs(float(v.get("BA_REUSE_TOL", "nan").replace("D", "E")) - 0.8)
        < 1e-12
        and v.get("BA_REUSE_NSTALL") == "3",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # DO_BA_RES_REUSE=T without DO_BA_RES_ACC warns (inert, not fatal).
    d = write_vadat(
        WORKDIR / "vadat_reuse_noacc",
        {"DO_BA_RES_REUSE": "T", "DO_BA_RES_ACC": "F"},
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "DO_BA_RES_REUSE without resacc warns but parses",
        "RESULT_OK" in p.stdout
        and "DO_BA_RES_REUSE=T has no effect" in p.stdout,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Defaults: reuse off, tol 0.9, nstall 2.
    d = write_vadat(WORKDIR / "vadat_reuse_def", {})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "BA_RES_REUSE defaults (F / 0.9 / 2)",
        "RESULT_OK" in p.stdout
        and v.get("DO_BA_RES_REUSE") == "F"
        and abs(float(v.get("BA_REUSE_TOL", "nan").replace("D", "E")) - 0.9)
        < 1e-12
        and v.get("BA_REUSE_NSTALL") == "2",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # NG_ABSTAIN absent key under SOB: the auto-set must survive the
    # read site (the template carries an explicit T; None deletes it).
    d = write_vadat(WORKDIR / "vadat_ng_abstain", {"NG_ABSTAIN": None})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB absent-key: NG_ABSTAIN auto-set survives the read",
        "RESULT_OK" in p.stdout
        and "SOB auto-set: NG_ABSTAIN=T" in p.stdout
        and v.get("NG_ABSTAIN") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Explicit NG_ABSTAIN=F is respected under SOB.
    d = write_vadat(WORKDIR / "vadat_ng_abstain_off", {"NG_ABSTAIN": "F"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB explicit NG_ABSTAIN=F respected",
        "RESULT_OK" in p.stdout
        and v.get("NG_ABSTAIN") == "F"
        and "SOB auto-set: NG_ABSTAIN" not in p.stdout,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # POP_MASK_FLOOR absent key under SOB: the 05-Dec-2026 auto-set
    # resolves it to the demand floor BA_DEM_PFLOOR (the template
    # carries no POP_MASK_* keys and BA_DEM_PFLOOR=1.0D-30).
    d = write_vadat(WORKDIR / "vadat_popmask_def", {})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB absent-key: POP_MASK_FLOOR follows BA_DEM_PFLOOR",
        "RESULT_OK" in p.stdout
        and "Trace auto-set: POP_MASK_FLOOR=" in p.stdout
        and abs(float(v.get("POP_MASK_FLOOR", "nan").replace("D", "E")) - 1e-30)
        < 1e-40
        and abs(float(v.get("BA_DEM_PFLOOR", "nan").replace("D", "E")) - 1e-30)
        < 1e-40,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Explicit POP_MASK_FLOOR=0 is respected (the mask stays off).
    d = write_vadat(WORKDIR / "vadat_popmask_off", {"POP_MASK_FLOOR": "0.0D0"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB explicit POP_MASK_FLOOR=0 respected",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("POP_MASK_FLOOR", "nan").replace("D", "E"))) < 1e-40
        and "Trace auto-set: POP_MASK_FLOOR" not in p.stdout,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # An explicit BA_DEM_PFLOOR moves the auto-set floor with it.
    d = write_vadat(WORKDIR / "vadat_popmask_follow", {"BA_DEM_PFLOOR": "1.0D-40"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "SOB absent-key: POP_MASK_FLOOR follows explicit BA_DEM_PFLOOR",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("POP_MASK_FLOOR", "nan").replace("D", "E")) - 1e-40)
        < 1e-50,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # The same auto-set arms on the KNOP route (the Item-2 machinery
    # was built for the KNOP stall); an absent key resolves the same
    # way there.
    d = write_vadat(
        WORKDIR / "vadat_popmask_knop",
        {
            "DO_NONMONO_SOB": "F",
            "DO_NONMONO_KNOP": "T",
            "GLOBAL_LINE": "BLANK",
            "DO_JFNK": "F",
        },
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "KNOP absent-key: POP_MASK_FLOOR follows BA_DEM_PFLOOR",
        "RESULT_OK" in p.stdout
        and "Trace auto-set: POP_MASK_FLOOR=" in p.stdout
        and abs(float(v.get("POP_MASK_FLOOR", "nan").replace("D", "E")) - 1e-30)
        < 1e-40,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # NG_SHADOW_DIAG: module-initialized F, no auto-set, so an
    # absent key stays off; explicit T opts in.
    d = write_vadat(WORKDIR / "vadat_ng_shadow_def", {})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "NG_SHADOW_DIAG absent-key default F",
        "RESULT_OK" in p.stdout and v.get("NG_SHADOW_DIAG") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(WORKDIR / "vadat_ng_shadow_on", {"NG_SHADOW_DIAG": "T"})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "NG_SHADOW_DIAG explicit T parsed",
        "RESULT_OK" in p.stdout and v.get("NG_SHADOW_DIAG") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # RLOC defaults to zero so the legacy V-space path stays live.
    d = write_vadat(WORKDIR / "vadat_rloc_def", {})
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "RLOC_SHOCK_POWER defaults to 0 (V-space deposition)",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("RLOC_SHOCK_POWER", "nan").replace("D", "E")))
        < 1e-30,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # SOL_METH=TRI with NUM_BNDS<3: the parser must loudly downgrade
    # to DIAG (rd_control_variables.f:2951-2957), not run TRI on a
    # one-band Jacobian.  NUM_BNDS=30 baseline: TRI parses as TRI.
    d = write_vadat(WORKDIR / "vadat_sol_tri_nb1", {"SOL_METH": "TRI"})
    import subprocess

    p_lo = subprocess.run(
        [str(exe), "1"], cwd=d, capture_output=True, text=True, timeout=60
    )
    p_hi = subprocess.run(
        [str(exe), "30"], cwd=d, capture_output=True, text=True, timeout=60
    )
    v_lo, v_hi = parse(p_lo.stdout), parse(p_hi.stdout)
    rep.check(
        "SOL_METH=TRI + NUM_BNDS<3 loudly downgrades to DIAG",
        "RESULT_OK" in p_lo.stdout
        and "NUM_BNDS of at least 3" in p_lo.stdout
        and v_lo.get("METH_SOL") == "DIAG",
        p_lo.stdout[-400:] if "RESULT_OK" not in p_lo.stdout else "",
    )
    rep.check(
        "SOL_METH=TRI + NUM_BNDS=30 keeps TRI",
        "RESULT_OK" in p_hi.stdout
        and "NUM_BNDS of at least 3" not in p_hi.stdout
        and v_hi.get("METH_SOL") == "TRI",
        p_hi.stdout[-400:] if "RESULT_OK" not in p_hi.stdout else "",
    )

    # WP-1 (26-Nov-2026): default flips and tolerance-ladder
    # invariants. On a KNOP deck the absent-key defaults must land
    # KN_RAY_ORDERED=F, KN_NI1_FULL=T, KN_RAY_BULK_TOL=0.
    knop_base = {
        "DO_NONMONO_SOB": "F",
        "DO_NONMONO_KNOP": "T",
        "GLOBAL_LINE": "BLANK",
        "LAM_SET": "F",
    }
    d = write_vadat(WORKDIR / "vadat_wp1_def", dict(knop_base))
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-1 KNOP defaults: ORDERED=F, NI1_FULL=T, BULK_TOL=0",
        "RESULT_OK" in p.stdout
        and v.get("KN_RAY_ORDERED") == "F"
        and v.get("KN_NI1_FULL") == "T"
        and abs(float(v.get("KN_RAY_BULK_TOL", "nan").replace("D", "E")))
        < 1e-30,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    rep.check(
        "WP-1 GS_MATURE_TOL defaults to the 5.0E-2 gate on both stores",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("GS_MATURE_TOL_V", "nan").replace("D", "E")) - 0.05)
        < 1e-15
        and abs(float(v.get("GS_MATURE_TOL", "nan").replace("D", "E")) - 0.05)
        < 1e-15,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # GS_MATURE_TOL is read-only: any non-default value aborts.
    d = write_vadat(
        WORKDIR / "vadat_wp1_gsmove", {"GS_MATURE_TOL": "1.0D-1"}
    )
    p = run_vadat(exe, d)
    rep.check(
        "WP-1 non-default GS_MATURE_TOL aborts (read-only)",
        "RESULT_OK" not in p.stdout and "read-only" in p.stdout,
        p.stdout[-300:],
    )

    # I1: KN_RAY_BULK_TOL at or above the gate aborts on KNOP.
    d = write_vadat(
        WORKDIR / "vadat_wp1_i1",
        dict(knop_base, **{"KN_RAY_BULK_TOL": "6.0D-2"}),
    )
    p = run_vadat(exe, d)
    rep.check(
        "WP-1 I1: KN_RAY_BULK_TOL >= GS_MATURE_TOL aborts on KNOP",
        "RESULT_OK" not in p.stdout and "Invariant I1" in p.stdout,
        p.stdout[-300:],
    )

    # I1 on the other FG-census route (DO_SOB_FG_KNOP).
    d = write_vadat(
        WORKDIR / "vadat_wp1_i1_sobfg",
        {
            "DO_SOB_FG_KNOP": "T",
            "KN_RAY_BULK_TOL": "6.0D-2",
            "DO_JFNK": "F",
        },
    )
    p = run_vadat(exe, d)
    rep.check(
        "WP-1 I1: bulk floor >= gate aborts on DO_SOB_FG_KNOP too",
        "RESULT_OK" not in p.stdout and "Invariant I1" in p.stdout,
        p.stdout[-300:],
    )

    # I2: KN_RAY_TOL must be at least 10x tighter than the gate.
    d = write_vadat(
        WORKDIR / "vadat_wp1_i2",
        dict(knop_base, **{"KN_RAY_TOL": "1.0D-2"}),
    )
    p = run_vadat(exe, d)
    rep.check(
        "WP-1 I2: KN_RAY_TOL > 0.1*GS_MATURE_TOL aborts on KNOP",
        "RESULT_OK" not in p.stdout and "Invariant I2" in p.stdout,
        p.stdout[-300:],
    )
    d = write_vadat(
        WORKDIR / "vadat_wp1_i2_ok",
        dict(knop_base, **{"KN_RAY_TOL": "3.0D-3"}),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-1 I2: KN_RAY_TOL below the bound parses",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("KN_RAY_TOL", "nan").replace("D", "E")) - 3.0e-3)
        < 1e-15,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # I3: an explicitly-set FG_COMMIT_NC equal to the gate aborts;
    # the absent-key legacy equality stays exempt until WP-4.
    d = write_vadat(
        WORKDIR / "vadat_wp1_i3",
        dict(knop_base, **{"FG_COMMIT_NC": "5.0D-2"}),
    )
    p = run_vadat(exe, d)
    rep.check(
        "WP-1 I3: explicit FG_COMMIT_NC == GS_MATURE_TOL aborts",
        "RESULT_OK" not in p.stdout and "Invariant I3" in p.stdout,
        p.stdout[-300:],
    )
    d = write_vadat(
        WORKDIR / "vadat_wp1_i3_ok",
        dict(knop_base, **{"FG_COMMIT_NC": "4.0D-2"}),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-1 I3: FG_COMMIT_NC below the gate parses",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("FG_COMMIT_NC", "nan").replace("D", "E")) - 0.04)
        < 1e-15,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # WP-2 (26-Nov-2026): order-mode key and fresh census. Absent
    # KN_RAY_ORDER_MODE resolves from KN_RAY_ORDERED -- default F
    # gives mode 1 (alternating). KN_FRESH_DIAG defaults F.
    d = write_vadat(WORKDIR / "vadat_wp2_def", dict(knop_base))
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-2 defaults: ORDER_MODE resolves to 1, FRESH_DIAG=F",
        "RESULT_OK" in p.stdout
        and v.get("KN_RAY_ORDER_MODE") == "1"
        and v.get("KN_FRESH_DIAG") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # An explicit mode wins over the resolved sentinel.
    d = write_vadat(
        WORKDIR / "vadat_wp2_m2",
        dict(knop_base, **{"KN_RAY_ORDER_MODE": "2"}),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-2 KN_RAY_ORDER_MODE=2 parses and lands",
        "RESULT_OK" in p.stdout and v.get("KN_RAY_ORDER_MODE") == "2",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Mode 3 is reserved until the SCC ordering lands.
    d = write_vadat(
        WORKDIR / "vadat_wp2_m3",
        dict(knop_base, **{"KN_RAY_ORDER_MODE": "3"}),
    )
    p = run_vadat(exe, d)
    rep.check(
        "WP-2 KN_RAY_ORDER_MODE=3 aborts (reserved)",
        "RESULT_OK" not in p.stdout and "reserved" in p.stdout,
        p.stdout[-300:],
    )

    # Out-of-range values abort.
    d = write_vadat(
        WORKDIR / "vadat_wp2_m9",
        dict(knop_base, **{"KN_RAY_ORDER_MODE": "9"}),
    )
    p = run_vadat(exe, d)
    rep.check(
        "WP-2 KN_RAY_ORDER_MODE=9 aborts (out of range)",
        "RESULT_OK" not in p.stdout and "KN_RAY_ORDER_MODE" in p.stdout,
        p.stdout[-300:],
    )

    # KN_FRESH_DIAG arms and lands.
    d = write_vadat(
        WORKDIR / "vadat_wp2_fresh",
        dict(knop_base, **{"KN_FRESH_DIAG": "T"}),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-2 KN_FRESH_DIAG=T parses and lands",
        "RESULT_OK" in p.stdout and v.get("KN_FRESH_DIAG") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # Explicit MODE + explicit ORDERED that disagree: the mode
    # wins and a warning prints, no stop.
    d = write_vadat(
        WORKDIR / "vadat_wp2_conf",
        dict(
            knop_base,
            **{"KN_RAY_ORDERED": "T", "KN_RAY_ORDER_MODE": "2"},
        ),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-2 ORDER_MODE overrides explicit ORDERED with a warning",
        "RESULT_OK" in p.stdout
        and "Warning" in p.stdout
        and v.get("KN_RAY_ORDER_MODE") == "2",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # -- WP-3 --------------------------------------------------
    # KN_GATE_COMMIT_RES defaults T: the gate reads the committed
    # state unless a deck explicitly disarms the verify.
    d = write_vadat(WORKDIR / "vadat_wp3_abs", knop_base)
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-3 KN_GATE_COMMIT_RES absent defaults T",
        "RESULT_OK" in p.stdout and v.get("KN_GATE_COMMIT_RES") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_wp3_off",
        dict(knop_base, **{"KN_GATE_COMMIT_RES": "F"}),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-3 KN_GATE_COMMIT_RES=F parses and lands",
        "RESULT_OK" in p.stdout and v.get("KN_GATE_COMMIT_RES") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # -- WP-4 --------------------------------------------------
    # KN_STORE_LS defaults T: non-certified commits backtrack the
    # store step on the committed residual unless a deck restores
    # the fixed FG_COMMIT_NC cap.
    d = write_vadat(WORKDIR / "vadat_wp4_abs", knop_base)
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-4 KN_STORE_LS absent defaults T",
        "RESULT_OK" in p.stdout and v.get("KN_STORE_LS") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_wp4_off",
        dict(knop_base, **{"KN_STORE_LS": "F"}),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-4 KN_STORE_LS=F parses and lands",
        "RESULT_OK" in p.stdout and v.get("KN_STORE_LS") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # -- WP-5 --------------------------------------------------
    # KN_OMEGA_SGN defaults F: the signed-Aitken store relaxation is
    # off unless a deck explicitly arms it, keeping the V2 pool
    # estimator as the adaptive-relax default. FG_OSGN_FLG echoes
    # the module-side flag the setter pushed.
    d = write_vadat(WORKDIR / "vadat_wp5_abs", knop_base)
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-5 KN_OMEGA_SGN absent defaults F",
        "RESULT_OK" in p.stdout
        and v.get("KN_OMEGA_SGN") == "F"
        and v.get("FG_OSGN_FLG") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    rep.check(
        "WP-5 KN_OSGN clamps default to 5.0E-2, 2.0",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("KN_OSGN_MIN", "nan").replace("D", "E")) - 0.05)
        < 1.0e-8
        and abs(float(v.get("KN_OSGN_MAX", "nan").replace("D", "E")) - 2.0)
        < 1.0e-8,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_wp5_on",
        dict(knop_base, **{"KN_OMEGA_SGN": "T"}),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-5 KN_OMEGA_SGN=T parses and lands on the module",
        "RESULT_OK" in p.stdout
        and v.get("KN_OMEGA_SGN") == "T"
        and v.get("FG_OSGN_FLG") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_wp5_lim",
        dict(
            knop_base,
            **{"KN_OSGN_MIN": "2.0D-1", "KN_OSGN_MAX": "1.5D0"},
        ),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-5 explicit KN_OSGN clamps land",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("KN_OSGN_MIN", "nan").replace("D", "E")) - 0.2)
        < 1.0e-8
        and abs(float(v.get("KN_OSGN_MAX", "nan").replace("D", "E")) - 1.5)
        < 1.0e-8,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    # A misordered deck clamps MAX up to MIN rather than stopping.
    d = write_vadat(
        WORKDIR / "vadat_wp5_inv",
        dict(
            knop_base,
            **{"KN_OSGN_MIN": "3.0D0", "KN_OSGN_MAX": "1.0D0"},
        ),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-5 inverted clamps coalesce at MIN",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("KN_OSGN_MAX", "nan").replace("D", "E")) - 3.0)
        < 1.0e-8,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # KN_FORCING_TOL defaults F (WP-6): the Eisenstat-Walker
    # forcing term on the refresh tolerance stays opt-in; the
    # knobs default to the published E-W values and the I2 cap
    # stages 0.1*GS_MATURE_TOL (default 5E-3). FG_FRC_FLG echoes
    # the flag where it actually lands (the FG module var).
    rep.check(
        "WP-6 KN_FORCING_TOL absent defaults F",
        "RESULT_OK" in p.stdout
        and v.get("KN_FORCING_TOL") == "F"
        and v.get("FG_FRC_FLG") == "F",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    rep.check(
        "WP-6 forcing knobs default to E-W values",
        abs(float(v.get("KN_FRC_GAM", "nan").replace("D", "E")) - 0.9)
        < 1.0e-8
        and abs(float(v.get("KN_FRC_ALP", "nan").replace("D", "E")) - 2.0)
        < 1.0e-8
        and abs(float(v.get("KN_FRC_TMIN", "nan").replace("D", "E")) - 1.0e-4)
        < 1.0e-12
        and abs(float(v.get("KN_FRC_TMAX", "nan").replace("D", "E")) - 1.0e-2)
        < 1.0e-10,
    )
    rep.check(
        "WP-6 I2 cap stages 0.1*GS_MATURE_TOL",
        abs(float(v.get("KN_FRC_CAP", "nan").replace("D", "E")) - 5.0e-3)
        < 1.0e-10,
    )
    d = write_vadat(
        WORKDIR / "vadat_wp6_arm",
        dict(knop_base, **{"KN_FORCING_TOL": "T"}),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-6 KN_FORCING_TOL=T parses and lands on the module",
        "RESULT_OK" in p.stdout
        and v.get("KN_FORCING_TOL") == "T"
        and v.get("FG_FRC_FLG") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )
    d = write_vadat(
        WORKDIR / "vadat_wp6_knob",
        dict(
            knop_base,
            **{"KN_FRC_GAM": "8.0D-1", "KN_FRC_TMAX": "5.0D-3"},
        ),
    )
    p = run_vadat(exe, d)
    v = parse(p.stdout)
    rep.check(
        "WP-6 explicit knobs land; cap holds at the I2 default",
        "RESULT_OK" in p.stdout
        and abs(float(v.get("KN_FRC_GAM", "nan").replace("D", "E")) - 0.8)
        < 1.0e-8
        and abs(float(v.get("KN_FRC_TMAX", "nan").replace("D", "E")) - 5.0e-3)
        < 1.0e-10
        and abs(float(v.get("KN_FRC_CAP", "nan").replace("D", "E")) - 5.0e-3)
        < 1.0e-10,
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # WP-7c flags default F; both parse and land on CVM.
    p = run_vadat(
        exe, write_vadat(WORKDIR / "vadat_wp7_def", dict(knop_base))
    )
    v = parse(p.stdout)
    rep.check(
        "WP-7c BA_SYM_PIN/BA_NC_MAXPOP absent default F",
        "RESULT_OK" in p.stdout
        and v.get("BA_SYM_PIN") == "F"
        and v.get("BA_NC_MAXPOP") == "F",
    )
    p = run_vadat(
        exe,
        write_vadat(
            WORKDIR / "vadat_wp7_arm",
            dict(knop_base, **{"BA_SYM_PIN": "T", "BA_NC_MAXPOP": "T"}),
        ),
    )
    v = parse(p.stdout)
    rep.check(
        "WP-7c BA_SYM_PIN=T and BA_NC_MAXPOP=T land on the module",
        "RESULT_OK" in p.stdout
        and v.get("BA_SYM_PIN") == "T"
        and v.get("BA_NC_MAXPOP") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # WP-9 release trust seed defaults off; parses and lands on CVM.
    p = run_vadat(
        exe, write_vadat(WORKDIR / "vadat_wp9_def", dict(knop_base))
    )
    v = parse(p.stdout)
    rep.check(
        "WP-9 BA_REL_TRUST absent default F",
        "RESULT_OK" in p.stdout and v.get("BA_REL_TRUST") == "F",
    )
    p = run_vadat(
        exe,
        write_vadat(
            WORKDIR / "vadat_wp9_arm",
            dict(knop_base, **{"BA_REL_TRUST": "T"}),
        ),
    )
    v = parse(p.stdout)
    rep.check(
        "WP-9 BA_REL_TRUST=T lands on the module",
        "RESULT_OK" in p.stdout and v.get("BA_REL_TRUST") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    # KN_GATE_CLAMPS (review follow-up C6) defaults F: the
    # sweep-side clamp census stays a printed diagnostic, not a
    # maturity-gate input, unless a deck explicitly arms the veto.
    p = run_vadat(
        exe, write_vadat(WORKDIR / "vadat_gcl_def", dict(knop_base))
    )
    v = parse(p.stdout)
    rep.check(
        "KN_GATE_CLAMPS absent default F",
        "RESULT_OK" in p.stdout and v.get("KN_GATE_CLAMPS") == "F",
    )
    p = run_vadat(
        exe,
        write_vadat(
            WORKDIR / "vadat_gcl_arm",
            dict(knop_base, **{"KN_GATE_CLAMPS": "T"}),
        ),
    )
    v = parse(p.stdout)
    rep.check(
        "KN_GATE_CLAMPS=T lands on the module",
        "RESULT_OK" in p.stdout and v.get("KN_GATE_CLAMPS") == "T",
        p.stdout[-300:] if "RESULT_OK" not in p.stdout else "",
    )

    return rep.summary()


if __name__ == "__main__":
    sys.exit(main())
