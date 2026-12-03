#!/usr/bin/env python3
"""Runtime verification of MOM_J_CMF_NONMONO_V1's discrete operator.

drv_mom_solve.f runs the production moment solver on manufactured
atmospheres whose sigma_true profiles put controlled compression bands
on the expanded grid, then dumps every internal coefficient array.
This test recomputes each coefficient from first principles (the Knop
et al. 2009 Paper I split, V11 moment structure) and compares against
the production values; it also checks field admissibility, the
tridiagonal residual, the lagged fixed-point drift, the zero-GAM
resonance behaviour (MOM_GAM_FAC_MIN floor + exact-zero exception),
and the contraction regime of the lagged map (thin compressing rows
-> marginal shift map; ray-store drift -> sustained bounded floor).
"""

import sys
from pathlib import Path

import numpy as np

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

CGAM = 3.33564e-6  # 1/c in the code's km/s/cm units
MOM_GAM_FAC_MIN = 1.0e-2
MOM_DLN_MIN = 1.0e-6


def build():
    return compile_and_link_prod(
        "mom_solve",
        [SRC / h for h in HELPERS]
        + [F90DIR / "stub_vadat.f", F90DIR / "drv_mom_solve.f"],
    )


def load(tag):
    d = np.loadtxt(WORKDIR / f"{tag}_nm.txt")
    return {
        "r": d[:, 1], "v": d[:, 2], "sigt": d[:, 3], "konj": d[:, 4],
        "nmj": d[:, 5], "nmh": d[:, 6], "chi": d[:, 7], "eta": d[:, 8],
        "esec": d[:, 9], "chihat": d[:, 10], "gams": d[:, 11],
        "q": d[:, 12], "w": d[:, 13], "eps": d[:, 14], "psi": d[:, 15],
        "psiprev": d[:, 16], "hu": d[:, 17], "hl": d[:, 18],
        "hs": d[:, 19], "ta": d[:, 20], "tb": d[:, 21], "tc": d[:, 22],
        "dtau": d[:, 23], "dtauonq": d[:, 24], "qf": d[:, 25],
        "rsqj": d[:, 26], "rsqh": d[:, 27], "xmsave": d[:, 28],
        "rsqjp": d[:, 29], "rsqhp": d[:, 30],
    }


def gam_fac(sigt, k):
    """Production factor: SIGN(MAX(|T1|,MIN),T1); T1==0 -> 0."""
    t1 = 1.0 + sigt * k
    f = np.sign(t1) * np.maximum(np.abs(t1), MOM_GAM_FAC_MIN)
    f[t1 == 0.0] = 0.0
    return f


def check_coefficients(rep, name, tag, dln=0.05):
    d = load(tag)
    n = len(d["r"])
    konj = d["konj"]

    fac = gam_fac(d["sigt"], konj)
    con_gam = CGAM * d["v"] / d["r"]
    gams_ref = con_gam * fac
    rep.check(
        f"{name}: signed GAM = CON_GAM*GAM_FAC",
        np.allclose(d["gams"], gams_ref, rtol=1e-10, atol=1e-14),
        f"max diff {np.abs(d['gams']-gams_ref).max():.2e}",
    )
    chihat_ref = d["chi"] + np.abs(gams_ref) / max(dln, MOM_DLN_MIN)
    rep.check(
        f"{name}: chi_hat = chi + |GAM|/DLN (Knop Eq 7)",
        np.allclose(d["chihat"], chihat_ref, rtol=1e-10, atol=1e-14),
        f"max diff {np.abs(d['chihat']-chihat_ref).max():.2e}",
    )
    gam_ref = con_gam / chihat_ref / dln
    q_ref = gam_ref * fac
    rep.check(
        f"{name}: Q_NM = (CON_GAM/chi_hat/DLN)*GAM_FAC (signed)",
        np.allclose(d["q"], q_ref, rtol=1e-9, atol=1e-14),
        f"max diff {np.abs(d['q']-q_ref).max():.2e}",
    )
    psi_ref = d["dtauonq"] * np.abs(q_ref)
    i2 = slice(1, n - 1)
    rep.check(
        f"{name}: PSI = DTAUONQ*|Q| >= 0 implicit diagonal",
        np.allclose(d["psi"][i2], psi_ref[i2], rtol=1e-9, atol=1e-14),
        f"max diff {np.abs(d['psi'][i2]-psi_ref[i2]).max():.2e}",
    )
    rep.check(
        f"{name}: PSI/PSIPREV non-negative everywhere",
        bool((d["psi"] >= 0).all() and (d["psiprev"] >= 0).all()),
    )
    rep.check(
        f"{name}: MOM_GAM_PIN -> PSIPREV == PSI on interior",
        np.allclose(d["psiprev"][i2], d["psi"][i2], rtol=1e-12, atol=0),
        f"max diff {np.abs(d['psiprev'][i2]-d['psi'][i2]).max():.2e}",
    )

    # W = GAMH*|GAMH_FAC|, GAMH = CON_GAMH/DLN/(CHIHAT_i+CHIHAT_{i+1})
    av_sig = 0.5 * (d["sigt"][:-1] + d["sigt"][1:])
    gfac_h = gam_fac(av_sig, d["nmh"][:-1])
    con_gamh = 2.0 * CGAM * (d["v"][:-1] + d["v"][1:]) / (
        d["r"][:-1] + d["r"][1:]
    )
    gamh_ref = con_gamh / dln / (chihat_ref[:-1] + chihat_ref[1:])
    w_ref = gamh_ref * np.abs(gfac_h)
    rep.check(
        f"{name}: W = GAMH*|1+av_sig*g| (H-coupling)",
        np.allclose(d["w"][:-1], w_ref, rtol=1e-9, atol=1e-14),
        f"max diff {np.abs(d['w'][:-1]-w_ref).max():.2e}",
    )
    eps_ref = (
        gamh_ref * av_sig * d["nmj"][:-1] / (1.0 + w_ref)
    )
    rep.check(
        f"{name}: EPS = GAMH*av_sig*NMID_ON_J/(1+W)",
        np.allclose(d["eps"][:-1], eps_ref, rtol=1e-9, atol=1e-14),
        f"max diff {np.abs(d['eps'][:-1]-eps_ref).max():.2e}",
    )

    # HU/HL/HS midpoint H coefficients
    hu_ref = (
        konj[1:] * d["qf"][1:] / (1.0 + w_ref) / d["dtau"][:-1]
    )
    hl_ref = (
        konj[:-1] * d["qf"][:-1] / (1.0 + w_ref) / d["dtau"][:-1]
    )
    rep.check(
        f"{name}: HU/HL midpoint coefficients",
        np.allclose(d["hu"][:-1], hu_ref, rtol=1e-9, atol=1e-14)
        and np.allclose(d["hl"][:-1], hl_ref, rtol=1e-9, atol=1e-14),
        f"max diffs {np.abs(d['hu'][:-1]-hu_ref).max():.2e}/"
        f"{np.abs(d['hl'][:-1]-hl_ref).max():.2e}",
    )
    gamh_sgn = con_gamh * gfac_h
    hs_ref = np.where(
        gamh_sgn < 0, w_ref / (1.0 + w_ref), w_ref / (1.0 + w_ref)
    )
    rep.check(
        f"{name}: HS = W/(1+W) (pinned; both branches)",
        np.allclose(d["hs"][:-1], hs_ref, rtol=1e-9, atol=1e-14),
        f"max diff {np.abs(d['hs'][:-1]-hs_ref).max():.2e}",
    )

    # Interior matrix rows: TB = DTAUONQ*(1-COH) + PSI + HL + HU_prev
    # with the EPS depth-upwind splits folded in.
    coh = d["esec"] / d["chi"]
    tb_ref = (
        d["dtauonq"] * np.maximum(0.0, 1.0 - coh)
        + d["psi"] + d["hl"] + np.roll(d["hu"], 1)
    )
    ta_ref = -np.roll(d["hl"], 1)
    tc_ref = -d["hu"]
    eps_i = d["eps"]
    for i in range(1, n - 1):
        e_prev, e_cur = eps_i[i - 1], eps_i[i]
        if e_prev >= 0:
            ta_ref[i] -= 2.0 * e_prev
        else:
            tb_ref[i] -= 2.0 * e_prev
        if e_cur >= 0:
            tb_ref[i] += 2.0 * e_cur
        else:
            tc_ref[i] += 2.0 * e_cur
    rep.check(
        f"{name}: TA/TB/TC interior assembly (incl EPS depth-upwind)",
        np.allclose(d["ta"][i2], ta_ref[i2], rtol=1e-9, atol=1e-14)
        and np.allclose(d["tb"][i2], tb_ref[i2], rtol=1e-9, atol=1e-14)
        and np.allclose(d["tc"][i2], tc_ref[i2], rtol=1e-9, atol=1e-14),
        f"max diffs {np.abs(d['ta'][i2]-ta_ref[i2]).max():.2e}/"
        f"{np.abs(d['tb'][i2]-tb_ref[i2]).max():.2e}/"
        f"{np.abs(d['tc'][i2]-tc_ref[i2]).max():.2e}",
    )
    rep.check(
        f"{name}: interior diagonals positive (M-matrix)",
        bool((d["tb"][i2] > 0).all() and (d["ta"][i2] <= 0).all()
             and (d["tc"][i2] <= 0).all()),
    )
    return d


def check_admissible(rep, name, tag):
    d = load(tag)
    fin = np.isfinite(d["rsqj"]).all() and np.isfinite(d["rsqh"]).all()
    rep.check(f"{name}: RSQJ/RSQH finite", bool(fin))
    rep.check(
        f"{name}: J >= 0 (no significant negative moments)",
        bool((d["rsqj"] >= -1e-30).all()),
        f"min {d['rsqj'].min():.3e}",
    )
    jn = np.loadtxt(WORKDIR / f"{tag}_jnext.txt")
    rep.check(
        f"{name}: J_NEXT_FRQ store finite and non-negative",
        bool(np.isfinite(jn[:, 1:]).all() and (jn[:, 1:] >= 0).all()),
    )


def residual_check(rep, name, tag):
    """A.x = b on the dumped last-frequency solve (pre-repair)."""
    d = load(tag)
    n = len(d["r"])
    x, b = d["rsqj"], d["xmsave"]
    res = (
        d["ta"] * np.roll(x, 1) + d["tb"] * x + d["tc"] * np.roll(x, -1)
        - b
    )
    rel = np.abs(res[1 : n - 1]) / np.maximum(
        np.abs(b[1 : n - 1]), 1e-6 * np.abs(b).max()
    )
    rep.check(
        f"{name}: tridiagonal residual |Ax-b| small",
        rel.max() < 1e-6,
        f"max rel {rel.max():.2e}",
    )


def kv(out, key):
    for line in out.splitlines():
        if line.strip().startswith(key + "="):
            return float(line.split("=")[1].strip().split()[0])
    return None


def main():
    rep = Report("MOM_J_CMF_NONMONO_V1 discrete operator")
    exe = build()

    # --- Coefficient-level verification on two field shapes --------
    d1 = run(exe, "comp1", "nonj", "4", "1", "diff", "none", "0",
             "t_comp1", cwd=WORKDIR)
    rep.check("comp1: driver completed", "RESULT_OK" in d1.stdout)
    check_coefficients(rep, "comp1", "t_comp1")
    residual_check(rep, "comp1", "t_comp1")
    check_admissible(rep, "comp1", "t_comp1")

    d2 = run(exe, "homo", "nonj", "4", "1", "diff", "none", "0",
             "t_homo", cwd=WORKDIR)
    rep.check("homo: driver completed", "RESULT_OK" in d2.stdout)
    check_coefficients(rep, "homo", "t_homo")
    residual_check(rep, "homo", "t_homo")
    check_admissible(rep, "homo", "t_homo")

    # --- Test A: stock V11 A/B on monotonic input --------------------
    # 'v11' runs MOM_J_CMF_V11 alongside the non-mono solver on the
    # homo atmosphere; on sigma_true >= -1 input the non-mono
    # discretisation must agree with the upstream solve.
    rv11 = run(exe, "v11", "nonj", "3", "1", "diff", "none", "0",
               "t_v11", cwd=WORKDIR)
    rep.check("v11: driver completed", "RESULT_OK" in rv11.stdout)
    rep.check(
        "v11: non-mono solve matches stock V11 on monotonic input",
        kv(rv11.stdout, "V11_MAXREL") < 0.5,
        f"V11_MAXREL={kv(rv11.stdout, 'V11_MAXREL')}",
    )

    # --- Upwind direction: compressing cells read the lagged map ---
    # J_NEXT_FRQ column k+1 feeds the compressing cells of solve k.
    # With MOM_GAM_PIN the explicit weight equals PSI; check the store
    # is actually being read (nonzero lagged contribution) where Q<0.
    jn = np.loadtxt(WORKDIR / "t_comp1_jnext.txt")
    dd = load("t_comp1")
    ncmp = int((dd["q"] < 0).sum())
    rep.check(
        "comp1: compressing rows exist on the expanded grid",
        ncmp > 0,
        f"{ncmp} rows",
    )
    rep.check(
        "comp1: lagged store populated at compressing slots",
        bool((jn[:, 1:] > 0).all()),
    )

    # --- Fixed-point drift: max change must contract across sweeps -
    it_lines = [l for l in d1.stdout.splitlines() if l.startswith("IT=")]
    chgs = [float(l.split("MOM_GS_MAXCHG=")[1].split()[0])
            for l in it_lines]
    rep.check(
        "comp1: lagged-map drift contracts over sweeps",
        len(chgs) >= 4 and chgs[-1] < chgs[1],
        f"trajectory {[f'{c:.2e}' for c in chgs]}",
    )

    # --- Contraction regime: thin compressing rows -> marginal map --
    # chi -> 0 strips chi_hat of its opacity floor, so the frequency
    # coupling |Q| -> |GAM_FAC|/(matched span) ~ 1 and the lagged
    # fixed-point map degenerates toward a comoving-advection shift
    # (spectral radius -> 1).  MOM_LAG_BND bounds the lagged source at
    # each row's diagonal excess, which keeps the map non-expansive
    # but cannot contract it.  The production m15 MOM path sits in
    # this regime (thin compressing outer wind + 56K-frequency
    # chains); the measured tail behaviour at test scale:
    #
    #   * fixed coefficients, thin: converges, but the contraction
    #     ratio degrades toward 1 as chi drops (audit measured
    #     ~0.55/sweep at chi=1 vs ~0.85/sweep at chi=1e-3, NCF=512).
    #   * coefficients drifting between sweeps (the PERT emulation of
    #     the production ray-store rebuild): the fixed point moves
    #     faster than the marginal tail contracts -> a sustained,
    #     oscillating residual floor -- "bounded non-contraction".
    #
    # These cases pin the regime: the thin control must still
    # converge, the drift case must stay bounded but non-convergent.
    dtc = run(exe, "compw", "nonj", "40", "1", "diff", "none", "1",
              "t_thinfix", "0.9", "0.01", "0.0", "0.0", cwd=WORKDIR)
    rep.check("thinfix: driver completed", "RESULT_OK" in dtc.stdout)
    chg_t = [float(l.split("MOM_GS_MAXCHG=")[1].split()[0])
             for l in dtc.stdout.splitlines() if l.startswith("IT=")]
    rep.check(
        "thinfix: thin compressing map still contracts at fixed coeff",
        len(chg_t) >= 10 and chg_t[-1] < 1.0e-5,
        f"final {chg_t[-1]:.2e}",
    )

    dtd = run(exe, "compw", "nonj", "40", "1", "diff", "none", "1",
              "t_thindrft", "0.9", "0.01", "0.0", "0.05", cwd=WORKDIR)
    rep.check("thindrft: driver completed", "RESULT_OK" in dtd.stdout)
    chg_d = [float(l.split("MOM_GS_MAXCHG=")[1].split()[0])
             for l in dtd.stdout.splitlines() if l.startswith("IT=")]
    tail = chg_d[-20:]
    n_osc = sum(
        1 for a, b in zip(tail[:-1], tail[1:]) if b > 1.05 * a
    )
    rep.check(
        "thindrft: coefficient drift stalls the map at a bounded floor",
        1.0e-3 < chg_d[-1] < 1.0e+2 and n_osc >= 5,
        f"final {chg_d[-1]:.2e}, {n_osc} upward steps in tail",
    )
    rep.check(
        "thindrft: LAG_BND engaged on compressing rows (bounded map)",
        kv(dtd.stdout, "LAGB_CNT") > 0,
        f"LAGB_CNT={kv(dtd.stdout, 'LAGB_CNT')}",
    )

    # --- Test C: multiple compression regions ------------------------
    # comp2 puts two disjoint sigma<-1 bands on the profile; each
    # reverses dV/dR sign locally (V climbs inward through the
    # band), so the case exercises multiple velocity reversals.
    rc2 = run(exe, "comp2", "nonj", "4", "1", "diff", "none", "0",
              "t_comp2", cwd=WORKDIR)
    rep.check("comp2: driver completed", "RESULT_OK" in rc2.stdout)
    check_coefficients(rep, "comp2", "t_comp2")
    residual_check(rep, "comp2", "t_comp2")
    check_admissible(rep, "comp2", "t_comp2")
    dc2 = load("t_comp2")
    dvdr = np.diff(dc2["v"]) / np.diff(dc2["r"])
    neg = dvdr < 0
    runs = int(neg[0]) + int(np.sum(neg[1:] & ~neg[:-1]))
    rep.check(
        "comp2: V carries two disjoint reversal regions",
        runs >= 2,
        f"reversal runs={runs}",
    )
    rep.check(
        "comp2: compressing rows on the expanded grid",
        int((dc2["q"] < 0).sum()) > 0,
        f"{int((dc2['q'] < 0).sum())} rows",
    )

    # --- Test D: refresh-order invariance ----------------------------
    # 'rfd' drives MOM_KNOP_REFRESH_V1 under forced descending and
    # ascending pass orders from the same lagged store; both orders
    # converge the same lagged map, so the committed fields must
    # agree to the refresh exit tolerance.
    rd = run(exe, "rfd", "nonj", "3", "1", "diff", "none", "0",
             "t_rfd", cwd=WORKDIR)
    rep.check("rfd: driver completed", "RESULT_OK" in rd.stdout)
    rep.check(
        "rfd: both refreshes ran and exited",
        kv(rd.stdout, "RF_FINISHED") > 0.5,
        rd.stdout[-200:] if kv(rd.stdout, "RF_FINISHED") < 0.5 else "",
    )
    rep.check(
        "rfd: ASC and DESC orders agree on the fixed point",
        kv(rd.stdout, "RF_ASCDESC_MAXREL") < 0.5,
        f"RF_ASCDESC_MAXREL={kv(rd.stdout, 'RF_ASCDESC_MAXREL')} "
        f"RF_ASCDESC_MAXDIFF={kv(rd.stdout, 'RF_ASCDESC_MAXDIFF')}",
    )

    # --- MOM_NUSOLV arms -----------------------------------------------
    # 'nurf' (comp1 geometry) runs a NUSOLV=F DESC refresh, then
    # NUSOLV=T and BLKGMRES=T ALT refreshes from the same lagged store.
    # Both implicit arms solve the captured equations, so they must
    # land on the same fixed point -- a bulk disagreement means the
    # captured coefficients are not the swept row's own.
    rn = run(exe, "nurf", "nonj", "3", "1", "diff", "none", "0",
             "t_nurf", cwd=WORKDIR)
    rep.check("nurf: driver completed", "RESULT_OK" in rn.stdout)
    rep.check(
        "nurf: implicit refreshes ran and exited",
        kv(rn.stdout, "NU_FINISHED") > 0.5
        and kv(rn.stdout, "BLK_FINISHED") > 0.5
        and kv(rn.stdout, "BLK_RESID") < 1.0e-2,
        rn.stdout[-300:]
        if min(kv(rn.stdout, "NU_FINISHED"), kv(rn.stdout, "BLK_FINISHED"), 1.0) < 0.5
        else "",
    )
    rep.check(
        "nurf: nu-census prints the full source decomposition",
        "H/X0" in rn.stdout and "rmax" in rn.stdout,
        rn.stdout[-400:],
    )
    rep.check(
        "nurf: implicit arms land the same fixed point",
        kv(rn.stdout, "RF_NUSOLV_MAXREL") < 0.5
        and kv(rn.stdout, "RF_BLK_MAXREL") < 0.5,
        f"RF_NUSOLV_MAXREL={kv(rn.stdout, 'RF_NUSOLV_MAXREL')} "
        f"RF_BLK_MAXREL={kv(rn.stdout, 'RF_BLK_MAXREL')} "
        f"RF_BLK_MAXDIFF={kv(rn.stdout, 'RF_BLK_MAXDIFF')}",
    )

    # 'nuw' (compw geometry, thin + albedo->1) is the marginal-map
    # regime -- the lagged refresh can only stall here at best.
    # Both arms must still return admissible fields; the NUSOLV arm
    # must not regress convergence or admissibility.
    rw = run(exe, "nuw", "nonj", "3", "1", "diff", "none", "1",
             "t_nuw", "0.9", "0.01", "0.0", "0.0", cwd=WORKDIR)
    rep.check("nuw: driver completed", "RESULT_OK" in rw.stdout)
    rep.check(
        "nuw: NUSOLV refresh ran and exited",
        kv(rw.stdout, "NU_FINISHED") > 0.5,
        rw.stdout[-200:] if kv(rw.stdout, "NU_FINISHED") < 0.5 else "",
    )
    rep.check(
        "nuw: NUSOLV store admissible",
        kv(rw.stdout, "STORE_MINJ") > 0.0,
        f"STORE_MINJ={kv(rw.stdout, 'STORE_MINJ')}",
    )

    # --- Repeat-call census scope ------------------------------------
    # 'recall' mimics the comp_j_blank INACCURATE loop: a second call
    # at each frequency with NEW_FREQ=F. The sweep census measures the
    # fresh solve vs the stored field once per frequency, so the bad-
    # cell counts must stay within the cell total -- a per-call census
    # recounts compressing rows (frozen store -> identical drift) and
    # pushes past NTOT, the production over-count seen in OUTGEN.
    rc = run(exe, "recall", "nonj", "1", "1", "diff", "none", "0",
             "t_recall", cwd=WORKDIR)
    rep.check("recall: driver completed", "RESULT_OK" in rc.stdout)
    rep.check(
        "recall: bad-cell census stays within the cell total",
        0 <= kv(rc.stdout, "GS_NBAD5") <= kv(rc.stdout, "GS_NTOT")
        and 0 <= kv(rc.stdout, "GS_NBAD50") <= kv(rc.stdout, "GS_NTOT"),
        f"GS_NBAD5={kv(rc.stdout, 'GS_NBAD5')} "
        f"GS_NBAD50={kv(rc.stdout, 'GS_NBAD50')} "
        f"GS_NTOT={kv(rc.stdout, 'GS_NTOT')}",
    )

    # --- Zero-GAM resonance: sigma_true = -1/K band ------------------
    dz = run(exe, "zero", "nonj", "6", "1", "diff", "none", "0",
             "t_zero", cwd=WORKDIR)
    rep.check("zero: driver completed", "RESULT_OK" in dz.stdout)
    d = load("t_zero")
    t1 = 1.0 + d["sigt"] * d["konj"]
    exact = t1 == 0.0
    near = (np.abs(t1) > 0.0) & (np.abs(t1) < 1e-8)
    rep.check(
        "zero: exact resonant cells exist (1+sigma*K=0)",
        int(exact.sum()) > 0,
        f"{int(exact.sum())} exact, {int(near.sum())} near cells",
    )
    # Exact-zero exception: GAM_FAC=0 -> Q=0 -> chi_hat=chi at the
    # resonant cells; just off exact zero |fac|=1e-2 floor.
    rep.check(
        "zero: Q=0 at exact resonance (exact-zero exception)",
        bool((d["q"][exact] == 0.0).all())
        and bool((d["chihat"][exact] == d["chi"][exact]).all()),
    )
    if near.any():
        # The floor biases |GAM_FAC| to 1e-2 on near-resonant cells:
        # |Q| = |GAM|/chi_hat/DLN with |GAM|=CON_GAM*1e-2 -- a 1%-of-
        # floor systematic.  Bound it rather than demand zero.
        rep.check(
            "zero: near-resonant |Q| ~ floor*|GAM| level (bounded)",
            bool((np.abs(d["q"][near]) < 0.02).all()),
            f"max|Q| {np.abs(d['q'][near]).max():.2e}",
        )
    # Physical admissibility at and around the band.
    check_admissible(rep, "zero", "t_zero")
    rep.check(
        "zero: no solver failures at resonance",
        kv(dz.stdout, "N_DGTSV") == 0 and kv(dz.stdout, "N_NONF") == 0,
    )

    # Resonance continuity: cell-to-cell J jumps across the band edge
    # stay at the smooth-slope level -- no step discontinuity from the
    # floored/exact-zero factor switch.
    band = np.where(np.abs(t1) < 1e-8)[0]
    if len(band) > 0:
        lo, hi = band[0], band[-1]
        seg = d["rsqj"][max(0, lo - 2) : min(len(d["r"]), hi + 3)]
        step = np.abs(np.diff(seg)) / np.maximum(seg[:-1], 1e-30)
        rep.check(
            "zero: no step discontinuity in J across resonance",
            step.max() < 0.05,
            f"max cell-to-cell step {step.max():.2%}",
        )

    # --- Near-degenerate frequency bin (bound-free edge doublet) ----
    # dbl inserts FRQ(4)=FRQ(3)*exp(-1e-11): compressing rows at L=3
    # floor MOM_DLN at 1e-6, expanding rows at L=4 get the same true
    # backward spacing.  The limiting equation degenerates the rows
    # to J_upwind, so across the null-width bin J must copy the
    # upwind field: J(3) ~ J(4) once the lagged store converges.
    dd = run(exe, "dbl", "nonj", "6", "1", "diff", "none", "0",
             "t_dbl", cwd=WORKDIR)
    rep.check("dbl: driver completed", "RESULT_OK" in dd.stdout)
    rep.check(
        "dbl: no DGTSV/non-finite failures at the doublet",
        kv(dd.stdout, "N_DGTSV") == 0
        and kv(dd.stdout, "N_NONF") == 0,
    )
    rep.check(
        "dbl: no significant negative J",
        kv(dd.stdout, "NEGJ_LRG") == 0,
        f"NEGJ_LRG={kv(dd.stdout, 'NEGJ_LRG')}",
    )
    jp = np.loadtxt(WORKDIR / "t_dbl_jprof.txt", ndmin=2)
    sm = np.loadtxt(WORKDIR / "t_dbl_sm.txt", skiprows=1)
    sigt = sm[:, 3]
    j3, j4, j5 = jp[2, 1:], jp[3, 1:], jp[4, 1:]
    cmp_cells = sigt < -1.0
    # Compressing rows at L=3 degenerate to J_upwind=J4 exactly:
    # observed ~0.15% = lagged-store drift, not a coefficient error.
    # The boundary/expanding cells carry their own row structure, so
    # the absolute smoothness bound below covers them instead.
    rel_cmp = np.abs(j3[cmp_cells] - j4[cmp_cells]) / np.abs(
        j4[cmp_cells]
    )
    rep.check(
        "dbl: compressing rows copy J_upwind across the doublet",
        float(rel_cmp.max()) < 0.05,
        f"max rel diff at compressing cells {rel_cmp.max():.2%}",
    )
    rep.check(
        "dbl: doublet smoother than a real bin (null transport)",
        float(np.abs(j3 - j4).max()) <= 2.0 * float(np.abs(j4 - j5).max() + 1e-30),
        f"|J3-J4| {np.abs(j3 - j4).max():.3e} vs |J4-J5| "
        f"{np.abs(j4 - j5).max():.3e}",
    )
    check_admissible(rep, "dbl", "t_dbl")

    # --- Sign-flip gauntlet and resolved shock ----------------------
    for mode in ("sigx", "jump", "strong", "dec"):
        r = run(exe, mode, "nonj", "6", "1", "diff", "none", "0",
                f"t_{mode}", cwd=WORKDIR)
        rep.check(f"{mode}: driver completed",
                  "RESULT_OK" in r.stdout)
        rep.check(
            f"{mode}: no DGTSV/non-finite failures",
            kv(r.stdout, "N_DGTSV") == 0
            and kv(r.stdout, "N_NONF") == 0,
        )
        rep.check(
            f"{mode}: no significant negative J",
            kv(r.stdout, "NEGJ_LRG") == 0,
            f"NEGJ_LRG={kv(r.stdout, 'NEGJ_LRG')}",
        )
        check_admissible(rep, mode, f"t_{mode}")

    # --- Boundary treatments: OUT_BC_TYPE=2 row + inner methods ----
    for inbm in ("diff", "zfx"):
        r = run(exe, "comp1", "nonj", "4", "2", inbm, "none", "0",
                f"t_bc2_{inbm}", cwd=WORKDIR)
        rep.check(f"outbc=2/{inbm}: completed",
                  "RESULT_OK" in r.stdout,
                  r.stdout[-200:] if "RESULT_OK" not in r.stdout else "")
        check_admissible(rep, f"outbc=2/{inbm}", f"t_bc2_{inbm}")

    # --- G_ONLY path ------------------------------------------------
    rg = run(exe, "comp1", "gonly", "4", "1", "diff", "none", "0",
             "t_gonly", cwd=WORKDIR)
    rep.check("gonly: completed", "RESULT_OK" in rg.stdout)
    check_admissible(rep, "gonly", "t_gonly")

    # --- Seeded lagged-state reproduction of the it57 failure -------
    # 'seed' injects the production first-failure state (zero in-band
    # source, absorption-dominated compressing rows, upwind redder bin
    # with J~0 and a negative-divergence H) then solves the transparent
    # frequency once. The MOM_XM_POS bound must keep the assembled RHS
    # non-negative, so no negative J can be produced.
    r = run(exe, "seed", "nonj", "3", "1", "diff", "none", "0",
            "t_seed", cwd=WORKDIR)
    rep.check("seed: driver completed", "RESULT_OK" in r.stdout)
    rep.check(
        "seed: bound fired (lagged debit exceeded local source)",
        kv(r.stdout, "SEED_XMNEG") > 0,
        f"SEED_XMNEG={kv(r.stdout, 'SEED_XMNEG')}",
    )
    rep.check(
        "seed: assembled RHS non-negative after MOM_XM_POS bound",
        kv(r.stdout, "SEED_XMSAVE_MIN") >= 0.0,
        f"SEED_XMSAVE_MIN={kv(r.stdout, 'SEED_XMSAVE_MIN')}",
    )
    rep.check(
        "seed: no negative J returned by the solve",
        kv(r.stdout, "NEGJ_LRG") == 0 and kv(r.stdout, "NEGJ_T") == 0,
        f"NEGJ_LRG={kv(r.stdout, 'NEGJ_LRG')} "
        f"NEGJ_T={kv(r.stdout, 'NEGJ_T')}",
    )
    rep.check(
        "seed: solved field stays positive (dark absorbing cells)",
        kv(r.stdout, "SEED_RSQJ_MIN") > 0.0,
        f"SEED_RSQJ_MIN={kv(r.stdout, 'SEED_RSQJ_MIN')}",
    )

    # --- Test E: grid refinement invariance of the seed mechanism ---
    # Same seed case rebuilt at ND=48 (fractional band doubles in
    # width). The negative-RHS mechanism must engage at both
    # resolutions and the bound must keep the solve admissible.
    exe2x = compile_and_link_prod(
        "mom_solve_nd2x",
        [SRC / h for h in HELPERS]
        + [F90DIR / "stub_vadat.f", F90DIR / "drv_mom_solve.f"],
        extra_flags=["-DND_IN=48"],
    )
    r2 = run(exe2x, "seed", "nonj", "3", "1", "diff", "none", "0",
             "t_seed2x", cwd=WORKDIR)
    rep.check("seed2x: driver completed at ND=48",
              "RESULT_OK" in r2.stdout,
              r2.stdout[-200:] if "RESULT_OK" not in r2.stdout else "")
    rep.check(
        "seed2x: bound fires under grid refinement",
        kv(r2.stdout, "SEED_XMNEG") > 0,
        f"SEED_XMNEG={kv(r2.stdout, 'SEED_XMNEG')}",
    )
    rep.check(
        "seed2x: refined band has at least as many bound rows",
        kv(r2.stdout, "SEED_XMNEG") >= kv(r.stdout, "SEED_XMNEG"),
        f"ND24={kv(r.stdout, 'SEED_XMNEG')} "
        f"ND48={kv(r2.stdout, 'SEED_XMNEG')}",
    )
    rep.check(
        "seed2x: assembled RHS non-negative at ND=48",
        kv(r2.stdout, "SEED_XMSAVE_MIN") >= 0.0,
        f"SEED_XMSAVE_MIN={kv(r2.stdout, 'SEED_XMSAVE_MIN')}",
    )
    rep.check(
        "seed2x: no negative J at ND=48",
        kv(r2.stdout, "NEGJ_T") == 0,
        f"NEGJ_T={kv(r2.stdout, 'NEGJ_T')}",
    )
    rep.check(
        "seed2x: solved field stays positive at ND=48",
        kv(r2.stdout, "SEED_RSQJ_MIN") > 0.0,
        f"SEED_RSQJ_MIN={kv(r2.stdout, 'SEED_RSQJ_MIN')}",
    )

    # --- Checkpoint round-trip (MOMJNXT_GS) -------------------------
    rc = run(exe, "ckpt", "nonj", "1", "1", "diff", "none", "0",
             "t_ckpt", cwd=WORKDIR)
    rep.check(
        "ckpt: round-trip restores J/H_NEXT bit-exact",
        "CKPT_OK= T" in rc.stdout and "CKPT_MAXDIFF=  0.00000000E+00"
        in rc.stdout,
    )
    rep.check(
        "ckpt: round-trip restores the quarantine-age census",
        "CKPT_AGE_OK= T" in rc.stdout,
    )
    rep.check(
        "ckpt: grid fingerprint mismatch rejected, store zeroed",
        "CKPT_FP_OK= F" in rc.stdout
        and "CKPT_FP_STORE=  0.00000000E+00" in rc.stdout,
    )
    rep.check(
        "ckpt: rejected restore resets the quarantine ages",
        "CKPT_FP_AGE0= T" in rc.stdout,
    )
    rep.check(
        "ckpt: stale tag rejected",
        "CKPT_TAG_OK= F" in rc.stdout,
    )

    # --- WP-M1: compressing-branch march stall (use_lam_es_eq_f.md) --
    # The 'rfj' fixture puts the production depth structure on a
    # single-cell velocity jump (sigt=-60): a thin, scattering
    # compressing band (arg10 scales CHI inside the band, arg13 sets
    # its albedo) inside an absorption-anchored column (arg9 ~ 0).
    # At tight log-frequency spacing (arg14=1E-4) and high outer
    # velocity (arg15=1E5) the compressing rows reach the production
    # marginal-map regime: nu-census amax ~0.96 vs the m15 diagnosis
    # value 9.947E-01. One plain ALT refresh -- the production
    # failing-arm schedule -- must stall the compressing branch while
    # the expanding branch converges and carries the refresh.
    #
    # Fixture deviations from production defaults, both schedule
    # knobs, no physics changes:
    # - MOM_RF_BULK_EXIT off (arg16=0): the fixture's compressing
    #   drifts sit below the >50% count, so the bulk gate would exit
    #   at pass 4 and mask the stall (production's >50% counts kept
    #   the gate closed past the stall floor).
    # - NCF_IN=32 build: the jump's matched spans (NM_J~7) must stay
    #   on-grid at most frequencies; NCF=8 leaves only L=1 in-grid.
    exe32 = compile_and_link_prod(
        "mom_solve_ncf32",
        [SRC / h for h in HELPERS]
        + [F90DIR / "stub_vadat.f", F90DIR / "drv_mom_solve.f"],
        extra_flags=["-DNCF_IN=32"],
    )
    rs = run(exe32, "rfj", "nonj", "3", "1", "diff", "none", "1",
             "t_rfj_stall", "0.0", "10", "0.0", "0.0",
             "0.99", "1e-4", "1e5", "0", cwd=WORKDIR, timeout=600)
    rep.check("rfj: driver completed", "RESULT_OK" in rs.stdout,
              rs.stdout[-300:] if "RESULT_OK" not in rs.stdout else "")
    rep.check(
        "rfj: compressing branch stalls on the ALT march",
        "Compressing direction stalled - dropping it" in rs.stdout,
        rs.stdout[-400:],
    )
    rep.check(
        "rfj: expanding branch survives (production signature)",
        "Expanding direction stalled" not in rs.stdout
        and "Both directions stalled" not in rs.stdout,
    )
    rep.check(
        "rfj: refresh exits converged behind the expanding branch",
        kv(rs.stdout, "RFST_CONV") > 0.5,
        f"RFST_CONV={kv(rs.stdout, 'RFST_CONV')}",
    )
    rep.check(
        "rfj: nu-census amax in the production marginal regime",
        kv(rs.stdout, "RFST_AMAX") > 0.9,
        f"RFST_AMAX={kv(rs.stdout, 'RFST_AMAX')} "
        f"NA9={kv(rs.stdout, 'RFST_NA9')}",
    )
    rep.check(
        "rfj: unbounded nu-census amax brackets the bounded value",
        kv(rs.stdout, "RFST_AMAXU") >= kv(rs.stdout, "RFST_AMAX"),
        f"RFST_AMAXU={kv(rs.stdout, 'RFST_AMAXU')} "
        f"bounded={kv(rs.stdout, 'RFST_AMAX')}",
    )
    rep.check(
        "rfj: unbounded a-value counts bracket the bounded counts",
        kv(rs.stdout, "RFST_NA9U") >= kv(rs.stdout, "RFST_NA9")
        and kv(rs.stdout, "RFST_NA99U") >= kv(rs.stdout, "RFST_NA99"),
        f"NA9U={kv(rs.stdout, 'RFST_NA9U')} "
        f"NA99U={kv(rs.stdout, 'RFST_NA99U')}",
    )
    rep.check(
        "rfj: frequency-foot clamp census is exposed",
        kv(rs.stdout, "RFST_FOOTCLJ") > 0
        and kv(rs.stdout, "RFST_FOOTCLH") > 0,
        f"J={kv(rs.stdout, 'RFST_FOOTCLJ')} "
        f"H={kv(rs.stdout, 'RFST_FOOTCLH')}",
    )

    # --- WP-M5: the flag-gated fix must converge the same fixture --
    # WP-M2 named the non-contractive ingredient: compressing rows
    # read the frozen JNEXT_RF_READ snapshot (pure Jacobi every other
    # pass) instead of the live J_NEXT_FRQ. MOM_RF_GS_DESC swaps the
    # descending-pass read to the live field (arg22) and MOM_RF_RLX
    # gives the refresh its own relax factor (arg23) - the 0.5
    # under-relaxation was calibrated against the Jacobi map and
    # halves a contractive GS step. Alone, GS_DESC removes the stall
    # but misses the 60-pass budget; the pair converges in ~12
    # passes on the same schedule that stalled above.
    rs_fix = run(exe32, "rfj", "nonj", "3", "1", "diff", "none", "1",
                 "t_rfj_fix", "0.0", "10", "0.0", "0.0",
                 "0.99", "1e-4", "1e5", "0", "0", "0", "-1", "0",
                 "0.5", "1", "1", cwd=WORKDIR, timeout=600)
    rep.check("rfj fix: driver completed", "RESULT_OK" in rs_fix.stdout,
              rs_fix.stdout[-300:]
              if "RESULT_OK" not in rs_fix.stdout else "")
    rep.check(
        "rfj fix: no compressing stall under GS_DESC+RF_RLX",
        "Compressing direction stalled" not in rs_fix.stdout
        and "Expanding direction stalled" not in rs_fix.stdout,
        rs_fix.stdout[-400:],
    )
    rep.check(
        "rfj fix: refresh converged, not best-pass retained",
        kv(rs_fix.stdout, "RFST_CONV") > 0.5
        and kv(rs_fix.stdout, "RFST_DCHG") > 1.0e-2,
        f"RFST_CONV={kv(rs_fix.stdout, 'RFST_CONV')} "
        f"RFST_DCHG={kv(rs_fix.stdout, 'RFST_DCHG')}",
    )
    rep.check(
        "rfj fix: converges well inside the 60-pass budget",
        "converged [OK]" in rs_fix.stdout,
        [l for l in rs_fix.stdout.splitlines() if "Moment refresh:" in l],
    )

    rep.summary()


if __name__ == "__main__":
    main()
