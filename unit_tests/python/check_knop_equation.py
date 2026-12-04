#!/usr/bin/env python3
"""Independent equation-level check of a converged KNOP_RAY_SOLVE_V1 ray.

Parses the KR_DBG dump emitted by drv_knop_ray NCASE>=16 cases
(DBR/DBRI/DBRC/DBRD/GAMV rows) and, using only the documented discrete
operator (SR_PRIME donor algebra, monotone-parabola slopes, A0..A4
exponential-integrator march), evaluates the simultaneous-equation
residual F(x*) on the committed fields FLDM/FLDP.

Reports:
  A  max |SP_recon - SP_dumped|         (donor algebra vs coded source)
  B  max |F(x*)|  per direction         (equation residual, abs + rel)
  C  spectral radius of the unrelaxed   map Jacobian dG/dx at x*
  D  Newton/direct solve of the frozen  linear system from a perturbed
     seed vs committed field.

The fixed point is exact iff B ~ eps. C < 1 certifies local contraction.
D tests whether the locally-linearized system re-solves to the same
point (the direct-solve cross-check).
"""

import re
import sys

import numpy as np


def _f(s):
    if "E" not in s.upper():
        s = re.sub(r"([0-9])([+-][0-9]+)$", r"\1E\2", s)
    return float(s)


def parse(path):
    chih, q, dchr, dtau = {}, {}, {}, {}
    spm, spp, wx, dlnm = {}, {}, {}, {}
    fldm, fldp, sr = {}, {}, {}
    nfm, ikc1, ikc2, jpr1, jpr2 = {}, {}, {}, {}, {}
    a0, a1, a2, a3, a4 = {}, {}, {}, {}, {}
    gam = {}
    n_d = n_l = 0
    for line in open(path):
        t = line.split()
        if not t:
            continue
        if t[0] == "DBR" and t[1].isdigit():
            i, l = int(t[1]), int(t[2])
            v = np.array([_f(x) for x in t[3:14]])
            (chih[i, l], q[i, l], dchr[i, l], dtau[i, l], spm[i, l],
             spp[i, l], wx[i, l], dlnm[i, l], fldm[i, l], fldp[i, l],
             sr[i, l]) = v
            n_d = max(n_d, i)
            n_l = max(n_l, l)
        elif t[0] == "DBRI" and t[1].isdigit():
            i, l = int(t[1]), int(t[2])
            v = [int(x) for x in t[3:8]]
            nfm[i, l], ikc1[i, l], ikc2[i, l], jpr1[i, l], jpr2[i, l] = v
        elif t[0] in ("DBRC", "DBRA") and t[1].isdigit():
            i, l = int(t[1]), int(t[2])
            v = np.array([_f(x) for x in t[3:9]])
            a0[i, l], a1[i, l], a2[i, l], a3[i, l], a4[i, l] = v[:5]
        elif t[0] == "GAMV" and t[1].isdigit():
            gam[int(t[1])] = float(t[2])
    ni, ncf = n_d, n_l

    def grid(d, default=np.nan):
        g = np.full((ni, ncf), default)
        for (i, l), v in d.items():
            g[i - 1, l - 1] = v
        return g

    intgrid = lambda d: np.array(
        [[d.get((i, l), -1) for l in range(1, ncf + 1)]
         for i in range(1, ni + 1)])
    out = {
        "ni": ni, "ncf": ncf,
        "chih": grid(chih), "q": grid(q), "dtau": grid(dtau),
        "spm": grid(spm), "spp": grid(spp), "wx": grid(wx),
        "dlnm": grid(dlnm), "fldm": grid(fldm), "fldp": grid(fldp),
        "sr": grid(sr), "a0": grid(a0), "a1": grid(a1), "a2": grid(a2),
        "a3": grid(a3), "a4": grid(a4),
        "gam": np.array([gam.get(i, np.nan) for i in range(1, ni + 1)]),
        "nfm": intgrid(nfm), "ikc1": intgrid(ikc1), "ikc2": intgrid(ikc2),
        "jpr1": intgrid(jpr1), "jpr2": intgrid(jpr2),
    }
    return out


def build_sp(d, fld):
    """SRC_PRIME semantics, independently re-implemented."""
    ni, ncf = d["ni"], d["ncf"]
    sp = np.empty((ni, ncf))
    for i in range(ni):
        for l in range(ncf):
            g = d["gam"][i]
            if g == 0.0:
                sp[i, l] = d["sr"][i, l]
            elif g > 0.0:
                don = fld[i, l - 1] if l > 0 else 0.0
                sp[i, l] = d["sr"][i, l] + d["q"][i, l] * don
            else:
                nfm = d["nfm"][i, l]
                if l + nfm < ncf:
                    k1, k2 = d["ikc1"][i, l], d["ikc2"][i, l]
                    j1, j2 = d["jpr1"][i, l], d["jpr2"][i, l]
                    w = d["wx"][i, l]
                    if k1 == 1 and k2 == 1:
                        don = ((1.0 - w) * fld[j1 - 1, l + nfm]
                               + w * fld[j2 - 1, l + nfm])
                    elif k1 == 1:
                        don = fld[j1 - 1, l + nfm]
                    elif k2 == 1:
                        don = fld[j2 - 1, l + nfm]
                    else:
                        don = 0.0
                    sp[i, l] = d["sr"][i, l] + abs(d["q"][i, l]) * don
                else:
                    sp[i, l] = d["sr"][i, l]
    return sp


def slopes(sp, dtau_col):
    """Monotone-parabola limited slopes of SP over DTAU (per SLOPES())."""
    ni = len(sp)
    s = np.zeros(ni)
    for i in range(ni - 1):
        s[i] = ((sp[i + 1] - sp[i]) / dtau_col[i]
                if dtau_col[i] > 1.0e-30 else 0.0)
    ds = np.zeros(ni)
    if ni > 2:
        t = dtau_col[0] + dtau_col[1]
        ds[0] = s[0] + (s[0] - s[1]) * dtau_col[0] / t if abs(t) > 1e-30 else 0.0
        for i in range(1, ni - 1):
            t = dtau_col[i - 1] + dtau_col[i]
            ds[i] = ((s[i - 1] * dtau_col[i] + s[i] * dtau_col[i - 1]) / t
                     if abs(t) > 1e-30 else 0.0)
        t = dtau_col[ni - 3] + dtau_col[ni - 2]
        ds[ni - 1] = (s[ni - 2] + (s[ni - 2] - s[ni - 3])
                      * dtau_col[ni - 2] / t if abs(t) > 1e-30 else 0.0)
    else:
        ds[ni - 1] = s[ni - 2]
    ds[0] = (np.sign(s[0]) + np.sign(ds[0])) * min(
        abs(s[0]), 0.5 * abs(ds[0]))
    for i in range(1, ni - 1):
        ds[i] = (np.sign(s[i - 1]) + np.sign(s[i])) * min(
            abs(s[i - 1]), abs(s[i]), 0.5 * abs(ds[i]))
    ds[ni - 1] = (np.sign(s[ni - 2]) + np.sign(ds[ni - 1])) * min(
        abs(s[ni - 2]), 0.5 * abs(ds[ni - 1]))
    return ds


def march_residual(d, fld, sp, inward):
    """||F(x)|| per cell: committed field vs march RHS from SP on itself."""
    ni, ncf = d["ni"], d["ncf"]
    res = np.zeros((ni, ncf))
    for l in range(ncf):
        ds = slopes(sp[:, l], d["dtau"][:, l])
        if inward:
            for i in range(ni - 1):
                vnew = (fld[i, l] * d["a0"][i, l]
                        + sp[i, l] * d["a1"][i, l]
                        + sp[i + 1, l] * d["a2"][i, l]
                        + ds[i] * d["a3"][i, l]
                        + ds[i + 1] * d["a4"][i, l])
                res[i + 1, l] = fld[i + 1, l] - vnew
        else:
            for i in range(ni - 2, -1, -1):
                vnew = (fld[i + 1, l] * d["a0"][i, l]
                        + sp[i + 1, l] * d["a1"][i, l]
                        + sp[i, l] * d["a2"][i, l]
                        - ds[i + 1] * d["a3"][i, l]
                        - ds[i] * d["a4"][i, l])
                res[i, l] = fld[i, l] - vnew
    return res


def map_apply(d, fld_in, inward, bc_inner=None):
    """One application of the unrelaxed Picard map G (march on SP(fld)).

    The outward direction's inner boundary is a Dirichlet constant
    (I_CORE in production), not a hold-fixed row: pass bc_inner as the
    committed FLD(NI,:) values. The inward outer boundary is vacuum.
    """
    ni, ncf = d["ni"], d["ncf"]
    sp = build_sp(d, fld_in)
    out = np.zeros_like(fld_in)
    for l in range(ncf):
        ds = slopes(sp[:, l], d["dtau"][:, l])
        if inward:
            out[0, l] = 0.0
            for i in range(ni - 1):
                v = (fld_in[i, l] * d["a0"][i, l]
                     + sp[i, l] * d["a1"][i, l]
                     + sp[i + 1, l] * d["a2"][i, l]
                     + ds[i] * d["a3"][i, l]
                     + ds[i + 1] * d["a4"][i, l])
                out[i + 1, l] = v if v >= 0 else 1.0e-30
        else:
            out[ni - 1, l] = (fld_in[ni - 1, l] if bc_inner is None
                              else bc_inner[l])
            for i in range(ni - 2, -1, -1):
                v = (fld_in[i + 1, l] * d["a0"][i, l]
                     + sp[i + 1, l] * d["a1"][i, l]
                     + sp[i, l] * d["a2"][i, l]
                     - ds[i + 1] * d["a3"][i, l]
                     - ds[i] * d["a4"][i, l])
                out[i, l] = v if v >= 0 else 1.0e-30
    return out


def jacobian_map(d, fld0, inward, bc_inner=None, rel=1e-7):
    """Numeric Jacobian of the unrelaxed map at the committed point."""
    ni, ncf = d["ni"], d["ncf"]
    n = ni * ncf
    g0 = map_apply(d, fld0, inward, bc_inner)
    j = np.zeros((n, n))
    for col in range(n):
        i0, l0 = divmod(col, ncf)
        h = rel * max(abs(fld0[i0, l0]), 1e-12)
        fp = fld0.copy()
        fp[i0, l0] += h
        gp = map_apply(d, fp, inward, bc_inner)
        j[:, col] = (gp - g0).ravel() / h
    return j


def main(path):
    d = parse(path)
    ni, ncf = d["ni"], d["ncf"]
    print(f"parsed {path}: NI={ni} NCF={ncf}")
    print(f"GAM signs: {np.sign(d['gam']).astype(int).tolist()}")
    for name, fld, spd, inward in (
        ("M(inward)", d["fldm"], d["spm"], True),
        ("P(outward)", d["fldp"], d["spp"], False),
    ):
        bc = None if inward else fld[ni - 1, :].copy()
        spr = build_sp(d, fld)
        mask = np.isfinite(spd)
        dsp = np.abs(spr - spd)[mask]
        denom = np.maximum(np.abs(spd[mask]), 1e-30)
        print(f"\n== {name} ==")
        print(f"  A SP_recon vs dumped: max|dSP|={dsp.max():.3e}  "
              f"maxrel={np.max(dsp/denom):.3e}")
        res = march_residual(d, fld, spr, inward)
        scale = np.maximum(np.abs(fld), 1e-30)
        print(f"  B ||F(x*)||: maxabs={np.abs(res).max():.3e}  "
              f"maxrel={np.max(np.abs(res)/scale):.3e}")
        g1 = map_apply(d, fld, inward, bc)
        dg = np.abs(g1 - fld)
        print(f"     map check ||G(x*)-x*||: maxabs={dg.max():.3e}  "
              f"maxrel={np.max(dg/scale):.3e}")
        j = jacobian_map(d, fld, inward, bc)
        ev = np.linalg.eigvals(j)
        rho = np.abs(ev).max()
        print(f"  C spectral radius of dG/dx at x*: rho={rho:.6f}")
        # Newton on F(x)=x-G(x) from a perturbed seed, iterated.
        x0 = (fld * 1.001).ravel()
        n = ni * ncf
        jf = np.eye(n) - j
        for step in range(3):
            gx = map_apply(d, x0.reshape(ni, ncf), inward, bc).ravel()
            f_x = x0 - gx
            try:
                dx = np.linalg.solve(jf, -f_x)
            except np.linalg.LinAlgError:
                dx = None
                break
            x0 = x0 + dx
        err = (np.abs(x0 - fld.ravel())
               / np.maximum(np.abs(fld.ravel()), 1e-30))
        print(f"  D Newton x {n} direct solve, 3 steps: "
              f"max rel err vs committed x* = {err.max():.3e}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
