import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import F90DIR, SRC, Report, compile_and_link_prod, run

SOURCES = [
    SRC / "tools/set_kind_module.f",
    SRC / "new_main/mod_subs/line_mod.f",
    SRC / "subs/mod_trap_derivatives.f",
    SRC / "unix/term_io.f",
    SRC / "subs/zalongp.f",
    SRC / "subs/nordtau.f",
    SRC / "subs/tcompd.f",
    SRC / "subs/xvecd.f",
    SRC / "subs/thomas.f",
    SRC / "subs/thomas_rh.f",
    SRC / "subs/exponx.f",
    SRC / "subs/sobjbar_sim.f",
    F90DIR / "drv_sob_rates.f90",
]


def main():
    report = Report("Sobolev finite net rates")
    binary = compile_and_link_prod("drv_sob_rates", SOURCES)
    output = run(binary).stdout
    cases = 0
    for line in output.splitlines():
        fields = line.split()
        if fields and fields[0] == "FRACTION":
            report.check(
                "underflowed full population retains the LTE fraction",
                math.isclose(
                    float(fields[1]),
                    11.23408979924297 / 29.20162681623270,
                    rel_tol=1.0e-14,
                ),
            )
        if fields and fields[0] == "GROUP_SUM":
            report.check(
                "underflowed pure group retains unit total fraction",
                math.isclose(float(fields[1]), 1.0, rel_tol=1e-14),
            )
        if fields and fields[0] == "NORMAL":
            for label, actual, expected in zip(
                (
                    "finite reconstructed fraction",
                    "interpolated fraction",
                    "zero interpolated member",
                ),
                map(float, fields[1:]),
                (0.4, 0.3, 0.0),
            ):
                report.check(
                    label, math.isclose(actual, expected, rel_tol=1e-14, abs_tol=1e-15)
                )
        if not fields or fields[0] != "CASE":
            continue
        cases += 1
        profile, mode = map(int, fields[1:3])
        prefix = f"profile {profile}, mode {mode}"
        report.check(f"{prefix}: finite rates and derivatives", fields[3] == "T")
        if mode in (2, 3, 4):
            report.check(f"{prefix}: legacy singularity reproduced", fields[4] == "F")
        field_error, rate_error, chi_error, eta_error = map(float, fields[5:])
        if mode == 1:
            report.check(
                f"{prefix}: field agrees with legacy",
                field_error < 1.0e-12,
                f"{field_error:.3e}",
            )
            report.check(
                f"{prefix}: net rates agree with legacy",
                rate_error < 1.0e-12,
                f"{rate_error:.3e}",
            )
        report.check(
            f"{prefix}: opacity derivative matches finite difference",
            chi_error < 2.0e-5,
            f"{chi_error:.3e}",
        )
        report.check(
            f"{prefix}: emissivity derivative matches finite difference",
            eta_error < 2.0e-5,
            f"{eta_error:.3e}",
        )
    report.check("all 18 manufactured cases ran", cases == 18)
    return report.summary()


if __name__ == "__main__":
    sys.exit(main())
