#!/usr/bin/env python3

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common
import test_gfm
from se_certificate import evaluate_certificate


def evaluate(**overrides):
    inputs = {
        "stoichiometry": np.array([[-1, 1], [1, -1]]),
        "rates": np.array([2.0, 2.0]),
        "populations": np.array([1.0, 2.0]),
        "row_operator": np.eye(2, dtype=int),
        "residual": np.zeros(2),
        "actual_density": np.array([3.0]),
        "target_density": np.array([3.0]),
        "rate_tolerance": 1.0e-8,
        "density_tolerance": 1.0e-10,
        "candidate_id": "manufactured-state-1",
        "transfer_id": "manufactured-state-1",
        "field_converged": True,
        "required_processes": frozenset({"collisions"}),
        "covered_processes": frozenset({"collisions"}),
    }
    inputs.update(overrides)
    return evaluate_certificate(**inputs)


def main():
    rep = common.Report("se_certificate (harness prototype, no model certification)")
    equilibrium = evaluate()
    rep.check("two-level detailed balance passes", equilibrium.status == "PASS")
    rep.check("equilibrium defects vanish", np.allclose(equilibrium.rate_defect, 0.0))

    imbalance = evaluate(rates=np.array([2.2, 1.9]), residual=np.array([-0.3, 0.3]))
    rep.check("population-conserving rate imbalance fails", imbalance.status == "FAIL")
    rep.check(
        "rate defect uses both directed flows",
        np.allclose(imbalance.rate_defect, 0.3 / 4.1),
    )
    rep.check(
        "that perturbation preserves abundance",
        np.allclose(imbalance.density_defect, 0.0),
    )
    density_error = evaluate(actual_density=np.array([3.1]))
    rep.check("abundance error fails independently", density_error.status == "FAIL")
    rep.check(
        "density defect is dimensionless and symmetric",
        np.allclose(density_error.density_defect, 0.1 / 6.1),
    )

    for tag, overrides in (
        ("stale transfer", {"transfer_id": "other-state"}),
        ("unnamed state", {"candidate_id": "", "transfer_id": ""}),
        ("unconverged field", {"field_converged": False}),
        ("missing process", {"required_processes": {"collisions", "photoionization"}}),
        ("unspecified physics", {"required_processes": frozenset()}),
        (
            "missing constraints",
            {"actual_density": np.array([]), "target_density": np.array([])},
        ),
    ):
        rep.check(f"{tag} cannot pass", evaluate(**overrides).status == "UNCERTIFIED")

    suppressed = evaluate(rates=np.array([2.2, 1.9]), residual=np.zeros(2))
    rep.check(
        "suppressed residual is rejected by event reconstruction",
        suppressed.status == "INVALID",
    )
    boundary = evaluate(
        rates=np.array([7.0, 9.0]), residual=np.array([2.0, -2.0]), rate_tolerance=0.125
    )
    rep.check("a stated defect budget accepts its boundary", boundary.status == "PASS")
    below = evaluate(
        rates=np.array([7.0, 9.0]), residual=np.array([2.0, -2.0]), rate_tolerance=0.124
    )
    rep.check("the same defect fails a tighter budget", below.status == "FAIL")

    for factor in (1.0e-300, 1.0, 1.0e300):
        scaled = evaluate(
            rates=factor * np.array([3.0, 1.0]),
            residual=factor * np.array([-2.0, 2.0]),
            rate_tolerance=0.75,
        )
        rep.check(
            f"rate scaling {factor:.0e} preserves the defect",
            scaled.status == "PASS" and np.allclose(scaled.rate_defect, 0.5),
        )

    mixed = evaluate(
        stoichiometry=np.array([[-1, 1, 0, 0], [0, 0, -1, 1]]),
        rates=np.array([2.0e300, 2.0e300, 3.0e-300, 1.0e-300]),
        residual=np.array([0.0, -2.0e-300]),
    )
    rep.check(
        "a large row cannot hide a tiny imbalanced row",
        mixed.status == "FAIL" and np.allclose(mixed.rate_defect, [0.0, 0.5]),
    )
    huge = np.finfo(np.float64).max / 2.0
    overflowing_sum = evaluate(
        stoichiometry=np.array([[1, 1, -1, -1]]),
        rates=np.full(4, huge),
        populations=np.array([3.0]),
        row_operator=np.ones((1, 1), dtype=int),
        residual=np.zeros(1),
    )
    rep.check(
        "finite terms remain measurable when their gross sum overflows",
        overflowing_sum.status == "PASS"
        and np.all(np.isfinite(overflowing_sum.rate_defect)),
    )

    ion_balance = evaluate(
        stoichiometry=np.array([[-1, 1, -1, 1], [1, -1, 0, 0], [0, 0, 1, -1]]),
        rates=np.array([1.0e200, 1.0e200, 3.0, 1.0]),
        populations=np.ones(3),
        row_operator=np.array([[1, 1, 0]]),
        residual=np.array([-2.0]),
    )
    rep.check(
        "internal transitions cancel before throughput scaling",
        ion_balance.status == "FAIL" and np.allclose(ion_balance.rate_defect, 0.5),
    )
    zero = evaluate(rates=np.zeros(2))
    rep.check(
        "identically zero equations are counted without a floor",
        zero.status == "PASS" and zero.zero_rate_rows == 2,
    )
    tiny_density = evaluate(
        actual_density=np.array([1.0e-300]), target_density=np.array([1.0e-300])
    )
    huge_density = evaluate(
        actual_density=np.array([huge]), target_density=np.array([huge])
    )
    rep.check(
        "density scaling needs no artificial floor", tiny_density.status == "PASS"
    )
    rep.check(
        "density scaling avoids overflowing the gross sum",
        huge_density.status == "PASS",
    )

    for tag, overrides in (
        ("negative rate", {"rates": np.array([-1.0, 2.0])}),
        ("NaN rate", {"rates": np.array([np.nan, 2.0])}),
        ("infinite rate", {"rates": np.array([np.inf, 2.0])}),
        ("non-finite residual", {"residual": np.array([np.nan, 0.0])}),
        ("negative density", {"actual_density": np.array([-1.0])}),
        ("negative population", {"populations": np.array([-1.0, 4.0])}),
        ("non-finite population", {"populations": np.array([np.nan, 2.0])}),
        ("population shape", {"populations": np.ones(3)}),
        ("non-finite density", {"actual_density": np.array([np.inf])}),
        ("row mismatch", {"residual": np.zeros(1)}),
        ("density mismatch", {"target_density": np.ones(2)}),
        ("non-integral mapping", {"row_operator": np.eye(2)}),
        ("unsupported stoichiometry", {"stoichiometry": np.array([[-3, 3], [3, -3]])}),
        ("zero tolerance", {"rate_tolerance": 0.0}),
        ("unit tolerance", {"rate_tolerance": 1.0}),
        ("NaN tolerance", {"rate_tolerance": np.nan}),
        ("unsupported residual", {"rates": np.zeros(2), "residual": np.ones(2)}),
        ("subnormal rate", {"rates": np.array([np.nextafter(0.0, 1.0), 2.0])}),
        ("complex rate", {"rates": np.array([2.0 + 1.0j, 2.0])}),
        ("text rate", {"rates": np.array(["2.0", "2.0"])}),
        ("non-Boolean field verdict", {"field_converged": np.nan}),
        ("ambiguous process coverage", {"required_processes": "collisions"}),
        (
            "non-scalar tolerance",
            {
                "rate_tolerance": np.array([1.0e-8]),
                "density_tolerance": np.array([1.0e-10]),
            },
        ),
        (
            "underflow during row scaling",
            {
                "rates": np.array([1.0e300, 1.0e-300]),
                "residual": np.array([-1.0e300, 1.0e300]),
            },
        ),
    ):
        rejected = False
        try:
            evaluate(**overrides)
        except (ValueError, FloatingPointError):
            rejected = True
        rep.check(f"{tag} is rejected", rejected)

    exe = test_gfm.build_nc()
    for case, expected in (("certpair", "PASS"), ("certperturb", "FAIL")):
        work = common.WORKDIR / f"se_certificate_{case}"
        work.mkdir(parents=True, exist_ok=True)
        run = common.run(exe, case, cwd=work)
        rep.check(
            f"production assembler {case} ran",
            run.returncode == 0 and "DONE_" in run.stdout,
        )
        steq = test_gfm.parse_block(run.stdout, "STEQ_VEC", 1)[0]
        pops = test_gfm.parse_block(run.stdout, "POPS_VEC", 1)[0]
        result = evaluate(
            rates=np.array([2.0 * pops[0], pops[1]]),
            populations=pops[:2],
            residual=steq[:2],
            actual_density=np.array([np.sum(pops[:2])]),
        )
        rep.check(
            f"production assembled {case} has the expected verdict",
            result.status == expected,
        )
        rep.check(
            f"production assembled {case} closes the other constraints",
            np.allclose(steq[2:], 0.0, atol=0.0, rtol=0.0),
        )
    rep.summary()


if __name__ == "__main__":
    main()
