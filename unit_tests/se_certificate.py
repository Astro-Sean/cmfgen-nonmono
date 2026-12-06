from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class BalanceCertificate:
    status: str
    rate_defect: np.ndarray
    density_defect: np.ndarray
    zero_rate_rows: int
    reasons: tuple[str, ...]


def _finite_vector(value, name):
    raw = np.asarray(value)
    if not np.issubdtype(raw.dtype, np.number) or np.iscomplexobj(raw):
        raise ValueError(f"{name} must contain real numeric values")
    vector = np.asarray(raw, dtype=np.float64)
    if vector.ndim != 1 or not np.all(np.isfinite(vector)):
        raise ValueError(f"{name} must be a finite one-dimensional vector")
    magnitude = np.abs(vector)
    if np.any((magnitude > 0.0) & (magnitude < np.finfo(np.float64).tiny)):
        raise ValueError(f"{name} contains subnormals outside the relative error model")
    return vector


def _integer_matrix(value, name, limit):
    matrix = np.asarray(value)
    if matrix.ndim != 2 or not np.issubdtype(matrix.dtype, np.integer):
        raise ValueError(f"{name} must be a two-dimensional integer matrix")
    if np.any(matrix < -limit) or np.any(matrix > limit):
        raise ValueError(f"{name} coefficients exceed the supported event mapping")
    return matrix.astype(np.int64, copy=False)


def evaluate_certificate(
    stoichiometry,
    rates,
    populations,
    row_operator,
    residual,
    actual_density,
    target_density,
    *,
    rate_tolerance,
    density_tolerance,
    candidate_id,
    transfer_id,
    field_converged,
    required_processes,
    covered_processes,
):
    stoichiometry = _integer_matrix(stoichiometry, "stoichiometry", 2)
    row_operator = _integer_matrix(row_operator, "row_operator", 1)
    rates = _finite_vector(rates, "rates")
    populations = _finite_vector(populations, "populations")
    residual = _finite_vector(residual, "residual")
    actual_density = _finite_vector(actual_density, "actual_density")
    target_density = _finite_vector(target_density, "target_density")
    nstates, nevents = stoichiometry.shape
    nrows = row_operator.shape[0]
    if (
        nstates < 1
        or nrows < 1
        or row_operator.shape[1] != nstates
        or rates.size != nevents
        or populations.size != nstates
        or residual.size != nrows
        or actual_density.shape != target_density.shape
    ):
        raise ValueError("certificate dimensions do not match")
    if (
        np.any(rates < 0.0)
        or np.any(populations < 0.0)
        or np.any(actual_density < 0.0)
        or np.any(target_density < 0.0)
    ):
        raise ValueError("event rates, populations and densities must be non-negative")
    tolerances = np.asarray([rate_tolerance, density_tolerance], dtype=np.float64)
    if (
        tolerances.shape != (2,)
        or not np.all(np.isfinite(tolerances))
        or np.any(tolerances <= 0.0)
        or np.any(tolerances >= 1.0)
    ):
        raise ValueError(
            "certificate tolerances must lie strictly between zero and one"
        )
    if 2 * nstates > np.iinfo(np.int64).max:
        raise ValueError("event mapping exceeds integer accumulation capacity")
    if not isinstance(field_converged, (bool, np.bool_)):
        raise ValueError("field_converged must be a Boolean verdict")
    if not isinstance(candidate_id, str) or not isinstance(transfer_id, str):
        raise ValueError("state identifiers must be strings")
    if isinstance(required_processes, str) or isinstance(covered_processes, str):
        raise ValueError("process coverage must be a collection of names")
    required = frozenset(required_processes)
    covered = frozenset(covered_processes)
    if any(not isinstance(name, str) or not name for name in required | covered):
        raise ValueError("physical process names must be nonempty strings")

    coefficients = row_operator @ stoichiometry
    row_scale = np.max(np.where(coefficients != 0, rates, 0.0), axis=1, initial=0.0)
    if np.any((row_scale <= 0.0) & (np.abs(residual) > 0.0)):
        raise ValueError("nonzero residual has no physical event throughput")
    scaled_rates = np.zeros(coefficients.shape, dtype=np.float64)
    scaled_residual = np.zeros(nrows, dtype=np.float64)
    with np.errstate(over="raise", invalid="raise", divide="raise", under="raise"):
        np.divide(
            rates,
            row_scale[:, None],
            out=scaled_rates,
            where=(coefficients != 0) & (row_scale[:, None] > 0.0),
        )
        np.divide(residual, row_scale, out=scaled_residual, where=row_scale > 0.0)
        contributions = coefficients * scaled_rates
        throughput = np.sum(np.abs(contributions), axis=1)
        reconstructed = np.sum(contributions, axis=1)
        rate_defect = np.zeros(nrows, dtype=np.float64)
        np.divide(
            np.abs(scaled_residual), throughput, out=rate_defect, where=throughput > 0.0
        )

        density_scale = np.maximum(actual_density, target_density)
        actual_scaled = np.zeros_like(actual_density)
        target_scaled = np.zeros_like(target_density)
        np.divide(
            actual_density, density_scale, out=actual_scaled, where=density_scale > 0.0
        )
        np.divide(
            target_density, density_scale, out=target_scaled, where=density_scale > 0.0
        )
        density_sum = actual_scaled + target_scaled
        density_defect = np.zeros_like(actual_density)
        np.divide(
            np.abs(actual_scaled - target_scaled),
            density_sum,
            out=density_defect,
            where=density_sum > 0.0,
        )

    unit_roundoff = np.finfo(np.float64).eps / 2.0
    accumulated_roundoff = (nevents + 3) * unit_roundoff
    if accumulated_roundoff >= 1.0:
        raise ValueError("event count exceeds the summation error bound")
    gamma = accumulated_roundoff / (1.0 - accumulated_roundoff)
    mapping_error = np.abs(reconstructed - scaled_residual)
    reasons = []
    invalid_mapping = np.any(mapping_error > 2.0 * gamma * throughput)
    if invalid_mapping:
        reasons.append("assembled residual disagrees with the supplied physical events")
    if np.any(rate_defect > rate_tolerance):
        reasons.append("rate balance exceeds tolerance")
    if np.any(density_defect > density_tolerance):
        reasons.append("density constraint exceeds tolerance")
    missing = required - covered
    provenance_reasons = []
    if not candidate_id or candidate_id != transfer_id:
        provenance_reasons.append("transfer does not identify the candidate state")
    if not field_converged:
        provenance_reasons.append("transfer convergence has not been established")
    if not required:
        provenance_reasons.append("required physical processes are unspecified")
    if missing:
        provenance_reasons.append(
            "missing physical processes: " + ", ".join(sorted(missing))
        )
    if target_density.size < 1:
        provenance_reasons.append("density constraints are absent")
    if invalid_mapping:
        status = "INVALID"
    elif provenance_reasons:
        status = "UNCERTIFIED"
    elif reasons:
        status = "FAIL"
    else:
        status = "PASS"
    return BalanceCertificate(
        status,
        rate_defect,
        density_defect,
        int(np.count_nonzero(row_scale <= 0.0)),
        tuple(reasons + provenance_reasons),
    )
