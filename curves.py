"""Curve alignment and the shared calibration objective."""

import numpy as np


ACCEPTANCE_ROUNDOFF = 1e-12


def align_curve(gate_v, current, grid):
    """Interpolate a complete sweep onto the declared grid."""
    gate_v = np.asarray(gate_v, dtype=float)
    current = np.asarray(current, dtype=float)
    grid = np.asarray(grid, dtype=float)
    if gate_v.ndim != 1 or gate_v.shape != current.shape or len(gate_v) < 2:
        raise ValueError("A sweep needs paired voltage and current samples.")
    if grid.ndim != 1 or len(grid) < 2 or not np.all(np.diff(grid) > 0):
        raise ValueError("The declared grid must be strictly increasing.")
    if not np.isfinite(gate_v).all() or not np.isfinite(current).all() or not np.isfinite(grid).all():
        raise ValueError("Voltage and current samples must be finite.")
    order = np.argsort(gate_v)
    voltage = gate_v[order]
    if not np.all(np.diff(voltage) > 0) or voltage[0] > grid[0] or voltage[-1] < grid[-1]:
        raise ValueError("The sweep must cover the full grid with unique voltages.")
    return np.interp(grid, voltage, current[order])


def reference_scales(reference, scale_floor):
    reference = np.asarray(reference, dtype=float)
    if reference.ndim != 2 or min(reference.shape) == 0 or not np.isfinite(reference).all():
        raise ValueError("Reference must contain finite curves on a common grid.")
    if not np.isfinite(scale_floor) or scale_floor <= 0:
        raise ValueError("The reference scale floor must be positive and finite.")
    return np.maximum(np.sqrt(np.mean(reference ** 2, axis=-1)), scale_floor)


def curve_errors(candidate, reference, scales):
    """Return one normalized RMS error per required curve, with optional batch axes."""
    candidate = np.asarray(candidate, dtype=float)
    if candidate.shape[-2:] != reference.shape or not np.isfinite(candidate).all():
        raise ValueError("Candidate must contain every required curve and grid point.")
    residual = (candidate - reference) / scales[:, None]
    return np.sqrt(np.mean(residual ** 2, axis=-1))


def acceptance_limit(tolerance):
    if not np.isfinite(tolerance) or tolerance < 0:
        raise ValueError("Tolerance must be nonnegative and finite.")
    # Absorb floating-point roundoff at the inclusive boundary in error-ratio units.
    return tolerance + ACCEPTANCE_ROUNDOFF


def all_curves_pass(errors, tolerance, required_count):
    errors = np.asarray(errors, dtype=float)
    if required_count < 1:
        raise ValueError("A valid tolerance and at least one required curve are needed.")
    limit = acceptance_limit(tolerance)
    return bool(
        errors.shape == (required_count,)
        and np.isfinite(errors).all()
        and np.all(errors >= 0)
        and np.all(errors <= limit)
    )
