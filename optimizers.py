"""Space-filling search and Gaussian-process selection on a fixed candidate pool."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import cho_solve, cholesky, solve_triangular
from scipy.spatial.distance import cdist
from scipy.special import ndtr
from scipy.stats import qmc


def sobol_order(candidates, count, seed):
    if not 1 <= count <= len(candidates):
        raise ValueError("The Sobol budget must fit the candidate pool.")
    exponent = (count - 1).bit_length()
    points = qmc.Sobol(d=candidates.shape[1], scramble=True, seed=seed).random_base2(exponent)[:count]
    distances = cdist(points, candidates, metric="sqeuclidean")
    used = np.zeros(len(candidates), dtype=bool)
    indices = []
    for row in distances:
        row[used] = np.inf
        index = int(np.argmin(row))
        used[index] = True
        indices.append(index)
    return indices


def _matern52(distances, length):
    radius = np.sqrt(5.0) * distances / length
    return (1.0 + radius + radius ** 2 / 3.0) * np.exp(-radius)


@dataclass(frozen=True)
class Posterior:
    mode_mean: np.ndarray
    mode_std: np.ndarray
    output_transform: np.ndarray
    output_center: np.ndarray


def gp_posterior(train_x, train_y, query_x, length_scales, noise, shrinkage):
    """Matérn GP with a separable covariance over input points and outputs."""
    center = train_y.mean(axis=0)
    scale = np.maximum(train_y.std(axis=0), 1e-12)
    standardized = (train_y - center) / scale
    output_covariance = standardized.T @ standardized / len(standardized)
    output_covariance = (1.0 - shrinkage) * output_covariance + shrinkage * np.eye(train_y.shape[1])
    amplitudes, axes = np.linalg.eigh(output_covariance)
    modes = standardized @ axes
    distances = cdist(train_x, train_x)

    best_likelihood = -np.inf
    for length in length_scales:
        base = _matern52(distances, length)
        likelihood = 0.0
        fits = []
        for mode, amplitude in zip(modes.T, amplitudes):
            covariance = amplitude * base + noise * np.eye(len(base))
            factor = cholesky(covariance, lower=True, check_finite=False)
            weights = cho_solve((factor, True), mode, check_finite=False)
            likelihood -= 0.5 * mode @ weights + np.log(np.diag(factor)).sum()
            fits.append((factor, weights))
        if likelihood > best_likelihood:
            best_likelihood, best_fits, best_length = likelihood, fits, length

    cross_base = _matern52(cdist(train_x, query_x), best_length)
    means, deviations = [], []
    for (factor, weights), amplitude in zip(best_fits, amplitudes):
        cross = amplitude * cross_base
        conditioned = solve_triangular(factor, cross, lower=True, check_finite=False)
        means.append(weights @ cross)
        deviations.append(np.sqrt(np.maximum(amplitude - np.sum(conditioned ** 2, axis=0), 1e-14)))
    return Posterior(np.column_stack(means), np.column_stack(deviations), axes.T * scale, center)


def scalar_ei(posterior, best):
    mean = (posterior.mode_mean @ posterior.output_transform + posterior.output_center)[:, 0]
    deviation = np.sqrt((posterior.mode_std ** 2 @ posterior.output_transform ** 2)[:, 0])
    improvement = best - mean
    z = improvement / deviation
    return np.maximum(improvement * ndtr(z) + deviation * np.exp(-0.5 * z ** 2) / np.sqrt(2 * np.pi), 0)


@dataclass(frozen=True)
class CurveBasis:
    center: np.ndarray
    vectors: np.ndarray
    explained_variance: float

    def encode(self, curves):
        return (curves.reshape(len(curves), -1) - self.center) @ self.vectors.T


def fit_curve_basis(curves, fraction, cap):
    flat = curves.reshape(len(curves), -1)
    center = flat.mean(axis=0)
    _, singular_values, vectors = np.linalg.svd(flat - center, full_matrices=False)
    variation = singular_values ** 2
    explained = np.cumsum(variation) / variation.sum() if variation.sum() > 0 else np.ones_like(variation)
    count = min(int(np.searchsorted(explained, fraction)) + 1, cap, len(vectors))
    return CurveBasis(center, vectors[:count], float(explained[count - 1]))


def curve_ei(posterior, basis, reference, best, draws, chunk_size, rng):
    transform = posterior.output_transform @ basis.vectors
    center = posterior.output_center @ basis.vectors + basis.center
    standard_samples = rng.standard_normal((draws, posterior.mode_mean.shape[1]))
    scores = []
    for start in range(0, len(posterior.mode_mean), chunk_size):
        stop = start + chunk_size
        samples = posterior.mode_mean[start:stop, None, :] + posterior.mode_std[start:stop, None, :] * standard_samples
        trajectories = (samples @ transform + center).reshape(len(samples), draws, *reference.shape)
        errors = np.sqrt(np.mean((trajectories - reference) ** 2, axis=-1)).max(axis=-1)
        scores.append(np.maximum(best - errors, 0).mean(axis=-1))
    return np.concatenate(scores)
