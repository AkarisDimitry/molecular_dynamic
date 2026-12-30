"""Radial Gaussian symmetry functions for local atomic environments."""

import numpy as np


def radial_fingerprints(
    positions, box, *, eta=(0.5, 1.0, 4.0), centers=None, cutoff=3.0
):
    """Calculate per-particle radial Gaussian features with a cosine cutoff."""
    positions = np.asarray(positions, dtype=float)
    eta = np.asarray(eta, dtype=float)
    centers = (
        np.zeros_like(eta) if centers is None else np.asarray(centers, dtype=float)
    )
    if (
        eta.ndim != 1
        or eta.shape != centers.shape
        or np.any(eta <= 0)
        or not np.isfinite(eta).all()
        or not np.isfinite(centers).all()
    ):
        raise ValueError("eta and centers must be matching finite vectors with eta > 0")
    pairs, _, distance = box.pairs(positions, cutoff)
    taper = (1 + np.cos(np.pi * distance / cutoff)) / 2
    values = np.exp(-eta * (distance[:, None] - centers) ** 2) * taper[:, None]
    fingerprints = np.zeros((len(positions), len(eta)))
    np.add.at(fingerprints, pairs[:, 0], values)
    np.add.at(fingerprints, pairs[:, 1], values)
    return fingerprints
