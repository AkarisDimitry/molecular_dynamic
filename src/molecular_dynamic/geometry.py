"""Orthorhombic domains and efficient neighbor queries."""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree


@dataclass(frozen=True)
class Box:
    """Periodic, reflecting or open rectangular domain.

    Lengths and origin have one entry for each spatial dimension.
    """

    lengths: np.ndarray
    origin: np.ndarray | None = None
    boundary: str = "periodic"

    def __post_init__(self):
        lengths = np.array(self.lengths, dtype=float, ndmin=1)
        origin = (
            np.zeros_like(lengths)
            if self.origin is None
            else np.asarray(self.origin, dtype=float).copy()
        )
        if lengths.ndim != 1 or not 1 <= len(lengths) <= 3 or np.any(lengths <= 0):
            raise ValueError("Box requires one to three positive lengths")
        if (
            origin.shape != lengths.shape
            or not np.isfinite(lengths).all()
            or not np.isfinite(origin).all()
        ):
            raise ValueError("Invalid box geometry")
        if self.boundary not in {"periodic", "reflecting", "open"}:
            raise ValueError("Unknown boundary condition")
        lengths.setflags(write=False)
        origin.setflags(write=False)
        object.__setattr__(self, "lengths", lengths)
        object.__setattr__(self, "origin", origin)

    def displacement(self, difference):
        """Apply the minimum-image convention for periodic coordinates."""
        if self.boundary == "periodic":
            difference = difference - self.lengths * np.rint(difference / self.lengths)
        return difference

    def apply(self, positions, velocities):
        """Return wrapped or reflected coordinates and velocities."""
        relative = positions - self.origin
        if self.boundary == "periodic":
            return self.origin + relative % self.lengths, velocities
        if self.boundary == "reflecting":
            folded = relative % (2 * self.lengths)
            reflected = (
                (folded > self.lengths)
                | ((folded == self.lengths) & (velocities > 0))
                | ((folded == 0) & (velocities < 0))
            )
            return self.origin + np.minimum(
                folded, 2 * self.lengths - folded
            ), np.where(reflected, -velocities, velocities)
        return positions, velocities

    def pairs(self, positions, cutoff):
        """Return unordered pairs and displacement vectors within a cutoff."""
        if not np.isfinite(cutoff) or cutoff <= 0:
            raise ValueError("Cutoff must be finite and positive")
        if self.boundary == "periodic":
            if cutoff > np.min(self.lengths) / 2:
                raise ValueError("Periodic cutoff exceeds half the shortest box length")
            tree = cKDTree(
                (positions - self.origin) % self.lengths, boxsize=self.lengths
            )
        else:
            tree = cKDTree(positions)
        pairs = tree.query_pairs(cutoff, output_type="ndarray")
        delta = self.displacement(positions[pairs[:, 0]] - positions[pairs[:, 1]])
        distance = np.linalg.norm(delta, axis=1)
        inside = distance < cutoff
        return pairs[inside], delta[inside], distance[inside]
