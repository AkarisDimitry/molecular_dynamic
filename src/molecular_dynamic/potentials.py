"""Lennard-Jones, Morse and truncated Coulomb interactions."""

from dataclasses import dataclass

import numpy as np


def _positive(*values):
    if not np.isfinite(values).all() or any(value <= 0 for value in values):
        raise ValueError("Potential parameters must be finite and positive")


class PairPotential:
    """Base protocol for radial interactions with an optional energy shift."""

    def evaluate(self, positions, box, charges=None):
        pairs, delta, distance = box.pairs(positions, self.cutoff)
        if np.any(distance == 0):
            raise ValueError("Overlapping particles")
        energy, derivative = self.radial(distance, pairs, charges)
        if self.shift:
            offset, _ = self.radial(np.full_like(distance, self.cutoff), pairs, charges)
            energy -= offset
        pair_force = -derivative[:, None] * delta / distance[:, None]
        # bincount adds every unordered pair to both particles in linear time.
        forces = np.empty_like(positions, dtype=float)
        for axis in range(positions.shape[1]):
            forces[:, axis] = np.bincount(
                pairs[:, 0], weights=pair_force[:, axis], minlength=len(positions)
            ) - np.bincount(
                pairs[:, 1], weights=pair_force[:, axis], minlength=len(positions)
            )
        return forces, float(np.sum(energy))


@dataclass(frozen=True)
class LennardJones(PairPotential):
    """12-6 Lennard-Jones potential."""

    epsilon: float = 1.0
    sigma: float = 1.0
    cutoff: float = 2.5
    shift: bool = True

    def __post_init__(self):
        _positive(self.epsilon, self.sigma, self.cutoff)

    def radial(self, distance, pairs, charges):
        sr6 = (self.sigma / distance) ** 6
        return 4 * self.epsilon * sr6 * (sr6 - 1), 24 * self.epsilon * sr6 * (
            1 - 2 * sr6
        ) / distance


@dataclass(frozen=True)
class Morse(PairPotential):
    """Dissociative Morse potential with equilibrium distance r0."""

    depth: float = 1.0
    r0: float = 1.2
    alpha: float = 2.0
    cutoff: float = 3.0
    shift: bool = True

    def __post_init__(self):
        _positive(self.depth, self.r0, self.alpha, self.cutoff)

    def radial(self, distance, pairs, charges):
        decay = np.exp(-self.alpha * (distance - self.r0))
        return self.depth * (
            decay * decay - 2 * decay
        ), 2 * self.depth * self.alpha * decay * (1 - decay)


@dataclass(frozen=True)
class Coulomb(PairPotential):
    """Truncated electrostatic potential k*q_i*q_j/r."""

    constant: float = 1.0
    cutoff: float = 3.0
    shift: bool = True

    def __post_init__(self):
        _positive(self.constant, self.cutoff)

    def radial(self, distance, pairs, charges):
        if charges is None:
            raise ValueError("Coulomb interactions require particle charges")
        product = self.constant * charges[pairs[:, 0]] * charges[pairs[:, 1]]
        return product / distance, -product / distance**2


@dataclass(frozen=True)
class CombinedPotential:
    """Sum of individual pair potentials."""

    potentials: tuple

    def __post_init__(self):
        if not self.potentials:
            raise ValueError("At least one potential is required")

    def evaluate(self, positions, box, charges=None):
        force = np.zeros_like(positions)
        energy = 0.0
        for potential in self.potentials:
            component, contribution = potential.evaluate(positions, box, charges)
            force += component
            energy += contribution
        return force, energy
