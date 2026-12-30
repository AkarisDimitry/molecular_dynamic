"""Velocity Verlet dynamics with masses, constraints and damping."""

from dataclasses import dataclass

import numpy as np

from .geometry import Box
from .potentials import LennardJones


@dataclass
class Trajectory:
    """Sampled particle configuration and energy history."""

    time: np.ndarray
    positions: np.ndarray
    velocities: np.ndarray
    kinetic_energy: np.ndarray
    potential_energy: np.ndarray

    @property
    def total_energy(self):
        return self.kinetic_energy + self.potential_energy

    def write_xyz(self, path, symbols=None):
        """Write standard XYZ frames with zero-padding for 1D/2D positions."""
        count, dimensions = self.positions.shape[1:]
        symbols = ["X"] * count if symbols is None else list(symbols)
        if len(symbols) != count:
            raise ValueError("One symbol per particle is required")
        with open(path, "w", encoding="utf-8") as output:
            for time, positions in zip(self.time, self.positions):
                coordinates = np.pad(positions, ((0, 0), (0, 3 - dimensions)))
                output.write(f"{count}\ntime={time:.8g}\n")
                output.writelines(
                    f"{symbol} {x:.8g} {y:.8g} {z:.8g}\n"
                    for symbol, (x, y, z) in zip(symbols, coordinates)
                )


class Simulation:
    """Classical dynamics in one, two or three dimensions."""

    def __init__(
        self,
        positions,
        box,
        *,
        velocities=None,
        masses=1.0,
        charges=None,
        movable=True,
        potential=None,
        dt=0.002,
        friction=0.0,
    ):
        self.positions = np.array(positions, dtype=float, copy=True)
        if (
            self.positions.ndim != 2
            or not len(self.positions)
            or not 1 <= self.positions.shape[1] <= 3
        ):
            raise ValueError(
                "positions must have shape (N, D), with N > 0 and 1 <= D <= 3"
            )
        self.box = (
            box
            if isinstance(box, Box)
            else Box(np.broadcast_to(box, (self.positions.shape[1],)))
        )
        if len(self.box.lengths) != self.positions.shape[1]:
            raise ValueError("Box and position dimensions differ")
        self.velocities = (
            np.zeros_like(self.positions)
            if velocities is None
            else np.array(velocities, dtype=float, copy=True)
        )
        self.masses = (
            np.broadcast_to(masses, (len(self.positions),)).astype(float).copy()
        )
        self.charges = (
            None
            if charges is None
            else np.broadcast_to(charges, (len(self.positions),)).astype(float).copy()
        )
        self.movable = (
            np.broadcast_to(movable, self.positions.shape).astype(bool).copy()
        )
        if self.velocities.shape != self.positions.shape or np.any(self.masses <= 0):
            raise ValueError("Invalid velocities or masses")
        arrays = [self.positions, self.velocities, self.masses]
        if self.charges is not None:
            arrays.append(self.charges)
        if (
            not all(np.isfinite(array).all() for array in arrays)
            or not np.isfinite([dt, friction]).all()
            or dt <= 0
            or friction < 0
        ):
            raise ValueError(
                "Simulation values must be finite; dt > 0 and friction >= 0"
            )
        self.potential = (
            potential
            if potential is not None
            else LennardJones(cutoff=min(2.5, np.min(self.box.lengths) / 2))
        )
        self.dt = float(dt)
        self.friction = float(friction)
        self.time = 0.0
        self.velocities *= self.movable
        self.positions, self.velocities = self.box.apply(
            self.positions, self.velocities
        )

    def run(self, steps, *, sample_every=10):
        """Advance the state, returning initial, interval and final samples."""
        if (
            not isinstance(steps, (int, np.integer))
            or steps < 0
            or not isinstance(sample_every, (int, np.integer))
            or sample_every <= 0
        ):
            raise ValueError(
                "steps must be nonnegative and sample_every positive integers"
            )
        force, energy = self.potential.evaluate(self.positions, self.box, self.charges)
        mass = self.masses[:, None]
        decay = np.exp(-self.friction * self.dt / (2 * mass))
        samples = []

        def sample():
            samples.append(
                (
                    self.time,
                    self.positions.copy(),
                    self.velocities.copy(),
                    float(np.sum(0.5 * mass * self.velocities**2)),
                    energy,
                )
            )

        sample()
        for step in range(1, steps + 1):
            self.velocities *= decay
            self.velocities += self.dt * 0.5 * force / mass * self.movable
            self.positions += self.dt * self.velocities
            self.positions, self.velocities = self.box.apply(
                self.positions, self.velocities
            )
            force, energy = self.potential.evaluate(
                self.positions, self.box, self.charges
            )
            self.velocities += self.dt * 0.5 * force / mass * self.movable
            self.velocities *= decay
            self.time += self.dt
            if step % sample_every == 0 or step == steps:
                sample()
        return Trajectory(*map(np.asarray, zip(*samples)))
