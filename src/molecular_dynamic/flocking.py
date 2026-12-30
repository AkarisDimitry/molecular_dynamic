"""Local separation, alignment and cohesion for collective motion."""

import numpy as np

from .geometry import Box


def simulate_flock(
    positions,
    velocities,
    box,
    *,
    steps=300,
    dt=0.05,
    cutoff=2.5,
    separation=1.2,
    alignment=0.5,
    cohesion=0.1,
    max_speed=2.0,
    sample_every=1,
):
    """Return sampled positions and velocities from a periodic flock.

    Flocking is nonconservative. A bounded semi-implicit Euler update is used.
    """
    positions = np.asarray(positions, dtype=float).copy()
    velocities = np.asarray(velocities, dtype=float).copy()
    if positions.ndim != 2 or not len(positions) or positions.shape != velocities.shape:
        raise ValueError("positions and velocities must be matching nonempty matrices")
    domain = (
        box
        if isinstance(box, Box)
        else Box(np.broadcast_to(box, (positions.shape[1],)))
    )
    if (
        not isinstance(steps, (int, np.integer))
        or steps < 0
        or not isinstance(sample_every, (int, np.integer))
        or sample_every < 1
    ):
        raise ValueError("Invalid step or sampling count")
    if (
        not np.isfinite([dt, cutoff, separation, alignment, cohesion, max_speed]).all()
        or min(dt, cutoff, max_speed) <= 0
        or min(separation, alignment, cohesion) < 0
    ):
        raise ValueError("Invalid flocking parameters")
    if not np.isfinite(positions).all() or not np.isfinite(velocities).all():
        raise ValueError("Nonfinite flock state")
    positions, velocities = domain.apply(positions, velocities)
    path, speeds = [positions.copy()], [velocities.copy()]
    for step in range(1, steps + 1):
        pairs, delta, distance = domain.pairs(positions, cutoff)
        i, j = pairs.T
        safe_distance = np.maximum(distance, 0.1)
        pair_acceleration = (
            separation * delta / safe_distance[:, None] ** 2
            + alignment * (velocities[j] - velocities[i])
            - cohesion * delta
        )
        acceleration = np.zeros_like(positions)
        np.add.at(acceleration, i, pair_acceleration)
        np.add.at(acceleration, j, -pair_acceleration)
        degree = np.bincount(np.concatenate((i, j)), minlength=len(positions))
        velocities += dt * acceleration / np.maximum(degree[:, None], 1)
        speeds_now = np.linalg.norm(velocities, axis=1, keepdims=True)
        velocities *= np.minimum(1, max_speed / np.maximum(speeds_now, 1e-12))
        positions, velocities = domain.apply(positions + dt * velocities, velocities)
        if step % sample_every == 0 or step == steps:
            path.append(positions.copy())
            speeds.append(velocities.copy())
    return np.asarray(path), np.asarray(speeds)
