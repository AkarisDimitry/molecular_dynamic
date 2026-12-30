"""Run a particle simulation from the original POSFILE."""

import argparse

from .io import read_posfile
from .potentials import Coulomb, LennardJones, Morse
from .simulation import Simulation


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", default="examples/legacy/POSFILE")
    parser.add_argument("--steps", type=int, default=200)
    parser.add_argument("--sample-every", type=int, default=10)
    parser.add_argument("--dt", type=float, default=0.001)
    parser.add_argument("--potential", choices=["lj", "morse", "coulomb"], default="lj")
    parser.add_argument("--cutoff", type=float, default=2.5)
    parser.add_argument("--output", default="trajectory.xyz")
    args = parser.parse_args()
    box, symbols, positions, velocities, charges, movable = read_posfile(args.input)
    model = {"lj": LennardJones, "morse": Morse, "coulomb": Coulomb}[args.potential](
        cutoff=args.cutoff
    )
    simulation = Simulation(
        positions,
        box,
        velocities=velocities,
        charges=charges,
        movable=movable,
        potential=model,
        dt=args.dt,
    )
    result = simulation.run(args.steps, sample_every=args.sample_every)
    result.write_xyz(args.output, symbols)
    print(f"Saved {len(result.time)} frames to {args.output}")


if __name__ == "__main__":
    main()
