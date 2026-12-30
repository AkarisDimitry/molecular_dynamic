# Molecular Dynamics: Classical Particles in Python

[![Tests](https://github.com/AkarisDimitry/molecular_dynamic/actions/workflows/tests.yml/badge.svg)](https://github.com/AkarisDimitry/molecular_dynamic/actions/workflows/tests.yml)
[![Documentation](https://github.com/AkarisDimitry/molecular_dynamic/actions/workflows/pages.yml/badge.svg)](https://akarisdimitry.github.io/molecular_dynamic/)

A compact NumPy/SciPy molecular dynamics engine for short-range interactions,
particle ensembles, local atomic fingerprints and collective motion.

![Animated particle dashboard](examples/results/particle_motion.gif)

Explore a 144-particle Lennard-Jones fluid alongside 160 interacting flocking agents.
The dashboard includes particle speeds, energy traces and the shifted pair potential.
Reproducible from a seeded initial state.

## Install

```bash
git clone https://github.com/AkarisDimitry/molecular_dynamic.git
cd molecular_dynamic
pip install .
```

Python 3.10+, NumPy and SciPy are required.

## 30-second example

```python
from molecular_dynamic import Simulation, LennardJones

sim = Simulation(
    positions=[[1, 1], [2.2, 1]],
    box=[10, 10],
    potential=LennardJones(epsilon=1, sigma=1, cutoff=2.5),
    dt=0.001,
)
trajectory = sim.run(500, sample_every=10)
print(trajectory.total_energy)
trajectory.write_xyz("trajectory.xyz", ["Ar", "Ar"])
```

## Features and API

| Object | Purpose |
| --- | --- |
| `Box` | Periodic, reflecting and open conditions in 1–3 dimensions |
| `LennardJones`, `Morse`, `Coulomb` | Configurable radial pair potentials |
| `CombinedPotential` | Sum of interactions |
| `Simulation` | Velocity Verlet, per-particle masses, movement flags and damping |
| `Trajectory` | Sampled positions, velocities, energies and XYZ export |
| `simulate_flock` | Local separation, alignment and cohesion |
| `radial_fingerprints` | Gaussian radial symmetry features |
| `read_posfile`, `read_poscar` | Original particle input and VASP 5 structures |

Positions use a consistent mechanical unit system. The cutoff is limited to half
the shortest periodic box length. Coulomb interactions are truncated; long-range
electrostatics and chemically parameterized force fields are outside the current
model. Flocking is a nonconservative collective-motion model.

## Original inputs

```bash
molecular-dynamics examples/legacy/POSFILE --steps 200 --output trajectory.xyz
```

The original input format includes the box, atomic symbols, positions, velocities,
charges and motion flags. VASP 5 structures can also be loaded as Cartesian
coordinates with the POSCAR reader.

## Gallery and performance

![Overview of the last simulation frame](examples/results/particle_dashboard.png)

```bash
pip install ".[visualization]"
python examples/particle_gallery.py
```

Neighbor discovery uses SciPy's periodic cKDTree. Each unordered pair is
processed once, and component forces are reduced with vectorized bincounts.
Dense systems can still contain quadratically many interacting pairs.
Velocity Verlet reuses the previous force evaluation.

A local ARM64 benchmark with 2,000 randomly distributed particles found the same
11,340 neighbor pairs in 3.59 ms using the spatial tree and 114.83 ms using
direct vectorized pair enumeration. Timings vary with density and hardware.
Reproduce this comparison with `python examples/benchmark_neighbors.py`.

## Repository layout

```text
src/molecular_dynamic/   Simulation, geometry, potentials, I/O and descriptors
examples/                Original input, gallery script and generated figures
tests/                   Numerical regression tests
docs/source/             Sphinx documentation
.github/workflows/       Automated testing and documentation deployment
```

The original C/CUDA, Hartree-Fock and neural-network experiments and generated
trajectory remain available in Git history (commit `4e33b58`). The maintained
API focuses on the validated classical dynamics capabilities.

## Documentation

[Documentation website](https://akarisdimitry.github.io/molecular_dynamic/)

```bash
pip install ".[docs,visualization]"
python -m unittest discover -s tests -v
sphinx-build -W -b html docs/source docs/_build/html
```
