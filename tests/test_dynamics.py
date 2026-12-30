import tempfile
import unittest
from pathlib import Path

import numpy as np

from molecular_dynamic import (
    Box,
    Coulomb,
    LennardJones,
    Morse,
    Simulation,
    radial_fingerprints,
    read_posfile,
    simulate_flock,
)


class DynamicsTests(unittest.TestCase):
    def test_periodic_pairs(self):
        box = Box([10, 10])
        pairs, delta, distance = box.pairs(np.array([[0.2, 1], [9, 1], [5, 5]]), 2.5)
        np.testing.assert_array_equal(pairs, [[0, 1]])
        np.testing.assert_allclose(distance, [1.2])
        np.testing.assert_allclose(delta, [[1.2, 0]])

    def test_tree_matches_all_pairs(self):
        rng = np.random.default_rng(18)
        box = Box([12, 10, 14])
        positions = rng.uniform(0, 1, (150, 3)) * box.lengths
        pairs, _, _ = box.pairs(positions, 2.5)
        i, j = np.triu_indices(len(positions), 1)
        delta = box.displacement(positions[i] - positions[j])
        inside = np.linalg.norm(delta, axis=1) < 2.5
        self.assertEqual(set(map(tuple, pairs)), set(zip(i[inside], j[inside])))

    def test_energy_gradient(self):
        box = Box([10, 10])
        x = np.array([[1.0, 1.0], [2.4, 1.0]])
        for potential in [LennardJones(), Morse(), Coulomb()]:
            with self.subTest(potential=potential):
                charges = np.array([1.0, -1.0])
                force, energy = potential.evaluate(x, box, charges)
                moved = x.copy()
                moved[0, 0] += 1e-6
                _, shifted = potential.evaluate(moved, box, charges)
                self.assertAlmostEqual(
                    force[0, 0], -(shifted - energy) / 1e-6, places=4
                )
                np.testing.assert_allclose(force.sum(axis=0), 0, atol=1e-12)

    def test_verlet_energy(self):
        simulation = Simulation([[1, 1], [2.3, 1]], [10, 10], dt=0.0005)
        result = simulation.run(300, sample_every=17)
        self.assertLess(np.ptp(result.total_energy), 1e-5)
        self.assertAlmostEqual(result.time[-1], 0.15)
        self.assertAlmostEqual(simulation.run(2).time[-1], 0.151)

    def test_reflection_and_constraints(self):
        box = Box([10, 10], boundary="reflecting")
        x, v = box.apply(np.array([[22.0, -3.0]]), np.array([[1.0, -1.0]]))
        np.testing.assert_allclose(x, [[2, 3]])
        np.testing.assert_allclose(v, [[1, 1]])
        sim = Simulation(
            [[1, 1]], box, velocities=[[1, 2]], movable=[[1, 0]], friction=1, dt=0.1
        )
        result = sim.run(10)
        self.assertAlmostEqual(result.velocities[-1, 0, 0], np.exp(-1))
        self.assertEqual(result.positions[-1, 0, 1], 1)

    def test_flock_and_descriptor(self):
        rng = np.random.default_rng(5)
        positions = rng.uniform(0, 10, (20, 2))
        paths, velocities = simulate_flock(
            positions, rng.normal(size=(20, 2)), 10, steps=10, sample_every=2
        )
        self.assertEqual(paths.shape, (6, 20, 2))
        self.assertTrue(np.isfinite(velocities).all())
        self.assertTrue((paths >= 0).all() and (paths < 10).all())
        features = radial_fingerprints(positions, Box([10, 10]))
        self.assertEqual(features.shape, (20, 3))
        self.assertTrue((features >= 0).all())

    def test_legacy_and_export(self):
        path = Path(__file__).resolve().parents[1] / "examples/legacy/POSFILE"
        box, symbols, position, velocity, charge, flags = read_posfile(path)
        self.assertEqual(symbols, ["H", "H"])
        trajectory = Simulation(
            position, box, velocities=velocity, charges=charge, movable=flags
        ).run(2)
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "test.xyz"
            trajectory.write_xyz(output, symbols)
            self.assertIn("H ", output.read_text())


if __name__ == "__main__":
    unittest.main()
