User guide
==========

Installation
------------

.. code-block:: bash

   git clone https://github.com/AkarisDimitry/molecular_dynamic.git
   cd molecular_dynamic
   pip install .

Quickstart
----------

.. code-block:: python

   from molecular_dynamic import Simulation, LennardJones

   sim = Simulation([[1, 1], [2.2, 1]], [10, 10],
                    potential=LennardJones(), dt=0.001)
   trajectory = sim.run(500, sample_every=10)
   trajectory.write_xyz('trajectory.xyz', ['Ar', 'Ar'])

The state advances across repeated calls to run. Positions and velocities have shape (N, D), where D is 1, 2 or 3. Supply a Box for reflecting or open boundaries. Masses, charges and movable axes can be configured per particle.

Legacy files
------------

.. code-block:: bash

   molecular-dynamics examples/legacy/POSFILE --steps 200 --output trajectory.xyz

The POSFILE starts with the lower and upper box corners. Each particle row contains a symbol, three positions, three velocities, charge and three movement flags. The reader also supports VASP 5 POSCAR through read_poscar; use an orthorhombic cell for Simulation.

Physics
-------

The package implements energy-shifted Lennard-Jones, Morse and truncated Coulomb potentials. The pair cutoff may not exceed half the shortest periodic length. Coulomb is a truncated model without Ewald summation. Use consistent mechanical units. Damping applies an exact exponential velocity factor around velocity Verlet. Flocking uses a bounded semi-implicit Euler step and does not define a conserved potential energy.
