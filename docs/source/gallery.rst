Examples and gallery
====================

Particle dynamics and collective motion
---------------------------------------

.. image:: ../../examples/results/particle_motion.gif
   :alt: Animated molecular dynamics dashboard
   :width: 100%

The left panel tracks a seeded 144-particle Lennard-Jones fluid. A second periodic system contains 160 flocking agents. Colors encode speed; the histogram updates as the particles move, and the energy marker advances through the integration history. The last panel shows the shifted pair potential used by the fluid.

Regenerate the complete dashboard and animated GIF:

.. code-block:: bash

   pip install '.[visualization]'
   python examples/particle_gallery.py
