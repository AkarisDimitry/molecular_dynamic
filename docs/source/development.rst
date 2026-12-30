Development
===========

Architecture
------------

The source package lives under src/molecular_dynamic/. Geometry provides neighbor lists using scipy.spatial.cKDTree, potentials evaluate each unordered pair once, and simulation integrates the particle state. The flocking and descriptor modules use the same neighbor query.

Each force evaluation requires a spatial tree and a set of nearby pairs instead of an explicit all-pairs distance matrix. Dense systems can still contain quadratically many pairs.

Tests and documentation
-----------------------

.. code-block:: bash

   pip install '.[docs,visualization]'
   python -m unittest discover -s tests -v
   sphinx-build -W -b html docs/source docs/_build/html

The original experimental C/CUDA, Hartree-Fock and neural-network code, basis data and large historical trajectory remain in the Git history at 4e33b58. The supported package is a classical dynamics engine; the older electronic-structure and neural-network prototypes have no validated integration with it.
