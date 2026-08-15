"""spatialmd: specificity-aware spatial validation of ligand-receptor axes.

A reproducible toolkit to test whether a proposed spatial cell-cell
communication axis (e.g. MDK -> SDC4 between epithelial cells and Tregs)
is *specific* to a ligand-receptor mechanism or merely an artifact of
compartment-composition gradients (spatial confounding).

Two analysis philosophies are shipped:

* :mod:`spatialmd.methods.ours` -- specificity ladder + detection-rate-matched
  null + label-permutation / toroidal-shift null. Composition-aware; flags
  confounded axes.
* :mod:`spatialmd.methods.hashimoto` -- a faithful re-implementation of the
  DeepCOLOR-style colocalisation / ligand-receptor inference used by
  Hashimoto et al. (EBioMedicine 2024). Composition-*un*aware; prone to
  false positives under spatial confounding.

:mod:`spatialmd.sim.benchmark` runs the head-to-head simulation.
"""

__version__ = "0.1.0"
