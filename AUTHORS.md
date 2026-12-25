# Author and scientific background

**Dr. Pedram Khakbaz** develops and maintains MRT-LBTE Mobility Solver.
He developed the underlying transport model extensions during his PhD at the
University of Udine, Italy.

[Email](mailto:pedram.khakbaz@tuwien.at) · [Software citation](CITATION.cff) · [Licenses](NOTICE.md)

## Doctoral research

P. Khakbaz, [*Physics based modeling for 2D semiconductors as baseline
materials for novel electron devices*](https://air.uniud.it/handle/11390/1224190),
PhD thesis, University of Udine. Chapter 3, Section 3.2 describes the
linearized transport equation and the scattering mechanisms. Equation 3.23
shows how the individual scattering operators enter a single linear system.

The work builds on the multivalley simulator described by M. Hosseini,
M. Elahi, M. Pourfath and D. Esseni, [IEEE Transactions on Electron Devices
**62**, 3192–3198 (2015)](https://doi.org/10.1109/TED.2015.2461617).
The doctoral research extended the scattering treatment.

The Python package implements the low-field models described in
[Physical model](docs/PHYSICS.md) and [Material inputs](docs/MATERIALS.md).
The thesis also discusses neutral defects and strain fluctuations, which
are outside the scope of this distribution.
