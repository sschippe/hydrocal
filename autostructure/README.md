# autostructure (AUTO)

AUTO is a suite of atomic-structure programs (nonrelativistic and
relativistic levels, autoionization, radiative and Auger rates,
photoionization) originally developed at the University of Strathclyde
and published at

    https://amdpp.phys.strath.ac.uk/autos/

**Licence: none stated.** The AUTO sources carry no licence file; all
rights remain with the original authors. If you need to redistribute
this code beyond the scope of the hydrocal source package, obtain the
permission from the authors or use the publication page above.

This directory contains the AUTO sources and the example inputs used
by hydrocal to generate structure data (level populations, survival
fractions) for many-electron ions, e.g. the cooler-fraction
calculations (`CoolerFractions`) and the autostructure driver files
(`*.hcin`, `*.inp`, `*.oic`).

The compiled executables (`AUTOS*.exe`) are not part of the repository
(git-ignored); build them from the Fortran sources with the shell
wrappers (`autos.sh`, `autosdr.sh`, ...) as described in the AUTO
documentation.
