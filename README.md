# onePhaseMixtureFoam

About onePhaseMixtureFoam
-------------------------

onePhaseMixtureFoam is a free, open-source OpenFOAM solver for multiphase flow instabilities in
unsaturated porous media.

In place of the Darcy-Buckingham law, it solves the Navier-Stokes momentum equation for the water
phase, with a Darcy drag for momentum exchange with a rigid porous matrix and an inviscid air phase
of negligible density. The continuity equation is a hyperbolic transport equation for the
saturation and, with inertia retained in the momentum equation, the coupled system stays hyperbolic
with finite propagation speeds. Neglecting inertia and viscous stresses recovers Richards equation.

Two closures control the non-equilibrium dynamics, and both are needed: a **second viscosity** acts
as a finite-rate capillary-pressure relaxation and generates the overshoot at the wetting front,
while **capillary hysteresis** persists at rest and holds the saturation plateau behind it. A
constant second viscosity alone gives an overshoot with no plateau; hysteresis alone leaves the
first wetting front monotonic.

Developed by Dr. Giorgia Tagliavini, Laboratory for Computational Engineering, Empa, Dübendorf,
Switzerland. The mathematical formulation was conceptualized by Dr. Ivan Lunati (same affiliation).

Code capabilities
-----------------
* Momentum-based mixture-theory formulation, hyperbolic in saturation and velocity
* Modified PIMPLE algorithm with saturation-velocity coupling, no separate pressure equation
* Constant or saturation-dependent second viscosity, with a semi-implicit discretization that
  relaxes the time-step restriction at large ζ
* Play-type capillary hysteresis with regularized scanning curves, carried by one stored field
  per cell
* van Genuchten-Mualem and Brooks-Corey relations, with independent shape and air-entry parameters
  on the wetting and drainage branches; relative permeability evaluated on the wetting curve
* Runs from 1D columns to 3D domains; tested to 16 million cells on 1152 MPI ranks

Compatibility
-------------
OpenFOAM v2212 or later (https://www.openfoam.com/news/main-news/openfoam-v2212)

Compilation
-----------
Note: the scripts must be run from terminals with sourced OpenFOAM v2212+

```bash
cd onePhaseMixtureFoam/solver
wmake
which onePhaseMixtureFoam
```

Tutorials
---------
* **1D_overshoot**: saturation overshoot during infiltration into dry 20/30 sand, compared with
  DiCarlo (2004)
* **2D_fingers**: gravity fingering in dry 14/20 sand with a correlated log-normal permeability
  field, compared with Glass et al. (1989a)

Each case contains `0_orig/`, `constant/` and `system/`, plus a `./run` script that copies
`0_orig/` to `0/` before running. The 3D scaling case is not distributed.

![Gravity fingering in a 2D heterogeneous permeability field](docs/FINGERS_2D.gif)

Cite this work as
-----------------
* Tagliavini, G., Lunati, I. A momentum-based mixture-theory formulation for saturation overshoot
  and the onset of gravity fingering in unsaturated porous media. [Submitted to: Advances in Water
  Resources].

An earlier version is available as a preprint at https://ssrn.com/abstract=6308718; its results
will not reproduce with this code, which implements a revised model.

License
-------
onePhaseMixtureFoam is free software: you can redistribute it and/or modify it under the terms of
the GNU General Public License as published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version. See http://www.gnu.org/licenses/, for a
description of the GNU General Public License terms under which you can copy the files.

****************************************************************************
