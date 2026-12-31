/*---------------------------------------------------------------------------*\
Copyright (C) 2026 Cyrille Bonamy, Julien Chauchat, Tian-Jian Hsu
                   and contributors

License
    This file is part of SedInterFOAM.

    SedInterFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    SedInterFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with SedInterFOAM.  If not, see <http://www.gnu.org/licenses/>.

Global
    correctPhi

Description
    Corrects the face-flux to ensure a divergence-free field after mesh
    topology changes. It is only activated after a mesh change (dynamic
    meshes) and only when the "correctPhi" switch is enabled in fvSolution
    (see createDyMControls.H). On static meshes and when the switch is off,
    this file is not included so that the results are bit-for-bit identical.

    This is the pimpleFoam pattern, in which rAUf is replaced by a unit
    dimensioned scalar: the projection phi -= pcorrEqn.flux() is invariant
    under a rescaling of rAUf (constant pre-factor). p_rgh is a pressure
    (dimensions [1 -1 -2]) here, so the dimensions of rAUf are
    dimTime/dimDensity = [-1 3 1] for the flux subtraction to be
    dimensionally consistent with phi (dimensions [0 3 -1]).

\*---------------------------------------------------------------------------*/
CorrectPhi
(
    U,
    phi,
    p_rgh,
    dimensionedScalar("rAUf", dimTime/dimDensity, 1),
    geometricZeroField(),
    pimple
);

#include "continuityErrs.H"

// ************************************************************************* //
