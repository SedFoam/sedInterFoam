/*---------------------------------------------------------------------------*\
Copyright (C) 2015 Cyrille Bonamy, Julien Chauchat, Tian-Jian Hsu
                   and contributors

License
    This file is part of SedFOAM.

    SedFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    SedFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with SedFOAM.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/
// if alpha < alphasSmall then set Us = Uw
if (ClipUs.value()==1)
{
    surfaceScalarField alphasf(fvc::interpolate(alphas));
    forAll(alphas, cell)
    {
        Usclip[cell] = Us[cell];
        if (alphas[cell]<alphasSmall.value())
        {
            Usclip[cell] = Uf[cell];
        }
    }
    forAll(alphasf, face)
    {
        phisclip[face] = phis[face];
        if (alphasf[face]<alphasSmall.value())
        {
            phisclip[face] = phif[face];
        }
    }
    //phi = alphasf*phis + (1-alphasf)*phif;
}

// Freeze the bed. The direction normal to the bed is deduced from gravity, so
// that inclined configurations are handled:
//   InitFreeze = 1: the bed is immobile in the streamwise and spanwise
//                   directions (only the normal velocity is kept)
//   InitFreeze = 2: only the streamwise direction is frozen
if (InitFreeze.value()==1 || InitFreeze.value()==2)
{
    if (mag(gravity.value()) < SMALL)
    {
        FatalErrorInFunction
            << "InitFreeze requires a non-zero gravity" << exit(FatalError);
    }

    // Unit vector opposite to gravity
    const vector up(-gravity.value()/mag(gravity.value()));

    // Spanwise direction: horizontal projection of the y axis. It vanishes when
    // gravity is aligned with y, in which case InitFreeze = 2 reduces to
    // InitFreeze = 1.
    vector spanwise(vector(0, 1, 0) - (vector(0, 1, 0) & up)*up);
    if (mag(spanwise) > SMALL)
    {
        spanwise /= mag(spanwise);
    }
    else
    {
        spanwise = Zero;
    }

    // Normal and spanwise components of the solid velocity
    const volVectorField Ustemp(up*(up & Us));
    const volVectorField Ustemp2(spanwise*(spanwise & Us));

    const bool freezeSpanwise(InitFreeze.value()==1);

    forAll(alphas, cell)
    {
// initially, we need to fix the bed level, and let the flow develop
// only cell centers are considered
        const scalar height(mesh.cellCentres()[cell] & up);
        if (height < fixbeddepth.value())
        {
            Us[cell] =
                freezeSpanwise
              ? Ustemp[cell]
              : Ustemp[cell] + Ustemp2[cell];
        }
    }
    phis = (fvc::interpolate(Us) & mesh.Sf());
    phi = fvc::interpolate(alphas)*phis + fvc::interpolate(alphaf)*phif;
}
