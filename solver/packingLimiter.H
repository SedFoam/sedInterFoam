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
if (packingLimiter)
{
    //since the particle pressure near the alphasMax is extremely large
    //we need to limit the particle concentration to alphasMax-smallnumber
    // Calculating exceeding volume fractions
    volScalarField alphasEx
    (
        max(alphas - alphasMax + packingLimiterDelta, scalar(0))
    );

    // The mesh connectivity does not evolve during the run, so the neighbour
    // lists and the volume of the one-ring stencil of every cell (used as
    // normalisation below) are computed only once and reused by every call of
    // the limiter (up to 100 iterations per alpha corrector).
    static labelListList neighbour;
    static scalarField cellVolumes;
    static scalarField oneRingVolumes;
    static label cachedNCells(-1);

    if (cachedNCells != mesh.nCells())
    {
        neighbour = mesh.cellCells();
        cellVolumes = mesh.cellVolumes();

        oneRingVolumes.setSize(cellVolumes.size());
        forAll(neighbour, celli)
        {
            scalar sumVolume = 0.0;
            forAll(neighbour[celli], cellj)
            {
                sumVolume += cellVolumes[neighbour[celli][cellj]];
            }
            oneRingVolumes[celli] = sumVolume;
        }

        cachedNCells = mesh.nCells();
    }

    forAll(alphasEx, celli)
    {
        // Volume-weighted excess of the neighbouring cells, normalised by the
        // volume of their own one-ring stencil
        scalar neighboursEx = 0.0;
        forAll(neighbour[celli], cellj)
        {
            const label nbr = neighbour[celli][cellj];
            neighboursEx +=
                alphasEx[nbr]*cellVolumes[celli]/oneRingVolumes[nbr];
        }
        alphas[celli] += neighboursEx - alphasEx[celli];
    }
    alphas.correctBoundaryConditions();
}
