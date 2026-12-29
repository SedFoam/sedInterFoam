/*---------------------------------------------------------------------------*\
Copyright (C) 2024 Antoine Mathieu, Cyrille Bonamy, Julien Chauchat,
                   Tian-Jian Hsu and contributors

License
    This file is part of SedInterFOAM.

    SedInterFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    SedFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with SedInterFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/
{
    word scheme("div(phi,alphas)");
    word schemer("div(phir,alphas)");

    //#include "updateSurfaceTension.H"

    surfaceScalarField phir("phir", phis - phif);

    for (int acorr=0; acorr<nAlphasCorr; acorr++)
    {

        alphas.correctBoundaryConditions();
        fvScalarMatrix alphasEqn
        (
             fvm::ddt(alphas)
           + fvm::div(phi, alphas, scheme)
           + fvm::div(-fvc::flux(-phir, (1.0-alphas), schemer), alphas, schemer)
        );

        alphasEqn.relax();
        alphasEqn.solve();

        if (packingLimiter)
        {
            int i=0;
            while (i<100 && max(alphas).value()>=alphasMax.value())
            {
                #include "packingLimiter.H"
                i++;
            }
        }
        alphas.min(alphasMax);
        alphas.max(0);
        alphaf = min(max(1.0-alphas, scalar(0)), scalar(1.0));
        alphafStab = max(alphaf, alphafSmall);
        alphaw = alphaf*gamma;
        voidFrac = 1.0 - gamma;
        alphag = min(max(1.0 - alphaw - alphas, scalar(0)), scalar(1.0));

        //alphaw += alphag*pos(alphas-alphag)*pos(alphaw-0.1)*pos(0.99-alphaw);
        //alphag *= (1-pos(alphas-alphag)*pos(alphaw-0.1)*pos(0.99-alphaw));

        if (debugInfo)
        {
            Info<< "Dispersed phase volume fraction = "
            << alphas.weightedAverage(mesh.V()).value()
            << "  Min(alphas) = " << gMin(alphas)
            << "  Max(alphas) = " << gMax(alphas)
            << endl;
            Info<< "Carrier phase volume fraction = "
            << alphaw.weightedAverage(mesh.Vsc()).value()
            << "  Min(" << alphaw.name() << ") = " << min(alphaw).value()
            << "  Max(" << alphaw.name() << ") = " << max(alphaw).value()
            << endl;
        }
        // Construct the comp   lete mass flux
        /*rhoPhi =
            gammaPhi*(rhow-rhog)
            + phif*rhog
            + fvc::flux(-phir, gamma*alphas, gammarScheme)*(rhow-rhog);*/

        muf = (alphaw*rhow*nuw + alphag*rhog*nug)/alphafStab;
        nuf = (alphaw*nuw + alphag*nug)/alphafStab;
        rhof = (alphaw*rhow + alphag*rhog)/alphafStab;
        rho = (alphaw*rhow + alphag*rhog + alphas*rhos);
    }
}
