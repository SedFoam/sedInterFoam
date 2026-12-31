/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2011 OpenFOAM Foundation
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Application
    sedInterFoam

Description
    Solver for a system of 3 phases with one phase dispersed,
    e.g.  solid particles in water and air.

Version
    1.0

Author
    Julien Chauchat, Cyrille Bonamy, Antoine Mathieu, Rémi Chassagne,
    Tim Nagel, Zhen Cheng, Tian-Jian Hsu and Eduard Puig Montella.

Date
    January 11, 2023

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "singlePhaseTransportModel.H"
#include "sedIncompressibleTurbulenceModel.H"
#include "unitConversion.H"

#include "CMULES.H"
#include "EulerDdtScheme.H"
#include "localEulerDdtScheme.H"
#include "CrankNicolsonDdtScheme.H"
#include "subCycle.H"

#include "symmetryFvPatchFields.H"
#include "fixedFluxPressureFvPatchScalarField.H"
#include "slipFvPatchFields.H"
#include "partialSlipFvPatchFields.H"
#include "alphaContactAngleTwoPhaseFvPatchScalarField.H"
#ifdef WITH_WAVES2FOAM
#include "relaxationZone.H"
#endif

#include "dragModel.H"
#include "phaseModel.H"
#include "ppModel.H"

#include "kineticTheoryModel.H"
#include "granularRheologyModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "fixedValueFvsPatchFields.H"
#include "CorrectPhi.H"
//#include "IOMRFZoneList.H"
//#include "IOMRFZoneList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
 //   #include "postProcess.H"
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "createDyMControls.H"

    #include "readGravity.H"
#ifdef WITH_WAVES2FOAM
    #include "readWaveProperties.H"
#endif
    #include "createFields.H"
    #include "createTurbulence.H"
    #include "createFvOptions.H"

    #include "initContinuityErrs.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"
    #include "createFavreAveraging.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
    // Validate user parameters
    //
    if (alphasSmall.value() <= 0)
    {
        FatalErrorInFunction
            << "alphasSmall must be strictly positive, got "
            << alphasSmall.value() << exit(FatalError);
    }

    if (alphafSmall.value() <= 0)
    {
        FatalErrorInFunction
            << "alphafSmall must be strictly positive, got "
            << alphafSmall.value() << exit(FatalError);
    }

    if (alphasMax.value() >= 1)
    {
        FatalErrorInFunction
            << "alphasMax must be lower than 1, got " << alphasMax.value()
            << exit(FatalError);
    }

    if (packingLimiterDelta.value() <= 0)
    {
        FatalErrorInFunction
            << "packingLimiterDelta must be strictly positive, got "
            << packingLimiterDelta.value() << exit(FatalError);
    }

    if (Cvm.value() < 0)
    {
        FatalErrorInFunction
            << "The added mass coefficient Cvm must be non-negative, got "
            << Cvm.value() << exit(FatalError);
    }

    // Test on SUSlocal
    if (SUSlocal)
    {
        Info<< "\nLocal Schmidt number activated" << endl;
    }
    else
    {
        if (min(SUS).value() < 0)
        {
            FatalErrorInFunction
                << "Turbulence suspension coefficient SUS can't be negative,"
                << " min(SUS) = " << min(SUS).value() << exit(FatalError);
        }
        else if (max(SUS).value() == 0)
        {
            Info<< "Turbulence suspension term is neglected" << endl;
        }
        else
        {
            Info<< "Turbulence suspension term is included" << endl;
        }
    }

    // Test on granular stress model
    if (kineticTheory.on() && granularRheology.on())
    {
        FatalErrorInFunction
            << "Kinetic theory and granular rheology are both set on."
            << nl << "This combination is not supported." << exit(FatalError);
    }
    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readDyMControls.H"
        #include "readTwoPhaseEulerFoamControls.H"
        #include "CourantNos.H"
        #include "alphaCourantNo.H"

        // The fluxes are stored relative to the mesh motion. Make them absolute
        // before the time is incremented: the mesh flux is reset to zero with
        // the new time index, and the old-time fluxes used by fvc::ddtCorr must
        // be absolute. No-op on a static mesh.
        // Without correctPhi, phi is not rebuilt after the mesh motion: it is
        // kept relative, so that no flux crosses the moving walls.
        if (correctPhi)
        {
            fvc::makeAbsolute(phi, U);
        }
        fvc::makeAbsolute(phis, Us);
        fvc::makeAbsolute(phif, Uf);

        #include "setDeltaT.H"

        runTime++;
        Info<< "Time = " << runTime.timeName() << nl << endl;

//      Apply a ramp in time on the gravity acceleration
        #include "gravityRamp.H"

//      Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
//          Do any mesh changes
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                if (not pimple.firstIter())
                {
                    // Relative to the motion of the previous outer iteration
                    if (correctPhi)
                    {
                        fvc::makeAbsolute(phi, U);
                    }
                    fvc::makeAbsolute(phis, Us);
                    fvc::makeAbsolute(phif, Uf);
                }

                mesh.controlledUpdate();

                if (mesh.changing())
                {
                    // Recalculate the gravity potential on the updated mesh
                    gh = gravity & mesh.C();
                    ghf = gravity & mesh.Cf();
#ifdef WITH_WAVES2FOAM
                    if (waves)
                    {
                        gh = gravity & (mesh.C() - referencePoint);
                        ghf = gravity & (mesh.Cf() - referencePoint);
                    }
#endif
                    if (correctPhi)
                    {
                        // Re-evaluate the wall velocities of the phase fields
                        // onto the updated mesh. U is a derived mixture field
                        // (calculated-typed walls: it does not re-evaluate its
                        // boundary values by itself), whereas Us and Uf carry
                        // the physical velocity boundary conditions
                        // (movingWallVelocity), so they must be updated before
                        // reconstructing the absolute flux on the new mesh.
                        Us.correctBoundaryConditions();
                        Uf.correctBoundaryConditions();
                        U = alphas*Us + alphaf*Uf;
                        U.correctBoundaryConditions();

                        // Calculate absolute flux from the mapped velocity
                        // (the mesh surface fluxes are not conserved across a
                        // topology change)
                        phi = fvc::flux(U);

                        #include "correctPhi.H"
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }

                // Make the fluxes relative to the mesh motion of this time
                // step, for the transport equations. No-op on a static mesh.
                if (correctPhi)
                {
                    fvc::makeRelative(phi, U);
                }
                fvc::makeRelative(phis, Us);
                fvc::makeRelative(phif, Uf);
            }

//          Solve for mass conservation equations
            #include "gammaEqn.H"

            #include "alphaEqn.H"

#ifdef WITH_WAVES2FOAM
            if (waves)
            {
                relaxing.correct();
            }
#endif

            //#include "updateSurfaceTension.H"

//          Compute lift and drag coefficients
            #include "liftDragCoeffs.H"

//          Compute the granular stress: pff, nuFrs, nuEffs and lambdaUs
//             from Kinetic Theory of granular flows or mu(I) rheology
            #include "callGranularStress.H"

//          Compute the phase accelerations for the added mass force
            if (Cvm.value() != 0)
            {
                #include "DDtU.H"
            }

//          Assemble the momentum balance equations for both phases a and b
//          And assemble and solve the pressure poisson equation
//             and apply the velocity correction step for both phases a and b
            #include "pU/UEqns.H"
            #include "pU/pEqn.H"

            if (pimple.turbCorr())
            {
//              Solve for turbulence models
                #include "updateTwoPhaseTurbulence.H"
                turbulencef->correct();
                if (LESf)
                {
                    spherSigmaSGSf = turbulencef->spherSigmaSGS();
                }
                turbulences->correct();
                if (LESs)
                {
                    spherSigmaSGSs = turbulences->spherSigmaSGS();
                }

                if (debugInfo)
                {
                    Info << " max(nutf) = "
                         << max(turbulencef->nut()).value() << endl;
                }
            }
        }
        if (debugInfo)
        {
            Info<< "min(Us) = " << gMin(Us)
                << "max(Us) = " << gMax(Us) << endl;
            Info<< "min(Uf) = " << gMin(Uf)
                << "max(Uf) = " << gMax(Uf) << nl << endl;
        }
//      Write output
        #include "OutputGradPOSC.H"
        #include "writeOutput.H"

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}
// ************************************************************************* //
