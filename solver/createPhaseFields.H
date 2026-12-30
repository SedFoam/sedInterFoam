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

Info<< "Reading transportProperties\n" << endl;

IOdictionary transportProperties
(
    IOobject
    (
        "transportProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

IOdictionary twophaseRASProperties
(
    IOobject
    (
        "twophaseRASProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

IOdictionary ppProperties
(
    IOobject
    (
        "ppProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

// Read ppProperties


dimensionedScalar alphasMax
(
    dimensionedScalar::getOrDefault
    (
        "alphasMax",
        ppProperties,
        dimless,
        0.635
    )
);

dimensionedScalar alphasMinFriction
(
    dimensionedScalar::getOrDefault
    (
        "alphasMinFriction",
        ppProperties,
        dimless,
        0.57
    )
);

dimensionedScalar Fr_
(
    dimensionedScalar::getOrDefault
    (
        "Fr",
        ppProperties,
        dimensionSet(1, -1, -2, 0, 0, 0, 0),
        5e-2
    )
);
dimensionedScalar eta0_
(
    dimensionedScalar::getOrDefault
    (
        "eta0",
        ppProperties,
        dimless,
        3
    )
);
dimensionedScalar eta1_
(
    dimensionedScalar::getOrDefault
    (
        "eta1",
        ppProperties,
        dimless,
        5
    )
);
Switch packingLimiter(ppProperties.get<Switch>("packingLimiter"));

// Width of the band below alphasMax over which the excess volume fraction is
// redistributed by the packing limiter
dimensionedScalar packingLimiterDelta
(
    dimensionedScalar::getOrDefault
    (
        "packingLimiterDelta",
        ppProperties,
        dimless,
        5e-3
    )
);

// Read transportProperties

dimensionedScalar alphaDiffusion
(
    dimensionedScalar::getOrDefault
    (
        "alphaDiffusion",
        transportProperties,
        dimensionSet(0, 2, -1, 0, 0, 0, 0),
        0e0
    )
);

dimensionedScalar alphasSmall
(
    dimensionedScalar::getOrDefault
    (
        "alphasSmall",
        transportProperties,
        dimless,
        1e-6
    )
);

dimensionedScalar nuMax
(
    dimensionedScalar::getOrDefault
    (
        "nuMax",
        transportProperties,
        dimensionSet(0, 2, -1, 0, 0, 0, 0),
        1e0
    )
);

dimensionedScalar Dsmall
(
    dimensionedScalar::getOrDefault
    (
        "Dsmall",
        transportProperties,
        dimensionSet(0, 0, -1, 0, 0, 0, 0),
        1e-6
    )
);

dimensionedScalar nuMaxExp
(
    dimensionedScalar::getOrDefault
    (
        "nuMaxExp",
        transportProperties,
        dimensionSet(0, 2, -1, 0, 0, 0, 0),
        1e0
    )
);
// Initialize phase a and b variables

autoPtr<Foam::sedInterFoam::phaseModel> phases =
    Foam::sedInterFoam::phaseModel::New
(
    mesh,
    transportProperties,
    "solid"
);

autoPtr<Foam::sedInterFoam::phaseModel> phasew =
    Foam::sedInterFoam::phaseModel::New
(
    mesh,
    transportProperties,
    "water"
);

autoPtr<Foam::sedInterFoam::phaseModel> phaseg =
    Foam::sedInterFoam::phaseModel::New
(
    mesh,
    transportProperties,
    "gas"
);

volVectorField& Us = phases->U();
volScalarField& alphas = phases->alpha();
surfaceScalarField& phis = phases->phi();
const dimensionedScalar& rhos = phases->rho();
const dimensionedScalar& nus = phases->nu();

volVectorField& Uw = phasew->U();
volScalarField& alphaw = phasew->alpha();
const dimensionedScalar& rhow = phasew->rho();
const dimensionedScalar& nuw = phasew->nu();

volVectorField& Ug = phaseg->U();
volScalarField& alphag = phaseg->alpha();
const dimensionedScalar& rhog = phaseg->rho();
const dimensionedScalar& nug = phaseg->nu();

volScalarField alphaf
(
    IOobject
    (
         IOobject::groupName("alpha", "fluid"),
         runTime.timeName(),
         mesh,
         IOobject::NO_READ,
         IOobject::NO_WRITE
    ),
    1.0-alphas
//    dimensionedScalar("zero", dimensionSet(0, 0, 0, 0, 0), 0.0)
);

//alphaf = 1.0 - alphas;

dimensionedScalar alphafSmall
(
    dimensionedScalar::getOrDefault
    (
        "alphafSmall",
        transportProperties,
        dimless,
        1e-6
    )
);

// Fluid fraction bounded away from zero to avoid division by zero
volScalarField alphafStab
(
    IOobject
    (
        "alphafStab",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    max(alphaf, alphafSmall)
);

volScalarField gamma
(
    IOobject
    (
        "gamma",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField voidFrac
(
    IOobject
    (
        "voidFrac",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    1.0-gamma
);

alphaw = gamma*alphaf;
alphag = 1.0 - alphaw - alphas;

volVectorField Uf
(
    IOobject
    (
        IOobject::groupName("U", "fluid"),
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

//Uf = (alphag*Ug + alphaw*Uw)/alphaf;

surfaceScalarField phif
(
    IOobject
    (
        IOobject::groupName("phi", "fluid"),
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    fvc::flux(Uf)
);
