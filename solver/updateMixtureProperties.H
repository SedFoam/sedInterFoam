/*---------------------------------------------------------------------------*\
Copyright (C) 2024 Antoine Mathieu, Cyrille Bonamy, Julien Chauchat,
                   Tian-Jian Hsu and contributors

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

\*---------------------------------------------------------------------------*/
// Update the properties of the fluid phase (water + gas mixture) and of the
// mixture from the dispersed phase fraction alphas and the water fraction
// gamma. This is the single place in the time loop where alphaw, alphag,
// alphafStab, muf, nuf, rhof and rho are computed, so that all the models use
// a consistent set of properties.

alphaw = gamma*alphaf;
alphag = min(max(1.0 - alphaw - alphas, scalar(0)), scalar(1.0));
alphafStab = max(alphaf, alphafSmall);

muf = (alphaw*rhow*nuw + alphag*rhog*nug)/alphafStab;
nuf = (alphaw*nuw + alphag*nug)/alphafStab;
rhof = (alphaw*rhow + alphag*rhog)/alphafStab;
rho = alphaw*rhow + alphag*rhog + alphas*rhos;
