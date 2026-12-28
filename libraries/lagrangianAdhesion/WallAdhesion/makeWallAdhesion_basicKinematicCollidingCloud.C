/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "basicKinematicCollidingCloud.H"
#include "WallAdhesion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchInteractionModelType(WallAdhesion, basicKinematicCollidingCloud);
}

// ************************************************************************* //
