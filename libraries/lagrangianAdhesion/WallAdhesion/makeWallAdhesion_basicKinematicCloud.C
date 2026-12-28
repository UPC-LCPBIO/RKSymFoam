/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "basicKinematicCloud.H"
#include "WallAdhesion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchInteractionModelType(WallAdhesion, basicKinematicCloud);
}

// ************************************************************************* //
