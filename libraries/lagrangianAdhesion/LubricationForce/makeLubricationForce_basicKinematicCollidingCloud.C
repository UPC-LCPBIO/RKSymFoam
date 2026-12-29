/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "basicKinematicCollidingCloud.H"
#include "LubricationForce.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeParticleForceModelType(LubricationForce, basicKinematicCollidingCloud);
}

// ************************************************************************* //
