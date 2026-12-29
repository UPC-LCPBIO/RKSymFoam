/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "basicKinematicCollidingCloud.H"
#include "ColloidTransport.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeCloudFunctionObjectType(ColloidTransport, basicKinematicCollidingCloud);
}

// ************************************************************************* //
