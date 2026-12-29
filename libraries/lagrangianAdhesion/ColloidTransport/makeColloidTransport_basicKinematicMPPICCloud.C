/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "basicKinematicMPPICCloud.H"
#include "ColloidTransport.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makeCloudFunctionObjectType(ColloidTransport, basicKinematicMPPICCloud);
}

// ************************************************************************* //
