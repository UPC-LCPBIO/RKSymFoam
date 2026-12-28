#ifndef nonOrthDiffusion_H
#define nonOrthDiffusion_H

#include "fvCFD.H"
#include "correctedSnGrad.H"

namespace Foam
{

// Non-orthogonal part of the diffusion term, which is omitted by the symmetric
// (uncorrected) operator. Uses gradSchemes entry grad(U) or its default.
inline tmp<volVectorField> nonOrthDiffusion
(
    const surfaceScalarField& nuf,
    const volVectorField& U
)
{
    const fvMesh& mesh = U.mesh();

    return fvc::div
    (
        nuf*mesh.magSf()*fv::correctedSnGrad<vector>(mesh).correction(U)
    );
}

} // End namespace Foam

#endif
