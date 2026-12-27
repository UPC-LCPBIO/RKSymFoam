#ifndef stageBoundary_H
#define stageBoundary_H

#include "volFields.H"

namespace Foam
{

// Set the prescribed-value patches of a field to their value at the stage time
// t^n + c*dt, by linear interpolation between t^n and t^{n+1} (second order).
// The database time is t^{n+1} during all stages, so evaluating a time-varying
// patch directly would impose the end-of-step value at every stage.
// Only fixed-value patches are touched: e.g. fixedFluxPressure must not be
// evaluated before its gradient has been set.
template<class Type>
void setStageBoundary
(
    GeometricField<Type, fvPatchField, volMesh>& field,
    const scalar c
)
{
    const GeometricField<Type, fvPatchField, volMesh>& field0 = field.oldTime();

    typename GeometricField<Type, fvPatchField, volMesh>::Boundary& bf =
        field.boundaryFieldRef();

    forAll(bf, patchi)
    {
        fvPatchField<Type>& pf = bf[patchi];

        if (pf.fixesValue() && !pf.coupled())
        {
            // evaluate() clears the updated flag, so updateCoeffs() then obtains
            // the value at t^{n+1} and sets the flag. The flag has to be set
            // when leaving: fvMatrix calls updateCoeffs() on construction, which
            // would otherwise overwrite the stage value with the one at t^{n+1}
            pf.evaluate();
            pf.updateCoeffs();

            const Field<Type> stageValue
            (
                (1.0 - c)*field0.boundaryField()[patchi] + c*pf
            );

            pf == stageValue;
        }
    }
}

} // End namespace Foam

#endif
