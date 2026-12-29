/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.

Class
    Foam::LubricationForce

Description
    Near-wall hydrodynamic (lubrication) resistance on a spherical particle.

    Standard Lagrangian tracking applies free-stream Stokes drag all the way to
    the wall and counts a parcel as deposited when its centroid crosses a
    boundary face. In reality the fluid in the gap between an approaching sphere
    and a wall has to be squeezed out, and the wall-normal resistance diverges as
    the gap closes. A particle with marginal wall-normal momentum is held off and
    swept downstream; one with enough inertia pushes through.

    For a sphere of radius a at gap h from a plane wall, the normal drag is
    enhanced by a factor lambda(h) which behaves as a/h for h << a (Brenner,
    Chem. Eng. Sci. 16:242-251, 1961). This class adds the excess over Stokes
    drag, acting along the wall normal only:

        F = -3 pi mu d (a/h) ((Up - Uc) . n) n

    The gap is reconstructed below cell size: the wall-distance field gives the
    distance at the cell centre, and the particle's own offset along the wall
    normal is added, so the force does not require the near-wall cell to be
    smaller than the particle.

    Properties:

        lubrication
        {
            minGap          1e-9;   // [m] gap cutoff, default 1e-9
            maxFactor       1e4;    // cap on a/h, default 1e4
            approachOnly    false;  // default false: resists leaving too
            limitByMomentum true;   // default true, see below
        }

    With limitByMomentum the explicit force is capped so that it cannot reverse
    the wall-normal velocity within one step; this is a stability safeguard only
    and is inactive at small time step. The number of steps on which it bites is
    reported at the end of the run.

SourceFiles
    LubricationForce.C

\*---------------------------------------------------------------------------*/

#ifndef LubricationForce_H
#define LubricationForce_H

#include "ParticleForce.H"
#include "volFields.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class LubricationForce Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class LubricationForce
:
    public ParticleForce<CloudType>
{
    // Private data

        //- Gap below which the resistance is frozen [m]
        scalar minGap_;

        //- Cap on the enhancement factor a/h
        scalar maxFactor_;

        //- Act only while the particle approaches the wall
        Switch approachOnly_;

        //- Cap the explicit force by the available wall-normal momentum
        Switch limitByMomentum_;

        //- Distance to the nearest wall, at cell centres
        mutable autoPtr<volScalarField> yPtr_;

        //- Unit wall normal, from the gradient of the wall distance
        mutable autoPtr<volVectorField> nPtr_;

        //- Number of evaluations on which the momentum limiter was active
        mutable label nLimited_;

        //- Number of evaluations
        mutable label nEval_;


public:

    //- Runtime type information
    TypeName("lubrication");


    // Constructors

        //- Construct from mesh
        LubricationForce
        (
            CloudType& owner,
            const fvMesh& mesh,
            const dictionary& dict
        );

        //- Construct copy
        LubricationForce(const LubricationForce& lf);

        //- Construct and return a clone
        virtual autoPtr<ParticleForce<CloudType>> clone() const
        {
            return autoPtr<ParticleForce<CloudType>>
            (
                new LubricationForce<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~LubricationForce() = default;


    // Member Functions

        // Evaluation

            //- Cache the wall distance and its gradient
            virtual void cacheFields(const bool store);

            //- Calculate the coupled force
            //
            //  NOTE: this is a one-way-coupled force and belongs, by name, in
            //  calcNonCoupled. It is implemented here because OpenFOAM's parcel
            //  integrator discards the implicit coefficient of a non-coupled
            //  force ("Shortcut splitting assuming no implicit non-coupled
            //  force" in KinematicParcel::calcVelocity), which would leave the
            //  resistance with no effect at all. Placed here the coefficient is
            //  integrated implicitly, and because the cloud runs with
            //  coupled = false the momentum is not returned to the carrier.
            virtual forceSuSp calcCoupled
            (
                const typename CloudType::parcelType& p,
                const typename CloudType::parcelType::trackingData& td,
                const scalar dt,
                const scalar mass,
                const scalar Re,
                const scalar muc
            ) const;
};

} // End namespace Foam

#ifdef NoRepository
    #include "LubricationForce.C"
#endif

#endif

// ************************************************************************* //
