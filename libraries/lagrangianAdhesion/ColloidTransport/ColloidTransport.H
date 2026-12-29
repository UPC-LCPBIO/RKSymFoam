/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.

Class
    Foam::ColloidTransport

Description
    Cloud function that moves particles by overdamped (Brownian) dynamics, for
    colloids in a liquid. Their momentum relaxation time, d^2 rhop/(18 mu), is a
    fraction of a microsecond for micrometre particles, so the velocity follows
    from a balance of forces instead of the equation of motion:

        dx = [M.F + u_p + div(D)] dt + sqrt(2 D dt) N(0, 1),  D = kT M

    F contains gravity with buoyancy and the retarded van der Waals attraction
    to the wall. The particle deposits when its gap to the wall is contactGap.

    With a the radius, y the distance of the centre to the nearest wall,
    h = y - a the gap and H = h/a, the mobility relative to 1/(6 pi mu a) and
    the particle velocity relative to that of the undisturbed fluid are

        normal mobility      f1 = (6 H^2 + 2 H)/(6 H^2 + 9 H + 2)
                             (Bevan & Prieve 2000, fit to Brenner's solution)
        tangential mobility  f4 = 1 - 9/16 (a/y) + 1/8 (a/y)^3
                                - 45/256 (a/y)^4 - 1/16 (a/y)^5  (Faxen)
        tangential velocity  f3 = 1 - 5/16 (a/y)^3  (Goldman et al. 1967, not too
                             close to the wall)
        normal velocity      f12 = 1 - (a/y)^3.23, an interpolation between
                             3.23 H at contact (Goren & O'Neill 1971) and 1

    Within a time step the gap is integrated in substeps that are small compared
    with the gap itself. The displacement over the time step is then made by the
    cloud, as a constant velocity, so that crossing cells does not affect it.

    The random displacement in a time step should be small compared with the
    concentration boundary layer. The cloud needs maxCo 1 and empty
    particleForces. Walls are considered one at a time.

Usage
    colloid
    {
        type            colloidTransport;
        T               295.15;     // [K], 0 for no Brownian motion
        Hamaker         1e-20;      // [J]
        lambda          1e-7;       // Retardation wave length [m]
        contactGap      1e-9;       // [m]
        gapStep         0.2;        // Substep relative to the gap
        retardation     yes;        // Hydrodynamic effect of the wall
        steadyFlow      no;         // yes: interpolate U only once
    }

    Each deposition is written to deposits.dat of the output directory, with
    time, position and diameter.

SourceFiles
    ColloidTransport.C

\*---------------------------------------------------------------------------*/

#ifndef ColloidTransport_H
#define ColloidTransport_H

#include "CloudFunctionObject.H"
#include "interpolation.H"
#include "OFstream.H"
#include "volFields.H"

namespace Foam
{

template<class CloudType>
class ColloidTransport
:
    public CloudFunctionObject<CloudType>
{
    typedef typename CloudType::parcelType parcelType;

    // Private Data

        const scalar T_;
        const scalar Hamaker_;
        const scalar lambda_;
        const scalar contactGap_;
        const scalar gapStep_;
        const bool retardation_;
        const bool steadyFlow_;

        //- Wall distance and unit normal, pointing away from the wall
        autoPtr<volScalarField> yPtr_;
        autoPtr<volVectorField> nPtr_;

        //- Interpolation of the fluid velocity
        autoPtr<interpolation<vector>> UInterpPtr_;

        //- Record of the depositions
        autoPtr<OFstream> osPtr_;

        label nDeposited_;


    // Private Member Functions

        //- Displacement over a time step. Returns true on contact
        bool displacement(const parcelType& p, const scalar dt, vector& dx);

        //- Nothing to write at write times, the depositions are written as
        //  they happen
        virtual void write()
        {}


public:

    TypeName("colloidTransport");

    ColloidTransport
    (
        const dictionary& dict,
        CloudType& owner,
        const word& modelName
    );

    ColloidTransport(const ColloidTransport<CloudType>& ct);

    virtual autoPtr<CloudFunctionObject<CloudType>> clone() const
    {
        return autoPtr<CloudFunctionObject<CloudType>>
        (
            new ColloidTransport<CloudType>(*this)
        );
    }

    virtual ~ColloidTransport() = default;


    // Member Functions

        virtual void preEvolve(const typename parcelType::trackingData& td);

        virtual void postEvolve(const typename parcelType::trackingData& td);

        virtual bool postMove
        (
            parcelType& p,
            const scalar dt,
            const point& position0,
            const typename parcelType::trackingData& td
        );
};

} // End namespace Foam

#ifdef NoRepository
    #include "ColloidTransport.C"
#endif

#endif

// ************************************************************************* //
