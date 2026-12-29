/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "LubricationForce.H"
#include "wallDist.H"
#include "fvcGrad.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::LubricationForce<CloudType>::LubricationForce
(
    CloudType& owner,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    ParticleForce<CloudType>(owner, mesh, dict, typeName, true),
    minGap_(this->coeffs().template getOrDefault<scalar>("minGap", 1e-9)),
    maxFactor_(this->coeffs().template getOrDefault<scalar>("maxFactor", 1e4)),
    approachOnly_(this->coeffs().template getOrDefault<Switch>("approachOnly", false)),
    limitByMomentum_
    (
        this->coeffs().template getOrDefault<Switch>("limitByMomentum", true)
    ),
    yPtr_(nullptr),
    nPtr_(nullptr),
    nLimited_(0),
    nEval_(0)
{
    if (minGap_ <= 0)
    {
        FatalErrorInFunction
            << "minGap must be positive, got " << minGap_
            << exit(FatalError);
    }
}


template<class CloudType>
Foam::LubricationForce<CloudType>::LubricationForce
(
    const LubricationForce& lf
)
:
    ParticleForce<CloudType>(lf),
    minGap_(lf.minGap_),
    maxFactor_(lf.maxFactor_),
    approachOnly_(lf.approachOnly_),
    limitByMomentum_(lf.limitByMomentum_),
    yPtr_(nullptr),
    nPtr_(nullptr),
    nLimited_(lf.nLimited_),
    nEval_(lf.nEval_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::LubricationForce<CloudType>::cacheFields(const bool store)
{
    if (store)
    {
        if (!yPtr_)
        {
            const fvMesh& mesh = this->mesh();

            // Distance to the nearest wall, at cell centres
            yPtr_.reset
            (
                new volScalarField("lubricationY", wallDist::New(mesh).y())
            );

            // Unit wall normal, pointing away from the wall
            tmp<volVectorField> tgrad = fvc::grad(yPtr_());
            volVectorField& g = tgrad.ref();
            forAll(g, celli)
            {
                const scalar magg = mag(g[celli]);
                g[celli] = magg > SMALL ? g[celli]/magg : vector::zero;
            }
            nPtr_.reset(new volVectorField("lubricationN", g));

            Info<< "    lubrication: wall distance " << min(yPtr_()).value()
                << " to " << max(yPtr_()).value() << " m" << endl;
        }
    }
    else
    {
        if (nEval_ > 0 && limitByMomentum_)
        {
            label nl = nLimited_;
            label ne = nEval_;
            reduce(nl, sumOp<label>());
            reduce(ne, sumOp<label>());
            if (nl > 0)
            {
                Info<< "    lubrication: momentum limiter active on "
                    << nl << " of " << ne << " evaluations ("
                    << 100.0*nl/ne << " %)" << endl;
            }
            nLimited_ = 0;
            nEval_ = 0;
        }
    }
}


template<class CloudType>
Foam::forceSuSp Foam::LubricationForce<CloudType>::calcCoupled
(
    const typename CloudType::parcelType& p,
    const typename CloudType::parcelType::trackingData& td,
    const scalar dt,
    const scalar mass,
    const scalar Re,
    const scalar muc
) const
{
    forceSuSp value(Zero, 0.0);

    if (!yPtr_ || !nPtr_)
    {
        return value;
    }

    const label celli = p.cell();
    const vector& n = nPtr_()[celli];


    if (magSqr(n) < SMALL)
    {
        return value;
    }

    const scalar a = 0.5*p.d();

    // Gap from the particle surface to the wall, reconstructed below cell size
    const vector dx = p.position() - this->mesh().C()[celli];
    const scalar h = max(yPtr_()[celli] + (dx & n) - a, minGap_);

    const scalar lambda = min(a/h, maxFactor_);

    const vector Urel = p.U() - td.Uc();
    const scalar Un = Urel & n;

    if (approachOnly_ && Un > 0)
    {
        return value;
    }

    // Resistance coefficient of the excess over Stokes drag [kg/s]. It is
    // carried by Sp, which the parcel integrates implicitly, so the stiffness
    // of the gap closing does not set the time step. Sp is isotropic, so the
    // tangential part it introduces is removed again by an explicit term.
    const scalar k = 3.0*constant::mathematical::pi*muc*p.d()*lambda;

    value.Sp() = k;

    vector Ut = Urel - Un*n;
    vector Fcorr = k*Ut;

    nEval_++;
    if (limitByMomentum_ && dt > SMALL && mag(Ut) > SMALL)
    {
        // The correction may at most bring the tangential slip to rest; past
        // that the model degrades to an isotropic enhancement rather than
        // going unstable.
        const scalar magFmax = mass*mag(Ut)/dt;
        if (mag(Fcorr) > magFmax)
        {
            Fcorr *= magFmax/max(mag(Fcorr), VSMALL);
            nLimited_++;
        }
    }

    value.Su() = Fcorr;

    return value;
}


// ************************************************************************* //
