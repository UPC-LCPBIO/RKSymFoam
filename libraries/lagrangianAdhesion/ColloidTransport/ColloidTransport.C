/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "ColloidTransport.H"
#include "wallDist.H"
#include "fvcGrad.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::ColloidTransport<CloudType>::ColloidTransport
(
    const dictionary& dict,
    CloudType& owner,
    const word& modelName
)
:
    CloudFunctionObject<CloudType>(dict, owner, modelName, typeName),
    T_(this->coeffDict().getScalar("T")),
    Hamaker_(this->coeffDict().getScalar("Hamaker")),
    lambda_(this->coeffDict().getOrDefault("lambda", scalar(1e-7))),
    contactGap_(this->coeffDict().getOrDefault("contactGap", scalar(1e-9))),
    gapStep_(this->coeffDict().getOrDefault("gapStep", scalar(0.2))),
    retardation_(this->coeffDict().getOrDefault("retardation", true)),
    steadyFlow_(this->coeffDict().getOrDefault("steadyFlow", false)),
    yPtr_(nullptr),
    nPtr_(nullptr),
    UInterpPtr_(nullptr),
    osPtr_(nullptr),
    nDeposited_(0)
{
    if (T_ < 0 || Hamaker_ < 0 || contactGap_ <= 0 || gapStep_ <= 0)
    {
        FatalErrorInFunction
            << "T and Hamaker have to be positive or zero, contactGap and"
            << " gapStep positive" << exit(FatalError);
    }

    if (owner.solution().maxCo() < 1)
    {
        FatalErrorInFunction
            << "colloidTransport needs maxCo 1 in the solution dictionary of"
            << " the cloud" << exit(FatalError);
    }
}


template<class CloudType>
Foam::ColloidTransport<CloudType>::ColloidTransport
(
    const ColloidTransport<CloudType>& ct
)
:
    CloudFunctionObject<CloudType>(ct),
    T_(ct.T_),
    Hamaker_(ct.Hamaker_),
    lambda_(ct.lambda_),
    contactGap_(ct.contactGap_),
    gapStep_(ct.gapStep_),
    retardation_(ct.retardation_),
    steadyFlow_(ct.steadyFlow_),
    yPtr_(nullptr),
    nPtr_(nullptr),
    UInterpPtr_(nullptr),
    osPtr_(nullptr),
    nDeposited_(ct.nDeposited_)
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

template<class CloudType>
bool Foam::ColloidTransport<CloudType>::displacement
(
    const parcelType& p,
    const scalar dt,
    vector& dx
)
{
    Random& rnd = this->owner().rndGen();

    const label celli = p.cell();
    const vector pos(p.position());
    const vector& n = nPtr_()[celli];

    const scalar a = 0.5*p.d();
    const scalar kT = 1.380649e-23*T_;
    const scalar mob =
        1.0/(6.0*constant::mathematical::pi*this->owner().mu()[celli]*a);
    const scalar D0 = kT*mob;

    const vector Fg
    (
        this->owner().g().value()
       *p.volume()*(p.rho() - this->owner().rho()[celli])
    );
    const scalar Fgn = Fg & n;
    const vector Ugt(mob*(Fg - Fgn*n));

    const vector Uf
    (
        UInterpPtr_().interpolate(p.coordinates(), p.currentTetIndices())
    );
    const scalar un = Uf & n;
    const vector ut(Uf - un*n);

    // Contact is recognised below contactGap, also if the particle starts there
    const scalar y0 =
        max(yPtr_()[celli] + ((pos - this->owner().mesh().C()[celli]) & n), a);

    scalar h = y0 - a;
    scalar t = 0;
    dx = Zero;

    while (h > contactGap_ && t < dt)
    {
        const scalar y = a + h;
        const scalar H = h/a;
        const scalar q = a/y;

        scalar f1 = 1, df1 = 0, f3 = 1, f4 = 1, f12 = 1;

        if (retardation_)
        {
            const scalar N = 6*H*H + 2*H;
            const scalar M = 6*H*H + 9*H + 2;
            f1 = N/M;
            df1 = ((12*H + 2)*M - N*(12*H + 9))/(M*M*a);
            f3 = 1 - 5.0/16.0*pow3(q);
            f4 = 1 - 9.0/16.0*q + pow3(q)/8.0 - 45.0/256.0*pow4(q)
               - pow5(q)/16.0;
            f12 = 1 - pow(q, 3.23);
        }

        const scalar s = 14*h/lambda_;
        const scalar Fvdw = Hamaker_*a/6.0*(1 + 2*s)/sqr(h*(1 + s));

        // Close to the wall the normal velocity of the fluid is quadratic and
        // its tangential velocity linear in y
        const scalar r = y/y0;
        const scalar vn = mob*f1*(Fgn - Fvdw) + f12*un*r*r + D0*df1;
        const scalar D = D0*f1;

        scalar dts = min(dt - t, gapStep_*h/(mag(vn) + VSMALL));
        if (D > 0)
        {
            dts = min(dts, sqr(gapStep_*h)/(2*D));
        }

        dx += (f3*r*ut + f4*Ugt)*dts;
        h += vn*dts;

        if (D > 0)
        {
            h += sqrt(2*D*dts)*rnd.GaussNormal<scalar>();

            vector xi
            (
                rnd.GaussNormal<scalar>(),
                rnd.GaussNormal<scalar>(),
                rnd.GaussNormal<scalar>()
            );
            dx += sqrt(2*D0*f4*dts)*(xi - (xi & n)*n);
        }

        // Avoid a last substep of the size of the round-off error
        t += dts;
        if (dt - t < 1e-9*dt) break;
    }

    dx += (max(h, scalar(0)) + a - y0)*n;

    return h <= contactGap_;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
void Foam::ColloidTransport<CloudType>::preEvolve
(
    const typename parcelType::trackingData& td
)
{
    const fvMesh& mesh = this->owner().mesh();

    if (this->owner().forces().size())
    {
        FatalErrorInFunction
            << "colloidTransport replaces the particleForces, which have to be"
            << " empty" << exit(FatalError);
    }

    if (!yPtr_)
    {
        yPtr_.reset(new volScalarField("colloidY", wallDist::New(mesh).y()));

        tmp<volVectorField> tn(fvc::grad(yPtr_()));
        tn.ref().rename("colloidN");
        forAll(tn(), celli)
        {
            vector& n = tn.ref()[celli];
            n /= max(mag(n), SMALL);
        }
        nPtr_.reset(new volVectorField("colloidN", tn));
    }

    if (!UInterpPtr_ || !steadyFlow_)
    {
        UInterpPtr_ = interpolation<vector>::New("cellPoint", this->owner().U());
    }

    CloudFunctionObject<CloudType>::preEvolve(td);
}


template<class CloudType>
void Foam::ColloidTransport<CloudType>::postEvolve
(
    const typename parcelType::trackingData& td
)
{
    Info<< "    Colloids deposited              = "
        << returnReduce(nDeposited_, sumOp<label>()) << endl;

    if (osPtr_)
    {
        osPtr_().flush();
    }

    CloudFunctionObject<CloudType>::postEvolve(td);
}


template<class CloudType>
bool Foam::ColloidTransport<CloudType>::postMove
(
    parcelType& p,
    const scalar dt,
    const point& position0,
    const typename parcelType::trackingData& td
)
{
    // The velocity is that of a whole time step, set at the end of the previous
    if (!td.keepParticle || !p.active() || p.stepFraction() < 1 - 1e-9)
    {
        return td.keepParticle;
    }

    const scalar deltaT = this->owner().db().time().deltaTValue();

    vector dx;
    if (displacement(p, deltaT, dx))
    {
        if (!osPtr_)
        {
            mkDir(this->writeTimeDir());
            osPtr_.reset
            (
                new OFstream
                (
                    this->writeTimeDir()/"deposits"
                  + (Pstream::parRun() ? Foam::name(Pstream::myProcNo()) : "")
                  + ".dat"
                )
            );
            osPtr_() << "# time x y z d" << nl;
        }

        const vector x(p.position() + dx);
        osPtr_()
            << this->owner().db().time().value() << token::SPACE
            << x.x() << token::SPACE << x.y() << token::SPACE << x.z()
            << token::SPACE << p.d() << nl;

        nDeposited_++;
        p.active(false);
        p.U() = Zero;
    }
    else
    {
        p.U() = dx/deltaT;
    }

    return true;
}


// ************************************************************************* //
