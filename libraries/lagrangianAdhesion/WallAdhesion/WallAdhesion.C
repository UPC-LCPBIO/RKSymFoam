/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "WallAdhesion.H"
#include "wallPolyPatch.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

template<class CloudType>
const Foam::Enum
<
    typename Foam::WallAdhesion<CloudType>::adhesionModelType
>
Foam::WallAdhesion<CloudType>::adhesionModelTypeNames_
({
    { adhesionModelType::amHardSphere, "hardSphere" },
    { adhesionModelType::amDLVO, "DLVO" },
});


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

template<class CloudType>
void Foam::WallAdhesion<CloudType>::writeFileHeader(Ostream& os)
{
    PatchInteractionModel<CloudType>::writeFileHeader(os);

    forAll(nEscape_, patchi)
    {
        const word patchName(patchData_[patchi].patchName());

        forAll(nEscape_[patchi], injectori)
        {
            const word suffix = Foam::name(injectori);
            this->writeTabbed(os, patchName + "_nEscape_" + suffix);
            this->writeTabbed(os, patchName + "_massEscape_" + suffix);
            this->writeTabbed(os, patchName + "_nStick_" + suffix);
            this->writeTabbed(os, patchName + "_massStick_" + suffix);
            this->writeTabbed(os, patchName + "_nRebound_" + suffix);
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class CloudType>
Foam::WallAdhesion<CloudType>::WallAdhesion
(
    const dictionary& dict,
    CloudType& cloud
)
:
    PatchInteractionModel<CloudType>(dict, cloud, typeName),
    patchData_(cloud.mesh(), this->coeffDict()),
    patchInteraction_(patchData_.size()),
    patchAdhesion_(patchData_.size(), false),
    adhesionModel_
    (
        adhesionModelTypeNames_.get("adhesionModel", this->coeffDict())
    ),
    Hamaker_(0.0),
    delta0_(0.0),
    Ehat_(0.0),
    C_(0.0),
    deltaTdiff_(-1.0),
    debyeLength_(0.0),
    zetaPotential_(0.0),
    permittivity_(0.0),
    adhesionThreshold_(0.0),
    nEscape_(patchData_.size()),
    massEscape_(nEscape_.size()),
    nStick_(nEscape_.size()),
    massStick_(nEscape_.size()),
    nRebound_(nEscape_.size()),
    writeFields_(this->coeffDict().getOrDefault("writeFields", false)),
    injIdToIndex_(),
    massEscapePtr_(nullptr),
    massStickPtr_(nullptr)
{
    // The Hamaker constant and the separation are shared by both models
    Hamaker_ = this->coeffDict().getScalar("Hamaker");
    delta0_ = this->coeffDict().getScalar("delta0");

    if (Hamaker_ < 0 || delta0_ <= 0)
    {
        FatalErrorInFunction
            << "Hamaker has to be positive or zero and delta0 positive, given "
            << Hamaker_ << " and " << delta0_
            << exit(FatalError);
    }

    switch (adhesionModel_)
    {
        case amHardSphere:
        {
            Ehat_ = this->coeffDict().getScalar("Ehat");
            C_ = this->coeffDict().getScalar("C");
            deltaTdiff_ =
                this->coeffDict().template getOrDefault<scalar>("deltaTdiff", -1.0);
            break;
        }
        case amDLVO:
        {
            debyeLength_ = this->coeffDict().getScalar("debyeLength");
            zetaPotential_ = this->coeffDict().getScalar("zetaPotential");
            permittivity_ = this->coeffDict().getScalar("permittivity");
            adhesionThreshold_ =
                this->coeffDict().template getOrDefault<scalar>("adhesionThreshold", 1.0);

            if (separationWorkCoeff() <= 0)
            {
                WarningInFunction
                    << "The double-layer repulsion exceeds the van der Waals "
                    << "attraction at delta0: no particle will deposit on an "
                    << "adhesion patch" << endl;
            }
            break;
        }
    }

    if (writeFields_)
    {
        Info<< "    Interaction fields will be written to "
            << this->owner().name() << ":massEscape and "
            << this->owner().name() << ":massStick" << endl;

        (void)massEscape();
        (void)massStick();
    }

    // Determine the number of injectors and the injector mapping
    label nInjectors = 0;
    if (this->coeffDict().getOrDefault("outputByInjectorId", false))
    {
        for (const auto& inj : cloud.injectors())
        {
            injIdToIndex_.insert(inj.injectorID(), nInjectors++);
        }
    }

    if (injIdToIndex_.empty())
    {
        nInjectors = 1;
    }

    forAll(patchData_, patchi)
    {
        const word interactionTypeName
        (
            patchData_[patchi].interactionTypeName()
        );

        // "adhesion" is this model's own type, the others are the standard ones
        patchAdhesion_[patchi] = (interactionTypeName == "adhesion");

        patchInteraction_[patchi] =
            patchAdhesion_[patchi]
          ? PatchInteractionModel<CloudType>::itRebound
          : this->wordToInteractionType(interactionTypeName);

        if
        (
            patchInteraction_[patchi]
         == PatchInteractionModel<CloudType>::itOther
        )
        {
            FatalErrorInFunction
                << "Unknown patch interaction type " << interactionTypeName
                << " for patch " << patchData_[patchi].patchName()
                << ". Valid selections are: adhesion and "
                << this->PatchInteractionModel<CloudType>::interactionTypeNames_
                << nl << exit(FatalError);
        }

        nEscape_[patchi].setSize(nInjectors, Zero);
        massEscape_[patchi].setSize(nInjectors, Zero);
        nStick_[patchi].setSize(nInjectors, Zero);
        massStick_[patchi].setSize(nInjectors, Zero);
        nRebound_[patchi].setSize(nInjectors, Zero);
    }
}


template<class CloudType>
Foam::WallAdhesion<CloudType>::WallAdhesion
(
    const WallAdhesion<CloudType>& pim
)
:
    PatchInteractionModel<CloudType>(pim),
    patchData_(pim.patchData_),
    patchInteraction_(pim.patchInteraction_),
    patchAdhesion_(pim.patchAdhesion_),
    adhesionModel_(pim.adhesionModel_),
    Hamaker_(pim.Hamaker_),
    delta0_(pim.delta0_),
    Ehat_(pim.Ehat_),
    C_(pim.C_),
    deltaTdiff_(pim.deltaTdiff_),
    debyeLength_(pim.debyeLength_),
    zetaPotential_(pim.zetaPotential_),
    permittivity_(pim.permittivity_),
    adhesionThreshold_(pim.adhesionThreshold_),
    nEscape_(pim.nEscape_),
    massEscape_(pim.massEscape_),
    nStick_(pim.nStick_),
    massStick_(pim.massStick_),
    nRebound_(pim.nRebound_),
    writeFields_(pim.writeFields_),
    injIdToIndex_(pim.injIdToIndex_),
    massEscapePtr_(nullptr),
    massStickPtr_(nullptr)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
Foam::volScalarField& Foam::WallAdhesion<CloudType>::massEscape()
{
    if (!massEscapePtr_)
    {
        const fvMesh& mesh = this->owner().mesh();

        massEscapePtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":massEscape",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimMass, Zero)
            )
        );
    }

    return *massEscapePtr_;
}


template<class CloudType>
Foam::volScalarField& Foam::WallAdhesion<CloudType>::massStick()
{
    if (!massStickPtr_)
    {
        const fvMesh& mesh = this->owner().mesh();

        massStickPtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    this->owner().name() + ":massStick",
                    mesh.time().timeName(),
                    mesh,
                    IOobject::READ_IF_PRESENT,
                    IOobject::AUTO_WRITE
                ),
                mesh,
                dimensionedScalar(dimMass, Zero)
            )
        );
    }

    return *massStickPtr_;
}


template<class CloudType>
bool Foam::WallAdhesion<CloudType>::deposits
(
    const typename CloudType::parcelType& p,
    const scalar Un,
    const scalar e
) const
{
    // Un is the normal velocity towards the wall, positive, of one particle;
    // nParticle is not involved, the collision is that of a single particle
    const scalar r = 0.5*p.d();
    const scalar m = p.mass();

    switch (adhesionModel_)
    {
        case amHardSphere:
        {
            // Rebound impulse of the hard-sphere model
            const scalar Jr = (1.0 + e)*m*Un;

            // Adhesive impulse: the van der Waals force at the equilibrium
            // separation, A r/(6 delta0^2), acting over the difference between
            // the restitution and the compression time. The Hertzian contact
            // time scales as (m^2/(r Ehat^2 Un))^(1/5)
            const scalar tauC =
                pow(sqr(m)/(r*sqr(Ehat_)*max(Un, ROOTVSMALL)), 0.2);

            const scalar Ja =
                C_*Hamaker_*r/(6.0*sqr(delta0_))*tauC*deltaTdiff(e);

            return Ja > Jr;
        }
        case amDLVO:
        {
            // Work to separate the particle from the wall against the DLVO
            // forces, against its normal kinetic energy
            const scalar W = separationWorkCoeff()*r;
            const scalar Ek = 0.5*m*sqr(Un);

            return adhesionThreshold_*W > Ek;
        }
    }

    return false;
}


template<class CloudType>
bool Foam::WallAdhesion<CloudType>::correct
(
    typename CloudType::parcelType& p,
    const polyPatch& pp,
    bool& keepParticle
)
{
    const label patchi = patchData_.applyToPatch(pp.index());

    if (patchi < 0)
    {
        return false;
    }

    vector& U = p.U();

    // Location for storing the stats
    const label idx =
    (
        injIdToIndex_.size()
      ? injIdToIndex_.lookup(p.typeId(), 0)
      : 0
    );

    const scalar dm = p.nParticle()*p.mass();

    // Recorded on deposition, for both the adhesion model and itStick
    auto stick = [&]()
    {
        keepParticle = true;
        p.active(false);
        U = Zero;

        nStick_[patchi][idx]++;
        massStick_[patchi][idx] += dm;

        if (writeFields_)
        {
            massStick().boundaryFieldRef()[pp.index()][pp.whichFace(p.face())]
                += dm;
        }
    };

    switch (patchInteraction_[patchi])
    {
        case PatchInteractionModel<CloudType>::itNone:
        {
            return false;
        }
        case PatchInteractionModel<CloudType>::itEscape:
        {
            keepParticle = false;
            p.active(false);
            U = Zero;

            nEscape_[patchi][idx]++;
            massEscape_[patchi][idx] += dm;

            if (writeFields_)
            {
                massEscape().boundaryFieldRef()
                    [pp.index()][pp.whichFace(p.face())] += dm;
            }
            break;
        }
        case PatchInteractionModel<CloudType>::itStick:
        {
            stick();
            break;
        }
        case PatchInteractionModel<CloudType>::itRebound:
        {
            keepParticle = true;
            p.active(true);

            vector nw;
            vector Up;

            this->owner().patchData(p, pp, nw, Up);

            // Motion relative to the patch velocity
            U -= Up;

            if (mag(Up) > 0 && mag(U) < this->Urmax())
            {
                WarningInFunction
                    << "Particle U the same as patch "
                    << "    The particle has been removed" << nl << endl;

                keepParticle = false;
                p.active(false);
                U = Zero;
                break;
            }

            // nw points out of the domain, so Un > 0 for a particle moving
            // towards the wall
            const scalar Un = U & nw;
            const vector Ut = U - Un*nw;

            const scalar e = patchData_[patchi].e();

            if (patchAdhesion_[patchi] && Un > 0 && deposits(p, Un, e))
            {
                // Restore the absolute velocity before it is set to zero
                U += Up;

                stick();
                break;
            }

            if (Un > 0)
            {
                U -= (1.0 + e)*Un*nw;

                if (patchAdhesion_[patchi])
                {
                    nRebound_[patchi][idx]++;
                }
            }

            U -= patchData_[patchi].mu()*Ut;

            // Return velocity to global space
            U += Up;

            break;
        }
        default:
        {
            FatalErrorInFunction
                << "Unknown interaction type "
                << patchData_[patchi].interactionTypeName()
                << " for patch " << patchData_[patchi].patchName()
                << abort(FatalError);
        }
    }

    return true;
}


template<class CloudType>
#if OPENFOAM >= 2306
void Foam::WallAdhesion<CloudType>::info()
#else
void Foam::WallAdhesion<CloudType>::info(Ostream& os)
#endif
{
    #if OPENFOAM >= 2306
    PatchInteractionModel<CloudType>::info();
    Ostream& os = Info;
    #else
    PatchInteractionModel<CloudType>::info(os);
    #endif

    // Retrieve any stored data
    labelListList npe0(patchData_.size());
    scalarListList mpe0(patchData_.size());
    labelListList nps0(patchData_.size());
    scalarListList mps0(patchData_.size());
    labelListList npr0(patchData_.size());

    forAll(patchData_, patchi)
    {
        const label lsd = nEscape_[patchi].size();
        npe0[patchi].setSize(lsd, Zero);
        mpe0[patchi].setSize(lsd, Zero);
        nps0[patchi].setSize(lsd, Zero);
        mps0[patchi].setSize(lsd, Zero);
        npr0[patchi].setSize(lsd, Zero);
    }

    this->getModelProperty("nEscape", npe0);
    this->getModelProperty("massEscape", mpe0);
    this->getModelProperty("nStick", nps0);
    this->getModelProperty("massStick", mps0);
    this->getModelProperty("nRebound", npr0);

    // Accumulate current data
    labelListList npe(nEscape_);
    labelListList nps(nStick_);
    labelListList npr(nRebound_);
    scalarListList mpe(massEscape_);
    scalarListList mps(massStick_);

    forAll(npe, i)
    {
        Pstream::listCombineReduce(npe[i], plusEqOp<label>());
        Pstream::listCombineReduce(nps[i], plusEqOp<label>());
        Pstream::listCombineReduce(npr[i], plusEqOp<label>());
        Pstream::listCombineReduce(mpe[i], plusEqOp<scalar>());
        Pstream::listCombineReduce(mps[i], plusEqOp<scalar>());

        npe[i] = npe[i] + npe0[i];
        nps[i] = nps[i] + nps0[i];
        npr[i] = npr[i] + npr0[i];
        mpe[i] = mpe[i] + mpe0[i];
        mps[i] = mps[i] + mps0[i];
    }

    forAll(patchData_, patchi)
    {
        const word patchName(patchData_[patchi].patchName());

        forAll(npe[patchi], indexi)
        {
            os  << "    Parcel fate: patch " << patchName
                << " (number, mass)" << nl
                << "      - escape                      = "
                << npe[patchi][indexi] << ", " << mpe[patchi][indexi] << nl
                << "      - stick                       = "
                << nps[patchi][indexi] << ", " << mps[patchi][indexi] << nl;

            if (patchAdhesion_[patchi])
            {
                os  << "      - rebound (adhesion)          = "
                    << npr[patchi][indexi] << nl;
            }

            this->file()
                << tab << npe[patchi][indexi] << tab << mpe[patchi][indexi]
                << tab << nps[patchi][indexi] << tab << mps[patchi][indexi]
                << tab << npr[patchi][indexi];
        }
    }

    this->file() << endl;

    if (this->writeTime())
    {
        this->setModelProperty("nEscape", npe);
        this->setModelProperty("massEscape", mpe);
        this->setModelProperty("nStick", nps);
        this->setModelProperty("massStick", mps);
        this->setModelProperty("nRebound", npr);

        nEscape_ = Zero;
        massEscape_ = Zero;
        nStick_ = Zero;
        massStick_ = Zero;
        nRebound_ = Zero;
    }
}


// ************************************************************************* //
