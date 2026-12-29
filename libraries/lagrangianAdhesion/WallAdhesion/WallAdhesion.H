/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.

Class
    Foam::WallAdhesion

Description
    Patch interaction model in which the fate of a particle hitting a wall,
    deposition or rebound, follows from an adhesion model instead of being
    prescribed. For patches of type "adhesion" the model is selected by
    adhesionModel, the other types are those of localInteraction.

    With r the particle radius, m the mass of one particle, Un > 0 its normal
    velocity relative to the wall and e the normal restitution coefficient:

    - hardSphere: deposition if the adhesive impulse per unit mass exceeds the
      rebound velocity,

          C (Ehat^2/(m^3 Un))^(1/5) (Hamaker/delta0^2) r^(4/5) deltaTdiff > e Un

      The left-hand side is a van der Waals force ~ Hamaker r/delta0^2 acting
      during a Hertzian contact time ~ (m^2 Ehat^2/(r Un))^(1/5). Ehat is
      therefore an effective compliance [1/Pa], for example
      (1 - nup^2)/Ep + (1 - nuw^2)/Ew, and not an elastic modulus.
      A momentum-based model of this kind is presented in

          Almohammed, N., & Breuer, M. (2016). Modeling and simulation of
          particle-wall adhesion of aerosol particles in particle-laden
          turbulent flows. International Journal of Multiphase Flow, 85,
          142-156.

    - DLVO: deposition if the adhesive energy exceeds a multiple of the normal
      kinetic energy,

          (Fvdw - Fedl) r > adhesionThreshold m Un^2/2

      with the van der Waals and double-layer forces at separation delta0,

          Fvdw = Hamaker r/(6 delta0^2)
          Fedl = 4 pi permittivity eps0 r zetaPotential^2
                 exp(-delta0/debyeLength)/debyeLength

      The energy is estimated as force times particle radius. This is a
      modelling choice of the original implementation, and much larger than the
      work of the van der Waals force, which is Fvdw delta0.

    Both criteria are equivalent to Un < Ucrit, a critical velocity. A particle
    that does not deposit rebounds with e and mu of the patch. In the hardSphere
    model its normal velocity is

        Un' = e sqrt(Un^2 - Ucrit^2)

    the energy balance of Wall et al. (1990), Aerosol Sci. Technol. 12, 926-946,
    in which the loss to adhesion does not depend on the impact velocity. In the
    DLVO model it is e Un, the loss to adhesion is not modelled.

    Both models originate from types stickA and stickB of a modified
    localInteraction. See the README for the differences.

SourceFiles
    WallAdhesion.C

\*---------------------------------------------------------------------------*/

#ifndef WallAdhesion_H
#define WallAdhesion_H

#include "PatchInteractionModel.H"
#include "patchInteractionDataList.H"
#include "Enum.H"
#include "Switch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class WallAdhesion Declaration
\*---------------------------------------------------------------------------*/

template<class CloudType>
class WallAdhesion
:
    public PatchInteractionModel<CloudType>
{
public:

    //- Adhesion models
    enum adhesionModelType
    {
        amHardSphere,
        amDLVO
    };

    static const Enum<adhesionModelType> adhesionModelTypeNames_;


private:

    // Private Data

        //- List of participating patches
        const patchInteractionDataList patchData_;

        //- Interaction type of each patch, "adhesion" stored as itOther
        List<typename PatchInteractionModel<CloudType>::interactionType>
            patchInteraction_;

        //- Whether the patch applies the adhesion model
        boolList patchAdhesion_;

        //- Selected adhesion model
        const adhesionModelType adhesionModel_;


        // Coefficients of the hard-sphere model

            //- Hamaker constant [J]
            scalar Hamaker_;

            //- Equilibrium separation distance [m]
            scalar delta0_;

            //- Effective compliance [1/Pa]
            scalar Ehat_;

            //- Proportionality constant of the adhesive impulse [-]
            scalar C_;

            //- Dimensionless time difference of the contact [-]
            scalar deltaTdiff_;


        // Coefficients of the DLVO model

            //- Debye length [m]
            scalar debyeLength_;

            //- Zeta potential [V]
            scalar zetaPotential_;

            //- Relative permittivity of the fluid [-]
            scalar permittivity_;

            //- Ratio of adhesive to normal kinetic energy above which the
            //  particle deposits [-]
            scalar adhesionThreshold_;


        // Bookkeeping for particle fates, per patch and injector

            //- Number and mass of parcels escaped
            List<List<label>> nEscape_;
            List<List<scalar>> massEscape_;

            //- Number and mass of parcels stuck to patches
            List<List<label>> nStick_;
            List<List<scalar>> massStick_;

            //- Number of parcels that rebounded from an adhesion patch
            List<List<label>> nRebound_;

        //- Flag to output data as fields
        bool writeFields_;

        //- InjectorId to index map
        Map<label> injIdToIndex_;

        //- Mass escape and mass stick fields
        autoPtr<volScalarField> massEscapePtr_;
        autoPtr<volScalarField> massStickPtr_;


    // Private Member Functions

        //- Normal velocity below which the particle deposits
        scalar criticalVelocity
        (
            const typename CloudType::parcelType& p,
            const scalar e
        ) const;


protected:

    // Protected Member Functions

        //- Output file header information
        virtual void writeFileHeader(Ostream& os);


public:

    //- Runtime type information
    TypeName("wallAdhesion");


    // Constructors

        //- Construct from dictionary
        WallAdhesion(const dictionary& dict, CloudType& owner);

        //- Construct copy from owner cloud and patch interaction model
        WallAdhesion(const WallAdhesion<CloudType>& pim);

        //- Construct and return a clone using supplied owner cloud
        virtual autoPtr<PatchInteractionModel<CloudType>> clone() const
        {
            return autoPtr<PatchInteractionModel<CloudType>>
            (
                new WallAdhesion<CloudType>(*this)
            );
        }


    //- Destructor
    virtual ~WallAdhesion() = default;


    // Member Functions

        //- Return access to the massEscape field
        volScalarField& massEscape();

        //- Return access to the massStick field
        volScalarField& massStick();

        //- Apply velocity correction
        //  Returns true if particle remains in same cell
        virtual bool correct
        (
            typename CloudType::parcelType& p,
            const polyPatch& pp,
            bool& keepParticle
        );

        //- Write patch interaction info
        #if OPENFOAM >= 2306
        virtual void info();
        #else
        virtual void info(Ostream& os);
        #endif
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "WallAdhesion.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
