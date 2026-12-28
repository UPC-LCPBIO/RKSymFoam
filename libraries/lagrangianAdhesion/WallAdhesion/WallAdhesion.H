/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.

Class
    Foam::WallAdhesion

Description
    Patch interaction model in which the fate of a particle hitting a wall,
    deposition or rebound, follows from an adhesion model instead of being
    prescribed. Two models are available, selected by adhesionModel:

    - hardSphere: the adhesive impulse of the extended hard-sphere model is
      compared with the rebound impulse. See

          Kosinski, P., & Hoffmann, A. C. (2009). Extension of the hard-sphere
          particle-wall collision model to account for particle deposition.
          Physical Review E, 79(6), 061302.

          Almohammed, N., & Breuer, M. (2016). Modeling and simulation of
          particle-wall adhesion of aerosol particles in particle-laden
          turbulent flows. International Journal of Multiphase Flow, 85,
          142-156.

      The particle deposits when the adhesive impulse exceeds the rebound
      impulse of the hard-sphere model,

          C (A/delta0^2) r^(4/5) (m^-3 Ehat^2 |Un|)^(1/5) dTau > (1 + e) m |Un|

      with r the particle radius, m its mass, Un the normal relative velocity,
      A the Hamaker constant, delta0 the equilibrium separation, Ehat the
      effective elasticity, e the normal restitution coefficient and dTau the
      dimensionless difference between the restitution and the compression
      time, which is a function of e.

    - DLVO: the work needed to separate the particle from the wall against the
      DLVO forces, van der Waals attraction plus electrostatic double-layer
      repulsion, is compared with its normal kinetic energy. See

          Ramezanpour, A., et al. (2019), and the DLVO theory, e.g.
          Israelachvili, J. N. (2011). Intermolecular and surface forces.

      The particle deposits when

          adhesionThreshold * W_sep > 0.5 m Un^2

      Both models fall back on the rebound of StandardWallInteraction when the
      particle does not deposit, with the restitution and friction coefficients
      of the patch.

      The interactionType of a patch is the same as in LocalInteraction, with
      the addition of "adhesion", for which the model above is applied.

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

            //- Effective elasticity, Ehat = 4/3 E* [Pa]
            scalar Ehat_;

            //- Proportionality constant of the adhesive impulse [-]
            scalar C_;

            //- Dimensionless difference between the restitution and the
            //  compression time, negative to evaluate it from e [-]
            scalar deltaTdiff_;


        // Coefficients of the DLVO model

            //- Debye length [m]
            scalar debyeLength_;

            //- Zeta potential [V]
            scalar zetaPotential_;

            //- Relative permittivity of the fluid [-]
            scalar permittivity_;

            //- Ratio of the separation work to the kinetic energy above which
            //  the particle deposits [-]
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

        //- Separation work per unit of particle radius of the DLVO forces,
        //  integrated from the equilibrium separation to infinity [J/m]
        inline scalar separationWorkCoeff() const;

        //- Dimensionless time difference of the hard-sphere model, from the
        //  normal restitution coefficient
        inline scalar deltaTdiff(const scalar e) const;

        //- Whether the particle deposits, from the adhesion model
        bool deposits
        (
            const typename CloudType::parcelType& p,
            const scalar Un,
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

#include "WallAdhesionI.H"

#ifdef NoRepository
    #include "WallAdhesion.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
