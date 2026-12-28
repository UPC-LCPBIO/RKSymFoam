/*---------------------------------------------------------------------------*\
License
    This file is part of RKSymFoam, published under the GNU GPL Version 3.
\*---------------------------------------------------------------------------*/

#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class CloudType>
inline Foam::scalar
Foam::WallAdhesion<CloudType>::separationWorkCoeff() const
{
    // Work to separate a sphere from a plane, per unit of particle radius,
    // from the DLVO forces between delta0 and infinity:
    //   van der Waals:   F = -A r /(6 d^2)   ->  W = -A/(6 delta0)
    //   double layer:    F = 2 pi eps eps0 r zeta^2 exp(-d/lambda)/lambda
    //                    ->  W = 2 pi eps eps0 zeta^2 exp(-delta0/lambda)
    // The attractive part binds the particle, the repulsive part releases it
    const scalar eps0 = 8.8541878128e-12;

    return
        Hamaker_/(6.0*delta0_)
      - 2.0*constant::mathematical::pi*permittivity_*eps0*sqr(zetaPotential_)
       *exp(-delta0_/debyeLength_);
}


template<class CloudType>
inline Foam::scalar Foam::WallAdhesion<CloudType>::deltaTdiff
(
    const scalar e
) const
{
    if (deltaTdiff_ >= 0)
    {
        return deltaTdiff_;
    }

    // Difference between the restitution and the compression time of a linear
    // spring-dashpot contact, normalised by the compression time:
    //   tau_r/tau_c = -ln(e)/pi * (1 + (ln(e)/pi)^2)^(-1/2) ... -> for e -> 1
    // the contact is symmetric and the difference vanishes. The limit e -> 0 is
    // bounded by one: the restitution phase then lasts at most as long as the
    // compression phase
    const scalar eb = max(min(e, 1.0 - SMALL), SMALL);
    const scalar l = -log(eb)/constant::mathematical::pi;

    return 1.0 - 1.0/sqrt(1.0 + sqr(l));
}


// ************************************************************************* //
