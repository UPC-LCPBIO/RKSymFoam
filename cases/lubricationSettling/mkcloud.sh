#!/bin/bash
# mkcloud.sh <lubricationOn 0|1> <d_um> <y0_um>
on=$1; d=$2; y0=$3
if [ "$on" = 1 ]; then
  forces='        sphereDrag;
        gravity;
        lubrication
        {
            minGap      1e-9;
            maxFactor   1e4;
        }'
else
  forces='        sphereDrag;
        gravity;'
fi
cat > constant/kinematicCloudProperties <<E
FoamFile
{
  version 2.0; format ascii; class dictionary; object kinematicCloudProperties;
}

solution
{
    active          true;
    coupled         false;
    transient       yes;
    cellValueSourceCorrection off;
    maxCo           0.1;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes   { U Euler; }
    sourceTerms { schemes { U semiImplicit 1; } }
}

constantProperties
{
    rho0            895;
    youngsModulus   1e9;
    poissonsRatio   0.35;
}

subModels
{
    particleForces
    {
$forces
    }
    injectionModels
    {
        one
        {
            type            manualInjection;
            massTotal       0;
            parcelBasisType fixed;
            nParticle       1;
            SOI             0;
            positionsFile   "particlePositions";
            U0              (0 0 0);
            sizeDistribution { type fixedValue; fixedValueDistribution { value ${d}e-6; } }
        }
    }
    dispersionModel none;
    patchInteractionModel localInteraction;
    localInteractionCoeffs
    {
        writeFields     no;

        patches
        (
            "floor"         { type stick;  }
            "(top|sides)"   { type escape; }
        );
    }
    heatTransferModel none;
    surfaceFilmModel  none;
    stochasticCollisionModel none;
    collisionModel    none;
}
cloudFunctions {}
E
cat > constant/particlePositions <<E
FoamFile
{
  version 2.0; format ascii; class vectorField; object particlePositions;
}

1
(
(1e-4 ${y0}e-6 1e-4)
)
E
