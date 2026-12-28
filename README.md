# RKSymFoam

This code contains slightly adjusted versions of the solvers used in the
paper "A symmetry-preserving second-order time-accurate PISO-based
method." by E.M.J. Komen, J.A. Hopman, E.M.A. Frederix, F.X. Trias and
R.W.C.P.  Verstappen. One notable adjustment is made in the pressure
gradient interpolation to follow the paper "On a symmetry-preserving 
unconditionally stable projection method on collocated unstructured grids 
for incompressible flows" by D. Santos, J.A. Hopman, C.D. Pérez-Segarra, 
F.X. Trias. The pseudo-symplectic Runge-Kutta integrators included in this
work are extracted from the paper "Explicit Runge-Kutta schemes for 
incompressible flow with improved energy-conservation properties." by 
F. Capuano, G. Coppola, L. Rández, and L. de Luca. For a description of 
the method, please refer to these papers. 

## RKSymFoam with LES

A separate branch RKSymLES is created for a version of RKSymFoam which 
supports the usage of LES models. Models that are readily available in
OpenFOAM are supported by this solver.

## RKSymProjFoam

A projection variant of RKSymFoam, in applications/solvers/RKSymProjFoam, with
the same spatial discretisation and Runge-Kutta library. For explicit schemes it
gives the same solution as RKSymFoam. The differences are:

* Implicit terms are solved for, followed by one constant-coefficient Poisson
equation per stage. Entry nInner is not used
* DIRK schemes extrapolate the convecting flux in time, which gives second
order with nOuter 1. Use "phiExtrapolation no;" to switch off
* Non-zero and time-varying prescribed pressures are taken into account
* The IMEX schemes (Ascher\*) are recommended if the viscous time step
restriction matters, e.g. on wall-refined meshes. The matrix for U is then
symmetric, such that a symmetric solver has to be chosen (e.g. PCG with DIC)
* The initial p has to be consistent with the prescribed values on its patches
* As in RKSymFoam, no non-orthogonal correction is applied by default. The
operators are then symmetric, but the solution does not converge to the exact one
on non-orthogonal meshes (e.g. 3% error in the flow rate in a pipe with an O-grid
mesh). With "nonOrthogonalCorrection yes;" the correction is applied, repeated
nNonOrthogonalCorrectors times (default 1) per linear solve

The test case is cases/womersleyChannel, pulsatile channel flow driven by a
time-varying prescribed pressure, with an analytical solution.

## RKSymMagFoam

An extension of RKSymFoam to handle magnetohydrodynamic flows at low 
magnetic Reynolds numbers is added in applications/solvers/RKSymMagFoam.
This solver also includes a method to measure the checkerboard effect and,
if desirable, use this measurement to dynamically counter-act the problem.
This method is described in "Quantifying the checkerboard problem to 
reduce numerical dissipation" by J.A. Hopman, D. Santos, À. 
Alsalti-Baldellou, J. Rigola and F.X. Trias. A tutorial case for laminar 
magnetohydrodynamic duct flows are available in cases/laminarMHDDuct, 
where a separate README is available with more info.

## Lagrangian particles and particle-wall adhesion

Both RKSymFoam and RKSymProjFoam carry a Lagrangian cloud
(basicKinematicCollidingCloud) of OpenFOAM's own lagrangianIntermediate
library, which is evolved after the flow has been advanced over the time step.
The cloud is one-way coupled unless "coupled true;" is set in its solution
dictionary, in which case the density rho has to be given in
constant/transportProperties and the momentum of the particles is added to the
momentum equation of every stage. A cloud other than kinematicCloud is selected
with the -cloud option.

In libraries/lagrangianAdhesion a patch interaction model wallAdhesion is added,
in which the fate of a particle hitting a wall, deposition or rebound, follows
from an adhesion model instead of being prescribed. The patches are given as in
localInteraction, with the extra interactionType "adhesion", and the model is
selected with adhesionModel:

* hardSphere: the adhesive impulse of the extended hard-sphere model, from the
Hamaker constant, the equilibrium separation delta0, the effective elasticity
Ehat and the Hertzian contact time, is compared with the rebound impulse
(Kosinski & Hoffmann 2009; Almohammed & Breuer 2016)
* DLVO: the work needed to separate the particle from the wall against the van
der Waals attraction and the double-layer repulsion is compared with its normal
kinetic energy

A particle that does not deposit rebounds with the restitution and friction
coefficients of its patch. The model is registered for the kinematic, colliding
and MPPIC clouds, so it is available to any solver that links the library, and
it needs no change to OpenFOAM's own sources.

The models were taken from a version of the solver that modified OpenFOAM's
lagrangianIntermediate library directly (types stickA and stickB of a modified
localInteraction). Two corrections were needed. In the hard-sphere model the
adhesive and the rebound impulse were compared after both had been negated, so
that the condition was always satisfied and every particle deposited whatever
its velocity. In the DLVO model the separation was taken as the distance between
the particle and the centre of the face it hit, which is of the order of the
cell size instead of the molecular separation, so that the adhesive energy was
some eight orders of magnitude too small and no particle ever deposited.

### Test cases

* cases/particleChannel: plane channel with particles injected at the inlet and
an adhesion patch on the walls, a starting point for your own set-up
* cases/channelSedimentation: deposition of particles settling from a laminar
channel flow, with its exact solution in compare.py

## Authors

The main structure of the solver, including the Runge-Kutta schemes was
developped by Edo Frederix, of the Nuclear Research and Consultancy Group
(NRG), Westerduinweg 3, 1755 LE Petten, The Netherlands. The
symmetry-preserving method was applied to this structure by Jannes Hopman,
of the Heat and Mass Transfer Technological Center, Technical University
of Catalonia, C/Colom 11, 08222 Terrassa, Spain. The pseudo-symplectic
schemes were added by Josep Plana-Riu, of the Heat and Mass Transfer
Technological Center, Technical University of Catalonia.

## License

RKSymFoam is published under the GNU GPL Version 3 license, which can be
found in the LICENSE file.

## Prerequisites

* OpenFOAM v2012. While it may compile against other versions, this is not
tested and currently not supported.
* Python with numpy and matplotlib

## Usage

* Make sure that OpenFOAM v2012 is loaded into your environment 
* Compile all libraries and apps with

<pre>
./Allwmake
</pre>

## Test cases

* All test cases can be found in the "cases" directory, including a
Taylor-Green Vortex and a channel flow.
* Both test cases contain a "templateCase" directory, which should be
copied before running it from inside the new directory with:

<pre>
./run.sh &ltsolver&gt &ltsimulation type&gt &ltRunge-Kutta scheme&gt
</pre> 

* Solvers permitted by this script: "icoFoam", "pimpleFoam" and
"RKSymFoam"
* Simulation types permitted by this script: "LES", "laminar" (laminar
should be selected to run DNS)
* Runge-Kutta schemes permitted by this script: "BackwardEuler", "Kutta"
(classical Runge-Kutta 3 scheme)
* icoFoam does not read the \<simulation type\> and \<Runge-Kutta scheme\>
arguments, so they can be omitted
* pimpleFoam does not read the \<Runge-Kutta scheme\> argument, so it can
be omitted
* The user is encouraged to experiment with different settings after
getting familiar with the structure of the code, to do so change the
\<VAR*\> variables inside "system/controldict.m4",
"constant/turbulenceProperties.m4" and "system/fvSolution.m4" and rename
the files to omit the ".m4" extension. The case can now be run without the
"run.sh" script, but simply as any other OpenFoam case.
* The available Runge-Kutta schemes can be found in
"libraries/RungeKuttaSchemes", the Butcher Tableaus are given in the
"<\*.C>" file and a reference is given in the "<*.H>" file

### Taylor-Green Vortex

* Demonstrating the loss of kinetic energy due to numerical dissipation
over time
* Validation cases: icoFoam and RKSymFoam using Backward Euler scheme 

### Channel flow

* Demonstrating accuracy of the solver to simulate turbulence
* Demonstrating the ability to include LES models 
* Validation cases:
* DNS cases: icoFoam (Backward Euler) and RKSymFoam (Backward Euler and
Runge-Kutta 3)
* LES cases: pimpleFoam (Backward Euler) and RKSymFoam (Backward Euler and
Runge-Kutta 3)
* Run cases on 8 processors with the same command by first adjusting the
following lines in "run.sh" to:

<pre>
#- Run serial
#runApplication $(getApplication)

#- Run parallel 
runApplication decomposePar
runParallel $(getApplication)
runApplication reconstructPar
</pre>

### Post-processing

* To post-process the cases, run "plot.py" from the 
"cases/\<case\>/postProcess" directory using

<pre>
python plot.py
</pre>

* For example: To postprocess "\<run_directory\>/\<case_1_name\>" and 
"\<run_directory\>/\<case_2_name\>", edit the \<runDir\> and \<solvers\> 
variables in "plot.py" to:

<pre>
runDir = '&ltrun_directory&gt'

solvers = ['&ltcase_1_name&gt', '&ltcase_2_name&gt']
</pre>

* Resulting plots will be found in the "postProcess/results" directory

### Validation 

* A set of predetermined cases was run and post-processed by the authors.
* To run the same cases and reproduce the results, navigate to the
"cases/validation" directory and run all cases with:

<pre>
./launchCases.sh
</pre>

* After completing the cases, run "plot.py" inside 
"cases/\<case\>/postProcessing", the version of "plot.py" in this
repository is set up to post-process the validation cases
* The resulting plots can be compared with the results readily available
in "cases/\<case\>/postProcessing/validationResults"

## Using RKSymFoam in your own OpenFOAM cases

* The entries in "system/fvSchemes" are not read by RKSymFoam, except
potentially for the turbulence model, all other schemes can be set to:

<pre>
    default         none;
</pre>

* In "system/fvSolution", the subdictionaries for "p" and "pFinal" are named
"pCorr" and "pCorrFinal" respectively.
* A subdictionary named "RungeKutta" has to be added to "system/fvSolution",
for example:

<pre>
RungeKutta
{
scheme          BackwardEuler;
nOuter          1;
nInner          2;
pnPredCoef      1;
pRefCell        0;
pRefValue       0;
}
</pre>

* All available schemes are based on the Butcher Tableau and can be found
in the "libraries/RungeKuttaSchemes" directory
* Cases are run exactly the same way as by any other OpenFOAM solver
* A transport model has to be chosen in "constant/tansportProperties",
similar to the usage of pimpleFoam.
* A turbulence model has to be chosen in "constant/turbulenceProperties"
file, similar to the usage of pimpleFoam.
* If you want to run a DNS, set the transport model to Newtonian (1) and
the simulation type to laminar (2), as demonstrated below.
* 1\. In "constant/transportProperties" add the line:

<pre>
transportModel  Newtonian;
</pre>

* 2\. Create the file "constant/turbulenceProperties":
<pre>
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    location    "constant";
    object      turbulenceProperties;
}

simulationType laminar;
</pre>

## Contact & support

For bug reports or support, feel free to contact Jannes Hopman at
jannes.hopman@upc.edu. Please note that this code is not maintained nor
regularly updated, and is only tested with OpenFOAM v2012. Questions
related to other versions will thus not be answered. 

## Disclaimer

RKSymFoam is provided by the copyright holders and contributors "as-is"
and any express or implied warranties, including, but not limited to, the
implied warranties of merchantability and fitness for a particular purpose
are disclaimed. In no event shall the copyright owner or contributors be
liable for any direct, indirect, incidental, special, exemplary, or
consequential damages (including, but not limited to, procurement of
substitute goods or services; loss of use, data, or profits; or business
interruption) however caused and on any theory of liability, whether in
contract, strict liability, or tort (including negligence or otherwise)
arising in any way out of the use of this software, even if advised of the
possibility of such damage. 
